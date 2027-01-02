"""Structure input -> voxel Grid.

Two sources:
  * Studio voxels (studio/studio2vox.mjs output, *.vox.json): the full W x D area of a Cell Stack Studio project,
    built with the Studio engine. Used as a periodic supercell.
  * optic_RCWA_inspect model JSON (out/cache/model_*.json): unit cell a1, a2 + layer coverage rasters. Resampled to a
    rectangular periodic cell (a hexagonal lattice becomes an a x sqrt(3)a cell with two features).

Grid.ids[k, j, i]: k = 0 at the top surface (z down), j along y, i along x. 0 = void (air), m = mats[m-1].
"""
import base64
import json
from dataclasses import dataclass, field

import numpy as np

from . import mix as MX


@dataclass
class Grid:
    ids: np.ndarray            # (nz, ny, nx) uint8
    mats: list
    hx: float                  # nm
    hy: float
    hz: float
    name: str = ''
    info: dict = field(default_factory=dict)
    mix: np.ndarray = None      # (nz, ny, nx) rows of parts, for the elastic part (mix.py); None: the cells are what ids says
    parts: np.ndarray = None

    @property
    def shape(self):
        return self.ids.shape

    def mat_of(self, m):
        return 'void' if m == 0 else self.mats[m - 1]


def depth_runs(ids):
    """Uninterrupted depth runs of one material: [(m, k0, k1, columns)], rows k0..k1-1, columns = flat (y, x) indices of
    all columns that have exactly this run. Voids are left out."""
    nz = ids.shape[0]
    a = ids.reshape(nz, -1)
    nc = a.shape[1]
    fk, fc = np.nonzero(a[1:] != a[:-1])
    col, k0 = np.concatenate([np.arange(nc), fc]), np.concatenate([np.zeros(nc, np.int64), fk + 1])
    o = np.lexsort((k0, col))
    col, k0 = col[o], k0[o]
    k1 = np.append(k0[1:], nz)
    k1[np.append(col[1:] != col[:-1], True)] = nz                    # the last run of each column
    m = a[k0, col].astype(np.int64)
    keep = m > 0
    col, k0, k1, m = col[keep], k0[keep], k1[keep], m[keep]
    code = (m * (nz + 1) + k0) * (nz + 1) + k1
    o = np.argsort(code, kind='stable')
    cuts = np.flatnonzero(np.diff(code[o])) + 1
    return [(int(m[g[0]]), int(k0[g[0]]), int(k1[g[0]]), col[g]) for g in np.split(o, cuts) if len(g)]


class RunSums:
    """Row by row, a map summed over the columns of each depth run (for sources that spread within a layer)."""

    def __init__(self, ids):
        self.runs = depth_runs(ids)
        self.start, self.cur = {}, np.zeros(ids[0].size, np.int64)   # run number + 1 per column, 0 = void
        for i, r in enumerate(self.runs):
            self.start.setdefault(r[1], []).append(i)
        self.off = np.concatenate([[0], np.cumsum([r[2] - r[1] for r in self.runs])]).astype(np.int64)
        self.q = np.zeros(int(self.off[-1]))
        self.k0 = np.array([r[1] for r in self.runs], np.int64)
        self.ids = ids

    def add(self, k, qk):
        """Rows must come in order from the top."""
        self.cur[self.ids[k].ravel() == 0] = 0
        for i in self.start.get(k, ()):
            self.cur[self.runs[i][3]] = i + 1
        s = np.bincount(self.cur, weights=np.asarray(qk, float).ravel())
        on = np.unique(self.cur)
        on = on[on > 0]
        self.q[self.off[on - 1] + k - self.k0[on - 1]] = s[on]

    def result(self):
        return dict(runs=[r[:3] for r in self.runs], runq=self.q)


def load_vox(path):
    with open(path, 'r', encoding='utf-8') as f:
        d = json.load(f)
    ids = np.frombuffer(base64.b64decode(d['ids']), dtype=np.uint8).reshape(d['nz'], d['ny'], d['nx']).copy()
    over = float(d.get('over') or 0)
    mix, parts = MX.load(d.get('mix'), ids, len(d['mats']), over > 0)
    return Grid(ids, list(d['mats']), d['hx'], d['hy'], d['hz'], mix=mix, parts=parts, name=d.get('name', str(path)),
                info={'source': d.get('source'), 'W': d['W'], 'D': d['D'], 'defectCase': d.get('defectCase'), 'over': over})


def load_model_json(path, h=5.0, hz=None):
    """optic_RCWA_inspect model JSON -> Grid with lateral spacing ~h and vertical spacing hz (default h)."""
    hz = hz or h
    with open(path, 'r', encoding='utf-8') as f:
        d = json.load(f)
    a1, a2 = np.array(d['a1'][:2], float), np.array(d['a2'][:2], float)
    if abs(a1[1]) > 1e-9:
        raise ValueError('a1 must lie along x')
    # rectangular periodic cell: Lx = a1x, Ly = m * a2y with m * a2x a whole multiple of a1x
    for m in range(1, 7):
        r = m * a2[0] / a1[0]
        if abs(r - round(r)) < 1e-6:
            break
    else:
        raise ValueError('oblique lattice without a small rectangular supercell')
    Lx, Ly = a1[0], m * a2[1]
    nx, ny = max(1, round(Lx / h)), max(1, round(Ly / h))
    x = (np.arange(nx) + 0.5) * Lx / nx
    y = (np.arange(ny) + 0.5) * Ly / ny
    X, Y = np.meshgrid(x, y)                                    # (ny, nx)
    Ainv = np.linalg.inv(np.array([a1, a2]).T)
    U = (Ainv[0, 0] * X + Ainv[0, 1] * Y) % 1.0
    V = (Ainv[1, 0] * X + Ainv[1, 1] * Y) % 1.0
    mats, planes = [], {}

    def plane(key):                                             # dominant material per grid column
        if key in planes:
            return planes[key]
        r = d['rasters'][key]
        nu, nv = int(r['nu']), int(r['nv'])
        iu = np.minimum((U * nu).astype(int), nu - 1)
        iv = np.minimum((V * nv).astype(int), nv - 1)
        best = np.full((ny, nx), 0.5, np.float32)               # void wins below 50 %
        out = np.zeros((ny, nx), np.uint8)
        tot = np.zeros((ny, nx), np.float32)
        for mat, b64 in r['cov'].items():
            a = np.frombuffer(base64.b64decode(b64), np.uint8).reshape(nv, nu).T.astype(np.float32) / 255  # [u, v]
            c = a[iu, iv]
            tot += c
            if mat not in mats:
                mats.append(mat)
            win = c > best
            out[win] = mats.index(mat) + 1
            best = np.maximum(best, c)
        # if no material reaches 50 % but solids dominate the void, take the biggest one
        planes[key] = out
        return out

    zs = []
    for L in d['layers']:
        zs.append((float(L['d']), L['key']))
    total = sum(t for t, _ in zs)
    nz = max(1, round(total / hz))
    ids = np.zeros((nz, ny, nx), np.uint8)
    edges = np.cumsum([0] + [t for t, _ in zs])
    zc = (np.arange(nz) + 0.5) * total / nz
    li = np.searchsorted(edges, zc, side='right') - 1
    for k in range(nz):
        ids[k] = plane(zs[li[k]][1])
    sub = plane(d['substrate'])
    nsub = max(1, round(100 / hz))
    ids = np.concatenate([ids, np.repeat(sub[None], nsub, axis=0)])
    mm = d.get('matmap') or {}
    return Grid(ids, mats, Lx / nx, Ly / ny, total / nz, name=str(path),
                info={'source': str(path), 'matmap': mm, 'lattice': (a1.tolist(), a2.tolist()), 'supercell_m': m})
