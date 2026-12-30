"""Cells that a boundary runs through (web/mix.js, phonon/mix.py): their contents, films that are not a whole number of cells thick, the same in
1D and 3D, and long runs that stay bounded.

  python tests/test_mix.py
"""
import base64
import json
import os
import subprocess
import sys

import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..'))
sys.path.insert(0, ROOT)
from phonon import fdtd as F  # noqa: E402
from phonon import materials as M  # noqa: E402
from phonon import mix as MX  # noqa: E402
from phonon.structure import Grid  # noqa: E402


def page(jobs):
    return json.loads(subprocess.run(['node', os.path.join(ROOT, 'tests', 'mix.mjs')], input=json.dumps(jobs).encode(), capture_output=True, check=True).stdout)


def cut(jobs, mats, plain=False):
    """Grids of the shapes in tests/mix.mjs, cut by the page's own code."""
    out = []
    for d, ms in zip(page(jobs), mats):
        ids = np.frombuffer(base64.b64decode(d['ids']), np.uint8).reshape(d['nz'], d['ny'], d['nx']).copy()
        mix, parts = MX.load(None if plain else d.get('mix'), ids, len(ms))
        out.append(Grid(ids, ms, d['hx'], d['hy'], d['hz'], mix=mix, parts=parts))
    return out


def contents():
    ball = dict(kind='ball', nx=12, ny=12, nz=12, h=5, a=16, c=30)
    gap, = cut([dict(kind='gap', nx=2, ny=2, nz=8, h=5, a=1.5, c=17.5)], [['ox']])
    assert not gap.mix[3].any() and (gap.mix[[2, 4]] > 0).all()               # 3 nm of a 5 nm cell: too thin to be soft, so empty
    b, moved, wall, lay = cut([ball, dict(ball, x0=30, y0=30), dict(kind='wall', nx=8, ny=4, nz=20, h=5, a=11, c=0.13), dict(kind='layers', nx=4, ny=4, nz=10, h=5, tops=[12, 33, 50])],
                              [['ox'], ['ox'], ['ox', 'w'], ['w', 'ox', 'si']])
    v = 4 / 3 * np.pi * 16 ** 3
    empty = lambda g: float((1 - g.parts[g.mix][..., :-1].sum(-1)).sum() * 125)
    print(f'ball of 3.2 cells: empty {empty(b) / v:.3f} of the exact volume, {(b.ids == 0).sum() * 125 / v:.3f} with whole cells')
    assert abs(empty(b) / v - 1) < 0.02 and abs(empty(moved) / v - 1) < 0.02
    for ax in (1, 2):
        assert np.array_equal(b.mix, np.flip(b.mix, ax))                     # mirrored shapes stay mirrored
    assert np.array_equal(np.roll(b.parts[b.mix], (-6, -6), (1, 2)), moved.parts[moved.mix])     # the cell wraps round the drawn area
    x = wall.parts[wall.mix]
    assert abs(x[..., 0].sum() * 125 / (100 * 20 * (11 + 50 * 0.13)) - 1) < 0.02 and np.allclose(x[..., :-1].sum(-1), 1)
    p = lay.parts[lay.mix[:, 0, 0]]
    assert abs(p[:, 0].sum() * 5 - 12) < 0.4 and abs(p[:, 1].sum() * 5 - 21) < 0.7 and p[2, -1] == 1 and p[6, -1] == 1


def sizes():
    """The defect's thickness that the page warns by (web/mix.js defectSize)."""
    ball = lambda a, **k: dict(kind='ball', nx=12, ny=12, nz=12, h=5, a=a, c=30, **k)
    lay = lambda t, **k: dict(kind='layers', nx=4, ny=4, nz=10, h=5, tops=[t, 50], **k)
    wall = lambda a, **k: dict(kind='wall', nx=8, ny=4, nz=10, h=5, a=a, c=0, **k)
    s = [d['size'] for d in page([ball(0.01), ball(16, vs=0), lay(20), lay(23, vs=2), wall(11), wall(18, vs=4), lay(20, vs=2)])]
    print('defect thickness: ball 32 nm -> {:.1f}, film 3 nm -> {:.1f}, wall moved 7 nm -> {:.1f}'.format(*(s[i]['nm'] for i in (1, 3, 5))))
    assert abs(s[1]['nm'] - 32) < 2 and s[1]['empty'] and s[1]['seen']
    assert abs(s[3]['nm'] - 3) < 0.4 and s[3]['axis'] == 'z' and not s[3]['empty']
    assert abs(s[5]['nm'] - 7) < 0.4 and s[5]['axis'] == 'x' and s[6] is None


def films():
    """Echoes in a W film on Si: the film's thickness from its own ringing, in steps smaller than a cell."""
    ds, h = (30, 31, 32, 33, 34), 5
    jobs = [dict(kind='layers', nx=2, ny=2, nz=24, h=h, tops=[d, 24 * h]) for d in ds]
    v, out = M.get('w').vL, {}
    for name, plain in (('whole cells', True), ('shares', False)):
        out[name] = []
        for g in cut(jobs, [['w', 'si']] * len(ds), plain):
            s = F.Sim(g, optics='simple', effective_1d=True, atten=0, fluence=1.0)
            r = s.run(400, rec_ps=0.1, progress=False)
            u, t = r['us'][r['t'] > 60], r['t'][r['t'] > 60]
            f = np.linspace(20, 200, 7201)                               # GHz
            a = np.abs(np.exp(-2j * np.pi * f[:, None] * 1e-3 * t) @ ((u - u.mean()) * np.hanning(len(u))))
            out[name].append(v / (2 * f[np.argmax(a)]))
        print(f'W film on Si, dz 5 nm, {name}: thickness from the ringing ' + ', '.join(f'{d} -> {q:.1f}' for d, q in zip(ds, out[name])) + ' nm')
    err = np.array(out['shares']) - ds
    assert np.abs(err - err[0]).max() < 0.4
    return out


def averages():
    """Density, stiffness and damping of a shared cell against the formulas written out for W and oxide, a quarter and three quarters."""
    P = F._props(Grid(np.ones((1, 1, 1), np.uint8), ['w', 'si'], 5, 5, 5), 400)
    t = MX.table(np.array([[0.25, 0.75, 1], [0.25, 0.75, 0], [0.5, 0, 0]]), P)
    a, b = ({k: float(P[k][m]) for k in ('rho', 'lam', 'mu', 'c13', 'D', 'tau')} for m in (1, 2))
    ca, cb = a['lam'] + 2 * a['mu'], b['lam'] + 2 * b['mu']
    c33, mu = 1 / (0.25 / ca + 0.75 / cb), 1 / (0.25 / a['mu'] + 0.75 / b['mu'])
    side, mside = 0.25 * ca + 0.75 * cb, 0.25 * a['mu'] + 0.75 * b['mu']
    want = dict(rho=(0.25 * a['rho'] + 0.75 * b['rho'],) * 2, M=(c33, side), c13=(c33 * (0.25 * a['c13'] / ca + 0.75 * b['c13'] / cb), 0.25 * a['c13'] + 0.75 * b['c13']),
                mu=(mu, (mu + mside) / 2), D=(0.75 * b['D'],) * 2, tau=((0.25 * a['tau'] * ca + 0.75 * b['tau'] * cb) / side,) * 2)
    assert b['D'] and a['tau']
    for k, v in want.items():
        assert np.allclose(t[k][:2], v, rtol=1e-9), k
    assert np.isclose(t['M'][2], ca / 2) and np.isclose(t['mu'][2], a['mu'] / 2) and np.isclose(t['tau'][2], a['tau'])


def posts():
    """A W post 60 nm tall every 80 nm, heated with the same energy: cells 5 nm wide against 1 nm (1D) and 2 nm (3D)."""
    F.ELECTRONIC, keep = False, F.ELECTRONIC
    t = np.arange(0, 50, 0.2)

    def run(g, r, flat):
        ids = F.pad_ids(g, 3, 100, 50)[0]
        q = (ids == 1).astype(np.float32)
        q *= 1e-3 * np.pi * r * r * 60 / (q.sum() * g.hx * g.hy * g.hz)
        m = dict(mode='3d', q=q, qsum=1.0, Wpe=q * 0j, Wif=q * 0j, Wsx=None, Wsy=None)
        s = F.Sim(g, optics='rcwa', optmaps=(m, m), fluence=1.0, sub_extra=100, sponge=50, effective_1d=flat)
        src = float(s.szz.mean(axis=(1, 2), dtype=float).sum())                 # per area
        o = s.run(51, rec_ps=0.2, progress=False)
        return np.interp(t, o['t'], o['us']), src
    for filled in (False, True):
        ms = ['w', 'si'] + ['ox'] * filled
        for r in (12, 17):
            job = lambda h: dict(kind='post', nx=round(80 / h), ny=round(80 / h), nz=24, h=h, hz=5, a=r, c=60, filled=filled)
            g1, g2, g5 = cut([job(1), job(2), job(5)], [ms] * 3)
            (a, sa), (b, sb) = run(g1, r, True), run(g5, r, True)
            (c, sc), (d, sd) = run(g2, r, False), run(g5, r, False)
            e1, e3 = np.abs(b - a).max() / np.abs(a).max(), float(d @ c / (c @ c))
            print(f'W post, radius {r} nm, in {"oxide" if filled else "air"}: 1D wave {100 * e1:.1f} % off, source {sb / sa:.3f} x; 3D surface {e3:.2f} x, source {sd / sc:.3f} x')
            assert e1 < 0.045 and abs(sb / sa - 1) < 0.03 and abs(e3 - 1) < 0.08
    F.ELECTRONIC = keep


def flat_3d():
    g, = cut([dict(kind='layers', nx=4, ny=4, nz=30, h=5, tops=[32, 71, 150])], [['w', 'ox', 'si']])
    kw = dict(optics='simple', fluence=1.0)
    a, b = F.Sim(g, **kw), F.Sim(g, effective_1d=True, **kw)
    F.common_clock([a, b])
    ra, rb = a.run(200, progress=False), b.run(200, progress=False)
    d = np.abs(ra['us'] - rb['us']).max() / np.abs(rb['us']).max()
    print(f'flat layers, 3D against 1D: {d:.1e}')
    assert d < 1e-3


def stable():
    """Random contents, worst for the time step: the motion must not grow over 20000 steps."""
    rng = np.random.default_rng(1)
    for atten in (0, 3):
        ids = rng.integers(0, 4, (24, 10, 10)).astype(np.uint8)
        n = 200
        f = rng.dirichlet([0.3] * 4, n)[:, 1:]
        parts = np.vstack([np.eye(5)[:4, 1:], np.hstack([np.round(f * 16) / 16, rng.integers(0, 5, (n, 1)) / 4])])
        parts = parts[(parts[:, :-1].sum(1) <= 1)]
        mix = rng.integers(0, len(parts), ids.shape).astype(np.uint16)
        s = F.Sim(Grid(ids, ['w', 'ox', 'si'], 5, 5, 5, mix=mix, parts=parts), optics='simple', atten=atten, fluence=1.0, sub_extra=20, sponge=10)
        top = []
        for _ in range(4):
            for _ in range(5000):
                s.step()
            top.append(max(float(np.abs(getattr(s, q)).max()) for q in ('vx', 'vy', 'vz')))
        print(f'random cells, attenuation x {atten}: fastest motion after 5000, 10000, 15000, 20000 steps ' + ', '.join(f'{v:.2g}' for v in top) + ' m/s')
        assert top[-1] <= 1.5 * top[0]


if __name__ == '__main__':
    for f in (contents, sizes, averages, films, posts, flat_3d, stable):
        f()
