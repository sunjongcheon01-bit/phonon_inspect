"""Cells that a boundary runs through: what they hold (web/mix.js) and the density and stiffness that gives.

Grid.mix[k, j, i] is a row of Grid.parts: the filled share of the cell for each material (row 0: empty, rows 1.. n: one material), then
how much the materials lie on top of each other (0 side by side .. 1 stacked). Used by the elastic part, and by the light for the height of flat
films (layers); sideways, and for the heat, Grid.ids counts: the material at the cell's middle. Without it a ball of 3 cells in radius was 20 % too large (tests/test_void.py) and a film's thickness a
whole number of cells (tests/test_mix.py).
"""
import base64

import numpy as np


def load(d, ids, nm, buried=False):
    """(mix, parts) of a vox file with a 'mix' part, else (None, None)."""
    if not d:
        return None, None
    at, code = (np.frombuffer(base64.b64decode(d[k]), t) for k, t in (('at', '<u4'), ('code', '<u2')))
    if not len(at):
        return None, None
    mix = ids.astype(np.uint16)
    mix.ravel()[at] = code
    rows = np.array(d['rows'], float).reshape(-1, nm + 2)
    parts = np.vstack([np.eye(nm + 2)[: nm + 1], np.hstack([rows[:, : nm + 1] / 16, rows[:, -1:] / 4])])
    return settle(mix, parts[:, 1:], buried)


def settle(mix, parts, buried=False):
    """A partly empty cell beside an empty one is the wall of a void or a surface and keeps its share. Without an empty cell beside it the
    void is thinner than about two cells; a soft cell would let the sound through there, so a cell at least half empty is empty and any other full."""
    tot = parts[:, :-1].sum(1)
    part = (tot > 0) & (tot < 1 - 1e-9)
    if not part.any():
        return mix, parts
    e = mix == 0
    q = np.concatenate([np.full_like(e[:1], not buried), e, np.zeros_like(e[:1])])       # above a surface it is empty
    near = q[1:-1] | q[:-2] | q[2:]
    for ax in (1, 2):
        near = near | np.roll(near, 1, ax) | np.roll(near, -1, ax)
    full = parts.copy()
    full[:, :-1] /= np.maximum(tot, 1e-9)[:, None]
    m = mix.astype(np.int64)
    inner = part[m] & ~near
    m[inner] = np.where(tot[m[inner]] > 0.5 + 1e-9, m[inner] + len(parts), 0)
    return m.astype(np.uint16), np.vstack([parts, full])


def pure(ids, nm):
    return ids.astype(np.uint16), np.eye(nm + 2)[: nm + 1, 1:]


def common(gA, gB, mats, lut):
    """Both grids' (mixA, mixB, parts) in one table; mats: the common list, lut: gB's material numbers in it."""
    if gA.mix is None and gB.mix is None:
        return None, None, None
    (a, pa), (b, pb) = ((g.mix, g.parts) if g.mix is not None else pure(g.ids, len(g.mats)) for g in (gA, gB))
    n = len(mats)
    qa, qb = np.zeros((len(pa), n + 1)), np.zeros((len(pb), n + 1))
    qa[:, : pa.shape[1] - 1], qa[:, -1] = pa[:, :-1], pa[:, -1]
    qb[:, np.asarray(lut)[1:].astype(int) - 1], qb[:, -1] = pb[:, :-1], pb[:, -1]
    rows = {tuple(r): i for i, r in enumerate(np.eye(n + 2)[: n + 1, 1:])}               # empty, then the materials alone
    to = lambda q: np.array([rows.setdefault(tuple(np.round(r, 9)), len(rows)) for r in q], np.uint16)
    ta, tb = to(qa), to(qb)
    return ta[a], tb[b], np.array(list(rows))


def table(parts, P):
    """Of each row, from the material table P (fdtd._props): rho, c33, c13, D, mu, tau. Stacked materials: the exact layer averages for waves straight down
    (compliances add, Backus 1962; sideways the cell is as stiff as down); side by side: stiffnesses add, and the shear stiffness is midway between the two."""
    f, w = parts[:, :-1], parts[:, -1]
    fill = f.sum(1)
    g = f / np.maximum(fill, 1e-12)[:, None]
    q = {k: np.asarray(P[k])[1:].real.astype(float) for k in ('rho', 'lam', 'mu', 'c13', 'D', 'tau')}
    c33 = q['lam'] + 2 * q['mu']
    inv = lambda x: 1 / np.where(x > 0, x, np.inf)
    har = lambda x: fill * inv(g @ inv(x))
    blend = lambda s, a: w * s + (1 - w) * a
    Rc = har(c33)
    M = blend(Rc, f @ c33)
    mu = blend(har(q['mu']), 0.5 * (har(q['mu']) + f @ q['mu']))
    c13 = blend(Rc * (g @ (q['c13'] * inv(c33))), f @ q['c13'])
    return dict(w=w, fill=fill, rho=f @ q['rho'], M=M, c13=c13, D=f @ q['D'], mu=mu, tau=(f @ (q['tau'] * c33)) / np.maximum(f @ c33, 1e-30))


def rows(mix, col):
    """Mean of a table column over each depth row, without a 3D array."""
    n = mix[0].size
    return np.array([np.bincount(r.ravel(), minlength=len(col)) @ col / n for r in mix])


def layers(ids, mix, parts, least=0.01, most=3):
    """{k: [(from, to, plane)]}: the rows of cells that a film begins or ends in, cut there (shares of the cell, top first) into planes of whole materials; None
    if there are none. What lies on top is what the cells above and below say. Kept are the (most) heights that hold for at least the share
    (least) of the cells in a row: flat films, not every step of a round hole's bottom; the other cells stay what ids says."""
    f, w = parts[:, :-1], parts[:, -1]
    empty = 1 - f.sum(1) > 1e-6
    several, out = (f > 1e-6).sum(1) + empty > 1, {}
    hit = np.zeros(max(len(parts), int(mix.max()) + 1), bool)
    hit[:len(parts)] = several

    def profile(m, a, h, b):
        """((end, material), ...) of one cell between a above and b below."""
        s = {int(i) + 1: f[m, i] for i in np.flatnonzero(f[m] > 1e-6)}
        if empty[m]:
            s[0] = 1 - f[m].sum()
        if a == b and a in s and h in s and len(s) == 2:        # a film thinner than the cell, somewhere inside it: in the middle
            o = next(q for q in s if q != a)
            return (round(s[a] / 2, 4), a), (round(1 - s[a] / 2, 4), o), (1.0, a)
        if h not in s or a == b or (a not in s and b not in s) or len(s) > 2 + (a in s and b in s):
            return None
        mid = [q for q in s if q not in (a, b)]
        if len(mid) > 1:
            return None
        o, z = [a] * (a in s) + mid + [b] * (b in s), 0.0
        r = []
        for q in o:
            z += s[q]
            r.append((round(z, 4), q))
        return tuple(r[:-1]) + ((1.0, o[-1]),)
    for k in range(1, len(ids) - 1):
        on = np.flatnonzero(hit[mix[k]].ravel())
        if on.size < least * ids[k].size:
            continue
        t = np.stack([q[k + d].ravel()[on].astype(np.int64) for q, d in ((mix, 0), (ids, -1), (ids, 0), (ids, 1))])
        u, inv, n = np.unique(t, axis=1, return_inverse=True, return_counts=True)
        inv = inv.ravel()
        u = [tuple(int(v) for v in c) for c in u.T]
        pr = [profile(*c) if w[c[0]] >= 0.75 else None for c in u]
        cuts = {}
        for p, c in zip(pr, n):
            for z, _ in p[:-1] if p else ():
                cuts[z] = cuts.get(z, 0) + int(c)
        zs = sorted(sorted((z for z in cuts if cuts[z] >= least * ids[k].size), key=lambda z: -cuts[z])[:most])
        if not zs:
            continue
        pr = [p if p and all(z in zs for z, _ in p[:-1]) else None for p in pr]
        # cells that a wall runs through as well: as the cells around them, between the same two materials
        best = {}
        for p, c, v in zip(pr, n, u):
            if p and c > best.get((v[1], v[3]), (0,))[0]:
                best[v[1], v[3]] = (int(c), p)
        pr = [p or (best.get((v[1], v[3]), (0, None))[1] if w[v[0]] < 0.75 else None) for p, v in zip(pr, u)]
        e, rows_ = [0.0, *zs, 1.0], []
        for a, b in zip(e[:-1], e[1:]):
            q = np.array([next(m for z, m in p if (a + b) / 2 < z) if p else v[2] for p, v in zip(pr, u)], ids.dtype)
            plane = ids[k].copy()
            plane.ravel()[on] = q[inv]
            rows_.append((a, b, plane))
        out[k] = rows_
    return out or None
