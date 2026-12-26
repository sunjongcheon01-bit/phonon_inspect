"""Side-wall motion in the probe signal (optics_rcwa Wsx / Wsy) against exact RCWA re-solves.

  python tests/test_sidewall.py
The walls of a line, a trench and a round hole are moved outward and inward by one fine voxel; the central difference of
the exact reflectance is compared with sum(W u dA). Then the 5 nm voxels of a normal run against the fine grid.
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
from phonon import optics_rcwa as O  # noqa: E402

NA = 2


def refl(ids, mats, hx, hy, hz, lam, nharm):
    ny, nx = ids.shape[1:]
    st, _ = O.build_stack(ids, mats, nx * hx, ny * hy, hz, lam)
    r = O._rcwa.solve(st, lam, 0.0, 0.0, O.orders(nx, ny, nx * hx, ny * hy, nharm), factor='nv').rs_rp()
    return np.array([abs(r[0][0]) ** 2, abs(r[1][1]) ** 2])


def stack(plane, films, hz, sub_rows=4):
    """films: (material index, thickness nm, patterned?) from the top; plane: True where the pattern is open (void)."""
    rows = []
    for m, t, pat in films:
        pl = np.full(plane.shape, m, np.uint8)
        if pat:
            pl[plane] = 0
        rows += [pl] * int(round(t / hz))
    return np.array(rows + [np.full(plane.shape, 1, np.uint8)] * sub_rows)


def predict(ids, mats, hx, hy, hz, lam, nharm, nrm):
    """Predicted dR/R per nm of opening growth: every wall face moves by its outward normal (nrm: x, y -> nx, ny); and the
    sum of the rows' magnitudes (the depths partly cancel: the error is judged against this)."""
    pad = np.concatenate([np.zeros((NA,) + ids.shape[1:], ids.dtype), ids])
    om = O.optical_maps(pad, NA, mats, hx, hy, hz, lam, nharm=nharm, verbose=False)
    ny, nx = ids.shape[1:]
    row = np.zeros(pad.shape[0])
    if om['Wsx'] is not None:
        X, Y = np.meshgrid((np.arange(nx) + 1) * hx, (np.arange(ny) + 0.5) * hy)
        row += np.sum(om['Wsx'] * nrm(X, Y)[0][None], axis=(1, 2)) * hy * hz
    if om['Wsy'] is not None:
        X, Y = np.meshgrid((np.arange(nx) + 0.5) * hx, (np.arange(ny) + 1) * hy)
        row += np.sum(om['Wsy'] * nrm(X, Y)[1][None], axis=(1, 2)) * hx * hz
    return float(row.sum()), float(np.abs(row).sum())


def case(name, open_at, nrm, films, mats, W, D, h, hz, lam, nharm, tol, coarse=None):
    """open_at(X, Y, grow): the opening, larger by `grow` nm on every side."""
    def grid(h, grow):
        nx, ny = int(round(W / h)), max(1, int(round(D / h)))
        X, Y = np.meshgrid((np.arange(nx) + 0.5) * h, (np.arange(ny) + 0.5) * h)
        return stack(open_at(X, Y, grow), films, hz), h, (D / ny if ny == 1 else h)
    g0, gp, gm = (grid(h, d) for d in (0.0, h, -h))
    R0, Rp, Rm = (refl(g[0], mats, g[1], g[2], hz, lam, nharm) for g in (g0, gp, gm))
    exact = float(np.mean((Rp - Rm) / R0)) / (2 * h)
    pred, gross = predict(g0[0], mats, g0[1], g0[2], hz, lam, nharm, nrm)
    msg = f'{name}: R {R0.mean():.3f} | dR/R per nm of wall motion: exact {exact:+.4e}, predicted {pred:+.4e}, ratio {pred / exact:.3f}, error {abs(pred - exact) / gross:.1%} of the sum over depth'
    if coarse:
        gc = grid(coarse, 0.0)
        pc, _ = predict(gc[0], mats, gc[1], gc[2], hz, lam, nharm, nrm)
        msg += f' | {coarse:g} nm voxels {pc:+.4e}'
    print(msg, flush=True)
    assert abs(pred - exact) < tol * gross, msg


def signal():
    """The recorded signal: numba and numpy steps agree, the surface positions add up to it, and the wall part is there."""
    from phonon import fdtd as F
    from phonon.structure import Grid
    h = 5.0
    X, Y = np.meshgrid((np.arange(20) + 0.5) * h, (np.arange(20) + 0.5) * h)
    g = Grid(stack(np.hypot(X - 50, Y - 50) < 30, [(3, 40, True), (2, 40, True), (3, 40, False)], h, 30), ['si', 'ox', 'poly'], h, h, h)
    om, out = None, []
    for nb in ('0', '1'):
        os.environ['PHONON_NUMBA'] = nb
        s = F.Sim(g, wl=400, optics='rcwa', nharm=49, fluence=1.0, optmaps=om)
        om = s.optmaps
        r = s.run(40, progress=False)
        c = float(s.column_signal().sum())
        out.append(r)
        assert abs(c - r['dR'][-1]) < 1e-4 * np.abs(r['dR']).max(), (c, r['dR'][-1])
    d = np.abs(out[0]['dRwall'] - out[1]['dRwall']).max() / np.abs(out[0]['dRwall']).max()
    print(f'signal: wall part {np.abs(out[0]["dRwall"]).max():.2e} of {np.abs(out[0]["dR"]).max():.2e}, numpy vs numba {d:.1e}', flush=True)
    assert d < 1e-4


def main():
    signal()
    mats = ['si', 'ox', 'poly']
    slot = lambda w: (lambda X, Y, g: np.abs(X - 80) < w / 2 + g)
    nx1 = lambda X, Y: (np.sign(X - 80), 0 * X)
    ops = [(3, 40, True), (2, 40, True)] * 2 + [(3, 40, False), (2, 40, False)]
    case('trench in oxide on Si', slot(80), nx1, [(2, 200, True)], mats, 160, 5, 1.0, 5.0, 400.0, 61, 0.1, 5.0)
    case('trench in poly / oxide films', slot(80), nx1, ops, mats, 160, 5, 1.0, 5.0, 400.0, 61, 0.1, 5.0)
    case('trench in poly / oxide films, 800 nm', slot(80), nx1, ops, mats, 160, 5, 1.0, 5.0, 800.0, 61, 0.1, 5.0)
    hole = lambda r: (lambda X, Y, g: np.hypot(X - 80, Y - 80) < r + g)
    nr = lambda X, Y: ((X - 80) / np.hypot(X - 80, Y - 80).clip(1e-9), (Y - 80) / np.hypot(X - 80, Y - 80).clip(1e-9))
    case('hole in oxide on Si', hole(50), nr, [(2, 200, True)], mats, 160, 160, 1.0, 5.0, 400.0, 121, 0.1, 5.0)
    case('hole in poly / oxide films', hole(50), nr, ops, mats, 160, 160, 1.0, 5.0, 400.0, 121, 0.1, 5.0)


if __name__ == '__main__':
    main()
