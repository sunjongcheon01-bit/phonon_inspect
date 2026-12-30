"""An empty ball in oxide against the exact answer (ball.py): the size and time of what it sends back, wave ten radii long.

  python tests/test_void.py
Both programs left the edges at the inner corners of a void without shear stiffness until 2026-12-29: 1.47, 1.22, 1.12 x the exact size here
for a radius of 3, 5, 8 cells, then 1.15, 1.07, 1.03 x because the ball itself, drawn in whole cells, was 20, 5, 2 % too large. Now a cell that the
wall runs through counts for what it holds (phonon/mix.py).
"""
import os
import sys

import numpy as np

sys.path[:0] = [os.path.join(os.path.dirname(__file__), '..'), os.path.dirname(__file__)]
import ball  # noqa: E402
from phonon import fdtd as F  # noqa: E402
from phonon import materials as M  # noqa: E402
from phonon import mix as MX  # noqa: E402
from phonon.structure import Grid  # noqa: E402

A = 100e-9                                                       # radius (m); depth of the ball, where the wave starts, half the period, in radii
DEEP, START, HALF, END = 33, 16, 15, 22
MAT = M.get('ox')
vL, vT = MAT.vL, MAT.vT
TOL = {2: 0.05, 3: 0.04, 5: 0.05}


def wave(t):
    """Velocity the wave would have at the middle of the ball."""
    x = t * vL / A
    return np.exp(-(x / 4.33) ** 2) * np.cos(2 * np.pi * x / 10)


def points(n):
    """name: (component, cells to the side, cells down) from the middle of the ball, 3 radii away."""
    q = round(3 / 2 ** 0.5 * n)
    return {'back': ('z', 0, -3 * n), 'slanted': ('z', q, -q), 'aside': ('z', 3 * n, 0)}


def ball_cells(ids, n, s=8):
    """What the cells hold in 16ths, as web/mix.js has it: a quarter of a ball of n cells, its middle at depth DEEP n."""
    k0, m = (DEEP - 1) * n - 1, n + 1
    x, z = (np.arange(m * s) + 0.5) / s / n, (np.arange((2 * n + 2) * s) + 0.5) / s / n - 1 - 1 / n
    full = (z[:, None, None] ** 2 + x[:, None] ** 2 + x ** 2 >= 1).reshape(2 * n + 2, s, m, s, m, s).mean((1, 3, 5))
    q = np.round(full * 16).astype(int)
    mix = ids.astype(np.uint16)
    mix[k0:k0 + 2 * n + 2, :m, :m] = np.where(q == 0, 0, np.where(q == 16, 1, q + 1))
    return MX.settle(mix, np.array([[0, 0], [1, 0]] + [[v / 16, 0] for v in range(1, 16)]))


def run(n, hollow, shares=True):
    h, N, nz = A * 1e9 / n, HALF * n if hollow else 4, (DEEP + 6) * n
    ids = np.ones((nz, N, N), np.uint8)
    if hollow:
        x, z = (np.arange(N) + 0.5) / n, (np.arange(nz) + 0.5) / n - DEEP
        ids[z[:, None, None] ** 2 + x[:, None] ** 2 + x ** 2 < 1] = 0
    mix, parts = ball_cells(ids, n) if hollow and shares else (None, None)
    s = F.Sim(Grid(ids, ['ox'], h, h, h, mix=mix, parts=parts), optics='simple', atten=0)
    if hollow:
        s.mirror = (True, True)                                  # a quarter
    z = ((np.arange(s.nz) - s.k_surf + 0.5) / n - DEEP) * A      # of the cells; vz half a cell lower and half a step earlier
    t0 = -(DEEP - START) * A / vL
    s.szz[:] = (-MAT.rho * vL * wave(t0 - z / vL) * (np.arange(s.nz) >= s.k_surf))[:, None, None] * (s.l2m > 0)
    for q in (s.sxx, s.syy):
        q[:] = s.szz * (1 - 2 * (vT / vL) ** 2)
    s.vz[:] = (wave(t0 - s.dt / 2 - (z + A / n / 2) / vL) * (np.arange(s.nz) >= s.k_top))[:, None, None] * (s.bz > 0)
    out = {p: [] for p in points(n)}
    for _ in range(int((END * A / vL - t0) / s.dt)):
        s.step()
        for p, (_, i, k) in points(n).items():
            out[p].append(float(s.vz[s.k_surf + DEEP * n + k - 1, 0, min(i, N - 1)]))
    return t0 + (np.arange(len(out['back'])) + 0.5) * s.dt, out, s.dt


def compare(n):
    (t, b, dt), (_, o, _), h, out = run(n, True), run(n, False), A / n, {}
    g = np.arange(-4096, 4096) * dt / 2
    for p, (_, i, k) in points(n).items():
        s = np.array(b[p]) - o[p]
        e = ball.signal(wave(g), dt / 2, A, vL, vT, np.hypot((i + 0.5) * h, h / 2), k * h)[1]
        q = np.linspace(-0.5, 0.5, 501) * A / vL
        late = q[np.argmin([np.sum((np.interp(t - x, g, e) - s) ** 2) for x in q])]
        e = np.interp(t - late, g, e)
        out[p] = float(s @ e / (e @ e)), late * 1e12, float(np.abs(s - e).max() / np.abs(e).max())
    return out


def main():
    for n, tol in TOL.items():
        o = compare(n)
        print(f'radius {n} cells: ' + ', '.join(f'{p} {a:.2f} x the exact size, {l:+.1f} ps, shape {100 * d:.0f} % off' for p, (a, l, d) in o.items()))
        assert abs(o['back'][0] - 1) < tol


if __name__ == '__main__':
    main()
