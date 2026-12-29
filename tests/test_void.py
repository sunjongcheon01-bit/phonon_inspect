"""An empty ball in oxide against the exact answer (ball.py): the size and time of what it sends back, wave ten radii long.

  python tests/test_void.py
Both programs left the edges at the inner corners of a void without shear stiffness until 2026-12-29: 1.47, 1.22, 1.12 x the exact size here
for a radius of 3, 5, 8 cells. What is left is mostly the ball itself, drawn cell by cell: 20, 5, 2 % too large.
"""
import os
import sys

import numpy as np

sys.path[:0] = [os.path.join(os.path.dirname(__file__), '..'), os.path.dirname(__file__)]
import ball  # noqa: E402
from phonon import fdtd as F  # noqa: E402
from phonon import materials as M  # noqa: E402
from phonon.structure import Grid  # noqa: E402

A = 100e-9                                                       # radius (m); depth of the ball, where the wave starts, half the period, in radii
DEEP, START, HALF, END = 33, 16, 15, 22
MAT = M.get('ox')
vL, vT = MAT.vL, MAT.vT
TOL = {3: 0.18, 5: 0.09, 8: 0.06}


def wave(t):
    """Velocity the wave would have at the middle of the ball."""
    x = t * vL / A
    return np.exp(-(x / 4.33) ** 2) * np.cos(2 * np.pi * x / 10)


def points(n):
    """name: (component, cells to the side, cells down) from the middle of the ball, 3 radii away."""
    q = round(3 / 2 ** 0.5 * n)
    return {'back': ('z', 0, -3 * n), 'slanted': ('z', q, -q), 'aside': ('z', 3 * n, 0)}


def run(n, hollow):
    h, N, nz = A * 1e9 / n, HALF * n if hollow else 4, (DEEP + 6) * n
    ids = np.ones((nz, N, N), np.uint8)
    if hollow:
        x, z = (np.arange(N) + 0.5) / n, (np.arange(nz) + 0.5) / n - DEEP
        ids[z[:, None, None] ** 2 + x[:, None] ** 2 + x ** 2 < 1] = 0
    s = F.Sim(Grid(ids, ['ox'], h, h, h), optics='simple', atten=0)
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
