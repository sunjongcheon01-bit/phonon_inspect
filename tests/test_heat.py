"""Heat solver (phonon/heat.py) checks.

(1) Semi-infinite Si, absorbed energy exp(-z / 80 nm) at t = 0, adiabatic surface: the top-cell temperature against the
    exact solution  T(z, t) = T0/2 e^{a^2 D t} [e^{-a z} erfc(a sqrt(Dt) - z / 2 sqrt(Dt)) + e^{a z} erfc(a sqrt(Dt) + z / 2 sqrt(Dt))]
    in 1D and 3D (laterally uniform), and energy conservation (grid + substrate extension).
(2) 50 nm W on SiO2 on Si: 1D and 3D (laterally uniform) agree; a larger interface resistance keeps the heat in the
    film longer.
  python tests/test_heat.py
"""
import os
import sys
import time

import numpy as np
from scipy.special import erfc

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
from phonon import heat as H  # noqa: E402
from phonon import materials as M  # noqa: E402


def exact(z, t, a, D, T0=1.0):
    s = np.sqrt(D * t)
    return T0 / 2 * np.exp(a * a * D * t) * (np.exp(-a * z) * erfc(a * s - z / (2 * s)) + np.exp(a * z) * erfc(a * s + z / (2 * s)))


def case1():
    hz, nz, n = 5.0, 600, 3
    ids = np.ones((nz, n, n), np.uint8)
    z = (np.arange(nz) + 0.5) * hz
    T0 = np.exp(-z / 80.0)[:, None, None] * np.ones((1, n, n))
    m = M.get('si')
    D = m.kth / m.cv
    for dims in ('1d', '3d'):
        t0 = time.time()
        h = H.Heat(ids, ['si'], 5.0, 5.0, hz, T0, np.zeros(T0.shape, complex), dims=dims, R_int=0.0)
        r = h.run(2000.0, n_out=40)
        e = np.array([exact(2.5e-9, t * 1e-12, 1 / 80e-9, D) for t in r['t'][1:]])
        err = np.abs(r['top'][1:] - e).max() / e.max()
        cons = h.energy(grid_only=False) / h.E0
        print(f'(1) {dims}: top-cell T vs exact, max error {err:.3f} of T0; energy grid + extension / initial {cons:.4f}; '
              f'T(2 ns) {r["top"][-1]:.4f} (exact {e[-1]:.4f}) [{time.time() - t0:.1f} s]')


def case2():
    hz, n = 5.0, 3
    rows = [3] * 10 + [2] * 40 + [1] * 200                 # 50 nm W / 200 nm SiO2 / 1 um Si
    ids = np.array(rows, np.uint8)[:, None, None] * np.ones((1, n, n), np.uint8)
    T0 = np.where(ids == 3, 100.0, 0.0)
    out = {}
    for R in (0.0, 5e-9, 50e-9):
        for dims in ('1d', '3d'):
            h = H.Heat(ids, ['si', 'ox', 'w'], 5.0, 5.0, hz, T0, np.zeros(T0.shape, complex), dims=dims, R_int=R)
            out[(R, dims)] = h.run(12500.0, n_out=60)
    for R in (0.0, 5e-9, 50e-9):
        a, b = out[(R, '1d')], out[(R, '3d')]
        i1 = np.argmin(np.abs(a['t'] - 1000))
        print(f'(2) R_int {R * 1e9:.0f} m2K/GW: W top T at 1 ns {a["top"][i1]:.2f} K (3D {b["top"][i1]:.2f}), at 12.5 ns {a["top"][-1]:.2f} K; '
              f'heat left in the structure at 12.5 ns {100 * a["left"][-1]:.1f} % (3D {100 * b["left"][-1]:.1f} %)')


if __name__ == '__main__':
    case1()
    case2()
