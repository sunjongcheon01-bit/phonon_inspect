"""Compiled 3D kernels (phonon/kernels.py, numba) against the numpy step: same structure, same optics maps, same
time step; compares dR/R(t), the strain profile record and the final fields, with and without attenuation.

  python tests/test_kernels.py
Expected (2026-11-15): relative differences ~1e-6 (float32 summation order), speed-up printed.
"""
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
from phonon import fdtd as F  # noqa: E402
from phonon import kernels as KN  # noqa: E402
from phonon.structure import Grid  # noqa: E402


def grid(n=32, h=5.0):
    X, Y = np.meshgrid((np.arange(n) + 0.5) * h, (np.arange(n) + 0.5) * h)
    hole = (X - n * h / 2) ** 2 + (Y - n * h / 2) ** 2 <= (0.3 * n * h) ** 2
    rows = []
    for i, m in enumerate([3, 2] * 4):
        pl = np.full((n, n), m, np.uint8)
        if i < 5:
            pl[hole] = 0
        rows += [pl] * 7
    rows += [np.full((n, n), 1, np.uint8)] * 60
    return Grid(np.array(rows), ['si', 'ox', 'poly'], h, h, h)


def run(g, numba, atten, optmaps, t_end):
    os.environ['PHONON_NUMBA'] = '1' if numba else '0'
    s = F.Sim(g, wl=400, optics='rcwa', nharm=49, atten=atten, optmaps=optmaps, fluence=1.0)
    assert s._nb == numba, 'kernel switch'
    t0 = time.time()
    r = s.run(t_end, progress=False)
    return s, r, time.time() - t0


def main():
    if not KN.AVAILABLE:
        print('numba not installed: nothing to compare')
        return
    g = grid()
    os.environ['PHONON_NUMBA'] = '0'
    om = F.Sim(g, wl=400, optics='rcwa', nharm=49).optmaps
    for atten in (0.0, 1.0):
        run(g, True, atten, om, 2)                                    # compile
        sA, rA, tA = run(g, False, atten, om, 150)
        sB, rB, tB = run(g, True, atten, om, 150)
        rel = lambda a, b: float(np.abs(np.asarray(a) - np.asarray(b)).max() / (np.abs(np.asarray(a)).max() or 1))
        print(f'atten {atten}: dR {rel(rA["dR"], rB["dR"]):.1e}  eta {rel(rA["eta"], rB["eta"]):.1e}  '
              f'uz {rel(sA.uz, sB.uz):.1e}  szz {rel(sA.szz, sB.szz):.1e}  vx {rel(sA.vx, sB.vx):.1e}  '
              f'| numpy {tA:.1f} s, numba {tB:.1f} s, x{tA / tB:.1f}')


if __name__ == '__main__':
    main()
