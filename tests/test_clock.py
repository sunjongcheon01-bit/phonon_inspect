"""The time of the signals: a heated half space at rest against the exact motion of its surface, with the shift in time that fits best.

  python tests/test_clock.py
Until 2027-01-02 the first velocities got a whole step of acceleration instead of half a one and everything moved half a step too early.
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
from phonon import fdtd as F  # noqa: E402
from phonon.structure import Grid  # noqa: E402


def shift(dz, n, numba):
    """(steps too early, largest error in % of the final motion). Stress S exp(-z / d) at t = 0: the surface moves S d / (rho c^2) (1 - exp(-c t / d))."""
    os.environ['PHONON_NUMBA'] = '1' if numba else '0'
    s = F.Sim(Grid(np.ones((int(900 / dz), n, n), np.uint8), ['si'], 5, 5, dz), optics='simple', fluence=1.0, atten=0, sub_extra=0)
    assert bool(s._nb) == (numba and n > 1)
    S, d, k = 1e8, 60e-9, s.k_surf
    z = (np.arange(s.nz) - k + 0.5) * dz * 1e-9
    p = np.where(z > 0, -S * np.exp(-z / d), 0)[:, None, None]
    c13 = float(s.lam[k + 5, 0, 0]) / float(s.l2m[k + 5, 0, 0])
    s.szz[:], s.sxx[:], s.syy[:] = p, c13 * p, c13 * p
    rho = 1 / float(s.bz[k + 5, 0, 0])
    c = np.sqrt(float(s.l2m[k + 5, 0, 0]) / rho)
    u = []
    for _ in range(int(25e-12 / s.dt)):
        s.step()
        u.append(float(s.uz[s.k_top].mean()))
    u, t = np.array(u) * np.sign(u[-1]), (np.arange(len(u)) + 1) * s.dt
    top = S * d / (rho * c * c)
    e = lambda x: 100 * np.abs(u / top - 1 + np.exp(-c * np.maximum(t + x * s.dt, 0) / d)).max()
    x = np.linspace(-1, 1, 201)
    return x[int(np.argmin([e(v) for v in x]))], e(0)


if __name__ == '__main__':
    for how, n, nb in (('1D', 1, False), ('3D numpy', 4, False), ('3D numba', 4, True)):
        for dz in (5, 2.5):
            x, e = shift(dz, n, nb)
            print(f'{how}, dz {dz} nm: {x:+.2f} steps too early, error {e:.2f} %')
            # (in 3D the time step is half as long as the depth voxel allows, so the voxels' own error shows: it shrinks with dz)
            assert abs(x) < (0.05 if n == 1 else 0.15) and e < (0.3 if n == 1 else 0.5) * dz
