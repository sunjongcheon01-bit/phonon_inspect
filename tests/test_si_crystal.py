"""Crystalline Si in the 3D run (fdtd.SI_CUT, materials.cubic).

  1 speeds of standing waves sideways in uniform Si (along x and along the diagonal, compiled and numpy kernels) against
    the Christoffel values of c11 165.6, c12 63.9, c44 79.5 GPa: '110' along x = '100' along the diagonal and back
  2 random noise stays bounded over 3000 steps at the unchanged time step, with and without attenuation
  3 laterally uniform films: the 3D signal does not depend on the direction and is that of the isotropic Si
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from phonon import fdtd as F, materials as M  # noqa: E402
from phonon.structure import Grid  # noqa: E402

H = 5.0
C11, C12, C44, RHO = 165.6e9, 63.9e9, 79.5e9, 2329.0


def sim(cut, nx, ny, nz, atten=0.0, numba=True, mats=('si',), ids=None):
    F.SI_CUT = cut
    ids = np.ones((nz, ny, nx), np.uint8) if ids is None else ids
    s = F.Sim(Grid(ids, list(mats), H, H, H, name='t'), atten=atten, sub_extra=0, sponge=50)
    s._nb = s._nb and numba
    return s


def quiet(s):
    for k in ('sxx', 'syy', 'szz'):
        getattr(s, k)[:] = 0
        if s.visc:
            s.el[k][:] = 0


def speed(cut, d, pol, numba):
    """Phase speed (m/s) of a standing wave along d (cells) polarised along pol, read in the middle of a thick block."""
    n = 48
    s = sim(cut, n, n if d[1] else 4, 170, numba=numba)
    quiet(s)
    x, y = np.arange(s.nx) + 0.0, np.arange(s.ny) + 0.0
    ph = lambda sx, sy: np.sin(2 * np.pi * (d[0] * (x[None, :] + sx) + d[1] * (y[:, None] + sy)) / n)
    pat = {'vx': pol[0] * ph(0.5, 0), 'vy': pol[1] * ph(0, 0.5), 'vz': pol[2] * ph(0, 0)}
    for k, p in pat.items():
        getattr(s, k)[:] = p
    a, m = [1.0], s.nz // 2
    while a[-1] > 0:                                             # first zero = a quarter period
        s.step()
        a.append(sum(float((getattr(s, k)[m] * p).sum()) for k, p in pat.items()) / sum(float((p * p).sum()) for p in pat.values()))
    # velocities live half a step after the stresses, which were zero at t = 0: the first update is half a step late
    t = (len(a) - 2 + a[-2] / (a[-2] - a[-1]) - 0.5) * s.dt
    return 2 * np.pi / (4 * t) / (2 * np.pi * np.hypot(*d) / (n * H * 1e-9))


def test_speeds():
    v = lambda c: np.sqrt(c / RHO)
    L110, T110 = v((C11 + C12) / 2 + C44), v((C11 - C12) / 2)
    L100, T100 = v(C11), v(C44)
    want = {('110', 0): (L110, T110), ('110', 1): (L100, T100), ('100', 0): (L100, T100), ('100', 1): (L110, T110)}
    for (cut, diag), (cl, ct) in want.items():
        d, q = ((1, 1), 2 ** -0.5) if diag else ((1, 0), 1.0)
        lon, tra = (q, q if diag else 0, 0), (-q if diag else 0, q, 0)
        for nb in (True, False):
            r = [speed(cut, d, p, nb) for p in (lon, tra, (0, 0, 1))]
            print(f'{cut} {"diagonal" if diag else "x"} {"numba" if nb else "numpy"}: ' + ', '.join(f'{a:.0f} ({b:.0f})' for a, b in zip(r, (cl, ct, v(C44)))))
            for a, b in zip(r, (cl, ct, v(C44))):
                assert abs(a / b - 1) < 0.01, (cut, diag, nb, a, b)


def test_stable():
    rng = np.random.default_rng(1)
    for cut in ('110', '100'):
        for atten in (0.0, 1.0):
            s = sim(cut, 24, 24, 40, atten)
            quiet(s)
            for k in ('vx', 'vy', 'vz'):
                getattr(s, k)[:] = rng.normal(size=s.vx.shape)
            top = 0.0
            for i in range(3000):
                s.step()
                if i % 100 == 0:
                    top = max(top, float(np.abs(s.vx).max()), float(np.abs(s.vz).max()))
            print(f'{cut} atten {atten}: largest velocity {top:.1f} (start ~4)')
            assert np.isfinite(top) and top < 20


def test_films():
    ids = np.full((100, 4, 4), 2, np.uint8)
    ids[:10] = 1
    r = {}
    for cut in ('iso', '110', '100'):
        s = sim(cut, 4, 4, 100, 1.0, mats=('w', 'si'), ids=ids)
        for _ in range(400):
            s.step()
        r[cut] = s.vz.copy()
    for cut in ('110', '100'):
        e = float(np.abs(r[cut] - r['iso']).max() / np.abs(r['iso']).max())
        print(f'uniform films {cut}: {e:.1e}')
        assert e < 1e-5


def test_table():
    si = M.get('si')
    assert abs(si.rho * si.vL ** 2 / C11 - 1) < 0.002 and abs(si.mu / C44 - 1) < 0.002
    # poly-Si: Voigt-Reuss-Hill average of the crystal; SiGe (25 % Ge): Ioffe NSM fits, cubic
    K, V, R = (C11 + 2 * C12) / 3, (C11 - C12 + 3 * C44) / 5, 5 * (C11 - C12) * C44 / (4 * C44 + 3 * (C11 - C12))
    G, p, g = (V + R) / 2, M.get('poly'), M.get('sige')
    assert abs(p.mu / G - 1) < 0.002 and abs((p.lam + 2 * p.mu) / (K + 4 * G / 3) - 1) < 0.002
    assert abs(g.rho * g.vL ** 2 / 156.5e9 - 1) < 0.002 and abs(M.cubic(g, '100')[0] / 60.0e9 - 1) < 0.002 and abs(g.mu / 76.4e9 - 1) < 0.002
    assert M.cubic(M.get('ox'), '110') == (M.get('ox').lam, 0.0) and M.cubic(si, 'iso') == (si.lam, 0.0)


if __name__ == '__main__':
    for f in (test_table, test_speeds, test_stable, test_films):
        f()
    print('OK')
