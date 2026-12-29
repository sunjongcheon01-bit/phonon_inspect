"""The waves against the exact answer for films, and with open holes for stability (borders and free surface fixed 2026-12-29).

  python tests/test_exact.py
1. W, SiO2, SiN on silicon, the surface pressed for a moment (2 to 8 GHz): its movement against the exact one of the layers. The program has
   no press, only a stress that is there at the start: the same stress straight down everywhere is in balance but at the free surface, which
   is a press switched on at once; folded with how the moment of pressing rises and falls it gives the movement. No time is fitted.
   Before: 42, 22, 11 % off with cells of 10, 5, 2.5 nm.
2. a W film on SiO2 rings with the period of its thickness. Before: as if 1.2 cells thicker.
3. random noise in W and oxide with open holes stays bounded in the structure, compiled and numpy kernels, with and without attenuation
4. the absorbing layer goes quiet and stays so in 3D for 9000 steps. Before: a false wave grew in it 200-fold every 1500 steps
"""
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
from phonon import fdtd as F  # noqa: E402
from phonon import kernels as KN  # noqa: E402
from phonon import materials as M  # noqa: E402
from phonon.structure import Grid  # noqa: E402


def sim(layers, h, **k):
    mats, rows = [], []
    for m, t in layers:
        if m not in mats:
            mats.append(m)
        rows += [mats.index(m) + 1] * int(round(t / h))
    return F.Sim(Grid(np.array(rows, np.uint8).reshape(-1, 1, 1), mats, h, h, h), optics='simple', f32=False, atten=0, **k)


def start(s, szz):
    s.sxx[:] = 0
    s.syy[:] = 0
    s.szz[:] = szz


def exact(f, films, sub):
    """Surface velocity per unit pressure of films (material, m) on a half space."""
    m = M.get(sub)
    Z = np.full(len(f), m.rho * m.vL, complex)
    for name, d in reversed(films):
        m = M.get(name)
        z, T = m.rho * m.vL, np.tan(2 * np.pi * f / m.vL * d)
        Z = z * (Z + 1j * z * T) / (z + 1j * Z * T)
    return 1 / Z


def pressed_films():
    films, end = [('w', 400), ('ox', 600), ('sin', 200)], 1e-9
    fc, tau = 5e9, math.sqrt(math.log(2)) / (math.pi * 3e9)
    t0, dc = 5 * tau, math.exp(-(math.pi * tau * fc) ** 2)
    press = lambda t: 1e6 * np.exp(-((t - t0) / tau) ** 2) * (np.cos(2 * np.pi * fc * (t - t0)) - dc) / (1 - dc)
    n, dt = 1 << 18, 1e-13
    c = np.arange(n) * dt
    U = np.cumsum(np.fft.irfft(np.fft.rfft(press(c)) * exact(np.fft.rfftfreq(n, dt), [(m, d * 1e-9) for m, d in films], 'si'), n)) * dt
    off = []
    for h in (10, 5, 2.5):
        # the absorbing layer is not in balance: too far away to be heard
        s = sim(films + [('si', 400)], h, sponge=1500.0, sub_extra=9000.0 * (end + t0) * 1e9)
        start(s, -1.0 * (s.l2m > 0))                              # 1 Pa
        r = s.run((end + t0) * 1e12, rec_ps=0.5, progress=False)
        t = np.arange(len(r['t'])) * (r['t'][1] - r['t'][0]) * 1e-12
        u = -np.convolve(np.gradient(press(t), t), r['us'])[:len(t)] * t[1]
        e, m = np.interp(t, c, U), t > t0 + 2.2 * tau
        off.append(np.abs(u - e)[m].max() / np.abs(e[m]).max())
    print('1. pressed films: ' + ', '.join(f'{100 * x:.1f} %' for x in off) + ' off the exact movement with cells of 10, 5, 2.5 nm')
    assert off[0] < 0.03 and off[2] < 0.01


def film_rings():
    d, want = 200, 2 * 200 / M.get('w').vL * 1e3
    out = []
    for h in (10, 5, 2.5):
        s = sim([('w', d), ('ox', 100)], h, sub_extra=400.0, sponge=600.0)
        z = (np.arange(s.nz) - s.k_surf + 0.5) * h
        start(s, np.where((z > 0) & (z < 60), -1e6 * np.sin(np.pi * z / 60) ** 2, 0)[:, None, None])
        r = s.run(200, rec_ps=0.05, progress=False)
        t, v = r['t'], np.gradient(r['us'], r['t'])
        m, per = (t > 50) & (t < 110), np.linspace(65, 90, 2501)
        c = [abs(v[m] @ (w := np.interp(t[m] + p, t, v))) / np.linalg.norm(w) for p in per]
        out.append((per[int(np.argmax(c))] / want - 1) * d / h)
    print('2. 200 nm W film rings as if ' + ', '.join(f'{x:+.2f}' for x in out) + ' cells thicker with cells of 10, 5, 2.5 nm')
    assert max(map(abs, out)) < 0.35


def holes_stable():
    n, rng = 12, np.random.default_rng(1)
    ids = np.full((40, n, n), 2, np.uint8)
    ids[:, 6:] = 1                                               # W beside oxide
    ids[:30, 2:5, 2:5] = 0                                       # an open hole in the oxide, one in the W, a cavity
    ids[:25, 8:11, 7:10] = 0
    ids[32:36, 5:8, 5:8] = 0
    for nb in (True, False) if KN.AVAILABLE else (False,):
        for atten in (0, 3.0):
            s = F.Sim(Grid(ids, ['w', 'ox'], 5.0, 5.0, 5.0), optics='simple', f32=False, atten=atten)
            s._nb = nb
            solid = s.l2m > 0
            for k in ('sxx', 'syy', 'szz'):
                a = 1e6 * rng.standard_normal(solid.shape) * solid
                getattr(s, k)[:] = a
                if s.visc:
                    s.el[k][:] = a
            top = []
            for q in range(6):
                for _ in range(500 if nb else 100):
                    s.step()
                top.append(float(np.abs(s.vz[:s.nz - s.nsp]).max()))
            print(f"3. open holes, {'compiled' if nb else 'numpy'}, attenuation x{atten:g}: largest speed {top[0]:.3g} .. {top[-1]:.3g} m/s")
            assert np.isfinite(top).all() and top[-1] < 1.5 * top[0]


def absorber_quiet():
    n, rng = 16, np.random.default_rng(1)
    ids = np.full((40, n, n), 2, np.uint8)
    y, x = np.mgrid[:n, :n] - 7.5
    ids[:30][:, x ** 2 + y ** 2 < 16] = 1
    ids[30:] = 3
    for atten in (0, 1.0):
        s = F.Sim(Grid(ids, ['w', 'ox', 'si'], 5.0, 5.0, 5.0), optics='simple', atten=atten)
        solid = s.l2m > 0
        for k in ('sxx', 'syy', 'szz'):
            a = 1e6 * rng.standard_normal(solid.shape) * solid
            getattr(s, k)[:] = a
            if s.visc:
                s.el[k][:] = a
        top = []
        for q in range(6 if KN.AVAILABLE else 1):
            for _ in range(1500 if KN.AVAILABLE else 100):
                s.step()
            top.append(float(np.abs(s.vz[s.nz - s.nsp:]).max()))
        print(f'4. absorbing layer, attenuation x{atten:g}: largest speed ' + ', '.join(f'{x:.2g}' for x in top) + ' m/s every 1500 steps')
        assert top[-1] <= top[0]


if __name__ == '__main__':
    pressed_films()
    film_rings()
    holes_stable()
    absorber_quiet()
