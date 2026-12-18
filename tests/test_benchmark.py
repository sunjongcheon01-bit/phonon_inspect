"""Benchmarks against literature and textbook results (1D, the same code path as the page's 1D run).
  python tests/test_benchmark.py            (a few seconds; prints a table, exit code 1 if a case is out of tolerance)

What these can check: arrival times, Brillouin frequencies, interface reflection - the kinematics, the acoustic
impedances and the optical (RCWA) detection chain. What they cannot: absolute dR/R and the photo-elastic / thermal
coefficients (no amplitude data could be obtained); those stay with the uncertainty shown on the page.

  B1  Brillouin oscillation in SiO2 (1 um on Si), probe 400 nm: f = 2 n v / lambda = 43.9 GHz; measured ~44 GHz
      (silica, 400 nm probe: Optical tracking of picosecond coherent phonon pulse focusing, Light Sci. Appl. 2016)
  B2  Brillouin oscillation in Si, probe 800 nm: 2 n v / lambda = 77.8 GHz (n 3.69, v[100] 8433 m/s)
  B3  Brillouin oscillation in Si, probe 400 nm: 2 n v / lambda ~ 236 GHz; ~250 GHz expected / up to 300 GHz at
      395 nm reported in reviews of time-domain Brillouin scattering in Si (dies out within ~20 ps: absorption)
  B4  Al film 112 nm on Si: first echo at 2 d / v = 35 ps (v 6420 m/s; measured Al echo at the expected 35 ps,
      Picosecond ultrasonics with miniaturized semiconductor lasers, arXiv 2001.07431)
  B5  W film 100 nm on Si: successive echoes 2 d / v = 38.3 ps apart, amplitude ratio = |r| = |Z_W - Z_Si| /
      (Z_W + Z_Si) = 0.674 (acoustic impedances 100.7 / 19.6 MRayl; run lossless, atten 0: with the W attenuation
      estimate the round trip lowers it by ~6 %)
  B6  attenuation in Si: decay of the 800 nm Brillouin oscillation relative to a lossless run = acoustic alpha(78 GHz).
      Model alpha = 1.2e4 /m (f / 100 GHz)^2 = 7.3e3 /m; measured c-Si (Daly et al. 2009, values not yet checked
      against the paper: 74 /cm at 20, 87 at 50,
      119 at 100 GHz) interpolates to ~1.0e4 /m at 78 GHz. Reported, not failed (the f^2 law is a known limit).
"""
import os
import sys

import numpy as np

ROOT = os.path.join(os.path.dirname(__file__), '..')
sys.path.insert(0, ROOT)
from phonon import fdtd as F  # noqa: E402
from phonon import optics_rcwa as O  # noqa: E402
from phonon.structure import Grid  # noqa: E402

F.ELECTRONIC = True


def run(layers, wl, t_end, hz=1.0, atten=1.0):
    """layers: [(material, thickness nm)] top to bottom; the last continues as the substrate."""
    rows = []
    for i, (m, d) in enumerate(layers):
        rows += [i + 1] * int(round(d / hz))
    ids = np.array(rows, np.uint8).reshape(-1, 1, 1)
    g = Grid(ids, [m for m, _ in layers], 10.0, 10.0, hz, name='bench')
    s = F.Sim(g, wl=wl, optics='rcwa', nharm=1, effective_1d=True, fluence=1.0, atten=atten)
    r = s.run(t_end, progress=False)
    return np.asarray(r['t']), np.asarray(r['dR'])


def ac(t, x, ps=10.0):
    """Acoustic part: minus a running mean over ps."""
    n = max(3, int(round(ps / (t[1] - t[0]))))
    k = np.ones(n) / n
    return x - np.convolve(np.pad(x, (n // 2, n - 1 - n // 2), mode='edge'), k, mode='valid')


def peak_freq(t, x, t0, t1):
    sel = (t >= t0) & (t <= t1)
    y = x[sel] - x[sel].mean()
    y = y * np.hanning(len(y))
    n = 16 * len(y)
    S = np.abs(np.fft.rfft(y, n))
    f = np.fft.rfftfreq(n, (t[1] - t[0]) * 1e-12) / 1e9
    S[f < 5] = 0
    i = int(np.argmax(S))
    return float(f[i])


def period_crossings(t, x, t0, t1):
    """Mean period from the zero crossings of x in [t0, t1] (for a quickly decaying oscillation)."""
    sel = (t >= t0) & (t <= t1)
    tt, y = t[sel], x[sel]
    z = [tt[i] - y[i] * (tt[i + 1] - tt[i]) / (y[i + 1] - y[i]) for i in range(len(y) - 1) if y[i] * y[i + 1] < 0]
    if len(z) < 3:
        return float('nan')
    return 2 * float(np.mean(np.diff(z)))


def nreal(m, wl):
    return float(np.sqrt(complex(O.eps_of(m, wl))).real)


def main():
    out, ok_all = [], True

    def rec(name, got, want, tol, src, hard=True):
        nonlocal ok_all
        dev = (got - want) / want
        ok = abs(dev) <= tol
        if hard and not ok:
            ok_all = False
        out.append((name, got, want, dev, tol, 'OK' if ok else ('FAIL' if hard else 'note'), src))

    # B1 SiO2 Brillouin (pulse launched at the Si interface travels up through the oxide)
    t, d = run([('ox', 1000), ('si', 1500)], 400, 170, hz=2.0)
    f = peak_freq(t, ac(t, d, 40), 15, 165)
    want = 2 * nreal('ox', 400) * 5968 / 400e-9 / 1e9
    rec('B1 SiO2 Brillouin 400 nm (GHz)', f, want, 0.03, 'theory 2nv/λ; measured ~44 GHz (silica, 400 nm)')
    # B2 Si Brillouin 800 nm
    t, d = run([('si', 6000)], 800, 400, hz=2.0)
    a = ac(t, d, 30)
    f = peak_freq(t, a, 20, 390)
    rec('B2 Si Brillouin 800 nm (GHz)', f, 2 * nreal('si', 800) * 8433 / 800e-9 / 1e9, 0.03, 'theory 2nv/λ (n from optical DB)')
    # B6 acoustic attenuation at the Brillouin frequency: the same run without attenuation divides out the optical
    # decay and the source shape (a plain envelope fit was biased by the deep 800 nm source reaching the absorbing
    # layer at the bottom of the grid; 2026-12-18)
    from scipy.signal import hilbert
    t0, d0 = run([('si', 6000)], 800, 400, hz=2.0, atten=0.0)
    sel = (t > 40) & (t < 380)
    a0 = np.interp(t, t0, ac(t0, d0, 30))                      # lossless run on the same times (its time step differs)
    ratio = np.abs(hilbert(a[sel])) / np.abs(hilbert(a0[sel]))
    alpha = -np.polyfit(t[sel] * 1e-12, np.log(ratio), 1)[0] / 8433                 # 1/m, amplitude
    want = 1.2e4 * (f / 100) ** 2
    rec('B6 Si acoustic attenuation at f_B (1/m), model', alpha, want, 0.03, 'model alpha100 (f/100 GHz)² (internal check)')
    rec('B6 Si acoustic attenuation at f_B (1/m), vs measured', alpha, 1.0e4, 0.25, 'Daly et al. 2009 (interpolated, unchecked): f² law under-damps at 78 GHz', hard=False)
    # B3 Si Brillouin 400 nm (decays in ~20 ps)
    t, d = run([('si', 1500)], 400, 60, hz=0.5)
    T = period_crossings(t, ac(t, d, 6), 3, 30)
    rec('B3 Si Brillouin 400 nm (GHz)', 1000 / T, 2 * nreal('si', 400) * 8433 / 400e-9 / 1e9, 0.05, 'theory 2nv/λ; ~250 GHz expected (reviews)')
    # B4 Al echo
    t, d = run([('al', 112), ('si', 1500)], 800, 120, hz=1.0)
    a = ac(t, d, 20)
    sel = (t > 22) & (t < 50)
    te = float(t[sel][np.argmax(np.abs(a[sel]))])
    rec('B4 Al 112 nm first echo (ps)', te, 2 * 112 / 6.42, 0.06, 'measured at expected 2d/v = 35 ps (arXiv 2001.07431)')
    # B5 W echoes and the interface reflection
    t, d = run([('w', 100), ('si', 1500)], 400, 140, hz=0.5, atten=0.0)    # lossless: the ratio is |r| alone
    a = ac(t, d, 20)
    T1 = 2 * 100 / 5.22
    pk = []
    for k in (1, 2):
        sel = (t > k * T1 - 8) & (t < k * T1 + 8)
        i = np.argmax(np.abs(a[sel]))
        pk.append((float(t[sel][i]), float(a[sel][i])))
    rec('B5 W 100 nm echo spacing (ps)', pk[1][0] - pk[0][0], T1, 0.05, 'theory 2d/v')
    zw, zs = 19300 * 5220, 2329 * 8433
    rec('B5 W/Si echo amplitude ratio (lossless)', abs(pk[1][1] / pk[0][1]), abs(zw - zs) / (zw + zs), 0.02, 'theory |r| = |Zw−Zs|/(Zw+Zs)')

    print(f"{'case':44s} {'simulated':>11s} {'expected':>11s} {'dev':>7s} {'tol':>5s}  result  source")
    for name, got, want, dev, tol, res, src in out:
        print(f'{name:44s} {got:11.4g} {want:11.4g} {100 * dev:6.1f}% {100 * tol:4.0f}%  {res:6s}  {src}')
    return ok_all


if __name__ == '__main__':
    sys.exit(0 if main() else 1)
