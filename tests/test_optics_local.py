"""Local thin-film optics (phonon/optics_local.py) against full RCWA on wide cells, where it should hold.

Structure: 1 um SiO2 on Si with a W-filled hole (diameter = pitch / 2) through the oxide; pitch 1.6 and 3.2 um.
Compares reflectance, absorbed fraction and the absorption depth profile (the pump side). The detected signal is
NOT compared: RCWA detects the specular order only, the local model all orders (what an objective collects once
the pitch is several wavelengths), so they differ by design.
Expected (2026-11-15): absorption profile difference 38 % at 1.6 um, 18 % at 3.2 um (edges matter less as the pitch
grows); R within 0.02-0.06.
  python tests/test_optics_local.py
"""
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
from phonon import fdtd as F  # noqa: E402
from phonon.jobs import highpass  # noqa: E402
from phonon.structure import Grid  # noqa: E402


def grid(pitch, dx, hz=5.0, t_ox=1000, t_si=500):
    n = int(round(pitch / dx))
    X, Y = np.meshgrid((np.arange(n) + 0.5) * dx, (np.arange(n) + 0.5) * dx)
    hole = (X - pitch / 2) ** 2 + (Y - pitch / 2) ** 2 <= (pitch / 4) ** 2
    top = np.where(hole, 3, 2).astype(np.uint8)            # 3 = W, 2 = ox
    rows = [top] * int(t_ox / hz) + [np.ones((n, n), np.uint8)] * int(t_si / hz)
    return Grid(np.array(rows), ['si', 'ox', 'w'], dx, dx, hz)


def main():
    for pitch, dx, wl in ((1600, 20, 400), (1600, 20, 800), (3200, 40, 400)):
        g = grid(pitch, dx)
        M = int(np.ceil(1.5 * pitch / wl)) + 2
        nh = (2 * M + 1) ** 2
        res = {}
        for name, loc in (('RCWA', False), ('local', True)):
            t0 = time.time()
            s = F.Sim(g, wl=wl, optics='rcwa', nharm=nh, effective_1d=True, fluence=1.0, optlocal=loc)
            r = s.run(300, progress=False)
            p = s.optmaps[0]
            res[name] = (p['R'], p['qsum'], p['qprof'], highpass(np.asarray(r['t']), np.asarray(r['dR'])), time.time() - t0)
        (R0, A0, q0, d0, t0), (R1, A1, q1, d1, t1) = res['RCWA'], res['local']
        prof = np.abs(q1 - q0).sum() / np.abs(q0).sum()
        sig = np.abs(d1 - d0).max() / np.abs(d0).max()
        print(f'pitch {pitch} nm, dx {dx}, λ {wl} ({nh} orders): R RCWA {R0:.4f} / local {R1:.4f}; absorbed {A0:.4f} / {A1:.4f}; '
              f'absorption profile diff {prof:.3f}; dR/R(t) max diff {sig:.3f} of peak | {t0:.0f} s vs {t1:.0f} s')


if __name__ == '__main__':
    main()
