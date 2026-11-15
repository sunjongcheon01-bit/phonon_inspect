"""Buried depth window (fdtd.pad_ids / buried_factors) against the full structure.

Structure (1D, laterally uniform): Si overlayer d ~ 4 um / W 30 nm / Si 1 um; pump and probe 1300 nm (Si transparent,
absorbed only in W). Full model: the whole stack from the air surface (coherent: Fabry-Perot fringes of the thick Si);
averaged over overlayer thicknesses spanning one fringe period (average of dR = dR/R x R, divided by the average R)
= the incoherent result a ps pulse sees. Window
model: only the last 500 nm of Si above the W + below, info['over'] = the rest, top absorbing layer.
Compared before the up-going wave returns from the air surface (2 d / v later). Expected (2026-11-15): peak ratio ~1.09;
agreement while the generated pulse is inside the window (first ~50 ps for a 500 nm window part above the W); later the
full model keeps a Brillouin oscillation from the pulse travelling up through the thick Si, which the window's
absorbing top cuts off (make the window taller to keep it).

  python tests/test_buried.py
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
from phonon import fdtd as F  # noqa: E402
from phonon.jobs import highpass  # noqa: E402
from phonon.structure import Grid  # noqa: E402

HZ, WL, T_END = 5.0, 1300.0, 300.0


def stack(over_nm, win_nm=500):
    rows = [1] * int(win_nm / HZ) + [2] * 6 + [1] * 200        # Si window part / W 30 nm / Si 1 um
    return rows, over_nm


def run(rows, over=0.0):
    ids = np.array(rows, np.uint8)[:, None, None] * np.ones((1, 2, 2), np.uint8)
    g = Grid(ids, ['si', 'w'], 5.0, 5.0, HZ, info={'over': over})
    s = F.Sim(g, wl=WL, optics='rcwa', nharm=1, effective_1d=True, fluence=1.0)
    r = s.run(T_END, progress=False)
    t = np.asarray(r['t'])
    return t, np.asarray(r['dR']), s


def main():
    d = 4000.0
    n = 3.507                                                    # Si at 1300 nm
    period = WL / (2 * n)                                        # thickness change for one fringe
    rows_w, _ = stack(0)
    dRabs, Rs = [], []
    for k in range(8):
        extra = int(round((d + k * period / 8) / HZ))
        t, dr, s = run([1] * extra + rows_w)
        R = s.optmaps[0]['R']
        dRabs.append(dr * R)
        Rs.append(R)
    full_avg = np.mean(dRabs, axis=0) / np.mean(Rs)
    tw, dw, sw = run(rows_w, over=d)
    f = sw.optmaps[0]['buried']
    # the window's time zero is the same pump pulse (light crosses 4 um in 0.05 ps)
    a, b = highpass(t, full_avg), highpass(tw, dw)
    spread = np.std([highpass(t, x / np.mean(Rs)) for x in dRabs], axis=0).max() / np.abs(a).max()
    print(f'factors: T {f["T"]:.3f}, absorption {f["att"]:.3f}, pump x {f["pump"]:.3f}, detection x {f["det"]:.3f} '
          f'(R_top {f["Rtop"]:.3f}, R_window {f["Rwin"]:.3f}, R_total {f["Rtot"]:.3f})')
    print(f'peak |dR/R| full (fringe average) {np.abs(a).max():.3e}, window {np.abs(b).max():.3e}, ratio {np.abs(b).max() / np.abs(a).max():.3f}; '
          f'shape difference {np.abs(b - a).max() / np.abs(a).max():.3f} of peak; fringe-to-fringe spread of the full model {spread:.2f}; '
          f'mean R full {np.mean(Rs):.3f} vs window model R_total {f["Rtot"]:.3f}')
    for lo, hi in ((0, 50), (50, 300)):
        m = (t >= lo) & (t < hi)
        print(f'  {lo}-{hi} ps: max |window - full| = {np.abs(b - a)[m].max() / np.abs(a).max():.3f} of the full peak')


if __name__ == '__main__':
    main()
