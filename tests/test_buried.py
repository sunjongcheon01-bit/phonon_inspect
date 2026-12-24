"""Buried depth window (fdtd.pad_ids / buried_factors) against the full structure.

Structure (1D, laterally uniform): Si overlayer d ~ 4 um / W 30 nm / Si 1 um; pump and probe 1300 nm (Si transparent,
absorbed only in W).
Full model: the whole stack from the air surface, solved coherently for overlayer thicknesses covering one Fabry-Perot
fringe in single-voxel steps. A ps pulse in a thick wafer sees no fringes, and the pump's and the probe's are unrelated,
so the two are averaged SEPARATELY: <R dR/R per absorbed pump> x <absorbed pump> / <R>. (Averaging the product dR, as
this test did until 2026-12-24, ties the pump fringe to the probe fringe; with 8 thicknesses rounded to the voxel it
gave window / full = 1.22, and 1.09 before the photo-elastic coefficient became wavelength dependent on 2026-12-17.)
Window model: only the last 500 nm of Si above the W + below, info['over'] = the rest, top absorbing layer.

Expected (2026-12-24): window / full = 0.85, the same shape. The missing 15 % is the light bouncing inside the
overlayer, which the window model leaves out: with x = R_top R_window, pump 1 / (1 - x), detection 1 / (1 - x)^2.
Putting that back gives a ratio of 1.00. It is NOT put into the engine: in a real wafer (780 um) each round trip
arrives ~18 ps later, so it is a weak delayed copy, not a larger signal.
After ~50 ps the full model also has the Brillouin signal of the pulse travelling up through the overlayer, which the
window's absorbing top cuts off (make the window taller to keep it).

  python tests/test_buried.py
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
from phonon import cache as Ca  # noqa: E402
from phonon import fdtd as F  # noqa: E402
from phonon.jobs import highpass  # noqa: E402
from phonon.structure import Grid  # noqa: E402

HZ, WL, T_END = 5.0, 1300.0, 300.0
D_OVER = 4000.0
N_SI = 3.507                                                     # Si at 1300 nm
WINDOW = [1] * int(500 / HZ) + [2] * 6 + [1] * 200              # Si window part / W 30 nm / Si 1 um


def run(rows, over=0.0):
    ids = np.array(rows, np.uint8)[:, None, None] * np.ones((1, 2, 2), np.uint8)
    g = Grid(ids, ['si', 'w'], 5.0, 5.0, HZ, info={'over': over})
    s = F.Sim(g, wl=WL, optics='rcwa', nharm=1, effective_1d=True, fluence=1.0)
    r = s.run(T_END, progress=False)
    return np.asarray(r['t']), np.asarray(r['dR']), s.optmaps[0]


def main():
    # always solve the optics: the cache keeps maps with the window factors already applied, so a changed factor would
    # not be seen here
    Ca.load, Ca.save = (lambda k: None), (lambda k, v: None)
    nph = int(round(WL / (2 * N_SI) / HZ))                       # one fringe period in voxel steps
    dR, Rs, As = [], [], []
    for k in range(nph):
        t, d, o = run([1] * (int(round(D_OVER / HZ)) + k) + WINDOW)
        dR.append(d * o['R']); Rs.append(o['R']); As.append(o['A'])
    dR, Rs, As = np.array(dR), np.array(Rs), np.array(As)
    full = highpass(t, (dR / As[:, None]).mean(axis=0) * As.mean() / Rs.mean())

    tw, dw, o = run(WINDOW, over=D_OVER)
    f = o['buried']
    # same time zero (light crosses 4 um in 0.05 ps)
    win = np.interp(t, tw, highpass(tw, dw))
    x = f['Rtop'] * f['Rwin']
    Rtot = f['Rtop'] + f['T'] ** 2 * f['Rwin'] / (1 - x)         # reflection with every bounce
    bounced = win / (1 - x) ** 3 * f['Rtot'] / Rtot

    pk = np.abs(full).max()
    early, late = t < 50, t >= 50
    ratio = np.abs(win).max() / pk
    scale = float(full[early] @ win[early]) / float(full[early] @ full[early])
    shape = np.abs(win / scale - full)[early].max() / pk
    ratio_b = np.abs(bounced).max() / pk
    diff_b = np.abs(bounced - full)[early].max() / pk
    diff_l = np.abs(win - full)[late].max() / pk
    print(f'factors: T {f["T"]:.3f}, absorption {f["att"]:.3f}, pump x {f["pump"]:.3f}, detection x {f["det"]:.3f} '
          f'(R_top {f["Rtop"]:.3f}, R_window {f["Rwin"]:.3f}); {nph} overlayer thicknesses')

    bad = []

    def check(name, v, lo, hi):
        ok = bool(lo <= v <= hi)
        print(f'{name:58s} {v:8.4f}   [{lo}, {hi}]  {"OK" if ok else "FAIL"}')
        if not ok:
            bad.append(name)

    check('peak, window / full', ratio, 0.82, 0.88)
    check('0-50 ps shape difference (scaled to match)', shape, 0, 0.02)
    check('peak, window with overlayer bounces / full', ratio_b, 0.97, 1.03)
    check('0-50 ps difference, window with overlayer bounces', diff_b, 0, 0.03)
    check('50-300 ps difference (overlayer Brillouin signal missing)', diff_l, 0, 0.25)
    check('mean R with bounces, model / full', Rtot / Rs.mean(), 0.98, 1.02)
    assert not bad, 'outside the expected range: ' + ', '.join(bad)
    print('all passed')


if __name__ == '__main__':
    main()
