"""Supercell (phonon/supercell.py) checks on the stair-free OP example (K=10, U 0 -> 2):
  (1) N = 1, no spot: identical to the unit-cell 3D runs (array defect);
  (2) N = 3, uniform illumination: defect signal ~ array signal / 9 (weak multiple scattering between defects);
  (3) N = 3 with a spot: runs, reports the spot-weighted signal.

  node studio/studio2vox.mjs --project studio/projects/stairfree_OP.json --out out/sf_OP_K10.vox.json
  node studio/studio2vox.mjs --project studio/projects/stairfree_OP.json --set U=2 --out out/sf_OP_K10_U2.vox.json
  python tests/test_supercell.py
"""
import json
import os
import sys
import time

import numpy as np

ROOT = os.path.join(os.path.dirname(__file__), '..')
sys.path.insert(0, ROOT)
from phonon import fdtd as F  # noqa: E402
from phonon import supercell as S  # noqa: E402
from phonon.jobs import grid_from_vox, highpass  # noqa: E402

T_END = 300.0


def load(name):
    with open(os.path.join(ROOT, 'out', name)) as f:
        return grid_from_vox(json.load(f))


def peak_diff(rA, rB):
    t = np.asarray(rA['t'])
    a, b = highpass(t, np.asarray(rA['dR'])), highpass(t, np.asarray(rB['dR']))
    return float(np.abs(b - a).max()), float(np.abs(a).max())


def main():
    gA, gB = load('sf_OP_K10.vox.json'), load('sf_OP_K10_U2.vox.json')
    mA, mB = S.unit_maps(gA, 400, 400, 81), S.unit_maps(gB, 400, 400, 81)
    # (1) unit cells directly
    u = [F.Sim(g, optics='rcwa', optmaps=m, fluence=1.0) for g, m in ((gA, mA), (gB, mB))]
    ru = F.run_lockstep(u, T_END)
    d1, p1 = peak_diff(*ru)
    for N, spot in ((1, 0), (3, 0), (3, 1000)):
        t0 = time.time()
        sgA, sgB = S.grids(gA, gB, N)
        sims = [F.Sim(sgA, optics='rcwa', optmaps=S.super_maps(mA, None, N, gA, spot), fluence=1.0),
                F.Sim(sgB, optics='rcwa', optmaps=S.super_maps(mA, mB, N, gA, spot), fluence=1.0)]
        rs = F.run_lockstep(sims, T_END)
        d, p = peak_diff(*rs)
        extra = ''
        if N == 1:
            extra = f'  | vs unit cells: ref dR rel diff {np.abs(np.asarray(rs[0]["dR"]) - ru[0]["dR"]).max() / np.abs(ru[0]["dR"]).max():.1e}'
        print(f'N={N} spot={spot or "uniform"}: |B-A| max {d:.3e} (array {d1:.3e}, ratio {d / d1:.3f}; 1/N^2 = {1 / N ** 2:.3f})'
              f'  ref peak {p:.3e} (unit {p1:.3e}){extra}  [{time.time() - t0:.0f} s]')


if __name__ == '__main__':
    main()
