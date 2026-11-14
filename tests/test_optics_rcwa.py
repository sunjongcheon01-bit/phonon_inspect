"""Check the first-order probe sensitivity and the pump absorption of phonon/optics_rcwa.py against exact RCWA.

  python tests/test_optics_rcwa.py
Cases: flat poly/ox film stack on Si, and a hole array (open holes through films):
  (1) a thin slab gets d_eps            -> predicted dR/R vs |r'|^2/|r|^2 - 1 from a re-solve
  (2) one horizontal interface moves (one voxel row changes material)
Expected (2026-11-12): slab ratio 1.00; flat face 1.47 at 1 nm (nonlinear near the R minimum), 1.08 at 0.25 nm;
buried face under holes 1.03; hole-bottom face 1.20 (corner singularity, stable from 81 to 161 harmonics).
  (3) sum q dV / A vs 1 - R - T
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
from phonon import optics_rcwa as O  # noqa: E402

NA = 2


def refl(ids, mats, hx, hy, hz, lam, extra=None, nharm=81):
    st, _ = O.build_stack(ids, mats, ids.shape[2] * hx, ids.shape[1] * hy, hz, lam, extra)
    mn = O._lat.harmonics(st.a1, st.a2, nharm, False)
    sol = O._rcwa.solve(st, lam, 0.0, 0.0, mn, factor='nv')
    r = sol.rs_rp()
    return np.array([abs(r[0][0]) ** 2, abs(r[1][1]) ** 2])


def case(name, ids, mats, h, hz, lam, slab, pert_mat, deps, move_row, nharm=81):
    pad = np.concatenate([np.zeros((NA,) + ids.shape[1:], ids.dtype), ids])
    om = O.optical_maps(pad, NA, mats, h, h, hz, lam, nharm=nharm, verbose=False, keep_G=True)
    R0 = refl(ids, mats, h, h, hz, lam, nharm=nharm)
    print(f'[{name}] R={om["R"]:.4f}  absorbed: 1-R-T={om["A"]:.4f}  sum q dV/A={om["qsum"]:.4f}')
    # (1) slab: every voxel of material pert_mat in rows slab gets eps + deps
    ids2 = ids.copy()
    sel = np.zeros(ids.shape, bool)
    sel[slab[0]:slab[1]] = ids[slab[0]:slab[1]] == mats.index(pert_mat) + 1
    ids2[sel] = len(mats) + 1
    e = O.eps_of(pert_mat, lam) + deps
    R1 = refl(ids2, mats + ['pert'], h, h, hz, lam, {'pert': e}, nharm=nharm)
    exact = np.mean(R1 / R0 - 1)
    selp = np.concatenate([np.zeros((NA,) + ids.shape[1:], bool), sel])
    pred = np.real(np.sum(om['G'][selp]) * deps * h * h * hz)
    print(f'   slab d_eps={deps}: exact dR/R={exact:+.4e}  predicted={pred:+.4e}  ratio={pred / exact:.3f}')
    # (2) interface: row move_row takes the material of the row above (the face below it moves down 1 voxel)
    ids3 = ids.copy()
    mask = np.ones(ids.shape[1:], bool)
    if isinstance(move_row, tuple):                 # (row, lateral mask): only part of the face moves
        move_row, mask = move_row
    ids3[move_row][mask] = ids[move_row - 1][mask]
    R3 = refl(ids3, mats, h, h, hz, lam, nharm=nharm)
    exact = np.mean(R3 / R0 - 1)
    k = move_row - 1 + NA                       # face between rows k and k+1 (padded index) moves down by hz
    pred = np.real(np.sum(om['Wif'][k][mask]) * hz * h * h)
    print(f'   face below row {move_row} moved +{hz} nm: exact dR/R={exact:+.4e}  predicted={pred:+.4e}  '
          f'ratio={pred / exact:.3f}')


def flat():
    mats = ['si', 'ox', 'poly']
    hz = 1.0
    rows = [3] * 35 + [2] * 35 + [3] * 35 + [2] * 35 + [1] * 60
    ids = np.array(rows, np.uint8)[:, None, None] * np.ones((1, 2, 2), np.uint8)
    case('flat OPOP/Si λ=400', ids, mats, 5.0, hz, 400.0, (40, 45), 'ox', 0.01 + 0.005j, 35, nharm=1)


def holes():
    mats = ['si', 'ox', 'poly']
    h, hz, n = 5.0, 1.0, 32
    X, Y = np.meshgrid((np.arange(n) + 0.5) * h, (np.arange(n) + 0.5) * h)
    hole = (X - 80) ** 2 + (Y - 80) ** 2 <= 50 ** 2
    rows = []
    films = [3, 2] * 6
    for i, m in enumerate(films):
        pl = np.full((n, n), m, np.uint8)
        if i < 4:
            pl[hole] = 0
        rows += [pl] * 35
    rows += [np.full((n, n), 1, np.uint8)] * 30
    ids = np.array(rows)
    case('holes: hole bottom 1 nm deeper', ids, mats, h, hz, 400.0, (175, 180), 'ox', 0.02 + 0.01j, (140, hole), nharm=81)
    case('holes: buried ox/poly face', ids, mats, h, hz, 400.0, (175, 180), 'ox', 0.02 + 0.01j, 210, nharm=81)


if __name__ == '__main__':
    flat()
    holes()
