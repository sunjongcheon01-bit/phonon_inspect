"""TiSiN, CoSi2, TiSi2: speeds follow from the moduli they are taken from, and every table can be read by all their ids.

  python tests/test_materials.py
"""
import os
import sys

import numpy as np
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from phonon import materials as M, optics_rcwa as O  # noqa: E402


def hill(c11, c12, c44):
    """Bulk and shear modulus of a polycrystal of cubic grains (mean of Voigt and Reuss)."""
    d = c11 - c12
    return (c11 + 2 * c12) / 3, ((d + 3 * c44) / 5 + 5 * d * c44 / (4 * c44 + 3 * d)) / 2


def main():
    E, nu = 320, 0.21
    src = {'tisin': (E / (3 * (1 - 2 * nu)), E / (2 * (1 + nu))), 'cosi2': hill(277, 222, 100), 'tisi2': (126, 103.1)}
    ids = {'tisin': 'tsn', 'cosi2': 'cosi', 'tisi2': 'tisi'}
    for k, (B, G) in src.items():
        m = M.get(k)
        vL, vT = ((B + 4 * G / 3) * 1e9 / m.rho) ** 0.5, (G * 1e9 / m.rho) ** 0.5
        n = [complex(O.eps_of(ids[k], w)) ** 0.5 for w in (400, 800)]
        print(f'{k}: vL {m.vL} (from B, G: {vL:.0f}), vT {m.vT} ({vT:.0f}); n + ik at 400, 800 nm {n[0]:.3f}, {n[1]:.3f}; Z {m.rho * m.vL / 1e6:.1f} MRayl')
        assert abs(m.vL / vL - 1) < 0.005 and abs(m.vT / vT - 1) < 0.005
        assert M.get(ids[k]) is m and O.OPT_MAP[k] == O.OPT_MAP[ids[k]] == k and M.hot(m) > 0
        assert all(abs(a - m.n(w)) < 2e-3 for a, w in zip(n, (400, 800)))          # the table's own n + ik is the optical DB's
        assert np.isfinite(O.pe_table([ids[k]], 400)).all() and m.lam > 0
    assert set(O.OPT_MAP) - {k for k in O.OPT_MAP if M.has(k)} == set()            # every optical link has elastic values


if __name__ == '__main__':
    main()
