"""TiSiN, CoSi2, TiSi2, HfO2: speeds follow from the moduli they are taken from, and every table can be read by all their ids.

  python tests/test_materials.py
"""
import json
import os
import subprocess
import sys

import numpy as np
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from phonon import materials as M, optics_rcwa as O  # noqa: E402


def hill(c11, c12, c44):
    """Bulk and shear modulus of a polycrystal of cubic grains (mean of Voigt and Reuss)."""
    d = c11 - c12
    return (c11 + 2 * c12) / 3, ((d + 3 * c44) / 5 + 5 * d * c44 / (4 * c44 + 3 * d)) / 2


# the page's own search for the elastic values of a structure material
PAGE = """
import { registerHooks } from 'node:module'; import { pathToFileURL } from 'node:url'; import fs from 'node:fs';
const R = pathToFileURL(process.argv[1]).href; registerHooks({ resolve: (s, c, next) => next(s.startsWith('/optic/') ? R + '/vendor' + s : s, c) });
globalThis.Element ??= class {}; globalThis.addEventListener ??= () => {}; globalThis.document ??= { addEventListener() {}, createElement: () => ({ getContext: () => ({}) }) };
Object.defineProperty(globalThis, 'localStorage', { value: { getItem: () => null, setItem() {} } });
const { acKey } = await import(R + '/web/stageCell.js'), { materials, ids } = JSON.parse(fs.readFileSync(0, 'utf8'));
const app = { server: { materials }, P: { materials: [{ id: 'x1', name: 'HfO₂' }], phonon: { matKey: {} } } };
fs.writeSync(1, JSON.stringify(ids.map(i => acKey(app, i)))); process.exit(0);
"""


def optical_list():
    """A material picked from the optical list (id o_...) has its own optics, and elastic values when the table knows it."""
    sys.path.insert(0, os.path.join(ROOT, 'scripts'))
    import server
    want = {'o_tin': 'tin', 'o_sio2': 'ox', 'o_psi': 'poly', 'o_hfo2': 'hfo2', 'o_zro2': 'hk', 'hfo2': 'hfo2', 'zro2': 'hk', 'ild': 'ox', 'epi': 'si', 'o_ta': None, 'x1': 'hfo2'}
    r = subprocess.run(['node', '--input-type=module', '-e', PAGE, ROOT], input=json.dumps({'materials': server.material_table(), 'ids': list(want)}), capture_output=True, encoding='utf-8', timeout=60)
    assert r.returncode == 0, r.stderr
    got = json.loads(r.stdout.splitlines()[-1])
    print('page:', dict(zip(want, got)))
    assert got == list(want.values())
    for i, k in want.items():
        if i != 'x1':
            assert M.get(i).key == k if k else not M.has(i)
    from phonon.jobs import apply_materials
    from aos import materials as DB
    apply_materials({'o_zro2': {'key': 'hk'}, 'o_ta': {'key': 'w'}, 'x1': {'key': 'hfo2'}})
    for i, o in {'o_zro2': 'zro2', 'o_ta': 'ta', 'o_psi': 'psi', 'x1': 'hfo2', 'ild': 'sio2'}.items():
        assert O.eps_of(i, 400) == complex(DB.eps(o, 400)), i
    h = M.get('hfo2')
    print(f'hfo2: rho vL^2 {h.rho * h.vL ** 2 / 1e9:.0f} GPa (measured 248), Z {h.rho * h.vL / 1e6:.1f} MRayl; hk (ZrO2) Z {M.get("hk").rho * M.get("hk").vL / 1e6:.1f}')
    assert abs(h.rho * h.vL ** 2 / 248e9 - 1) < 0.005 and abs(h.vT / h.vL - ((1 - 2 * 0.29) / (2 * (1 - 0.29))) ** 0.5) < 1e-3
    assert all(abs(complex(O.eps_of('hfo2', w)) ** 0.5 - h.n(w)) < 2e-3 for w in (400, 800))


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
    assert {k for k in O.OPT_MAP if not M.has(k) and k[:2] != 'o_'} == set()      # every optical link has elastic values
    optical_list()


if __name__ == '__main__':
    main()
