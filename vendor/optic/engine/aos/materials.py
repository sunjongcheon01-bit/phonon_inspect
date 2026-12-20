"""Optical constants: n, k tables on a 1 nm grid (data/nk.json from scripts/build_materials.py) plus
user-supplied tables. Permittivity eps = (n + ik)^2 with Im eps >= 0 for absorbing media (e^{-i w t})."""
import json
import os

import numpy as np

import sys

# project root (data/ lives there); in the single-file program the bundled files are unpacked to sys._MEIPASS
ROOT = getattr(sys, '_MEIPASS', None) or os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
_DB = None


def db():
    global _DB
    if _DB is None:
        with open(os.path.join(ROOT, 'data', 'nk.json'), encoding='utf-8') as f:
            d = json.load(f)
        lams = d['lam0'] + d['dlam'] * np.arange(d['count'])
        _DB = {'lams': lams, 'mats': {k: (np.array(v['n']), np.array(v['k'])) for k, v in d['mats'].items()}}
    return _DB


def lam_range():
    L = db()['lams']
    return float(L[0]), float(L[-1])


def nk(mat, lam, custom=None):
    """Complex index n + ik of an optical material id at wavelength lam (nm). 'air' / None -> 1.
    custom: { id: { lam: [...], n: [...], k: [...] } } overrides the built-in table."""
    if not mat or mat == 'air':
        return 1.0 + 0j
    if custom and mat in custom:
        c = custom[mat]
        return complex(np.interp(lam, c['lam'], c['n']), np.interp(lam, c['lam'], c['k']))
    D = db()
    if mat not in D['mats']:
        raise KeyError(f'알 수 없는 광학 재료: {mat}')
    n, k = D['mats'][mat]
    return complex(np.interp(lam, D['lams'], n), np.interp(lam, D['lams'], k))


def eps(mat, lam, custom=None):
    return nk(mat, lam, custom) ** 2
