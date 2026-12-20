"""Structure model sent by the browser, decoded into an rcwa.Stack at a given wavelength.

model = {
  a1, a2: lattice vectors (nm), oneD: bool,
  layers: [{d, key}] top to bottom, substrate: key,
  rasters: {key: {nu, nv, cov: {studioMat: base64 uint8 (nu*nv, u fastest... see below)}}},
  matmap: {studioMat: opticalMat}, custom: {opticalMat: {lam, n, k}} (optional)
}
Raster bytes are row-major over (v, u): byte index j * nu + i is pixel (u = i, v = j), value 0..255 = coverage.
"""
import base64

import numpy as np

from . import materials
from .rcwa import Stack


def decode_rasters(model):
    out = {}
    for key, r in model['rasters'].items():
        nu, nv = int(r['nu']), int(r['nv'])
        cov = {}
        for mat, b in r['cov'].items():
            a = np.frombuffer(base64.b64decode(b), dtype=np.uint8).astype(float) / 255.0
            cov[mat] = a.reshape(nv, nu).T.copy()        # -> [u, v]
        out[key] = cov
    return out


def epsmap(model, lam):
    mm, custom = model.get('matmap', {}), model.get('custom')
    mats = {m for r in model['rasters'].values() for m in r['cov']}
    return {m: materials.eps(mm.get(m) or m, lam, custom) for m in mats}


def stack(model, lam, rasters=None):
    rasters = rasters if rasters is not None else decode_rasters(model)
    return Stack(model['a1'], model['a2'], model['layers'], model['substrate'], rasters, epsmap(model, lam),
                 one_d=bool(model.get('oneD')))


def b64f(a):
    return base64.b64encode(np.ascontiguousarray(a, dtype='<f4').tobytes()).decode()
