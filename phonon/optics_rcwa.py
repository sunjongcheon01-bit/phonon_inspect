"""Pump absorption and probe sensitivity from the optic_RCWA_inspect RCWA engine (engine/aos, imported read-only).

The voxel grid itself is turned into an RCWA stack: the W x D cell is the lattice cell, every run of identical
z-planes one layer (one-hot coverage rasters), the bottom run the semi-infinite substrate. Normal incidence, both
polarizations (s, p), fields |E_inc| = 1 in air.

Pump:  absorbed power density q = k0 Im(eps) |E|^2 (mean over s, p), per nm relative to the incident flux, so
       sum(q dV) / (cell area) = absorbed fraction.
Probe: first-order (Born / reciprocity) change of the specular amplitude for a permittivity change d_eps:
           dr_p = (i k0 / 2) (1 / A_cell) * integral( d_eps * E_p . E_p dV )          (exp(-i w t), z down)
       dR/R = 2 Re(dr_p / r_p), averaged over s, p. Two sources of d_eps:
         * strain (photo-elastic):   d_eps = (d eps / d eta_zz) * eta_zz         in every solid voxel
         * moving horizontal faces:  integral d_eps dV = (eps_above - eps_below) * u_z * dA   on every face between
           vertically adjacent voxels of different eps (top surface, film interfaces, hole bottoms).
       Side walls (u_x, u_y) and the anisotropy of the photo-elastic tensor are not included.
The prefactor is checked against exact RCWA re-solves in tests/test_optics_rcwa.py.
"""
import os
import sys

import numpy as np

from . import materials as M

OPTIC_REPO = os.environ.get('OPTIC_REPO', 'C:/Github/optic_RCWA_inspect')
_eng = os.path.join(OPTIC_REPO, 'engine')
if _eng not in sys.path:
    sys.path.insert(0, _eng)
from aos import rcwa as _rcwa, materials as _omat, lattice as _lat  # noqa: E402

# Studio material id -> optical DB id (same as optic_RCWA_inspect web/model/materials.js DEFAULT_MAP)
OPT_MAP = {'si': 'si', 'ox': 'sio2', 'sin': 'sin', 'gox': 'sio2', 'tin': 'tin', 'w': 'w', 'poly': 'psi', 'mold': 'sio2',
           'hk': 'hfo2', 'be': 'tin', 'te': 'tin', 'sige': 'sige', 'sacn': 'sin', 'ctn': 'sin', 'cu': 'cu',
           'sio2': 'sio2', 'polysi': 'psi', 'zro2': 'zro2', 'hfo2': 'hfo2'}


def eps_of(mat, lam):
    """Optical permittivity: optical DB when mapped, else the phonon material table's n + ik."""
    o = OPT_MAP.get(mat.lower())
    if o:
        return complex(_omat.eps(o, lam))
    return complex(M.get(mat).n(lam)) ** 2


def build_stack(ids, mats, W, D, hz, lam, extra_eps=None):
    """ids (nz, ny, nx) top first, without air rows above. Returns (Stack, layer runs [(k0, k1)])."""
    nz = ids.shape[0]
    runs = []
    k = 0
    while k < nz:
        k1 = k + 1
        while k1 < nz and np.array_equal(ids[k1], ids[k]):
            k1 += 1
        runs.append((k, k1))
        k = k1
    rasters, keys, epsmap = {}, {}, {'_air': 1.0 + 0j}
    for m in mats:
        epsmap[m] = (extra_eps or {}).get(m) or eps_of(m, lam)

    def key_of(plane):
        h = plane.tobytes()
        if h in keys:
            return keys[h]
        key = f'p{len(keys)}'
        cov = {}
        for q, m in enumerate(mats):
            c = (plane.T == q + 1).astype(float)              # [u = x, v = y]
            if c.any():
                cov[m] = c
        if not cov:
            cov = {'_air': np.ones(plane.T.shape)}
        rasters[key] = cov
        keys[h] = key
        return key

    layers = [{'d': (k1 - k0) * hz, 'key': key_of(ids[k0])} for k0, k1 in runs[:-1]]
    sub = key_of(ids[runs[-1][0]])
    st = _rcwa.Stack([W, 0.0], [0.0, D], layers, sub, rasters, epsmap)
    return st, runs


def optical_maps(ids_pad, n_air, mats, hx, hy, hz, lam, nharm=121, pe_tab=None, verbose=True, extra_eps=None, progress=None):
    """Per-voxel maps on the padded grid used by the FDTD (n_air void rows on top).

    Returns dict: q (absorbed density, 1/nm), Wpe (complex, d(R)/R per unit (d eps/d eta * eta) per nm^3),
    Wif (complex, per face k|k+1: d(R)/R per nm of u_z per nm^2), R, A (absorbed fraction), eps (per voxel).
    pe_tab: d eps / d eta per material id index (0 = void); default 2 n dn/deta from the phonon table."""
    nz, ny, nx = ids_pad.shape
    W, D = nx * hx, ny * hy
    st, runs = build_stack(ids_pad[n_air:], mats, W, D, hz, lam, extra_eps)
    mn = _lat.harmonics(st.a1, st.a2, int(nharm), False)
    sol = _rcwa.solve(st, lam, 0.0, 0.0, mn, factor='nv')
    en = sol.energy()
    r = sol.rs_rp()                                         # [out][in] (npol,)
    rp = np.array([r[0][0], r[1][1]])                       # co-polarized s->s, p->p
    k0 = 2 * np.pi / lam
    X, Y = np.meshgrid((np.arange(nx) + 0.5) * hx, (np.arange(ny) + 0.5) * hy)   # (ny, nx)
    xs, ys = X.ravel(), Y.ravel()
    epsv = np.array([1.0 + 0j] + [(extra_eps or {}).get(m) or eps_of(m, lam) for m in mats])
    eps = epsv[ids_pad]
    q = np.zeros((nz, ny, nx), np.float32)
    G = np.zeros((nz, ny, nx), np.complex128)               # mean_p (i k0 / 2) E_p.E_p / r_p * 2 / A
    A = W * D
    for k in range(nz):
        if progress and k % 20 == 0:
            progress(k / nz)
        z = (k - n_air + 0.5) * hz
        E = sol.fields_at(z, xs, ys, which=('E',))['E']     # (P, 3, npol)
        e2 = np.sum(np.abs(E) ** 2, axis=1).mean(axis=1)
        ee = np.sum(E * E, axis=1)                          # (P, npol)
        q[k] = (k0 * np.imag(eps[k]).ravel() * e2).reshape(ny, nx)
        G[k] = ((1j * k0 / 2) * (ee / rp[None, :]).mean(axis=1) * 2 / A).reshape(ny, nx)
    if pe_tab is None:
        pe_tab = np.array([0j] + [2 * np.sqrt(eps_of(m, lam)) * M.get(m).dndeta for m in mats])
    Wpe = G * pe_tab[ids_pad]
    # faces between k and k+1 moving down by u (shifting-boundary perturbation, Johnson et al. PRE 65 066611):
    #   integral d_eps E.E dV -> u dA [ (eps_a - eps_b) E_t.E_t  -  (1/eps_a - 1/eps_b) D_z D_z ]
    # E_t and D_z = eps E_z are continuous; both are taken as the mean of the values just above and just below.
    Wif = np.zeros_like(G)
    pref = (1j * k0 / 2) * 2 / A
    for k in np.nonzero(np.any(eps[:-1] != eps[1:], axis=(1, 2)))[0]:
        zf = (k + 1 - n_air) * hz
        ea, eb = eps[k].ravel(), eps[k + 1].ravel()
        Fa = sol.fields_at(zf - 1e-6, xs, ys, which=('E',))['E']
        Fb = sol.fields_at(zf + 1e-6, xs, ys, which=('E',))['E']
        Et = 0.5 * (Fa[:, :2] + Fb[:, :2])                                   # (P, 2, npol)
        Dz = 0.5 * (ea[:, None] * Fa[:, 2] + eb[:, None] * Fb[:, 2])         # (P, npol)
        tt = np.sum(Et * Et, axis=1)
        w = (ea - eb)[:, None] * tt - (1 / ea - 1 / eb)[:, None] * Dz * Dz
        Wif[k] = (pref * (w / rp[None, :]).mean(axis=1)).reshape(ny, nx)
    Rm, Am = float(np.mean(en['R'])), float(np.mean(1 - en['R'] - en['T']))
    qsum = float(q.sum() * hx * hy * hz / A)
    if verbose:
        print(f'  RCWA λ={lam:.0f} nm, {len(mn)} harmonics, {len(st.layers)} layers ({len(st.rasters)} distinct): '
              f'R={Rm:.3f}, absorbed in stack+sub={Am:.3f}, sum q dV/A on grid={qsum:.3f}', flush=True)
    return dict(q=q, Wpe=Wpe.astype(np.complex64), Wif=Wif.astype(np.complex64), R=Rm, A=Am, qsum=qsum, eps=eps,
                r=rp, sol=sol, G=G)
