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
Fields are synthesized on the voxel grid separably (x and y harmonics apart), which equals the optic engine's
point evaluation but costs ~nx*ny*sqrt(N) instead of nx*ny*N per row.
"""
import os
import sys

import numpy as np

from . import materials as M

from .structure import RunSums
from .paths import optic_repo  # noqa: E402
OPTIC_REPO = optic_repo()
_eng = os.path.join(OPTIC_REPO, 'engine')
if _eng not in sys.path:
    sys.path.insert(0, _eng)
from aos import rcwa as _rcwa, materials as _omat, lattice as _lat  # noqa: E402

# Studio material id -> optical DB id (same as optic_RCWA_inspect web/model/materials.js DEFAULT_MAP)
OPT_MAP = {'si': 'si', 'ox': 'sio2', 'sin': 'sin', 'gox': 'sio2', 'tin': 'tin', 'w': 'w', 'poly': 'psi', 'mold': 'sio2',
           'hk': 'hfo2', 'be': 'tin', 'te': 'tin', 'sige': 'sige', 'sacn': 'sin', 'ctn': 'sin', 'cu': 'cu',
           'sio2': 'sio2', 'polysi': 'psi', 'zro2': 'zro2', 'hfo2': 'hfo2', 'asi': 'asi', 'a-si': 'asi', 'asih': 'asi',
           'c': 'c', 'carbon': 'c', 'acl': 'c'}


def eps_of(mat, lam):
    """Optical permittivity: optical DB when mapped, else the phonon material table's n + ik."""
    o = OPT_MAP.get(mat.lower())
    if o:
        return complex(_omat.eps(o, lam))
    return complex(M.get(mat).n(lam)) ** 2


def pe_table(mats, lam):
    """d eps / d eta per material index (0 = void) at wavelength lam: materials.pe with the optical DB."""
    return np.array([0j] + [M.pe(M.get(m), lam, lambda w, m=m: eps_of(m, w)) for m in mats])


# Optical layer grouping: 0 = one RCWA layer per distinct voxel row (exact for the voxel structure); > 0 = consecutive
# rows whose pattern differs from the first row of the group in at most this fraction of the cells are solved as ONE
# layer (its middle row's pattern). A tapered contact makes every row distinct (hundreds of eigen-solves); grouping
# cuts that several-fold. Set per job from settings['optGroup'] (jobs.worker; each job is its own process).
GROUP_TOL = 0.0
GROUP_SKIP_NM = 0.0      # rows shallower than this stay exact (where the light is strong)
# presets of the page (settings['optGroup']): (tolerance, exact top in nm). Measured 2026-12-03 on a tapered W contact
# in SiO2 (radius 55 -> 35 nm over 1 um, 2.5 nm lateral, 400 nm, 121 orders; 86 distinct rows): 'fast' (2 %, top
# 150 nm exact) ~20 layers, R within 0.1 %, absorption / sensitivity depth profiles within 3.5 % (max) and ~4x faster;
# 'faster' (5 %, top 200 nm) ~25 % fewer still, profiles within ~5 %. Grouping the top too (where the light is)
# cost 10-25 % in the profiles.
GROUP_PRESETS = {0: (0.0, 0.0), 'fast': (0.02, 150.0), 'faster': (0.05, 200.0)}


def build_stack(ids, mats, W, D, hz, lam, extra_eps=None, ambient=None):
    """ids (nz, ny, nx) top first, without air rows above. Returns (Stack, layer runs [(k0, k1)])."""
    nz = ids.shape[0]
    runs = []
    k = 0
    tol = float(GROUP_TOL or 0.0)
    while k < nz:
        k1 = k + 1
        if tol > 0 and k * hz >= GROUP_SKIP_NM:     # rows whose pattern differs from the run's first row in at most tol of the cells (a taper)
            n = ids[k].size
            while k1 < nz and np.count_nonzero(ids[k1] != ids[k]) <= tol * n:
                k1 += 1
        else:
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

    # a grouped run is solved with its middle row's pattern (the fields are still evaluated row by row, with each
    # voxel's own material for absorption and sensitivity)
    layers = [{'d': (k1 - k0) * hz, 'key': key_of(ids[(k0 + k1 - 1) // 2])} for k0, k1 in runs[:-1]]
    sub = key_of(ids[runs[-1][0]])
    st = _rcwa.Stack([W, 0.0], [0.0, D], layers, sub, rasters, epsmap, ambient=1.0 if ambient is None else ambient)
    return st, runs


def orders(nx, ny, W, D, nharm):
    """Diffraction orders kept for an nx x ny voxel cell. A cell one voxel wide is uniform in that direction: only the
    orders along the other one exist (2D orders there made the matrices singular), at most what its voxels resolve."""
    if nx > 1 and ny > 1:
        return _lat.harmonics([W, 0.0], [0.0, D], int(nharm), False)
    n = min(int(nharm), 2 * ((max(nx, ny) - 1) // 4) + 1)
    mn = _lat.harmonics([W, 0.0], [0.0, D], n, True)                # (m, 0)
    return mn if ny == 1 else mn[:, ::-1].copy()


def _grid_eval(sol, nx, ny, hx, hy):
    """Exact field synthesis on the voxel-centre grid of a rectangular cell (a1 = [W, 0], a2 = [0, D]), normal
    incidence: exp(i k0 (Kx x + Ky y)) = exp(2 pi i m x / W) exp(2 pi i n y / D) is separable, so a field with
    coefficients c_mn is Ey @ C @ Ex^T. Same values as Solution.fields_at, far cheaper on large grids."""
    mn = np.asarray(sol.mn)
    W, D = nx * hx, ny * hy
    x, y = (np.arange(nx) + 0.5) * hx, (np.arange(ny) + 0.5) * hy
    mu, mi = np.unique(mn[:, 0], return_inverse=True)
    nu, ni = np.unique(mn[:, 1], return_inverse=True)
    Ex = np.exp(2j * np.pi * np.outer(x, mu) / W)            # (nx, nm)
    Ey = np.exp(2j * np.pi * np.outer(y, nu) / D)            # (ny, nn)

    def ev(c):                                                # c (N, npol) -> (ny, nx, npol)
        C = np.zeros((len(nu), len(mu), c.shape[1]), complex)
        C[ni, mi, :] = c
        return np.einsum('jmp,im->jip', np.einsum('jn,nmp->jmp', Ey, C), Ex)
    return ev


def _fields(sol, ev, z):
    """E (ny, nx, 3, npol) at depth z on the voxel grid, with the optic engine's normal-field correction."""
    a = sol.amplitudes(z)
    M = a['M']
    E = np.stack([ev(a['ex']), ev(a['ey']), ev(a['ez'])], axis=2)
    if M.mat is not None and M.mat.get('nfield') is not None:
        m = M.mat
        Dx = ev(m['exx'] @ a['ex'] + m['exy'] @ a['ey'])
        Dy = ev(m['eyx'] @ a['ex'] + m['eyy'] @ a['ey'])
        nxx, nxy, nyy = m['nfield']                           # raster [u = x, v = y] -> (ny, nx)
        cxx, cxy, cyy = nxx.T[..., None], nxy.T[..., None], nyy.T[..., None]
        eg = M.grid.T[..., None]
        Ex_, Ey_ = E[:, :, 0], E[:, :, 1]
        Etx, Ety = Ex_ - (cxx * Ex_ + cxy * Ey_), Ey_ - (cxy * Ex_ + cyy * Ey_)
        E[:, :, 0] = Etx + (cxx * Dx + cxy * Dy) / eg
        E[:, :, 1] = Ety + (cxy * Dx + cyy * Dy) / eg
    return E


def optical_maps(ids_pad, n_air, mats, hx, hy, hz, lam, nharm=121, pe_tab=None, verbose=True, extra_eps=None,
                 progress=None, mode='3d', keep_G=False, ambient=None):
    """Pump absorption and probe sensitivity on the padded grid used by the FDTD (n_air void rows on top).

    mode '3d': per-voxel arrays q (absorbed density, 1/nm), Wpe (complex: d(R)/R per unit d eps/d eta * eta, per
               nm^3) and Wif (per face k|k+1: d(R)/R per nm of u_z per nm^2), as the 3D FDTD needs.
    mode '1d': only what the laterally averaged run needs, per row: qm (absorbed power per material), runs / runq (the
               same per uninterrupted depth run, structure.depth_runs), qmax, Spe
               (sum of Wpe), Sif (sum of Wif) - no 3D arrays, so large cells stay light.
    Both: R, A (absorbed fraction), qsum, and for display the y-middle sections qsec, ssec (|Wpe|) and the
    profiles qprof (row mean of q), sprof (row sum of |Wpe|) with qmax, smax.
    pe_tab: d eps / d eta per material index (0 = void); default 2 n dn/deta from the phonon table."""
    nz, ny, nx = ids_pad.shape
    W, D = nx * hx, ny * hy
    st, runs = build_stack(ids_pad[n_air:], mats, W, D, hz, lam, extra_eps, ambient)
    mn = orders(nx, ny, W, D, nharm)
    import time as _t
    _t0 = _t.time()
    sol = _rcwa.solve(st, lam, 0.0, 0.0, mn, factor='nv')
    try:                    # this PC's speed for the page's estimates: eigen-solve time per distinct layer at 121 orders
        nd = len({l['key'] for l in st.layers if len(st.rasters.get(l['key'], {})) > 1})     # patterned layers
        if nd >= 3 and nharm >= 25:
            from . import cache as _Ca
            _Ca.record_speed(rcwa=(_t.time() - _t0) / nd * (121.0 / nharm) ** 3)
    except Exception:
        pass
    en = sol.energy()
    r = sol.rs_rp()                                         # [out][in] (npol,)
    rp = np.array([r[0][0], r[1][1]])                       # co-polarized s->s, p->p
    k0 = 2 * np.pi / lam
    A = W * D
    # incident from a medium of index na (buried window): the incident power per unit field is na times that in air,
    # so both the absorbed density per incident fluence and dr = (i k0 / 2 na) / A * integral d_eps E.E carry 1 / na
    na = float(np.sqrt(ambient).real) if ambient is not None else 1.0
    pref = (1j * k0 / 2) * 2 / A / na
    ev = _grid_eval(sol, nx, ny, hx, hy)
    epsv = np.array([1.0 + 0j] + [(extra_eps or {}).get(m) or eps_of(m, lam) for m in mats])
    if pe_tab is None:
        pe_tab = pe_table(mats, lam)
    full, nm1, jm = mode == '3d', len(mats) + 1, ny // 2
    out = dict(mode=mode, nx=nx, ny=ny, nz=nz)
    if full:
        q = np.zeros((nz, ny, nx), np.float32)
        Wpe = np.zeros((nz, ny, nx), np.complex64)
        Wif = np.zeros((nz, ny, nx), np.complex64)
        G = np.zeros((nz, ny, nx), np.complex128) if keep_G else None
    else:
        qm = np.zeros((nz, nm1))
        rs = RunSums(ids_pad)                                 # q summed over the columns of each depth run
        Spe = np.zeros(nz, complex)
        SpeM = np.zeros((nz, nm1), complex)                   # Spe split by material (coefficient-range estimate)
        Sif = np.zeros(nz, complex)
    qsec, ssec = np.zeros((nz, nx)), np.zeros((nz, nx))
    qprof, sprof = np.zeros(nz), np.zeros(nz)
    qmax = smax = 0.0
    share = np.zeros(nm1)                                      # |detection weight| per material (sensShare)
    for k in range(nz):
        if progress and k % 20 == 0:
            progress(k / nz)
        idk = ids_pad[k]
        E = _fields(sol, ev, (k - n_air + 0.5) * hz)
        e2 = np.sum(np.abs(E) ** 2, axis=2).mean(axis=-1)    # (ny, nx)
        ee = np.sum(E * E, axis=2)                            # (ny, nx, npol)
        qk = k0 * np.imag(epsv[idk]) * e2 / na
        Gk = pref * (ee / rp).mean(axis=-1)
        Wk = Gk * pe_tab[idk]
        aW = np.abs(Wk)
        qsec[k], ssec[k], qprof[k], sprof[k] = qk[jm], aW[jm], qk.mean(), aW.sum()
        share += np.bincount(idk.ravel(), weights=aW.ravel(), minlength=nm1)
        qmax, smax = max(qmax, float(qk.max())), max(smax, float(aW.max()))
        if full:
            q[k], Wpe[k] = qk, Wk
            if keep_G:
                G[k] = Gk
        else:
            rs.add(k, qk)
            qm[k] = np.bincount(idk.ravel(), weights=qk.ravel(), minlength=nm1)
            Spe[k] = Wk.sum()
            SpeM[k] = np.bincount(idk.ravel(), weights=Wk.real.ravel(), minlength=nm1) + 1j * np.bincount(idk.ravel(), weights=Wk.imag.ravel(), minlength=nm1)
    # faces between k and k+1 moving down by u (shifting-boundary perturbation, Johnson et al. PRE 65 066611):
    #   integral d_eps E.E dV -> u dA [ (eps_a - eps_b) E_t.E_t  -  (1/eps_a - 1/eps_b) D_z D_z ]
    # E_t and D_z = eps E_z are continuous; both are taken as the mean of the values just above and just below.
    for k in range(nz - 1):
        if np.array_equal(ids_pad[k], ids_pad[k + 1]):
            continue
        zf = (k + 1 - n_air) * hz
        ea, eb = epsv[ids_pad[k]], epsv[ids_pad[k + 1]]
        Fa, Fb = _fields(sol, ev, zf - 1e-6), _fields(sol, ev, zf + 1e-6)
        Et = 0.5 * (Fa[:, :, :2] + Fb[:, :, :2])                              # (ny, nx, 2, npol)
        Dz = 0.5 * (ea[..., None] * Fa[:, :, 2] + eb[..., None] * Fb[:, :, 2])  # (ny, nx, npol)
        w = (ea - eb)[..., None] * np.sum(Et * Et, axis=2) - (1 / ea - 1 / eb)[..., None] * Dz * Dz
        Wf = pref * (w / rp).mean(axis=-1)
        if full:
            Wif[k] = Wf
        else:
            Sif[k] = Wf.sum()
    Rm, Am = float(np.mean(en['R'])), float(np.mean(1 - en['R'] - en['T']))
    qsum = float((q.sum() if full else qm.sum()) * hx * hy * hz / A)
    if verbose:
        print(f'  RCWA λ={lam:.0f} nm, {len(mn)} harmonics, {len(st.layers)} layers ({len(st.rasters)} distinct), '
              f'{mode}: R={Rm:.3f}, absorbed in stack+sub={Am:.3f}, sum q dV/A on grid={qsum:.3f}', flush=True)
    out.update(lam=float(lam), mats=list(mats), sshare=share / (share[1:].sum() or 1.0), R=Rm, A=Am, qsum=qsum, r=rp, qsec=qsec, ssec=ssec, qprof=qprof, sprof=sprof, qmax=qmax, smax=smax)
    if full:
        out.update(q=q, Wpe=Wpe, Wif=Wif, G=G)
    else:
        out.update(rs.result(), qm=qm, Spe=Spe, SpeM=SpeM, Sif=Sif)
    return out
