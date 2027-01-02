"""Elastic-wave FDTD for picosecond laser ultrasonics on a voxel grid.

Velocity-stress staggered grid (Virieux), 2nd order, in SI units (lengths converted from nm). Isotropic materials, except
crystalline Si and SiGe in 3D runs: cubic, (001) surface, x along <110> or <100> (SI_CUT, materials.cubic).
  * x, y periodic (the grid is one period / supercell of the array)
  * top: void cells (air) above the surface -> stress-free surface (vacuum formalism; also inside open holes)
  * bottom: substrate extended and damped by a sponge layer (absorbing)
Generation: instantaneous photo-thermal stress sigma_ii = -gamma * dT (dT from the absorbed pump energy per incident
fluence, RCWA or local thin-film optics), plus electronic (deformation-potential) stress in Si-type layers and hot-
electron spreading in metals when ELECTRONIC is on. 'simple' optics (Beer-Lambert per column) is kept for tests.
Detection (optics='rcwa'): dR/R = Re[ sum Dpe * eta_zz + sum Dif * u_z ] + side walls, Dpe from the probe field and the
photo-elastic coefficient per wavelength (materials.pe), Dif from moving horizontal interfaces; the side
walls add sum Ds * u_x (u_y) over the vertical faces in 3D runs (SIDEWALL; not in the averaged 1D run nor with local
thin-film optics). Of the strain only eta_zz enters (no in-plane strain). gamma, the deformation potentials and dn/deta are approximate,
so absolute dR/R carries their uncertainty; shapes and timing are reliable.
Stability: the viscous (Kelvin-Voigt) update is explicit; large attenuation with small dz can diverge - the run stops
with FloatingPointError when the signal is no longer finite.

A 1D effective-medium run is the same solver on a 1 x 1 lateral grid with laterally averaged properties.
"""
import os
import time
from dataclasses import replace

import numpy as np

from . import kernels as KN
from . import materials as M
from . import mix as MX

NM = 1e-9
# Electronic (deformation-potential) generation in Si-type semiconductors (materials.ELEC): set per job from
# settings['elec'] (jobs.worker; each job is its own process). Off keeps the purely thermal source.
ELECTRONIC = False
# Motion of the side walls (u_x, u_y) in the 3D signal. Off only to compare with results before 2026-12-26.
SIDEWALL = True
# Direction of the cell's x (and y) axis in crystalline Si and SiGe: '110' (chip edges of an ordinary (001) wafer), '100', or
# 'iso' (the isotropic crystals used before 2026-12-28, for comparison). Set per job from settings['siCut'].
SI_CUT = '110'
SPONGE_RATE = 5e11       # 1/s, absorbing-layer damping rate at its deepest cell (see _setup)
CARRIER_T = 10e-12        # carrier diffusion during the generation: depth smoothing over sqrt(D * CARRIER_T)


def _spread(a, L_rows):
    """Gaussian spreading (sigma L_rows) along axis 0 of ONE uninterrupted depth run of a material. Reflecting ends:
    diffusion that cannot leave the layer, so energy is conserved and a uniform layer stays uniform. Linear, so columns
    with the same run may be summed first (the 1D run) and give exactly the mean of the 3D columns.
    Until 2026-12-24 all rows of a material were smoothed as one body: carriers crossed the oxide between separate
    poly-Si layers (OP stack: up to 25 % of the signal peak)."""
    if L_rows < 0.3:
        return a
    from scipy.ndimage import gaussian_filter1d
    return gaussian_filter1d(a, L_rows, axis=0, mode='reflect')


def _pe_tab(mats, wl):
    """d eps / d eta per material index (0 = void) at the probe wavelength (materials.pe, optical DB when present)."""
    try:
        from .optics_rcwa import pe_table
        return pe_table(mats, wl)
    except Exception as e:                       # without the optical DB: the table constants (Si family off by ~4x)
        import warnings
        warnings.warn(f'photo-elastic coefficients from the material table (optical DB unavailable: {e})')
        return np.array([0j] + [M.pe(M.get(m), wl) for m in mats])


def _check_finite(v, t):
    if not np.isfinite(v):
        raise FloatingPointError(f'계산이 불안정해져 값이 비정상적으로 커졌습니다(발산, {t * 1e12:.0f} ps 부근). 감쇠 배율을 줄이거나 '
                                 '깊이 복셀 dz를 키우세요 (감쇠가 큰 재료에서 dz가 작으면 이런 일이 생길 수 있습니다).')


def _props(grid, wl, probe_wl=None):
    mats = [M.get(m) for m in grid.mats]
    n = len(mats) + 1
    tab = lambda f, void: np.array([void] + [f(m) for m in mats])
    return dict(
        rho=tab(lambda m: m.rho, 0.0), lam=tab(lambda m: m.lam, 0.0), mu=tab(lambda m: m.mu, 0.0),
        c13=tab(lambda m: M.cubic(m, SI_CUT)[0], 0.0), D=tab(lambda m: M.cubic(m, SI_CUT)[1], 0.0),
        gamma=tab(lambda m: m.gamma, 0.0), vL=tab(lambda m: m.vL, 0.0), cv=tab(lambda m: m.cv, 1.0),
        # Kelvin-Voigt relaxation time: amplitude attenuation alpha(f) = alpha100 (f / 100 GHz)^2 = w^2 tau / (2 v)
        tau=tab(lambda m: 2 * m.vL * m.alpha100 / (2 * np.pi * 100e9) ** 2, 0.0),
        eg=tab(lambda m: M.elec(m)[0], 0.0), deh=tab(lambda m: M.elec(m)[1], 0.0),
        ldiff=tab(lambda m: np.sqrt(M.elec(m)[2] * 1e-4 * CARRIER_T) * 1e9, 0.0),     # nm
        lhot=tab(lambda m: M.hot(m), 0.0),                                            # nm (metals)
        nidx=np.array([1.0 + 0j] + [m.n(wl) for m in mats]), pe=_pe_tab(grid.mats, probe_wl or wl))


def pad_ids(grid, n_air=3, sub_extra=300.0, sponge=250.0):
    """The padded FDTD grid (and the row of its top surface). Normal: n_air void rows above (free surface). Buried
    window (grid.info['over'] > 0: the grid is a depth window under `over` nm of the material of its top row): instead
    `sponge` worth of rows of that material with an absorbing layer (waves leave upwards into the thick overlayer)."""
    ids, hz = grid.ids, grid.hz
    nsub = int(round(sub_extra / hz))
    if buried(grid):
        top = int(round(sponge / hz))
        return np.concatenate([np.repeat(ids[:1], top, axis=0), ids, np.repeat(ids[-1:], nsub, axis=0)]), top
    return np.concatenate([np.zeros((n_air,) + ids.shape[1:], ids.dtype), ids, np.repeat(ids[-1:], nsub, axis=0)]), n_air


def pad_mix(grid, *a):
    """Grid.mix padded like pad_ids, with whole cells (rows 1.. n of the table are the materials alone)."""
    out, top = pad_ids(grid, *a)
    out = out.astype(grid.mix.dtype)
    out[top:top + len(grid.mix)] = grid.mix
    return out


def cut_rows(grid, ids_pad, top):
    """Rows that the light sees in parts, at the real height of the films (mix.layers), on the padded grid; None: whole rows."""
    if grid.mix is None:
        return None
    mix = ids_pad.astype(grid.mix.dtype)
    mix[top:top + len(grid.mix)] = grid.mix
    return MX.layers(ids_pad, mix, grid.parts)


def buried(grid):
    return float((grid.info or {}).get('over') or 0) > 0


def over_material(grid):
    top = grid.ids[0]
    if not np.all(top == top.flat[0]) or top.flat[0] == 0:
        raise ValueError('시작 깊이에 재료가 두 가지 이상 있습니다. 시작 깊이를 위쪽의 두꺼운 층(예: Si 기판) 안으로 옮겨 주세요')
    return grid.mats[int(top.flat[0]) - 1]


def buried_factors(grid, wl, R_win):
    """Light through the overlayer (thickness d = info['over'], material of the window's top row), normal incidence,
    incoherent (a ps pulse is shorter than the thick layer): T at the top surface, Beer-Lambert absorption a = exp(-alpha
    d). Pump reaching the window = T a. Measured reflection = R_top + T^2 a^2 R_win, so a relative change of the
    window's reflection is diluted by fdet = T^2 a^2 R_win / that."""
    from .optics_rcwa import eps_of
    m = over_material(grid)
    n = np.sqrt(eps_of(m, wl))
    Rt = float(abs((n.real - 1) / (n.real + 1)) ** 2)
    T = 1 - Rt
    a = float(np.exp(-4 * np.pi * n.imag / wl * float(grid.info['over'])))
    Rtot = Rt + T * T * a * a * R_win
    return {'mat': m, 'n': complex(n), 'Rtop': Rt, 'T': T, 'att': a, 'pump': T * a, 'det': T * T * a * a * R_win / Rtot,
            'Rwin': R_win, 'Rtot': Rtot, 'over': float(grid.info['over'])}


def _scale_buried(grid, maps, wl, role):
    """In place: pump quantities x (T a), probe quantities x fdet (role 'pump', 'probe' or 'both')."""
    f = buried_factors(grid, wl, maps['R'])
    if role in ('pump', 'both'):
        k = f['pump']
        for key in ('q', 'qm', 'runq', 'qsec', 'qprof'):
            if maps.get(key) is not None:
                maps[key] = maps[key] * k
        maps['qmax'] *= k; maps['qsum'] *= k; maps['A'] *= k
    if role in ('probe', 'both'):
        k = f['det']
        for key in ('Wpe', 'Wif', 'Spe', 'SpeM', 'Sif', 'Wsx', 'Wsy', 'ssec', 'sprof'):
            if maps.get(key) is not None:
                maps[key] = maps[key] * k
        maps['smax'] *= k
    maps['buried'] = f
    maps['Rwin'], maps['R'] = maps['R'], f['Rtot']
    return maps


def rcwa_maps(ids_pad, n_air, grid, pump_wl, probe_wl, nharm=121, progress=None, mode='3d', local=False):
    """(pump, probe) optical maps on the padded grid; one RCWA solve when the wavelengths are equal.
    mode '1d': per-row summaries only (no 3D arrays) for laterally averaged runs.
    local: thin-film optics per voxel column (optics_local; cells much wider than the wavelength).
    Buried window (see pad_ids): light comes in from the overlayer material, then buried_factors.
    Results are cached on disk (phonon/cache.py) under a key of everything they depend on."""
    from . import cache as Ca
    from . import optics_rcwa as O
    k, cut = None, cut_rows(grid, ids_pad, n_air)
    try:
        eps = [(O.eps_of(m, pump_wl), O.eps_of(m, probe_wl)) for m in grid.mats]
        kf = lambda md: Ca.key(ids_pad, n_air, grid, eps, float(pump_wl), float(probe_wl), int(nharm), md, bool(local),
                               float(O.GROUP_TOL), float(O.GROUP_SKIP_NM), [complex(v) for v in O.pe_table(grid.mats, probe_wl)], *([Ca.digest(cut)] if cut else []))
        k = kf(mode)
        hit = Ca.load(k)
        if hit is None and mode == '1d':
            # the full 3D maps of the same structure and settings (e.g. from "optics only" or a 3D run) give the row
            # summaries exactly (optics_local.summarize) - no second RCWA solve
            h3 = Ca.load(kf('3d'))
            if h3 is not None:
                from .optics_local import summarize
                s0 = summarize(h3[0], ids_pad, len(grid.mats))
                hit = (s0, s0) if h3[1] is h3[0] else (s0, summarize(h3[1], ids_pad, len(grid.mats)))
        if hit is not None:
            Ca.HITS += 1
            if Ca.NOTE:
                Ca.NOTE('광학: 저장된 결과 사용')
            if progress:
                progress(1.0)
            return hit
    except Exception:
        k = None
    pump, probe = _rcwa_maps(ids_pad, n_air, grid, pump_wl, probe_wl, nharm, progress, mode, local, cut)
    if buried(grid):
        if pump is probe:
            _scale_buried(grid, pump, pump_wl, 'both')
        else:
            _scale_buried(grid, pump, pump_wl, 'pump')
            _scale_buried(grid, probe, probe_wl, 'probe')
    if k:
        Ca.save(k, (pump, probe))
    return pump, probe


def _rcwa_maps(ids_pad, n_air, grid, pump_wl, probe_wl, nharm, progress, mode, local, cut=None):
    from .optics_rcwa import optical_maps, eps_of
    same = probe_wl == pump_wl
    amb = (lambda wl: complex(eps_of(over_material(grid), wl).real)) if buried(grid) else (lambda wl: None)
    if local:
        from .optics_local import local_maps, summarize
        pp = (lambda f: progress(f if same else f / 2)) if progress else None
        pump = local_maps(ids_pad, n_air, grid.mats, grid.hx, grid.hy, grid.hz, pump_wl, pp, ambient=amb(pump_wl), cut=cut)
        probe = pump if same else local_maps(ids_pad, n_air, grid.mats, grid.hx, grid.hy, grid.hz, probe_wl,
                                             (lambda f: progress(0.5 + f / 2)) if progress else None, ambient=amb(probe_wl), cut=cut)
        if mode == '1d':
            n = len(grid.mats)
            pump, probe = (summarize(pump, ids_pad, n),) * 2 if same else (summarize(pump, ids_pad, n), summarize(probe, ids_pad, n))
        return pump, probe
    pp = (lambda f: progress(f if same else f / 2)) if progress else None
    pump = optical_maps(ids_pad, n_air, grid.mats, grid.hx, grid.hy, grid.hz, pump_wl, nharm, progress=pp, mode=mode, ambient=amb(pump_wl), cut=cut)
    probe = pump if same else optical_maps(ids_pad, n_air, grid.mats, grid.hx, grid.hy, grid.hz, probe_wl, nharm, ambient=amb(probe_wl),
                                           progress=(lambda f: progress(0.5 + f / 2)) if progress else None, mode=mode, cut=cut)
    return pump, probe


class Sim:
    def __init__(self, grid, wl=400.0, n_air=3, sub_extra=300.0, sponge=250.0, effective_1d=False, cfl=0.8,
                 f32=True, optics='simple', probe_wl=None, nharm=121, optmaps=None, atten=1.0, progress=None,
                 fluence=None, optlocal=False):
        """optics: 'simple' (Beer-Lambert + laterally averaged Born detection) or 'rcwa' (pump |E|^2 Im eps and
        probe E.E sensitivity from optic_RCWA_inspect, incl. moving interfaces). optmaps: precomputed
        (pump, probe) maps from optics_rcwa.optical_maps to share between the 3D and 1D runs.
        atten: scale of the material attenuation (Kelvin-Voigt, alpha ∝ f^2); 0 = lossless."""
        self.grid, self.wl = grid, wl
        self.walls = []                                         # moving side walls: (velocity field, face indices, weights, u)
        probe_wl = probe_wl or wl
        hz = grid.hz
        self.nsp = int(round(sponge / hz))
        n_pad = n_air
        ids, n_air = pad_ids(grid, n_air, sub_extra, sponge)
        self.buried = buried(grid)
        self.nsp_top = n_air if self.buried else 0              # absorbing layer at the top of a buried window
        self.k_surf = n_air
        self.k_top = n_air if self.buried else n_air - 1        # row of uz that is the surface itself (uz lies below its cell)
        self.ids = ids
        self._fill = None                                        # filled share of the surface cells, when some are shared
        P = _props(grid, wl, probe_wl)
        mix = None if grid.mix is None else pad_mix(grid, n_pad, sub_extra, sponge)
        T = None if mix is None else MX.table(grid.parts, P)
        if mix is not None and not effective_1d:
            self._fill = T['fill'][mix[self.k_surf]].astype(np.float32)
        dt_ = np.float32 if f32 else np.float64
        self.dx, self.dy, self.dz = grid.hx * NM, grid.hy * NM, hz * NM
        # pump strength: fluence [mJ/cm^2] -> absolute temperature rise dT = F q / (rho c) (q: absorbed energy density per
        # incident fluence, 1/nm for RCWA); None = legacy scaling, hottest point +1 K whatever the wavelength
        self.fluence = fluence
        Fq = None if fluence is None else fluence * 10.0 * 1e9      # mJ/cm^2 -> J/m^2, and q 1/nm -> 1/m
        light = effective_1d and optics == 'rcwa' and (optmaps is None or optmaps[0].get('mode') == '1d')
        if light:
            # laterally averaged run without any 3D property / optics arrays (large cells stay light): material
            # fractions per row, RCWA per-row summaries
            self.optics = 'rcwa'
            if optmaps is None:
                optmaps = rcwa_maps(ids, n_air, grid, wl, probe_wl, nharm, progress, mode='1d', local=optlocal)
            pump, probe = optmaps
            self.optmaps, self.absorbed_frac = optmaps, pump['qsum']
            nm1, ncell = len(grid.mats) + 1, ids.shape[1] * ids.shape[2]
            f = np.stack([np.bincount(row.ravel(), minlength=nm1) for row in ids]).astype(float) / ncell
            l2m_t = P['lam'] + 2 * P['mu']
            col = lambda a: a.reshape(-1, 1, 1)
            rho, lam, mu = col(f @ P['rho']), col(f @ P['lam']), col(f @ P['mu'])
            l2m_r = f @ l2m_t
            tauv = col((f @ (P['tau'] * atten * l2m_t)) / np.maximum(l2m_r, 1e-30))
            if Fq is None:
                s0 = col(-(pump['qm'] @ P['gamma']) / ((pump['qmax'] or 1.0) * ncell))
                self.dTpeak = self.dTmean = 1.0
            else:
                s0 = col(-(pump['qm'] @ (P['gamma'] * Fq / P['cv'])) / ncell)
                if ELECTRONIC:
                    s0 = col((self._elec_1d(pump, P, Fq, wl, hz) - (pump['qm'] * self._fth(P, wl)) @ (P['gamma'] * Fq / P['cv'])) / ncell)
                pk = np.unravel_index(int(np.argmax(pump['qm'][:, 1:])), pump['qm'][:, 1:].shape)
                self.dTpeak = float(pump['qmax'] * Fq / P['cv'][pk[1] + 1])
                cnt = np.maximum(f * ncell, 1e-30)                  # voxels per row and material
                dTrm = pump['qm'] / cnt * Fq / P['cv']              # mean rise of each material in each row
                self.dTmean = float((pump['qm'] * dTrm).sum() / (pump['qm'].sum() or 1.0))
            if mix is not None:
                rho, lam, mu, tauv, s0 = self._mix_1d(ids, mix, T, l2m_t, s0, atten, pump['qm'])
            nidx, pe = col(f @ P['nidx']), col(f @ P['pe'])
            dV, dA = grid.hx * grid.hy * hz, grid.hx * grid.hy
            self.Dpe = col(probe['Spe'] * dV).astype(np.complex64)
            self.DpeM = probe['SpeM'] * dV if probe.get('SpeM') is not None else None   # (nz, nmats+1), per material
            self.Dif = col(probe['Sif'] * dA).astype(np.complex64)
            self.dT = None
            k0 = 2 * np.pi / (wl * NM)
            self.dx = self.dy = 1.0
            self._setup(rho, lam, mu, s0, tauv, nidx, pe, dt_, cfl, atten, grid, k0)
            return
        rho, lam, mu = P['rho'][ids], P['lam'][ids], P['mu'][ids]
        gam = P['gamma'][ids]
        tauv = P['tau'][ids] * atten                               # viscous relaxation time [s]
        nidx = P['nidx'][ids]
        pe = P['pe'][ids]                                          # d(eps)/d(eta) at the probe wavelength
        # ---- generation: Beer-Lambert per column (before any averaging) ----
        k0 = 2 * np.pi / (wl * NM)
        alpha = 2 * k0 * np.imag(nidx)                             # intensity absorption [1/m]
        tau = np.cumsum(alpha, axis=0) * self.dz
        q = alpha * np.exp(-(tau - alpha * self.dz / 2))            # absorbed energy density (relative)
        self.absorbed_frac = float(np.mean(1 - np.exp(-tau[-1])))
        self.optics = optics
        if optics == 'rcwa':
            if optmaps is None:
                optmaps = rcwa_maps(ids, n_air, grid, wl, probe_wl, nharm, progress, mode='3d', local=optlocal)
            pump, probe = optmaps
            self.optmaps = optmaps
            q = pump['q'].astype(np.float64)
            self.absorbed_frac = pump['qsum']
            dV, dA = grid.hx * grid.hy * hz, grid.hx * grid.hy       # nm^3, nm^2
            Dpe, Dif = probe['Wpe'] * dV, probe['Wif'] * dA          # dR/R per eta, per nm of u_z
            if effective_1d:
                if ids.shape == Dpe.shape:
                    nm1 = len(grid.mats) + 1
                    self.DpeM = np.stack([np.bincount(ids[k].ravel(), weights=Dpe[k].real.ravel().astype(float), minlength=nm1)
                                          + 1j * np.bincount(ids[k].ravel(), weights=Dpe[k].imag.ravel().astype(float), minlength=nm1)
                                          for k in range(ids.shape[0])])
                Dpe, Dif = Dpe.sum(axis=(1, 2), keepdims=True), Dif.sum(axis=(1, 2), keepdims=True)
            self.Dpe, self.Dif = Dpe.astype(np.complex64), Dif.astype(np.complex64)
            if SIDEWALL and not effective_1d:
                for f, ax, W, a in (('vx', 2, probe.get('Wsx'), grid.hy * hz), ('vy', 1, probe.get('Wsy'), grid.hx * hz)):
                    idx = np.flatnonzero(W) if W is not None else ()
                    if len(idx):                                     # dR/R per metre of wall motion
                        self.walls.append((f, ax, idx, W.ravel()[idx].astype(np.float64) * a * 1e9, np.zeros(len(idx))))
        elif optics != 'simple':
            raise ValueError(optics)
        # temperature rise ~ q / (rho c); rho c ~ 1.6-2.5 MJ/m^3K for all these solids, so take dT ∝ q, peak 1 K
        if Fq is None:
            self.dT = q / (q.max() or 1)
        else:   # Beer-Lambert q is in 1/m already (and ignores the surface reflection)
            self.dT = q * (Fq if optics == 'rcwa' else fluence * 10.0) / P['cv'][ids]
        self.dTpeak = float(self.dT.max())
        self.dTmean = float((q * self.dT).sum() / (q.sum() or 1.0))   # absorption-weighted mean
        s0 = -gam * self.dT
        if ELECTRONIC and Fq is not None:
            s0 = self._elec_3d(ids, P, wl, hz)
        if effective_1d:
            # laterally averaged medium: density, moduli (Voigt, columns parallel to z), source, optics
            av = lambda a: a.mean(axis=(1, 2), keepdims=True)
            tauv = av(tauv * (lam + 2 * mu)) / np.maximum(av(lam + 2 * mu), 1e-30)   # averaged viscous modulus
            rho, lam, mu, s0, nidx, pe = av(rho), av(lam), av(mu), av(s0), av(nidx), av(pe)
            self.dx = self.dy = 1.0
            if mix is not None:
                nm1 = len(grid.mats) + 1
                qm = np.stack([np.bincount(a.ravel(), weights=b.ravel(), minlength=nm1) for a, b in zip(ids, q)])
                rho, lam, mu, tauv, s0 = self._mix_1d(ids, mix, T, P['lam'] + 2 * P['mu'], s0, atten, qm)
        cr = None
        if not effective_1d and not np.array_equal(P['c13'], P['lam']):       # crystalline Si (materials.cubic)
            cr = P['c13'][ids], (P['D'][ids] if P['D'].any() else None)
        if mix is not None and not effective_1d:
            s0 = s0 * self._heated(ids, mix, T, P['lam'] + 2 * P['mu'])
            rho, mu, tauv = T['rho'][mix], T['mu'][mix], T['tau'][mix] * atten
            lam = (T['M'] - 2 * T['mu'])[mix]                         # (c33 = lam + 2 mu below; c13 comes apart)
            cr = T['c13'][mix], (T['D'][mix] if T['D'].any() else None)
        self._setup(rho, lam, mu, s0, tauv, nidx, pe, dt_, cfl, atten, grid, k0, cr)

    @staticmethod
    def _heated(ids, mix, T, M0):
        """The light heats whole cells (ids); what the source of a shared cell is multiplied by, so that the energy stays the same. Stacked:
        the thermal strain stays (stress over stiffness); side by side: the stress stays. M0: c33 of each material."""
        a, b = np.unique(ids.astype(np.int64) * len(T['M']) + mix, return_inverse=True)
        m, c = a // len(T['M']), a % len(T['M'])
        f = T['w'][c] * T['M'][c] / np.where(M0[m] > 0, M0[m], 1) + 1 - T['w'][c]
        return np.where((m == 0) | (T['M'][c] == 0), 0.0, f).astype(np.float32)[b.reshape(ids.shape)]

    @classmethod
    def _mix_1d(cls, ids, mix, T, M0, s0, atten, qm):
        """rho, lam, mu, tau, source of the laterally averaged run. qm: absorbed energy per row and material, the weights of the source."""
        r = lambda c: MX.rows(mix, c).reshape(-1, 1, 1)
        M, mu, n = r(T['M']), r(T['mu']), qm.shape[1]
        h = np.stack([[np.bincount(a.ravel(), b, n), np.bincount(a.ravel(), minlength=n)] for a, b in
                      ((ids[k], cls._heated(ids[k], mix[k], T, M0).ravel()) for k in range(len(ids)))])      # (row, sum | count, material)
        w = np.where(qm.sum(1, keepdims=True) > 0, qm / np.maximum(h[:, 1], 1), 1.0)
        w[:, 0] = 0
        s0 = s0 * ((w * h[:, 0]).sum(1) / np.maximum((w * h[:, 1]).sum(1), 1e-300)).reshape(-1, 1, 1)
        return r(T['rho']), M - 2 * mu, mu, r(T['tau'] * T['M']) / np.maximum(M, 1e-30) * atten, s0

    # ---- electronic (deformation-potential) source ----
    @staticmethod
    def _fth(P, wl):
        """Per material: the fraction of the absorbed energy that heats the lattice at once (1 - Eg / h nu where
        carriers are made, else 1)."""
        hv = 1239.84193 / wl
        eg = P['eg']
        return np.where((eg > 0) & (hv > eg), 1.0 - eg / hv, 1.0)

    def _elec_3d(self, ids, P, wl, hz):
        """Initial stress with carriers: -gamma dT (1 - Eg / h nu) + n Deh, n = absorbed energy / h nu, the carrier
        part spread in depth within each uninterrupted semiconductor layer (diffusion during the generation)."""
        hv = 1239.84193 / wl
        E = self.dT * P['cv'][ids]                                   # absorbed energy density J / m^3
        s0 = -P['gamma'][ids] * self.dT * self._fth(P, wl)[ids]
        sh, s0, E = s0.shape, s0.reshape(s0.shape[0], -1), E.reshape(s0.shape[0], -1)
        from .structure import depth_runs
        for m, k0, k1, cols in depth_runs(ids):
            if P['lhot'][m] > 0:                                     # metals: hot electrons spread the heat deeper
                s0[k0:k1, cols] = _spread(s0[k0:k1, cols], P['lhot'][m] / hz)
            if P['deh'][m] and hv > P['eg'][m]:
                s0[k0:k1, cols] += _spread(E[k0:k1, cols] * P['deh'][m] / hv, P['ldiff'][m] / hz)
        return s0.reshape(sh)

    def _elec_1d(self, pump, P, Fq, wl, hz):
        """Row-summed electronic stress of the laterally averaged run: what _elec_3d adds to the thermal source, summed
        over the columns (pump['runs'], pump['runq']: absorbed power summed over the columns that share a depth run)."""
        hv = 1239.84193 / wl
        out = np.zeros(pump['qm'].shape[0])
        o = 0
        for m, k0, k1 in pump['runs']:
            q = pump['runq'][o:o + k1 - k0]
            o += k1 - k0
            if P['lhot'][m] > 0:                     # metals: the spread thermal part replaces the unspread one
                th = q * Fq * P['gamma'][m] / P['cv'][m]
                out[k0:k1] += th - _spread(th, P['lhot'][m] / hz)
            if P['deh'][m] and hv > P['eg'][m]:
                out[k0:k1] += _spread(q * Fq * P['deh'][m] / hv, P['ldiff'][m] / hz)
        return out

    def _setup(self, rho, lam, mu, s0, tauv, nidx, pe, dt_, cfl, atten, grid, k0, cr=None):
        """Staggered-grid coefficients and fields from the (3D or row-averaged) material arrays. cr: (c13, D) arrays
        when a cubic crystal is present (materials.cubic; D None when it is zero everywhere)."""
        self.nz, self.ny, self.nx = rho.shape
        self.n_avg = nidx.mean(axis=(1, 2))
        self.pe = pe.astype(np.complex64)
        r = lambda a, s, ax: np.roll(a, s, axis=ax)

        # 1 / density at the faces: each cell gives a face half of its mass, a void none. Until 2026-12-29 the mean of 1 / density was
        # taken: a face between a heavy and a light material was wrong, a free surface four times too heavy, and a film rang as if
        # 1.2 cells thicker (tests/test_exact.py)
        def light(q):
            m = rho + q
            return np.divide(2.0, m, out=np.zeros_like(m), where=m > 0).astype(dt_)
        self.bx, self.by = light(r(rho, -1, 2)), light(r(rho, -1, 1))
        self.bz = light(np.concatenate([rho[1:], rho[-1:]], axis=0))
        self.rho = rho.astype(np.float32)                       # of the cells, for split_strain

        # shear stiffness at an edge: mean compliance of its four cells. On a flat free surface two are empty and there is no stress; at the
        # inner corner of a hole or void one is, and the other three hold together. Until 2026-12-29 that edge was left loose as well: the
        # wave from a void 3 cells in radius was 47 % too strong (tests/test_void.py)
        def hmean(*a):
            n = sum((x > 0).astype(np.int8) for x in a)
            s = sum(np.where(x > 0, 1.0 / np.where(x > 0, x, 1), 0.0) for x in a)
            return np.where(n > 2, n / np.where(s > 0, s, 1), 0.0)

        mzn = np.concatenate([mu[1:], mu[-1:]], axis=0)
        D = cr[1] if cr else None
        m6 = mu if D is None else mu - D                        # in-plane shear c66
        self.mxy = hmean(m6, r(m6, -1, 2), r(m6, -1, 1), r(r(m6, -1, 1), -1, 2)).astype(dt_)
        self.mxz = hmean(mu, r(mu, -1, 2), mzn, r(mzn, -1, 2)).astype(dt_)
        self.myz = hmean(mu, r(mu, -1, 1), mzn, r(mzn, -1, 1)).astype(dt_)
        # l2m = c33 (depth); lam = c13, which is also the in-plane c12 but for D: s_xx += D (e_xx - e_yy), s_yy -= the same
        self.lam = (cr[0] if cr else lam).astype(dt_)
        self.D = None if D is None else D.astype(dt_)
        self.l2m = (lam + 2 * mu).astype(dt_)
        # fastest speed: of the cells, and of every material on the grid's list (a depth-cut grid that lost the
        # substrate keeps the uncut grid's clock; cell values - averaged rows - never exceed their materials')
        vmax = max(float(np.sqrt(np.max((lam + 2 * mu) / np.where(rho > 0, rho, np.inf)))),
                   max((M.get(m).vL for m in grid.mats if M.get(m).rho > 0), default=0.0))
        inv = 1 / self.dz ** 2 + (0 if self.nx == 1 else 1 / self.dx ** 2) + (0 if self.ny == 1 else 1 / self.dy ** 2)
        # (the crystal's fastest direction, <111>, is 1.11 x its vL: inside the margin, 0.8 x 1.11 < 1)
        self.dt = cfl / (vmax * np.sqrt(inv))
        # explicit Kelvin-Voigt viscosity: a cell with speed v and relaxation time tau is stable for
        # (dt v sqrt(inv))^2 (1 + 2 tau / dt) <= 1; with the same cfl margin: dt <= sqrt(tau^2 + dtc^2) - tau,
        # dtc = cfl / (v sqrt(inv)). Without it large attenuation or a fine dz diverged (verification 2026-12-18).
        # Taken per MATERIAL of grid.mats (not per cell): a depth-cut or tiled grid with the same material list gets the
        # same time step, so runs that are compared or stepped together stay on one clock (cell values - averaged
        # rows and faces - never exceed their materials' tau).
        if atten and float(np.max(tauv)) > 0:
            w2 = (2 * np.pi * 100e9) ** 2
            for m in map(M.get, grid.mats):
                if m.rho > 0 and m.vL > 0:
                    tau_m = 2 * m.vL * m.alpha100 / w2 * atten
                    dtc = cfl / (m.vL * np.sqrt(inv))
                    self.dt = min(self.dt, float(np.sqrt(tau_m ** 2 + dtc ** 2) - tau_m))
        self.vmax = vmax
        sh = rho.shape
        z = lambda: np.zeros(sh, dt_)
        self.vx, self.vy, self.vz, self.uz = z(), z(), z(), z()
        self.sxx, self.syy, self.szz = s0.astype(dt_), s0.astype(dt_).copy(), s0.astype(dt_).copy()
        self.sxy, self.sxz, self.syz = z(), z(), z()
        # attenuation: the stresses above are the TOTAL stresses (used by the velocity update); the elastic parts are
        # integrated separately and the viscous part tau * (elastic stress rate) is added every step
        self.visc = bool(atten) and float(np.max(tauv)) > 0
        if self.visc:
            tau = tauv
            self.tau = tau.astype(dt_)
            zn = lambda a: np.concatenate([a[1:], a[-1:]], axis=0)
            solid = (mu > 0).astype(np.float32)

            def m4(p, q):                                        # mean of the edge's cells that are there; p, q: to the next cell
                four = lambda a: a + p(a) + q(a) + p(q(a))
                return (four(tau * solid) / np.maximum(four(solid), 1)).astype(dt_)
            xn, yn = (lambda a: r(a, -1, 2)), (lambda a: r(a, -1, 1))
            self.txy, self.txz, self.tyz = m4(xn, yn), m4(xn, zn), m4(yn, zn)
            self.el = {k: getattr(self, k).copy() for k in ('sxx', 'syy', 'szz', 'sxy', 'sxz', 'syz')}
        self.alpha_info = {m: M.get(m).alpha100 * atten for m in grid.mats}
        # sponge: last nsp cells, damping applied every step
        rr = np.clip((np.arange(self.nz) - (self.nz - self.nsp)) / max(self.nsp, 1), 0, 1)
        if self.nsp_top:
            rr = np.maximum(rr, np.clip((self.nsp_top - np.arange(self.nz)) / self.nsp_top, 0, 1))
        # damping per unit TIME (it was 0.06 per step: with a coarse dz the time step is longer, fewer steps fall in the
        # layer and up to 8 % came back at dz 5 nm; 2026-12-18). Measured (1D W/Si, surface signal vs a 4 um substrate):
        # dz 5 / 2.5 / 1 / 0.5 nm -> 0.46 / 0.16 / 0.05 / 0.03 % (before: 6.5 / 0.55 / 0.06 %).
        # Every velocity and stress is damped: with sigma_zz alone (until 2026-12-29) a false wave grew in the layer in 3D and reached the
        # structure after some 5000 steps (tests/test_exact.py)
        self._sponge, self._ft = rr ** 2, dt_
        self.set_dt(self.dt)
        self.k0 = k0
        # E^2(z) with the laterally averaged index, z at cell centres measured from the top of the grid
        self.E2 = np.exp(2j * k0 * (np.cumsum(self.n_avg) - self.n_avg / 2) * self.dz)
        self.t = 0.0
        self.wall_rec = []                                       # the side walls' part of dR/R at every record
        # compiled 3D kernels (phonon/kernels.py) when numba is there; laterally averaged runs stay on numpy (cheap)
        self._nb = KN.AVAILABLE and (self.nx > 1 or self.ny > 1) and os.environ.get('PHONON_NUMBA', '1') != '0'
        if self._nb:
            self._rows = np.zeros(self.nz)
            self._rec_nb = (self.optics == 'rcwa' and getattr(self, 'Dpe', None) is not None
                            and self.Dpe.shape == sh and self.Dif.shape == sh)
            if self._rec_nb:
                self.dpe_re = np.ascontiguousarray(self.Dpe.real, dtype=dt_)
                self.dif_re = np.ascontiguousarray(self.Dif.real * 1e9, dtype=dt_)

    def set_dt(self, dt):
        """Time step (not above the stable one) and what depends on it: the absorbing layer's damping per step."""
        self.dt = dt
        d = np.exp(-SPONGE_RATE * dt * self._sponge).astype(self._ft)
        self.damp = d[:, None, None]
        self.damp1 = np.ascontiguousarray(d, dtype=np.float64)

    # ---- finite differences ----
    @staticmethod
    def _dxp(f, ax):
        return np.roll(f, -1, axis=ax) - f

    @staticmethod
    def _dxm(f, ax):
        return f - np.roll(f, 1, axis=ax)

    @staticmethod
    def _dzp(f):
        o = np.empty_like(f)
        o[:-1] = f[1:] - f[:-1]
        o[-1] = -f[-1]
        return o

    @staticmethod
    def _dzm(f):
        o = f.copy()
        o[1:] -= f[:-1]
        return o

    def _move_walls(self):
        for f, _, idx, _, u in self.walls:
            if KN.AVAILABLE:
                KN.wall_move(getattr(self, f), idx, u, self.dt)
            else:
                u += self.dt * getattr(self, f).ravel()[idx]

    def wall_signal(self):
        """The side walls' part of dR/R now."""
        return float(sum(w @ u for _, _, _, w, u in self.walls))

    def _wall_columns(self):
        """The same per surface position (ny, nx): each face's part goes half to the column on either side."""
        out = np.zeros((self.ny, self.nx))
        for _, ax, idx, w, u in self.walls:
            c = np.bincount(idx % out.size, weights=0.5 * w * u, minlength=out.size).reshape(out.shape)
            out += c + np.roll(c, 1, axis=ax - 1)
        return out

    def _at_rest(self):
        """First step from rest: the velocities belong half a step after the stresses, so they get half a step of acceleration. Until 2027-01-02
        it was a whole one and everything moved half a step too early (tests/test_clock.py)."""
        return self.t == 0 and not (self.vx.any() or self.vy.any() or self.vz.any() or self.uz.any())

    def _step_nb(self):
        dt, ix, iy, iz = self.dt, 1.0 / self.dx, 1.0 / self.dy, 1.0 / self.dz
        mx, my = getattr(self, 'mirror', (False, False))
        half = self._at_rest()
        KN.velocity(self.vx, self.vy, self.vz, self.uz, self.sxx, self.syy, self.szz, self.sxy, self.sxz, self.syz,
                    self.bx, self.by, self.bz, self.damp1, dt, ix, iy, iz, mx, my)
        if half:
            for a in (self.vx, self.vy, self.vz, self.uz):
                a *= 0.5
        if self.visc:
            e = self.el
            extra = (e['sxx'], e['syy'], e['szz'], e['sxy'], e['sxz'], e['syz'], self.tau, self.txy, self.txz, self.tyz)
        else:
            s = self.sxx
            extra = (s, s, s, s, s, s, s, s, s, s)
        KN.stress(self.vx, self.vy, self.vz, self.sxx, self.syy, self.szz, self.sxy, self.sxz, self.syz, self.lam,
                  self.l2m, self.mxy, self.mxz, self.myz, self.damp1, dt, ix, iy, iz, self.visc, *extra,
                  self.D is not None, self.sxx if self.D is None else self.D, mx, my)
        KN.damp_lateral(self.vx, self.vy, self.damp1, self.nz - self.nsp)
        self._move_walls()
        self.t += dt

    def step(self):
        if self._nb:
            return self._step_nb()
        if any(getattr(self, 'mirror', (False, False))):
            raise RuntimeError('mirror planes need the compiled kernels (numba)')
        dt, dx, dy, dz = self.dt, self.dx, self.dy, self.dz
        P, Mn, Zp, Zm = self._dxp, self._dxm, self._dzp, self._dzm
        lat, half = self.nx > 1 or self.ny > 1, self._at_rest()
        if lat:
            self.vx += (dt * self.bx) * (P(self.sxx, 2) / dx + Mn(self.sxy, 1) / dy + Zm(self.sxz) / dz)
            self.vy += (dt * self.by) * (Mn(self.sxy, 2) / dx + P(self.syy, 1) / dy + Zm(self.syz) / dz)
            self.vz += (dt * self.bz) * (Mn(self.sxz, 2) / dx + Mn(self.syz, 1) / dy + Zp(self.szz) / dz)
        else:
            self.vz += (dt * self.bz) * (Zp(self.szz) / dz)
        self.vz *= self.damp
        if half:
            for a in (self.vx, self.vy, self.vz):
                a *= 0.5
        self.uz += dt * self.vz
        ezz = Zm(self.vz) / dz
        if lat:
            exx = Mn(self.vx, 2) / dx
            eyy = Mn(self.vy, 1) / dy
            tr = exx + eyy + ezz
            lt = self.lam * tr
            rates = {'sxx': lt + (self.l2m - self.lam) * exx, 'syy': lt + (self.l2m - self.lam) * eyy,
                     'szz': lt + (self.l2m - self.lam) * ezz,
                     'sxy': self.mxy * (P(self.vx, 1) / dy + P(self.vy, 2) / dx),
                     'sxz': self.mxz * (Zp(self.vx) / dz + P(self.vz, 2) / dx),
                     'syz': self.myz * (Zp(self.vy) / dz + P(self.vz, 1) / dy)}
            if self.D is not None:
                dd = self.D * (exx - eyy)
                rates['sxx'] += dd
                rates['syy'] -= dd
            self.vx *= self.damp
            self.vy *= self.damp
        else:
            rates = {'szz': self.l2m * ezz}
        if self.visc:
            tau = {'sxx': self.tau, 'syy': self.tau, 'szz': self.tau, 'sxy': self.txy, 'sxz': self.txz, 'syz': self.tyz}
            for k, rt in rates.items():
                e = self.el[k]
                e += dt * rt
                e *= self.damp
                setattr(self, k, e + tau[k] * rt)
        else:
            for k, rt in rates.items():
                s = getattr(self, k)
                s += dt * rt
                s *= self.damp
        self._move_walls()
        self.t += dt

    def split_strain(self):
        """Down- and up-going parts of eta_zz from sigma_zz and v_z: a wave moving down has sigma = -Z v, one moving
        up sigma = +Z v (Z = rho c local). eta_d = (sigma - Z v) / (2 M), eta_u = (sigma + Z v) / (2 M); the static
        thermal strain (sigma = 0) drops out. Exact for vertical propagation, approximate for oblique / shear."""
        M = self.l2m
        vc = self.vz.copy()
        vc[1:] = 0.5 * (self.vz[1:] + self.vz[:-1])                                       # v_z at cell centres
        Z = np.sqrt(np.maximum(M, 0) * self.rho)
        sig = self.szz
        with np.errstate(divide='ignore', invalid='ignore'):
            inv = np.where(M > 0, 1.0 / (2 * np.where(M > 0, M, 1)), 0.0)
        return (sig - Z * vc) * inv, (sig + Z * vc) * inv

    def comps_at(self, iy, ix):
        """(eta_zz, down part, up part) on the columns iy x ix only (nz, len(iy), len(ix)): the same values as
        strain() / split_strain() there (both are local in z), without computing the whole grid (frame storage)."""
        sel = np.ix_(np.arange(self.nz), iy, ix)
        uz, vz, M, rho = self.uz[sel], self.vz[sel], self.l2m[sel], self.rho[sel]
        eta = self._dzm(uz) / self.dz
        vc = vz.copy()
        vc[1:] = 0.5 * (vz[1:] + vz[:-1])
        Z = np.sqrt(np.maximum(M, 0) * rho)
        sig = self.szz[sel]
        with np.errstate(divide='ignore', invalid='ignore'):
            inv = np.where(M > 0, 1.0 / (2 * np.where(M > 0, M, 1)), 0.0)
        return eta, (sig - Z * vc) * inv, (sig + Z * vc) * inv

    def column_signal(self):
        """Each surface position's share of dR/R (sum over depth of Re(Dpe) eta + Re(Dif) uz, side walls), (ny, nx); None without
        3D RCWA sensitivity maps. Summed over the surface it is the measured dR/R under uniform illumination."""
        if not (getattr(self, '_nb', False) and getattr(self, '_rec_nb', False)):
            if self.optics != 'rcwa' or getattr(self, 'Dpe', None) is None or self.Dpe.shape != self.uz.shape:
                return None
            return (np.real(self.Dpe * self.strain() + self.Dif * self.uz * 1e9).sum(axis=0) + self._wall_columns()).astype(np.float32)
        out = np.empty(self.uz.shape[1:], np.float64)
        KN.colsum(self.uz, self.dpe_re, self.dif_re, 1.0 / self.dz, out)
        return (out + self._wall_columns()).astype(np.float32)

    def strain(self):
        return self._dzm(self.uz) / self.dz                         # eta_zz at cell centres

    def _surface(self):
        """Mean motion of the surface; a cell partly filled counts for its filled part."""
        u = self.uz[self.k_top]
        return float(u.mean() if self._fill is None else (u * self._fill).mean())

    def _record(self, T, dR, us, etaz):
        dw = self.wall_signal()
        if self.walls:
            self.wall_rec.append(dw)
        if self._nb and self._rec_nb:
            dR.append(float(KN.record(self.uz, self.dpe_re, self.dif_re, 1.0 / self.dz, self._rows, self.ids, self._fill is not None)) + dw)
            us.append(self._surface())
            etaz.append(self._rows.astype(np.float32))
            T.append(self.t * 1e12)
            return
        eta = self.strain()
        if self.optics == 'rcwa':
            dR.append(float(np.real(np.sum(self.Dpe * eta) + np.sum(self.Dif * self.uz) * 1e9)) + dw)
        else:
            prof = (self.pe * eta).mean(axis=(1, 2))           # <dEps>(z)
            dR.append(float(np.real(1j * self.k0 * np.sum(prof * self.E2) * self.dz)))
        us.append(self._surface())
        if self._fill is not None:
            eta = eta * (self.ids > 0)
        etaz.append(eta.mean(axis=(1, 2)).astype(np.float32))
        T.append(self.t * 1e12)

    def run(self, t_end_ps=800.0, rec_ps=0.5, snap_ps=(), snap_y=None, progress=True, cb=None, on_snap=None, on_rec=None):
        nsteps = int(np.ceil(t_end_ps * 1e-12 / self.dt))
        every = max(1, int(round(rec_ps * 1e-12 / self.dt)))
        snaps_at = {int(round(s * 1e-12 / self.dt)): s for s in snap_ps}
        jy = self.ny // 2 if snap_y is None else snap_y
        T, dR, us, etaz, snaps = [], [], [], [], []
        t0 = time.time()
        ks = self.k_surf
        for n in range(nsteps + 1):
            if n % every == 0:
                self._record(T, dR, us, etaz)
                _check_finite(dR[-1], self.t)
                if on_rec:
                    on_rec(self.t * 1e12, self)
            if n in snaps_at:
                snaps.append((snaps_at[n], self.strain()[:, jy, :].copy()))
                if on_snap:
                    on_snap(snaps_at[n], self)
            if n < nsteps:
                self.step()
            if cb and n % 50 == 0:
                cb(n / nsteps)
            if progress and n and n % 1000 == 0:
                el = time.time() - t0
                print(f'  step {n}/{nsteps}  t={self.t * 1e12:.1f} ps  ({el:.0f} s, eta {el / n * (nsteps - n):.0f} s)',
                      flush=True)
        return dict(t=np.array(T), dR=np.array(dR), dRwall=np.array(self.wall_rec) if self.walls else None, us=np.array(us), eta=np.array(etaz), snaps=snaps,
                    dt=self.dt, dz=self.dz, k_surf=ks, nz=self.nz, steps=nsteps, wall=time.time() - t0)


def common_clock(sims):
    """The same (smallest) time step for runs that are compared: signals are then recorded at the same instants and
    carry the same numerical dispersion."""
    dt = min(s.dt for s in sims)
    for s in sims:
        s.set_dt(dt)
    return dt


def run_lockstep(sims, t_end_ps=800.0, rec_ps=0.5, snap_ps=(), on_snap=None, cb=None, on_rec=None):
    """Steps several sims (e.g. reference and defect) with one common time step, so fields at the same instants can
    be subtracted exactly (on_snap(t_ps, sims) at the snapshot times). Returns one result dict per sim (as Sim.run,
    without the embedded section snapshots)."""
    if len({s.ids.shape[0] for s in sims}) != 1:          # same depth (the lateral size may differ: unit cell + supercell)
        raise ValueError('정상 구조와 불량 구조의 크기가 다릅니다. 영역이나 전체 두께가 바뀌는 불량은 아직 계산할 수 없습니다')
    dt = common_clock(sims)
    nsteps = int(np.ceil(t_end_ps * 1e-12 / dt))
    every = max(1, int(round(rec_ps * 1e-12 / dt)))
    snaps_at = {int(round(t * 1e-12 / dt)): t for t in snap_ps}
    recs = [([], [], [], []) for _ in sims]
    t0 = time.time()
    for n in range(nsteps + 1):
        if n % every == 0:
            for s, rc in zip(sims, recs):
                s._record(*rc)
                _check_finite(rc[1][-1], s.t)
            if on_rec:
                on_rec(sims[0].t * 1e12, sims)
        if n in snaps_at and on_snap:
            on_snap(snaps_at[n], sims)
        if n < nsteps:
            for s in sims:
                s.step()
        if cb and n % 50 == 0:
            cb(n / nsteps)
    return [dict(t=np.array(T), dR=np.array(dR), dRwall=np.array(s.wall_rec) if s.walls else None, us=np.array(us), eta=np.array(e), snaps=[], dt=dt, dz=s.dz,
                 k_surf=s.k_surf, nz=s.nz, steps=nsteps, wall=time.time() - t0) for s, (T, dR, us, e) in zip(sims, recs)]
