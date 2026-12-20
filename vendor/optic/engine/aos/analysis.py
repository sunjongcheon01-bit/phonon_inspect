"""Transmission analysis of one condition: energy balance, diffraction orders, power flux and absorption versus
depth, absorption per material, cross-section and plan-view field maps, and the guided modes of each layer.

All powers are fractions of the incident power. Field maps are |E|^2 relative to the incident plane wave
(|E_inc| = 1) and the time-averaged Poynting vector relative to the incident flux density.
"""
import time

import numpy as np

from .lattice import harmonics, reciprocal
from .model import b64f
from .rcwa import doubling_gain, fast_rt, solve

POL_NAMES = ('s', 'p')


def incidence(lam, theta_deg, phi_deg, eps_amb=1.0):
    k0 = 2 * np.pi / lam
    kp = k0 * np.sqrt(np.real(eps_amb)) * np.sin(np.radians(theta_deg))
    return kp * np.cos(np.radians(phi_deg)), kp * np.sin(np.radians(phi_deg))


def cut_axes(a1, a2):
    """Two in-plane cut directions with their repeat lengths: along a1, and perpendicular to a1 (the shortest
    lattice vector in that direction if there is one within small indices, else |a2| sin)."""
    a1, a2 = np.asarray(a1, float), np.asarray(a2, float)
    u = a1 / np.linalg.norm(a1)
    w = np.array([-u[1], u[0]])
    best = None
    for m in range(-8, 9):
        for n in range(1, 9):
            v = m * a1 + n * a2
            L = np.linalg.norm(v)
            if abs(np.dot(v / L, u)) < 1e-6 and (best is None or L < best):
                best = L
    if best is None:
        best = abs(a1[0] * a2[1] - a1[1] * a2[0]) / np.linalg.norm(a1)
    return [('a1', u, float(np.linalg.norm(a1))), ('perp', w, float(best))]


def depth_grid(sol, nz, air):
    """z samples from `air` nm above the surface to a bit into the substrate, plus every layer boundary +-."""
    sub = max(0.15 * sol.depth, 0.5 * sol.lam)
    z = np.linspace(-air, sol.depth + sub, nz)
    return z


def layer_table(sol, model):
    rows = []
    for j in range(1, len(sol.seq) - 1):
        L = model['layers'][j - 1]
        rows.append({'z0': float(sol.tops[j - 1]), 'd': float(L['d']), 'key': L['key']})
    return rows


def material_fractions(rasters):
    return {k: {m: float(c.mean()) for m, c in cov.items()} for k, cov in rasters.items()}


def solve_condition(st, settings, modes=None):
    """RCWA solution of one condition (settings: lam, theta, phi in degrees, nharm, factor)."""
    lam = float(settings['lam'])
    kx, ky = incidence(lam, settings.get('theta', 0), settings.get('phi', 0), st.ambient)
    mn = harmonics(st.a1, st.a2, int(settings.get('nharm', 121)), st.one_d)
    return solve(st, lam, kx, ky, mn, factor=settings.get('factor', 'nv'), modes=modes)


def run(model, rasters, st, settings, modes=None):
    """settings: lam, theta, phi (deg), nharm, factor, outputs: {maps: bool, nz, nx, depths: [...], modes: bool}."""
    t0 = time.time()
    sol = solve_condition(st, settings, modes)
    return report(model, rasters, sol, settings, time.time() - t0)


def report(model, rasters, sol, settings, t_solve=0.0):
    """Everything the transmission-analysis page shows for one solved condition."""
    t0 = time.time()
    st, lam = sol.stack, sol.lam
    out = {'lam': lam, 'nharm': int(sol.N), 'pols': list(POL_NAMES), 'depth': sol.depth}
    en = sol.energy()
    out['energy'] = {'R': en['R'].tolist(), 'T': en['T'].tolist(), 'A': en['A'].T.tolist(),
                     'balance': (en['R'] + en['T'] + en['A'].sum(axis=0) - 1).tolist(), 'spurious': spurious(st, en).tolist()}
    out['layers'] = layer_table(sol, model)
    out['orders'] = orders(sol)
    o = settings.get('outputs', {})
    out['flux'] = flux_profile(sol, int(o.get('nz', 400)), float(o.get('air', 0.25 * lam)))
    out['absorption'] = absorption_by_material(sol, rasters, en)
    if o.get('maps', True):
        out['maps'] = cross_sections(sol, rasters, int(o.get('nx', 160)), int(o.get('nz', 400)), float(o.get('air', 0.25 * lam)))
        out['plan'] = plan_views(sol, rasters, o.get('depths') or default_depths(sol), int(o.get('ng', 110)))
    if o.get('modes', True):
        out['modes'] = mode_table(sol, rasters)
    out['time'] = {'solve': t_solve, 'total': t_solve + time.time() - t0}
    return out


def spurious(st, en):
    """Absorption that the flux balance assigns to layers made only of transparent materials (should be 0). The
    normal-vector factorization does not conserve energy exactly at finite truncation, so this is a convergence
    indicator; R + T + sum(A) = 1 holds by construction because A comes from flux differences."""
    out = np.zeros(en['A'].shape[1] if en['A'].size else 2)
    for j, L in enumerate(st.layers):
        cov = st.rasters[L['key']]
        if all(abs(np.imag(st.epsmap[m])) < 1e-9 for m in cov):
            out += np.abs(en['A'][j])
    return out


def orders(sol):
    """Reflected and transmitted orders with their directions and power per polarization."""
    R, _, _ = sol.reflected()
    T = sol.transmitted()
    sub = sol.seq[-1][0]
    prop_r = sol.propagating()
    prop_t = (sol.Kx ** 2 + sol.Ky ** 2) < np.real(sub.eps) - 1e-12 if sub.uniform else np.zeros(sol.N, bool)
    rows = []
    for i, (m, n) in enumerate(sol.mn):
        if not (prop_r[i] or prop_t[i]):
            continue
        kp = np.hypot(sol.Kx[i], sol.Ky[i])
        row = {'m': int(m), 'n': int(n), 'kx': float(sol.Kx[i]), 'ky': float(sol.Ky[i]), 'phi': float(np.degrees(np.arctan2(sol.Ky[i], sol.Kx[i])))}
        if prop_r[i]:
            row['R'] = R[i].tolist()
            row['thetaR'] = float(np.degrees(np.arcsin(min(1.0, kp / np.sqrt(np.real(sol.stack.ambient))))))
        if prop_t[i] and T.shape[0] == sol.N:
            row['T'] = T[i].tolist()
            row['thetaT'] = float(np.degrees(np.arcsin(min(1.0, kp / np.sqrt(np.real(sub.eps))))))
        rows.append(row)
    return rows


def flux_profile(sol, nz, air):
    z = depth_grid(sol, nz, air)
    S = np.array([sol.flux(zz) for zz in z])           # (nz, npol)
    return {'z': z.tolist(), 'S': S.T.tolist()}


def _gauss(nq):
    x, w = np.polynomial.legendre.leggauss(nq)
    return 0.5 * (x + 1), 0.5 * w


def absorption_by_material(sol, rasters, en, ng=32):
    """Absorbed power per layer and material. The layer totals come from the flux difference (exact); a
    volume integral of k0 Im(eps) |E|^2 over the cell splits each patterned layer among its materials."""
    st = sol.stack
    a1, a2 = st.a1, st.a2
    f = (np.arange(ng) + 0.5) / ng
    u, v = np.meshgrid(f, f, indexing='ij')
    x = (u * a1[0] + v * a2[0]).ravel(); y = (u * a1[1] + v * a2[1]).ravel()
    per_layer = []
    totals = {}
    for j in range(1, len(sol.seq) - 1):
        M, d = sol.seq[j]
        key = st.layers[j - 1]['key']
        cov = rasters[key]
        Aj = en['A'][j - 1]                                    # (npol,)
        if M.uniform:
            m = max(cov, key=lambda k: cov[k].mean()) if cov else None
            split = {m: Aj.tolist()} if m else {}
        else:
            nq = int(np.clip(np.ceil(d / (sol.lam / 12)), 2, 10))
            zs, ws = _gauss(nq)
            nu, nv = next(iter(cov.values())).shape
            iu = np.floor(u.ravel() * nu).astype(int); iv = np.floor(v.ravel() * nv).astype(int)
            dens = {m: np.zeros(sol.npol) for m in cov}
            for zq, wq in zip(zs, ws):
                E = sol.fields_at(sol.tops[j - 1] + zq * d, x, y, which=('E',))['E']   # (P, 3, npol)
                E2 = np.sum(np.abs(E) ** 2, axis=1)                                     # (P, npol)
                for m, c in cov.items():
                    w = c[iu, iv] * np.imag(st.epsmap[m])
                    dens[m] += wq * (w[:, None] * E2).mean(axis=0)
            tot = sum(dens.values())
            big = max(cov, key=lambda k: cov[k].mean())
            split = {}
            for m in cov:
                # no absorbing material resolved: give the (tiny) flux difference to the main material
                share = np.where(tot > 0, dens[m] / np.where(tot > 0, tot, 1), 1.0 if m == big else 0.0)
                split[m] = (share * Aj).tolist()
        per_layer.append(split)
        for m, a in split.items():
            totals[m] = (np.array(totals.get(m, np.zeros(sol.npol))) + np.array(a)).tolist()
    # substrate: everything transmitted is absorbed there (semi-infinite), unless it is transparent
    sub_key = st.substrate
    cov = rasters[sub_key]
    m = max(cov, key=lambda k: cov[k].mean()) if cov else 'air'
    return {'layers': per_layer, 'materials': totals, 'substrate': {'mat': m, 'T': en['T'].tolist()}}


def repeat_length(a1, a2, d):
    """Shortest lattice vector length along the unit direction d (small indices), else twice the longer basis."""
    best = None
    for m in range(-8, 9):
        for n in range(-8, 9):
            v = m * np.asarray(a1) + n * np.asarray(a2)
            L = np.linalg.norm(v)
            if L > 1e-9 and abs(v[0] * d[1] - v[1] * d[0]) < 1e-6 * L and (best is None or L < best):
                best = L
    return float(best) if best else 2.0 * max(np.linalg.norm(a1), np.linalg.norm(a2))


def cut_geometry(st, spec):
    """Direction, repeat length and the line of a cut. spec: dir 'a1' | 'perp' | 'x' | 'y' | angle in degrees (from
    +x), offset (nm, perpendicular to the cut, from the cell center), s0 / s1 (nm along the cut, default one repeat
    length to each side)."""
    a1, a2 = st.a1, st.a2
    dr = spec.get('dir', 'a1')
    if dr == 'a1':
        d = a1 / np.linalg.norm(a1)
    elif dr == 'perp':
        u = a1 / np.linalg.norm(a1)
        d = np.array([-u[1], u[0]])
    elif dr == 'x':
        d = np.array([1.0, 0.0])
    elif dr == 'y':
        d = np.array([0.0, 1.0])
    else:
        t = np.radians(float(dr))
        d = np.array([np.cos(t), np.sin(t)])
    L = repeat_length(a1, a2, d)
    n = np.array([-d[1], d[0]])
    c = 0.5 * (a1 + a2) + float(spec.get('offset', 0.0)) * n
    s0, s1 = float(spec.get('s0', -L)), float(spec.get('s1', L))
    return d, n, c, L, s0, s1


def cross_section(sol, rasters, spec, air):
    """Vertical cut: complex E, |E|^2, Poynting vector in the cut plane, absorption density k0 Im(eps) |E|^2 (per
    nm, relative to the incident flux) and the material at every point. spec['part']: 'both' (default), or only
    the down-going / up-going light of every layer ('down' / 'up')."""
    part = spec.get('part', 'both')
    d, nvec, c, L, s0, s1 = cut_geometry(sol.stack, spec)
    nx, nz = int(spec.get('nx', 160)), int(spec.get('nz', 400))
    z = np.linspace(float(spec['z0']), float(spec['z1']), nz) if 'z0' in spec else depth_grid(sol, nz, air)
    s = np.linspace(s0, s1, nx)
    x, y = c[0] + s * d[0], c[1] + s * d[1]
    P = sol.npol
    E2 = np.zeros((P, nz, nx), np.float32)
    Ec = np.zeros((P, 3, nz, nx), np.complex64)
    Su = np.zeros((P, nz, nx), np.float32)
    Sz = np.zeros((P, nz, nx), np.float32)
    Ab = np.zeros((P, nz, nx), np.float32)
    mat = np.zeros((nz, nx), np.uint8)
    mats = []
    for iz, zz in enumerate(z):
        F = sol.fields_at(zz, x, y, part=part)
        E, H = F['E'], F['H']                                  # (pts, 3, npol)
        e2 = np.sum(np.abs(E) ** 2, axis=1)                    # (pts, npol)
        E2[:, iz, :] = e2.T
        Ec[:, :, iz, :] = np.transpose(E, (2, 1, 0))
        Sv = np.real(np.cross(E, np.conj(H), axis=1))          # z down
        Su[:, iz, :] = (Sv[:, 0] * d[0] + Sv[:, 1] * d[1]).T
        Sz[:, iz, :] = Sv[:, 2].T
        im = np.imag(sol.eps_at(zz, x, y)) if zz >= 0 else np.zeros(nx)
        Ab[:, iz, :] = (sol.k0 * im[:, None] * e2).T
        mat[iz] = material_index(sol, rasters, zz, x, y, mats)
    inc = sol.incident_flux()
    for p in range(P):
        Su[p] /= inc[p]
        Sz[p] /= inc[p]
        Ab[p] /= inc[p]
    name = spec.get('dir', 'a1')
    return {'axis': name if isinstance(name, str) else 'angle', 'angle': float(np.degrees(np.arctan2(d[1], d[0]))), 'dir': d.tolist(),
            'offset': float(spec.get('offset', 0.0)), 'center': c.tolist(), 'L': L, 's': s.tolist(), 'z': z.tolist(), 'part': part,
            'E2': [b64f(E2[p]) for p in range(P)],
            'E': [[[b64f(Ec[p, k].real), b64f(Ec[p, k].imag)] for k in range(3)] for p in range(P)],
            'Su': [b64f(Su[p]) for p in range(P)], 'Sz': [b64f(Sz[p]) for p in range(P)], 'Ab': [b64f(Ab[p]) for p in range(P)],
            'mat': b64f(mat.astype(np.float32)), 'mats': mats}


def cross_sections(sol, rasters, nx, nz, air):
    """Default cuts through the cell center along a1 and perpendicular to it, two repeat lengths wide."""
    return [cross_section(sol, rasters, {'dir': dr, 'nx': nx, 'nz': nz}, air) for dr in ('a1', 'perp')]


def material_index(sol, rasters, z, x, y, mats):
    """Index (into mats, 0 = empty) of the dominant material at each point, for drawing boundaries."""
    j, _ = sol.locate(z)
    if j == 0:
        return np.zeros(len(x), np.uint8)
    st = sol.stack
    key = st.layers[j - 1]['key'] if j < len(sol.seq) - 1 else st.substrate
    cov = rasters[key]
    shape = next(iter(cov.values())).shape
    iu, iv = sol._pixel(x, y, shape)
    best = np.zeros(len(x)); idx = np.zeros(len(x), np.uint8)
    for m, c in cov.items():
        if m not in mats:
            mats.append(m)
        val = c[iu, iv]
        better = val > np.maximum(best, 0.5)
        idx[better] = mats.index(m) + 1
        best = np.maximum(best, val)
    return idx


def default_depths(sol):
    """Middle of the first patterned layer, mid-depth and near the bottom of the stack."""
    if sol.depth <= 0:
        return [0.0]
    return [float(v) for v in (0.02 * sol.depth, 0.5 * sol.depth, 0.95 * sol.depth)]


def plan_grid(st, ng):
    """Cartesian points over 2 x 2 repeat lengths around the cell center: columns along a1, rows along the
    perpendicular direction (row 0 at the top), so the picture keeps the true shapes. Returns x, y and the dims."""
    (_, u, L1), (_, w, L2) = cut_axes(st.a1, st.a2)
    nu = ng
    nw = max(8, int(round(ng * L2 / L1)))
    s = np.linspace(-L1, L1, nu, endpoint=False) + L1 / nu
    t = (np.linspace(-L2, L2, nw, endpoint=False) + L2 / nw)[::-1]
    S, T = np.meshgrid(s, t)                       # rows = t, cols = s
    c = 0.5 * (st.a1 + st.a2)
    x = (c[0] + S * u[0] + T * w[0]).ravel(); y = (c[1] + S * u[1] + T * w[1]).ravel()
    return x, y, {'nu': nu, 'nw': nw, 'Lu': L1, 'Lw': L2}


def plan_views(sol, rasters, depths, ng):
    """|E|^2 in horizontal planes at the given depths (2 x 2 repeat lengths, true aspect)."""
    st = sol.stack
    x, y, dims = plan_grid(st, ng)
    out = []
    for zz in depths:
        E = sol.fields_at(float(zz), x, y, which=('E',))['E']
        E2 = np.sum(np.abs(E) ** 2, axis=1).T                     # (npol, P)
        mats = []
        mat = material_index(sol, rasters, float(zz), x, y, mats)
        out.append({'z': float(zz), 'E2': [b64f(E2[p]) for p in range(sol.npol)], 'mat': b64f(mat.astype(np.float32)), 'mats': mats})
    return {**dims, 'maps': out}


def mode_table(sol, rasters, top=10, nprof=3, ng=56):
    """Eigen-modes of every distinct patterned layer at its first occurrence: effective index Re q, intensity
    decay length 1 / (2 k0 Im q) and the downward power each mode carries at the layer top (per polarization).
    Listed: the modes that carry power, then the least-decaying others."""
    st = sol.stack
    N, k0 = sol.N, sol.k0
    inc = sol.incident_flux()
    seen = {}
    x, y, dims = plan_grid(st, ng)
    ph = np.exp(1j * k0 * (np.outer(x, sol.Kx) + np.outer(y, sol.Ky)))
    out = []
    for j in range(1, len(sol.seq) - 1):
        key = st.layers[j - 1]['key']
        M = sol.seq[j][0]
        if key in seen:
            continue
        seen[key] = True
        W, V, q = M.W, M.V, M.q
        mflux = np.real(np.sum(W[:N] * np.conj(V[N:]) - W[N:] * np.conj(V[:N]), axis=0))   # per unit amplitude
        cp = sol.cp[j]                                                                     # (2N, npol)
        P = (np.abs(cp) ** 2) * mflux[:, None] / inc[None, :]
        Ps = P.sum(axis=1)
        carry = [k for k in np.argsort(-Ps) if Ps[k] > 1e-4 * max(Ps.max(), 1e-30)][:top]
        rest = [k for k in np.argsort(q.imag) if k not in carry][:max(0, top - len(carry))]
        rows = []
        for r, k in enumerate(carry + rest):
            im = float(q[k].imag)
            row = {'k': int(k), 'neff': float(q[k].real), 'kappa': im, 'L': float(1 / (2 * k0 * im)) if im > 1e-12 else None,
                   'P': P[k].tolist(), 'carry': bool(k in carry)}
            if r < nprof:
                ex, ey = W[:N, k], W[N:, k]
                hx, hy = V[:N, k], V[N:, k]
                ez = -M.Ezi @ (sol.Kx * hy - sol.Ky * hx)
                E2 = np.abs(ph @ ex) ** 2 + np.abs(ph @ ey) ** 2 + np.abs(ph @ ez) ** 2
                row['profile'] = b64f(E2 / max(E2.max(), 1e-30))
            rows.append(row)
        mats = []
        mat = material_index(sol, rasters, sol.tops[j - 1] + 0.5 * sol.seq[j][1], x, y, mats)
        out.append({'key': key, 'layer': j - 1, 'z0': float(sol.tops[j - 1]), 'd': float(sol.seq[j][1]), 'uniform': bool(M.uniform),
                    'modes': rows, **dims, 'mat': b64f(mat.astype(np.float32)), 'mats': mats})
    return out


def mode_detail(sol, rasters, layer, k, nx=160, ng=72):
    """One eigen-mode of layer `layer` (0-based in the stack) for animation: complex E on the cut along a1 through
    the cell center and on the plan grid (scaled to max |E| = 1), its q, and the layer thickness."""
    st = sol.stack
    j = layer + 1
    M, d = sol.seq[j]
    N, k0 = sol.N, sol.k0
    ex, ey = M.W[:N, k], M.W[N:, k]
    hx, hy = M.V[:N, k], M.V[N:, k]
    ez = -M.Ezi @ (sol.Kx * hy - sol.Ky * hx)
    amps = np.stack([ex, ey, ez])                                          # (3, N)
    dvec, _, c, L, s0, s1 = cut_geometry(st, {'dir': 'a1'})
    s = np.linspace(s0, s1, nx)
    xl, yl = c[0] + s * dvec[0], c[1] + s * dvec[1]
    xp, yp, dims = plan_grid(st, ng)
    zm = sol.tops[j - 1] + 0.5 * d
    out = {'layer': layer, 'k': int(k), 'q': [float(M.q[k].real), float(M.q[k].imag)], 'k0': k0, 'd': float(d), 'z0': float(sol.tops[j - 1])}
    fl = np.exp(1j * k0 * (np.outer(xl, sol.Kx) + np.outer(yl, sol.Ky))) @ amps.T     # (nx, 3)
    fp = np.exp(1j * k0 * (np.outer(xp, sol.Kx) + np.outer(yp, sol.Ky))) @ amps.T     # (pts, 3)
    scale = 1 / max(np.sqrt((np.abs(fp) ** 2).sum(axis=1)).max(), np.sqrt((np.abs(fl) ** 2).sum(axis=1)).max(), 1e-30)
    fl *= scale
    fp *= scale
    mats = []
    out['line'] = {'s': s.tolist(), 'E': [[b64f(fl[:, i].real), b64f(fl[:, i].imag)] for i in range(3)],
                   'mat': b64f(material_index(sol, rasters, zm, xl, yl, mats).astype(np.float32)), 'mats': mats}
    mats2 = []
    out['plan'] = {**dims, 'E': [[b64f(fp[:, i].real), b64f(fp[:, i].imag)] for i in range(3)],
                   'mat': b64f(material_index(sol, rasters, zm, xp, yp, mats2).astype(np.float32)), 'mats': mats2}
    return out


def detail(model, rasters, sol, req):
    """Extra pictures of a solved condition: cuts (list of cut specs), plan (depths, ng), mode (layer, k)."""
    out = {}
    air = 0.25 * sol.lam
    if req.get('cuts'):
        out['cuts'] = [cross_section(sol, rasters, c, air) for c in req['cuts']]
    if req.get('plan'):
        p = req['plan']
        out['plan'] = plan_views(sol, rasters, [float(z) for z in p['depths']], int(p.get('ng', 110)))
    if req.get('mode'):
        m = req['mode']
        out['mode'] = mode_detail(sol, rasters, int(m['layer']), int(m['k']))
    if req.get('regions'):
        g = req['regions']
        out['regions'] = region_indices(sol, rasters, float(g.get('side', 10.0)), int(g.get('nz', 150)), rois=g.get('rois') or ())
    return out


def quick(st, lam, theta, phi, nharm, factor, rasters=None, regions=None, fast=False):
    """R, T and absorption per layer for both polarizations (spectrum / convergence tasks); with `regions`
    ({side, rois, nz}) also the region indices of this wavelength (compact). fast: R, T and the 0th-order R only
    (S-matrix path with doubling of repeated layer runs, used when the stack has enough repeats; no per-layer
    absorption)."""
    kx, ky = incidence(lam, theta, phi, st.ambient)
    mn = harmonics(st.a1, st.a2, int(nharm), st.one_d)
    if fast and not regions and doubling_gain(st) >= 24:
        f = fast_rt(st, lam, kx, ky, mn, factor=factor)
        return {'lam': lam, 'nharm': int(len(mn)), 'R': f['R'].tolist(), 'T': f['T'].tolist(), 'R0': f['R0'].tolist(), 'fast': True}
    sol = solve(st, lam, kx, ky, mn, factor=factor)
    en = sol.energy()
    R0 = sol.reflected()[0][sol.i0]
    out = {'lam': lam, 'nharm': int(len(mn)), 'R': en['R'].tolist(), 'T': en['T'].tolist(), 'A': en['A'].T.tolist(),
           'R0': R0.tolist(), 'balance': (en['R'] + en['T'] + en['A'].sum(axis=0) - 1).tolist(), 'spurious': spurious(st, en).tolist()}
    if regions and rasters is not None:
        out['regions'] = region_indices(sol, rasters, float(regions.get('side', 10.0)), int(regions.get('nz', 60)),
                                        ng=40, rois=regions.get('rois') or (), compact=True)
    return out


# --- region indices ------------------------------------------------------------------------------------------------

ZONES = ('홀 사이 막', '홀 중심부', '홀 가장자리 띠')


def zone_map(cov, a1, a2, side, ng):
    """Zones of one layer on an ng x ng fractional cell grid (ng x 1 for a 1D raster): 0 = film between the
    features (the material that covers the cell border), 1 = core of the feature at the cell center, 2 = the band of
    that feature within `side` nm of its wall. The cell is centered on the feature, so its border lies between
    features."""
    from scipy import ndimage
    mats = list(cov)
    nu, nv = next(iter(cov.values())).shape
    gu, gv = ng, (ng if nv > 1 else 1)
    iu = np.minimum(nu - 1, ((np.arange(gu) + 0.5) / gu * nu).astype(int))
    iv = np.minimum(nv - 1, ((np.arange(gv) + 0.5) / gv * nv).astype(int))
    stack = np.stack([cov[m][np.ix_(iu, iv)] for m in mats]) if mats else np.zeros((1, gu, gv))
    idx = stack.argmax(0) + 1
    idx[stack.max(0) < 0.5] = 0
    border = np.concatenate([idx[0, :], idx[-1, :]] + ([idx[:, 0], idx[:, -1]] if gv > 1 else []))
    film = np.bincount(border.ravel()).argmax()
    nonfilm = idx != film
    zone = np.zeros((gu, gv), np.int8)
    if not nonfilm.any():
        return zone
    lab, n = ndimage.label(nonfilm, structure=np.ones((3, 3)) if gv > 1 else None)
    c = lab[gu // 2, gv // 2]
    if c == 0:
        cents = ndimage.center_of_mass(nonfilm, lab, range(1, n + 1))
        d = [np.hypot(cu - (gu - 1) / 2, cv - (gv - 1) / 2) for cu, cv in cents]
        if min(d) > 0.25 * gu:
            return zone
        c = int(np.argmin(d)) + 1
    feat = lab == c
    # wall band: feature pixels within `side` nm of the outside = feature minus its erosion by a Cartesian disk
    # (built in fractional pixels so it is exact for oblique cells too), with periodic wrap-around
    h1, h2 = np.hypot(*a1) / gu, (np.hypot(*a2) / gv if gv > 1 else np.inf)
    ri = int(np.ceil(side / min(h1, h2) * 1.2)) + 1
    rj = ri if gv > 1 else 0
    di, dj = np.meshgrid(np.arange(-ri, ri + 1), np.arange(-rj, rj + 1), indexing='ij')
    ox = di * a1[0] / gu + (dj * a2[0] / gv if gv > 1 else 0)
    oy = di * a1[1] / gu + (dj * a2[1] / gv if gv > 1 else 0)
    elem = ox ** 2 + oy ** 2 <= side * side
    pad = np.pad(feat, ((ri, ri), (rj, rj)), mode='wrap')
    core = ndimage.binary_erosion(pad, structure=elem, border_value=1)[ri:ri + gu, rj:rj + gv]
    zone[feat] = 2
    zone[feat & core] = 1
    return zone


_ZCACHE = {}


def fields_fast(sol, z, x, y, phs, gkey):
    """E and H at points (x, y) of depth z like Solution.fields_at, reusing the harmonic phase matrix of the grid
    (the same points are evaluated at every depth)."""
    if gkey not in phs:
        phs[gkey] = np.exp(1j * sol.k0 * (np.outer(x, sol.Kx) + np.outer(y, sol.Ky)))
    ph = phs[gkey]
    a = sol.amplitudes(z)
    E = np.stack([ph @ a['ex'], ph @ a['ey'], ph @ a['ez']], axis=1)
    M = a['M']
    if M.mat is not None and M.mat.get('nfield') is not None:
        E = sol._normal_fix(E, a, ph, x, y, M)
    H = np.stack([ph @ a['hx'], ph @ a['hy'], ph @ a['hz']], axis=1)
    return E, H


def zone_map_cached(key, cov, a1, a2, side, ng):
    """zone_map with a small per-process cache (spectrum workers solve the same layers at every wavelength)."""
    k = (key, round(float(side), 6), ng, tuple(np.round(a1, 9)), tuple(np.round(a2, 9)), id(cov))
    if k not in _ZCACHE:
        if len(_ZCACHE) > 2000:
            _ZCACHE.clear()
        _ZCACHE[k] = zone_map(cov, a1, a2, side, ng)
    return _ZCACHE[k]


def roi_mask(roi, x, y, a1, a2):
    """Points (x, y) of the cell that lie in a user region (any periodic copy). The region is given in plan
    coordinates around the cell center: cu along a1, cw perpendicular to it (nm); shape 'circle' (radius r) or
    'rect' (half sizes hu, hw)."""
    c0 = 0.5 * (a1 + a2)
    u = a1 / np.linalg.norm(a1)
    w = np.array([-u[1], u[0]])
    inside = np.zeros(len(x), bool)
    for i in (-2, -1, 0, 1, 2):
        for j in (-2, -1, 0, 1, 2):
            dx = x + i * a1[0] + j * a2[0] - c0[0]
            dy = y + i * a1[1] + j * a2[1] - c0[1]
            pu = dx * u[0] + dy * u[1] - float(roi.get('cu', 0))
            pw = dx * w[0] + dy * w[1] - float(roi.get('cw', 0))
            if roi.get('shape') == 'rect':
                inside |= (np.abs(pu) <= float(roi.get('hu', 10))) & (np.abs(pw) <= float(roi.get('hw', 10)))
            else:
                inside |= pu * pu + pw * pw <= float(roi.get('r', 10)) ** 2
    return inside


def region_indices(sol, rasters, side=10.0, nzt=150, ng=56, rois=(), compact=False):
    """Where the light goes, region by region of the top view, versus depth.

    Regions: the three automatic zones (film between holes, hole core, band along the hole wall; recut in every
    layer from its own cross-section) and the user regions (columns of the drawn shape, optionally limited to a depth
    range z0..z1, may overlap anything). Per region and depth sample: the share of the incident power flowing down
    through it, its mean |E|^2, |Ez|^2 / |E|^2 and area; per region the absorbed share. Indices: entering share at
    the top, penetration depth, bottom reach, mean / peak enhancement, absorption, wall / core intensity ratio. All
    powers are fractions of the incident power. compact: indices only (no depth profiles or pictures)."""
    st = sol.stack
    a1, a2 = st.a1, st.a2
    n = len(sol.seq)
    P = sol.npol
    inc = sol.incident_flux()
    zones_of, pts, roi_of = {}, {}, {}
    for j in range(1, n):
        key = st.layers[j - 1]['key'] if j < n - 1 else st.substrate
        if key in zones_of:
            continue
        zm = zone_map_cached(key, rasters[key], a1, a2, side, ng)
        zones_of[key] = zm
        if zm.shape not in pts:
            gu, gv = zm.shape
            u = (np.arange(gu) + 0.5) / gu
            v = (np.arange(gv) + 0.5) / gv if gv > 1 else np.array([0.5])
            U, V = np.meshgrid(u, v, indexing='ij')
            pts[zm.shape] = ((U * a1[0] + V * a2[0]).ravel(), (U * a1[1] + V * a2[1]).ravel())
            roi_of[zm.shape] = [roi_mask(r, *pts[zm.shape], a1, a2) for r in rois]
    names = [ZONES[0], ZONES[1], ZONES[2] + f' (벽에서 {side:g} nm)'] + [r.get('name') or f'사용자 영역 {i + 1}' for i, r in enumerate(rois)]
    kinds = ['zone'] * 3 + ['roi'] * len(rois)
    NR = len(names)
    tot = max(sol.depth, 1e-9)
    zs, ws, lay = [], [], []
    for j in range(1, n - 1):
        d = sol.seq[j][1]
        m = int(np.clip(np.ceil(d / (tot / nzt)), 1, 12))
        for q in range(m):
            zs.append(sol.tops[j - 1] + (q + 0.5) * d / m)
            ws.append(d / m)
            lay.append(j)
    zs.append(sol.depth + 1e-6); ws.append(0.0); lay.append(n - 1)
    NZ = len(zs)
    flux = np.zeros((NR, P, NZ)); E2m = np.zeros((NR, P, NZ)); Ez = np.zeros((NR, P, NZ)); area = np.zeros((NR, NZ))
    peak = np.zeros((NR, P)); peak_at = np.zeros((NR, P, 3)); absb = np.zeros((NR, P))
    phs = {}
    c0 = 0.5 * (a1 + a2)
    for t, (z, w, j) in enumerate(zip(zs, ws, lay)):
        key = st.layers[j - 1]['key'] if j < n - 1 else st.substrate
        zm = zones_of[key].ravel()
        x, y = pts[zones_of[key].shape]
        E, H = fields_fast(sol, z, x, y, phs, zones_of[key].shape)
        e2 = np.sum(np.abs(E) ** 2, axis=1)
        sz = np.real(E[:, 0] * np.conj(H[:, 1]) - E[:, 1] * np.conj(H[:, 0]))
        ab = sol.k0 * np.imag(sol.eps_at(z, x, y))[:, None] * e2
        npx = len(zm)
        masks = [zm == q for q in range(3)]
        for r, mk in zip(rois, roi_of[zones_of[key].shape]):
            inz = ('z0' not in r or r['z0'] is None or z >= float(r['z0'])) and ('z1' not in r or r['z1'] is None or z <= float(r['z1']))
            masks.append(mk if inz else np.zeros_like(mk))
        for q, sel in enumerate(masks):
            cnt = sel.sum()
            area[q, t] = cnt / npx
            if not cnt:
                continue
            flux[q, :, t] = sz[sel].sum(axis=0) / npx / inc
            E2m[q, :, t] = e2[sel].mean(axis=0)
            Ez[q, :, t] = (np.abs(E[sel, 2]) ** 2).sum(axis=0) / np.maximum(e2[sel].sum(axis=0), 1e-30)
            absb[q] += ab[sel].sum(axis=0) / npx / inc * w
            if j < n - 1:
                k = np.argmax(e2[sel], axis=0)
                for p in range(P):
                    if e2[sel][k[p], p] > peak[q, p]:
                        peak[q, p] = e2[sel][k[p], p]
                        peak_at[q, p] = (z, x[sel][k[p]] - c0[0], y[sel][k[p]] - c0[1])
    zarr = np.array(zs)
    warr = np.array(ws)
    struct = zarr < sol.depth
    ind = []
    for q in range(NR):
        have = area[q] > 0
        row = {'name': names[q], 'kind': kinds[q], 'present': bool((have & struct).any())}
        if not row['present']:
            ind.append(row)
            continue
        f = flux[q]
        first = int(np.argmax(have & struct))
        last = int(len(zarr) - 1 - np.argmax((have & struct)[::-1]))
        wsum = warr[have & struct]
        row['area_top'] = float(area[q, first])
        row['top_z'] = float(zarr[first])
        row['flux_top'] = f[:, first].tolist()
        row['flux_max'] = f[:, have].max(axis=1).tolist()
        row['bottom_z'] = float(zarr[last])
        row['flux_bottom'] = f[:, last].tolist()
        pen = []
        for p in range(P):
            fp = np.where(have, f[p], np.nan)
            i0 = int(np.nanargmax(np.where(struct, fp, np.nan)))
            m = fp[i0]
            below = np.where((zarr > zarr[i0]) & have & (fp < m / np.e))[0]
            pen.append(float(zarr[below[0]] - zarr[i0]) if len(below) and m > 0 else None)
        row['penetration'] = pen
        row['E2_mean'] = [float(np.average(E2m[q, p][have & struct], weights=wsum)) if wsum.sum() > 0 else 0.0 for p in range(P)]
        row['E2_peak'] = peak[q].tolist()
        row['peak_at'] = peak_at[q].tolist()
        row['Ez_frac'] = [float(np.average(Ez[q, p][have & struct], weights=wsum)) if wsum.sum() > 0 else 0.0 for p in range(P)]
        row['absorbed'] = absb[q].tolist()
        ind.append(row)
    both = (area[1] > 0) & (area[2] > 0) & struct
    side_core = [float(np.average(E2m[2, p][both], weights=warr[both]) / max(np.average(E2m[1, p][both], weights=warr[both]), 1e-30))
                 if both.any() and warr[both].sum() > 0 else None for p in range(P)]
    out = {'zones': names, 'kinds': kinds, 'side': side, 'indices': ind, 'sideCore': side_core, 'depth': sol.depth}
    if compact:
        return out
    xp, yp, dims = plan_grid(st, 110)
    maps = {}
    for key, zm in zones_of.items():
        iu, iv = sol._pixel(xp, yp, zm.shape)
        maps[key] = b64f(zm[iu, iv].astype(np.float32))
    keys = [(st.layers[j - 1]['key'] if j < n - 1 else st.substrate) for j in lay]
    out.update({'z': zarr.tolist(), 'w': ws, 'layerIdx': [j - 1 for j in lay], 'keys': keys,
                'flux': flux.tolist(), 'E2': E2m.tolist(), 'Ez': Ez.tolist(), 'area': area.tolist(), 'total': flux[:3].sum(axis=0).tolist(),
                'plan': {**dims, 'maps': maps}})
    return out


__all__ = ['run', 'quick', 'reciprocal']
