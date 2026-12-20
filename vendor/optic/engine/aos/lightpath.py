"""Light path view: how the light of one illumination (a plane wave, or a mode's illumination directions summed in
intensity) reaches the defect of the perfect structure, and how light scattered at the defect gets back out (by
reciprocity: light sent in from the detection direction).

For one direction: a vertical cut through the defect (|E|^2 of all, down-going and up-going light, the in-plane
Poynting vector for flow lines), the defect drawn as a mask on the same grid, |E|^2 versus depth averaged over the
defect's footprint, the reach at the defect (defect.field_gram) and, for the illumination, the energy budget
(reflection, absorption per material, substrate) with the reflection the structure would have without a reflecting
substrate. Polarization states are (coefficients over the solve's s, p columns, weight), as defect.mode_states.
"""
import numpy as np

from . import analysis, defect
from .rcwa import Stack


def _states_fields(F, states):
    """Fields of each state: F (pts, 3, npol) -> list of ((pts, 3), weight)."""
    return [(F @ c, w) for c, w in states]


def cut_spec(st, vox, spec):
    """The cut through the defect center (or the cell center without a defect) along spec['dir']."""
    s = dict(spec)
    if vox is not None:
        s['center'] = np.real(np.asarray(vox['center'], complex)).tolist()
    return s


def defect_mask(vox, d, nvec, c, s, z):
    """Cells of the cut grid (nz, nx) that hold the defect: voxel points within half a pixel of the cut plane."""
    mask = np.zeros((len(z), len(s)), np.uint8)
    if vox is None:
        return mask
    ws = defect.voxel_weights(vox)
    wmax = max(float(w.max()) for w in ws) or 1.0
    ds = s[1] - s[0] if len(s) > 1 else 1.0
    dzs = np.diff(z).mean() if len(z) > 1 else 1.0
    for g, w in zip(vox['groups'], ws):
        x, y = np.asarray(g['x']), np.asarray(g['y'])
        if len(x) > 1:
            pts = np.column_stack([x, y])
            sub = pts[:: max(1, len(pts) // 400)]
            dd = np.sqrt(((sub[:, None, :] - pts[None, :, :]) ** 2).sum(-1))
            dd[dd < 1e-9] = np.inf
            h = float(np.median(dd.min(axis=1)))
        else:
            h = 2 * ds
        h = max(h, ds)
        rel = np.column_stack([x - c[0], y - c[1]])
        across = rel @ nvec
        along = rel @ d
        near = np.abs(across) <= 0.5 * h + 1e-9
        zs = np.asarray(g['zs'])
        hz = max(float(np.median(np.diff(np.unique(zs)))) if len(np.unique(zs)) > 1 else 2 * float(g['wz'][0]), dzs)
        strong = w.max(axis=0) > 0.01 * wmax                       # (P,)
        for p in np.nonzero(near & strong)[0]:
            ix = np.nonzero(np.abs(s - along[p]) <= 0.5 * h + 0.5 * ds)[0]
            for zz in zs:
                iz = np.nonzero(np.abs(z - zz) <= 0.5 * hz + 0.5 * dzs)[0]
                if len(ix) and len(iz):
                    mask[iz[0]:iz[-1] + 1, ix[0]:ix[-1] + 1] = 1
    return mask


def drawn_mask(Dd, d, c, s, z, tol=0.03):
    """Cells of the cut grid (nz, nx) where the drawn defect differs from the reference, read straight from the
    drawn slices (pixel h of the browser's raster): exact for solid changes, where the voxels of the scattering
    calculation are merged into coarser blocks and drew a filled plug as a hollow outline."""
    mask = np.zeros((len(z), len(s)), np.uint8)
    h, x0, y0 = float(Dd['h']), float(Dd['x0']), float(Dd['y0'])
    x, y = c[0] + s * d[0], c[1] + s * d[1]
    gi, gj = np.floor((x - x0) / h).astype(int), np.floor((y - y0) / h).astype(int)
    for r in defect.drawn_runs(Dd):
        rows = np.nonzero((z >= r['z0']) & (z < r['z1']))[0]
        if not len(rows):
            continue
        mats = set(r['ref']) | set(r['def'])
        shape = (r['ni'], r['nj'])
        tot_r = sum(r['ref'].get(m, np.zeros(shape)) for m in mats) if mats else np.zeros(shape)
        tot_d = sum(r['def'].get(m, np.zeros(shape)) for m in mats) if mats else np.zeros(shape)
        diff = sum(np.abs(r['def'].get(m, 0) - r['ref'].get(m, 0)) for m in mats) + np.abs(np.clip(1 - tot_d, 0, 1) - np.clip(1 - tot_r, 0, 1))
        ii, jj = gi - r['i0'], gj - r['j0']
        ok = (ii >= 0) & (ii < r['ni']) & (jj >= 0) & (jj < r['nj'])
        hit = np.zeros(len(s), bool)
        hit[ok] = diff[ii[ok], jj[ok]] > tol
        mask[rows[:, None], np.nonzero(hit)[0][None, :]] = 1
    return mask


def footprint(vox, nmax=150):
    """Lateral points of the defect (subsampled) and its depth range."""
    pts = np.concatenate([np.column_stack([g['x'], g['y']]) for g in vox['groups']])
    pts = np.unique(np.round(np.real(pts), 3), axis=0)
    pts = pts[:: max(1, len(pts) // nmax)]
    zs = np.concatenate([g['zs'] for g in vox['groups']])
    return pts, [float(zs.min()), float(zs.max())]


def direction_maps(st, rasters, vox, lam, kx, ky, nharm, factor, states, spec, air=150.0, budget=False):
    """Everything the view needs from one direction, intensities summed over the states (weights)."""
    sol = defect.solve_at(st, lam, kx, ky, nharm, factor)
    s2 = cut_spec(st, vox, spec)
    d, nvec, c, L, s0, s1 = analysis.cut_geometry(st, s2)
    if 'center' in s2:
        c = np.asarray(s2['center'], float) + float(s2.get('offset', 0.0)) * nvec
    nx, nz = int(spec.get('nx', 160)), int(spec.get('nz', 300))
    z = np.linspace(float(spec['z0']), float(spec['z1']), nz) if 'z0' in spec else analysis.depth_grid(sol, nz, air)
    s = np.linspace(s0, s1, nx)
    x, y = c[0] + s * d[0], c[1] + s * d[1]
    inc = sol.incident_flux()
    out = {k: np.zeros((nz, nx), np.float32) for k in ('E2', 'E2d', 'E2u', 'Su', 'Sz', 'Ab')}
    mats, mat = [], np.zeros((nz, nx), np.uint8)
    for iz, zz in enumerate(z):
        Fb = sol.fields_at(zz, x, y)
        Ed = sol.fields_at(zz, x, y, which=('E',), part='down')['E']
        Eu = sol.fields_at(zz, x, y, which=('E',), part='up')['E']
        im = np.imag(sol.eps_at(zz, x, y)) if zz >= 0 else np.zeros(nx)
        for c_, w in states:
            E, H = Fb['E'] @ c_, Fb['H'] @ c_
            n_in = float(np.real(np.conj(c_) @ (inc * c_))) or 1.0       # incident flux of the state (s, p orthogonal)
            e2 = np.sum(np.abs(E) ** 2, axis=1)
            out['E2'][iz] += w * e2
            out['E2d'][iz] += w * np.sum(np.abs(Ed @ c_) ** 2, axis=1)
            out['E2u'][iz] += w * np.sum(np.abs(Eu @ c_) ** 2, axis=1)
            Sv = np.real(np.cross(E, np.conj(H), axis=1))
            out['Su'][iz] += w * (Sv[:, 0] * d[0] + Sv[:, 1] * d[1]) / n_in
            out['Sz'][iz] += w * Sv[:, 2] / n_in
            out['Ab'][iz] += w * sol.k0 * im * e2 / n_in
        mat[iz] = analysis.material_index(sol, rasters, zz, x, y, mats)
    res = {'s': s, 'z': z, 'd': d, 'n': nvec, 'c': c, 'L': L, 'maps': out, 'mat': mat, 'mats': mats}
    # depth profile over the defect footprint (or the cut center)
    if vox is not None:
        pts, zr = footprint(vox)
    else:
        pts, zr = np.array([[c[0], c[1]]]), None
    prof = {k: np.zeros(nz) for k in ('all', 'down', 'up')}
    for iz, zz in enumerate(z):
        for part, key in (('both', 'all'), ('down', 'down'), ('up', 'up')):
            E = sol.fields_at(zz, pts[:, 0], pts[:, 1], which=('E',), part=part)['E']
            prof[key][iz] = sum(w * float(np.mean(np.sum(np.abs(E @ c_) ** 2, axis=1))) for c_, w in states)
    res['profile'] = {k: v.tolist() for k, v in prof.items()}
    res['zrange'] = zr
    if vox is not None:
        G = defect.field_gram(vox, [defect.group_fields(sol, g) for g in vox['groups']])
        res['reach'] = sum(w * float(np.real(np.conj(c_) @ G @ c_)) for c_, w in states)
    if budget:
        en = sol.energy()
        ab = analysis.absorption_by_material(sol, rasters, en)
        pw = np.zeros(sol.npol)
        for c_, w in states:
            pw += w * np.abs(c_) ** 2
        # pw sums the states' weights (unit polarization vectors): the budget is weighted like the maps
        res['budget'] = {'R': float(en['R'] @ pw), 'T': float(en['T'] @ pw),
                         'materials': {m: float(np.asarray(a) @ pw) for m, a in ab['materials'].items()},
                         'substrate': ab['substrate']['mat'], 'R_nosub': float(no_substrate_R(st, lam, kx, ky, nharm, factor) @ pw)}
    return res


def no_substrate_R(st, lam, kx, ky, nharm, factor):
    """R if the substrate did not reflect: the substrate replaced by a medium with the average permittivity of the
    lowest layer (exact when that layer is uniform; a patterned bottom layer still reflects a little)."""
    if not st.layers:
        return np.zeros(2)
    cov = st.rasters[st.layers[-1]['key']]
    eavg = sum(np.mean(cv) * st.epsmap[m] for m, cv in cov.items()) / (sum(np.mean(cv) for cv in cov.values()) or 1.0)
    rast = dict(st.rasters)
    rast['__nosub'] = {'__match': np.ones((4, 4))}
    em = dict(st.epsmap)
    em['__match'] = complex(eavg)
    s2 = Stack(st.a1, st.a2, st.layers, '__nosub', rast, em, one_d=st.one_d, ambient=st.ambient)
    return np.asarray(defect.solve_at(s2, lam, kx, ky, nharm, factor).energy()['R'])
