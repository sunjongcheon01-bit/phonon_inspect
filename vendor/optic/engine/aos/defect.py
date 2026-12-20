"""Defects in a periodic array and their bright-field / dark-field microscope images (P4).

The perfect array is solved by RCWA. A defect is a local permittivity change around one feature (the one in the
middle of the unit cell, engine coordinates (a1 + a2) / 2). Its light follows from the distorted-wave Born
approximation (DWBA) written with reciprocity:

    far field along k^ with polarization e^:   F_e = k0^2 / (4 pi) * Int E_rec^e(r) . T(r) E_inc(r) dV
    plane-wave (angular spectrum) amplitude:  A(k||) = i F / (2 pi kz)

E_inc is the field of the perfect array under the illumination plane wave (unit amplitude); E_rec^e is the field of
the perfect array under a unit plane wave arriving from the detection direction (in-plane vector -k||) with
polarization e^. Both contain every reflection, diffraction and guided mode of the real stack, so the defect is
driven by the true local field and its light leaves through the true stack. Only the defect's action on itself is
approximated, by a local-field correction in T:
  * moved walls (CD change, displaced / tilted hole): Johnson's form, exact to first order in the displacement
        T = de (I - n n^T) - d(1/eps) eps^2 n n^T        (n: wall normal; tangential E and normal D continuous)
  * volume changes (blocked hole, particle): quasi-static depolarization of a spheroid of the same aspect ratio
        T_i = de / (1 + N_i de / (N_i eps_in + (1 - N_i) eps_out))
The field vector used is F = (Ex, Ey, Ez, Dx, Dy): E with its wall-normal part from D / eps (as in the field maps)
and the in-plane D straight from its Fourier series (continuous across walls), so T is 5 x 5:
T_E (3 x 3) acting on E and T_D (2 x 2) on D. Johnson's form is T_E = de (I - n n^T), T_D = -d(1/eps) n n^T.
Strong, large defects are outside first order. For CD changes and blocked holes there is a third way to get the
field inside the defect ('periodic'): E_inc from an exact RCWA of the array with the change applied in every cell.
It keeps the defect's action on itself (a plug that reflects the guided light of its hole) and is exact in the
periodic limit; for one isolated defect it adds the neighbours' influence on the drive field, which is small when
the effect is local. spec['field']: 'local' (corrections above), 'periodic', 'born' (plain Born, for comparison).

Drawn defects (spec kind 'drawn'): the browser slices the defect structure and the reference structure (the same
process without the defect steps) around the defect and sends both coverages per slice (model['defect']); the
change is their difference, wherever later process steps carried it.

Imaging (Abbe, unit magnification, object-side field) per inspection mode: an illumination aperture (points with
weights, each a source direction), a detector aperture (the detection directions it lets through, and a mask for the
array's background orders), polarization and analyzer. Each illumination direction and polarization is coherent
with itself, intensities add. The image field is the array's reflected orders inside the detector aperture plus
the scattered angular spectrum inside it:
    E(x) = sum_G r_G e^{i (k_i + G) . x} + sum_k A(k) e^{i k . x} dk^2
For a periodic change (the same change in every cell) the same overlap gives the change of the reflected orders,
(2 pi)^2 / A_cell * A(k_i + G); tests/test_defect.py checks this against RCWA of the changed cell.
"""
import numpy as np
from scipy import ndimage

from . import materials
from .lattice import harmonics
from .model import b64f
from .rcwa import solve

VOID = ''
I3 = np.eye(3)
KINDS = ('cd', 'notopen', 'shift', 'particle')
KIND_NAMES = {'cd': '홀 CD 변화', 'notopen': '홀 막힘 (Not open)', 'shift': '홀 위치 이탈 · 기울어짐', 'particle': '표면 파티클'}


# --- geometry helpers -----------------------------------------------------------------------------------------

def _amat(st):
    return np.array([[st.a1[0], st.a2[0]], [st.a1[1], st.a2[1]]])


def center(st):
    return 0.5 * (st.a1 + st.a2)


def mat_eps(st, name, lam):
    """Permittivity of a model material (Studio name), an optical material id, or void ('')."""
    if not name:
        return 1.0 + 0j
    if name in st.epsmap:
        return complex(st.epsmap[name])
    return complex(materials.eps(name, lam))


def channels(st):
    """Material channels of the model (sorted) plus void, and their permittivities."""
    names = sorted({m for cov in st.rasters.values() for m in cov})
    return names + [VOID], np.array([complex(st.epsmap[m]) for m in names] + [1.0 + 0j])


def unit_cov(cov, names):
    """(C, Nu, Nv) coverage per channel, normalized like fourier.eps_grid (overfull pixels scaled, rest void)."""
    shape = next(iter(cov.values())).shape
    tot = sum(cov.values())
    scale = np.where(tot > 1, 1 / np.maximum(tot, 1e-12), 1.0)
    out = np.zeros((len(names),) + shape)
    for i, m in enumerate(names[:-1]):
        if m in cov:
            out[i] = cov[m] * scale
    out[-1] = np.clip(1 - tot * scale, 0, 1)
    return out


def film_channel(U):
    """The matrix material of a layer: the dominant material whose region connects across the periodic cell
    (largest such); features (holes, pillars) are the isolated islands of everything else."""
    dom = np.argmax(U, axis=0)
    Nu, Nv = dom.shape
    best, score = 0, None
    for c in range(U.shape[0]):
        m = dom == c
        if not m.any():
            continue
        lab, _ = ndimage.label(np.tile(m, (2, 2)))
        perc = any(s[0].stop - s[0].start > Nu or s[1].stop - s[1].start > Nv for s in ndimage.find_objects(lab))
        sc = (perc, float(m.mean()))
        if score is None or sc > score:
            best, score = c, sc
    return best


def sample(U, st, X, Y):
    """Bilinear periodic sample of channel coverage U (C, Nu, Nv) at Cartesian points -> (C, *X.shape)."""
    C, Nu, Nv = U.shape
    uv = np.linalg.solve(_amat(st), np.vstack([X.ravel(), Y.ravel()]))
    pu, pv = uv[0] * Nu - 0.5, uv[1] * Nv - 0.5
    i0, j0 = np.floor(pu).astype(int), np.floor(pv).astype(int)
    fu, fv = pu - i0, pv - j0
    i0 %= Nu; j0 %= Nv
    i1, j1 = (i0 + 1) % Nu, (j0 + 1) % Nv
    out = (U[:, i0, j0] * (1 - fu) * (1 - fv) + U[:, i1, j0] * fu * (1 - fv)
           + U[:, i0, j1] * (1 - fu) * fv + U[:, i1, j1] * fu * fv)
    return out.reshape((C,) + X.shape)


class Window:
    """Cartesian grid (indexing [x, y]) of half-width `half` nm and step h around the defect center."""

    def __init__(self, st, half, h, c=None):
        n = 2 * int(np.ceil(half / h)) + 1
        c = center(st) if c is None else np.asarray(c, float)
        t = (np.arange(n) - (n - 1) / 2) * h
        self.n, self.h, self.c = n, h, c
        self.xs, self.ys = c[0] + t, c[1] + t
        self.X, self.Y = np.meshgrid(self.xs, self.ys, indexing='ij')


class LayerGeo:
    """One layer cross-section on the window: sampled coverage U, film channel, feature fraction f, the central
    feature (mask), wall normals and the feature's own material next to its wall (cin)."""

    def __init__(self, U, film, W, rsearch):
        self.U, self.film = U, film
        self.f = np.clip(1 - U[film], 0, 1)
        self.mask = None
        b = self.f > 0.5
        if not b.any():
            return
        lab, _ = ndimage.label(b, structure=np.ones((3, 3)))
        ci = (W.n // 2, W.n // 2)
        L = lab[ci]
        if L == 0:
            d = np.hypot(W.X - W.X[ci], W.Y - W.Y[ci])
            d[lab == 0] = np.inf
            k = np.unravel_index(np.argmin(d), d.shape)
            if d[k] > rsearch:
                return
            L = lab[k]
        m = lab == L
        self.mask = m
        self.isolated = not (m[0].any() or m[-1].any() or m[:, 0].any() or m[:, -1].any())
        sd = np.where(m, -ndimage.distance_transform_edt(m), ndimage.distance_transform_edt(~m)) * W.h
        gx, gy = np.gradient(ndimage.gaussian_filter(sd, 1.0), W.h)
        g = np.hypot(gx, gy) + 1e-12
        self.nrm = np.stack([gx / g, gy / g])              # outward
        self.region = ndimage.binary_dilation(m, iterations=2)
        deep = m & (self.f > 0.98)
        if not deep.any():
            deep = m
        _, idx = ndimage.distance_transform_edt(~deep, return_indices=True)
        self.cin = U[:, idx[0], idx[1]]                     # nearest feature-interior composition
        self.area = float(self.f[m].sum() * W.h ** 2)
        self.req = float(np.sqrt(self.area / np.pi))


def spheroid_N(height, radius):
    """Depolarization factors (N_inplane, N_z) of a spheroid with axis z, semi-axes (radius, radius, height / 2)."""
    c, a = 0.5 * max(float(height), 1e-6), max(float(radius), 1e-6)
    if not (np.isfinite(c) and np.isfinite(a)):
        return 1 / 3, 1 / 3
    r = a / c
    if abs(r - 1) < 1e-6:
        Nz = 1 / 3
    elif r < 1e-3:                       # needle: N_z -> r^2 (ln(2 / r) - 1)
        Nz = r * r * (np.log(2 / r) - 1)
    elif r > 1e3:                        # flat disk: N_z -> 1 - pi / (2 r)
        Nz = 1 - np.pi / (2 * r)
    elif r < 1:
        e = np.sqrt(1 - r * r)
        Nz = (1 - e * e) / e ** 2 * (np.arctanh(e) / e - 1)
    else:
        e = np.sqrt(1 - 1 / (r * r))
        Nz = (1 + e * e) / e ** 3 * (e - np.arctan(e))
    Nz = float(np.clip(Nz, 0.0, 1.0))
    return (1 - Nz) / 2, Nz


# --- the defect: permittivity change as voxel groups ----------------------------------------------------------

def _shell_T(dcov, U, nrm, epsv, local):
    """Johnson tensor (P, 5, 5) for wall displacements; dcov, U (C, P); nrm (2, P)."""
    de = epsv @ dcov
    T = np.zeros((dcov.shape[1], 5, 5), complex)
    if not local:
        T[:, :3, :3] = de[:, None, None] * I3
        return T
    dinv = (1 / epsv) @ dcov
    n3 = np.zeros((dcov.shape[1], 3))
    n3[:, 0], n3[:, 1] = nrm[0], nrm[1]
    nn = n3[:, :, None] * n3[:, None, :]
    T[:, :3, :3] = de[:, None, None] * (I3 - nn)
    T[:, 3:, 3:] = -dinv[:, None, None] * nn[:, :2, :2]
    return T


def _volume_T(de, eps_in, eps_out, N, local):
    """Depolarization-corrected tensor (P, 5, 5) for a volume change de (P,), spheroid factors N = (N_xy, N_z)."""
    T = np.zeros((len(de), 5, 5), complex)
    for ax, Ni in ((0, N[0]), (1, N[0]), (2, N[1])):
        T[:, ax, ax] = de if not local else de / (1 + Ni * de / (Ni * eps_in + (1 - Ni) * eps_out))
    return T


def _coarsen(W, sel, T, b):
    """Sum T (P, 3, 3, already per area) over b x b pixel blocks of the window; block centers as points."""
    ii, jj = np.nonzero(sel)
    bi, bj = ii // b, jj // b
    key = bi * (W.n // b + 2) + bj
    uk, inv = np.unique(key, return_inverse=True)
    Ts = np.zeros((len(uk), 5, 5), complex)
    np.add.at(Ts, inv, T * W.h ** 2)
    cnt = np.bincount(inv)
    x = np.bincount(inv, W.X[ii, jj]) / cnt
    y = np.bincount(inv, W.Y[ii, jj]) / cnt
    return x, y, Ts


def build(st, spec, lam, vmax=40000):
    """Voxel groups of the defect described by spec (see KINDS) for stack st at wavelength lam.

    Returns {groups: [{x, y (P,), zs, wz (nz,), T (P, 3, 3) per unit thickness, layer}], info, preview}.
    The rows of one group share their points and T; zs are sub-slice midpoints (fields are sampled there)."""
    kind = spec.get('kind', 'cd')
    field = spec.get('field') or ('periodic' if kind == 'notopen' else 'local')
    if field == 'periodic' and kind not in ('cd', 'notopen'):
        field = 'local'
    local = spec.get('local', field == 'local')
    names, epsv = channels(st)
    nk_max = max(float(np.sqrt(np.abs(epsv)).max()), float(np.sqrt(abs(st.ambient))))   # |n + ik| (Re eps < 0 for metals)
    # depth: sub-slices of <= lambda / (6 n) with 2 Gauss points each (the product of the two fields oscillates
    # at twice the wavenumber; midpoints every lambda / 10n still miss several %)
    dzmax = float(np.clip(lam / (6 * nk_max), 3.0, 30.0))
    a1, a2 = st.a1, st.a2
    pmax, pmin = max(np.hypot(*a1), np.hypot(*a2)), min(np.hypot(*a1), np.hypot(*a2))
    info = {'kind': kind, 'name': KIND_NAMES.get(kind, kind), 'notes': [], 'field': field}
    groups, prev_rows = [], []

    if kind == 'particle':
        return _particle(st, spec, lam, info, local, vmax)

    # layer geometry on the window
    shift_max = 0.0
    if kind == 'shift':
        tilt = np.radians(float(spec.get('tilt', 0.0)))
        shift_max = np.hypot(float(spec.get('dx', 0)), float(spec.get('dy', 0))) + abs(np.tan(tilt)) * sum(L['d'] for L in st.layers)
    half = 0.6 * pmax + max(0.0, float(spec.get('delta', 0))) + shift_max + 4.0
    # window step: the finest raster pixel of the patterned layers
    h = np.inf
    for key in {L['key'] for L in st.layers}:
        if st.uniform_eps(key) is None:
            sh = next(iter(st.rasters[key].values())).shape
            h = min(h, np.hypot(*a1) / sh[0], np.hypot(*a2) / sh[1] if sh[1] > 1 else np.inf)
    h = float(h if np.isfinite(h) else pmin / 64)
    h = max(h, half / 220)                                  # keep the window grid <= ~440^2
    units = {}
    for key in {L['key'] for L in st.layers}:
        U0 = unit_cov(st.rasters[key], names)
        units[key] = (U0, film_channel(U0))
    c = feature_center(st, units, half, h, pmin)
    W = Window(st, half, h, c)
    geo = {key: LayerGeo(sample(U0, st, W.X, W.Y), film, W, 0.35 * pmin) for key, (U0, film) in units.items()}
    tops = np.concatenate([[0.0], np.cumsum([L['d'] for L in st.layers])])
    has = [geo[L['key']].mask is not None for L in st.layers]
    if not any(has):
        raise ValueError('셀 가운데에서 홀(패턴)을 찾지 못했습니다. 단위셀 중심이 홀 위에 있는지 확인하세요.')
    zfeat = (float(tops[has.index(True)]), float(tops[len(has) - has[::-1].index(True)]))
    info['feature_depth'] = zfeat
    z0 = float(spec.get('z0', zfeat[0]) if spec.get('z0') is not None else zfeat[0])
    z1 = float(spec.get('z1', zfeat[1]) if spec.get('z1') is not None else zfeat[1])
    if z1 <= z0:
        raise ValueError('결함 깊이 범위가 비어 있습니다 (시작 < 끝).')
    info['z_range'] = (z0, z1)
    fill = spec.get('fill')

    rows = []          # (layer j, zs, wz, sel, dcov (C, P), T (P,5,5)) on the fine grid; coarsened after counting
    reqs = []
    maps = {}          # layer j -> (z from, z to, sel, dcov): the change as a cross-section (for field 'periodic')
    fill_eps = None
    for j, L in enumerate(st.layers):
        g = geo[L['key']]
        if g.mask is None:
            continue
        t0, d = tops[j], L['d']
        # Gauss points on the part of the layer inside the depth range [z0, z1] (points of the whole layer cut at
        # the range would keep their full weights and get the volume wrong when the range ends inside a sub-slice)
        za, zb = max(z0, t0), min(z1, t0 + d)
        if zb - za <= 1e-9:
            continue
        dd = zb - za
        nsub = max(1, int(np.ceil(dd / dzmax)))
        gq = 0.5 / np.sqrt(3)
        zs = za + (np.repeat(np.arange(nsub), 2) + 0.5 + np.tile([-gq, gq], nsub)) * dd / nsub
        wz = np.full(len(zs), dd / nsub / 2)
        if not g.isolated:
            info['notes'].append('가운데 패턴이 창 밖까지 이어집니다 (고립된 홀이 아님) — 결함을 창 안으로 한정해 계산')
        reqs.append(g.req)
        U, f, m = g.U, g.f, g.region
        e_film = np.zeros(len(names)); e_film[g.film] = 1
        if kind == 'cd':
            delta = float(spec.get('delta', 0.0))
            # wall moved along its normal: f_new(x) = f(x - delta n(x))
            px = (W.X - W.xs[0]) / h - delta * g.nrm[0] / h
            py = (W.Y - W.ys[0]) / h - delta * g.nrm[1] / h
            fm = np.where(g.region | ndimage.binary_dilation(g.mask, iterations=int(np.ceil(abs(delta) / h)) + 2), f, 0)
            fn = ndimage.map_coordinates(fm, [px, py], order=1, mode='nearest')
            df = fn - fm
            sel = np.abs(df) > 1e-5
            dcov = df[sel][None, :] * (g.cin[:, sel] - e_film[:, None])
            T = _shell_T(dcov, U[:, sel], g.nrm[:, sel], epsv, local)
            rows.append((j, zs, wz, sel, dcov, T, (max(z0, t0), min(z1, t0 + d))))
            maps[j] = (max(z0, t0), min(z1, t0 + d), sel, dcov, None)
        elif kind == 'notopen':
            # fill: None / 'film' = the layer's film, 'void' = empty, a model material, or an optical material id
            e_fill = np.zeros(len(names))
            ext = fill not in (None, 'film', 'void') and fill not in names
            e_fill[g.film if fill in (None, 'film') else -1 if (fill == 'void' or ext) else names.index(fill)] = 1
            sel = m & (f > 1e-5)
            new = (1 - f[sel])[None, :] * e_film[:, None] + f[sel][None, :] * e_fill[:, None]
            dcov = new - U[:, sel]
            de = epsv @ dcov
            if ext:                            # optical material outside the model (e_fill holds void)
                de = de + f[sel] * (mat_eps(st, fill, lam) - epsv[-1])
            H = z1 - z0
            N = spheroid_N(min(H, zfeat[1] - zfeat[0]), g.req)
            eb = epsv @ U[:, sel]
            T = _volume_T(de, eb, epsv[g.film], N, local)
            rows.append((j, zs, wz, sel, dcov, T, (max(z0, t0), min(z1, t0 + d))))
            maps[j] = (max(z0, t0), min(z1, t0 + d), sel, dcov, f[sel] if ext else None)
            if ext:
                fill_eps = mat_eps(st, fill, lam)
        elif kind == 'shift':
            dx, dy = float(spec.get('dx', 0)), float(spec.get('dy', 0))
            tilt, az = np.radians(float(spec.get('tilt', 0))), np.radians(float(spec.get('az', 0)))
            F = (U - (1 - f)[None] * e_film[:, None, None]) * m[None]
            fr = f * m
            for z, w in zip(zs, wz):
                s = np.array([dx, dy]) + np.tan(tilt) * (z - zfeat[0]) * np.array([np.cos(az), np.sin(az)])
                Fs = np.stack([ndimage.shift(F[c], s / h, order=1, mode='constant') for c in range(len(names))])
                fs = ndimage.shift(fr, s / h, order=1, mode='constant')
                D = Fs - F - (fs - fr)[None] * e_film[:, None, None]
                sel = np.abs(D).sum(axis=0) > 1e-5
                if not sel.any():
                    continue
                dcov = D[:, sel]
                T = _shell_T(dcov, U[:, sel], g.nrm[:, sel], epsv, local)
                rows.append((j, np.array([z]), np.array([w]), sel, dcov, T, (z - w, z + w)))
        else:
            raise ValueError(f'알 수 없는 결함 종류: {kind}')
    if not rows:
        raise ValueError('결함이 아무 것도 바꾸지 않습니다 (깊이 범위와 크기를 확인하세요).')
    # optically nothing changed: judged on T, which holds an outside optical fill material (not in epsv @ dcov) too
    if max(float(np.abs(r[5]).max()) for r in rows) < 1e-9:
        raise ValueError('결함이 바꾼 재료들의 광학 상수(n, k)가 같아 광학적으로 달라진 것이 없습니다 (채우는 재료를 바꿔 보세요).')
    nfine = sum(r[3].sum() * len(r[1]) for r in rows)
    b = max(1, int(np.ceil(np.sqrt(nfine / vmax))))
    for j, zs, wz, sel, dcov, T, _ in rows:
        x, y, Ts = _coarsen(W, sel, T, b)
        groups.append({'x': x, 'y': y, 'zs': zs, 'wz': wz, 'T': Ts, 'layer': j + 1})
    info['req'] = float(np.mean(reqs)) if reqs else None
    info['voxel_nm'] = b * h
    info['dz_nm'] = dzmax
    info['nvox'] = int(sum(len(g['x']) * len(g['zs']) for g in groups))
    info['strength'] = _strength(rows, epsv, kind, spec, info)
    info['center'] = W.c.tolist()
    vox = {'groups': groups, 'info': info, 'preview': _preview(st, W, geo, rows, names, epsv, tops, info), 'center': W.c}
    if field == 'periodic':
        base, vox['pmult'] = supercell(st, spec)
        vox['pstack'] = periodic_stack(base, W, names, maps, fill_eps)
        info['notes'].append(_periodic_note(spec))
        info['supercell'] = [int(v) for v in (spec.get('supercell') or [1, 1])]
    return vox


def supercell_mult(spec):
    """Cells of the periodic-defect supercell (spec['supercell'] = [n1, n2] along a1, a2), 1 when absent."""
    sc = spec.get('supercell') or [1, 1]
    return max(1, int(sc[0])) * max(1, int(sc[1]))


def supercell(st, spec):
    """The perfect stack on the supercell n1 a1 x n2 a2 (rasters tiled), the base of the periodic-defect field:
    the change folded into it sits once per n1 x n2 cells, so the neighbouring copies are that far apart (one
    isolated defect as n1, n2 grow). The normal field keeps the unit cell's smoothing, so the perfect supercell is
    the unit cell repeated. Returns (stack, cells)."""
    sc = spec.get('supercell') or [1, 1]
    n1, n2 = max(1, int(sc[0])), max(1, int(sc[1]))
    if st.one_d:
        n2 = 1
    if n1 * n2 == 1:
        return st, 1
    from .rcwa import Stack
    rasters = {k: {m: np.tile(np.asarray(c), (n1, n2)) for m, c in cov.items()} for k, cov in st.rasters.items()}
    area = abs(st.a1[0] * st.a2[1] - st.a1[1] * st.a2[0])
    return Stack(st.a1 * n1, st.a2 * n2, st.layers, st.substrate, rasters, st.epsmap, one_d=st.one_d,
                 ambient=st.ambient, nf_area=st.nf_area or area), n1 * n2


def periodic_stack(st, W, names, maps, fill_eps=None):
    """The stack with the change applied to every cell: layers split at the change's depth limits, cross-sections
    = old coverage + the window change folded back into the unit cell."""
    tops = np.concatenate([[0.0], np.cumsum([L['d'] for L in st.layers])])
    rasters, layers = dict(st.rasters), []
    epsmap = dict(st.epsmap)
    if fill_eps is not None:
        epsmap['__fill'] = fill_eps
    for j, L in enumerate(st.layers):
        if j not in maps:
            layers.append(L)
            continue
        za, zb, sel, dcov, fillf = maps[j]
        t0, t1 = tops[j], tops[j] + L['d']
        old = st.rasters[L['key']]
        Nu, Nv = next(iter(old.values())).shape
        fu, fv = (np.arange(Nu) + 0.5) / Nu, (np.arange(Nv) + 0.5) / Nv
        UU, VV = np.meshgrid(fu, fv, indexing='ij')
        new = {m: np.array(c, float) for m, c in old.items()}
        chans = [(m, dcov[ci]) for ci, m in enumerate(names) if m] + ([('__fill', fillf)] if fillf is not None else [])
        for m, dv in chans:
            D = np.zeros((W.n, W.n))
            D[sel] = dv
            if not np.any(D):
                continue
            acc = np.zeros((Nu, Nv))
            for n1 in (-1, 0, 1):
                for n2 in (-1, 0, 1):
                    px = (UU + n1) * st.a1[0] + (VV + n2) * st.a2[0]
                    py = (UU + n1) * st.a1[1] + (VV + n2) * st.a2[1]
                    acc += ndimage.map_coordinates(D, [(px - W.xs[0]) / W.h, (py - W.ys[0]) / W.h], order=1, cval=0.0)
            new[m] = np.clip(new.get(m, 0.0) + acc, 0, 1)     # void is what is left uncovered
        nkey = f"{L['key']}#d{j}"
        rasters[nkey] = new
        for a, b, k in ((t0, za, L['key']), (za, zb, nkey), (zb, t1, L['key'])):
            if b - a > 1e-6:
                layers.append({'d': b - a, 'key': k})
    from .rcwa import Stack
    return Stack(st.a1, st.a2, layers, st.substrate, rasters, epsmap, one_d=st.one_d, ambient=st.ambient, nf_area=st.nf_area)


def feature_center(st, units, half, h, pmin):
    """Center of the feature nearest the cell center (area-weighted, from the topmost layer that has one): the
    window is put there, so a cell that is not centered on its hole still gives the whole hole."""
    c = center(st)
    for L in st.layers:
        U0, film = units[L['key']]
        if U0.shape[1] < 2 or np.ptp(U0[film]) < 1e-6:
            continue
        for _ in range(2):
            W = Window(st, half, h, c)
            g = LayerGeo(sample(U0, st, W.X, W.Y), film, W, 0.45 * pmin)
            if g.mask is None:
                break
            w = g.f * g.mask
            c = np.array([(W.X * w).sum(), (W.Y * w).sum()]) / w.sum()
        return c
    return c


def _strength(rows, epsv, kind, spec, info):
    """How far into the non-linear regime: max |de| / eps and the size measure of the change."""
    de = max(float(np.abs(epsv @ r[4]).max()) for r in rows)
    out = {'de_max': de}
    if kind == 'cd':
        out['rel'] = abs(float(spec.get('delta', 0))) / max(1e-9, info['req'] or 1)
    return out


def _particle(st, spec, lam, info, local, vmax):
    shape = spec.get('shape', 'sphere')
    D = float(spec.get('size', 40.0))
    H = D if shape == 'sphere' else float(spec.get('height', D))
    names = channels(st)[0]
    a1, a2 = st.a1, st.a2
    pmin = min(np.hypot(*a1), np.hypot(*a2))
    units = {}
    for L in st.layers:
        if L['key'] not in units:
            U0 = unit_cov(st.rasters[L['key']], names)
            units[L['key']] = (U0, film_channel(U0))
    sh = max((u.shape[1] for u, _ in units.values()), default=0)
    c0 = feature_center(st, units, 0.6 * max(np.hypot(*a1), np.hypot(*a2)), pmin / max(32, sh), pmin) if units else center(st)
    c = c0 + np.array([float(spec.get('px', 0)), float(spec.get('py', 0))])
    info['center'] = c0.tolist()
    ep = mat_eps(st, spec.get('mat', 'si'), lam)
    ea = complex(st.ambient)
    hp = float(np.clip(min(D, H) / 12, 1.0, 8.0))
    while (D / hp) ** 2 * (H / hp) > vmax:
        hp *= 1.2
    nx, nz = int(np.ceil(D / hp)), int(np.ceil(H / hp))
    t = (np.arange(nx) + 0.5) * D / nx - D / 2
    X, Y = np.meshgrid(t, t, indexing='ij')
    zc = -H + (np.arange(nz) + 0.5) * H / nz              # on the surface, z < 0 (ambient)
    s = (np.arange(3) + 0.5) / 3 - 0.5                     # 3^3 sub-samples for the volume fraction
    groups = []
    N = spheroid_N(H, D / 2)
    for z in zc:
        frac = np.zeros_like(X)
        for sx in s:
            for sy in s:
                for sz in s:
                    xx, yy, zz = X + sx * D / nx, Y + sy * D / nx, (z + sz * H / nz) + H / 2
                    if shape == 'sphere':
                        frac += (xx ** 2 + yy ** 2 + zz ** 2) <= (D / 2) ** 2
                    else:
                        frac += ((xx ** 2 + yy ** 2) <= (D / 2) ** 2) & (np.abs(zz) <= H / 2)
        frac /= 27
        sel = frac > 0
        if not sel.any():
            continue
        T = _volume_T(np.full(sel.sum(), ep - ea), ea, ea, N, local) * frac[sel][:, None, None] * (D / nx) ** 2
        groups.append({'x': c[0] + X[sel], 'y': c[1] + Y[sel], 'zs': np.array([z]), 'wz': np.array([H / nz]), 'T': T, 'layer': 0})
    info.update(z_range=(-H, 0.0), voxel_nm=D / nx, dz_nm=H / nz, nvox=int(sum(len(g['x']) for g in groups)),
                strength={'de_max': float(abs(ep - ea)), 'x': float(2 * np.pi / lam * np.sqrt(np.real(ea)) * D / 2)}, req=D / 2)
    # preview: side view of the particle over the top surface, and its footprint
    n = 81
    tt = np.linspace(-max(D, H) * 0.8, max(D, H) * 0.8, n)
    XX, ZZ = np.meshgrid(tt, tt - H / 2, indexing='ij')
    inside = (XX ** 2 + (ZZ + H / 2) ** 2 <= (D / 2) ** 2) if shape == 'sphere' else ((np.abs(XX) <= D / 2) & (np.abs(ZZ + H / 2) <= H / 2))
    info['notes'].append('파티클은 맨 위 표면에 놓인 것으로 계산 (기판과의 근접 상호작용은 반사파까지만 포함)')
    prev = {'xz': b64f((inside * np.real(ep - ea)).T), 'nx': n, 'nz': n, 'x0': float(tt[0]), 'x1': float(tt[-1]),
            'z0': float(tt[0] - H / 2), 'z1': float(tt[-1] - H / 2), 'kind': 'particle'}
    return {'groups': groups, 'info': info, 'preview': prev, 'center': c0}


def _preview(st, W, geo, rows, names, epsv, tops, info):
    """Pictures of the change: plan view at the depth of the largest change (Re de and the layer's Re eps) and an
    x-z cut through the center on a uniform depth grid (the stack's Re eps and Re de)."""
    best, bz, brow = None, None, None
    for r in rows:
        tot = np.abs(epsv @ r[4]).sum()
        if best is None or tot > best:
            best, bz, brow = tot, float(r[1][len(r[1]) // 2]), r
    st_r = max(1, W.n // 160)
    j = brow[0]
    plan_de = np.zeros((W.n, W.n))
    plan_de[brow[3]] = np.real(epsv @ brow[4])
    plan_eps = np.real(np.tensordot(epsv, geo[st.layers[j]['key']].U, axes=1))
    # x-z on a uniform grid from the top to a little below the change
    ci = W.n // 2
    zlo, zhi = info['z_range']
    zb = min(float(tops[-1]), zhi + 0.25 * (zhi - zlo) + 50)
    nzp = 240
    zg = np.linspace(0.0, zb, nzp)
    xs = slice(None, None, st_r)
    xz_eps = np.zeros((nzp, len(range(0, W.n, st_r))))
    xz_de = np.zeros_like(xz_eps)
    lines = {}
    for k, z in enumerate(zg):
        jj = int(np.clip(np.searchsorted(tops, z, side='right') - 1, 0, len(st.layers) - 1))
        key = st.layers[jj]['key']
        if key not in lines:
            U = geo[key].U if key in geo else None
            lines[key] = np.real(np.tensordot(epsv, U[:, :, ci], axes=1))[xs] if U is not None else np.zeros(xz_eps.shape[1])
        xz_eps[k] = lines[key]
        for r in rows:
            if r[0] == jj and r[6][0] <= z <= r[6][1]:
                full = np.zeros(W.n)
                col = r[3][:, ci]
                if col.any():
                    full2 = np.zeros((W.n, W.n))
                    full2[r[3]] = np.real(epsv @ r[4])
                    full = full2[:, ci]
                xz_de[k] = full[xs]
                break
    return {'plan_de': b64f(plan_de[xs, xs].T), 'plan_eps': b64f(plan_eps[xs, xs].T),
            'n': int(xz_eps.shape[1]), 'x0': float(W.xs[0] - W.c[0]), 'x1': float(W.xs[-1] - W.c[0]), 'plan_z': bz,
            'xz_de': b64f(xz_de), 'xz_eps': b64f(xz_eps), 'nz': nzp, 'z0': 0.0, 'z1': zb, 'kind': 'grid'}


# --- drawn defects (defect structure minus reference, sliced in the browser) -----------------------------------

def _decode_cov(d, n):
    import base64
    return {m: np.frombuffer(base64.b64decode(b), dtype=np.uint8).astype(float) / 255.0 for m, b in d.items()}


def drawn_runs(D, tol=0.02):
    """Slices of the drawn change as runs of equal consecutive slices: [{z0, z1, i0, j0, ni, nj, ref, def}] with
    ref / def {mat: (ni, nj)} arrays indexed [i, j] (x, y). Merging keeps tall uniform changes (a plugged hole) cheap."""
    runs = []
    for sl in D['slices']:
        ni, nj = int(sl['ni']), int(sl['nj'])
        conv = lambda c: {m: a.reshape(nj, ni).T.copy() for m, a in _decode_cov(c, ni * nj).items()}
        r = {'z0': float(sl['z0']), 'z1': float(sl['z1']), 'i0': int(sl['i0']), 'j0': int(sl['j0']), 'ni': ni, 'nj': nj,
             'ref': conv(sl['ref']), 'def': conv(sl['def'])}
        p = runs[-1] if runs else None
        if (p and abs(p['z1'] - r['z0']) < 1e-6 and (p['i0'], p['j0'], p['ni'], p['nj']) == (r['i0'], r['j0'], r['ni'], r['nj'])
                and set(p['ref']) == set(r['ref']) and set(p['def']) == set(r['def'])
                and all(np.abs(p['ref'][m] - r['ref'][m]).max() < tol for m in r['ref'])
                and all(np.abs(p['def'][m] - r['def'][m]).max() < tol for m in r['def'])):
            p['z1'] = r['z1']
            continue
        runs.append(r)
    return runs


def build_drawn(st, model, spec, lam, vmax=40000):
    """Voxel groups of a drawn defect (model['defect'] from the browser), like build()."""
    Dd = model.get('defect')
    if not Dd or not Dd.get('slices'):
        raise ValueError('구조에 그린 결함이 없습니다 — 1단계(구조)에서 공정 사이 "+ 결함"으로 결함을 넣으세요.')
    field = spec.get('field') or 'local'
    local = field == 'local'
    info = {'kind': 'drawn', 'name': Dd.get('name') or '그린 결함', 'notes': [], 'field': field}
    mm = model.get('matmap', {})
    runs = drawn_runs(Dd)
    mats = sorted({m for r in runs for m in list(r['ref']) + list(r['def'])})
    names = mats + [VOID]
    epsv = np.array([complex(st.epsmap[m]) if m in st.epsmap else complex(materials.eps(mm.get(m) or m, lam, model.get('custom'))) for m in mats]
                    + [1.0 + 0j])
    h = float(Dd['h'])
    x0, y0 = float(Dd['x0']), float(Dd['y0'])
    nk_max = float(np.sqrt(np.abs(epsv)).max())          # |n + ik| (Re eps < 0 for metals, e.g. poly-Si, W in the UV)
    dzmax = float(np.clip(lam / (6 * nk_max), 3.0, 30.0))
    gq = 0.5 / np.sqrt(3)

    def U_of(cov, shape):
        U = np.zeros((len(names),) + shape)
        for m, a in cov.items():
            U[mats.index(m)] = a
        tot = U[:-1].sum(axis=0)
        sc = np.where(tot > 1, 1 / np.maximum(tot, 1e-12), 1.0)
        U[:-1] *= sc
        U[-1] = np.clip(1 - tot * sc, 0, 1)
        return U
    rows = []
    for r in runs:
        shape = (r['ni'], r['nj'])
        Ur, Ud = U_of(r['ref'], shape), U_of(r['def'], shape)
        dc = Ud - Ur
        sel = np.abs(dc).sum(axis=0) > 0.03
        if not sel.any():
            continue
        r['Ur'], r['dc'], r['sel'] = Ur, dc, sel
        rows.append(r)
    if not rows:
        raise ValueError('결함 구조와 참조 구조가 같습니다 (결함이 아무것도 바꾸지 않음).')
    # overall size of the change for the depolarization factors
    zlo, zhi = min(r['z0'] for r in rows), max(r['z1'] for r in rows)
    de_all = max(float(np.abs(epsv @ r['dc'][:, r['sel']]).max()) for r in rows)
    if de_all < 1e-6:
        raise ValueError('결함이 바꾼 재료들의 광학 상수(n, k)가 같아 광학적으로 달라진 것이 없습니다 '
                         '(예: SiO₂ 자리에 몰드 산화막). 결함 재료를 바꾸거나 2단계에서 그 재료의 n, k 데이터를 다르게 지정하세요.')
    area = max(float(r['sel'].sum()) for r in rows) * h * h
    N = spheroid_N(zhi - zlo, np.sqrt(area / np.pi))
    nfine = sum(int(r['sel'].sum()) * 2 * max(1, int(np.ceil((r['z1'] - r['z0']) / dzmax))) for r in rows)
    b = max(1, int(np.ceil(np.sqrt(nfine / vmax))))
    groups = []
    for r in rows:
        sel, dc, Ur = r['sel'], r['dc'][:, r['sel']], r['Ur'][:, r['sel']]
        de = epsv @ dc
        eo = epsv @ Ur
        T = _volume_T(de, eo, eo, N, local)
        ii, jj = np.nonzero(sel)
        X = x0 + (r['i0'] + ii + 0.5) * h
        Y = y0 + (r['j0'] + jj + 0.5) * h
        if b > 1:
            key = (ii // b) * (r['nj'] // b + 2) + (jj // b)       # row stride from the run's y size
            uk, inv = np.unique(key, return_inverse=True)
            Ts = np.zeros((len(uk), 5, 5), complex)
            np.add.at(Ts, inv, T * h * h)
            cnt = np.bincount(inv)
            X, Y, T = np.bincount(inv, X) / cnt, np.bincount(inv, Y) / cnt, Ts
        else:
            T = T * h * h
        d = r['z1'] - r['z0']
        nsub = max(1, int(np.ceil(d / dzmax)))
        zs = r['z0'] + (np.repeat(np.arange(nsub), 2) + 0.5 + np.tile([-gq, gq], nsub)) * d / nsub
        groups.append({'x': X, 'y': Y, 'zs': zs, 'wz': np.full(len(zs), d / nsub / 2), 'T': T, 'layer': -1})
    # center of the change (images are drawn around it)
    wsum, cx, cy = 0.0, 0.0, 0.0
    for g in groups:
        w = np.abs(np.trace(g['T'][:, :3, :3], axis1=1, axis2=2)) * g['wz'].sum()
        wsum += w.sum(); cx += (w * g['x']).sum(); cy += (w * g['y']).sum()
    c = np.array([cx, cy]) / wsum if wsum > 1e-30 and np.isfinite(wsum) else None
    if c is None or not np.all(np.isfinite(c)):          # fall back to the middle of the changed region
        xs = np.concatenate([g['x'] for g in groups]); ys = np.concatenate([g['y'] for g in groups])
        c = np.array([0.5 * (xs.min() + xs.max()), 0.5 * (ys.min() + ys.max())])
    info.update(z_range=(zlo, zhi), voxel_nm=b * h, dz_nm=dzmax, nvox=int(sum(len(g['x']) * len(g['zs']) for g in groups)),
                strength={'de_max': float(max(np.abs(epsv @ r['dc'][:, r['sel']]).max() for r in rows))}, req=float(np.sqrt(area / np.pi)),
                center=c.tolist(), runs=len(rows), mats=[m for m in mats])
    vox = {'groups': groups, 'info': info, 'center': c, 'preview': _drawn_preview(st, Dd, rows, names, epsv, c)}
    if field == 'area':
        groups = layer_groups(rows)
        vox['pstack'], vox['zoff'] = periodic_from_runs(st, Dd, groups, names, epsv, mats)
        vox['region'] = area_region(st, rows, h, x0, y0, spec)
        info['region'] = vox['region']
        info['notes'].append(_area_note(vox['region'], lam))
    if field == 'periodic':
        groups = layer_groups(rows)
        base, vox['pmult'] = supercell(st, spec)
        vox['pstack'], vox['zoff'] = periodic_from_runs(base, Dd, groups, names, epsv, mats)
        info['pstack_layers'] = len(groups)
        info['notes'].append(_periodic_note(spec))
        ov = copies_overlap(base, rows, float(Dd['h']), st, spec)
        if ov:
            info['overlap'] = ov
            info['notes'].append(ov['note'])
        info['supercell'] = [int(v) for v in (spec.get('supercell') or [1, 1])]
    if zlo < 0:
        info['notes'].append('결함 일부가 표면 위(공기)에 있습니다 (파티클 등)')
    return vox


def area_region(st, rows, h, x0, y0, spec):
    """Defect region of the area-reflectance field: a rectangle {'c': [x, y], 'L': [Lx, Ly]} (nm) over the changed
    cells. Its size is spec['region'] when given, else the change's extent rounded to whole cells (the cell's extent
    along x is its area over its height in y, as rows of a skewed lattice), centred on the change."""
    i0 = min(r['i0'] for r in rows); j0 = min(r['j0'] for r in rows)
    i1 = max(r['i0'] + r['ni'] for r in rows); j1 = max(r['j0'] + r['nj'] for r in rows)
    ex, ey = (i1 - i0) * h, (j1 - j0) * h
    c = [x0 + 0.5 * (i0 + i1) * h, y0 + 0.5 * (j0 + j1) * h]
    reg = spec.get('region')
    if reg and all(float(v or 0) > 0 for v in reg[:2]):
        return {'c': c, 'L': [float(reg[0]), float(reg[1])], 'auto': False}
    a1, a2 = np.asarray(st.a1, float), np.asarray(st.a2, float)
    if st.one_d:
        p = float(np.hypot(*a1))
        along_x = abs(a1[0]) >= abs(a1[1])
        px, py = (p, ey) if along_x else (ex, p)
    else:
        A = abs(a1[0] * a2[1] - a1[1] * a2[0])
        px, py = A / max(abs(a1[1]), abs(a2[1])), A / max(abs(a1[0]), abs(a2[0]))
    L = [max(1, round(ex / px)) * px if px > 0 else ex, max(1, round(ey / py)) * py if py > 0 else ey]
    return {'c': c, 'L': [float(L[0]), float(L[1])], 'auto': True}


def _area_note(reg, lam):
    return (f'면적 반사율: 결함 영역 {reg["L"][0]:.0f} × {reg["L"][1]:.0f} nm 안의 모든 셀이 결함 셀이라고 보고, 그 반사(결함이 든 '
            f'구조의 RCWA)와 정상 반사의 차이를 영역 모양으로 결상합니다. 영역 가장자리의 산란은 근사입니다 (Dark Field는 거칠게 맞음).')


def area_amplitudes(P, orders0, dorders, reg):
    """Scattered plane-wave amplitudes A (Mdet, 3, 2 nd) of the area field: the change of every reflected order
    (defect-in-every-cell stack minus perfect) times the region's spectrum, as a density per unit k^2 (the image is
    sum_q A e^{iqx} dk^2, as scattered()). Rectangle Lx x Ly at c: M(kappa) = Lx Ly sinc sinc e^{-i kappa.c}."""
    kd = P['kdet']
    (cx, cy), (Lx, Ly) = reg['c'], reg['L']
    nd = len(orders0)
    A = np.zeros((len(kd), 3, 2 * nd), complex)
    for g, o in enumerate(dorders):
        if not len(o['k']):
            continue
        kap = kd[:, None, :] - o['k'][None, :, :]                       # (Mdet, M, 2)
        M = Lx * Ly * np.sinc(kap[..., 0] * Lx / (2 * np.pi)) * np.sinc(kap[..., 1] * Ly / (2 * np.pi)) * np.exp(-1j * (kap[..., 0] * cx + kap[..., 1] * cy))
        A[:, :, 2 * g:2 * g + 2] = np.einsum('dm,mak->dak', M, o['amp']) / (4 * np.pi ** 2)
    return A


def copies_overlap(base, rows, h, unit, spec):
    """Does the drawn change reach its own copies in the periodic-defect stack (a defect over more than one cell or
    supercell: bridge, large particle)? The copies then overlap and that field is of a different, merged defect.
    Returns None, or {'note', 'need': [n1, n2]} with the smallest supercell that separates them."""
    i0 = min(r['i0'] for r in rows); j0 = min(r['j0'] for r in rows)
    ex = (max(r['i0'] + r['ni'] for r in rows) - i0) * h
    ey = (max(r['j0'] + r['nj'] for r in rows) - j0) * h

    def hits(a1, a2, one_d):
        rng = range(-3, 4)
        for m in rng:
            for n in ([0] if one_d else rng):
                if m == 0 and n == 0:
                    continue
                v = m * np.asarray(a1) + n * np.asarray(a2)
                if abs(v[0]) < ex and abs(v[1]) < ey:
                    return True
        return False
    if not hits(base.a1, base.a2, base.one_d):
        return None
    need = None
    for k in range(2, 13):
        for n1 in range(1, k + 1):
            n2 = 1 if unit.one_d else k + 1 - n1
            if not hits(unit.a1 * n1, unit.a2 * n2, unit.one_d):
                need = [n1, n2]
                break
        if need:
            break
    sc = spec.get('supercell') or [1, 1]
    msg = (f'결함({ex:.0f} × {ey:.0f} nm)이 계산 셀({int(sc[0])} × {int(sc[1])}칸)보다 커서, 주기 결함 RCWA에서 이웃 칸의 결함 복사본과 '
           '겹칩니다. 이 장은 겹쳐 합쳐진 다른 결함의 장입니다. ')
    msg += (f'슈퍼셀을 {need[0]} × {need[1]}칸 이상으로 늘리거나, 국소장 보정을 쓰세요.' if need else '국소장 보정을 쓰세요.')
    return {'note': msg, 'need': need}


def _periodic_note(spec):
    sc = spec.get('supercell') or [1, 1]
    if supercell_mult(spec) == 1:
        return '결함 안의 장: 모든 셀에 같은 결함을 넣은 구조의 정확한 RCWA 장 (자기 일관 국소장)'
    return (f'결함 안의 장: 슈퍼셀 {int(sc[0])} × {int(sc[1])}칸마다 결함 하나를 넣은 구조의 정확한 RCWA 장 '
            f'(차수 {supercell_mult(spec)}배로 계산)')


def layer_groups(rows, tol=0.15, max_layers=40):
    """Consecutive runs that hardly differ, merged into one layer each (thickness-weighted mean change) for the
    stack with the change in every cell: a tapered hole sliced every 3 nm would otherwise add hundreds of layers,
    each one more eigen-problem per illumination direction. Runs are compared on their common window; the
    tolerance grows until there are at most max_layers groups. The voxels keep the fine runs."""
    def frame(rs):
        i0 = min(r['i0'] for r in rs); j0 = min(r['j0'] for r in rs)
        i1 = max(r['i0'] + r['ni'] for r in rs); j1 = max(r['j0'] + r['nj'] for r in rs)
        return i0, j0, i1 - i0, j1 - j0

    def embed(r, f):
        out = np.zeros((r['dc'].shape[0], f[2], f[3]))
        out[:, r['i0'] - f[0]:r['i0'] - f[0] + r['ni'], r['j0'] - f[1]:r['j0'] - f[1] + r['nj']] = r['dc'] * r['sel']
        return out

    def build(t):
        groups, cur = [], [rows[0]]
        for r in rows[1:]:
            f = frame([cur[0], r])
            a, b = embed(cur[0], f), embed(r, f)
            close = abs(cur[-1]['z1'] - r['z0']) < 1e-6 and np.abs(a - b).sum() <= t * max(np.abs(a).sum(), np.abs(b).sum(), 1e-12)
            if close:
                cur.append(r)
            else:
                groups.append(cur); cur = [r]
        groups.append(cur)
        return groups
    t = tol
    groups = build(t)
    while len(groups) > max_layers and t < 2:
        t *= 1.6
        groups = build(t)
    out = []
    for g in groups:
        f = frame(g)
        w = np.array([r['z1'] - r['z0'] for r in g])
        dc = sum(wi * embed(r, f) for wi, r in zip(w, g)) / w.sum()
        out.append({'z0': g[0]['z0'], 'z1': g[-1]['z1'], 'i0': f[0], 'j0': f[1], 'ni': f[2], 'nj': f[3], 'dc': dc,
                    'sel': np.ones((f[2], f[3]), bool)})
    return out


def periodic_from_runs(st, Dd, rows, names, epsv, mats):
    """The stack with the drawn change in every cell: layers split at the runs' limits (layers added above the top
    for changes in the air), cross-sections = old coverage + the change folded into the unit cell.
    Returns (stack, depth of the old top in it)."""
    from .rcwa import Stack
    tops = np.concatenate([[0.0], np.cumsum([L['d'] for L in st.layers])])
    zmin = min(0.0, min(r['z0'] for r in rows))
    bounds = sorted(set([zmin] + tops.tolist() + [r['z0'] for r in rows] + [r['z1'] for r in rows]))
    bounds = [z for z in bounds if zmin - 1e-9 <= z <= tops[-1] + 1e-9]
    some = next(iter(st.rasters.values()))
    Nu, Nv = next(iter(some.values())).shape
    for k in st.rasters.values():
        sh = next(iter(k.values())).shape
        if sh[0] * sh[1] > Nu * Nv:
            Nu, Nv = sh
    h, x0, y0 = float(Dd['h']), float(Dd['x0']), float(Dd['y0'])
    epsmap = dict(st.epsmap)
    for m, e in zip(mats, epsv[:-1]):
        epsmap.setdefault(m, e)
    rasters, layers, made = dict(st.rasters), [], {}
    R = int(np.ceil(max(Dd['nx'] * h, Dd['ny'] * h) / min(np.hypot(*st.a1), np.hypot(*st.a2)))) + 1
    # only the cell copies that overlap the drawn window (a wide defect would otherwise try (2R + 1)^2 shifts)
    a1v, a2v = np.asarray(st.a1, float), np.asarray(st.a2, float)
    wx0, wx1, wy0, wy1 = x0, x0 + Dd['nx'] * h, y0, y0 + Dd['ny'] * h
    shifts = []
    for n1 in range(-R, R + 1):
        for n2 in ([0] if st.one_d else range(-R, R + 1)):          # 1D: the cell has no second period
            cs = np.array([(n1 + u) * a1v + (n2 + v) * a2v for u in (0, 1) for v in (0, 1)])
            if cs[:, 0].max() >= wx0 and cs[:, 0].min() <= wx1 and cs[:, 1].max() >= wy0 and cs[:, 1].min() <= wy1:
                shifts.append((n1, n2))
    for a, b in zip(bounds[:-1], bounds[1:]):
        if b - a < 1e-6:
            continue
        zm = 0.5 * (a + b)
        if zm < 0:
            old_key, old = None, None
        else:
            j = int(np.clip(np.searchsorted(tops, zm, side='right') - 1, 0, len(st.layers) - 1))
            old_key = st.layers[j]['key']
            old = st.rasters[old_key]
        run = next((ri for ri, r in enumerate(rows) if r['z0'] - 1e-9 <= zm <= r['z1'] + 1e-9), None)
        if run is None:
            layers.append({'d': b - a, 'key': old_key} if old_key else {'d': b - a, 'key': '__air'})
            if not old_key and '__air' not in rasters:
                rasters['__air'] = {mats[0]: np.zeros((Nu, Nv))}
            continue
        key = f'{old_key or "__air"}#r{run}'
        if key not in made:
            r = rows[run]
            shp = next(iter(old.values())).shape if old else (Nu, Nv)
            fu, fv = (np.arange(shp[0]) + 0.5) / shp[0], (np.arange(shp[1]) + 0.5) / shp[1]
            UU, VV = np.meshgrid(fu, fv, indexing='ij')
            new = {m: np.array(c_, float) for m, c_ in (old or {}).items()}
            for ci, m in enumerate(mats):
                Dm = r['dc'][ci] * r['sel']
                if not np.any(Dm):
                    continue
                acc = np.zeros(shp)
                for n1, n2 in shifts:
                    px = (UU + n1) * st.a1[0] + (VV + n2) * st.a2[0]
                    py = (UU + n1) * st.a1[1] + (VV + n2) * st.a2[1]
                    acc += ndimage.map_coordinates(Dm, [(px - x0) / h - r['i0'] - 0.5, (py - y0) / h - r['j0'] - 0.5], order=1, cval=0.0)
                new[m] = np.clip(new.get(m, 0.0) + acc, 0, 1)
            if not new:
                new = {mats[0]: np.zeros(shp)}
            rasters[key] = new
            made[key] = True
        layers.append({'d': b - a, 'key': key})
    return Stack(st.a1, st.a2, layers, st.substrate, rasters, epsmap, one_d=st.one_d, ambient=st.ambient, nf_area=st.nf_area), -zmin


def _drawn_preview(st, Dd, rows, names, epsv, c):
    """Plan view of the change at its largest slice and an x-z cut through its center (Re eps of the reference
    from the unit-cell rasters, Re de of the change)."""
    h, x0, y0 = float(Dd['h']), float(Dd['x0']), float(Dd['y0'])
    nx, ny = int(Dd['nx']), int(Dd['ny'])
    best = max(rows, key=lambda r: np.abs(epsv @ r['dc'].reshape(len(names), -1)).sum())
    plan = np.zeros((nx, ny))
    plan[best['i0']:best['i0'] + best['ni'], best['j0']:best['j0'] + best['nj']] = np.real(np.tensordot(epsv, best['dc'], axes=1))
    xs = x0 + (np.arange(nx) + 0.5) * h
    ys = y0 + (np.arange(ny) + 0.5) * h
    X, Y = np.meshgrid(xs, ys, indexing='ij')
    zb = 0.5 * (best['z0'] + best['z1'])
    tops = np.concatenate([[0.0], np.cumsum([L['d'] for L in st.layers])])
    names_st, eps_st = channels(st)

    def eps_rows(z, XX, YY):
        if z < 0:
            return np.ones(XX.shape)
        j = int(np.clip(np.searchsorted(tops, z, side='right') - 1, 0, len(st.layers) - 1))
        U0 = unit_cov(st.rasters[st.layers[j]['key']], names_st)
        return np.real(np.tensordot(eps_st, sample(U0, st, XX, YY), axes=1))
    plan_eps = eps_rows(zb, X, Y)
    zlo, zhi = min(r['z0'] for r in rows), max(r['z1'] for r in rows)
    pad = max(20.0, 0.3 * (zhi - zlo))
    nzp = 200
    zg = np.linspace(zlo - pad, zhi + pad, nzp)
    jc = int(np.clip(round((c[1] - y0) / h - 0.5), 0, ny - 1))
    row_x, row_y = xs, np.full(nx, ys[jc])
    xz_eps = np.array([eps_rows(z, row_x[None, :], row_y[None, :])[0] for z in zg])
    xz_de = np.zeros((nzp, nx))
    for k, z in enumerate(zg):
        r = next((r for r in rows if r['z0'] <= z <= r['z1']), None)
        if r and r['j0'] <= jc < r['j0'] + r['nj']:
            xz_de[k, r['i0']:r['i0'] + r['ni']] = np.real(np.tensordot(epsv, r['dc'][:, :, jc - r['j0']], axes=1))
    return {'kind': 'grid', 'n': nx, 'ny': ny, 'x0': float(x0 - c[0]), 'x1': float(x0 + nx * h - c[0]),
            'y0': float(y0 - c[1]), 'y1': float(y0 + ny * h - c[1]), 'plan_z': zb,
            'plan_de': b64f(plan.T), 'plan_eps': b64f(plan_eps.T),
            'xz_de': b64f(xz_de), 'xz_eps': b64f(xz_eps), 'nz': nzp, 'z0': float(zg[0]), 'z1': float(zg[-1])}


# --- fields at the voxels and overlaps ------------------------------------------------------------------------

def group_fields(sol, g, zoff=0.0):
    """F = (Ex, Ey, Ez, Dx, Dy) at the group's points: (nz, P, 5, npol). E's wall-normal part from D / eps (as
    the field maps), D in-plane from its own Fourier series. zoff: depth of the original top in sol's stack (a
    stack with layers added above it)."""
    ph = np.exp(1j * sol.k0 * (np.outer(g['x'], sol.Kx) + np.outer(g['y'], sol.Ky)))
    out = []
    for z in g['zs']:
        a = sol.amplitudes(z + zoff)
        E = np.stack([ph @ a['ex'], ph @ a['ey'], ph @ a['ez']], axis=1)
        M = a['M']
        if M.mat is None:
            D = M.eps * E[:, :2]
        else:
            m = M.mat
            exy = m['exy'] if m.get('exy') is not None else 0 * m['exx']
            eyx = m['eyx'] if m.get('eyx') is not None else 0 * m['eyy']
            D = np.stack([ph @ (m['exx'] @ a['ex'] + exy @ a['ey']), ph @ (eyx @ a['ex'] + m['eyy'] @ a['ey'])], axis=1)
            if m.get('nfield') is not None:
                E = sol._normal_fix(E, a, ph, g['x'], g['y'], M)
        out.append(np.concatenate([E, D], axis=1))
    return np.stack(out)


def pol_vectors(kx, ky, k0, eps_a=1.0):
    """Unit s and p vectors (2, 3) of the downward plane wave that rcwa.solve uses for its default columns."""
    kp = np.hypot(kx, ky)
    phi = np.arctan2(ky, kx) if kp > 1e-12 else 0.0
    na = np.sqrt(np.real(eps_a))
    st = kp / (k0 * na)
    ct = np.sqrt(max(0.0, 1 - st * st))
    return np.array([[-np.sin(phi), np.cos(phi), 0.0], [ct * np.cos(phi), ct * np.sin(phi), -st]])


def solve_at(st, lam, kx, ky, nharm, factor):
    mn = harmonics(st.a1, st.a2, int(nharm), st.one_d)
    return solve(st, lam, kx, ky, mn, factor=factor)


def incident_part(st, vox, lam, kx, ky, nharm, factor, na_obj):
    """Illumination plane wave (s, p): fields at the voxels and the reflected orders inside the objective NA."""
    sol = solve_at(st, lam, kx, ky, nharm, factor)
    E = [group_fields(sol, g).astype(np.complex64) for g in vox['groups']]
    return E, orders_in_na(sol, na_obj)


def orders_in_na(sol, na_obj):
    """Reflected orders inside the NA: in-plane k (M, 2) rad/nm and vector amplitudes (M, 3, npol) at z = 0."""
    M = sol.seq[0][0]
    e = M.W @ sol.cm[0]
    N = sol.N
    ex, ey = e[:N], e[N:]
    ea = np.real(sol.stack.ambient)
    K2 = sol.Kx ** 2 + sol.Ky ** 2
    keep = K2 <= (na_obj ** 2) * ea + 1e-12
    Kz = np.sqrt(np.maximum(ea - K2[keep], 1e-12))
    exk, eyk = ex[keep], ey[keep]
    ez = (sol.Kx[keep, None] * exk + sol.Ky[keep, None] * eyk) / Kz[:, None]
    amp = np.stack([exk, eyk, ez], axis=1)
    return {'k': np.column_stack([sol.Kx[keep], sol.Ky[keep]]) * sol.k0, 'amp': amp}


def voxel_weights(vox):
    """Weights of the defect's points for averages over the defect (nz, P) per group: strength of the change
    (|trace T_E|, already per area) times the slice thickness, normalized to sum 1."""
    ws = [np.abs(np.trace(g['T'][:, :3, :3], axis1=1, axis2=2))[None, :] * g['wz'][:, None] for g in vox['groups']]
    tot = sum(float(w.sum()) for w in ws) or 1.0
    return [w / tot for w in ws]


def field_gram(vox, F, ws=None):
    """Defect-weighted <E_a* E_b> over the defect's points for the field columns of F (list per group of
    (nz, P, 5, K)): (K, K). |E|^2 of a combination c of the columns is c^H G c (the incident plane wave has |E| = 1),
    so the diagonal is how strongly each column's light reaches the defect."""
    ws = voxel_weights(vox) if ws is None else ws
    G = 0
    for w, E in zip(ws, F):
        e = E[:, :, :3, :]
        G = G + np.einsum('zp,zpak,zpal->kl', w, np.conj(e), e)
    return G


def defect_strength(vox, lam):
    """Scattering strength of the defect, (k0^2 / 4 pi * integral |delta eps| dV)^2 in nm^2: what the material
    contrast and the volume give before the field enters (signal ~ strength x reach x return)."""
    k0 = 2 * np.pi / lam
    V = sum(float((np.abs(np.trace(g['T'][:, :3, :3], axis1=1, axis2=2))[None, :] / 3 * g['wz'][:, None]).sum()) for g in vox['groups'])
    return (k0 ** 2 / (4 * np.pi) * V) ** 2


def light_indices(mode, P, Gill, gdet, Gself=None):
    """Light indices of a mode: reach = mean |E|^2 at the defect over the mode's illumination states (relative to
    the incident wave), ret = the same for the reciprocal fields of the detection directions inside the mode's
    aperture (by reciprocity: how well light scattered at the defect gets back into the objective), averaged over
    the two polarizations."""
    reach = 0.0
    for g, cf, w in mode_states(mode, P['dirs'], P['k0'], P['ea']):
        reach += w * float(np.real(np.conj(cf) @ Gill[g] @ cf))
    d = mode['det']
    ret = float(np.mean(gdet[d])) if len(d) else 0.0
    out = {'reach': reach, 'ret': ret}
    if Gself is not None:       # the light inside the defect itself (periodic-defect field), for comparison
        out['inside'] = sum(w * float(np.real(np.conj(cf) @ Gself[g] @ cf)) for g, cf, w in mode_states(mode, P['dirs'], P['k0'], P['ea']))
    return out


def polarization_currents(vox, Einc):
    """P = T F_inc dV per group: (nz, P, 5, K) from the stacked illumination fields (nz, P, 5, K)."""
    out = []
    for g, E in zip(vox['groups'], Einc):
        P = np.einsum('pab,zpbk->zpak', g['T'], E.astype(complex))
        out.append(P * g['wz'][:, None, None, None])
    return out


def overlap(st, vox, Pc, bins, lam, kx_out, ky_out, nharm, factor, light=False):
    """Overlaps of the reciprocal fields (plane wave from the detection direction, s and p) with the polarization
    currents: total (2, K) and per depth bin (nb, 2, K); light: also the mean |E|^2 of the reciprocal field at the
    defect for s and p (2,) (field_gram's diagonal)."""
    sol = solve_at(st, lam, -kx_out, -ky_out, nharm, factor)
    nb = int(bins['n'])
    tot = None
    per = None
    ws = voxel_weights(vox) if light else None
    g2 = np.zeros(2)
    for gi, (g, P) in enumerate(zip(vox['groups'], Pc)):
        Er = group_fields(sol, g)                                    # (nz, P, 5, 2)
        if light:
            g2 += np.einsum('zp,zpak->k', ws[gi], np.abs(Er[:, :, :3, :]) ** 2)
        o = np.einsum('zpad,zpak->zdk', Er, P)                       # (nz, 2, K)
        if tot is None:
            tot = np.zeros(o.shape[1:], complex)
            per = np.zeros((nb,) + o.shape[1:], complex)
        tot += o.sum(axis=0)
        np.add.at(per, bins['idx'][gi], o)
    return (tot, per, g2) if light else (tot, per)


def depth_bins(vox, nmax=48):
    zs = np.concatenate([g['zs'] for g in vox['groups']])
    lo, hi = float(zs.min()), float(zs.max())
    uz = np.unique(np.round(zs, 6))
    n = int(min(nmax, len(uz)))
    if n <= 1 or hi - lo < 1e-9:
        return {'n': 1, 'edges': [lo, hi + 1e-9], 'idx': [np.zeros(len(g['zs']), int) for g in vox['groups']]}
    edges = np.linspace(lo, hi + 1e-9, n + 1)
    idx = [np.clip(np.searchsorted(edges, g['zs'], side='right') - 1, 0, n - 1) for g in vox['groups']]
    return {'n': n, 'edges': edges.tolist(), 'idx': idx}


# --- inspection modes: illumination / detector apertures and images -----------------------------------------
#
# opt (from the browser, which owns the aperture shapes):
#   naMax, pupil (nr): the detection grid is i, j in [-nr, nr] with step naMax / nr (direction cosines)
#   modes: [{id, name, pol, analyzer, ill: [[sx, sy, w]] (source positions), det: [[i, j]] (grid points the detector passes),
#            mask: {n, b64} (detector aperture on an n x n grid over [-1, 1]^2, for the array's orders)}]
#   focus (nm below the surface), analyzer ('none' | 'x' | 'y'), win (image half-width, nm), npx

def det_grid(k0, na, nr):
    """Square grid of in-plane wavevectors inside NA: points (M, 2) rad/nm, step, grid index."""
    d = k0 * na / nr
    i = np.arange(-nr, nr + 1)
    I, J = np.meshgrid(i, i, indexing='ij')
    keep = np.hypot(I, J) * d <= k0 * na * (1 + 1e-9)
    return np.column_stack([I[keep] * d, J[keep] * d]), d, np.column_stack([I[keep], J[keep]])


def circle_mode(name, ill, col_na, na_max, nr, col_in=0.0, pol='unpol', n_mask=201):
    """A mode in the browser's format with circular apertures (for scripts and tests): ill = [(sx, sy, w)],
    detector = annulus col_in <= NA <= col_na."""
    import base64
    i = np.arange(-nr, nr + 1)
    I, J = np.meshgrid(i, i, indexing='ij')
    r = np.hypot(I, J) * na_max / nr
    ok = (r <= col_na + 1e-9) & (r >= col_in - 1e-9)
    t = -1 + (2 * np.arange(n_mask) + 1) / n_mask
    XX, YY = np.meshgrid(t, t)                                  # [j (y), i (x)]
    R = np.hypot(XX, YY)
    mask = ((R <= col_na) & (R >= col_in)).astype(np.uint8)
    return {'id': name, 'name': name, 'pol': pol, 'ill': [list(map(float, p)) for p in ill],
            'det': np.column_stack([I[ok], J[ok]]).tolist(), 'mask': {'n': n_mask, 'b64': base64.b64encode(mask.tobytes()).decode()},
            'colNA': col_na}


def _mask(m):
    import base64
    n = int(m['n'])
    return n, np.frombuffer(base64.b64decode(m['b64']), dtype=np.uint8).reshape(n, n)        # [j (y), i (x)]


def _in_mask(mask, sx, sy):
    n, a = mask
    i = np.clip(((np.asarray(sx) + 1) / 2 * n).astype(int), 0, n - 1)
    j = np.clip(((np.asarray(sy) + 1) / 2 * n).astype(int), 0, n - 1)
    return a[j, i] > 0


def plan(st, lam, opt):
    """Illumination directions of all modes (shared when equal) and the union of their detection points."""
    k0 = 2 * np.pi / lam
    ea = float(np.real(st.ambient))
    kk = k0 * np.sqrt(ea)
    na_max = float(np.clip(opt.get('naMax', 0.9), 0.05, 0.99))
    nr = max(2, int(opt.get('pupil', 5)))
    dk = kk * na_max / nr
    dirs, dkey, det, detkey, modes = [], {}, [], {}, []
    for m in opt['modes']:
        ill = []
        for sx, sy, w in m['ill']:
            key = (round(sx, 6), round(sy, 6))
            if key not in dkey:
                dkey[key] = len(dirs)
                dirs.append((-kk * sx, -kk * sy, 1.0))          # light from (sx, sy) travels toward -(sx, sy)
            ill.append((dkey[key], float(w)))
        di = []
        for i, j in m['det']:
            key = (int(i), int(j))
            if key not in detkey:
                detkey[key] = len(det)
                det.append(key)
            di.append(detkey[key])
        modes.append({'id': m.get('id'), 'cid': m.get('cid'), 'focus': m.get('focus'), 'name': m.get('name', ''), 'pol': m.get('pol', 'unpol'),
                      'analyzer': m.get('analyzer'), 'ill': ill,
                      'det': np.array(di, int), 'mask': _mask(m['mask']) if m.get('mask') else None, 'colNA': float(m.get('colNA', na_max))})
    idx = np.array(det, int).reshape(-1, 2)
    return {'k0': k0, 'ea': ea, 'na': na_max, 'naMax': na_max, 'nr': nr, 'dirs': dirs, 'kdet': idx * dk, 'dk': dk, 'idx': idx, 'modes': modes}


def scattered(P, ovs, ovbins):
    """Scattered plane-wave amplitudes A (Mdet, 3, K) and per depth bin (Mdet, nb, 3, K) from the overlaps."""
    k0, kk = P['k0'], P['k0'] * np.sqrt(P['ea'])
    A, Ab = [], []
    for (kx, ky), ov, ob in zip(P['kdet'], ovs, ovbins):
        kz = np.sqrt(max(kk * kk - kx * kx - ky * ky, 1e-12))
        e = pol_vectors(-kx, -ky, k0, P['ea'])
        pref = 1j * k0 ** 2 / (8 * np.pi ** 2 * kz)
        A.append(pref * (e[0][:, None] * ov[0][None, :] + e[1][:, None] * ov[1][None, :]))
        Ab.append(pref * (e[0][None, :, None] * ob[:, 0][:, None, :] + e[1][None, :, None] * ob[:, 1][:, None, :]))
    return np.array(A), np.array(Ab)


def mode_states(mode, dirs, k0, ea):
    """Coherent states of a mode: (direction g, coefficients over its (s, p) columns, weight)."""
    out = []
    wsum = sum(w for _, w in mode['ill']) or 1.0
    for g, w in mode['ill']:
        w = w / wsum
        kx, ky, _ = dirs[g]
        pol = mode['pol']
        if pol in ('x', 'y'):
            ps = pol_vectors(kx, ky, k0, ea)
            t = np.array([1.0, 0.0]) if pol == 'x' else np.array([0.0, 1.0])
            A = np.array([[ps[0, 0], ps[1, 0]], [ps[0, 1], ps[1, 1]]])
            c = np.linalg.lstsq(A, t, rcond=None)[0]
            out.append((g, (c / np.linalg.norm(c)).astype(complex), w))
        elif pol == 's':
            out.append((g, np.array([1, 0], complex), w))
        elif pol == 'p':
            out.append((g, np.array([0, 1], complex), w))
        else:
            out.append((g, np.array([1, 0], complex), w / 2))
            out.append((g, np.array([0, 1], complex), w / 2))
    return out


def mode_images(mode, P, A, orders, x, y, zf=0.0, analyzer='none', apod=True):
    """Reference and defect images (incident-normalized intensity at points x, y, focus zf) of one mode, plus its
    pupil scattering density and scattering cross-section into the detector.

    apod: the objective obeys the sine condition, so every direction reaches the image with the field factor
    sqrt(cos theta) = sqrt(kz / k) (energy conservation through an aplanatic system). The image of the defect then
    carries exactly the power it scatters into the detector, and a uniform background shows |r|^2 cos theta, the
    reflected power per unit wafer area. Without it (apod=False) the image is the object-side field, which
    over-weights high angles by 1 / sqrt(cos theta)."""
    k0, ea = P['k0'], P['ea']
    kk = k0 * np.sqrt(ea)
    det = mode['det']
    kdet = P['kdet'][det]
    dk = P['dk']
    kz = np.sqrt(np.maximum(kk ** 2 - (kdet ** 2).sum(axis=1), 1e-12))
    ap = np.sqrt(kz / kk) if apod else np.ones_like(kz)
    Ph = np.exp(1j * (np.outer(x, kdet[:, 0]) + np.outer(y, kdet[:, 1]))) * (np.exp(-1j * kz * zf) * ap)[None, :]
    keep = {'x': [0], 'y': [1]}.get(analyzer, [0, 1, 2])
    Iref = np.zeros(x.size); Idef = np.zeros(x.size)
    pupil = np.zeros(len(kdet))
    sig, bg_any = 0.0, False
    for (g, cf, w) in mode_states(mode, P['dirs'], k0, ea):
        Am = A[det][:, :, 2 * g:2 * g + 2] @ cf                                 # (Mdet, 3)
        o = orders[g]
        ok = _in_mask(mode['mask'], o['k'][:, 0] / kk, o['k'][:, 1] / kk) if mode['mask'] is not None and len(o['k']) else np.ones(len(o['k']), bool)
        ok &= (o['k'] ** 2).sum(axis=1) <= (P['naMax'] * kk) ** 2 + 1e-12
        r = o['amp'][ok] @ cf
        ko = o['k'][ok]
        if len(r):
            kzo = np.sqrt(np.maximum(kk * kk - (ko ** 2).sum(axis=1), 0))
            r = r * (np.exp(-1j * kzo * zf) * (np.sqrt(kzo / kk) if apod else 1.0))[:, None]
        bg_any |= bool(len(r))
        Ebg = np.exp(1j * (np.outer(x, ko[:, 0]) + np.outer(y, ko[:, 1]))) @ r if len(r) else np.zeros((x.size, 3), complex)
        Es = (Ph @ Am) * dk * dk
        Iref += w * (np.abs(Ebg[:, keep]) ** 2).sum(axis=1)
        Idef += w * (np.abs((Ebg + Es)[:, keep]) ** 2).sum(axis=1)
        dens = 4 * np.pi ** 2 * kz / kk * (np.abs(Am[:, keep]) ** 2).sum(axis=1)
        pupil += w * dens
        sig += w * float(dens.sum() * dk * dk)
    return Iref, Idef, pupil, sig, bg_any


# --- detector, noise and SNR (P5) -------------------------------------------------------------------------------
#
# As optics-inspect-sim (analysis/snr.js): the die-to-die difference image (defect minus reference) on sensor pixels;
# SNR = |peak signal| / noise of the difference at that pixel (Barnes et al., Opt. Express 21, 26219 (2013));
# detection by the Rose criterion SNR >= 5. Noise: photon shot noise of both images, read noise of both, and wafer
# (process) noise = a relative variation of the background between dies, correlated over the optical resolution.
# Exposure: a camera exposes until its brightest pixel reaches 80 % of the full well, but never beyond what the light
# source gives (photons per pixel at 100 % reflectance) - so bright BF is limited by saturation, dark DF by the source.
# The background includes the wafer's haze (scatter of pattern roughness into the detector, fraction of the incident).
DET_DEFAULT = {'pixel': 50.0, 'read': 5.0, 'wafer': 0.01, 'haze': 1e-5, 'fullWell': 30000.0, 'source': 1e6, 'threshold': 5.0}


def detect(Iref, Idef, dx, det, corr=0.0, seed=7):
    """SNR of the difference image. Iref, Idef: (n, n) intensities [x, y] with step dx (nm)."""
    d = {**DET_DEFAULT, **{k: float(v) for k, v in (det or {}).items() if v is not None and v != ''}}
    b = max(1, int(round(d['pixel'] / dx)))
    n = Iref.shape[0] // b
    binn = lambda X: X[:n * b, :n * b].reshape(n, b, n, b).mean(axis=(1, 3))
    R, Df = binn(Iref), binn(Idef)
    haze = max(d['haze'], 0.0)
    peakI = max(float(R.max()), float(Df.max())) + haze
    sat = 0.8 * d['fullWell'] / peakI if peakI > 0 else np.inf
    N0, limit = (sat, 'saturation') if sat < d['source'] else (d['source'], 'source')
    S = N0 * (Df - R)
    k = np.unravel_index(int(np.argmax(np.abs(S))), S.shape)
    peak = float(S[k])
    bgk, dmk = N0 * (R[k] + haze), max(0.0, N0 * (Df[k] + haze))
    v_shot, v_read, v_wafer = bgk + dmk, 2 * d['read'] ** 2, 2 * (d['wafer'] * bgk) ** 2
    sigma = float(np.sqrt(v_shot + v_read + v_wafer))
    no_signal = not abs(peak) > 1e-6
    snr = 0.0 if no_signal or not sigma > 0 else abs(peak) / sigma
    # one noisy difference image, as a tool would see it
    rng = np.random.default_rng(seed)
    cpx = corr / (b * dx)

    def field():
        w = rng.standard_normal((n, n))
        if cpx >= 0.5:
            w = ndimage.gaussian_filter(w, cpx, mode='wrap')
        return (w - w.mean()) / (w.std() or 1)
    bg = N0 * (R + haze)
    noisy = (S + np.sqrt(np.maximum(N0 * (Df + haze), 0)) * rng.standard_normal((n, n)) - np.sqrt(bg) * rng.standard_normal((n, n))
             + d['read'] * (rng.standard_normal((n, n)) - rng.standard_normal((n, n))) + d['wafer'] * bg * (field() - field()))
    tot = v_shot + v_read + v_wafer or 1.0
    return {'snr': snr, 'detected': bool(not no_signal and snr >= d['threshold']), 'threshold': d['threshold'], 'peak': peak, 'sigma': sigma,
            'N0': float(N0), 'limit': limit, 'share': {'shot': v_shot / tot, 'read': v_read / tot, 'wafer': v_wafer / tot},
            'n': int(n), 'pixel': float(b * dx), 'peak_xy_px': [int(k[0]), int(k[1])],
            'S': b64f(S.T), 'noisy': b64f(noisy.T), 'bg': b64f(bg.T)}


def image_mode(mode, P, A, orders, win, npx, c=(0.0, 0.0), zf=0.0, analyzer='none', det=None, lam=500.0):
    """Images (reference, with defect, difference), pupil map, numbers and SNR of one inspection condition."""
    kk = P['k0'] * np.sqrt(P['ea'])
    zf = float(mode.get('focus') if mode.get('focus') not in (None, '') else zf)
    analyzer = mode.get('analyzer') or analyzer            # the condition's own analyzer, else the run's
    c = np.real(np.asarray(c, complex)).astype(float)
    t = np.linspace(-win, win, npx)
    XX, YY = np.meshgrid(t, t, indexing='ij')
    x, y = c[0] + XX.ravel(), c[1] + YY.ravel()
    Iref, Idef, pupil, sig, bg_any = mode_images(mode, P, A, orders, x, y, zf, analyzer)
    dI = Idef - Iref
    mref = float(Iref.mean())
    pk = int(np.argmax(np.abs(dI)))
    k_ord = []
    for g in sorted({g for g, _ in mode['ill']}):
        o = orders[g]
        for kv, a in zip(o['k'], o['amp']):
            inside = bool(_in_mask(mode['mask'], kv[0] / kk, kv[1] / kk)) if mode['mask'] is not None else True
            k_ord.append([float(kv[0] / kk), float(kv[1] / kk), float((np.abs(a) ** 2).sum() / 2), inside])
    dx = 2 * win / (npx - 1)
    snr = detect(Iref.reshape(npx, npx), Idef.reshape(npx, npx), dx, det, corr=0.5 * lam / max(mode.get('colNA') or P['naMax'], 0.05))
    return {
        'id': mode['id'], 'cid': mode.get('cid'), 'name': mode['name'], 'pol': mode['pol'], 'analyzer': analyzer, 'focus': zf, 'npx': npx, 'win': win,
        'Iref': b64f(Iref.reshape(npx, npx).T), 'Idef': b64f(Idef.reshape(npx, npx).T), 'dI': b64f(dI.reshape(npx, npx).T),
        'pupil': pupil.tolist(), 'det': mode['det'].tolist(), 'orders': k_ord,
        'ill': [[float(-P['dirs'][g][0] / kk), float(-P['dirs'][g][1] / kk), float(w)] for g, w in mode['ill']],
        'num': {'Iref_mean': mref, 'Iref_max': float(Iref.max()), 'Iref_min': float(Iref.min()),
                'dI_max': float(dI.max()), 'dI_min': float(dI.min()), 'dI_peak': float(dI[pk]),
                'peak_xy': [float(x[pk] - c[0]), float(y[pk] - c[1])],
                'contrast': float(abs(dI[pk]) / mref) if mref > 1e-12 else None,
                'Idef_max': float(Idef.max()), 'sigma_na': sig, 'bg_in_na': bg_any},
        'snr': snr,
    }


def through_focus(mode, P, A, orders, win, c, zs, analyzer, det, lam, npx=61):
    """Signal and SNR of one condition versus focus (images on a coarser grid; no new solves)."""
    analyzer = mode.get('analyzer') or analyzer
    c = np.real(np.asarray(c, complex)).astype(float)
    t = np.linspace(-win, win, npx)
    XX, YY = np.meshgrid(t, t, indexing='ij')
    x, y = c[0] + XX.ravel(), c[1] + YY.ravel()
    out = {'z': [float(z) for z in zs], 'snr': [], 'contrast': [], 'Idef_max': []}
    corr = 0.5 * lam / max(mode.get('colNA') or P['naMax'], 0.05)
    for z in zs:
        Iref, Idef, _, _, _ = mode_images(mode, P, A, orders, x, y, float(z), analyzer)
        dI = Idef - Iref
        mref = float(Iref.mean())
        out['contrast'].append(float(np.abs(dI).max() / mref) if mref > 1e-12 else None)
        out['Idef_max'].append(float(Idef.max()))
        out['snr'].append(detect(Iref.reshape(npx, npx), Idef.reshape(npx, npx), 2 * win / (npx - 1), det, corr)['snr'])
    k = int(np.argmax(out['snr']))
    out['best'] = {'z': out['z'][k], 'snr': out['snr'][k]}
    return out


def focus_range(fs, vox):
    """Focus positions of a sweep: fs = {z0, z1, n}, or {auto: True, n}: from the surface to a little below the
    bottom of the defect (a buried defect's sharpest image lies above its real depth: the films make it look
    shallower, about depth / n)."""
    n = max(2, int(fs.get('n', 11)))
    if fs.get('auto'):
        zr = (vox.get('info') or {}).get('z_range') or (0.0, 0.0)
        return np.linspace(0.0, max(100.0, 1.1 * float(zr[1])), n)
    return np.linspace(float(fs['z0']), float(fs['z1']), n)


def depth_profile(mode, P, Abins):
    """Scattered power into the detector (cross-section, nm^2) from each depth bin alone and from all bins above
    (coherent running sum), averaged over the mode's illumination."""
    k0, ea = P['k0'], P['ea']
    kk = k0 * np.sqrt(ea)
    det = mode['det']
    kdet = P['kdet'][det]
    kz = np.sqrt(np.maximum(kk ** 2 - (kdet ** 2).sum(axis=1), 1e-12))
    wgt = 4 * np.pi ** 2 * kz / kk * P['dk'] ** 2
    nb = Abins.shape[1]
    alone, cum = np.zeros(nb), np.zeros(nb)
    for (g, cf, w) in mode_states(mode, P['dirs'], k0, ea):
        A = Abins[det][:, :, :, 2 * g:2 * g + 2] @ cf                     # (Mdet, nb, 3)
        alone += w * ((np.abs(A) ** 2).sum(axis=2) * wgt[:, None]).sum(axis=0)
        C = np.cumsum(A, axis=1)
        cum += w * ((np.abs(C) ** 2).sum(axis=2) * wgt[:, None]).sum(axis=0)
    return alone.tolist(), cum.tolist()


def finish(st, vox, lam, opt, P, orders, ovs, ovbins, bins, light=None, A_pre=None):
    """Images, pupil maps, numbers and the depth profile of every inspection mode; light = {'ill': (nd, 2, 2),
    'det': (nk,)} adds each mode's light indices (light_indices). A_pre: scattered amplitudes made elsewhere (the
    area field; one depth bin)."""
    if A_pre is not None:
        A, Ab = A_pre, A_pre[:, None]
        bins = {'edges': [float(vox['info']['z_range'][0]), float(vox['info']['z_range'][1])], 'n': 1}
    else:
        A, Ab = scattered(P, ovs, ovbins)
    kk = P['k0'] * np.sqrt(P['ea'])
    fov = 2 * np.pi / P['dk']
    win = float(min(float(opt.get('win', 1000.0)), 0.45 * fov))
    npx = int(np.clip(opt.get('npx', 121), 41, 201))
    zf = float(opt.get('focus', 0) or 0)
    an = opt.get('analyzer', 'none')
    out = {'info': vox['info'], 'preview': vox['preview'], 'lam': lam, 'naMax': P['naMax'], 'fov': fov, 'focus': zf, 'analyzer': an,
           'pupil': {'idx': P['idx'].tolist(), 'nr': P['nr'], 'k': (P['kdet'] / kk).tolist()},
           'depth': {'edges': bins['edges'], 'modes': []}, 'modes': []}
    det = opt.get('det') or {}
    fs = opt.get('focusSweep')
    zs = focus_range(fs, vox) if fs else None
    out['det'] = {**DET_DEFAULT, **{k: v for k, v in det.items() if v not in (None, '')}}
    for m in P['modes']:
        im = image_mode(m, P, A, orders, win, npx, vox['center'], zf, an, det, lam)
        if light is not None:
            im['light'] = {**light_indices(m, P, light['ill'], light['det'], light.get('self')), 'bg': im['num']['Iref_mean']}
        if zs is not None:
            F = through_focus(m, P, A, orders, win, vox['center'], zs, an, det, lam)
            # automatic range: when the best focus is its deepest point, look once as far again below
            if fs.get('auto') and F['best']['z'] == F['z'][-1] and len(zs) > 1:
                z1 = float(zs[-1])
                more = through_focus(m, P, A, orders, win, vox['center'], np.linspace(z1, 2 * z1, len(zs))[1:], an, det, lam)
                F = {k: F[k] + more[k] for k in ('z', 'snr', 'contrast', 'Idef_max')}
                k = int(np.argmax(F['snr']))
                F['best'] = {'z': F['z'][k], 'snr': F['snr'][k]}
            im['focusSweep'] = F
        out['modes'].append(im)
        alone, cum = depth_profile(m, P, Ab)
        out['depth']['modes'].append({'alone': alone, 'cum': cum})
    return out
