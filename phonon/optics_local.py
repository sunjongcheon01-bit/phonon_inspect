"""Local thin-film optics for cells much wider than the wavelength (pitch of several um).

Each lateral voxel column is treated as its own laterally infinite film stack (exact 1D solution: RCWA with a single
harmonic = transfer matrix), so the pump absorption and the probe sensitivity at (x, y) are those of the films found
under (x, y). This is the geometric-optics limit: right when the features are much wider than the wavelength, wrong
within ~ a wavelength of vertical edges (diffraction, light guided down a hole). Its cost does not depend on the cell
size (only on the number of DIFFERENT columns), unlike full RCWA whose order count grows with (pitch / wavelength)^2.

Detection: the probe power reflected by all columns is summed incoherently, i.e. all diffraction orders are
collected (a µm pitch diffracts the probe by only a few degrees, inside a normal objective):
    dR/R(cell) = sum_col R_col (dR/R)_col / sum_col R_col.
Full RCWA (optics_rcwa) instead detects the specular (0th) order only, which is not what is measured once the pitch
exceeds ~ wavelength / NA - so for wide cells the two differ in the signal even where they agree on the absorption.

The motion of side walls is not in this limit's detection (no Wsx / Wsy maps).

Returns maps in the same form as optics_rcwa.optical_maps(mode='3d'), normalised to the whole cell:
q per volume as is (a local density), Wpe / Wif scaled by (column area / cell area) * (R_col / R_cell) so that sums
over the cell give the detected dR/R; R and A as cell averages.
"""
import numpy as np

from .optics_rcwa import optical_maps
from .structure import RunSums


def _columns(ids_pad, cut):
    """The different columns [(material of each cell, rows cut at the height of the films as in optical_maps)], and which one each position has."""
    nz, n = len(ids_pad), ids_pad[0].size
    at = [(k, a, b) for k, q in sorted((cut or {}).items()) for a, b, _ in q]
    a = np.concatenate([ids_pad.reshape(nz, n)] + [p.reshape(1, n) for _, q in sorted((cut or {}).items()) for _, _, p in q])
    uniq, inv = np.unique(a.T, axis=0, return_inverse=True)
    out = []
    for c in uniq:
        cu = {}
        for (k, z0, z1), m in zip(at, c[nz:]):
            cu.setdefault(k, []).append((z0, z1, np.full((1, 1), m, ids_pad.dtype)))
        out.append((c[:nz], {k: q for k, q in cu.items() if any(p[2][0, 0] != c[k] for p in q)}))
    return out, inv.ravel()


def local_maps(ids_pad, n_air, mats, hx, hy, hz, lam, progress=None, verbose=True, ambient=None, cut=None):
    nz, ny, nx = ids_pad.shape
    uniq, inv = _columns(ids_pad, cut)
    ncol = ny * nx
    q = np.zeros((nz, ny * nx), np.float32)
    Wpe = np.zeros((nz, ny * nx), np.complex64)
    Wif = np.zeros((nz, ny * nx), np.complex64)
    Rs, As = np.zeros(len(uniq)), np.zeros(len(uniq))
    w = np.bincount(inv, minlength=len(uniq)) / ncol                 # area share of each kind of column
    maps_u = []
    for u, (col, cu) in enumerate(uniq):
        if progress and u % 5 == 0:
            progress(u / len(uniq))
        m = optical_maps(col.reshape(nz, 1, 1), n_air, mats, hx, hy, hz, lam, nharm=1, verbose=False, mode='3d', ambient=ambient, cut=cu)
        maps_u.append(m)
        Rs[u], As[u] = m['R'], m['A']
    R, A = float(w @ Rs), float(w @ As)
    for u, m in enumerate(maps_u):
        sel = inv == u
        f = Rs[u] / (R or 1.0) / ncol                                # incoherent detection weight
        q[:, sel] = m['q'][:, 0, 0][:, None]
        Wpe[:, sel] = (m['Wpe'][:, 0, 0] * f)[:, None]
        Wif[:, sel] = (m['Wif'][:, 0, 0] * f)[:, None]
    q, Wpe, Wif = (a.reshape(nz, ny, nx) for a in (q, Wpe, Wif))
    jm = ny // 2
    aW = np.abs(Wpe)
    qsum = float(q.sum() * hx * hy * hz / (nx * ny * hx * hy))
    if verbose:
        print(f'  local thin-film optics λ={lam:.0f} nm: {len(uniq)} different columns of {ncol}, R={R:.3f}, '
              f'absorbed={A:.3f}, sum q dV/A={qsum:.3f}', flush=True)
    return dict(mode='3d', local=True, nx=nx, ny=ny, nz=nz, q=q, Wpe=Wpe, Wif=Wif, G=None, R=R, A=A, qsum=qsum,
                r=None, qsec=q[:, jm, :].astype(float), ssec=aW[:, jm, :].astype(float),
                qprof=q.mean(axis=(1, 2)).astype(float), sprof=aW.sum(axis=(1, 2)).astype(float),
                qmax=float(q.max()), smax=float(aW.max()), ncols=len(uniq), lam=float(lam), mats=list(mats), sshare=_share(ids_pad, aW, len(mats)))


def _share(ids_pad, aW, nm):
    s = np.bincount(ids_pad.ravel(), weights=aW.ravel().astype(float), minlength=nm + 1)
    return s / (s[1:].sum() or 1.0)


def local_R_map(ids_pad, n_air, mats, hx, hy, hz, lam, ambient=None, cut=None):
    """Reflectance of every surface position as its own film stack (ny, nx) - the static reflectance image a wide
    probe spot would see where the features are much wider than the wavelength."""
    nz, ny, nx = ids_pad.shape
    uniq, inv = _columns(ids_pad, cut)
    Rs = np.array([optical_maps(c.reshape(nz, 1, 1), n_air, mats, hx, hy, hz, lam, nharm=1, verbose=False, mode='1d',
                                ambient=ambient, cut=cu)['R'] for c, cu in uniq])
    return Rs[inv.ravel()].reshape(ny, nx).astype(np.float32)


def summarize(maps, ids_pad, nmats):
    """Row summaries (as optical_maps mode '1d') from full maps: qm per material (and per depth run), Spe, Sif."""
    nz = ids_pad.shape[0]
    qm = np.stack([np.bincount(ids_pad[k].ravel(), weights=maps['q'][k].ravel().astype(float), minlength=nmats + 1)
                   for k in range(nz)])
    out = {k: v for k, v in maps.items() if k not in ('q', 'Wpe', 'Wif', 'Wsx', 'Wsy', 'G')}
    W = maps['Wpe']
    SpeM = np.stack([np.bincount(ids_pad[k].ravel(), weights=W[k].real.ravel().astype(float), minlength=nmats + 1)
                     + 1j * np.bincount(ids_pad[k].ravel(), weights=W[k].imag.ravel().astype(float), minlength=nmats + 1) for k in range(nz)])
    rs = RunSums(ids_pad)
    for k in range(nz):
        rs.add(k, maps['q'][k])
    out.update(rs.result(), mode='1d', qm=qm, Spe=W.sum(axis=(1, 2)).astype(complex), SpeM=SpeM, Sif=maps['Wif'].sum(axis=(1, 2)).astype(complex))
    return out
