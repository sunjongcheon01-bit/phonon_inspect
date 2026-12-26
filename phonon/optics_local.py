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


def local_maps(ids_pad, n_air, mats, hx, hy, hz, lam, progress=None, verbose=True, ambient=None):
    nz, ny, nx = ids_pad.shape
    cols = ids_pad.transpose(1, 2, 0).reshape(ny * nx, nz)            # (column, depth)
    uniq, inv = np.unique(cols, axis=0, return_inverse=True)
    inv = inv.ravel()
    ncol = ny * nx
    q = np.zeros((nz, ny * nx), np.float32)
    Wpe = np.zeros((nz, ny * nx), np.complex64)
    Wif = np.zeros((nz, ny * nx), np.complex64)
    Rs, As = np.zeros(len(uniq)), np.zeros(len(uniq))
    w = np.bincount(inv, minlength=len(uniq)) / ncol                 # area share of each kind of column
    maps_u = []
    for u, col in enumerate(uniq):
        if progress and u % 5 == 0:
            progress(u / len(uniq))
        m = optical_maps(col.reshape(nz, 1, 1), n_air, mats, hx, hy, hz, lam, nharm=1, verbose=False, mode='3d', ambient=ambient)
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


def local_R_map(ids_pad, n_air, mats, hx, hy, hz, lam, ambient=None):
    """Reflectance of every surface position as its own film stack (ny, nx) - the static reflectance image a wide
    probe spot would see where the features are much wider than the wavelength."""
    nz, ny, nx = ids_pad.shape
    cols = ids_pad.transpose(1, 2, 0).reshape(ny * nx, nz)
    uniq, inv = np.unique(cols, axis=0, return_inverse=True)
    Rs = np.array([optical_maps(c.reshape(nz, 1, 1), n_air, mats, hx, hy, hz, lam, nharm=1, verbose=False, mode='1d',
                                ambient=ambient)['R'] for c in uniq])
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
