"""Layer permittivity in Fourier space.

A layer is given as material coverage maps on an Nu x Nv grid in fractional cell coordinates: pixel (i, j) covers
u in [i, i+1)/Nu along a1 and v in [j, j+1)/Nv along a2, so its value belongs to the pixel center ((i+.5)/Nu, ...).
Arrays are indexed [i, j] = [u, v] (a 1D layer may use Nv = 1). The Fourier coefficient of exp(i (m b1 + n b2) . r)
is c_mn = (1/(Nu Nv)) sum f(u_i, v_j) exp(-2 pi i (m u_i + n v_j)).

Factorization (how the products eps E are written in Fourier space):
  'laurent'  [[eps]] for every in-plane component (simple, slow convergence for metals and TM-like fields)
  'nv'       normal-vector method: the component normal to the material boundaries uses [[1/eps]]^-1, the
             tangential components [[eps]] (Schuster et al., JOSA A 24, 2880 (2007); Goetz et al. 2008). For a 1D
             grating it reduces to Li's rules. The normal field comes from the structure tensor of the smoothed
             material indicators, so it is defined for any number of materials.
"""
import numpy as np


def coefficients(grid):
    """Fourier coefficients c[m mod Ns, n mod Ns] of a grid sampled at pixel centers."""
    Nu, Nv = grid.shape
    c = np.fft.fft2(grid) / (Nu * Nv)
    pu = np.exp(-1j * np.pi * np.fft.fftfreq(Nu))
    pv = np.exp(-1j * np.pi * np.fft.fftfreq(Nv))
    return c * pu[:, None] * pv[None, :]


def conv_matrix(c, mn):
    """Toeplitz-like convolution matrix C[i, j] = c(G_i - G_j) for harmonics mn (N, 2)."""
    Nu, Nv = c.shape
    # differences of harmonics up to +-D need a raster of more than 2D pixels, or they alias onto wrong coefficients
    Du, Dv = int(np.ptp(mn[:, 0])), int(np.ptp(mn[:, 1]))
    if (Nu > 1 and 2 * Du >= Nu) or (Nv > 1 and 2 * Dv >= Nv):
        need = 2 * max(Du, Dv) + 2
        raise ValueError(f'래스터 해상도가 차수에 비해 낮습니다 (셀 한 변 {max(Nu, Nv)} 픽셀, 이 차수에는 {need} 픽셀 이상 필요). '
                         f'단위셀 단계의 "래스터 해상도"를 올리세요.')
    dm = (mn[:, None, 0] - mn[None, :, 0]) % Nu
    dn = (mn[:, None, 1] - mn[None, :, 1]) % Nv
    return c[dm, dn]


def eps_grid(cov, epsmap):
    """Permittivity grid from coverage maps {mat: (Ns, Ns) in [0, 1]}; uncovered area is empty space (eps 1)."""
    tot = sum(cov.values())
    scale = np.where(tot > 1, 1 / np.maximum(tot, 1e-12), 1.0)
    g = np.zeros_like(tot, dtype=complex)
    for m, c in cov.items():
        g += c * scale * epsmap[m]
    g += np.clip(1 - tot * scale, 0, 1)
    return g


def _gvectors(shape, a1, a2):
    from .lattice import reciprocal
    b1, b2 = reciprocal(a1, a2)
    m, n = np.meshgrid(np.fft.fftfreq(shape[0]) * shape[0], np.fft.fftfreq(shape[1]) * shape[1], indexing='ij')
    return m * b1[0] + n * b2[0], m * b1[1] + n * b2[1]


def normal_field(cov, a1, a2, area=None):
    """Unit normal field of the material boundaries as (Nx^2, Nx Ny, Ny^2) grids, or None for a uniform layer.

    area: cell area (nm^2) that sets the tensor smoothing; a supercell passes its unit cell's, so its normal field
    is the unit cell's repeated (else the supercell of a perfect array would differ from the unit cell by ~1 %).

    Structure tensor T = sum_mat grad(chi~) grad(chi~)^T of the lightly smoothed indicators, smoothed again so it is
    defined between boundaries; the normal is its principal direction (sign-free, which is all N N^T needs).
    """
    shape = next(iter(cov.values())).shape
    Gx, Gy = _gvectors(shape, a1, a2)
    G2 = Gx ** 2 + Gy ** 2
    area = area or abs(a1[0] * a2[1] - a1[1] * a2[0])
    # pixel size (nm) along the axes that are resolved (a 1D raster has a single pixel along a2)
    h = min(np.hypot(*a1) / shape[0] if shape[0] > 1 else np.inf, np.hypot(*a2) / shape[1] if shape[1] > 1 else np.inf)
    s1, s2 = 1.0 * h, 0.08 * np.sqrt(area)      # gradient smoothing, tensor smoothing
    g1 = np.exp(-0.5 * G2 * s1 * s1)
    Txx = np.zeros(shape); Txy = np.zeros(shape); Tyy = np.zeros(shape)
    tot = sum(cov.values())
    chis = list(cov.values()) + [np.clip(1 - tot, 0, 1)]
    for chi in chis:
        if np.ptp(chi) < 1e-6:
            continue
        F = np.fft.fft2(chi) * g1
        gx = np.real(np.fft.ifft2(1j * Gx * F)); gy = np.real(np.fft.ifft2(1j * Gy * F))
        Txx += gx * gx; Txy += gx * gy; Tyy += gy * gy
    if Txx.max() + Tyy.max() < 1e-20:
        return None
    g2 = np.exp(-0.5 * G2 * s2 * s2)
    sm = lambda A: np.real(np.fft.ifft2(np.fft.fft2(A) * g2))
    Txx, Txy, Tyy = sm(Txx), sm(Txy), sm(Tyy)
    th = 0.5 * np.arctan2(2 * Txy, Txx - Tyy)
    c, s = np.cos(th), np.sin(th)
    return c * c, c * s, s * s


def is_uniform(cov):
    return all(np.ptp(c) < 1e-6 for c in cov.values())


def layer_matrices(cov, epsmap, mn, a1, a2, factor='nv', nfield=None):
    """Fourier matrices of one layer: E = [[eps]], Einv = [[1/eps]]^-1, and the in-plane tensor blocks
    (exx, exy, eyx, eyy) for the chosen factorization. Also returns the real-space grids for field
    reconstruction."""
    g = eps_grid(cov, epsmap)
    E = conv_matrix(coefficients(g), mn)
    Iv = conv_matrix(coefficients(1 / g), mn)
    Einv = np.linalg.inv(Iv)
    out = {'E': E, 'grid': g}
    if factor == 'laurent' or nfield is None:
        out.update(exx=E, exy=None, eyx=None, eyy=E)
        return out
    nxx, nxy, nyy = nfield
    Cxx, Cxy, Cyy = (conv_matrix(coefficients(a), mn) for a in (nxx, nxy, nyy))
    D = E - Einv
    out.update(exx=E - D @ Cxx, exy=-D @ Cxy, eyx=-D @ Cxy, eyy=E - D @ Cyy, nfield=nfield)
    return out
