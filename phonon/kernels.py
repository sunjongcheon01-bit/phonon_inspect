"""Compiled (numba, multi-core) versions of the 3D staggered-grid update and the signal record of fdtd.Sim.

They do exactly what Sim.step / Sim._record do with numpy (same stencils, same order: velocities, damping of v_z,
displacement, stresses from the new velocities and their damping, damping of v_x / v_y afterwards), but in one pass per field without
temporary arrays, and in parallel over depth rows. x and y are periodic, z ends: Zm(f)[0] = f[0], Zp(f)[-1] = -f[-1].
mx / my: mirror (symmetry) planes instead of periodicity in x / y, at both ends of the domain, on the cell faces
where v_x (v_y) lives: there v_x = sigma_xy = sigma_xz = 0 (v_y = sigma_xy = sigma_yz = 0), i.e. the field is the
mirror image across the plane - a symmetric supercell computed on a quarter (half) of it, exactly.
Used when numba is installed (pip install numba) and PHONON_NUMBA is not '0'; otherwise fdtd.py stays on numpy.
"""
import os

import numpy as np

try:
    if os.environ.get('PHONON_NUMBA', '1') == '0':
        raise ImportError('disabled')
    from numba import njit, prange
    AVAILABLE = True
except ImportError:          # pragma: no cover
    AVAILABLE = False

if AVAILABLE:
    @njit(parallel=True, fastmath=True, cache=True)
    def velocity(vx, vy, vz, uz, sxx, syy, szz, sxy, sxz, syz, bx, by, bz, damp, dt, idx, idy, idz, mx=False, my=False):
        nz, ny, nx = vz.shape
        for k in prange(nz):
            km = k - 1
            kp = k + 1
            dk = damp[k]
            for j in range(ny):
                jm = j - 1 if j > 0 else ny - 1
                jp = j + 1 if j < ny - 1 else 0
                for i in range(nx):
                    im = i - 1 if i > 0 else nx - 1
                    ip = i + 1 if i < nx - 1 else 0
                    zxz = sxz[k, j, i] - (sxz[km, j, i] if k > 0 else 0.0)
                    zyz = syz[k, j, i] - (syz[km, j, i] if k > 0 else 0.0)
                    zzz = (szz[kp, j, i] if k < nz - 1 else 0.0) - szz[k, j, i]
                    # mirror planes: the odd fields on the plane below index 0 are zero
                    sxy_im = 0.0 if (mx and i == 0) else sxy[k, j, im]
                    sxz_im = 0.0 if (mx and i == 0) else sxz[k, j, im]
                    sxy_jm = 0.0 if (my and j == 0) else sxy[k, jm, i]
                    syz_jm = 0.0 if (my and j == 0) else syz[k, jm, i]
                    if mx and i == nx - 1:
                        vx[k, j, i] = 0.0
                    else:
                        vx[k, j, i] += dt * bx[k, j, i] * ((sxx[k, j, ip] - sxx[k, j, i]) * idx
                                                           + (sxy[k, j, i] - sxy_jm) * idy + zxz * idz)
                    if my and j == ny - 1:
                        vy[k, j, i] = 0.0
                    else:
                        vy[k, j, i] += dt * by[k, j, i] * ((sxy[k, j, i] - sxy_im) * idx
                                                           + (syy[k, jp, i] - syy[k, j, i]) * idy + zyz * idz)
                    v = (vz[k, j, i] + dt * bz[k, j, i] * ((sxz[k, j, i] - sxz_im) * idx
                                                            + (syz[k, j, i] - syz_jm) * idy + zzz * idz)) * dk
                    vz[k, j, i] = v
                    uz[k, j, i] += dt * v

    @njit(parallel=True, fastmath=True, cache=True)
    def stress(vx, vy, vz, sxx, syy, szz, sxy, sxz, syz, lam, l2m, mxy, mxz, myz, damp, dt, idx, idy, idz,
               visc, exx_, eyy_, ezz_, exy_, exz_, eyz_, tau, txy, txz, tyz, cub, D, mx=False, my=False):
        """visc: the e*_ arrays hold the elastic stresses, tau / t** the relaxation times (else they are dummies).
        cub: D holds the crystal's in-plane term (fdtd._setup), else it is a dummy."""
        nz, ny, nx = vz.shape
        for k in prange(nz):
            kp = k + 1
            dk = damp[k]
            for j in range(ny):
                jm = j - 1 if j > 0 else ny - 1
                jp = j + 1 if j < ny - 1 else 0
                for i in range(nx):
                    im = i - 1 if i > 0 else nx - 1
                    ip = i + 1 if i < nx - 1 else 0
                    exx = (vx[k, j, i] - (0.0 if (mx and i == 0) else vx[k, j, im])) * idx
                    eyy = (vy[k, j, i] - (0.0 if (my and j == 0) else vy[k, jm, i])) * idy
                    ezz = (vz[k, j, i] - (vz[k - 1, j, i] if k > 0 else 0.0)) * idz
                    la = lam[k, j, i]
                    mm = l2m[k, j, i] - la
                    lt = la * (exx + eyy + ezz)
                    rxx = lt + mm * exx
                    ryy = lt + mm * eyy
                    if cub:
                        dd = D[k, j, i] * (exx - eyy)
                        rxx += dd
                        ryy -= dd
                    rzz = lt + mm * ezz
                    rxy = mxy[k, j, i] * ((vx[k, jp, i] - vx[k, j, i]) * idy + (vy[k, j, ip] - vy[k, j, i]) * idx)
                    zvx = (vx[kp, j, i] if k < nz - 1 else 0.0) - vx[k, j, i]
                    zvy = (vy[kp, j, i] if k < nz - 1 else 0.0) - vy[k, j, i]
                    rxz = mxz[k, j, i] * (zvx * idz + (vz[k, j, ip] - vz[k, j, i]) * idx)
                    ryz = myz[k, j, i] * (zvy * idz + (vz[k, jp, i] - vz[k, j, i]) * idy)
                    # on a mirror plane (last index) the odd stresses stay zero
                    zx = mx and i == nx - 1
                    zy = my and j == ny - 1
                    if zx or zy:
                        rxy = 0.0
                    if zx:
                        rxz = 0.0
                    if zy:
                        ryz = 0.0
                    if visc:
                        t = tau[k, j, i]
                        e = (exx_[k, j, i] + dt * rxx) * dk; exx_[k, j, i] = e; sxx[k, j, i] = e + t * rxx
                        e = (eyy_[k, j, i] + dt * ryy) * dk; eyy_[k, j, i] = e; syy[k, j, i] = e + t * ryy
                        e = (ezz_[k, j, i] + dt * rzz) * dk; ezz_[k, j, i] = e; szz[k, j, i] = e + t * rzz
                        e = (exy_[k, j, i] + dt * rxy) * dk; exy_[k, j, i] = e; sxy[k, j, i] = e + txy[k, j, i] * rxy
                        e = (exz_[k, j, i] + dt * rxz) * dk; exz_[k, j, i] = e; sxz[k, j, i] = e + txz[k, j, i] * rxz
                        e = (eyz_[k, j, i] + dt * ryz) * dk; eyz_[k, j, i] = e; syz[k, j, i] = e + tyz[k, j, i] * ryz
                    else:
                        sxx[k, j, i] = (sxx[k, j, i] + dt * rxx) * dk
                        syy[k, j, i] = (syy[k, j, i] + dt * ryy) * dk
                        szz[k, j, i] = (szz[k, j, i] + dt * rzz) * dk
                        sxy[k, j, i] = (sxy[k, j, i] + dt * rxy) * dk
                        sxz[k, j, i] = (sxz[k, j, i] + dt * rxz) * dk
                        syz[k, j, i] = (syz[k, j, i] + dt * ryz) * dk

    @njit(parallel=True, fastmath=True, cache=True)
    def damp_lateral(vx, vy, damp, k0):
        """rows k0.. (bottom sponge) and every row whose damping is not 1 above it (top sponge of a buried window)"""
        nz = vx.shape[0]
        for k in prange(nz):
            if k >= k0 or damp[k] != 1.0:
                vx[k] *= damp[k]
                vy[k] *= damp[k]

    @njit(fastmath=True, cache=True)
    def wall_move(v, idx, u, dt):
        """Displacement of the side-wall faces (flat indices idx into the lateral velocity v)."""
        f = v.ravel()                                            # (a view: the fields are contiguous)
        for n in range(idx.size):
            u[n] += dt * f[idx[n]]

    @njit(parallel=True, fastmath=True, cache=True)
    def record(uz, dpe_re, dif_re, idz, rows, ids, part):
        """sum(Re(Dpe) eta) + sum(Re(Dif) uz) and the lateral mean of eta per row (written to rows).
        part: some cells are shared (mix.py); then only cells whose middle is filled (ids) count in that mean."""
        nz, ny, nx = uz.shape
        acc = np.zeros(nz)
        for k in prange(nz):
            a = 0.0
            m = 0.0
            for j in range(ny):
                for i in range(nx):
                    e = (uz[k, j, i] - (uz[k - 1, j, i] if k > 0 else 0.0)) * idz
                    a += dpe_re[k, j, i] * e + dif_re[k, j, i] * uz[k, j, i]
                    if not part or ids[k, j, i] > 0:
                        m += e
            acc[k] = a
            rows[k] = m / (nx * ny)
        return acc.sum()


# ---- heat: approximate-factorisation backward Euler (phonon/heat.py) ----------------------------------------------
# A T = [ (gx_i (T_i+1 - T_i) - gx_i-1 (T_i - T_i-1)) / hx + (same in y) / hy + (gz_k (T_k+1 - T_k) - gz_k-1 (...)) / hz_k ] / C
# step: r = dt A T;  (I - dt Ax) u = r (x lines, periodic);  (I - dt Ay) w = u (y, periodic);  (I - dt Az) d = w (z);
# T += d. Void cells (C = 0) stay at 0.
def _tri(a, b, c, d, x, cp, dp, n):
    cp[0] = c[0] / b[0]
    dp[0] = d[0] / b[0]
    for i in range(1, n):
        m = b[i] - a[i] * cp[i - 1]
        cp[i] = c[i] / m
        dp[i] = (d[i] - a[i] * dp[i - 1]) / m
    x[n - 1] = dp[n - 1]
    for i in range(n - 2, -1, -1):
        x[i] = dp[i] - cp[i] * x[i + 1]


def _cyc(a, b, c, d, x, n):
    """periodic tridiagonal: a[i] multiplies x[i-1] (a[0]: x[n-1]), c[i] x[i+1] (c[n-1]: x[0])."""
    if n == 1:
        x[0] = d[0] / (b[0] + a[0] + c[0])
        return
    if n == 2:
        p, q = b[0], a[0] + c[0]
        r, s = a[1] + c[1], b[1]
        det = p * s - q * r
        x[0] = (d[0] * s - q * d[1]) / det
        x[1] = (p * d[1] - r * d[0]) / det
        return
    g = -b[0]
    bb = b.copy()
    bb[0] = b[0] - g
    bb[n - 1] = b[n - 1] - a[0] * c[n - 1] / g
    cp, dp = np.empty(n), np.empty(n)
    _tri(a, bb, c, d, x, cp, dp, n)
    u = np.zeros(n)
    u[0] = g
    u[n - 1] = c[n - 1]
    z = np.empty(n)
    _tri(a, bb, c, u, z, cp, dp, n)
    f = (x[0] + a[0] * x[n - 1] / g) / (1 + z[0] + a[0] * z[n - 1] / g)
    for i in range(n):
        x[i] -= f * z[i]


def heat_adi_py(T, C, gx, gy, gz, hzs, hx, hy, dt):
    nz, ny, nx = T.shape
    r = np.zeros((nz, ny, nx))
    for k in _prange(nz):
        for j in range(ny):
            jm = j - 1 if j > 0 else ny - 1
            jp = j + 1 if j < ny - 1 else 0
            for i in range(nx):
                c = C[k, j, i]
                if c <= 0:
                    continue
                im = i - 1 if i > 0 else nx - 1
                ip = i + 1 if i < nx - 1 else 0
                t = T[k, j, i]
                fx = (gx[k, j, i] * (T[k, j, ip] - t) - gx[k, j, im] * (t - T[k, j, im])) / hx
                fy = (gy[k, j, i] * (T[k, jp, i] - t) - gy[k, jm, i] * (t - T[k, jm, i])) / hy
                fz = 0.0
                if k < nz - 1:
                    fz += gz[k, j, i] * (T[k + 1, j, i] - t)
                if k > 0:
                    fz -= gz[k - 1, j, i] * (t - T[k - 1, j, i])
                r[k, j, i] = dt * (fx + fy + fz / hzs[k]) / c
    # x lines
    for k in _prange(nz):
        a, b, cc, d, x = np.empty(nx), np.empty(nx), np.empty(nx), np.empty(nx), np.empty(nx)
        for j in range(ny):
            for i in range(nx):
                c = C[k, j, i]
                im = i - 1 if i > 0 else nx - 1
                if c > 0:
                    w = dt / (hx * c)
                    a[i] = -w * gx[k, j, im]
                    cc[i] = -w * gx[k, j, i]
                    b[i] = 1 - a[i] - cc[i]
                else:
                    a[i] = 0.0; cc[i] = 0.0; b[i] = 1.0
                d[i] = r[k, j, i]
            _cyc(a, b, cc, d, x, nx)
            for i in range(nx):
                r[k, j, i] = x[i]
    # y lines
    for k in _prange(nz):
        a, b, cc, d, x = np.empty(ny), np.empty(ny), np.empty(ny), np.empty(ny), np.empty(ny)
        for i in range(nx):
            for j in range(ny):
                c = C[k, j, i]
                jm = j - 1 if j > 0 else ny - 1
                if c > 0:
                    w = dt / (hy * c)
                    a[j] = -w * gy[k, jm, i]
                    cc[j] = -w * gy[k, j, i]
                    b[j] = 1 - a[j] - cc[j]
                else:
                    a[j] = 0.0; cc[j] = 0.0; b[j] = 1.0
                d[j] = r[k, j, i]
            _cyc(a, b, cc, d, x, ny)
            for j in range(ny):
                r[k, j, i] = x[j]
    # z lines
    for j in _prange(ny):
        a, b, cc, d, x, cp, dp = np.empty(nz), np.empty(nz), np.empty(nz), np.empty(nz), np.empty(nz), np.empty(nz), np.empty(nz)
        for i in range(nx):
            for k in range(nz):
                c = C[k, j, i]
                if c > 0:
                    w = dt / (hzs[k] * c)
                    a[k] = -w * gz[k - 1, j, i] if k > 0 else 0.0
                    cc[k] = -w * gz[k, j, i] if k < nz - 1 else 0.0
                    b[k] = 1 - a[k] - cc[k]
                else:
                    a[k] = 0.0; cc[k] = 0.0; b[k] = 1.0
                d[k] = r[k, j, i]
            _tri(a, b, cc, d, x, cp, dp, nz)
            for k in range(nz):
                T[k, j, i] += x[k]


if AVAILABLE:
    _prange = prange
    _tri = njit(cache=True)(_tri)
    _cyc = njit(cache=True)(_cyc)
    heat_adi = njit(parallel=True, cache=True)(heat_adi_py)
else:                                                    # pragma: no cover
    _prange = range
    heat_adi = heat_adi_py


if AVAILABLE:
    @njit(parallel=True, fastmath=True, cache=True)
    def colsum(uz, dpe_re, dif_re, idz, out):
        """Per surface position (column): Re(Dpe) eta + Re(Dif) uz summed over depth (its share of dR/R)."""
        nz, ny, nx = uz.shape
        for j in prange(ny):
            for i in range(nx):
                a = 0.0
                for k in range(nz):
                    e = (uz[k, j, i] - (uz[k - 1, j, i] if k > 0 else 0.0)) * idz
                    a += dpe_re[k, j, i] * e + dif_re[k, j, i] * uz[k, j, i]
                out[j, i] = a
