"""Compiled (numba, multi-core) versions of the 3D staggered-grid update and the signal record of fdtd.Sim.

They do exactly what Sim.step / Sim._record do with numpy (same stencils, same order: velocities, damping of v_z,
displacement, stresses from the new velocities, damping of v_x / v_y afterwards), but in one pass per field without
temporary arrays, and in parallel over depth rows. x and y are periodic, z ends: Zm(f)[0] = f[0], Zp(f)[-1] = -f[-1].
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
    def velocity(vx, vy, vz, uz, sxx, syy, szz, sxy, sxz, syz, bx, by, bz, damp, dt, idx, idy, idz):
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
                    vx[k, j, i] += dt * bx[k, j, i] * ((sxx[k, j, ip] - sxx[k, j, i]) * idx
                                                       + (sxy[k, j, i] - sxy[k, jm, i]) * idy + zxz * idz)
                    vy[k, j, i] += dt * by[k, j, i] * ((sxy[k, j, i] - sxy[k, j, im]) * idx
                                                       + (syy[k, jp, i] - syy[k, j, i]) * idy + zyz * idz)
                    v = (vz[k, j, i] + dt * bz[k, j, i] * ((sxz[k, j, i] - sxz[k, j, im]) * idx
                                                            + (syz[k, j, i] - syz[k, jm, i]) * idy + zzz * idz)) * dk
                    vz[k, j, i] = v
                    uz[k, j, i] += dt * v

    @njit(parallel=True, fastmath=True, cache=True)
    def stress(vx, vy, vz, sxx, syy, szz, sxy, sxz, syz, lam, l2m, mxy, mxz, myz, damp, dt, idx, idy, idz,
               visc, exx_, eyy_, ezz_, exy_, exz_, eyz_, tau, txy, txz, tyz):
        """visc: the e*_ arrays hold the elastic stresses, tau / t** the relaxation times (else they are dummies)."""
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
                    exx = (vx[k, j, i] - vx[k, j, im]) * idx
                    eyy = (vy[k, j, i] - vy[k, jm, i]) * idy
                    ezz = (vz[k, j, i] - (vz[k - 1, j, i] if k > 0 else 0.0)) * idz
                    la = lam[k, j, i]
                    mm = l2m[k, j, i] - la
                    lt = la * (exx + eyy + ezz)
                    rxx = lt + mm * exx
                    ryy = lt + mm * eyy
                    rzz = lt + mm * ezz
                    rxy = mxy[k, j, i] * ((vx[k, jp, i] - vx[k, j, i]) * idy + (vy[k, j, ip] - vy[k, j, i]) * idx)
                    zvx = (vx[kp, j, i] if k < nz - 1 else 0.0) - vx[k, j, i]
                    zvy = (vy[kp, j, i] if k < nz - 1 else 0.0) - vy[k, j, i]
                    rxz = mxz[k, j, i] * (zvx * idz + (vz[k, j, ip] - vz[k, j, i]) * idx)
                    ryz = myz[k, j, i] * (zvy * idz + (vz[k, jp, i] - vz[k, j, i]) * idy)
                    if visc:
                        t = tau[k, j, i]
                        e = exx_[k, j, i] + dt * rxx; exx_[k, j, i] = e; sxx[k, j, i] = e + t * rxx
                        e = eyy_[k, j, i] + dt * ryy; eyy_[k, j, i] = e; syy[k, j, i] = e + t * ryy
                        e = (ezz_[k, j, i] + dt * rzz) * dk; ezz_[k, j, i] = e; szz[k, j, i] = e + t * rzz
                        e = exy_[k, j, i] + dt * rxy; exy_[k, j, i] = e; sxy[k, j, i] = e + txy[k, j, i] * rxy
                        e = exz_[k, j, i] + dt * rxz; exz_[k, j, i] = e; sxz[k, j, i] = e + txz[k, j, i] * rxz
                        e = eyz_[k, j, i] + dt * ryz; eyz_[k, j, i] = e; syz[k, j, i] = e + tyz[k, j, i] * ryz
                    else:
                        sxx[k, j, i] += dt * rxx
                        syy[k, j, i] += dt * ryy
                        szz[k, j, i] = (szz[k, j, i] + dt * rzz) * dk
                        sxy[k, j, i] += dt * rxy
                        sxz[k, j, i] += dt * rxz
                        syz[k, j, i] += dt * ryz

    @njit(parallel=True, fastmath=True, cache=True)
    def damp_lateral(vx, vy, damp, k0):
        """rows k0.. (bottom sponge) and every row whose damping is not 1 above it (top sponge of a buried window)"""
        nz = vx.shape[0]
        for k in prange(nz):
            if k >= k0 or damp[k] != 1.0:
                vx[k] *= damp[k]
                vy[k] *= damp[k]

    @njit(parallel=True, fastmath=True, cache=True)
    def record(uz, dpe_re, dif_re, idz, rows):
        """sum(Re(Dpe) eta) + sum(Re(Dif) uz) and the lateral mean of eta per row (written to rows)."""
        nz, ny, nx = uz.shape
        acc = np.zeros(nz)
        for k in prange(nz):
            a = 0.0
            m = 0.0
            for j in range(ny):
                for i in range(nx):
                    e = (uz[k, j, i] - (uz[k - 1, j, i] if k > 0 else 0.0)) * idz
                    a += dpe_re[k, j, i] * e + dif_re[k, j, i] * uz[k, j, i]
                    m += e
            acc[k] = a
            rows[k] = m / (nx * ny)
        return acc.sum()
