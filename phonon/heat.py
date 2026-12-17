"""Heat after the pump pulse: diffusion on the voxel grid, interface (Kapitza) resistance, thermoreflectance.

    rho c dT/dt = div(k grad T)        on the voxel grid (x, y periodic; top surface adiabatic; void = no heat)
    faces between two materials: conductance per area g = 1 / (h_a / 2 k_a + h_b / 2 k_b + R_int)
    below the grid: the bottom material continued by rows growing x1.25 in thickness (far bottom adiabatic), so heat
    can leave the structure into the substrate
    T(t=0) = F q / (rho c)            the absorbed pump energy (same as the acoustic source, fdtd.Sim with fluence)

Time stepping: backward Euler with geometrically growing steps (from 0.05 ps, x1.04 per step) - stable for any step,
first order; 1D: laterally averaged rows (capacity = area mean, vertical conductance = parallel mean over the columns,
no lateral flow); 3D: approximate factorisation (I - dt Ax)(I - dt Ay)(I - dt Az) dT = dt A T (x, y periodic cyclic
tridiagonal, z tridiagonal), compiled with numba when available.

Thermoreflectance: d eps / dT = 2 n dn/dT, and the probe sensitivity per d eps is the photo-elastic map divided by
d eps / d eta = 2 n dn/deta, so  W_th = W_pe * (dn/dT) / (dn/deta)  per voxel; dR/R_th(t) = Re sum W_th T dV.
"""
import numpy as np

from . import kernels as KN
from . import materials as M

GROW, DT0 = 1.04, 0.05e-12


def props(mats, probe_wl=400.0):
    """k, rho c, and the thermoreflectance / photo-elastic ratio per material index: Wpe (built with d eps / d eta =
    materials.pe at the probe wavelength) times ratio = 2 n dn/dT / (d eps / d eta) gives the dR/R per K."""
    ms = [M.get(m) for m in mats]
    k = np.array([0.0] + [m.kth for m in ms])
    cv = np.array([0.0] + [m.cv for m in ms])
    try:
        from .optics_rcwa import pe_table, eps_of
        pe = pe_table(mats, probe_wl)
        n = np.array([1.0 + 0j] + [np.sqrt(complex(eps_of(m, probe_wl))) for m in mats])
    except Exception:
        pe = np.array([0j] + [M.pe(m, probe_wl) for m in ms])
        n = np.array([1.0 + 0j] + [complex(m.n(probe_wl)) for m in ms])
    dndT = np.array([0j] + [complex(m.dndT) for m in ms])
    ratio = np.where(np.abs(pe) > 0, 2 * n * dndT / np.where(np.abs(pe) > 0, pe, 1), 0j)
    ratio[0] = 0j
    return k, cv, ratio


def extension(hz, depth, ext_nm):
    """Thicknesses of the rows added below the grid (the substrate continued)."""
    hs, tot, h = [], 0.0, hz
    while tot < ext_nm:
        h *= 1.25
        hs.append(h)
        tot += h
    return np.array(hs)


def face_g(ka, kb, ha, hb, same, R):
    """Conductance per area [W/(m^2 K)] across a face, ha / hb the distances (m) to the two cell centres x2."""
    with np.errstate(divide='ignore', invalid='ignore'):
        r = np.where(ka > 0, ha / (2 * np.where(ka > 0, ka, 1)), np.inf) + np.where(kb > 0, hb / (2 * np.where(kb > 0, kb, 1)), np.inf)
        r = r + np.where(same, 0.0, R)
        return np.where(np.isfinite(r) & (r > 0), 1 / r, 0.0)


class Heat:
    """ids (nz, ny, nx) of the acoustic grid (top row = top of the structure or of a buried window), T0 (same shape,
    K), Wth (same shape, complex: dR/R per K per voxel, already x dV). dims '1d' | '3d'. R_int [m^2 K / W]."""

    def __init__(self, ids, mats, hx, hy, hz, T0, Wth, dims='1d', R_int=5e-9, ext_nm=20000.0):
        k, cv, _ = props(mats)
        nm = 1e-9
        hzs = np.concatenate([np.full(ids.shape[0], hz), extension(hz, ids.shape[0] * hz, ext_nm)]) * nm
        ext = len(hzs) - ids.shape[0]
        ids = np.concatenate([ids, np.repeat(ids[-1:], ext, axis=0)])
        self.nz0, self.dims, self.hzs = T0.shape[0], dims, hzs
        K, C = k[ids], cv[ids]
        hx, hy = hx * nm, hy * nm
        if dims == '1d':
            same_z = ids[1:] == ids[:-1]
            gz = face_g(K[:-1], K[1:], hzs[:-1, None, None], hzs[1:, None, None], same_z, R_int).mean(axis=(1, 2))
            self.C = C.mean(axis=(1, 2))                         # J / (m^3 K), row mean (voids count as 0)
            self.gz = gz                                         # W / (m^2 K), between rows k, k+1
            self.T = np.concatenate([np.where(self.C[:self.nz0] > 0, (T0 * C[:self.nz0]).mean(axis=(1, 2)) / np.where(self.C[:self.nz0] > 0, self.C[:self.nz0], 1), 0),
                                     np.zeros(ext)])
            self.Wth = np.concatenate([Wth.sum(axis=(1, 2)), np.zeros(ext)])
        else:
            same = lambda a, b: a == b
            self.gx = face_g(K, np.roll(K, -1, 2), hx, hx, same(ids, np.roll(ids, -1, 2)), R_int)
            self.gy = face_g(K, np.roll(K, -1, 1), hy, hy, same(ids, np.roll(ids, -1, 1)), R_int)
            gz = face_g(K[:-1], K[1:], hzs[:-1, None, None], hzs[1:, None, None], ids[1:] == ids[:-1], R_int)
            self.gz = np.concatenate([gz, np.zeros((1,) + gz.shape[1:])])   # face k|k+1, last = bottom (adiabatic)
            self.C = C
            self.T = np.concatenate([T0, np.zeros((ext,) + T0.shape[1:])])
            self.Wth = np.concatenate([Wth, np.zeros((ext,) + Wth.shape[1:], Wth.dtype)])
            self.hx, self.hy = hx, hy
        self.E0 = self.energy(grid_only=True)
        self.t = 0.0

    def energy(self, grid_only=True):
        """Heat in the structure (J per m^2 of the cell area); grid_only: without the substrate extension."""
        n = self.nz0 if grid_only else len(self.hzs)
        if self.dims == '1d':
            return float(np.sum(self.C[:n] * self.T[:n] * self.hzs[:n]))
        return float(np.sum((self.C[:n] * self.T[:n]).mean(axis=(1, 2)) * self.hzs[:n]))

    def signal(self):
        return float(np.real(np.sum(self.Wth * self.T)))

    def step(self, dt):
        if self.dims == '1d':
            self.T = _be_1d(self.T, self.C, self.gz, self.hzs, dt)
        elif KN.AVAILABLE:
            KN.heat_adi(self.T, self.C, self.gx, self.gy, self.gz, self.hzs, self.hx, self.hy, dt)
        else:
            self.T = _adi_np(self.T, self.C, self.gx, self.gy, self.gz, self.hzs, self.hx, self.hy, dt)
        self.t += dt

    def run(self, t_end_ps=12500.0, n_out=160, cb=None, snap_ps=()):
        """Log-spaced output from 1 ps: t (ps), dR/R thermoreflectance, heat left in the structure (fraction), mean
        temperature of the top row(s), row-mean T(z) of the grid rows at each output time; snapshots of T (3D: the
        y-middle x-z section) at snap_ps."""
        outs = np.geomspace(1.0, t_end_ps, n_out)
        t_ps, sig, left, top, prof, snaps, surf, surf_t = [], [], [], [], [], [], [], []
        dt, j, sj = DT0, 0, 0
        snap_ps = sorted(snap_ps)
        record = lambda: (t_ps.append(self.t * 1e12), sig.append(self.signal()), left.append(self.energy() / (self.E0 or 1)),
                          top.append(self.top_T()), prof.append(self.profile()))
        record()
        while j < n_out:
            target = outs[j] * 1e-12
            while self.t < target - 1e-21:
                h = min(dt, target - self.t)
                self.step(h)
                dt *= GROW
            while sj < len(snap_ps) and snap_ps[sj] <= outs[j] + 1e-9:
                snaps.append((self.t * 1e12, self.section()))
                sj += 1
            record()
            if self.dims == '3d' and (j % 4 == 0 or j == n_out - 1):
                surf.append(self.surface())
                surf_t.append(self.t * 1e12)
            j += 1
            if cb:
                cb(j / n_out)
        return dict(t=np.array(t_ps), dR=np.array(sig), left=np.array(left), top=np.array(top),
                    prof=np.array(prof, np.float32), snaps=snaps, E0=self.E0,
                    surf=np.array(surf, np.float32) if surf else None, surf_t=np.array(surf_t))

    def profile(self):
        T = self.T[:self.nz0]
        return T if self.dims == '1d' else T.mean(axis=(1, 2))

    def top_T(self):
        T = self.T[:self.nz0]
        if self.dims == '1d':
            k = int(np.argmax(self.C[:self.nz0] > 0))
            return float(T[k])
        c = self.C[:self.nz0]
        filled = (c > 0)
        kk = np.argmax(filled, axis=0)                         # first material row of every column
        jj, ii = np.indices(kk.shape)
        v = T[kk, jj, ii][filled[kk, jj, ii]]
        return float(v.mean()) if v.size else 0.0

    def surface(self):
        """Temperature of the first material cell of every column (the top surface seen from above), (ny, nx)."""
        T, c = self.T[:self.nz0], self.C[:self.nz0]
        kk = np.argmax(c > 0, axis=0)
        jj, ii = np.indices(kk.shape)
        return T[kk, jj, ii].astype(np.float32)

    def section(self):
        T = self.T[:self.nz0]
        return T.astype(np.float32).copy() if self.dims == '1d' else T[:, T.shape[1] // 2, :].astype(np.float32).copy()


def _tridiag(a, b, c, d):
    """Thomas: a sub, b diag, c super (a[0], c[-1] unused)."""
    n = len(b)
    cp, dp = np.empty(n), np.empty(n)
    cp[0], dp[0] = c[0] / b[0], d[0] / b[0]
    for i in range(1, n):
        m = b[i] - a[i] * cp[i - 1]
        cp[i] = c[i] / m if i < n - 1 else 0.0
        dp[i] = (d[i] - a[i] * dp[i - 1]) / m
    x = np.empty(n)
    x[-1] = dp[-1]
    for i in range(n - 2, -1, -1):
        x[i] = dp[i] - cp[i] * x[i + 1]
    return x


def _be_1d(T, C, gz, hz, dt):
    n = len(T)
    cap = np.where(C > 0, C * hz, 0.0)                         # J / (m^2 K) per row
    a, b, c = np.zeros(n), np.ones(n), np.zeros(n)
    live = cap > 0
    up = np.concatenate([[0.0], gz])                           # face above row k
    dn = np.concatenate([gz, [0.0]])                           # face below row k
    b = np.where(live, cap + dt * (up + dn), 1.0)
    a = np.where(live, -dt * up, 0.0)
    c = np.where(live, -dt * dn, 0.0)
    d = np.where(live, cap * T, 0.0)
    return _tridiag(a, b, c, d)


def _adi_np(T, C, gx, gy, gz, hzs, hx, hy, dt):
    """numpy fallback of kernels.heat_adi (slow: python loops over lines)."""
    T = T.copy()
    KN_np_adi(T, C, gx, gy, gz, hzs, hx, hy, dt)
    return T


def KN_np_adi(T, C, gx, gy, gz, hzs, hx, hy, dt):
    from .kernels import heat_adi_py
    heat_adi_py(T, C, gx, gy, gz, hzs, hx, hy, dt)
