"""2D rigorous coupled-wave analysis (Fourier modal method) for a stack of layers periodic on a lattice a1, a2.

Conventions: z points down (into the wafer), z = 0 is the top of the first layer; the ambient (air) is above and a
semi-infinite substrate below. Time dependence e^{-i w t}, lengths in nm, k0 = 2 pi / lambda, Htilde = eta0 H.
Fields are sums over harmonics i of exp(i k0 (Kx_i x + Ky_i y)) with Kx_i = (k_x,inc + G_x,i) / k0.

In every layer, with ' = d/d(k0 z):
    [Ex; Ey]' = i P [Hx; Hy],   [Hx; Hy]' = i Q [Ex; Ey]
    P = [[Kx Ezi Ky, I - Kx Ezi Kx], [Ky Ezi Ky - I, -Ky Ezi Kx]]            Ezi = [[eps]]^-1
    Q = [[-Kx Ky - eyx, Kx^2 - eyy], [exx - Ky^2, Ky Kx + exy]]
    Ez = -Ezi (Kx Hy - Ky Hx),  Hz = Kx Ey - Ky Ex
Modes: q^2 = eig(P Q), e = W, h = +-V with V = Q W / q (down: e^{+i q k0 z}, up: e^{-i q k0 z}), Im q >= 0.

Layer j holds down amplitudes c+ referenced at its top and up amplitudes c- referenced at its bottom, so every
propagation factor has |X| <= 1 (stable for thick and evanescent layers). Reflection recursion from the substrate
up: Gamma (up = Gamma down, both at the top of a layer); at the interface j | k
    a + b = Wj^-1 Wk (I + Gk) c,   a - b = Vj^-1 Vk (I - Gk) c
gives c = T a (into k) and b = R a (back into j), Gj = Xj R Xj.
"""
import numpy as np
from scipy.linalg import lu_factor, lu_solve

from .lattice import kvectors
from . import fourier


def csqrt_down(x):
    """sqrt with Im >= 0 (decaying downward); for (nearly) real values Re >= 0 (propagating downward)."""
    q = np.sqrt(x.astype(complex))
    flip = (q.imag < -1e-14) | ((np.abs(q.imag) <= 1e-14) & (q.real < 0))
    q[flip] = -q[flip]
    tiny = np.abs(q) < 1e-9
    q[tiny] = 1e-9
    return q


class Modes:
    """Eigen-modes of one layer: q (2N,), W, V (2N, 2N) and their inverses; Ezi for Ez; mats for D."""
    __slots__ = ('q', 'W', 'V', 'Wi', 'Vi', 'Ezi', 'uniform', 'eps', 'mat', 'grid')


def uniform_modes(eps, Kx, Ky):
    N = len(Kx)
    q = csqrt_down(eps - Kx ** 2 - Ky ** 2)
    M = Modes()
    M.uniform, M.eps, M.grid = True, eps, None
    M.q = np.concatenate([q, q])
    M.W = np.eye(2 * N, dtype=complex); M.Wi = M.W
    a, b, c, d = -Kx * Ky / q, (Kx ** 2 - eps) / q, (eps - Ky ** 2) / q, Kx * Ky / q
    V = np.zeros((2 * N, 2 * N), complex)
    i = np.arange(N)
    V[i, i], V[i, N + i], V[N + i, i], V[N + i, N + i] = a, b, c, d
    # a d - b c = eps q^2 / q^2 = eps exactly. Computed from the entries it cancels to 0 where an order grazes
    # (q -> 0 at a Rayleigh anomaly, lambda = period / m) and the inverse became NaN.
    det = np.full(N, eps, complex)
    Vi = np.zeros_like(V)
    Vi[i, i], Vi[i, N + i], Vi[N + i, i], Vi[N + i, N + i] = d / det, -b / det, -c / det, a / det
    M.V, M.Vi = V, Vi
    M.Ezi = np.diag(np.full(N, 1 / eps, complex))
    M.mat = None
    return M


def patterned_modes(mats, Kx, Ky):
    """mats: output of fourier.layer_matrices."""
    N = len(Kx)
    I = np.eye(N)
    Ezi = np.linalg.inv(mats['E'])
    KxD, KyD = np.diag(Kx), np.diag(Ky)
    P = np.block([[Kx[:, None] * Ezi * Ky[None, :], I - Kx[:, None] * Ezi * Kx[None, :]],
                  [Ky[:, None] * Ezi * Ky[None, :] - I, -Ky[:, None] * Ezi * Kx[None, :]]])
    exx, eyy = mats['exx'], mats['eyy']
    exy = mats['exy'] if mats['exy'] is not None else 0 * I
    eyx = mats['eyx'] if mats['eyx'] is not None else 0 * I
    Q = np.block([[-KxD @ KyD - eyx, KxD @ KxD - eyy],
                  [exx - KyD @ KyD, KyD @ KxD + exy]])
    w2, W = np.linalg.eig(P @ Q)
    q = csqrt_down(w2)
    V = (Q @ W) / q[None, :]
    M = Modes()
    M.uniform, M.eps, M.grid = False, None, mats['grid']
    M.q, M.W, M.V = q, W, V
    M.Wi, M.Vi = np.linalg.inv(W), np.linalg.inv(V)
    M.Ezi = Ezi
    M.mat = mats
    return M


def _pexp(a):
    """exp(a) with the growth capped: above the surface (z < 0 in the ambient) the evanescent orders would grow
    without bound, and their zero amplitude times an infinite factor gave NaN fields."""
    return np.exp(np.minimum(a.real, 600.0) + 1j * a.imag)


class Stack:
    """Geometry and permittivity of one structure at one wavelength.

    layers: [{'d': nm, 'key': raster key}] top to bottom; substrate: raster key (semi-infinite);
    rasters: {key: {mat: (Ns, Ns) coverage}}; epsmap: {mat: eps}; ambient eps (default air).
    """

    def __init__(self, a1, a2, layers, substrate, rasters, epsmap, one_d=False, ambient=1.0, nf_area=None):
        self.a1, self.a2, self.one_d = np.asarray(a1, float), np.asarray(a2, float), one_d
        self.layers, self.substrate, self.rasters, self.epsmap, self.ambient = layers, substrate, rasters, epsmap, ambient
        self.nf_area = nf_area          # unit-cell area of a supercell (normal-field smoothing), else None
        self._nf = {}

    def nfield(self, key):
        if key not in self._nf:
            self._nf[key] = fourier.normal_field(self.rasters[key], self.a1, self.a2, self.nf_area)
        return self._nf[key]

    def uniform_eps(self, key):
        cov = self.rasters[key]
        if not fourier.is_uniform(cov):
            return None
        return complex(fourier.eps_grid({m: c[:1, :1] for m, c in cov.items()}, self.epsmap)[0, 0])


def layer_modes(stack, key, Kx, Ky, mn, factor='nv'):
    """Modes of the layer with raster `key` (uniform layers analytically)."""
    e = stack.uniform_eps(key)
    if e is not None:
        return uniform_modes(e, Kx, Ky)
    mats = fourier.layer_matrices(stack.rasters[key], stack.epsmap, mn, stack.a1, stack.a2, factor,
                                  stack.nfield(key) if factor == 'nv' else None)
    return patterned_modes(mats, Kx, Ky)


def unique_keys(stack):
    seen = []
    for k in [L['key'] for L in stack.layers] + [stack.substrate]:
        if k not in seen:
            seen.append(k)
    return seen


def solve(stack, lam, kx, ky, mn, factor='nv', pols=None, modes=None):
    """Solve the stack for incident plane waves (in-plane wavevector kx, ky, rad/nm) from the ambient.

    pols: (2N, npol) or None; default columns are the s and p waves of the 0th order. modes: precomputed
    {raster key: Modes} (for example from a process pool), computed here when missing. Returns a Solution.
    """
    k0 = 2 * np.pi / lam
    Kx, Ky = kvectors(stack.a1, stack.a2, mn, kx, ky, k0)
    N = len(Kx)
    cache = dict(modes or {})

    def modes_of(key):
        if key not in cache:
            cache[key] = layer_modes(stack, key, Kx, Ky, mn, factor)
        return cache[key]

    amb = uniform_modes(stack.ambient, Kx, Ky)
    seq = [(amb, 0.0)] + [(modes_of(L['key']), float(L['d'])) for L in stack.layers] + [(modes_of(stack.substrate), 0.0)]
    n = len(seq)
    X = [np.exp(1j * M.q * k0 * d) if d else np.ones(2 * N, complex) for M, d in seq]
    # bottom-up reflection recursion. With Pw = Wj^-1 Wk, Pv = Vj^-1 Vk (cached per layer pair, so a repeated
    # stack such as ONON pays for them once): A = (S + D G) / 2, B = (D + S G) / 2, S = Pw + Pv, D = Pw - Pv,
    # T = A^-1 and R = B A^-1 from one LU factorization of A.
    Gam = [None] * n
    Rb = [None] * n
    LU = [None] * n
    pairs = {}
    Gam[n - 1] = None                       # no up-going wave in the substrate
    for j in range(n - 2, -1, -1):
        Mj, Mk = seq[j][0], seq[j + 1][0]
        pk = (id(Mj), id(Mk))
        if pk not in pairs:
            Pw = Mk.W if Mj.uniform else Mj.Wi @ Mk.W
            Pv = Mj.Vi @ Mk.V
            pairs[pk] = (Pw + Pv, Pw - Pv)
        S, D = pairs[pk]
        G = Gam[j + 1]
        if G is None:
            A, B = 0.5 * S, 0.5 * D
        else:
            A, B = 0.5 * (S + D @ G), 0.5 * (D + S @ G)
        LU[j] = lu_factor(A, check_finite=False)
        Rb[j] = lu_solve(LU[j], B.T, trans=1, check_finite=False).T        # B A^-1
        Gam[j] = X[j][:, None] * Rb[j] * X[j][None, :]
        Gam[j + 1] = None                   # only the next layer up needs it (one 2N x 2N matrix less per layer)
    # incident polarizations: s = (-sin phi, cos phi), p = (cos th cos phi, cos th sin phi) in the 0th order
    i0 = int(np.flatnonzero((mn[:, 0] == 0) & (mn[:, 1] == 0))[0])
    kp = np.hypot(kx, ky)
    phi = np.arctan2(ky, kx) if kp > 1e-12 else 0.0
    nam = np.sqrt(stack.ambient + 0j)
    cth = np.sqrt(1 - (kp / (k0 * nam)) ** 2 + 0j)
    if pols is None:
        pols = np.zeros((2 * N, 2), complex)
        pols[i0, 0], pols[N + i0, 0] = -np.sin(phi), np.cos(phi)
        pols[i0, 1], pols[N + i0, 1] = cth * np.cos(phi), cth * np.sin(phi)
    cp = [None] * n
    cm = [None] * n
    cp[0] = pols
    for j in range(n - 1):
        a = X[j][:, None] * cp[j]
        cm[j] = Rb[j] @ a
        cp[j + 1] = lu_solve(LU[j], a, check_finite=False)
    cm[n - 1] = np.zeros_like(cp[n - 1])
    sol = Solution(stack, lam, k0, kx, ky, mn, Kx, Ky, seq, X, cp, cm, i0, phi, cth, factor)
    sol.modes = cache
    return sol


class Solution:
    def __init__(self, stack, lam, k0, kx, ky, mn, Kx, Ky, seq, X, cp, cm, i0, phi, cth, factor):
        self.stack, self.lam, self.k0, self.kx, self.ky, self.mn, self.Kx, self.Ky = stack, lam, k0, kx, ky, mn, Kx, Ky
        self.seq, self.X, self.cp, self.cm, self.i0, self.phi, self.cth, self.factor = seq, X, cp, cm, i0, phi, cth, factor
        self.N = len(Kx)
        d = [s[1] for s in seq]
        self.tops = np.concatenate([[0.0], np.cumsum(d[1:-1])])     # top z of layers 1..n-2 (index j-1)
        self.depth = float(sum(d[1:-1]))
        self.npol = cp[0].shape[1]

    # --- amplitudes -------------------------------------------------------------------------------------------
    def locate(self, z):
        """Layer index j (0 ambient, n-1 substrate) and the local coordinate t of depth z."""
        n = len(self.seq)
        if z < 0:
            return 0, z
        for j in range(1, n - 1):
            top = self.tops[j - 1]
            if z < top + self.seq[j][1] or (j == n - 2 and z <= top + self.seq[j][1]):
                return j, z - top
        return n - 1, z - self.depth

    def amplitudes(self, z, part='both'):
        """Fourier amplitudes at depth z: dict ex, ey, ez, hx, hy, hz, each (N, npol), plus the layer index.
        part: 'both', or only the layer's down-going ('down') or up-going ('up') modes (in the ambient: the incident
        and the reflected light; the substrate has no up-going light)."""
        j, t = self.locate(z)
        M, d = self.seq[j]
        k0 = self.k0
        Xd = _pexp(1j * M.q * k0 * t)[:, None]
        up = _pexp(1j * M.q * k0 * (d - t))[:, None] if j < len(self.seq) - 1 else 0
        fd = Xd * self.cp[j] if part != 'up' else 0 * self.cp[j]
        fu = up * self.cm[j] if part != 'down' else 0 * self.cm[j]
        e = M.W @ (fd + fu)
        h = M.V @ (fd - fu)
        N = self.N
        ex, ey, hx, hy = e[:N], e[N:], h[:N], h[N:]
        Kx, Ky = self.Kx[:, None], self.Ky[:, None]
        ez = -M.Ezi @ (Kx * hy - Ky * hx)
        hz = Kx * ey - Ky * ex
        return {'ex': ex, 'ey': ey, 'ez': ez, 'hx': hx, 'hy': hy, 'hz': hz, 'layer': j, 'M': M}

    def flux(self, z):
        """Period-averaged downward power flux at depth z per polarization, normalized to the incident flux."""
        a = self.amplitudes(z)
        S = np.real(np.sum(a['ex'] * np.conj(a['hy']) - a['ey'] * np.conj(a['hx']), axis=0))
        return S / self.incident_flux()

    def incident_flux(self):
        M = self.seq[0][0]
        e = self.cp[0]
        h = M.V @ e
        N = self.N
        return np.real(np.sum(e[:N] * np.conj(h[N:]) - e[N:] * np.conj(h[:N]), axis=0))

    # --- far field --------------------------------------------------------------------------------------------
    def _order_flux(self, e, h):
        N = self.N
        return np.real(e[:N] * np.conj(h[N:]) - e[N:] * np.conj(h[:N]))

    def reflected(self):
        """Reflected orders: per harmonic power fraction (N, npol) and complex amplitudes Ex, Ey."""
        M = self.seq[0][0]
        e = M.W @ self.cm[0]
        h = -(M.V @ self.cm[0])
        P = -self._order_flux(e, h) / self.incident_flux()[None, :]
        return P, e[:self.N], e[self.N:]

    def transmitted(self):
        """Power fraction into the substrate per harmonic (substrate uniform) or total (patterned)."""
        M = self.seq[-1][0]
        e = M.W @ self.cp[-1]
        h = M.V @ self.cp[-1]
        if M.uniform:
            return self._order_flux(e, h) / self.incident_flux()[None, :]
        N = self.N
        return (np.real(np.sum(e[:N] * np.conj(h[N:]) - e[N:] * np.conj(h[:N]), axis=0)) / self.incident_flux())[None, :]

    def propagating(self, eps=None):
        """Mask of harmonics that propagate in a uniform medium of permittivity eps (default ambient)."""
        e = self.stack.ambient if eps is None else eps
        return (self.Kx ** 2 + self.Ky ** 2) < np.real(e) - 1e-12

    def rs_rp(self):
        """0th-order reflection amplitudes r[out][in] in the s / p basis, as ratios of the tangential electric field
        (s: along s_hat; p: along the in-plane direction of incidence)."""
        _, ex, ey = self.reflected()
        i0, phi = self.i0, self.phi
        s_out = -np.sin(phi) * ex[i0] + np.cos(phi) * ey[i0]
        pl = (np.cos(phi) * ex[i0] + np.sin(phi) * ey[i0]) / self.cth
        return np.array([s_out, pl])

    def energy(self):
        """R, T and absorption per layer, per polarization (each normalized to the incident flux)."""
        n = len(self.seq)
        R = self.reflected()[0].sum(axis=0)
        T = self.transmitted().sum(axis=0)
        S = [self.flux(self.tops[j - 1] + 1e-9) for j in range(1, n - 1)] + [self.flux(self.depth + 1e-9)]
        A = [S[i] - S[i + 1] for i in range(len(S) - 1)]
        return {'R': R, 'T': T, 'A': np.array(A) if A else np.zeros((0, self.npol)), 'S': np.array(S)}

    # --- real-space fields ------------------------------------------------------------------------------------
    def fields_at(self, z, x, y, which=('E', 'H'), part='both'):
        """Cartesian fields at points (x, y) (arrays, same shape) of depth z. Returns dict of (P, 3, npol).
        part: 'both', 'down' or 'up' (see amplitudes)."""
        a = self.amplitudes(z, part)
        ph = np.exp(1j * self.k0 * (np.outer(np.ravel(x), self.Kx) + np.outer(np.ravel(y), self.Ky)))   # (P, N)
        out = {}
        if 'E' in which:
            E = np.stack([ph @ a['ex'], ph @ a['ey'], ph @ a['ez']], axis=1)
            M = a['M']
            if M.mat is not None and M.mat.get('nfield') is not None:
                E = self._normal_fix(E, a, ph, x, y, M)
            out['E'] = E
        if 'H' in which:
            out['H'] = np.stack([ph @ a['hx'], ph @ a['hy'], ph @ a['hz']], axis=1)
        return out

    def _normal_fix(self, E, a, ph, x, y, M):
        """Replace the in-plane normal component of E by D_n / eps(r): D_n is continuous across vertical walls, so
        its Fourier series converges where the series of E_n rings (only the normal part changes)."""
        m = M.mat
        Dx = ph @ (m['exx'] @ a['ex'] + m['exy'] @ a['ey'])
        Dy = ph @ (m['eyx'] @ a['ex'] + m['eyy'] @ a['ey'])
        nxx, nxy, nyy = m['nfield']
        ix, iy = self._pixel(x, y, nxx.shape)
        cxx, cxy, cyy = nxx[ix, iy][:, None], nxy[ix, iy][:, None], nyy[ix, iy][:, None]
        eg = M.grid[ix, iy][:, None]
        Ex, Ey = E[:, 0], E[:, 1]
        # E_t = (I - N N^T) E,  E_n = N N^T D / eps
        Etx = Ex - (cxx * Ex + cxy * Ey); Ety = Ey - (cxy * Ex + cyy * Ey)
        Enx = (cxx * Dx + cxy * Dy) / eg; Eny = (cxy * Dx + cyy * Dy) / eg
        E = E.copy()
        E[:, 0], E[:, 1] = Etx + Enx, Ety + Eny
        return E

    def _pixel(self, x, y, shape):
        A = np.array([[self.stack.a1[0], self.stack.a2[0]], [self.stack.a1[1], self.stack.a2[1]]])
        uv = np.mod(np.linalg.solve(A, np.vstack([np.ravel(x), np.ravel(y)])), 1.0)
        return (np.floor(uv[0] * shape[0]).astype(int) % shape[0]), (np.floor(uv[1] * shape[1]).astype(int) % shape[1])

    def eps_at(self, z, x, y):
        """Local permittivity at points (x, y) of depth z (pixel value of the layer raster)."""
        j, _ = self.locate(z)
        M = self.seq[j][0]
        if M.uniform:
            return np.full(np.size(x), M.eps, complex)
        ix, iy = self._pixel(x, y, M.grid.shape)
        return M.grid[ix, iy]


# --- fast reflection / transmission: S-matrices with doubling for repeated layer runs ----------------------------
#
# For spectra only R and T are needed, not the amplitudes in every layer. The stack is then a product (Redheffer
# star product) of interface and propagation S-matrices, and a run of a block of layers repeated r times costs
# about log2(r) star products instead of r times the block. S-matrix blocks: S11 down-in -> up-out (reflection
# seen from above), S12 up-in -> up-out, S21 down-in -> down-out, S22 up-in -> down-out.

def _star(A, B):
    """Redheffer star product A * B (A above B); blocks are (S11, S12, S21, S22) or ('X', x) for propagation."""
    ax, bx = isinstance(A[0], str), isinstance(B[0], str)
    if ax and bx:
        return ('X', A[1] * B[1])
    if bx:
        x = B[1]
        return (A[0], A[1] * x[None, :], x[:, None] * A[2], x[:, None] * A[3] * x[None, :])
    if ax:
        x = A[1]
        return (x[:, None] * B[0] * x[None, :], x[:, None] * B[1], B[2] * x[None, :], B[3])
    A11, A12, A21, A22 = A
    B11, B12, B21, B22 = B
    n = A11.shape[0]
    I = np.eye(n)
    L1 = lu_factor(I - B11 @ A22, check_finite=False)       # (I - B11 A22)^-1
    L2 = lu_factor(I - A22 @ B11, check_finite=False)       # (I - A22 B11)^-1
    t1 = lu_solve(L1, B11 @ A21, check_finite=False)
    t2 = lu_solve(L1, B12, check_finite=False)
    t3 = lu_solve(L2, A21, check_finite=False)
    t4 = lu_solve(L2, A22 @ B12, check_finite=False)
    return (A11 + A12 @ t1, A12 @ t2, B21 @ t3, B22 + B21 @ t4)


def _interface(Mj, Mk):
    """S-matrix of the interface from layer j (above) to layer k (below), amplitudes in the two mode bases."""
    Pw = Mk.W if Mj.uniform else Mj.Wi @ Mk.W
    Pv = Mj.Vi @ Mk.V
    n = Pw.shape[0]
    I = np.eye(n)
    Si = np.linalg.inv(Pw + Pv)
    S21 = 2 * Si
    S22 = -Si @ (Pw - Pv)
    return (Pw @ S21 - I, Pw @ (I + S22), S21, S22)


def _power(S, r):
    """S * S * ... (r times) by repeated squaring."""
    out = None
    while r:
        if r & 1:
            out = S if out is None else _star(out, S)
        r >>= 1
        if r:
            S = _star(S, S)
    return out


def _runs(seq, maxp=6, minr=3):
    """Split the inner layers (indices 1..n-2 of seq, items (Modes, d)) into runs: (start, period, repeats)."""
    n = len(seq)
    same = lambda a, b: seq[a][0] == seq[b][0] and abs(seq[a][1] - seq[b][1]) < 1e-9
    out, i = [], 1
    while i < n - 1:
        best = (1, 1)
        for p in range(1, maxp + 1):
            r = 1
            while i + (r + 1) * p <= n - 1 and all(same(i + k, i + r * p + k) for k in range(p)):
                r += 1
            if r >= minr and p * r > best[0] * best[1]:
                best = (p, r)
        out.append((i, best[0], best[1]))
        i += best[0] * best[1]
    return out


def doubling_gain(stack):
    """Layers saved by doubling (repeated layers minus the star products they cost). The fast path pays off when
    this is large; for short stacks the plain recursion is quicker."""
    seq = [(None, 0.0)] + [(L['key'], float(L['d'])) for L in stack.layers] + [(None, 0.0)]
    return sum(p * r - p * (1 + int(np.log2(r - 1)) * 2) for (i, p, r) in _runs(seq) if r > 2)


def fast_rt(stack, lam, kx, ky, mn, factor='nv', modes=None):
    """R and T (per polarization, fractions of the incident power) and the 0th-order reflectance, without the
    amplitudes inside the stack. Same physics and truncation as solve(); runs of repeated layers are doubled."""
    k0 = 2 * np.pi / lam
    Kx, Ky = kvectors(stack.a1, stack.a2, mn, kx, ky, k0)
    N = len(Kx)
    cache = dict(modes or {})

    def modes_of(key):
        if key not in cache:
            cache[key] = layer_modes(stack, key, Kx, Ky, mn, factor)
        return cache[key]

    amb = uniform_modes(stack.ambient, Kx, Ky)
    seq = [(amb, 0.0)] + [(modes_of(L['key']), float(L['d'])) for L in stack.layers] + [(modes_of(stack.substrate), 0.0)]
    n = len(seq)
    icache = {}

    def iface(a, b):
        k = (id(seq[a][0]), id(seq[b][0]))
        if k not in icache:
            icache[k] = _interface(seq[a][0], seq[b][0])
        return icache[k]

    prop = lambda j: ('X', np.exp(1j * seq[j][0].q * k0 * seq[j][1]))
    S = iface(0, 1) if n > 2 else iface(0, n - 1)
    for (i, p, r) in _runs(seq):
        # one block: its layers and the interfaces between them; the block's last interface leads to the next
        # repetition (its first layer) for all but the last repetition, which leads to the layer after the run
        blk = None
        for k in range(p):
            j = i + k
            nxt = i if k == p - 1 else j + 1
            e = _star(prop(j), iface(j, nxt))
            blk = e if blk is None else _star(blk, e)
        last = None
        for k in range(p):
            j = i + (r - 1) * p + k
            e = _star(prop(j), iface(j, j + 1))
            last = e if last is None else _star(last, e)
        S = _star(S, _power(blk, r - 1)) if r > 1 else S
        S = _star(S, last)
    i0 = int(np.flatnonzero((mn[:, 0] == 0) & (mn[:, 1] == 0))[0])
    kp = np.hypot(kx, ky)
    phi = np.arctan2(ky, kx) if kp > 1e-12 else 0.0
    nam = np.sqrt(stack.ambient + 0j)
    cth = np.sqrt(1 - (kp / (k0 * nam)) ** 2 + 0j)
    pols = np.zeros((2 * N, 2), complex)
    pols[i0, 0], pols[N + i0, 0] = -np.sin(phi), np.cos(phi)
    pols[i0, 1], pols[N + i0, 1] = cth * np.cos(phi), cth * np.sin(phi)
    flux = lambda e, h: np.real(e[:N] * np.conj(h[N:]) - e[N:] * np.conj(h[:N]))
    inc = flux(pols, amb.V @ pols).sum(axis=0)
    up = S[0] @ pols
    Rk = -flux(amb.W @ up, -(amb.V @ up)) / inc[None, :]
    Ms = seq[-1][0]
    down = S[2] @ pols
    Tk = flux(Ms.W @ down, Ms.V @ down) / inc[None, :]
    return {'R': Rk.sum(axis=0), 'T': Tk.sum(axis=0), 'R0': Rk[i0], 'runs': [(i, p, r) for (i, p, r) in _runs(seq) if r > 1]}
