"""Single-contact defect: an N x N supercell of the unit cell with only the centre cell defective, under a Gaussian
pump / probe spot.

Optics are NOT re-solved on the supercell (that would need ~N^2 more RCWA orders). The unit-cell 3D optical maps of the
reference and of the defect structure are tiled instead (the defect's maps in the centre tile), which neglects the
optical coupling between the defect and its neighbours (fine when the optical change of the defect is local, e.g. a
buried defect below the absorption depth). Then the spot:
  pump  q(x,y,z)   -> q * Ip(x,y),             Ip = exp(-2 r^2 / w^2), w = d/2 (d: 1/e^2 diameter); the fluence is
                                                the spot-centre (peak) fluence
  probe W(x,y,z)   -> W / N^2 * Iq / <Iq>,      the probe's own Gaussian, normalised over the supercell, so that a
                                                uniform structure gives the same dR/R as the unit cell
(local approximation: valid when the spot is much wider than the wavelength). x, y are periodic: the supercell repeats,
so the spot and the defect repeat every L = N * pitch. For a truly single defect L must exceed the spot plus the
lateral spread of the defect's echo; otherwise the result is "one defect in every N x N cells".
"""
import numpy as np

from . import fdtd as F
from . import mix as MX
from .structure import Grid

N_AIR, SUB_EXTRA = 3, 300.0          # as fdtd.Sim's defaults (the maps must be on the same padded grid)


def padded(g):
    return F.pad_ids(g, N_AIR, SUB_EXTRA)[0]


def unit_maps(g, pump_wl, probe_wl, nharm, progress=None, local=False):
    ids, n_air = F.pad_ids(g, N_AIR, SUB_EXTRA)
    return F.rcwa_maps(ids, n_air, g, pump_wl, probe_wl, nharm, progress, mode='3d', local=local)


def merge_mats(gA, gB):
    """Both grids on one material list (the defect may bring a material the reference does not have)."""
    mats = list(gA.mats)
    lut = np.zeros(len(gB.mats) + 1, np.uint8)
    for i, m in enumerate(gB.mats):
        if m not in mats:
            mats.append(m)
        lut[i + 1] = mats.index(m) + 1
    return mats, gA.ids, lut[gB.ids], MX.common(gA, gB, mats, lut)


def tile(a, N, centre=None):
    """(nz, ny, nx) -> (nz, N ny, N nx), the centre cell replaced by `centre`."""
    t = np.tile(a, (1, N, N))
    if centre is not None:
        c, ny, nx = N // 2, a.shape[1], a.shape[2]
        t[:, c * ny:(c + 1) * ny, c * nx:(c + 1) * nx] = centre
    return t


def gauss(ny, nx, hy, hx, d, cy, cx):
    """exp(-2 r^2 / w^2), w = d / 2, around (cx, cy) nm, with the periodic (nearest image) distance."""
    Ly, Lx = ny * hy, nx * hx
    x = (np.arange(nx) + 0.5) * hx - cx
    y = (np.arange(ny) + 0.5) * hy - cy
    x -= Lx * np.round(x / Lx)
    y -= Ly * np.round(y / Ly)
    w = d / 2.0
    return np.exp(-2 * (y[:, None] ** 2 + x[None, :] ** 2) / w ** 2)


def _or0(m, k):
    return m[k] if m.get(k) is not None else np.zeros(m['Wpe'].shape, np.float32)


def super_maps(mA, mB, N, g, spot, offset=(0.0, 0.0)):
    """Supercell optical maps from unit-cell maps mA (reference) and mB (centre cell, None = reference everywhere).
    g: unit grid (h, shape). spot: 1/e^2 diameter in nm (None or 0 = uniform). offset: spot centre relative to the
    centre cell's centre (nm). Returns (pump, probe) dicts as fdtd.Sim expects (q, Wpe, Wif, Wsx, Wsy, qsum, ... and the display
    sections / profiles)."""
    pA, sA = mA
    pB, sB = mB if mB is not None else (None, None)
    nz, ny, nx = pA['q'].shape
    NY, NX = N * ny, N * nx
    c = N // 2
    cx, cy = (c + 0.5) * nx * g.hx + offset[0], (c + 0.5) * ny * g.hy + offset[1]
    Ip = gauss(NY, NX, g.hy, g.hx, spot, cy, cx) if spot else np.ones((NY, NX))
    Iq = Ip / Ip.mean()
    q = tile(pA['q'], N, None if pB is None else pB['q']) * Ip[None]
    Wpe = tile(sA['Wpe'], N, None if sB is None else sB['Wpe']) * (Iq / N ** 2)[None]
    Wif = tile(sA['Wif'], N, None if sB is None else sB['Wif']) * (Iq / N ** 2)[None]
    # side-wall faces lie between two columns: the spot's weight there is the mean of the two
    Ws = {k: None if sA.get(k) is None and (sB is None or sB.get(k) is None) else
          tile(_or0(sA, k), N, None if sB is None else _or0(sB, k)) * (0.5 * (Iq + np.roll(Iq, -1, axis=ax)) / N ** 2)[None].astype(np.float32)
          for k, ax in (('Wsx', 1), ('Wsy', 0))}
    dV, A = g.hx * g.hy * g.hz, NX * NY * g.hx * g.hy
    jm = NY // 2
    aW = np.abs(Wpe)
    pump = dict(mode='3d', nx=NX, ny=NY, nz=nz, q=q, qsum=float(q.sum() * dV / A), R=pA['R'], A=pA['A'],
                qsec=q[:, jm, :].copy(), qprof=q.mean(axis=(1, 2)), qmax=float(q.max()),
                Wpe=Wpe, Wif=Wif, **Ws, ssec=aW[:, jm, :].copy(), sprof=aW.sum(axis=(1, 2)), smax=float(aW.max()),
                Ip=Ip, Iq=Iq, lam=sA.get('lam'), mats=sA.get('mats'), sshare=sA.get('sshare'), buried=pA.get('buried'))   # (detection share: unit cell)
    return pump, pump if sA is pA else dict(pump, R=sA['R'])


class Tiled:
    """A unit-cell simulation seen as its N x N tiling (the reference supercell under uniform illumination IS the
    unit cell repeated, exactly): the fields the frame stores, the column record and the scattered-wave difference
    read, tiled on demand. The column signal is divided by N^2 (each copy carries 1 / N^2 of the measured dR/R)."""

    def __init__(self, sim, N):
        self.sim, self.N = sim, N
        self.nx, self.ny, self.nz = sim.nx * N, sim.ny * N, sim.nz
        self.dx, self.dy, self.dz, self.k_surf, self.k_top = sim.dx, sim.dy, sim.dz, sim.k_surf, sim.k_top

    def _t(self, a):
        return np.tile(a, (1, self.N, self.N)) if a.ndim == 3 else np.tile(a, (self.N, self.N))

    def index_maps(self):
        """Unit-cell column of every supercell row / column (y, x)."""
        return np.arange(self.ny) % self.sim.ny, np.arange(self.nx) % self.sim.nx

    @property
    def uz(self):
        return self._t(self.sim.uz)

    def strain(self):
        return self._t(self.sim.strain())

    def split_strain(self):
        return tuple(self._t(a) for a in self.sim.split_strain())

    def column_signal(self):
        c = self.sim.column_signal()
        return None if c is None else self._t(c) / (self.N * self.N)


def cut_depth(gA, gB, margin_nm=300.0):
    """Both grids down to `margin_nm` below the deepest row where they differ (the defect); deeper layers only add
    echoes from below the defect. The FDTD pads the cut with the last row's material and an absorbing layer, so
    nothing reflects from the cut. Returns (gA, gB, cut depth in nm or None when nothing was cut)."""
    nz = min(gA.ids.shape[0], gB.ids.shape[0])
    a, b = gA.ids[:nz], gB.ids[:nz]
    if a.shape != b.shape:
        return gA, gB, None
    ma, mb, _ = merge_mats(gA, gB)[3]
    d = a != b if ma is None else (a != b) | (ma[:nz] != mb[:nz])
    diff = np.where(np.any(d, axis=(1, 2)))[0]
    if not len(diff):
        return gA, gB, None
    kc = min(nz, int(diff[-1]) + 1 + int(round(margin_nm / gA.hz)))
    if kc >= nz:
        return gA, gB, None
    mk = lambda g: Grid(g.ids[:kc].copy(), g.mats, g.hx, g.hy, g.hz, name=g.name, info=dict(g.info or {}),
                        mix=None if g.mix is None else g.mix[:kc].copy(), parts=g.parts)
    return mk(gA), mk(gB), kc * gA.hz


def grids(gA, gB, N):
    """Reference supercell (all reference cells) and defect supercell (centre cell from gB), on one material list."""
    mats, a, b, (ma, mb, parts) = merge_mats(gA, gB)
    t = lambda c=None: None if ma is None else tile(ma, N, c)
    ref = Grid(tile(a, N), mats, gA.hx, gA.hy, gA.hz, name=f'{N}x{N} ref', info=dict(gA.info or {}), mix=t(), parts=parts)
    dfc = Grid(tile(a, N, b), mats, gA.hx, gA.hy, gA.hz, name=f'{N}x{N} centre defect', info=dict(gA.info or {}), mix=t(mb), parts=parts)
    return ref, dfc


# ---- mirror symmetry: a symmetric supercell computed on a quarter (or half) ------------------------------------------
# Mirror planes through the defect (centre cell) centre and, by periodicity, half a supercell away; they lie on voxel
# faces when the unit cell has an even number of voxels in that direction. A direction qualifies when the voxel grids
# of the normal and the defective supercell AND the optical maps (pump q, probe Wpe / Wif) are mirror-symmetric about
# that plane; then fdtd runs on [X0, X0 + NX/2) with mirror boundaries (kernels mx / my) and the results are unfolded.
def _mirror_ok(a, ax, X0, rtol=1e-4):
    """a (..., NY, NX) symmetric about the face between X0 - 1 and X0 along axis ax (periodic)."""
    r = np.roll(a, -X0, axis=ax)
    m = np.flip(r, axis=ax)
    if a.dtype.kind in 'iu':
        return bool(np.array_equal(r, m))
    scale = float(np.abs(a).max()) or 1.0
    return bool(np.abs(r - m).max() <= rtol * scale)


def _mirror_odd_faces(W, ax, X0, rtol=1e-4):
    """W on the faces n|n+1 along ax odd about the face between X0 - 1 and X0 (face X0 + n <-> face X0 - 2 - n)."""
    r = np.roll(W, -X0, axis=ax)
    return bool(np.abs(r + np.roll(np.flip(r, axis=ax), -1, axis=ax)).max() <= rtol * (float(np.abs(W).max()) or 1.0))


def mirror_axes(g, sgA, sgB, maps, N):
    """Which of x, y can be halved: (mx, my) and the start indices (X0, Y0) of the kept part. g: the unit grid."""
    c = N // 2
    nx, ny = g.ids.shape[2], g.ids.shape[1]
    NX, NY = N * nx, N * ny
    X0, Y0 = c * nx + nx // 2, c * ny + ny // 2
    pump, probe = maps
    def ok(ax, X0, n):
        if n % 2 or N * n < 4:
            return False
        arrs = [*(g.mix for g in (sgA, sgB) if g.mix is not None), sgA.ids, sgB.ids, pump['q'], np.real(probe['Wpe']), np.imag(probe['Wpe']), np.real(probe['Wif']), np.imag(probe['Wif'])]
        if not all(_mirror_ok(np.asarray(x), ax, X0) for x in arrs):
            return False
        for k, a in (('Wsx', 2), ('Wsy', 1)):                 # on faces, and odd across the plane they move through
            W = probe.get(k)
            if W is not None and not (_mirror_ok(W, ax, X0) if a != ax else _mirror_odd_faces(W, ax, X0)):
                return False
        return True
    return (ok(2, X0, nx), ok(1, Y0, ny)), (X0, Y0), (NX, NY)


def crop(a, mx, my, X0, Y0, NX, NY):
    """The kept part of a (..., NY, NX) array: [Y0, Y0 + NY/2) x [X0, X0 + NX/2) (rolled, periodic)."""
    if mx:
        a = np.roll(a, -X0, axis=-1)[..., : NX // 2]
    if my:
        a = np.roll(a, -Y0, axis=-2)[..., : NY // 2, :]
    return np.ascontiguousarray(a)


def unfold(a, mx, my, X0, Y0):
    """Inverse of crop for a field that is even about the planes: mirror the kept part back to the full supercell."""
    if mx:
        a = np.roll(np.concatenate([a, np.flip(a, axis=-1)], axis=-1), X0, axis=-1)
    if my:
        a = np.roll(np.concatenate([a, np.flip(a, axis=-2)], axis=-2), Y0, axis=-2)
    return a


def crop_maps(maps, mx, my, X0, Y0, NX, NY):
    """Supercell optical maps (pump, probe) cut to the kept part (the 3D arrays the FDTD reads; the display sections
    and summaries stay those of the full supercell)."""
    def one(m):
        d = dict(m)
        for k in ('q', 'Wpe', 'Wif', 'Wsx', 'Wsy', 'Ip', 'Iq'):
            if isinstance(d.get(k), np.ndarray):
                d[k] = crop(d[k], mx, my, X0, Y0, NX, NY)
        d['nx'], d['ny'] = (NX // 2 if mx else NX), (NY // 2 if my else NY)
        return d
    p = one(maps[0])
    return p, (p if maps[1] is maps[0] else one(maps[1]))


class Mirrored:
    """A quarter / half supercell simulation seen as the full supercell (fields mirrored back; the column signal per
    position is the same, so it is unfolded as is)."""

    def __init__(self, sim, mx, my, X0, Y0):
        self.sim, self.m = sim, (mx, my, X0, Y0)
        self.nx = sim.nx * (2 if mx else 1)
        self.ny = sim.ny * (2 if my else 1)
        self.nz = sim.nz
        self.dx, self.dy, self.dz, self.k_surf, self.k_top = sim.dx, sim.dy, sim.dz, sim.k_surf, sim.k_top

    def _u(self, a):
        return unfold(a, *self.m)

    def index_maps(self):
        """Kept-part column of every full-supercell row / column (y, x), as unfold places them."""
        mx, my, X0, Y0 = self.m
        ix = unfold(np.arange(self.sim.nx)[None, :], mx, False, X0, 0)[0]
        iy = unfold(np.arange(self.sim.ny)[:, None], False, my, 0, Y0)[:, 0]
        return iy, ix

    @property
    def uz(self):
        return self._u(self.sim.uz)

    def strain(self):
        return self._u(self.sim.strain())

    def split_strain(self):
        return tuple(self._u(a) for a in self.sim.split_strain())

    def column_signal(self):
        c = self.sim.column_signal()
        return None if c is None else self._u(c)
