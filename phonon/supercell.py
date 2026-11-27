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
    return mats, gA.ids, lut[gB.ids]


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


def super_maps(mA, mB, N, g, spot, offset=(0.0, 0.0)):
    """Supercell optical maps from unit-cell maps mA (reference) and mB (centre cell, None = reference everywhere).
    g: unit grid (h, shape). spot: 1/e^2 diameter in nm (None or 0 = uniform). offset: spot centre relative to the
    centre cell's centre (nm). Returns (pump, probe) dicts as fdtd.Sim expects (q, Wpe, Wif, qsum, ... and the display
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
    dV, A = g.hx * g.hy * g.hz, NX * NY * g.hx * g.hy
    jm = NY // 2
    aW = np.abs(Wpe)
    pump = dict(mode='3d', nx=NX, ny=NY, nz=nz, q=q, qsum=float(q.sum() * dV / A), R=pA['R'], A=pA['A'],
                qsec=q[:, jm, :].copy(), qprof=q.mean(axis=(1, 2)), qmax=float(q.max()),
                Wpe=Wpe, Wif=Wif, ssec=aW[:, jm, :].copy(), sprof=aW.sum(axis=(1, 2)), smax=float(aW.max()),
                Ip=Ip, Iq=Iq)
    return pump, pump if sA is pA else dict(pump, R=sA['R'])


class Tiled:
    """A unit-cell simulation seen as its N x N tiling (the reference supercell under uniform illumination IS the
    unit cell repeated, exactly): the fields the frame stores, the column record and the scattered-wave difference
    read, tiled on demand. The column signal is divided by N^2 (each copy carries 1 / N^2 of the measured dR/R)."""

    def __init__(self, sim, N):
        self.sim, self.N = sim, N
        self.nx, self.ny, self.nz = sim.nx * N, sim.ny * N, sim.nz
        self.dx, self.dy, self.dz, self.k_surf = sim.dx, sim.dy, sim.dz, sim.k_surf

    def _t(self, a):
        return np.tile(a, (1, self.N, self.N)) if a.ndim == 3 else np.tile(a, (self.N, self.N))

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
    diff = np.where(np.any(a != b, axis=(1, 2)))[0]
    if not len(diff):
        return gA, gB, None
    kc = min(nz, int(diff[-1]) + 1 + int(round(margin_nm / gA.hz)))
    if kc >= nz:
        return gA, gB, None
    mk = lambda g: Grid(g.ids[:kc].copy(), g.mats, g.hx, g.hy, g.hz, name=g.name, info=dict(g.info or {}))
    return mk(gA), mk(gB), kc * gA.hz


def grids(gA, gB, N):
    """Reference supercell (all reference cells) and defect supercell (centre cell from gB), on one material list."""
    mats, a, b = merge_mats(gA, gB)
    ref = Grid(tile(a, N), mats, gA.hx, gA.hy, gA.hz, name=f'{N}x{N} ref', info=dict(gA.info or {}))
    dfc = Grid(tile(a, N, b), mats, gA.hx, gA.hy, gA.hz, name=f'{N}x{N} centre defect', info=dict(gA.info or {}))
    return ref, dfc
