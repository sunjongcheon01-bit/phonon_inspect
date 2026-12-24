"""Electronic source within one layer, one clock for compared runs, line cells one voxel wide (fixed 2026-12-24).
  python tests/test_source_clock.py
1. carriers / hot electrons do not cross an insulator: every layer keeps the energy it absorbed
2. the 1D source is the row mean of the 3D source, also where a layer's area changes with depth
3. a pair job records normal and defect at the same instants, also when the defect brings a faster material
4. the absorbing layer follows the time step
5. a line cell one voxel wide gives the same reflectance as the same lines drawn several voxels wide
"""
import base64
import os
import queue
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
from phonon import fdtd as F  # noqa: E402
from phonon import jobs as J  # noqa: E402
from phonon import optics_rcwa as O  # noqa: E402
from phonon.optics_local import summarize  # noqa: E402
from phonon.structure import Grid, depth_runs  # noqa: E402


def stack(layers, h=2.5):
    mats, rows = [], []
    for m, t in layers:
        if m not in mats:
            mats.append(m)
        rows += [mats.index(m) + 1] * int(round(t / h))
    return Grid(np.array(rows, np.uint8).reshape(-1, 1, 1), mats, h, h, h)


def layers_keep_energy():
    for name, ly in (('SOI', [('si', 50), ('ox', 100), ('si', 100)]), ('OP', [('ox', 30), ('poly', 30)] * 6 + [('si', 100)]),
                     ('W / ox', [('w', 20), ('ox', 20), ('w', 20), ('ox', 60), ('si', 100)])):
        g = stack(ly)
        F.ELECTRONIC = True
        s = F.Sim(g, wl=400, optics='rcwa', nharm=1, effective_1d=True, fluence=1.0)
        P, hv, Fq = F._props(g, 400), 1239.84193 / 400, 1e10
        s0, qm, worst = s.szz[:, 0, 0].astype(float), s.optmaps[0]['qm'], 0.0
        for m, a, b, _ in depth_runs(s.ids):
            c = -P['gamma'][m] / P['cv'][m] * F.Sim._fth(P, 400)[m] + (P['deh'][m] / hv if hv > P['eg'][m] else 0.0)
            want = qm[a:b, m].sum() * Fq * c
            worst = max(worst, abs(s0[a:b].sum() - want) / max(abs(want), 1e-9 * np.abs(s0).sum()))
        print(f'1. {name}: source of each layer vs its own absorbed energy, worst {worst:.1e}')
        assert worst < 1e-3


def one_d_is_row_mean():
    n = 20
    a = np.full((60, n, n), 2, np.uint8)
    a[40:] = 3
    b = a.copy()
    a[4:16, :, :9] = 1; a[16:28, :, 11:] = 1                     # blocks sideways apart
    b[4:14] = 1; b[14:40, 7:13, 7:13] = 1                        # plate on a thin plug
    for name, ids, mats in (('staggered poly', a, ['poly', 'ox', 'si']), ('poly plate + plug', b, ['poly', 'ox', 'si']),
                            ('W plate + plug', b, ['w', 'ox', 'si'])):
        g = Grid(ids, mats, 5.0, 5.0, 5.0)
        F.ELECTRONIC = True
        s3 = F.Sim(g, wl=400, optics='rcwa', nharm=37, fluence=1.0)
        want = s3.szz.astype(float).mean(axis=(1, 2))
        direct = O.optical_maps(s3.ids, s3.k_surf, mats, 5.0, 5.0, 5.0, 400.0, 37, verbose=False, mode='1d')
        for how, m in (('from 3D maps', summarize(s3.optmaps[0], s3.ids, 3)), ('1D optics', direct)):
            s1 = F.Sim(g, wl=400, optics='rcwa', effective_1d=True, optmaps=(m, m), fluence=1.0)
            d = np.abs(s1.szz[:, 0, 0] - want).max() / np.abs(want).max()
            print(f'2. {name}, {how}: 1D source vs 3D row mean {d:.1e}')
            assert d < 1e-4


def vox(g):
    nz, ny, nx = g.ids.shape
    return dict(nx=nx, ny=ny, nz=nz, hx=g.hx, hy=g.hy, hz=g.hz, mats=g.mats, W=nx * g.hx, D=ny * g.hy, name='t',
                ids=base64.b64encode(g.ids.tobytes()).decode())


def pair_one_clock():
    ref = stack([('ox', 100), ('w', 50), ('ox', 100), ('si', 100)])
    same = stack([('ox', 100), ('w', 50), ('ox', 100), ('si', 100)])
    same.mats = same.mats + ['sin']                              # the same structure; only the material list is longer
    q = queue.Queue()
    J.worker_pair(dict(vox=vox(ref), vox2=vox(same), settings=dict(pump=400, tEnd=300, nharm=1, dims='1d', fluence=1)), q)
    out = None
    while not q.empty():
        m = q.get()
        out = m[1] if m[0] == 'done' else out
    f = lambda s: np.frombuffer(base64.b64decode(s), np.float32)
    A, B = out['r1A'], out['r1B']
    assert A['nt'] == B['nt'] and np.array_equal(f(A['t']), f(B['t']))
    d = np.abs(f(A['dRac']) - f(B['dRac'])).max() / np.abs(f(A['dRac'])).max()
    print(f'3. pair, same structure with SiN on the list: false defect signal {100 * d:.4f} % (was > 100 %)')
    assert d < 1e-5


def sponge_follows():
    s = F.Sim(stack([('w', 50), ('si', 100)]), wl=400, optics='rcwa', nharm=1, effective_1d=True, fluence=1.0)
    d0, dt = s.damp.astype(float).copy(), s.dt
    s.set_dt(dt / 2)
    e = np.abs(s.damp.astype(float) ** 2 - d0).max()
    print(f'4. half the time step, twice: damping differs by {e:.1e}')
    assert e < 1e-6 and np.allclose(s.damp1, s.damp[:, 0, 0])


def thin_line_cell():
    mats = ['w', 'ox', 'si']

    def R(nx, ny, hx, hy, nh):
        p = np.full((ny, nx), 2, np.uint8)
        if nx > ny:
            p[:, :nx // 2] = 1
        else:
            p[:ny // 2] = 1
        ids = np.concatenate([np.zeros((3, ny, nx), np.uint8), np.repeat(p[None], 20, 0), np.full((20, ny, nx), 3, np.uint8)])
        return O.optical_maps(ids, 3, mats, hx, hy, 5.0, 400.0, nh, verbose=False, mode='1d')
    a, b, c = R(40, 1, 2.5, 100.0, 121), R(1, 40, 100.0, 2.5, 121), R(40, 40, 2.5, 2.5, 121)
    print(f'5. W lines, pitch 100 nm: R {a["R"]:.4f} (one voxel along y), {b["R"]:.4f} (along x), {c["R"]:.4f} (40 x 40 voxels)')
    assert abs(a['R'] - b['R']) < 1e-6 and abs(a['R'] - c['R']) < 2e-3 and abs(a['qsum'] - c['qsum']) < 3e-3


if __name__ == '__main__':
    layers_keep_energy()
    one_d_is_row_mean()
    pair_one_clock()
    sponge_follows()
    thin_line_cell()
    print('all passed')
