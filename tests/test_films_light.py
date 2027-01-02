"""The light in films whose thickness is no whole number of depth voxels, against the exact reflectance; a contact through such films against fine voxels.

  python tests/test_films_light.py
Until 2027-01-02 the light took the material at each voxel's middle: 38 nm of poly-Si on 60 nm of oxide reflected 33 % at 400 nm with dz 5 nm, 9 % with 2.5 nm; it is 13 %.
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
from phonon import fdtd as F  # noqa: E402
from phonon import optics_rcwa as O  # noqa: E402
from phonon.optics_local import local_maps, local_R_map, summarize  # noqa: E402
from phonon.structure import Grid  # noqa: E402

WL = 400.0


def exact(films, sub):
    n = lambda m: (lambda q: complex(q.real, abs(q.imag)))(np.sqrt(complex(O.eps_of(m, WL))))
    T = np.eye(2, dtype=complex)
    for m, d in films:
        q = n(m)
        p = 2 * np.pi * q * d / WL
        T = T @ np.array([[np.cos(p), -1j * np.sin(p) / q], [-1j * q * np.sin(p), np.cos(p)]])
    b, c = T @ np.array([1, n(sub)])
    return abs((b - c) / (b + c)) ** 2


def grid(films, sub, dz, n=1, dx=5.0, r=0.0, depth=300):
    """Films from the top on sub, as web/mix.js shares the voxels; r: radius of a W contact through all of them (whole voxels sideways)."""
    mats = list(dict.fromkeys([m for m, _ in films] + [sub] + (['w'] if r else [])))
    e, names, nz = np.cumsum([0] + [d for _, d in films] + [1e4]), [m for m, _ in films] + [sub], round(depth / dz)
    x = (np.arange(n) + 0.5) * dx - n * dx / 2
    hole = (x[:, None] ** 2 + x ** 2 < r * r)
    parts, ids, mix, known = [*np.eye(len(mats) + 2)[: len(mats) + 1, 1:]], np.zeros((nz, n, n), np.uint8), np.zeros((nz, n, n), np.uint16), {}

    def code(share):
        q = tuple(np.round(share * 16) / 16)
        if max(q) == 1:
            return q.index(1) + 1
        if q not in known:
            known[q] = len(parts)
            parts.append(np.array([*q, 1.0]))
        return known[q]
    for k in range(nz):
        out, sh = np.zeros(len(mats)), np.zeros(len(mats))
        for m, a, b in zip(names, e[:-1], e[1:]):
            v = max(0.0, min(b, (k + 1) * dz) - max(a, k * dz)) / dz
            out[mats.index(m)] += v
            sh[mats.index('w' if r and a < e[-2] else m)] += v
        mid = names[int(np.searchsorted(e, (k + 0.5) * dz, 'right')) - 1]
        ids[k] = np.where(hole & ((k + 0.5) * dz < e[-2]), mats.index('w') + 1 if r else 0, mats.index(mid) + 1)
        mix[k] = np.where(hole, code(sh), code(out))
    return Grid(ids, mats, dx, dx, dz, mix=mix, parts=np.array(parts))


def maps(g, mode='3d', nharm=1, cut=True):
    ids, top = F.pad_ids(g)
    c = F.cut_rows(g, ids, top) if cut else None
    return O.optical_maps(ids, top, g.mats, g.hx, g.hy, g.hz, WL, nharm, verbose=False, mode=mode, cut=c), ids, top, c


def films():
    for fs in ([('poly', 38), ('ox', 60)], [('poly', 36), ('ox', 60)], [('poly', 13), ('ox', 17)] * 6, [('ox', 22), ('w', 33), ('sin', 14)], [('tin', 3), ('ox', 50)], [('ox', 21), ('tin', 3), ('ox', 50)]):
        R, out = exact(fs, 'si'), []
        for dz in (5, 2.5, 1.25):
            g = grid(fs, 'si', dz)
            a, ids, top, c = maps(g)
            b = maps(g, '1d')[0]
            s = summarize(a, ids, len(g.mats))
            l = local_maps(ids, top, g.mats, g.hx, g.hy, g.hz, WL, verbose=False, cut=c)
            for k in ('qm', 'Spe', 'Sif'):                      # row sums made directly and from the maps
                assert np.abs(b[k] - s[k]).max() < 1e-5 * np.abs(b[k]).max()
            assert abs(l['R'] - a['R']) < 1e-9 and np.allclose(l['q'], a['q']) and np.allclose(l['Wif'], a['Wif'])
            assert abs(local_R_map(ids, top, g.mats, g.hx, g.hy, g.hz, WL, cut=c)[0, 0] - a['R']) < 1e-6
            out.append((a['R'], maps(g, cut=False)[0]['R']))
        print(' / '.join(f'{m} {d}' for m, d in fs[:3]), f': exact R {R:.3f}; dz 5, 2.5, 1.25 nm', ', '.join(f'{v:.3f}' for v, _ in out), '; whole voxels', ', '.join(f'{v:.3f}' for _, v in out))
        assert abs(out[0][0] - R) < 0.013 and abs(out[2][0] - R) < 0.004


def contact():
    fs, sums = [('ox', 38.), ('sin', 21.), ('ox', 77.), ('sin', 33.), ('ox', 83.)], {}
    for dz in (1.0, 5, 2.5):
        g = grid(fs, 'si', dz, n=32, r=40)
        for cut in (True, False):
            m = maps(g, nharm=81, cut=cut)[0]
            n = round(5 / dz)
            sums[dz, cut] = np.add.reduceat(m['qprof'], np.arange(3, 3 + 60 * n, n)) * dz, m['Wpe'].sum() * dz, m['Wif'].sum(), m['R']
    a = sums[1.0, True]
    err = lambda v: [100 * np.abs(v[0] - a[0]).sum() / a[0].sum(), *(100 * abs(v[i] - a[i]) / abs(a[i]) for i in (1, 2, 3))]
    for (dz, cut), v in sums.items():
        if dz > 1:
            print(f'contact through films, dz {dz} nm, {"films cut" if cut else "whole voxels"}: absorbed / strain / moving faces / R differ from dz 1 nm by', ' / '.join(f'{x:.1f}' for x in err(v)), '%')
    assert max(err(sums[5, True])) < 3 and max(err(sums[2.5, True])) < 1


def whole():
    """Films that fit the voxels: the same numbers as without shared voxels."""
    g = grid([('ox', 40.), ('sin', 20.)], 'si', 5, n=16, r=20)
    assert maps(g)[3] is None
    a, b = maps(g, nharm=25)[0], maps(g, nharm=25, cut=False)[0]
    assert all(np.array_equal(a[k], b[k]) for k in ('q', 'Wpe', 'Wif', 'Wsx', 'R'))


if __name__ == '__main__':
    for f in (films, contact, whole):
        f()
