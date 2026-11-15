"""How coarse may the LATERAL voxel be for wide (um pitch) cells? 3D runs of one structure at dx = 20 / 40 / 80 nm
with dz fixed (5 nm), local thin-film optics, uniform illumination and a 1 um spot centred on the W plug.
Structure: 1 um SiO2 on Si with a W-filled hole of diameter pitch / 2 (pitch 1.6 um).

  python tests/test_lateral_dx.py
Prints the difference of dR/R(t) (acoustic part) from the finest run, as a fraction of its peak, before and after the
first oxide/Si echo.
"""
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
from phonon import fdtd as F  # noqa: E402
from phonon import supercell as S  # noqa: E402
from phonon.jobs import highpass  # noqa: E402
from test_optics_local import grid  # noqa: E402

T_END = 450.0


def run(g, spot):
    if spot:
        maps = S.super_maps(S.unit_maps(g, 400, 400, 1, local=True), None, 1, g, spot)
        s = F.Sim(g, optics='rcwa', optmaps=maps, fluence=1.0)
    else:
        s = F.Sim(g, optics='rcwa', fluence=1.0, optlocal=True)
    t0 = time.time()
    r = s.run(T_END, progress=False)
    t = np.asarray(r['t'])
    return t, highpass(t, np.asarray(r['dR'])), time.time() - t0, s.nx * s.ny * s.nz


def main():
    for spot in (0, 1000):
        res = {dx: run(grid(1600, dx, t_si=300), spot) for dx in (20, 40, 80)}
        t, ref = res[20][0], res[20][1]
        pk = np.abs(ref).max()
        for dx in (40, 80):
            tb, b, w, n = res[dx]
            bi = np.interp(t, tb, b)
            early, late = t < 300, t >= 300
            print(f'spot {spot or "uniform"}: dx {dx} vs 20 nm: dR diff {np.abs(bi - ref)[early].max() / pk:.3f} (<300 ps), '
                  f'{np.abs(bi - ref)[late].max() / pk:.3f} (300-{T_END:.0f} ps) of peak | {n / 1e6:.2f} M cells, {w:.0f} s '
                  f'(dx 20: {res[20][3] / 1e6:.2f} M, {res[20][2]:.0f} s)')


if __name__ == '__main__':
    main()
