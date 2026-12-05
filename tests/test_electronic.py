"""Electronic (deformation-potential) generation in Si-type layers (fdtd.ELECTRONIC, materials.ELEC): the initial
stress with carriers vs the purely thermal source, for bulk Si at 400 / 800 nm and the OP stack (poly-Si on top).
  python tests/test_electronic.py
Checks: in Si the electronic stress has the opposite sign of the thermal stress and is larger at 400 nm
(Deh / h nu = 0.45 vs gamma (1 - Eg / h nu) / rho c = 0.30 per J/m^3); the 1D and 3D sources agree for a
laterally uniform film; the measured signal changes accordingly.
"""
import json
import os
import sys

import numpy as np

ROOT = os.path.join(os.path.dirname(__file__), '..')
sys.path.insert(0, ROOT)
from phonon import fdtd as F  # noqa: E402
from phonon.structure import Grid  # noqa: E402
from phonon.jobs import grid_from_vox  # noqa: E402


def run(g, wl, elec, dims='1d', t=300):
    F.ELECTRONIC = elec
    s = F.Sim(g, wl=wl, optics='rcwa', nharm=1 if dims == '1d' else 9, effective_1d=dims == '1d', fluence=1.0)
    s0 = np.asarray(s.szz if dims == '1d' else s.szz.mean(axis=(1, 2)))[:, 0, 0] if dims == '1d' else np.asarray(s.szz.mean(axis=(1, 2)))
    r = s.run(t, progress=False)
    return s0, np.asarray(r['t']), np.asarray(r['dR'])


def main():
    si = Grid(np.ones((400, 1, 1), np.uint8), ['si'], 10.0, 10.0, 2.0, name='Si')
    for wl in (400, 800):
        a0, t, dA = run(si, wl, False)
        b0, _, dB = run(si, wl, True)
        k = int(np.argmax(np.abs(a0)))
        print(f'Si {wl} nm: surface initial stress thermal {a0[k]:.3e} Pa, with carriers {b0[k]:.3e} Pa '
              f'(ratio {b0[k] / a0[k]:+.2f}); integral {a0.sum():.3e} -> {b0.sum():.3e}; '
              f'dR/R peak {np.abs(dA).max():.2e} -> {np.abs(dB).max():.2e}')
    # 1D vs 3D for a laterally uniform Si film (same source)
    si3 = Grid(np.ones((200, 4, 4), np.uint8), ['si'], 10.0, 10.0, 2.0, name='Si3')
    F.ELECTRONIC = True
    s1 = F.Sim(si3, wl=400, optics='rcwa', nharm=9, effective_1d=True, fluence=1.0)
    s3 = F.Sim(si3, wl=400, optics='rcwa', nharm=9, fluence=1.0)
    p1, p3 = np.asarray(s1.szz)[:, 0, 0], np.asarray(s3.szz).mean(axis=(1, 2))
    print(f'1D vs 3D source (Si, 400 nm): max diff {np.abs(p1 - p3).max() / np.abs(p3).max():.1e} of the peak')
    # OP stack (poly-Si on top)
    vox = json.load(open(os.path.join(ROOT, 'out', 'sf_OP_K10.vox.json')))
    g = grid_from_vox(vox)
    a0, t, dA = run(g, 400, False, t=600)
    b0, _, dB = run(g, 400, True, t=600)
    print(f'OP K=10, 400 nm, 1D: source integral {a0.sum():.3e} -> {b0.sum():.3e}; dR/R peak {np.abs(dA).max():.2e} -> '
          f'{np.abs(dB).max():.2e}; correlation of the acoustic signals {np.corrcoef(dA - np.convolve(dA, np.ones(40) / 40, "same"), dB - np.convolve(dB, np.ones(40) / 40, "same"))[0, 1]:+.2f}')



def metals():
    """Hot electrons in metals (materials.HOT_NM): the thermal source spread over the deposition depth. Cu (70 nm)
    and W (15 nm) films, 200 nm on Si, 400 nm: the source depth (centroid) and the echo's frequency content."""
    for m in ('cu', 'w'):
        ids = np.array([1] * 100 + [2] * 100, np.uint8).reshape(-1, 1, 1)
        g = Grid(ids, [m, 'si'], 10.0, 10.0, 2.0, name=m)
        out = []
        for elec in (False, True):
            s0, t, dR = run(g, 400, elec, t=200)
            z = (np.arange(len(s0)) - 3 + 0.5) * 2.0
            a = np.abs(s0[3:103])
            cz = float((z[3:103] * a).sum() / a.sum())
            sel = (t > 40) & (t < 160)                     # the first echo from the Cu / W - Si interface (~85 ps)
            x = dR[sel] - np.convolve(dR[sel], np.ones(20) / 20, 'same')
            f = np.fft.rfftfreq(len(x), (t[1] - t[0]) * 1e-12) / 1e9
            S = np.abs(np.fft.rfft(x * np.hanning(len(x))))
            fc = float((f * S).sum() / S.sum())
            out.append((cz, fc, np.abs(x).max()))
        (c0, f0, a0), (c1, f1, a1) = out
        print(f'{m} 200 nm on Si, 400 nm: source centroid {c0:.0f} -> {c1:.0f} nm, echo mean frequency {f0:.0f} -> {f1:.0f} GHz, '
              f'echo amplitude {a0:.2e} -> {a1:.2e}')


if __name__ == '__main__':
    metals() if 'metals' in sys.argv else (main(), metals())
