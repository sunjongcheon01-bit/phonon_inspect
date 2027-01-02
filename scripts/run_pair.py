"""Nominal vs defect: 3D FDTD and 1D effective medium, one figure + npz.

  python scripts/run_pair.py out/sf_OP_K10.vox.json out/sf_OP_K10_U2.vox.json --tag OP_K10 [--wl 400] [--t 800]
  python scripts/run_pair.py model_A.json model_B.json --model --h 5 ...     (optic_RCWA_inspect model JSON)
"""
import argparse
import os
import sys
from dataclasses import replace

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
import matplotlib  # noqa: E402

matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402

from phonon.supercell import merge_mats  # noqa: E402
from phonon import structure as S, fdtd as F, materials as M  # noqa: E402

plt.rcParams['font.family'] = ['Malgun Gothic', 'DejaVu Sans']
plt.rcParams['axes.unicode_minus'] = False

COL = {'void': '#ffffff', 'si': '#9ea8b6', 'ox': '#8fd0f2', 'sin': '#8fc68b', 'poly': '#e8925a', 'w': '#5d6878',
       'tin': '#ec9b97', 'al': '#c8c8d0', 'sacn': '#8fc68b', 'ctn': '#6fae6b', 'gox': '#f2c94c', 'mold': '#e4ebf2',
       'hk': '#9a7fd6', 'sige': '#c0622a'}


def load(p, a):
    return S.load_model_json(p, h=a.h) if a.model else S.load_vox(p)


def section(ax, g, title):
    j = g.ids.shape[1] // 2
    sl = g.ids[:, j, :]
    names = ['void'] + g.mats
    cols = [COL.get(n, '#cccccc') for n in names]
    img = np.array([matplotlib.colors.to_rgb(cols[v]) for v in sl.ravel()]).reshape(sl.shape + (3,))
    ax.imshow(img, aspect='auto', extent=[0, sl.shape[1] * g.hx, sl.shape[0] * g.hz, 0], interpolation='nearest')
    ax.set_title(title, fontsize=9)
    ax.set_xlabel('x [nm]')
    ax.set_ylabel('깊이 [nm]')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('nominal')
    ap.add_argument('defect')
    ap.add_argument('--tag', default='pair')
    ap.add_argument('--model', action='store_true')
    ap.add_argument('--h', type=float, default=5.0)
    ap.add_argument('--wl', type=float, default=400.0)
    ap.add_argument('--t', type=float, default=800.0, help='end time [ps]')
    ap.add_argument('--no3d', action='store_true')
    ap.add_argument('--optics', default='rcwa', choices=('rcwa', 'simple'))
    ap.add_argument('--probe', type=float, default=None, help='probe wavelength [nm] (default = pump)')
    ap.add_argument('--nharm', type=int, default=121)
    a = ap.parse_args()
    gs = [load(a.nominal, a), load(a.defect, a)]
    # one material list -> one time step, so the signals can be subtracted
    mats, idsA, idsB, (mixA, mixB, parts) = merge_mats(*gs)
    gs = [replace(g, mats=mats, ids=i, mix=m, parts=parts) for g, i, m in zip(gs, (idsA, idsB), (mixA, mixB))]
    labels = ['정상', '결함']
    res3, res1 = [], []
    snaps = (100, 250, 400)
    opt = dict(wl=a.wl, optics=a.optics, probe_wl=a.probe, nharm=a.nharm)
    maps = []
    for g, lab in zip(gs, labels):
        print(f'{lab}: {g.name}  grid {g.shape}  mats {g.mats}', flush=True)
        s3 = F.Sim(g, **opt)                                  # builds the optical maps once per structure
        om = getattr(s3, 'optmaps', None)
        maps.append((s3.ids, s3.dT, getattr(s3, 'Dpe', None), s3.k_surf))
        s1 = F.Sim(g, effective_1d=True, optmaps=om, **opt)
        res1.append(s1.run(a.t, progress=False))
        if not a.no3d:
            print(f'  3D dt={s3.dt * 1e12:.3f} ps, steps={int(a.t * 1e-12 / s3.dt)}', flush=True)
            res3.append(s3.run(a.t, snap_ps=snaps))
            print(f'  3D done in {res3[-1]["wall"]:.0f} s', flush=True)
        del s3
    os.makedirs('out', exist_ok=True)
    np.savez_compressed(f'out/{a.tag}.npz', **{f'{k}_{m}_{i}': r[k] for m, R in (('3d', res3), ('1d', res1))
                                               for i, r in enumerate(R) for k in ('t', 'dR', 'us', 'eta')})

    fig = plt.figure(figsize=(15, 13.5))
    gsp = fig.add_gridspec(4, 4, height_ratios=[1.2, 1, 1, 1.2])
    for i, g in enumerate(gs):
        section(fig.add_subplot(gsp[0, i]), g, f'{labels[i]} 단면 (y 중앙)')
    R = res3 if res3 else res1
    ax = fig.add_subplot(gsp[0, 2:])
    r = R[0]
    eta = r['eta'][:, r['k_surf']:]
    v = np.percentile(np.abs(eta), 99.5) or 1
    ax.imshow(eta.T, aspect='auto', cmap='RdBu_r', vmin=-v, vmax=v,
              extent=[r['t'][0], r['t'][-1], eta.shape[1] * r['dz'] * 1e9, 0])
    ax.set_title(f'{labels[0]}: 가로 평균 변형률 η_zz(z, t) ({"3D" if res3 else "1D"})', fontsize=9)
    ax.set_xlabel('t [ps]')
    ax.set_ylabel('깊이 [nm]')

    # acoustic part only: remove the slow thermal-strain background (moving average over hp ps), as done on data
    def hp(r, ps=20.0):
        n = max(3, int(round(ps / (r['t'][1] - r['t'][0]))))
        k = np.ones(n) / n
        for key in ('dR', 'us'):
            x = r[key]
            r[key + '_raw'] = x
            r[key] = x - np.convolve(np.pad(x, (n // 2, n - 1 - n // 2), mode='edge'), k, mode='valid')
    for r_ in res3 + res1:
        hp(r_)

    sc = max(np.max(np.abs(r_['dR'])) for r_ in (res3 + res1))
    ax = fig.add_subplot(gsp[1, :2])
    for i in range(2):
        if res3:
            ax.plot(res3[i]['t'], res3[i]['dR'] / sc, lw=1, label=f'3D {labels[i]}')
        ax.plot(res1[i]['t'], res1[i]['dR'] / sc, lw=0.8, ls='--', label=f'1D 유효매질 {labels[i]}')
    ax.set_title(f'ΔR/R(t) 음향 성분 (최대 ΔT=1 K 기준, 열 배경 제거; 그래프는 최대값으로 정규화)', fontsize=9)
    ax.set_xlabel('t [ps]')
    ax.legend(fontsize=8)
    ax = fig.add_subplot(gsp[1, 2:])
    if res3:
        ax.plot(res3[0]['t'], (res3[1]['dR'] - res3[0]['dR']) / sc, lw=1, label='3D: 결함 − 정상')
    ax.plot(res1[0]['t'], (res1[1]['dR'] - res1[0]['dR']) / sc, lw=1, ls='--', label='1D: 결함 − 정상')
    ax.set_title('차이 신호 ΔR(결함) − ΔR(정상) (같은 눈금)', fontsize=9)
    ax.set_xlabel('t [ps]')
    ax.legend(fontsize=8)
    ax = fig.add_subplot(gsp[2, :2])
    for i in range(2):
        if res3:
            ax.plot(res3[i]['t'], res3[i]['us'] * 1e12, lw=1, label=f'3D {labels[i]}')
        ax.plot(res1[i]['t'], res1[i]['us'] * 1e12, lw=0.8, ls='--', label=f'1D {labels[i]}')
    ax.set_title('표면 평균 변위 u_s(t), 음향 성분 [pm, 최대 ΔT=1 K 기준]', fontsize=9)
    ax.set_xlabel('t [ps]')
    ax.legend(fontsize=8)
    if res3:
        for q, (ts, sn) in enumerate(res3[0]['snaps'][:2]):
            ax = fig.add_subplot(gsp[2, 2 + q])
            sn = sn[res3[0]['k_surf']:]
            v = np.percentile(np.abs(sn), 99.5) or 1
            g = gs[0]
            ax.imshow(sn, aspect='auto', cmap='RdBu_r', vmin=-v, vmax=v,
                      extent=[0, sn.shape[1] * g.hx, sn.shape[0] * g.hz, 0])
            ax.set_title(f'{labels[0]} η_zz 단면, t={ts} ps', fontsize=9)
            ax.set_xlabel('x [nm]')
    # optics: pump absorption (dT) and probe strain sensitivity |Dpe|, y-middle section, both structures
    for i, (ids, dT, Dpe, ks) in enumerate(maps):
        j = ids.shape[1] // 2
        g = gs[i]
        ext = [0, ids.shape[2] * g.hx, (ids.shape[0] - ks) * g.hz, -ks * g.hz]
        ax = fig.add_subplot(gsp[3, i])
        ax.imshow(dT[:, j, :], aspect='auto', cmap='inferno', extent=ext, interpolation='nearest')
        ax.set_ylim(min(1200, ext[2]), ext[3])
        ax.set_title(f'{labels[i]} 펌프 흡수 ΔT (최대 1 K, {a.optics})', fontsize=9)
        ax.set_xlabel('x [nm]')
        if Dpe is not None:
            ax = fig.add_subplot(gsp[3, 2 + i])
            ax.imshow(np.abs(Dpe[:, j, :]), aspect='auto', cmap='viridis', extent=ext, interpolation='nearest')
            ax.set_ylim(min(1200, ext[2]), ext[3])
            ax.set_title(f'{labels[i]} 프로브 변형 감도 |∂(ΔR/R)/∂η| (RCWA)', fontsize=9)
            ax.set_xlabel('x [nm]')
    fig.suptitle(f'phonon_inspect — {a.tag}: {gs[0].name}  (optics={a.optics}, pump {a.wl:.0f} nm, '
                 f'probe {(a.probe or a.wl):.0f} nm)', fontsize=11)
    fig.tight_layout()
    fig.savefig(f'out/{a.tag}.png', dpi=110)
    # simple figure of merit: rms difference / rms signal in 3D and 1D
    for name, RR in (('3D', res3), ('1D', res1)):
        if RR:
            d = RR[1]['dR'] - RR[0]['dR']
            print(f'{name}: rms(diff)/rms(nominal) = {np.sqrt(np.mean(d ** 2)) / np.sqrt(np.mean(RR[0]["dR"] ** 2)):.3f}')
    print(f'saved out/{a.tag}.png, out/{a.tag}.npz')


if __name__ == '__main__':
    main()
