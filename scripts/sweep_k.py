"""Landing-depth sweep: nominal vs one-pair unetch for every K, 1D effective medium with RCWA optics.

  python scripts/sweep_k.py --stack OP [--K 1-29] [--U 2] [--wl 400] [--t 800] [--win 40]

For each K the Studio project studio/projects/stairfree_<stack>.json is voxelized twice (U=0, U=U) with
studio/studio2vox.mjs, both are run in 1D (laterally averaged elastic medium, optics from the 3D RCWA maps),
and the acoustic part of dR/R(t) is compared:
  * diff(t) = dR_defect - dR_nominal (thermal background removed the same way for both)
  * best window: the `win` ps window with the largest rms(diff), relative to rms(nominal) over the whole trace
  * first arrival: first time |diff| exceeds 10 % of its maximum, vs the echo time 2 z_bottom / v_avg
  * static reflectance R of both structures (what plain optical reflectometry would see)
"""
import argparse
import os
import subprocess
import sys

import numpy as np

ROOT = os.path.join(os.path.dirname(__file__), '..')
sys.path.insert(0, ROOT)
import matplotlib  # noqa: E402

matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402

from phonon import structure as S, fdtd as F, materials as M  # noqa: E402

plt.rcParams['font.family'] = ['Malgun Gothic', 'DejaVu Sans']
plt.rcParams['axes.unicode_minus'] = False


def highpass(t, x, ps=20.0):
    n = max(3, int(round(ps / (t[1] - t[0]))))
    k = np.ones(n) / n
    return x - np.convolve(np.pad(x, (n // 2, n - 1 - n // 2), mode='edge'), k, mode='valid')


def krange(s):
    if '-' in s:
        a, b = map(int, s.split('-'))
        return list(range(a, b + 1))
    return [int(x) for x in s.split(',')]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--stack', default='OP')
    ap.add_argument('--K', default='1-29')
    ap.add_argument('--U', type=int, default=2)
    ap.add_argument('--wl', type=float, default=400.0)
    ap.add_argument('--t', type=float, default=800.0)
    ap.add_argument('--win', type=float, default=40.0)
    ap.add_argument('--atten', type=float, default=0.0, help='attenuation scale (0 = lossless, 1 = table values)')
    a = ap.parse_args()
    proj = os.path.join(ROOT, 'studio', 'projects', f'stairfree_{a.stack}.json')
    vdir = os.path.join(ROOT, 'out', 'sweep')
    os.makedirs(vdir, exist_ok=True)
    Ks = krange(a.K)
    rows = []
    for K in Ks:
        res = {}
        for U in (0, a.U):
            vox = os.path.join(vdir, f'{a.stack}_K{K}_U{U}.vox.json')
            if not os.path.exists(vox):
                subprocess.run(['node', os.path.join(ROOT, 'studio', 'studio2vox.mjs'), '--project', proj,
                                '--set', f'K={K},U={U}', '--out', vox], check=True, capture_output=True)
            g = S.load_vox(vox)
            s = F.Sim(g, wl=a.wl, effective_1d=True, optics='rcwa', atten=a.atten)
            r = s.run(a.t, progress=False)
            res[U] = (r['t'], highpass(r['t'], r['dR']), s.optmaps[1]['R'])
        t, d0, R0 = res[0]
        _, d1, R1 = res[a.U]
        diff = d1 - d0
        rms0 = np.sqrt(np.mean(d0 ** 2))
        n = max(1, int(round(a.win / (t[1] - t[0]))))
        c = np.convolve(diff ** 2, np.ones(n) / n, mode='valid')
        iw = int(np.argmax(c))
        thr = 0.1 * np.max(np.abs(diff))
        i1 = int(np.argmax(np.abs(diff) > thr))
        # expected echo: 2 * (cap + 2K films) / time-averaged velocity of the two films
        p = {'OP': ('ox', 'poly'), 'ON': ('ox', 'sin')}[a.stack]
        v = 2 / (1 / M.get(p[0]).vL + 1 / M.get(p[1]).vL)
        zb = 50 + 2 * K * 35
        rows.append(dict(K=K, z=zb, t=t, d0=d0, diff=diff, rel_total=np.sqrt(np.mean(diff ** 2)) / rms0,
                         peak_win=np.max(np.abs(diff[iw:iw + n])) / np.max(np.abs(d0)),
                         rel_win=np.sqrt(c[iw]) / rms0, t_win=t[iw] + a.win / 2, t_first=t[i1],
                         t_echo=2 * zb * 1e-9 / v * 1e12, R0=R0, R1=R1))
        print(f'K={K:2d} z={zb:5d} nm  rms(diff)/rms(nom) total {rows[-1]["rel_total"]:.3f}  best {a.win:.0f} ps window '
              f'{rows[-1]["rel_win"]:.3f} at {rows[-1]["t_win"]:.0f} ps  first {rows[-1]["t_first"]:.0f} ps '
              f'(echo {rows[-1]["t_echo"]:.0f} ps)  R {R0:.4f} -> {R1:.4f}', flush=True)
    tag = f'sweepK_{a.stack}_U{a.U}' + (f'_att{a.atten:g}' if a.atten else '')
    np.savez_compressed(os.path.join(ROOT, 'out', tag + '.npz'), K=Ks, t=rows[0]['t'],
                        diff=np.array([r['diff'] for r in rows]), nom=np.array([r['d0'] for r in rows]),
                        **{k: np.array([r[k] for r in rows]) for k in ('z', 'rel_total', 'rel_win', 'peak_win', 't_win', 't_first',
                                                                       't_echo', 'R0', 'R1')})
    # ---- figure ----
    fig, ax = plt.subplots(2, 2, figsize=(14, 9))
    D = np.array([r['diff'] / np.max(np.abs(r['d0'])) for r in rows])
    v = np.percentile(np.abs(D), 99.5) or 1
    t = rows[0]['t']
    A = ax[0, 0]
    A.imshow(D, aspect='auto', cmap='RdBu_r', vmin=-v, vmax=v, origin='lower',
             extent=[t[0], t[-1], Ks[0] - 0.5, Ks[-1] + 0.5])
    A.plot([r['t_echo'] for r in rows], Ks, 'k--', lw=1, label='예상 에코 2z/v')
    A.plot([r['t_win'] for r in rows], Ks, 'g.', ms=5, label=f'최대 차이 {a.win:.0f} ps 창')
    A.set_xlabel('t [ps]')
    A.set_ylabel('착지 쌍 K')
    A.set_title(f'차이 신호 ΔR(미식각 {a.U}막)-ΔR(정상), 정상 피크로 정규화 — {a.stack}', fontsize=10)
    A.legend(fontsize=8, loc='upper right')
    A = ax[0, 1]
    A.plot(Ks, [r['rel_total'] for r in rows], 'o-', label='전체 시간 rms(차이)/rms(정상)')
    A.plot(Ks, [r['rel_win'] for r in rows], 's-', label=f'최적 {a.win:.0f} ps 창 rms(차이)/rms(정상)')
    A.plot(Ks, [abs(r['R1'] / r['R0'] - 1) for r in rows], '^-', label='정적 반사율 |R결함/R정상-1| (광학만)')
    A.set_yscale('log')
    A.set_xlabel('착지 쌍 K')
    A.set_title('결함 신호 크기 (배열 전체 결함, 1D)', fontsize=10)
    A.legend(fontsize=8)
    A.grid(alpha=0.3)
    A = ax[1, 0]
    A.plot(Ks, [r['t_first'] for r in rows], 'o-', label='차이 첫 도착 (최대의 10 %)')
    A.plot(Ks, [r['t_win'] for r in rows], 's-', label=f'최대 차이 창 중심')
    A.plot(Ks, [r['t_echo'] for r in rows], 'k--', label='예상 에코 2z/v (막 평균 음속)')
    A.set_xlabel('착지 쌍 K')
    A.set_ylabel('t [ps]')
    A.set_title('결함 신호 시간 — 음향 에코인지 확인', fontsize=10)
    A.legend(fontsize=8)
    A.grid(alpha=0.3)
    A = ax[1, 1]
    for r in rows[::max(1, len(rows) // 5)]:
        A.plot(t, r['diff'] / np.max(np.abs(r['d0'])) + 0 * r['K'], lw=0.8, label=f'K={r["K"]}')
    A.set_xlabel('t [ps]')
    A.set_title('차이 신호 예 (정상 피크로 정규화)', fontsize=10)
    A.legend(fontsize=8)
    fig.suptitle(f'phonon_inspect — 착지 깊이 스윕 {a.stack}, 1D 유효매질 + RCWA 광학, λ={a.wl:.0f} nm, 감쇠 ×{a.atten:g}', fontsize=11)
    fig.tight_layout()
    fig.savefig(os.path.join(ROOT, 'out', tag + '.png'), dpi=110)
    print('saved out/' + tag + '.png')


if __name__ == '__main__':
    main()
