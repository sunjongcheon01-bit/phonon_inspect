"""Compare K sweeps at several attenuation scales: unetch echo size vs landing depth, and the deepest K above a
threshold. Reads out/sweepK_<stack>_U2[_att<a>].npz written by scripts/sweep_k.py.

  python scripts/compare_atten.py --stack OP --atten 0,0.3,1,3
"""
import argparse
import os

import numpy as np
import matplotlib

matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402

plt.rcParams['font.family'] = ['Malgun Gothic', 'DejaVu Sans']
plt.rcParams['axes.unicode_minus'] = False
ROOT = os.path.join(os.path.dirname(__file__), '..')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--stack', default='OP')
    ap.add_argument('--atten', default='0,0.3,1,3')
    ap.add_argument('--thr', default='0.1,0.01,0.001', help='thresholds on peak|diff| / peak|nominal|')
    a = ap.parse_args()
    thr = [float(x) for x in a.thr.split(',')]
    fig, ax = plt.subplots(1, 3, figsize=(17, 5.2))
    print(f'{"감쇠 배율":>8} | ' + ' | '.join(f'최대 K (≥{t:g})' for t in thr))
    for s in a.atten.split(','):
        at = float(s)
        f = os.path.join(ROOT, 'out', f'sweepK_{a.stack}_U2' + (f'_att{at:g}' if at else '') + '.npz')
        d = np.load(f)
        K, pk = d['K'], d['peak_win']
        lab = '무손실' if at == 0 else f'감쇠 ×{at:g}'
        ax[0].semilogy(K, pk, 'o-', ms=4, label=lab)
        ax[1].semilogy(K, d['rel_win'], 'o-', ms=4, label=lab)
        best = []
        for t in thr:
            ok = K[pk >= t]
            best.append(int(ok.max()) if len(ok) else 0)
        print(f'{lab:>8} | ' + ' | '.join(f'{b:>11d}' for b in best))
        if at == 1:
            t = d['t']
            for k in (3, 10, 20, 29):
                i = int(np.nonzero(K == k)[0][0]) if k in K else None
                if i is not None:
                    ax[2].plot(t, d['diff'][i] / np.max(np.abs(d['nom'][i])), lw=0.8, label=f'K={k}')
    for t in thr:
        ax[0].axhline(t, color='gray', ls=':', lw=0.8)
    ax[0].set_title('미식각 에코 크기: 최적 40 ps 창의 최대 |차이| ÷ 정상 신호 최대값', fontsize=10)
    ax[1].set_title('최적 40 ps 창 rms(차이) ÷ 정상 신호 전체 rms', fontsize=10)
    for A in ax[:2]:
        A.set_xlabel('착지 쌍 K (깊이 = 50 + 70 K nm)')
        A.grid(alpha=0.3, which='both')
        A.legend(fontsize=8)
    ax[2].set_title('감쇠 ×1: 차이 신호 (정상 최대값으로 정규화)', fontsize=10)
    ax[2].set_xlabel('t [ps]')
    ax[2].legend(fontsize=8)
    fig.suptitle(f'phonon_inspect — {a.stack} 1쌍 미식각, 1D + RCWA 광학, 음향 감쇠 α ∝ f² 배율 비교', fontsize=11)
    fig.tight_layout()
    out = os.path.join(ROOT, 'out', f'atten_{a.stack}.png')
    fig.savefig(out, dpi=110)
    print('saved', out)


if __name__ == '__main__':
    main()
