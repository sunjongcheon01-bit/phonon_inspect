// P6 — measuring-condition comparison: the same defect (stage-3 definition, array) under several conditions (pump /
// probe wavelength, pulse fluence), each computed as a normal + defect pair (1D by default), with the verdict
// numbers and an estimate of the measuring time per site.
//   averages      N = (3 sigma1 / signal)^2      (signal and sigma1 = noise of ONE delay scan, both in % of the
//                                                  reference peak; 3 = the "보임" threshold)
//   delay points  n = gate length / step,  step = 1 / (2.5 f_max)   (f_max: 95 % of the gated difference's spectrum)
//   time          mechanical delay line: N n dwell;   ASOPS: N / scan rate
import { h, hashOf } from '/optic/web/core/util.js';
import { defOf, calcOf, setDef, resultKey } from './settings.js';
import { metrics, onAxis, judgeOpts, acRange, rangeTxt, needTxt } from './compareViews.js';
import { spectrum } from './calcViews.js';
import { download, dlButton, fileBase } from './export.js';

export const DEFAULT_CONDS = '400 400 1\n800 800 1\n400 800 1\n1064 1064 1';
export function parseConds(s) {
  return String(s || '').split('\n').map(l => l.trim()).filter(l => l && !l.startsWith('#')).map(l => {
    const [pump, probe, fluence] = l.split(/[\s,]+/).map(Number);       // a 4th number (old spot column) is ignored
    return { pump, probe: probe || pump, fluence: fluence > 0 ? fluence : 1 };
  }).filter(c => c.pump > 0);
}
export const condKey = app => hashOf([resultKey(app, 'def'), defOf(app.P).condDims]);

// the numbers of one finished condition: res = pair job result (decoded runs), g = grids
export function condRow(app, c, res, g) {
  const A = { grid: g.ref, optics: res.optA }, B = { grid: g.def, optics: res.optB };
  const jo = judgeOpts(app, A, B), use3 = res.r3A && res.r3B, RA = use3 ? res.r3A : res.r1A, RB = use3 ? res.r3B : res.r1B;
  const m = metrics(res.optA, res.optB, RA, RB, jo);
  // f_max of the difference inside the window (95 % of its spectral energy)
  const yB = onAxis(RA, RB), n = Math.min(RA.dRac.length, yB.length), d = new Float32Array(n);
  for (let i = 0; i < n; i++) d[i] = yB[i] - RA.dRac[i];
  const [fs, S] = spectrum(RA.t.subarray(0, n), d, { t0: m.tWin[0], t1: m.tWin[1], fmax: 400 });
  let tot = 0; for (const v of S) tot += v * v;
  let acc = 0, fmax = fs[fs.length - 1]; for (let i = 0; i < S.length; i++) { acc += S[i] * S[i]; if (acc >= 0.95 * tot) { fmax = fs[i]; break; } }
  return { ...c, R: res.optA.R, dR: m.dR, ac: m.ac, tWin: m.tWin, fmax, dims: use3 ? '3D' : '1D', sens: res.optA.sens || null, range: use3 ? null : acRange(RA, RB, jo) };
}

function timing(row, I) {
  const sig = row.ac, N = sig > 0 ? Math.max(1, Math.ceil((3 * I.scanNoise / sig) ** 2)) : Infinity;
  const gate = Math.max(1, row.tWin[1] - row.tWin[0]), step = 1000 / (2.5 * Math.max(1, row.fmax)), pts = Math.max(2, Math.ceil(gate / step) + 1);
  return { N, step, pts, mech: N * pts * I.dwellMs / 1000, asops: N / (I.asopsKHz * 1000) };
}
const dur = s => (!isFinite(s) ? '—' : s < 1e-3 ? `${(s * 1e6).toFixed(0)} µs` : s < 1 ? `${(s * 1000).toFixed(s < 0.01 ? 1 : 0)} ms` : s < 90 ? `${s.toFixed(s < 10 ? 1 : 0)} 초` : s < 5400 ? `${(s / 60).toFixed(0)} 분` : `${(s / 3600).toFixed(1)} 시간`);

const cfx = v => `${v[0].toFixed(2)}${Math.abs(v[1]) >= 0.005 ? `${v[1] < 0 ? '−' : '+'}${Math.abs(v[1]).toFixed(2)}i` : ''}`.replace(/^-/, '−');
function sensCell(app, s) {
  const t = s?.mats?.[0];
  if (!t) return '—';
  return `${app.P.materials.find(m => m.id === t.mat)?.name || t.mat} ${(100 * t.share).toFixed(0)}% · ${t.dndeta ? cfx(t.dndeta) : '—'}${t.src === 'lit' ? '' : t.src === 'model' ? ' (±2배)' : ' (±3배)'}`;
}
// across conditions the photo-elastic coefficients change with the probe wavelength; say how sure they are
function condSensNote(app, rows) {
  const withS = rows.filter(r => r.sens);
  if (!withS.length) return null;
  const waves = new Set(withS.map(r => r.probe));
  const un = new Map();
  for (const r of withS) for (const m of r.sens.mats) if (m.share >= 0.05 && m.src !== 'lit') un.set(m.mat, Math.max(un.get(m.mat) || 0, m.unc));
  const name = id => app.P.materials.find(m => m.id === id)?.name || id;
  return h('div', { class: 'small muted', style: 'margin-top:4px' },
    '% 값은 각 조건의 정상 신호 대비라 감지 계수의 크기가 대부분 상쇄되지만, 실제 신호 크기(따라서 같은 레이저 잡음에서의 측정 시간)는 그 계수에 비례합니다. ' +
    (waves.size > 1 && un.size ? `측정 파장마다 계수가 다르고 ${[...un].map(([m, u]) => `${name(m)} ±${u}배`).join(', ')} 불확실성이 있어, 파장끼리 차이가 그 이내면 우열을 단정하기 어렵습니다.` : waves.size > 1 ? '감지 재료의 계수가 문헌값이라 파장끼리 비교를 비교적 믿을 수 있습니다.' : ''));
}

export function condView(app, run) {
  const I = defOf(app.P), busy = !!app.busy, S = app.res3cond;
  const num = (k, label, step, hint) => h('label', { class: 'small', title: hint, style: 'display:inline-flex;gap:4px;align-items:center' }, label,
    h('input', { type: 'number', step, min: 0, value: I[k], style: 'width:70px', onchange: e => { setDef(app, k, Math.max(0, +e.target.value || 0)); } }));
  const conds = parseConds(I.conds);
  const best = S?.rows.length ? S.rows.reduce((b, r) => (r.ac > b.ac ? r : b), S.rows[0]) : null;
  return h('div', {},
    h('div', { class: 'small muted', style: 'margin-bottom:6px' }, '같은 불량(1단계 결함 케이스, 배열)을 여러 측정 조건으로 정상 · 불량 비교합니다. 한 줄에 한 조건: "발생 측정 펄스" — 파장 nm, 펄스 에너지 밀도 mJ/cm² (3단계는 고른 조명, 평면파). 판정 구간과 % 기준은 왼쪽 판정 구간을 따릅니다.'),
    h('div', { style: 'display:flex;gap:12px;align-items:flex-start;flex-wrap:wrap' },
      h('textarea', { spellcheck: 'false', style: 'width:230px;height:110px;font-family:ui-monospace,Consolas,monospace;font-size:12px', value: I.conds,
        onchange: e => setDef(app, 'conds', e.target.value) }),
      h('div', { style: 'display:grid;gap:6px' },
        h('div', { class: 'seg' }, ...[['1d', '1D (몇 초씩)'], ['3d', '3D (조건마다 수십 초 이상)']].map(([k, l]) =>
          h('button', { class: I.condDims === k ? 'on' : '', disabled: busy, onclick: () => setDef(app, 'condDims', k) }, l))),
        h('button', { class: 'pri', disabled: busy || !conds.length, onclick: run }, `조건 ${conds.length}개 비교 실행`),
        h('div', { class: 'small', style: 'font-weight:600;margin-top:4px' }, '측정 시간 추정'),
        num('scanNoise', '지연 스캔 1회 잡음 (%)', 0.5, '측정 신호 잡음: 지연 스캔 한 번(평균 없이)의 잡음, 정상 신호 최대 대비 %'),
        num('dwellMs', '기계식 지연: 점당 시간 (ms)', 1, '기계식 지연선에서 지연 한 점에 머무는 시간 (적분 시간 + 이동)'),
        num('asopsKHz', 'ASOPS 스캔 속도 (kHz)', 1, '두 레이저 반복률 차이로 지연을 훑는 방식: 초당 스캔 횟수')),
      h('div', { class: 'small muted', style: 'max-width:340px' }, '필요한 평균 횟수 N = (3 × 1회 잡음 ÷ 불량 신호)², 지연 점 수 = 판정 구간 ÷ 간격 (간격 = 1 / (2.5 × 차이 신호의 최고 주파수)), 기계식 = N × 점 수 × 점당 시간, ASOPS = N ÷ 스캔 속도. 불량 신호가 판정과 같은 기준(판정 구간 · % 기준)이므로, 잡음도 같은 기준으로 넣으세요.')),
    !S?.rows.length ? h('div', { class: 'muted', style: 'margin-top:10px' }, '조건을 정하고 "비교 실행"을 누르세요.') : h('div', { style: 'margin-top:10px' },
      S.key !== condKey(app) ? h('div', { class: 'note', style: 'margin-bottom:6px' }, '이전 설정(구조 · 불량 · 측정 조건)의 결과입니다 — 다시 실행하세요.') : null,
      h('table', { class: 'kvt small', style: 'border-collapse:collapse' },
        h('tr', {}, ...['발생 / 측정 (nm)', '펄스 (mJ/cm²)', '반사율', '광학 (%)', '음향 (%)', '보려면 필요한 잡음', '감지 재료 · dn/dη', '판정 구간 (ps)', '최고 주파수', '평균 횟수', '지연 점', '기계식', 'ASOPS'].map(t =>
          h('th', { style: 'text-align:left;padding:4px 8px;border-bottom:1px solid var(--line)' }, t))),
        ...S.rows.map(r => {
          const tm = timing(r, I);
          return h('tr', { style: r === best ? 'background:var(--ok-bg,#e8f6ee)' : '' },
            ...[`${r.pump} / ${r.probe}`, r.fluence, `${(100 * r.R).toFixed(1)}%`, r.dR == null ? '—' : r.dR.toExponential(1),
              ].map(x => h('td', { class: 'mono', style: 'padding:3px 8px' }, String(x))),
            h('td', { class: 'mono', style: 'padding:3px 8px', title: r.range ? '괄호: 감지 재료 광탄성 계수의 불확실성 범위에서 이 %의 범위' : '' }, r.ac.toPrecision(3), r.range ? h('span', { class: 'muted' }, ` (${rangeTxt(r.range)})`) : null),
            h('td', { class: 'mono', style: 'padding:3px 8px', title: '음향 차이의 1/3 — 측정 잡음(정상 신호 최대 대비)이 이 값 이하여야 구분됩니다' }, needTxt(r.ac)),
            h('td', { class: 'mono small', style: 'padding:3px 8px', title: '프로브 파장에서 감지를 가장 많이 맡는 재료와 그 광탄성 계수 (측정 신호의 크기 · 부호)' }, sensCell(app, r.sens)),
            ...[`${r.tWin[0].toFixed(0)}–${r.tWin[1].toFixed(0)}${r.tWin[0] < 40 ? ' ★' : ''}`, `${r.fmax} GHz`, isFinite(tm.N) ? tm.N.toLocaleString() : '—', `${tm.pts} (${tm.step.toFixed(1)} ps)`, dur(tm.mech), dur(tm.asops)]
              .map(x => h('td', { class: 'mono', style: 'padding:3px 8px' }, x)));
        })),
      S.rows.some(r => r.tWin[0] < 40) ? h('div', { class: 'small', style: 'margin-top:4px' }, '★ 판정 구간이 처음 40 ps 안: 메아리가 아니라 처음 신호부터 다릅니다 — 빛이 불량 깊이까지 들어가 흡수 위치(음원) 자체가 바뀐 경우(광학적 차이가 음향 신호로 나타남). 실제로 재는 신호 차이는 맞지만, 메아리로 보려면 판정 구간에서 "예상 메아리에 맞추기"를 고르세요.') : null,
      condSensNote(app, S.rows),
      h('div', { class: 'small muted', style: 'margin-top:4px' }, `초록 줄 = 음향 불량 신호가 가장 큰 조건. ${S.rows[0]?.dims || ''} 계산. "보려면 필요한 잡음" = 음향 차이의 1/3. 시간 추정은 1회 잡음 ${I.scanNoise}% 기준.`),
      dlButton('CSV: 조건 비교', '조건별 결과와 측정 시간 추정', () => {
        const lines = ['발생 nm,측정 nm,펄스 mJ/cm2,반사율,광학 %,음향 %,판정 구간 시작 ps,끝 ps,최고 주파수 GHz,평균 횟수,지연 점,기계식 s,ASOPS s',
          ...S.rows.map(r => { const tm = timing(r, I); return [r.pump, r.probe, r.fluence, r.R, r.dR ?? '', r.ac, r.tWin[0], r.tWin[1], r.fmax, tm.N, tm.pts, tm.mech, tm.asops].join(','); })];
        download(`${fileBase(app)}_측정조건비교.csv`, '﻿' + lines.join('\r\n'));
      })));
}
