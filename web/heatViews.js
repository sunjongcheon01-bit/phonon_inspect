// Stage 3 heat: how the absorbed pump energy spreads and leaves the structure (phonon/heat.py via the server job
// 'heat'): thermoreflectance dR/R(t), heat left in the structure, top temperature, depth x time map, 3D sections.
// Results in app.res3heat.ref / .def ({ key, ... }), computed for the normal and (with a defect) the defect structure.
import { h, hashOf } from '/optic/web/core/util.js';
import { lineChart, drawImage, colorbar, SERIES } from '/optic/web/ui/plot.js';
import { framed } from './axes.js';
import { f32 } from './jobs.js';
import { calcOf, resultKey } from './settings.js';
import { download, csvColumns, dlButton, fileBase } from './export.js';

export const heatKey = (app, w) => { const C = calcOf(app.P); return hashOf([resultKey(app, w), C.heatEnd, C.rInt]); };
export function decodeHeat(x, grid, key) {
  if (!x) return null;
  const d = { ...x, key, grid, t: f32(x.t), dR: f32(x.dR), left: f32(x.left), top: f32(x.top), prof: f32(x.prof) };
  d.snaps = (x.snaps || []).map(s => ({ t: s.t, shape: s.shape, T: f32(s.T) }));
  return d;
}
const fmtK = v => (v == null || !isFinite(v) ? '—' : (v < 1 ? v.toPrecision(2) : v.toFixed(v < 10 ? 1 : 0)) + ' K');
const at = (H, tp) => { let i = 0; while (i < H.t.length - 1 && H.t[i] < tp) i++; return i; };

export function heatView(app) {
  const R = app.res3heat || {}, A = R.ref, B = R.def;
  if (!A) return h('div', { class: 'muted' }, '왼쪽 "열 (확산 · 열반사)"에서 열 계산을 실행하세요 (1D 몇 초, 3D 수십 초). 흡수된 발생 레이저 에너지가 퍼지고 구조 밖(기판)으로 빠져나가는 과정과 열반사 신호를 계산합니다.');
  const stale = [A, B].filter(Boolean).some(x => x.key !== heatKey(app, x === A ? 'ref' : 'def'));
  const u = (app.ui.heat ??= {});
  const xs = H => Array.from(H.t).slice(1), ys = (H, k, f = 1) => Array.from(H[k]).slice(1).map(v => v * f);
  const ser = (k, f = 1, name = '') => [
    { name: `정상${name}`, color: SERIES[0], xs: xs(A), ys: ys(A, k, f) },
    ...(B ? [{ name: `결함${name}`, color: '#d03b3b', xs: xs(B), ys: ys(B, k, f) }] : [])];
  const opt = (ylabel, h2 = 240) => ({ height: h2, xlabel: '시간 (ps, 로그 눈금)', ylabel, logX: true, legend: true });
  const charts = [
    h('div', { class: 'small', style: 'margin-top:14px;font-weight:600' }, '열반사 신호 — 온도 변화로 생기는 반사율 변화 ΔR/R'),
    lineChart(ser('dR'), opt('ΔR/R (열반사)')),
    ...(B ? [h('div', { class: 'small', style: 'margin-top:14px;font-weight:600' }, '결함 − 정상 (열반사)'),
      lineChart([{ name: '결함 − 정상', color: '#d03b3b', xs: xs(A), ys: xs(A).map((_, i) => B.dR[i + 1] - A.dR[i + 1]) }], opt('결함 − 정상 ΔR/R', 200))] : []),
    h('div', { class: 'small', style: 'margin-top:14px;font-weight:600' }, '구조 안에 남은 열 (기판 쪽으로 빠져나가지 않은 비율)'),
    lineChart(ser('left', 100), opt('남은 열 (%)', 200)),
    h('div', { class: 'small', style: 'margin-top:14px;font-weight:600' }, '맨 윗면 온도'),
    lineChart(ser('top'), opt('온도 상승 (K)', 200))];
  const row = (H, nm) => {
    const i1 = at(H, 1000), half = Array.from(H.left).findIndex(v => v <= 0.5);
    return h('tr', {}, ...[nm, fmtK(H.T0mean), fmtK(H.top[i1]), fmtK(H.top[H.top.length - 1]), `${(100 * H.left[i1]).toFixed(0)}%`, `${(100 * H.left[H.left.length - 1]).toFixed(0)}%`,
      half > 0 ? `${H.t[half] < 1000 ? H.t[half].toFixed(0) + ' ps' : (H.t[half] / 1000).toFixed(1) + ' ns'}` : `> ${(H.tEnd / 1000).toFixed(1)} ns`].map((x, j) => h('td', { class: j ? 'mono' : '', style: 'padding:3px 8px' }, x)));
  };
  const H = u.which === 'def' && B ? B : A;
  return h('div', {},
    stale ? h('div', { class: 'note', style: 'margin-bottom:8px' }, '열 계산 결과가 이전 설정의 것입니다 — 다시 계산하세요.') : null,
    h('div', { class: 'small muted', style: 'margin-bottom:6px' },
      `${A.dims.toUpperCase()} 열 확산 · 펄스 ${A.fluence ?? 1} mJ/cm² · 계면 열저항 ${A.rInt} m²K/GW · ${(A.tEnd / 1000).toFixed(1)} ns까지${A.buried ? ' · 깊이 창 (윗면은 덮개층 쪽 단열로 근사)' : ''}. 1D는 층별 평균(가로로 열이 퍼지는 것 없음), 3D는 실제 형상.`),
    h('table', { class: 'kvt small', style: 'margin-bottom:6px' },
      h('tr', {}, ...['', '처음 온도 (흡수 가중 평균)', '윗면 1 ns', `윗면 ${(A.tEnd / 1000).toFixed(1)} ns`, '남은 열 1 ns', `남은 열 ${(A.tEnd / 1000).toFixed(1)} ns`, '절반 빠지는 시간'].map(t => h('th', { style: 'text-align:left;padding:3px 8px' }, t))),
      row(A, '정상'), B ? row(B, '결함') : null),
    dlButton('CSV: 열', '시간별 열반사 ΔR/R, 남은 열, 윗면 온도 (정상, 결함)', () => {
      const cols = [['시간 (ps)', A.t], ['정상 열반사 ΔR/R', A.dR], ['정상 남은 열 (비율)', A.left], ['정상 윗면 온도 (K)', A.top]];
      if (B) cols.push(['결함 열반사 ΔR/R', B.dR], ['결함 남은 열 (비율)', B.left], ['결함 윗면 온도 (K)', B.top]);
      download(`${fileBase(app)}_열.csv`, csvColumns(cols));
    }),
    pileView(app, A, B),
    ...charts,
    h('div', { class: 'small', style: 'margin-top:16px;font-weight:600;display:flex;gap:10px;align-items:center' }, '온도 분포 (가로 평균, 깊이 × 시간)',
      B ? h('div', { class: 'seg' }, ...[['ref', '정상'], ['def', '결함']].map(([k, l]) => h('button', { class: (u.which || 'ref') === k ? 'on' : '', onclick: () => { u.which = k; app.renderStage(); } }, l))) : null),
    mapView(H),
    H.snaps.length ? snapsView(H) : null,
    h('div', { class: 'small muted', style: 'margin-top:10px' }, '열반사 계수(dn/dT)는 재료표의 대략값이라 신호의 절대 크기는 참고용입니다. 열전도율 · 열용량은 셀 · 복셀 단계 재료표에서 바꿀 수 있습니다(박막 값은 벌크보다 작은 경우가 많음). 남은 열 = 계산 영역(구조 + 기판 300 nm) 안의 열 ÷ 처음 흡수된 열.'));
}

// Repeated pulses (steady state): the average absorbed power P = A E f (E = F pi w^2 / 2 for a Gaussian spot of
// 1/e^2 radius w and peak fluence F) raises the temperature under the spot by
//   spreading into the substrate  P / (sqrt(2 pi) k_sub w)   (Gaussian source on a half space)
// + the structure's own vertical resistance R_film over an area that heat spreading ALONG the layers widens:
//   A = pi w^2 / 2 + pi L^2,  L = sqrt(k_par t R_film)  (k_par: in-plane conductivity along the layers, t: thickness)
//   - for stacks of conducting films separated by insulating ones the heat spreads over many um before crossing.
// The single-pulse result tells whether a pulse's heat is gone before the next one (top temperature after 1 / f).
function pileView(app, A, B) {
  const C = calcOf(app.P), f = (C.repMHz || 80) * 1e6, d = (C.spot > 0 ? C.spot : C.heatSpot || 2000) * 1e-9, w = d / 2;
  const F = (A.fluence ?? 1) * 10, E = F * Math.PI * w * w / 2;
  const one = H => {
    const L2 = (H.kPar || 0) * (H.tFilm || 0) * (H.Rfilm || 0), Aeff = Math.PI * w * w / 2 + Math.PI * L2;
    const P = (H.absFrac || 0) * E * f, sub = H.kSub > 0 ? P / (Math.sqrt(2 * Math.PI) * H.kSub * w) : NaN, film = P / Aeff * (H.Rfilm || 0);
    const tau = 1e12 / f, i = at(H, tau), resid = H.t[H.t.length - 1] >= tau * 0.999 ? H.top[i] : null;
    return { P, sub, film, dc: sub + film, resid, tau };
  };
  const a = one(A), b = B ? one(B) : null;
  const cell = x => h('td', { class: 'mono', style: 'padding:2px 8px' }, x);
  const rowOf = (x, nm) => h('tr', {}, h('td', { style: 'padding:2px 8px' }, nm), cell(`${(x.P * 1e3).toPrecision(2)} mW`), cell(fmtK(x.sub)), cell(fmtK(x.film)), cell(fmtK(x.dc)),
    cell(x.resid == null ? `계산 시간 < ${(x.tau / 1000).toFixed(1)} ns` : fmtK(x.resid)));
  return h('div', { style: 'margin:10px 0 4px;padding:8px 10px;border:1px solid var(--line);border-radius:8px' },
    h('div', { class: 'small', style: 'font-weight:600;margin-bottom:4px' }, `반복 펄스로 쌓이는 열 (추정) — ${(f / 1e6).toFixed(0)} MHz, 점 지름 ${(d * 1e9).toFixed(0)} nm${C.spot > 0 ? ' (3단계 레이저 점)' : ''}, 펄스 ${A.fluence ?? 1} mJ/cm²`),
    h('table', { class: 'kvt small' },
      h('tr', {}, ...['', '흡수 평균 전력', '기판으로 퍼짐', '막 열저항', '쌓인 평균 온도 상승', `다음 펄스 직전 윗면 (1펄스분)`].map(t => h('th', { style: 'text-align:left;padding:2px 8px' }, t))),
      rowOf(a, '정상'), b ? rowOf(b, '결함') : null),
    h('div', { class: 'small muted', style: 'margin-top:4px' }, '정상 상태 추정 (대략): 가우시안 점이 반무한 기판을 데우는 온도 + 구조 막들의 세로 열저항(층별 평균) × 평균 열 흐름 — 열이 막을 따라 옆으로 퍼지는 넓이(√(k_가로 × 두께 × 열저항))까지 넓혀서 계산. 각 펄스의 온도 변화는 이 위에 더해집니다. 반복률 · 점 지름(3단계에서 레이저 점을 정하지 않았을 때)은 아래에서 바꿉니다.'),
    h('div', { style: 'display:flex;gap:10px;align-items:center;margin-top:4px' },
      h('span', { class: 'small' }, '반복률 (MHz)'), h('input', { type: 'number', step: 1, min: 0.001, value: C.repMHz || 80, style: 'width:80px', onchange: e => { calcOf(app.P).repMHz = Math.max(0.001, +e.target.value || 80); app.changed('calc'); } }),
      h('span', { class: 'small' }, '점 지름 (nm)'), h('input', { type: 'number', step: 100, min: 100, value: C.heatSpot || 2000, disabled: C.spot > 0, style: 'width:90px', onchange: e => { calcOf(app.P).heatSpot = Math.max(100, +e.target.value || 2000); app.changed('calc'); } })));
}

function mapView(H) {
  const nt = H.nt, nz = H.nz, k0 = H.kTop || 0;
  // show the depth the heat reaches (rows where T ever exceeds 1 % of the maximum, plus a margin)
  let mx = 0, deep = 0;
  for (let k = k0; k < nz; k++) for (let t = 0; t < nt; t++) mx = Math.max(mx, H.prof[t * nz + k]);
  for (let k = k0; k < nz; k++) for (let t = 0; t < nt; t++) if (H.prof[t * nz + k] > 0.01 * mx) { deep = k; break; }
  const rows = Math.min(nz - k0, Math.max(Math.round(200 / H.dz), Math.ceil((deep - k0 + 1) * 1.3))), img = new Float32Array(rows * nt);
  for (let k = 0; k < rows; k++) for (let t = 0; t < nt; t++) img[k * nt + t] = H.prof[t * nz + k + k0];
  const cv = drawImage(h('canvas'), img, nt, rows, 'heat', [0, mx || 1], { hover: (t, k, v) => `${H.t[t].toFixed(H.t[t] < 10 ? 1 : 0)} ps · 깊이 ${((k + 0.5) * H.dz).toFixed(0)} nm · ${v.toPrecision(3)} K` });
  const l0 = Math.log10(Math.max(H.t[1], 1e-3)), l1 = Math.log10(H.t[nt - 1]);
  return h('div', {}, framed(cv, { cssW: 640, cssH: 300, x: { lo: l0, hi: l1, label: 'log₁₀ 시간 (ps) — 0 = 1 ps, 3 = 1 ns, 4 = 10 ns' }, y: { lo: 0, hi: rows * H.dz, label: '깊이 (nm)' } }),
    colorbar('heat', 0, mx || 1, '온도 상승 (K, 가로 평균)'));
}

function snapsView(H) {
  let mx = 0;
  for (const s of H.snaps) for (const v of s.T) mx = Math.max(mx, v);
  return h('div', {},
    h('div', { class: 'small', style: 'margin-top:14px;font-weight:600' }, '3D 온도 단면 (가운데 x–z, 같은 색 범위)'),
    h('div', { style: 'display:flex;gap:12px;flex-wrap:wrap' }, ...H.snaps.map(s => {
      const [nz, nx] = s.shape, k0 = H.kTop || 0, rows = Math.min(nz - k0, Math.round(1500 / H.dz)), img = new Float32Array(rows * nx);
      for (let k = 0; k < rows; k++) for (let i = 0; i < nx; i++) img[k * nx + i] = s.T[(k + k0) * nx + i];
      const cv = drawImage(h('canvas'), img, nx, rows, 'heat', [0, mx || 1], { hover: (i, k, v) => `깊이 ${((k + 0.5) * H.dz).toFixed(0)} nm · ${v.toPrecision(3)} K` });
      cv.style.cssText = `width:${Math.max(120, Math.min(220, nx * 4))}px;height:${Math.min(320, rows * 1.2)}px;image-rendering:pixelated;border:1px solid var(--line)`;
      return h('div', { class: 'small', style: 'text-align:center' }, cv, h('div', {}, s.t < 1000 ? `${s.t.toFixed(0)} ps` : `${(s.t / 1000).toFixed(1)} ns`));
    })),
    colorbar('heat', 0, mx || 1, '온도 상승 (K)'));
}

// thermoreflectance of structure w interpolated onto acoustic times (ps), or null
export function heatOn(app, w, t) {
  const H = app.res3heat?.[w];
  if (!H) return null;
  const out = new Float64Array(t.length);
  let j = 0;
  for (let i = 0; i < t.length; i++) {
    while (j < H.t.length - 2 && H.t[j + 1] < t[i]) j++;
    const f = Math.max(0, Math.min(1, (t[i] - H.t[j]) / ((H.t[j + 1] - H.t[j]) || 1)));
    out[i] = H.dR[j] + (H.dR[j + 1] - H.dR[j]) * f;
  }
  return out;
}
