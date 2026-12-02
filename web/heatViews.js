// Stage 3 heat: how the absorbed pump energy spreads and leaves the structure (phonon/heat.py via the server job
// 'heat'): thermoreflectance dR/R(t), heat left in the structure, top temperature, depth x time map, 3D sections.
// Results in app.res3heat.ref / .def ({ key, ... }), computed for the normal and (with a defect) the defect structure.
import { h, hashOf } from '/optic/web/core/util.js';
import { lineChart, drawImage, colorbar, SERIES } from '/optic/web/ui/plot.js';
import { framed } from './axes.js';
import { f32 } from './jobs.js';
import { calcOf, resultKey } from './settings.js';
import { download, csvColumns, dlButton, fileBase } from './export.js';
import { topMaps } from './topViews.js';

export const heatKey = (app, w) => { const C = calcOf(app.P); return hashOf([resultKey(app, w), C.heatEnd, C.rInt]); };
export function decodeHeat(x, grid, key) {
  if (!x) return null;
  const d = { ...x, key, grid, t: f32(x.t), dR: f32(x.dR), left: f32(x.left), top: f32(x.top), prof: f32(x.prof), cap: x.cap ? f32(x.cap) : null };
  d.snaps = (x.snaps || []).map(s => ({ t: s.t, shape: s.shape, T: f32(s.T) }));
  return d;
}
const fmtK = v => (v == null || !isFinite(v) ? '—' : (v < 1 ? v.toPrecision(2) : v.toFixed(v < 10 ? 1 : 0)) + ' K');
const at = (H, tp) => { let i = 0; while (i < H.t.length - 1 && H.t[i] < tp) i++; return i; };

export function heatView(app) {
  mapView.redraw = () => app.renderStage();
  const R = app.res3heat || {}, A = R.ref, B = R.def;
  if (!A) return h('div', { class: 'muted' }, '왼쪽 "열 (확산 · 열반사)"에서 열 계산을 실행하세요. 흡수된 발생 레이저 에너지가 퍼지고 구조 밖(기판)으로 빠져나가는 과정과 열반사 신호를 계산합니다.');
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
    snapsView(H),
    H.surf ? h('div', { class: 'small', style: 'margin-top:16px;font-weight:600' }, '위에서 본 윗면 온도 (시간)') : null,
    H.surf ? topMaps(app, { heat: H, grid: app.cell?.ref || { hx: 1, hy: 1 } }, () => app.renderStage(), ['T'], 'heatTop') : null,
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
  const C = calcOf(app.P), f = (C.repMHz || 80) * 1e6, d = (C.spotD || 2000) * 1e-9, w = d / 2;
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
    h('div', { class: 'small', style: 'font-weight:600;margin-bottom:4px' }, `반복 펄스로 쌓이는 열 (추정) — ${(f / 1e6).toFixed(0)} MHz, 점 지름 ${(d * 1e9).toFixed(0)} nm (3단계 레이저 점), 펄스 ${A.fluence ?? 1} mJ/cm²`),
    h('table', { class: 'kvt small' },
      h('tr', {}, ...['', '흡수 평균 전력', '기판으로 퍼짐', '막 열저항', '쌓인 평균 온도 상승', `다음 펄스 직전 윗면 (1펄스분)`].map(t => h('th', { style: 'text-align:left;padding:2px 8px' }, t))),
      rowOf(a, '정상'), b ? rowOf(b, '결함') : null),
    h('div', { class: 'small muted', style: 'margin-top:4px' }, '정상 상태 추정 (대략): 가우시안 점이 반무한 기판을 데우는 온도 + 구조 막들의 세로 열저항(층별 평균) × 평균 열 흐름 — 열이 막을 따라 옆으로 퍼지는 넓이(√(k_가로 × 두께 × 열저항))까지 넓혀서 계산. 각 펄스의 온도 변화는 이 위에 더해집니다. 반복률은 아래에서, 점 지름은 3단계 "레이저 점 (장비)"에서 바꿉니다.'),
    h('div', { style: 'display:flex;gap:10px;align-items:center;margin-top:4px' },
      h('span', { class: 'small' }, '반복률 (MHz)'), h('input', { type: 'number', step: 1, min: 0.001, value: C.repMHz || 80, style: 'width:80px', onchange: e => { calcOf(app.P).repMHz = Math.max(0.001, +e.target.value || 80); app.changed('calc'); } }),
      h('span', { class: 'small muted' }, `점 지름 ${(d * 1e9).toFixed(0)} nm — 3단계 "레이저 점 (장비)"`)));
}

// depth (rows from the top) that holds the heat: the deepest row where T ever exceeds 1 % of the maximum, x1.3
function reach(H) {
  const { nt, nz } = H, k0 = H.kTop || 0;
  let mx = 0, deep = k0;
  for (let k = k0; k < nz; k++) for (let t = 0; t < nt; t++) mx = Math.max(mx, H.prof[t * nz + k]);
  for (let k = k0; k < nz; k++) for (let t = 0; t < nt; t++) if (H.prof[t * nz + k] > 0.01 * mx) { deep = k; break; }
  return Math.min(nz - k0, Math.max(Math.round(100 / H.dz), Math.ceil((deep - k0 + 1) * 1.3)));
}
const tLabel = t => (t < 1000 ? `${t.toFixed(t < 10 ? 1 : 0)} ps` : `${(t / 1000).toFixed(t < 1e4 ? 2 : 1)} ns`);

// (1) T(z) at a few times, (2) depth holding 50 % / 90 % of the heat vs time with the sqrt(D t) guide, (3) the map
function mapView(H) {
  const { nt, nz } = H, k0 = H.kTop || 0, rows = reach(H), u = (mapView.u ??= { norm: true });
  const zs = Array.from({ length: rows }, (_, k) => (k + 0.5) * H.dz);
  const pick = [10, 100, 1000, H.tEnd].map(tp => at(H, tp)).filter((v, i, a) => a.indexOf(v) === i);
  const cols = ['#3b6fd8', '#22a06b', '#e0952a', '#d03b3b'];
  const prof = pick.map((ti, i) => ({ name: tLabel(H.t[ti]), color: cols[i % 4], xs: zs, ys: zs.map((_, k) => H.prof[ti * nz + k + k0]) }));
  const out = [
    h('div', { class: 'small', style: 'margin-top:16px;font-weight:600' }, '깊이별 온도 (가로 평균) — 시간이 지나며 열이 아래로 퍼지는 모습'),
    lineChart(prof, { height: 240, xlabel: '깊이 (nm)', ylabel: '온도 상승 (K)', legend: true })];
  if (H.cap) {
    const cap = H.cap, d50 = [], d90 = [], ts = [];
    for (let ti = 1; ti < nt; ti++) {
      let tot = 0; for (let k = 0; k < nz - k0; k++) tot += cap[k + k0] * H.prof[ti * nz + k + k0];
      if (!(tot > 0)) continue;
      let acc = 0, a50 = null, a90 = null;
      for (let k = 0; k < nz - k0; k++) { acc += cap[k + k0] * H.prof[ti * nz + k + k0]; if (a50 == null && acc >= 0.5 * tot) a50 = (k + 1) * H.dz; if (acc >= 0.9 * tot) { a90 = (k + 1) * H.dz; break; } }
      ts.push(H.t[ti]); d50.push(a50); d90.push(a90 ?? (nz - k0) * H.dz);
    }
    const ser = [{ name: '열의 50%가 들어 있는 깊이', color: '#e0952a', xs: ts, ys: d50 }, { name: '열의 90%가 들어 있는 깊이', color: '#d03b3b', xs: ts, ys: d90 }];
    if (H.Dtop) ser.push({ name: '확산 길이 √(D t) (맨 윗막 재료)', color: '#888', dash: true, xs: ts, ys: ts.map(t => Math.sqrt(H.Dtop * t * 1e-12) * 1e9) });
    out.push(h('div', { class: 'small', style: 'margin-top:16px;font-weight:600' }, '열이 퍼진 깊이 (구조 안 열 기준)'),
      lineChart(ser, { height: 220, xlabel: '시간 (ps, 로그 눈금)', ylabel: '깊이 (nm)', logX: true, legend: true }),
      h('div', { class: 'small muted' }, '점선(확산 길이)보다 곡선이 낮으면 아래 막(예: 산화막)이 열을 막고 있다는 뜻입니다. 90% 깊이가 구조 바닥에 닿으면 열이 기판으로 빠져나가기 시작합니다.'));
  }
  // map: depth (cropped) x log time; optionally each time scaled to its own maximum (shows how deep the heat goes)
  const img = new Float32Array(rows * nt);
  let mx = 0;
  for (let t = 0; t < nt; t++) {
    let m = 0; for (let k = 0; k < rows; k++) m = Math.max(m, H.prof[t * nz + k + k0]);
    for (let k = 0; k < rows; k++) { const v = H.prof[t * nz + k + k0]; img[k * nt + t] = u.norm ? (m > 0 ? v / m : 0) : v; mx = Math.max(mx, v); }
  }
  const rg = u.norm ? [0, 1] : [0, mx || 1];
  const cv = drawImage(h('canvas'), img, nt, rows, 'inferno', rg, { hover: (t, k, v) => `${tLabel(H.t[t])} · 깊이 ${((k + 0.5) * H.dz).toFixed(0)} nm · ${u.norm ? (100 * v).toFixed(0) + '% (그 시각 최대 대비)' : v.toPrecision(3) + ' K'}` });
  const l0 = Math.log10(Math.max(H.t[1], 1e-3)), l1 = Math.log10(H.t[nt - 1]);
  out.push(h('div', { class: 'small', style: 'margin-top:16px;font-weight:600;display:flex;gap:10px;align-items:center' }, '온도 지도 (가로 평균, 깊이 × 시간)',
    h('label', { class: 'small', style: 'font-weight:normal;display:inline-flex;gap:4px;align-items:center' },
      h('input', { type: 'checkbox', checked: u.norm, onchange: e => { u.norm = e.target.checked; mapView.redraw?.(); } }), '시각마다 그 시각 최대로 맞춤 (열이 닿은 깊이가 잘 보임)')),
    framed(cv, { cssW: 640, cssH: 260, x: { lo: l0, hi: l1, label: 'log₁₀ 시간 (ps) — 0 = 1 ps, 3 = 1 ns, 4 = 10 ns' }, y: { lo: 0, hi: rows * H.dz, label: '깊이 (nm)' } }),
    colorbar('inferno', rg[0], rg[1], u.norm ? '그 시각 최대 대비' : '온도 상승 (K)'));
  return h('div', {}, ...out);
}

// 3D sections (y-middle x-z), cropped to the heated depth, depth stretched, each with its own colour range
function snapsView(H) {
  if (!H.snaps.length) return h('div', { class: 'small muted', style: 'margin-top:14px' }, '3D 온도 단면은 "열 계산 3D"에서 나옵니다 (1D는 가로 평균만).');
  const k0 = H.kTop || 0, rows = reach(H);
  return h('div', {},
    h('div', { class: 'small', style: 'margin-top:16px;font-weight:600' }, `3D 온도 단면 (가운데 x–z, 열이 닿은 깊이 ${(rows * H.dz).toFixed(0)} nm까지, 깊이를 늘려 그림, 단면마다 자기 최고값에 색을 맞춤)`),
    h('div', { style: 'display:flex;gap:14px;flex-wrap:wrap' }, ...H.snaps.map(s => {
      const [nzS, nx] = s.shape, R = Math.min(rows, nzS - k0), img = new Float32Array(R * nx);
      let mx = 0;
      for (let k = 0; k < R; k++) for (let i = 0; i < nx; i++) mx = Math.max(mx, s.T[(k + k0) * nx + i]);
      // square-root colour scale: the heat sits in a few hot cells early on; sqrt keeps the warm surroundings visible
      for (let k = 0; k < R; k++) for (let i = 0; i < nx; i++) img[k * nx + i] = Math.sqrt(Math.max(0, s.T[(k + k0) * nx + i]) / (mx || 1));
      const cv = drawImage(h('canvas'), img, nx, R, 'inferno', [0, 1], { hover: (i, k, v) => `깊이 ${((k + 0.5) * H.dz).toFixed(0)} nm · ${(v * v * mx).toPrecision(3)} K` });
      cv.style.cssText = 'width:200px;height:200px;image-rendering:pixelated;border:1px solid var(--line)';
      return h('div', { class: 'small', style: 'text-align:center' }, cv, h('div', {}, `${tLabel(s.t)} · 최고 ${fmtK(mx)}`));
    })),
    h('div', { class: 'small muted' }, '밝을수록 뜨거움: 색 = √(온도 ÷ 그 단면 최고) — 작은 온도도 보이게 제곱근 눈금 (마우스를 올리면 실제 K). 세로는 깊이 0 ~ 위 표시 깊이, 가로는 셀 폭.'));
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
