// Stage 3 result views: optics maps, strain depth x time map (with down / up split), cross-section animation,
// measured signal (dR/R, surface motion, spectrum). Axes with ticks, dotted boundary / echo marks (toggles) and a
// depth axis on the signal chart come from axes.js and depthmodel.js.
import { h } from '/optic/web/core/util.js';
import { drawImage, lineChart, colorbar, SERIES } from '/optic/web/ui/plot.js';
import { framed, hline, polyline, chartOverlay, fkSplit } from './axes.js';
import { matProps } from './stageCell.js';
import { depthModel, trackPulse } from './depthmodel.js';
import { download, csvColumns, csvMatrix, dlButton, fileBase, mapGIF } from './export.js';
import { hasDefect, resultKey } from './settings.js';
import { heatOn } from './heatViews.js';
import { topView, topMaps, cscanSpot } from './topViews.js';
import { scatterEta, scatterAnim, metrics, judgeOpts, sensNote } from './compareViews.js';

// the defective structure's scattered wave (불량 − 정상) is shown inside the wave tabs, next to 정상 / 불량; the
// verdict, sweep, condition comparison and scan image are stage 4, heat stage 5
const TABS = [['optics', '빛 흡수 · 측정 감도'], ['eta', '음파 진행 (깊이 × 시간)'], ['anim', '음파 애니메이션'], ['dr', '측정 신호 (반사율 변화)'], ['top', '표면 움직임 (탑면)']];
const BOUND_C = '#e8a33a', ECHO_C = '#1baf7a';

export function renderCenter(app) {
  const el = document.getElementById('kCenter'); if (!el) return;
  const r = app.res3, u = app.ui, R = app.res3s || {};
  const cmpOn = hasDefect(app) || !!(R.ref?.r1 && R.def?.r1);
  u.calcTab ??= 'dr';
  if (u.calcTab === 'scat' || u.calcTab === 'scatAnim') { u.waveDiff = true; u.calcTab = u.calcTab === 'scat' ? 'eta' : 'anim'; }   // old tab names
  if (!TABS.some(([k]) => k === u.calcTab)) u.calcTab = 'dr';            // tabs that moved to stages 4 / 5
  const tb = ([k, l]) => h('button', { class: u.calcTab === k ? 'on' : '', onclick: () => { u.calcTab = k; renderCenter(app); } }, l);
  const tabs = h('div', { style: 'display:flex;gap:10px;flex-wrap:wrap;align-items:center;margin-bottom:10px' }, h('div', { class: 'seg' }, ...TABS.map(tb)));
  const redraw = () => { if (app.stage === 'calc') renderCenter(app); };
  if (u.calcTab === 'top') {
    // surface motion seen from the top: the normal structure and, when computed, the defective one next to it
    const r0 = R.ref?.r3 ? R.ref : R.def, rB = r0 === R.ref ? R.def : null;
    const src = { r3: r0?.r3, r3B: rB?.r3, grid: r0?.grid || app.cell?.ref, defName: '불량' };
    el.replaceChildren(h('div', { class: 'panel' }, tabs, topView(app, src, null, () => { if (app.stage === 'calc' && app.ui.calcTab === 'top') renderCenter(app); })));
    return;
  }
  // reference / defect: each keeps its own results; the single-structure views show one of them. The wave tabs
  // (depth x time, animation) also offer the defect's scattered wave: defect - normal, exact (computed in lockstep)
  const which = app.ui.which3 || 'ref', wave = u.calcTab === 'eta' || u.calcTab === 'anim';
  const diffOk = wave && !!(R.ref?.r1 && R.def?.r1), diff = diffOk && !!u.waveDiff;
  const whichBar = cmpOn && app.selectWhich && u.calcTab !== 'dr' ? h('div', { style: 'display:flex;gap:10px;align-items:center;margin-bottom:8px;flex-wrap:wrap' },
    h('span', { class: 'small' }, wave ? '보는 것' : '보는 구조'),
    h('div', { class: 'seg' }, ...[['ref', '정상'], ['def', '불량']].map(([k, l]) =>
      h('button', { class: !diff && which === k ? 'on' : '', onclick: () => { u.waveDiff = false; app.selectWhich(k); } }, l + (R[k] ? ' ✓' : ' (계산 안 함)'))),
      ...(wave ? [h('button', { class: diff ? 'on' : '', disabled: !diffOk, title: diffOk ? '불량 구조의 음파에서 정상 구조의 음파를 뺀 것 — 불량 때문에 새로 생긴 파동(불량 산란파)만 남습니다' : '정상 · 불량을 함께 계산하면 볼 수 있습니다',
        onclick: () => { u.waveDiff = true; renderCenter(app); } }, '불량 − 정상 (불량 산란파)')] : [])),
    h('span', { class: 'small muted' }, wave ? '정상 / 불량 = 전체 구조가 불량 또는 정상으로 가정, 불량 − 정상 = 불량과 정상간 신호 차이' : '✓ = 계산한 결과가 있음')) : null;
  if (diff) {
    el.replaceChildren(h('div', { class: 'panel' }, whichBar, tabs, u.calcTab === 'eta' ? scatterEta(app, redraw) : scatterAnim(app, redraw)));
    return;
  }
  if (!r) { el.replaceChildren(h('div', { class: 'panel' }, whichBar, tabs, h('div', { class: 'muted' }, which === 'def' ? '불량 구조는 아직 계산하지 않았습니다 — 왼쪽 1D 또는 3D 계산을 누르면 정상과 함께 계산합니다.' : '왼쪽에서 계산을 시작하세요. 걸리는 시간은 계산 버튼에 나옵니다 (광학 RCWA 포함).'))); return; }
  const body = u.calcTab === 'optics' ? opticsView(app, r) : u.calcTab === 'eta' ? etaView(app, r) : u.calcTab === 'anim' ? animView(app, r) : drView(app, r);
  el.replaceChildren(h('div', { class: 'panel' }, whichBar, tabs, body));
}

// --- shared: depth model and the dotted-line toggles ---------------------------------------------------------------
// Expected echoes / depth scale. Default: travel times measured on the computed pulse (the down-going pulse followed
// in the 1D result, trackPulse) - the short pump pulse is slower than the long-wavelength sound speed in a stack of
// thin layers. long = true: the long-wavelength model (sum of hz / v), shown on request as a grey line.
export function model(app, r, long = false) {
  const key = long ? '_dmL' : '_dm';
  if (!r[key]) {
    let zs = 0;
    const o = r.optics;
    if (o) { let bi = o.kSurf; for (let k = o.kSurf; k < o.nzPad; k++) if (o.dTprof[k] > o.dTprof[bi]) bi = k; zs = (bi - o.kSurf + 0.5) * r.grid.hz; }
    r[key] = depthModel(app, r.grid, zs, 300, long ? null : trackPulse(r.r1, zs));
  }
  return r[key];
}
const LONG_C = '#9a9a9a';
const shortLab = l => (l.startsWith('홀 바닥') ? '홀 바닥' : l);
const marksOf = u => (u.marks ??= { bounds: true, echo: true, echoLong: false });
export function marksBar(app, echo = true, redraw = () => renderCenter(app)) {
  const M = marksOf(app.ui);
  const cb = (k, label, color) => h('label', { class: 'small', style: `display:inline-flex;gap:4px;align-items:center;margin-right:12px;color:${color}` },
    h('input', { type: 'checkbox', checked: M[k], onchange: e => { M[k] = e.target.checked; redraw(); } }), label);
  return h('span', {}, cb('bounds', '경계 깊이 점선', BOUND_C), echo ? cb('echo', '예상 메아리 점선', ECHO_C) : null,
    echo ? h('label', { class: 'small', title: '층별 평균 음속(긴 파장 기준)으로 계산한 메아리 경로를 회색으로 함께 그립니다. 초록 선은 계산된 펄스의 실제 도착 시간으로 그린 것입니다 (얇은 막이 반복되는 구조에서는 짧은 펄스가 15%쯤 느림)', style: `display:inline-flex;gap:4px;align-items:center;margin-right:12px;color:${LONG_C}` },
      h('input', { type: 'checkbox', checked: !!M.echoLong, onchange: e => { M.echoLong = e.target.checked; redraw(); } }), '장파장 음속 선도') : null);
}
export function boundLines(app, r, g, X, Y, x0, x1, z0, z1) {
  if (!marksOf(app.ui).bounds) return;
  for (const b of model(app, r).bounds) if (b.z >= z0 && b.z <= z1) hline(g, X, Y, x0, x1, b.z, `${shortLab(b.label)} ${b.z.toFixed(0)} nm`, BOUND_C);
}
const centerWidth = () => Math.max(420, Math.min(1100, (document.getElementById('kCenter')?.clientWidth || 900) - 100));

// --- optics -----------------------------------------------------------------------------------------------------
function voidMask(g, kSurf, j) {
  // true where the padded row k at column i is void (air above the surface, open holes)
  const { nx, ny, nz, ids } = g;
  return (k, i) => { const kk = k - kSurf; if (kk < 0) return true; if (kk >= nz) return false; return ids[(kk * ny + j) * nx + i] === 0; };
}
// Structure overlay on a map: material colours blended in (opacity) and material boundaries drawn as dark pixels.
// idAt(k, i): material index of the grid (0 = void, m = grid.mats[m - 1]) at image row k, column i.
const rgbOf = c => [1, 3, 5].map(i => parseInt((c || '#999999').slice(i, i + 2), 16));
// structure overlay settings; the optics images keep their own (boundary lines only by default: a tinted overlay
// mixes the material colours into the absorption / sensitivity colours and hides their levels)
const structOf = (app, key = 'structOv') => (app.ui[key] ??= key === 'structOv' ? { on: true, alpha: 0.35, edges: true } : { on: true, alpha: 0, edges: true });
function structOverlay(app, mats, im, rows, cols, idAt, key) {
  const S = structOf(app, key);
  if (!S.on) return;
  const cols3 = [null, ...mats.map(m => rgbOf(app.P.materials.find(x => x.id === m)?.color))], a = S.alpha;
  const id = new Uint8Array(rows * cols);
  for (let k = 0; k < rows; k++) for (let i = 0; i < cols; i++) id[k * cols + i] = idAt(k, i);
  for (let k = 0; k < rows; k++) for (let i = 0; i < cols; i++) {
    const q = k * cols + i, m = id[q], o = 4 * q;
    if (m && a > 0) { const c = cols3[m]; for (let t = 0; t < 3; t++) im.data[o + t] = im.data[o + t] * (1 - a) + c[t] * a; }
    if (S.edges && ((k + 1 < rows && id[q + cols] !== m) || (i + 1 < cols && id[q + 1] !== m))) for (let t = 0; t < 3; t++) im.data[o + t] *= 0.45;
  }
}
// on / off, opacity, boundary lines, and a colour legend of the materials shown
export function structBar(app, mats, redraw, key) {
  const S = structOf(app, key);
  return h('span', { style: 'display:inline-flex;gap:8px;align-items:center;flex-wrap:wrap' },
    h('label', { class: 'small', style: 'display:inline-flex;gap:4px;align-items:center' },
      h('input', { type: 'checkbox', checked: S.on, onchange: e => { S.on = e.target.checked; redraw(); } }), '구조 겹쳐 보기'),
    S.on ? h('select', { title: '구조 색의 진하기', onchange: e => { S.alpha = +e.target.value; redraw(); } },
      ...[[0, '색 없이 (경계선만)'], [0.2, '연하게 20%'], [0.35, '35%'], [0.5, '50%'], [0.7, '진하게 70%']].map(([v, l]) => h('option', { value: v, selected: S.alpha === v }, l))) : null,
    S.on ? h('label', { class: 'small', style: 'display:inline-flex;gap:4px;align-items:center' },
      h('input', { type: 'checkbox', checked: S.edges, onchange: e => { S.edges = e.target.checked; redraw(); } }), '재료 경계선') : null,
    S.on ? h('span', { style: 'display:inline-flex;gap:8px;flex-wrap:wrap' }, ...mats.map(m => h('span', { class: 'small' },
      h('i', { style: `display:inline-block;width:9px;height:9px;border-radius:2px;margin-right:3px;background:${app.P.materials.find(x => x.id === m)?.color || '#999'}` }),
      app.P.materials.find(x => x.id === m)?.name || m))) : null);
}
function imageBlock(app, r, title, data, nx, cmap, range, kSurf, k1, bar, hover) {
  const g = r.grid, k0 = kSurf, rows = k1 - k0;
  const img = new Float32Array(rows * nx);
  for (let k = 0; k < rows; k++) for (let i = 0; i < nx; i++) img[k * nx + i] = data[(k + k0) * nx + i];
  const cv = drawImage(h('canvas'), img, nx, rows, cmap, range, { hover: (i, k, v) => hover(i, k + k0, v) });
  const vm = voidMask(g, kSurf, Math.floor(g.ny / 2)), ctx = cv.getContext('2d'), im = ctx.getImageData(0, 0, nx, rows);
  for (let k = 0; k < rows; k++) for (let i = 0; i < nx; i++) if (vm(k + k0, i)) { const o = 4 * (k * nx + i); im.data[o] = im.data[o + 1] = im.data[o + 2] = 190; }
  const jm = Math.floor(g.ny / 2);
  structOverlay(app, g.mats, im, rows, nx, (k, i) => { const kk = Math.min(g.nz - 1, k + k0 - kSurf); return kk < 0 ? 0 : g.ids[(kk * g.ny + jm) * g.nx + i]; }, 'optStruct');
  ctx.putImageData(im, 0, 0);
  const W = nx * g.hx, D = rows * g.hz;
  const fr = framed(cv, { cssW: 260, cssH: Math.min(520, Math.max(260, rows * 1.8)), x: { lo: 0, hi: W, label: 'x (nm)' }, y: { lo: 0, hi: D, label: '깊이 (nm)' },
    overlay: (gg, X, Y) => boundLines(app, r, gg, X, Y, 0, W, 0, D) });
  return h('div', {}, h('div', { class: 'small', style: 'margin-bottom:4px;max-width:330px' }, title), fr, bar);
}
function sectionCSV(o, data, g) {
  const xs = Array.from({ length: o.nx }, (_, i) => (i + 0.5) * g.hx), zs = [];
  for (let k = o.kSurf; k < o.nzPad; k++) zs.push((k - o.kSurf + 0.5) * g.hz);
  return csvMatrix('깊이 (nm) \\ x (nm)', xs, zs, (r, c) => data[(r + o.kSurf) * o.nx + c]);
}
function opticsView(app, r) {
  const o = r.optics; if (!o) return h('div', { class: 'muted' }, '광학 맵이 아직 없습니다');
  const g = r.grid, dz = g.hz, ks = o.kSurf, u = app.ui, C = r.settings || app.P.phonon.calc;
  u.optDepth ??= Math.min(o.nzPad - ks, Math.round(1200 / dz));
  const k1 = Math.min(o.nzPad, ks + u.optDepth);
  const depth = k => ((k - ks + 0.5) * dz).toFixed(0);
  // colour levels: the light piles up in a few voxels (surface, edges), so a linear 0-1 scale leaves the rest black.
  // Scale to the 99.5th percentile of the shown depth (hot voxels saturate) and use a square-root or log scale.
  u.optScale ??= 'sqrt';
  const levels = arr => {
    const vals = [];
    for (let k = ks; k < k1; k++) for (let i = 0; i < o.nx; i++) { const v = arr[k * o.nx + i]; if (v > 0) vals.push(v); }
    vals.sort((a, b) => a - b);
    const m = vals.length ? vals[Math.floor(0.995 * (vals.length - 1))] || vals[vals.length - 1] : 1;
    const f = u.optScale === 'lin' ? x => x / m : u.optScale === 'log' ? x => (x > 0 ? Math.max(0, 1 + Math.log10(x / m) / 3) : 0) : x => Math.sqrt(Math.max(0, x) / m);
    const data = new Float32Array(arr.length);
    for (let j = 0; j < arr.length; j++) data[j] = Math.min(1, f(arr[j]));
    const label = u.optScale === 'lin' ? `선형, 1 = ${m.toPrecision(2)}` : u.optScale === 'log' ? `로그 1000배, 1 = ${m.toPrecision(2)}` : `제곱근, 1 = ${m.toPrecision(2)}`;
    return { data, label };
  };
  const TA = levels(o.dTsec), TS = levels(o.sensSec);
  const prof = (arr, name, color) => {
    const xs = [], ys = [];
    for (let k = ks; k < k1; k++) { xs.push((k - ks + 0.5) * dz); ys.push(arr[k]); }
    return lineChart([{ name, color, xs, ys }], { height: 170, xlabel: '깊이 (nm)', ylabel: name, zeroFloor: true });
  };
  return h('div', {},
    h('div', { class: 'small muted', style: 'margin-bottom:8px' },
      `RCWA 계산 (발생 레이저 ${C.pump} nm, 측정 레이저 ${C.probe} nm, 수직 입사, s·p 평균) · 반사율 ${(100 * o.R).toFixed(1)}% · 흡수율 ${(100 * o.A).toFixed(1)}% (기판 포함)${o.fluence != null && o.dTpeak != null ? ` · 펄스 ${o.fluence} mJ/cm²에서 온도 상승: 흡수된 곳 평균 약 ${fmtK(o.dTmean)}, 국소 최고 ${fmtK(o.dTpeak)} (모서리 등 한 칸, 열 확산 전)` : ''}${o.buried ? ` · 깊이 창: 위 ${o.buried.over.toFixed(0)} nm는 ${o.buried.mat} 덮개층 — 윗면 투과 ${(100 * o.buried.T).toFixed(0)}% × 덮개층 흡수 후 ${(100 * o.buried.att).toFixed(0)}% → 발생 레이저 ${(100 * o.buried.pump).toFixed(0)}% 도달, 측정 신호는 윗면 반사(${(100 * o.buried.Rtop).toFixed(0)}%)에 묻혀 ×${(o.buriedProbe || o.buried).det.toFixed(2)} (깊이 눈금은 창 윗면 기준)` : ''} · 회색 = 빈 공간 (홀·공기) · 단면은 가로를 늘려 그림 (눈금은 실제 nm)`),
    h('div', { style: 'display:flex;gap:16px;align-items:center;flex-wrap:wrap;margin-bottom:6px' },
      h('div', { class: 'field', style: 'width:260px;margin:0' }, h('label', {}, `표시 깊이 ${(u.optDepth * dz).toFixed(0)} nm`),
        h('input', { type: 'range', min: 20, max: o.nzPad - ks, value: u.optDepth, oninput: e => { u.optDepth = +e.target.value; renderCenter(app); } })),
      h('span', { class: 'small', style: 'display:inline-flex;gap:6px;align-items:center' }, '색 눈금',
        h('div', { class: 'seg' }, ...[['sqrt', '제곱근'], ['log', '로그'], ['lin', '선형']].map(([k, l]) =>
          h('button', { class: u.optScale === k ? 'on' : '', title: { sqrt: '약한 곳도 보이게 (기본)', log: '최대의 1/1000까지 보임 — 빛이 얼마나 깊이 들어가는지', lin: '값 그대로 (강한 곳만 보임)' }[k], onclick: () => { u.optScale = k; renderCenter(app); } }, l)))),
      marksBar(app, false),
      structBar(app, g.mats, () => renderCenter(app), 'optStruct'),
      h('span', { style: 'display:inline-flex;gap:6px' },
        dlButton('CSV: 깊이 분포', '깊이별 음파 발생량(가로 평균 ΔT)과 측정 감도(가로 합)', () => {
          const z = [], a = [], b = [];
          for (let k = ks; k < o.nzPad; k++) { z.push((k - ks + 0.5) * dz); a.push(o.dTprof[k]); b.push(o.sensProf[k]); }
          download(`${fileBase(app)}_빛흡수_깊이분포.csv`, csvColumns([['깊이 (nm)', z], ['음파 발생량 (가로 평균 ΔT, 최대 1)', a], ['측정 감도 (가로 합, 최대 1)', b]]));
        }),
        dlButton('CSV: 흡수 단면', '발생 레이저 흡수(ΔT) 세로 단면 (행 = 깊이, 열 = x)', () => download(`${fileBase(app)}_흡수단면.csv`, sectionCSV(o, o.dTsec, g))),
        dlButton('CSV: 감도 단면', '측정 감도 세로 단면 (행 = 깊이, 열 = x)', () => download(`${fileBase(app)}_감도단면.csv`, sectionCSV(o, o.sensSec, g))))),
    h('div', { style: 'display:flex;gap:22px;flex-wrap:wrap;align-items:flex-start' },
      imageBlock(app, r, '음파가 생기는 곳 — 발생 레이저 흡수 (ΔT)', TA.data, o.nx, 'inferno', [0, 1], ks, k1,
        colorbar('inferno', 0, 1, `온도 상승 (${TA.label})`), (i, k) => `깊이 ${depth(k)} nm · 온도 상승 ${o.dTsec[k * o.nx + i].toFixed(3)} (최대 1 기준)`),
      imageBlock(app, r, '측정 레이저가 보는 곳 — 측정 감도', TS.data, o.nx, 'inferno', [0, 1], ks, k1,
        colorbar('inferno', 0, 1, `감도 (${TS.label})`), (i, k) => `깊이 ${depth(k)} nm · 측정 감도 ${o.sensSec[k * o.nx + i].toFixed(3)} (최대 1 기준, 이 위치의 변형이 반사율을 얼마나 바꾸는지)`),
      h('div', { style: 'flex:1;min-width:320px' },
        prof(o.dTprof, '깊이별 음파 발생량 (가로 평균 온도 상승)', SERIES[1]),
        prof(o.sensProf, '깊이별 측정 감도 (가로 합)', SERIES[0]),
        sensNote(app, o))),
    h('div', { class: 'small', style: 'margin-top:16px;font-weight:600' }, '위에서 본 모습 (깊이 방향 합)'),
    topMaps(app, { optics: o, grid: g }, () => renderCenter(app), ['q', 's', 'R'], 'optTop'),
    h('div', { class: 'small muted', style: 'margin-top:6px' }, '발생 레이저가 표면 근처에서만 흡수되면 음파도 표면에서만 생기므로, 깊은 곳의 불량은 음파가 내려갔다 돌아오는 메아리(에코)로만 보입니다. 측정 감도가 깊은 곳까지 있으면(투명한 막) 음파가 그 막을 지나가는 동안 반사율이 일정한 주기로 출렁이는 신호(브릴루앙 진동)로도 보입니다.'));
}

// --- strain depth x time ----------------------------------------------------------------------------------------
const pick = (r, u) => (u.calcDim === '1d' || !r.r3 ? r.r1 : r.r3);
function dimSeg(app, r) {
  const u = app.ui;
  return r.r3 ? h('div', { class: 'seg' }, ...[['3d', '3D 계산 결과'], ['1d', '1D 계산 결과']].map(([k, l]) =>
    h('button', { class: (pick(r, u) === r.r3 ? '3d' : '1d') === k ? 'on' : '', onclick: () => { u.calcDim = k; renderCenter(app); } }, l))) : h('span', { class: 'small muted' }, r.r1 ? '1D 계산 결과 (3D는 아직 없음)' : '');
}
// --- reading aids of the wave map -------------------------------------------------------------------------------
// Per grid row: material area fractions, laterally averaged (Voigt) density / modulus -> impedance Z = rho v (MRayl).
const SVGNS = 'http://www.w3.org/2000/svg';
const svgEl = (tag, attrs = {}, text) => { const e = document.createElementNS(SVGNS, tag); for (const [k, v] of Object.entries(attrs)) e.setAttribute(k, v); if (text != null) e.textContent = text; return e; };
function rowsInfo(app, g) {
  if (g._rows3) return g._rows3;
  const { nx, ny, nz, ids, mats } = g, n = nx * ny, P = mats.map(m => matProps(app, m) || { rho: 2300, vL: 6000 });
  const out = [];
  for (let k = 0; k < nz; k++) {
    const cnt = new Array(mats.length + 1).fill(0);
    for (let q = 0; q < n; q++) cnt[ids[k * n + q]]++;
    let rho = 0, M = 0;
    for (let m = 1; m <= mats.length; m++) { const f = cnt[m] / n; rho += f * P[m - 1].rho; M += f * P[m - 1].rho * P[m - 1].vL ** 2; }
    out.push({ f: cnt.map(c => c / n), Z: rho > 0 ? Math.sqrt(M * rho) / 1e6 : 0, M });
  }
  return (g._rows3 = out);
}
// runs of rows with the same composition (fractions rounded to 5 %), coloured by the blend of the material colours
function layerRuns(app, g) {
  const rows = rowsInfo(app, g), runs = [], key = r => r.f.map(x => Math.round(x * 20)).join(',');
  for (let k = 0; k < rows.length; k++) {
    if (runs.length && runs[runs.length - 1].key === key(rows[k])) { runs[runs.length - 1].k1 = k + 1; continue; }
    runs.push({ k0: k, k1: k + 1, key: key(rows[k]), f: rows[k].f, Z: rows[k].Z });
  }
  for (const r of runs) {
    let c = [0, 0, 0];
    r.f.forEach((x, m) => { const col = m === 0 ? [215, 215, 215] : rgbOf(app.P.materials.find(q => q.id === g.mats[m - 1])?.color); for (let t = 0; t < 3; t++) c[t] += x * col[t]; });
    r.color = `rgb(${c.map(Math.round).join(',')})`;
    const name = m => (m === 0 ? '빈 공간' : app.P.materials.find(q => q.id === g.mats[m - 1])?.name || g.mats[m - 1]);
    r.title = `${(r.k0 * g.hz).toFixed(0)}–${(r.k1 * g.hz).toFixed(0)} nm: ${r.f.map((x, m) => [x, m]).filter(([x]) => x > 0.01).sort((a, b) => b[0] - a[0]).map(([x, m]) => `${name(m)} ${(100 * x).toFixed(0)}%`).join(', ')} · Z ${r.Z.toFixed(1)} MRayl`;
  }
  return runs;
}
// amplitude reflection at depth z (rows above / below, laterally averaged impedances)
function reflAt(app, g, z) {
  const rows = rowsInfo(app, g), k = Math.round(z / g.hz);
  if (k <= 0 || k >= rows.length) return null;
  const Z1 = rows[k - 1].Z, Z2 = rows[k].Z;
  return Z1 + Z2 > 0 ? (Z2 - Z1) / (Z2 + Z1) : null;
}
// the strip left of the wave map: material layers and the probe's sensitivity, on the same depth axis
function depthStrip(app, r, D, cssH, T = 6, B = 34) {
  const g = r.grid, runs = layerRuns(app, g), o = r.optics, W = 44;
  const svg = svgEl('svg', { width: W, height: T + cssH + B, style: 'flex:none' });
  const Y = z => T + z / D * cssH;
  for (const run of runs) {
    const y0 = Y(run.k0 * g.hz); if (y0 > T + cssH) break;
    const rect = svgEl('rect', { x: 2, y: y0, width: 20, height: Math.max(0.5, Math.min(T + cssH, Y(run.k1 * g.hz)) - y0), fill: run.color });
    rect.append(svgEl('title', {}, run.title)); svg.append(rect);
  }
  if (o?.sensProf) {
    let mx = 0; for (let k = o.kSurf; k < o.nzPad; k++) mx = Math.max(mx, Math.abs(o.sensProf[k]));
    for (let k = o.kSurf; k < o.nzPad; k++) {
      const z = (k - o.kSurf) * g.hz; if (z > D) break;
      const a = mx ? Math.abs(o.sensProf[k]) / mx : 0;
      if (a > 0.01) { const rc = svgEl('rect', { x: 25, y: Y(z), width: 8, height: Math.max(0.5, g.hz / D * cssH), fill: '#8a4fd8', 'fill-opacity': Math.min(1, 0.15 + 0.85 * a) }); rc.append(svgEl('title', {}, `측정 감도 ${(100 * a).toFixed(0)}% (깊이 ${z.toFixed(0)} nm)`)); svg.append(rc); }
    }
  }
  svg.append(svgEl('text', { x: 12, y: T + cssH + 13, 'text-anchor': 'middle', 'font-size': 9, fill: 'var(--muted,#888)' }, '재료'));
  svg.append(svgEl('text', { x: 30, y: T + cssH + 24, 'text-anchor': 'middle', 'font-size': 9, fill: '#8a4fd8' }, '감도'));
  return svg;
}
// pulse strength with depth: the largest down-going strain at each depth (f-k split) times sqrt(modulus) - the
// square root of the strain energy density, so a soft layer (larger strain for the same wave) does not look stronger
// - relative to the source depth
function pulseStrength(app, r, R, zs) {
  const { etaNt: nt, etaNz: nzp, kSurf: ks, dz } = R, nz = nzp - ks, rows = rowsInfo(app, r.grid), Mlast = rows[rows.length - 1]?.M || 1;
  R._fk ??= fkSplit(R.eta, nt, nzp);
  const D = R._fk.down, amp = new Float64Array(nz);
  for (let k = 0; k < nz; k++) { let m = 0; for (let t = 0; t < nt; t++) m = Math.max(m, Math.abs(D[t * nzp + k + ks])); amp[k] = m * Math.sqrt((rows[k] || {}).M || Mlast); }
  const k0 = Math.max(0, Math.min(nz - 1, Math.round(zs / dz - 0.5)));
  let a0 = 0; for (let k = k0; k < Math.min(nz, k0 + 4); k++) a0 = Math.max(a0, amp[k]);
  return { amp, a0: a0 || 1, k0 };
}

function etaView(app, r) {
  const u = app.ui, R = pick(r, u); if (!R) return h('div', { class: 'muted' }, 'FDTD 결과가 아직 없습니다');
  const { etaNt: nt, etaNz: nzp, kSurf: ks, dz } = R, nz = nzp - ks;
  u.etaDir ??= 'all';
  let src = R.eta;
  if (u.etaDir !== 'all') { R._fk ??= fkSplit(R.eta, nt, nzp); src = R._fk[u.etaDir]; }
  const img = new Float32Array(nz * nt);
  for (let k = 0; k < nz; k++) for (let t = 0; t < nt; t++) img[k * nt + t] = src[t * nzp + k + ks];
  const sorted = Float32Array.from(img, Math.abs).sort(), m = sorted[Math.floor(sorted.length * 0.995)] || 1;
  const cv = drawImage(h('canvas'), img, nt, nz, 'div', [-m, m], { hover: (t, k, v) => `시간 ${(R.etaT0 + t * R.etaDt).toFixed(0)} ps · 깊이 ${((k + 0.5) * dz).toFixed(0)} nm · 변형 ${v.toExponential(2)}` });
  const T1 = R.etaT0 + (nt - 1) * R.etaDt, D = nz * dz, dm = model(app, r), M = marksOf(u);
  u.etaSig ??= true;
  const cssW = centerWidth() - 44, cssH = 430;
  const fr = framed(cv, { cssW, cssH, x: { lo: R.etaT0, hi: T1, label: '시간 (ps)' }, y: { lo: 0, hi: D, label: '깊이 (nm)' },
    overlay: (g, X, Y, box) => {
      boundLines(app, r, g, X, Y, R.etaT0, T1, 0, D);
      // reflection / transmission (energy) at the main boundaries, from the laterally averaged impedances
      for (const b of dm.bounds) {
        const rr = reflAt(app, r.grid, b.z); if (rr == null || b.z > D) continue;
        g.append(svgEl('text', { x: X(R.etaT0) + 4, y: Y(b.z) - 3, 'font-size': 10, fill: BOUND_C, style: 'paint-order:stroke;stroke:var(--surface,#fff);stroke-width:3px' },
          `반사 ${(100 * rr * rr).toFixed(rr * rr < 0.01 ? 1 : 0)}% · 투과 ${(100 * (1 - rr * rr)).toFixed(0)}% (에너지, 진폭 ${rr >= 0 ? '+' : '−'}${Math.abs(100 * rr).toFixed(0)}%)`));
      }
      if (!M.echo) return;
      for (const b of dm.bounds.filter(b => b.z > dm.zs + dz)) {
        const pts = dm.path(b).filter(([t]) => t <= T1).map(([t, z]) => [X(t), Y(z)]);
        polyline(g, pts, ECHO_C, pts.length > 40 ? `${shortLab(b.label)} 메아리` : null);
      }
      if (dm.zs > 0.3 * D) polyline(g, dm.upDirect().filter(([t]) => t <= T1).map(([t, z]) => [X(t), Y(z)]), ECHO_C, '위로 가는 직접파');
      if (M.echoLong) { const dl = model(app, r, true); for (const b of dl.bounds.filter(b => b.z > dl.zs + dz)) polyline(g, dl.path(b).filter(([t]) => t <= T1).map(([t, z]) => [X(t), Y(z)]), LONG_C); }
    } });
  return h('div', {},
    h('div', { style: 'display:flex;gap:12px;align-items:center;flex-wrap:wrap;margin-bottom:6px' }, dimSeg(app, r),
      h('div', { class: 'seg' }, ...[['all', '전체'], ['down', '내려가는 파'], ['up', '올라오는 파']].map(([k, l]) =>
        h('button', { class: u.etaDir === k ? 'on' : '', title: k === 'all' ? '' : '깊이 × 시간 그림을 2차원 주파수 분해(f–k)해서 줄의 기울기 방향으로 나눕니다. 움직이지 않는 성분(데워진 막의 정적 팽창)은 빠집니다', onclick: () => { u.etaDir = k; renderCenter(app); } }, l))),
      marksBar(app),
      h('label', { class: 'small', style: 'display:inline-flex;gap:4px;align-items:center;color:#2a5bd7', title: '같은 시간축으로 측정 신호를 그림 바로 아래에 그립니다' },
        h('input', { type: 'checkbox', checked: u.etaSig, onchange: e => { u.etaSig = e.target.checked; renderCenter(app); } }), '측정 신호 같이 보기'),
      dlButton('CSV: 깊이 × 시간', '지금 보이는 성분(전체 / 내려가는 파 / 올라오는 파)의 가로 평균 변형 η_zz (행 = 깊이, 열 = 시간)', () => {
        const ts = Array.from({ length: nt }, (_, i) => R.etaT0 + i * R.etaDt), zs = Array.from({ length: nz }, (_, k) => (k + 0.5) * dz);
        download(`${fileBase(app)}_음파진행_${{ all: '전체', down: '내려가는파', up: '올라오는파' }[u.etaDir]}_${R === r.r3 ? '3D' : '1D'}.csv`, csvMatrix('깊이 (nm) \\ 시간 (ps)', ts, zs, (k, t) => img[k * nt + t]));
      })),
    h('div', { class: 'small muted', style: 'margin-bottom:6px' }, '음파가 깊이 방향으로 어떻게 움직이는지 (가로 평균 변형 η_zz). 비스듬한 줄 = 내려가거나 올라오는 음파 펄스, 기울기 = 음속. 빨강 = 늘어남, 파랑 = 눌림. 초록 점선 = 음원 깊이에서 출발해 경계에서 반사되어 표면으로 돌아오는 예상 경로 (1D 계산에서 잰 펄스 도착 시간 기준; 회색 = 층별 평균 음속 기준).'),
    h('div', { style: 'display:flex;align-items:flex-start' }, depthStrip(app, r, D, cssH), fr),
    u.etaSig && R.dRac ? signalStrip(R, R.etaT0, T1, 44 + 48, cssW) : null,
    h('div', { class: 'small muted', style: 'margin:2px 0 4px' }, '왼쪽 띠: 재료(깊이별 막 · 빈 공간 비율, 마우스를 올리면 이름과 음향 임피던스) · 보라 띠: 측정 레이저 감도(진할수록 그 깊이의 변형이 신호에 크게 들어감). 경계 위 숫자: 그 경계에서 반사되는 / 지나가는 에너지 비율(가로 평균 임피던스 기준).'),
    colorbar('div', -m, m, r.optics?.fluence != null ? `변형 η_zz (펄스 ${r.optics.fluence} mJ/cm² 기준)` : '변형 η_zz (최대 온도 상승 1 K 기준)'),
    strengthView(app, r, R, dm));
}
// the measured signal under the wave map on the same time axis (left offset = strip + map margin): a peak = a wave
// reaching the sensitive depth near the surface
function signalStrip(R, lo, hi, left, cssW) {
  const H = 64, W = left + cssW + 8, svg = svgEl('svg', { width: W, height: H + 14, style: 'display:block;margin-top:2px' });
  const X = t => left + (t - lo) / (hi - lo || 1) * cssW;
  let m = 0; for (let i = 0; i < R.t.length; i++) if (R.t[i] > 20) m = Math.max(m, Math.abs(R.dRac[i]));
  const pts = [];
  for (let i = 0; i < R.t.length; i += 2) { if (R.t[i] > hi) break; const v = Math.max(-1, Math.min(1, R.dRac[i] / (m || 1))); pts.push(`${X(R.t[i]).toFixed(1)},${(H / 2 - v * H * 0.45).toFixed(1)}`); }
  svg.append(svgEl('rect', { x: left, y: 0, width: cssW, height: H, fill: 'none', stroke: 'var(--line,#ddd)' }));
  svg.append(svgEl('line', { x1: left, x2: left + cssW, y1: H / 2, y2: H / 2, stroke: 'var(--line,#ddd)' }));
  svg.append(svgEl('polyline', { points: pts.join(' '), fill: 'none', stroke: '#2a5bd7', 'stroke-width': 1.1 }));
  svg.append(svgEl('text', { x: left, y: H + 12, 'font-size': 10, fill: '#2a5bd7' }, '측정 신호 ΔR/R — 위 그림과 같은 시간축 (처음 20 ps 뺀 최대로 맞춤). 봉우리 = 음파가 표면 근처(보라 감도 띠)에 온 때'));
  return svg;
}
// pulse strength with depth and what comes back from each main boundary (rough budget)
function strengthView(app, r, R, dm) {
  const { amp, a0, k0 } = pulseStrength(app, r, R, dm.zs), dz = R.dz, nz = amp.length;
  const xs = [], ys = [];
  for (let k = k0; k < Math.min(nz, Math.round((dm.depth + 250) / dz)); k++) { xs.push((k + 0.5) * dz); ys.push(Math.max(1e-3, 100 * amp[k] / a0)); }   // not into the absorbing layer
  const rows = dm.bounds.filter(b => b.z > dm.zs + dz).map(b => {
    const k = Math.min(nz - 1, Math.round(b.z / dz)), A = amp[Math.max(k0, k - 2)] / a0, rr = reflAt(app, r.grid, b.z);
    return { b, A, rr, back: rr == null ? null : A * A * Math.abs(rr) };
  });
  const td = (x, st = '') => h('td', { class: 'mono', style: 'padding:3px 8px;' + st }, x);
  return h('div', { style: 'margin-top:14px' },
    h('div', { class: 'small', style: 'font-weight:600' }, `펄스가 내려가며 남는 세기 (${R === r.r3 ? '3D' : '1D'} 결과, 내려가는 파의 깊이별 최대 변형 × √탄성계수 = 에너지 기준 · 음원 깊이 = 100%)`),
    lineChart([{ name: '내려가는 펄스 세기 (%)', color: SERIES[0], xs, ys }], { height: 200, xlabel: '깊이 (nm)', ylabel: '남은 세기 (%, 로그)', logY: true, legend: false }),
    rows.length ? h('table', { class: 'kvt small', style: 'margin-top:4px' },
      h('tr', {}, ...['경계', '깊이', '그 깊이까지 남은 세기', '경계 반사 (진폭)', '표면에 돌아오는 메아리 (대략)'].map(t => h('th', { style: 'text-align:left;padding:3px 8px' }, t))),
      ...rows.map(x => h('tr', {}, h('td', { style: 'padding:3px 8px' }, shortLab(x.b.label)), td(`${x.b.z.toFixed(0)} nm`), td(`${(100 * x.A).toFixed(0)}%`),
        td(x.rr == null ? '—' : `${x.rr >= 0 ? '+' : '−'}${Math.abs(100 * x.rr).toFixed(0)}%`), td(x.back == null ? '—' : `${(100 * x.back).toPrecision(2)}%`)))) : null,
    h('div', { class: 'small muted', style: 'margin-top:4px' }, '남은 세기는 감쇠(재료 α₁₀₀ × 감쇠 배율), 지나온 경계들의 반사, 3D에서는 홀 · 구조에 의한 산란이 모두 줄인 결과입니다. 돌아오는 메아리 ≈ (남은 세기)² × |경계 반사| — 올라올 때도 같은 만큼 줄어든다고 본 대략값으로, 음원 근처 신호 대비 비율입니다. 1D와 3D를 바꿔 보면 홀 산란이 얼마나 줄이는지 보입니다.'));
}

// --- animation --------------------------------------------------------------------------------------------------
// With a frame store (3D runs since v3): any plane (x–z, y–z, x–y), any position, all / down / up parts, fetched
// from the server per plane. Without one: the embedded x–z middle section.
const i8 = b64 => { const s = atob(b64), u = new Int8Array(s.length); for (let i = 0; i < s.length; i++) u[i] = (s.charCodeAt(i) << 24) >> 24; return u; };
// slice values as floats (vals) plus the colour ranges: common (p997) and per frame (fp997)
function decodeSlice(d) {
  const q = d._q || i8(d.frames), vals = new Float32Array(q.length);
  if (d.enc === 'sqrt') for (let i = 0; i < q.length; i++) { const x = q[i] / 127; vals[i] = Math.sign(x) * x * x * d.scale; }
  else for (let i = 0; i < q.length; i++) vals[i] = q[i] / 127 * d.scale;
  const [nf, A, B] = d.shape;
  const p997 = d.p997 ?? d.scale, fp997 = d.fp997 ?? Array.from({ length: nf }, (_, f) => pctAbs(vals.subarray(f * A * B, (f + 1) * A * B), 0.997) || p997);
  return { ...d, vals, p997, fp997 };
}
function pctAbs(a, p) {
  const n = a.length, step = Math.max(1, Math.floor(n / 20000)), s = [];
  for (let i = 0; i < n; i += step) s.push(Math.abs(a[i]));
  s.sort((x, y) => x - y);
  return s[Math.min(s.length - 1, Math.floor(p * (s.length - 1)))] || 0;
}
function sliceOf(app, R, u, redraw) {
  const st = R.store;
  if (!st) return { legacy: true };
  const [, , nzS, nyS, nxS] = st.shape, ks = R.kSurf;
  u.animPlane ??= 'xz'; u.animComp ??= 'all';
  const posMax = u.animPlane === 'xz' ? nyS - 1 : u.animPlane === 'yz' ? nxS - 1 : nzS - 1;
  if (u.animPos == null || u.animPosPlane !== u.animPlane) {
    u.animPos = u.animPlane === 'xy' ? Math.min(nzS - 1, ks + Math.round(200 / st.hz)) : Math.floor((posMax + 1) / 2);
    u.animPosPlane = u.animPlane;
  }
  u.animPos = Math.max(0, Math.min(posMax, u.animPos));
  const key = `${st.id}|${u.animPlane}|${u.animPos}|${u.animComp}`;
  R._slices ??= {};
  if (!R._slices[key]) {
    R._slices[key] = { loading: true };
    fetch(`/api/slice?store=${st.id}&plane=${u.animPlane}&pos=${u.animPos}&comp=${u.animComp}&enc=sqrt`).then(r => r.json()).then(d => {
      R._slices[key] = d.error ? { error: d.error } : decodeSlice(d);
      redraw();
    }).catch(e => { console.error(e); R._slices[key] = { error: e.message }; try { redraw(); } catch {} });
  }
  return { key, posMax, d: R._slices[key], st };
}
export function animView(app, r, opts = {}) {
  const R = r.r3, u = opts.ui || app.ui, redraw = opts.redraw || (() => { if (app.stage === 'calc' && app.ui.calcTab === 'anim') renderCenter(app); });
  if (!R?.frames && !R?.store) return h('div', { class: 'muted' }, '음파 애니메이션은 3D 계산에서 나옵니다 — 왼쪽 "3D 계산 — 실제 형상"');
  const S = sliceOf(app, R, u, redraw), g = r.grid, ks = R.kSurf;
  u.animSpeed ??= 1;
  u.animDepth ??= Math.round(1500 / R.dz);
  // frames as (nf, A, B) with rows A (depth for x–z / y–z, y for x–y) and columns B, and the geometry of a pixel
  let nf, A, B, data, p997, fp997, hB, hA, plane = S.legacy ? 'xz' : u.animPlane, colLabel, rowLabel, isDepth, vm, ida, t;
  if (S.legacy) {
    [A, B] = R.frameShape; nf = R.frameT.length; t = R.frameT;
    R._legacy ??= decodeSlice({ frames: null, shape: [nf, A, B], scale: R.frameScale, _q: R.frames });
    ({ vals: data, p997, fp997 } = R._legacy);
    hB = g.hx; hA = R.dz; colLabel = 'x (nm)'; rowLabel = '깊이 (nm)'; isDepth = true;
    const j = Math.floor(g.ny / 2);
    vm = (k, i) => { const kk = k - ks; return kk < 0 || (kk < g.nz && g.ids[(kk * g.ny + j) * g.nx + i] === 0); };
    ida = (k, i) => { const kk = Math.min(g.nz - 1, k - ks); return kk < 0 ? 0 : g.ids[(kk * g.ny + j) * g.nx + i]; };
  } else {
    const d = S.d;
    if (!d || d.loading || d.error) return h('div', {}, animControls(app, R, S, null, u, redraw), h('div', { class: d?.error ? 'note err' : 'muted' }, d?.error ? '단면을 읽지 못했습니다: ' + d.error : '단면 불러오는 중…',
      d?.error ? h('button', { style: 'margin-left:8px', onclick: () => { delete R._slices[S.key]; redraw(); } }, '다시 시도') : null));
    [nf, A, B] = d.shape; data = d.vals; p997 = d.p997; fp997 = d.fp997; t = d.t;
    const s = S.st.stride;
    isDepth = plane !== 'xy';
    hA = isDepth ? d.hz : d.hy; hB = plane === 'yz' ? d.hy : d.hx;
    colLabel = plane === 'yz' ? 'y (nm)' : 'x (nm)'; rowLabel = isDepth ? '깊이 (nm)' : 'y (nm)';
    const at = (kk, jj, ii) => kk < 0 ? 0 : g.ids[(Math.min(g.nz - 1, kk) * g.ny + Math.min(g.ny - 1, jj)) * g.nx + Math.min(g.nx - 1, ii)];
    ida = plane === 'xz' ? (k, i) => at(k - ks, d.pos * s, i * s)
      : plane === 'yz' ? (k, j) => at(k - ks, j * s, d.pos * s)
        : (j, i) => at(d.pos - ks, j * s, i * s);
    vm = (k, i) => ida(k, i) === 0;
  }
  u.animF = Math.min(u.animF ?? 0, nf - 1);
  const k0 = isDepth ? ks : 0, k1 = isDepth ? Math.min(A, ks + u.animDepth) : A, rows = k1 - k0;
  const cv = h('canvas', { width: B, height: rows });
  const lab = h('b', { style: 'min-width:90px;display:inline-block' });
  // contrast: colour range common to all frames or per frame, a gain, linear or "small values emphasised" (sqrt)
  u.animRange ??= 'common'; u.animGain ??= 1; u.animMap ??= 'lin';
  const rangeOf = f => ((u.animRange === 'frame' ? fp997[f] : p997) || p997 || 1) / u.animGain;
  const mapv = (v, rg) => { const x = Math.max(-1, Math.min(1, v / rg)); return u.animMap === 'sqrt' ? Math.sign(x) * Math.sqrt(Math.abs(x)) : x; };
  const rangeTxt = h('span', { class: 'small muted' });
  const draw = f => {
    const fr = data.subarray(f * A * B, (f + 1) * A * B), img = new Float32Array(rows * B), rg = rangeOf(f);
    for (let k = 0; k < rows; k++) for (let i = 0; i < B; i++) img[k * B + i] = mapv(fr[(k + k0) * B + i], rg);
    drawImage(cv, img, B, rows, 'div', [-1, 1]);
    rangeTxt.textContent = `색 범위 ±${rg.toExponential(1)}`;
    const ctx = cv.getContext('2d'), im = ctx.getImageData(0, 0, B, rows);
    for (let k = 0; k < rows; k++) for (let i = 0; i < B; i++) if (vm(k + k0, i)) { const o = 4 * (k * B + i); im.data[o] = im.data[o + 1] = im.data[o + 2] = 70; }
    structOverlay(app, g.mats, im, rows, B, (k, i) => ida(k + k0, i));
    ctx.putImageData(im, 0, 0);
    lab.textContent = `t = ${t[f].toFixed(0)} ps`;
    if (sigCur) { const x = sigX(t[f]); sigCur.setAttribute('x1', x); sigCur.setAttribute('x2', x); }
  };
  // the measured signal under the picture (same structure), with a cursor at the frame's time
  let sigCur = null, sigX = () => 0, sigSvg = null;
  const SR = r.r3?.dRac ? r.r3 : null;
  if (SR) {
    const sw = 480, sh = 70, tmax = SR.t[SR.t.length - 1];
    sigX = tt => 30 + Math.max(0, Math.min(1, tt / tmax)) * (sw - 40);
    let m = 0; for (let i = 0; i < SR.t.length; i++) if (SR.t[i] > 20) m = Math.max(m, Math.abs(SR.dRac[i]));
    sigSvg = svgEl('svg', { width: sw, height: sh + 16, style: 'display:block;margin-top:4px' });
    const pts = []; for (let i = 0; i < SR.t.length; i += 2) { const v = Math.max(-1, Math.min(1, SR.dRac[i] / (m || 1))); pts.push(`${sigX(SR.t[i]).toFixed(1)},${(sh / 2 - v * sh * 0.45).toFixed(1)}`); }
    sigSvg.append(svgEl('line', { x1: 30, x2: sw - 10, y1: sh / 2, y2: sh / 2, stroke: 'var(--line,#ccc)' }));
    sigSvg.append(svgEl('polyline', { points: pts.join(' '), fill: 'none', stroke: '#2a5bd7', 'stroke-width': 1.1 }));
    sigCur = svgEl('line', { x1: 30, x2: 30, y1: 0, y2: sh, stroke: '#d03b3b', 'stroke-width': 1.5 });
    sigSvg.append(sigCur);
    sigSvg.append(svgEl('text', { x: 30, y: sh + 12, 'font-size': 10, fill: 'var(--muted,#888)' }, `측정 신호 ΔR/R (0–${tmax.toFixed(0)} ps) · 빨간 선 = 지금 프레임 시각 — 파동이 표면 근처에 올 때 봉우리`));
  }
  const W = B * hB, D = rows * hA;
  const cssW = isDepth ? Math.max(220, Math.min(480, B * 3)) : Math.min(480, Math.max(220, B * 5));
  const cssH = isDepth ? Math.min(560, Math.max(260, rows * 1.3)) : cssW * D / W;
  const fr = framed(cv, { cssW, cssH, x: { lo: 0, hi: W, label: colLabel }, y: { lo: 0, hi: D, label: rowLabel },
    overlay: isDepth ? (gg, X, Y) => boundLines(app, r, gg, X, Y, 0, W, 0, D) : null });
  const slider = h('input', { type: 'range', min: 0, max: nf - 1, value: u.animF, style: 'flex:1', oninput: e => { u.animF = +e.target.value; draw(u.animF); } });
  const go = f => { u.animF = (f + nf) % nf; slider.value = u.animF; draw(u.animF); };
  const play = h('button', {}, '재생');
  const stop = () => { if (u.animTimer) { clearInterval(u.animTimer); u.animTimer = null; } play.textContent = '재생'; };
  const start = () => {
    stop(); play.textContent = '멈춤';
    u.animTimer = setInterval(() => { if (!document.body.contains(cv)) { clearInterval(u.animTimer); u.animTimer = null; return; } go(u.animF + 1); }, 90 / u.animSpeed);
  };
  play.onclick = () => (u.animTimer ? stop() : start());
  if (u.animTimer) start();
  const speed = h('select', { title: '재생 속도', onchange: e => { u.animSpeed = +e.target.value; if (u.animTimer) start(); } },
    ...[0.25, 0.5, 1, 2, 4].map(s => h('option', { value: s, selected: u.animSpeed === s }, `×${s}`)));
  requestAnimationFrame(() => draw(u.animF));
  const compTxt = (opts.compNames || { all: '전체 변형', down: '내려가는 파만', up: '올라오는 파만' })[S.legacy ? 'all' : u.animComp];
  return h('div', {},
    animControls(app, R, S, nf, u, redraw),
    storageBar(app, R.store, redraw),
    h('div', { class: 'small muted', style: 'margin-bottom:6px' }, `${compTxt} (변형 η_zz: 빨강 = 늘어남, 파랑 = 눌림). 진한 회색 = 빈 공간 (공기·열린 홀). 프레임 간격 ${(t[1] - t[0] || 0).toFixed(0)} ps. 색이 너무 옅으면 아래 "대비"에서 프레임마다 범위 · 배율 · 작은 값 강조를 고르세요.${S.legacy ? ' 이 결과는 가운데 x–z 단면만 저장된 이전 형식입니다 — 3D를 다시 계산하면 단면 방향·위치·성분을 고를 수 있습니다.' : u.animComp !== 'all' ? ' 방향 분리는 수직 응력·속도로 나눈 근사입니다: 수직으로 진행하는 파에는 정확하고, 비스듬한 파·횡파는 일부 섞입니다. 움직이지 않는 열팽창 성분은 빠집니다.' : ''}`),
    h('div', { style: 'display:flex;flex-wrap:wrap;gap:6px;align-items:center;margin-bottom:6px;max-width:900px' },
      h('button', { title: '한 프레임 뒤로', onclick: () => { stop(); go(u.animF - 1); } }, '◀'), play,
      h('button', { title: '한 프레임 앞으로', onclick: () => { stop(); go(u.animF + 1); } }, '▶'),
      h('span', { class: 'small muted' }, '속도'), speed, slider, lab,
      dlButton('GIF 저장', '지금 단면 · 성분 · 표시 깊이의 모든 프레임을 GIF 애니메이션으로 저장 (축·시간 표시 포함)', () => {
        app.tray?.start('GIF 만드는 중', false);
        setTimeout(() => {
          try {
            const tag = opts.fileTag || '음파', planeTxt = { xz: 'xz', yz: 'yz', xy: 'xy' }[plane];
            const blob = mapGIF({ nf, rows, cols: B, val: (f, k, i) => (vm(k + k0, i) ? null : mapv(data[f * A * B + (k + k0) * B + i], rangeOf(f))),
              x: { lo: 0, hi: W, label: colLabel }, y: { lo: 0, hi: D, label: rowLabel }, imgW: Math.round(Math.max(cssW, 300)), imgH: Math.round(cssH * Math.max(cssW, 300) / cssW),
              title: f => `${compTxt} · t = ${t[f].toFixed(0)} ps`, legend: `빨강 늘어남 · 파랑 눌림 · ${u.animRange === 'frame' ? '프레임마다 범위' : `±${rangeOf(0).toExponential(1)}`}${u.animGain !== 1 ? ` · ×${u.animGain}` : ''}${u.animMap === 'sqrt' ? ' · 작은 값 강조' : ''}`, delayCs: Math.max(2, Math.round(9 / u.animSpeed)) });
            download(`${fileBase(app)}_${tag}_${planeTxt}_${S.legacy ? 'all' : u.animComp}.gif`, blob);
            app.tray?.done(`GIF 저장 · ${nf}프레임 · ${(blob.size / 1e6).toFixed(1)} MB`);
          } catch (e) { console.error(e); app.tray?.error('GIF를 만들지 못했습니다: ' + e.message); }
        }, 30);
      }),
      dlButton('CSV: 이 프레임', '지금 프레임의 단면 값 (빈 공간은 빈칸)', () => {
        const f = u.animF, cs = Array.from({ length: B }, (_, i) => (i + 0.5) * hB), rs = Array.from({ length: rows }, (_, k) => (k + (isDepth ? 0 : k0) + 0.5) * hA);
        download(`${fileBase(app)}_${opts.fileTag || '음파'}_${plane}_t${t[f].toFixed(0)}ps.csv`,
          csvMatrix(`${rowLabel} \\ ${colLabel}`, cs, rs, (k, i) => (vm(k + k0, i) ? null : data[f * A * B + (k + k0) * B + i])));
      })),
    h('div', { style: 'display:flex;gap:10px;align-items:center;flex-wrap:wrap;margin-bottom:6px' },
      h('span', { class: 'small' }, '대비'),
      h('div', { class: 'seg' }, ...[['common', '모든 프레임 같은 범위'], ['frame', '프레임마다 범위']].map(([k, l]) =>
        h('button', { class: u.animRange === k ? 'on' : '', title: k === 'frame' ? '프레임마다 그 프레임의 큰 값(99.7%)에 맞춥니다: 약해진 늦은 파동도 보이지만, 프레임끼리 색 세기를 비교할 수는 없습니다' : '모든 프레임에 같은 색 범위: 파동이 약해지는 것이 그대로 보입니다', onclick: () => { u.animRange = k; draw(u.animF); redraw(); } }, l))),
      h('span', { class: 'small' }, '배율'),
      h('select', { title: '색 범위를 이 배율만큼 좁힙니다 (큰 값은 포화)', onchange: e => { u.animGain = +e.target.value; draw(u.animF); } },
        ...[1, 2, 5, 10, 20, 50].map(g => h('option', { value: g, selected: u.animGain === g }, `×${g}`))),
      h('label', { class: 'small', style: 'display:inline-flex;gap:4px;align-items:center', title: '색 = 부호 × √(값 ÷ 범위): 작은 값이 더 진하게 보입니다 (색 세기가 값에 비례하지 않음)' },
        h('input', { type: 'checkbox', checked: u.animMap === 'sqrt', onchange: e => { u.animMap = e.target.checked ? 'sqrt' : 'lin'; draw(u.animF); } }), '작은 값 강조'),
      rangeTxt),
    isDepth ? h('div', { style: 'display:flex;gap:16px;align-items:center;flex-wrap:wrap;margin-bottom:6px' },
      h('div', { class: 'field', style: 'width:260px;margin:0' }, h('label', {}, `표시 깊이 ${(u.animDepth * R.dz).toFixed(0)} nm`),
        h('input', { type: 'range', min: 20, max: A - ks, value: u.animDepth, oninput: e => { u.animDepth = +e.target.value; redraw(); } })),
      marksBar(app, false, redraw)) : null,
    h('div', { style: 'margin-bottom:6px' }, structBar(app, g.mats, redraw)),
    fr, sigSvg);
}
// Animation storage: the server keeps only the latest 3D result of each stage (and what was kept explicitly).
const mb = b => (b < 1e9 ? `${(b / 1e6).toFixed(0)} MB` : `${(b / 1e9).toFixed(2)} GB`);
function storageBar(app, store, redraw) {
  if (!store?.id || !app.server?.caps) return null;
  const base = store.id.replace(/_[AB]$/, '');
  const st = app.storage;
  if (!st || Date.now() - st.at > 5000) {
    if (!app._storageLoading) {
      app._storageLoading = true;
      fetch('/api/storage').then(r => r.json()).then(d => { app.storage = { ...d, at: Date.now() }; app._storageLoading = false; redraw(); })
        .catch(() => { app._storageLoading = false; });
    }
    if (!st) return h('div', { class: 'small muted', style: 'margin-bottom:6px' }, '애니메이션 저장 확인 중…');
  }
  const kept = st.kept.find(k => k.id === base);
  const act = (path, body) => fetch(path, { method: 'POST', headers: { 'Content-Type': 'application/json' }, body: JSON.stringify(body || {}) })
    .then(() => { app.storage = null; redraw(); });
  const list = app.ui.storageList ? h('div', { class: 'small', style: 'margin:4px 0 8px;padding:6px 8px;border:1px solid var(--line);border-radius:8px' },
    st.kept.length ? st.kept.map(k => h('div', { style: 'display:flex;gap:8px;align-items:center;margin:2px 0' },
      h('span', { style: 'flex:1' }, `${k.label || k.id} · ${k.t ? new Date(k.t * 1000).toLocaleString() : ''} · ${mb(k.size)}`),
      h('button', { class: 'ghost small', onclick: () => { if (confirm(`보관한 애니메이션 "${k.label || k.id}"을(를) 지울까요? 되돌릴 수 없습니다.`)) act(`/api/store/${k.id}/delete`); } }, '삭제')))
      : h('span', { class: 'muted' }, '보관한 애니메이션이 없습니다')) : null;
  return h('div', {},
    h('div', { class: 'small', style: 'display:flex;gap:10px;align-items:center;flex-wrap:wrap;margin-bottom:6px' },
      kept ? h('span', {}, '✓ 이 결과는 보관됨 (자동으로 지우지 않음)') : h('button', { class: 'ghost small', title: '보관하지 않은 애니메이션은 새 3D 계산을 하거나 서버를 다시 켜면 지워집니다',
        onclick: () => act(`/api/store/${base}/keep`, { label: `${fileBase(app)} · ${opts3label(app)}` }) }, '이 결과 보관'),
      h('span', { class: 'muted' }, `애니메이션 저장: 지금 ${mb(st.used)} · 보관 ${st.kept.length}개 ${mb(st.keptBytes)}`),
      h('button', { class: 'ghost small', onclick: () => { app.ui.storageList = !app.ui.storageList; redraw(); } }, app.ui.storageList ? '보관 목록 닫기' : '보관 목록')),
    list);
}
const opts3label = app => { const C = app.P.phonon.calc || {}; return `${app.stage === 'insp' ? '단일 콘택' : '3단계'} ${C.pump}/${C.probe} nm ${C.tEnd} ps`; };

function animControls(app, R, S, nf, u, redraw) {
  if (S.legacy) return null;
  const st = S.st, ks = R.kSurf, plane = u.animPlane;
  const posLab = plane === 'xz' ? `y = ${((u.animPos + 0.5) * st.hy).toFixed(0)} nm` : plane === 'yz' ? `x = ${((u.animPos + 0.5) * st.hx).toFixed(0)} nm` : `깊이 = ${((u.animPos - ks + 0.5) * st.hz).toFixed(0)} nm`;
  return h('div', { style: 'display:flex;gap:12px;align-items:center;flex-wrap:wrap;margin-bottom:8px' },
    h('div', { class: 'seg' }, ...[['xz', '세로 x–z'], ['yz', '세로 y–z'], ['xy', '가로 x–y (깊이 고정)']].map(([k, l]) =>
      h('button', { class: plane === k ? 'on' : '', onclick: () => { u.animPlane = k; redraw(); } }, l))),
    h('div', { class: 'field', style: 'width:220px;margin:0' }, h('label', {}, `단면 위치 ${posLab}`),
      h('input', { type: 'range', min: plane === 'xy' ? ks : 0, max: S.posMax, value: u.animPos, onchange: e => { u.animPos = +e.target.value; redraw(); } })),
    h('div', { class: 'seg' }, ...[['all', '전체'], ['down', '내려가는 파'], ['up', '올라오는 파']].map(([k, l]) =>
      h('button', { class: u.animComp === k ? 'on' : '', onclick: () => { u.animComp = k; redraw(); } }, l))),
    st.stride > 1 ? h('span', { class: 'small muted' }, `저장 해상도: 가로 ${st.stride}칸마다 1칸`) : null);
}

// --- dR/R, displacement, spectrum ---------------------------------------------------------------------------------
// 1D / 3D / both selector (only the 1D label when there is no 3D result)
export function showSeg(has3d, show, set) {
  if (!has3d) return h('span', { class: 'small muted' }, '1D 계산 결과 (3D 결과 없음)');
  return h('div', { class: 'seg' }, ...[['3d', '3D 계산 결과'], ['1d', '1D 계산 결과'], ['both', '1D + 3D 같이 보기']].map(([k, l]) =>
    h('button', { class: show === k ? 'on' : '', onclick: () => set(k) }, l)));
}
// Amplitude spectrum of x(t) inside the time gate [t0, t1] (ps). Tukey window: flat (weight 1) over the gate except a
// cosine taper on `taper` of its length (half at each end), so the whole gate counts nearly equally - unlike a Hann
// window over the whole record, which weights the middle and all but removes both ends (the surface spike at the start
// and late echoes). Mean removed inside the gate. Returns [freqs (GHz), amplitude (x * ps), [t0, t1] used].
export function spectrum(t, x, { t0 = -Infinity, t1 = Infinity, fmax = 300, taper = 0.2 } = {}) {
  let i0 = 0, i1 = t.length - 1;
  while (i0 < i1 && t[i0] < t0) i0++;
  while (i1 > i0 && t[i1] > t1) i1--;
  const n = i1 - i0 + 1, dtp = t[1] - t[0], dt = dtp * 1e-12, nt = Math.max(1, Math.floor(taper * n / 2));
  const w = i => (i < nt ? 0.5 - 0.5 * Math.cos(Math.PI * i / nt) : i > n - 1 - nt ? 0.5 - 0.5 * Math.cos(Math.PI * (n - 1 - i) / nt) : 1);
  let mu = 0; for (let i = 0; i < n; i++) mu += x[i0 + i]; mu /= n;
  const v = Float64Array.from({ length: n }, (_, i) => (x[i0 + i] - mu) * w(i));
  const fs = [], A = [];
  for (let f = 1; f <= fmax; f += 1) {
    let re = 0, im = 0;
    const om = 2 * Math.PI * f * 1e9 * dt;
    for (let i = 0; i < n; i++) { re += v[i] * Math.cos(om * i); im -= v[i] * Math.sin(om * i); }
    fs.push(f); A.push(Math.hypot(re, im) * dtp);
  }
  return [fs, A, [t[i0], t[i1]]];
}
const fmtK = v => (v == null ? '—' : v < 1 ? v.toPrecision(2) + ' K' : v.toFixed(v < 10 ? 1 : 0) + ' K');
// y range of the series leaving out t < skip (the surface spike), padded; null when nothing is left
function zoomRange(sers, skip) {
  let lo = Infinity, hi = -Infinity;
  for (const s of sers) s.xs.forEach((x, i) => { if (x >= skip && isFinite(s.ys[i])) { lo = Math.min(lo, s.ys[i]); hi = Math.max(hi, s.ys[i]); } });
  if (!(hi > lo)) return null;
  const p = (hi - lo) * 0.08;
  return [lo - p, hi + p];
}
// a chart with a small title above it and room between charts (the legend chips sat right under the previous
// chart's x-axis label)
const titled = (title, el) => [h('div', { class: 'small', style: 'margin-top:18px;margin-bottom:2px;font-weight:600' }, title), el];
// how much of each 3D signal comes from the side walls moving sideways (rms of the acoustic part after `skip` ps)
function wallNote(runs, skip) {
  const rms = (R, y) => { let s = 0, n = 0; for (let i = 0; i < R.t.length; i++) if (R.t[i] >= (skip || 0)) { s += y[i] * y[i]; n++; } return Math.sqrt(s / (n || 1)); };
  const w = runs.filter(([R]) => R.dRwallac).map(([R, n]) => `${n} ${(100 * rms(R, R.dRwallac) / (rms(R, R.dRac) || 1)).toFixed(0)}%`);
  return w.length ? h('div', { class: 'small muted', style: 'margin-bottom:4px', title: '홀 · 트렌치의 옆벽이 좌우로 움직여 생기는 반사율 변화의 크기를 전체 음파 신호의 크기와 비교한 값입니다. 다른 원인과 서로 지워지기도 하므로 몫을 더해도 100%가 되지는 않습니다. 1D 계산에는 옆벽 움직임이 없습니다.' },
    `옆벽 움직임 포함 — 전체 신호 크기 대비 ${w.join(' · ')} ⓘ`) : null;
}

function drView(app, r) {
  const u = app.ui, raw = !!u.drRaw;
  if (!r.r1) return h('div', { class: 'muted' }, 'FDTD 결과가 아직 없습니다');
  // which profiles to show: both, 1D only, 3D only (3D choices only once a 3D result exists)
  u.drShow ??= '3d';               // one model at a time by default (3D when there is one); 1D + 3D on request
  const show = r.r3 ? u.drShow : '1d';
  // structures shown: normal / defect buttons above the charts (each on / off; both = comparison with the difference
  // chart); colours by structure, dashes for 1D
  const RR = app.res3s || {}, hasW = { ref: !!RR.ref?.r1, def: !!RR.def?.r1 };
  const sel = (u.drWhich ??= { ref: true, def: true });
  let on = ['ref', 'def'].filter(w => hasW[w] && sel[w]);
  if (!on.length) on = [hasW.ref ? 'ref' : 'def'];
  const canCmp = hasW.ref && hasW.def, cmp = on.length === 2;
  r = RR[on[0]] || r;
  let runs, diffs = [], cmpNote = null;
  {
    const COL = { ref: { '1d': SERIES[2], '3d': SERIES[0] }, def: { '1d': SERIES[1], '3d': SERIES[7] } };
    const dims = [...(show !== '3d' ? ['1d'] : []), ...(show !== '1d' ? ['3d'] : [])];
    runs = [];
    for (const dmn of dims) for (const [w, wn] of [['ref', '정상'], ['def', '불량']].filter(([w]) => on.includes(w))) {
      const R = RR[w][dmn === '1d' ? 'r1' : 'r3'];
      if (R) runs.push([R, `${wn} ${dmn === '1d' ? '1D' : '3D'}`, COL[w][dmn], dmn === '1d']);
    }
    if (cmp) {
      for (const dmn of dims) {
        const A = RR.ref[dmn === '1d' ? 'r1' : 'r3'], B = RR.def[dmn === '1d' ? 'r1' : 'r3'];
        if (A && B) diffs.push([A, B, dmn === '1d' ? '1D' : '3D', dmn === '1d']);
      }
      const sA = JSON.stringify(RR.ref.settings || {}), sB = JSON.stringify(RR.def.settings || {});
      if (sA !== sB) cmpNote = '정상과 불량을 서로 다른 측정 조건(파장·시간·감쇠·차수)으로 계산했습니다 — 같은 조건으로 다시 계산해야 비교가 의미 있습니다.';
      else if (RR.ref.key !== resultKey(app, 'ref') || RR.def.key !== resultKey(app, 'def')) cmpNote = '두 결과 중 지금 설정과 다른 이전 결과가 있습니다.';
      if (show === '3d' && !diffs.length) cmpNote = (cmpNote ? cmpNote + ' ' : '') + '3D 비교는 정상과 불량 모두 3D로 계산해야 합니다.';
    }
  }
  if (!runs.length) runs = [[r.r1, `${on[0] === 'def' ? '불량' : '정상'} 1D`, SERIES[1], true]];
  // thermoreflectance (heat tab results) added to the raw signal: what is actually measured
  const wOf = R => (R === RR.def?.r1 || R === RR.def?.r3 ? 'def' : R === RR.ref?.r1 || R === RR.ref?.r3 ? 'ref' : (app.ui.which3 || 'ref'));
  const withHeat = raw && u.drHeat && app.res3heat?.ref;
  const ser = key => runs.map(([R, n, c, d]) => {
    let ys = Array.from(R[key]);
    if (withHeat && key === 'dR') { const th = heatOn(app, wOf(R), R.t); if (th) { ys = ys.map((v, i) => v + th[i]); n += ' + 열반사'; } }
    return { name: n, color: c, dash: d, xs: Array.from(R.t), ys };
  });
  // defect minus normal on the normal's time grid (the two runs may use slightly different time steps)
  const interp = (t, T, Y) => { const out = new Float64Array(t.length); let j = 0; for (let i = 0; i < t.length; i++) { while (j < T.length - 2 && T[j + 1] < t[i]) j++; const f = Math.max(0, Math.min(1, (t[i] - T[j]) / ((T[j + 1] - T[j]) || 1))); out[i] = Y[j] + (Y[j + 1] - Y[j]) * f; } return out; };
  const key1 = raw ? 'dR' : 'dRac';
  const dser = diffs.map(([A, B, n, d]) => { const yb = interp(A.t, B.t, B[key1]); return { name: `${n} 불량 − 정상`, color: n === '3D' ? SERIES[7] : SERIES[1], dash: d, xs: Array.from(A.t), ys: Array.from(A[key1], (v, i) => yb[i] - v) }; });
  // zoom (leave the surface spike out of the y range) and the frequency gate: view settings
  u.drZoom ??= true; u.drSkip ??= 30; u.fGate ??= { t0: 30, t1: null };
  const skip = u.drZoom ? u.drSkip : -Infinity;
  const tEndR = Math.max(...runs.map(([R]) => R.t[R.t.length - 1]));
  const g0 = Math.max(0, u.fGate.t0 ?? 0), g1 = Math.min(tEndR, u.fGate.t1 ?? tEndR);
  const spRaw = runs.map(([R, n, c, d]) => { const [fs, A, gt] = spectrum(R.t, R.dRac, { t0: g0, t1: g1 }); return { name: n, color: c, dash: d, xs: fs, ys: A, gt }; });
  // defect minus normal, same gate; all curves on ONE scale (the largest curve = 1), so sizes compare
  for (const [A, B, n, d] of diffs) {
    const yb = interp(A.t, B.t, B.dRac), [fs, S, gt] = spectrum(A.t, Array.from(A.dRac, (v, i) => yb[i] - v), { t0: g0, t1: g1 });
    spRaw.push({ name: `${n} 불량 − 정상`, color: '#d03b3b', dash: d, xs: fs, ys: S, gt });
  }
  const spMax = Math.max(...spRaw.map(s => Math.max(...s.ys))) || 1;
  const sp = spRaw.map(s => ({ ...s, ys: s.ys.map(v => v / spMax) }));
  const gate = spRaw[0]?.gt || [g0, g1], gateTxt = `${gate[0].toFixed(0)}–${gate[1].toFixed(0)} ps`;
  const dm = model(app, r), M = marksOf(u);
  const x0 = Math.min(...runs.map(([R]) => R.t[0])), x1 = Math.max(...runs.map(([R]) => R.t[R.t.length - 1]));
  // top depth axis: auto = round trip for a shallow source, one-way for a deep one, off for laterally mixed structures
  u.drDepth ??= 'auto';
  const autoMode = dm.complex ? 'off' : dm.zs < 0.5 * dm.depth ? 'round' : 'oneway';
  const mode = u.drDepth === 'auto' ? autoMode : u.drDepth;
  const maxZ = dm.depth + 300;
  const top = mode === 'off' ? null : {
    label: mode === 'round' ? '메아리를 보낸 깊이 (nm, 왕복 · 첫 메아리 기준)' : '음파 펄스가 지나는 깊이 (nm, 편도)',
    ticks: (() => { const z1 = dm.timeToDepth(x1, mode) ?? maxZ, span = Math.abs(z1 - (mode === 'round' ? dm.zs : dm.zs < 0.5 * dm.depth ? dm.zs : 0)) || maxZ;
      const step = [50, 100, 200, 250, 500, 1000].find(s => span / s <= 8) || 1000, out = []; for (let z = 0; z <= maxZ; z += step) out.push(z); return out; })(),
    toX: z => dm.depthToTime(z, mode) };
  let vlines = M.echo ? dm.echoes.map(e => ({ x: e.t, label: `${shortLab(e.label)}에서 반사`, color: ECHO_C })) : [];
  if (cmp && M.echo) {     // echoes that exist only in the defect structure (e.g. the shallower hole bottom), in red
    const dA = model(app, RR.ref).echoes, dB = model(app, RR.def).echoes;
    vlines = [...dA.map(e => ({ x: e.t, label: `정상 ${shortLab(e.label)}에서 반사`, color: ECHO_C })),
      ...dB.filter(e => !dA.some(a => Math.abs(a.t - e.t) < 2)).map(e => ({ x: e.t, label: `불량 ${shortLab(e.label)}에서 반사`, color: '#d03b3b' }))];
  }
  if (M.echo && M.echoLong) vlines = [...vlines, ...model(app, r, true).echoes.map(e => ({ x: e.t, label: '', color: LONG_C }))];
  const band = { x0: gate[0], x1: gate[1], color: 'rgba(120,120,220,.10)' };
  const s1 = ser(raw ? 'dR' : 'dRac'), s2 = ser(raw ? 'us' : 'usac');
  const ch1 = chartOverlay(lineChart(s1, { height: 260, xlabel: '시간 (ps)', ylabel: '반사율 변화 ΔR/R (상대)', legend: true, yRange: zoomRange(s1, skip), xband: band }), { x0, x1, vlines, topAxis: top });
  const ch2 = chartOverlay(lineChart(s2, { height: 200, xlabel: '시간 (ps)', ylabel: '표면 움직임 (pm)', legend: true, yRange: zoomRange(s2, skip) }), { x0, x1, vlines });
  // the verdict's time window (stage-3 "판정 기준"), on the difference chart
  let jv = [];
  if (diffs.length) {
    const [A0, B0] = diffs[diffs.length - 1], m = metrics(null, null, A0, B0, judgeOpts(app, RR.ref, RR.def));
    jv = [{ x: m.tWin[0], label: '판정 구간', color: '#8a4fd8' }, { x: m.tWin[1], label: '', color: '#8a4fd8' }];
  }
  const chD = dser.length ? chartOverlay(lineChart(dser, { height: 220, xlabel: '시간 (ps)', ylabel: '불량 − 정상 ΔR/R', legend: true, yRange: zoomRange(dser, skip), xband: band }), { x0, x1, vlines: [...vlines, ...jv] }) : null;
  const numIn = (val, set, ph) => h('input', { type: 'number', step: 10, min: 0, value: val ?? '', placeholder: ph, style: 'width:70px',
    onchange: e => { set(e.target.value === '' ? null : Math.max(0, +e.target.value)); renderCenter(app); } });
  const zoomBar = h('div', { style: 'display:flex;gap:10px;align-items:center;flex-wrap:wrap;margin:4px 0 6px' },
    h('label', { class: 'small', style: 'display:inline-flex;gap:4px;align-items:center', title: '맨 처음의 큰 표면 신호(흡수 직후)를 세로 범위에서 빼고 확대합니다. 작은 메아리가 보이게 됩니다. 표면 신호는 그래프 밖으로 잘립니다.' },
      h('input', { type: 'checkbox', checked: u.drZoom, onchange: e => { u.drZoom = e.target.checked; renderCenter(app); } }), '처음 표면 신호 빼고 확대 — 처음'),
    numIn(u.drSkip, v => { u.drSkip = v ?? 30; }, '30'), h('span', { class: 'small' }, 'ps 제외'),
    h('span', { class: 'small', style: 'margin-left:12px', title: '이 시간 구간만 주파수로 바꿉니다 (위 그래프의 옅은 색 띠). 비우면 끝까지.' }, '주파수 변환 구간'),
    numIn(u.fGate.t0, v => { u.fGate.t0 = v ?? 0; }, '0'), h('span', { class: 'small' }, '–'),
    numIn(u.fGate.t1, v => { u.fGate.t1 = v; }, '끝'), h('span', { class: 'small' }, 'ps'),
    h('button', { class: 'ghost small', onclick: () => { u.fGate = { t0: 30, t1: null }; renderCenter(app); } }, '기본 (30 ps–끝)'));
  const names = { round: '왕복', oneway: '편도', off: '끔' };
  return h('div', {},
    h('div', { style: 'display:flex;gap:12px;align-items:center;flex-wrap:wrap;margin-bottom:6px' },
      showSeg(!!r.r3 || !!(cmp && (RR.ref.r3 || RR.def.r3)), show, k => { u.drShow = k; renderCenter(app); }),
      h('label', { class: 'small' }, h('input', { type: 'checkbox', checked: raw, onchange: e => { u.drRaw = e.target.checked; renderCenter(app); } }), ' 느린 열 변화 포함 (원 신호)'),
      app.res3heat?.ref ? h('label', { class: 'small', title: '열 탭에서 계산한 열반사 신호(온도로 바뀌는 반사율)를 원 신호에 더합니다 — 실제 장비가 재는 신호. 원 신호를 켰을 때만 적용' },
        h('input', { type: 'checkbox', checked: !!u.drHeat, onchange: e => { u.drHeat = e.target.checked; if (e.target.checked) u.drRaw = true; renderCenter(app); } }), ' 열반사 더하기 (실제 측정)') : null,
      h('span', { class: 'small' }, '위쪽 깊이 눈금'),
      h('div', { class: 'seg' }, ...[['auto', `자동 (${names[autoMode]})`], ['round', '왕복'], ['oneway', '편도'], ['off', '끔']].map(([k, l]) =>
        h('button', { class: u.drDepth === k ? 'on' : '', title: { auto: '음원 깊이와 구조를 보고 고릅니다', round: '이 시각에 들어온 첫 메아리가 어느 깊이에서 반사되었는가 (표면 근처 음원)', oneway: '이 시각에 음파 펄스가 어느 깊이를 지나는가 (깊은 음원, 투명 막의 브릴루앙 진동)', off: '' }[k], onclick: () => { u.drDepth = k; renderCenter(app); } }, l))),
      h('label', { class: 'small', style: `display:inline-flex;gap:4px;align-items:center;color:${ECHO_C}` },
        h('input', { type: 'checkbox', checked: M.echo, onchange: e => { M.echo = e.target.checked; renderCenter(app); } }), '예상 깊이'),
      h('label', { class: 'small', style: `display:inline-flex;gap:4px;align-items:center;color:${LONG_C}`, title: '층별 평균 음속(긴 파장 기준)으로 계산한 메아리 시각을 회색 선으로 함께 표시' },
        h('input', { type: 'checkbox', checked: !!M.echoLong, onchange: e => { M.echoLong = e.target.checked; renderCenter(app); } }), '장파장 음속 선도'),
      dlButton('CSV: 측정 신호', '시간별 ΔR/R (원 신호, 음파 성분)과 표면 움직임, 1D와 3D', () => {
        const cols = [];
        for (const [R, n] of runs) cols.push([`${n} 시간 (ps)`, R.t], [`${n} ΔR/R 원 신호`, R.dR], [`${n} ΔR/R 음파 성분`, R.dRac], [`${n} 표면 움직임 (pm)`, R.us], [`${n} 표면 움직임 음파 성분 (pm)`, R.usac], ...(R.dRwallac ? [[`${n} ΔR/R 음파 성분 중 옆벽 움직임`, R.dRwallac]] : []));
        for (const x of dser) cols.push([`${x.name} 시간 (ps)`, x.xs], [`${x.name} (${raw ? '원 신호' : '음파 성분'})`, x.ys]);
        download(`${fileBase(app)}_측정신호.csv`, csvColumns(cols));
      }),
      dlButton('CSV: 주파수', `측정 신호(음파 성분)의 주파수 성분, ${gateTxt} 구간, 모든 곡선 공통 눈금 (가장 큰 곡선 최대 = 1)`, () => {
        download(`${fileBase(app)}_측정신호_주파수_${gate[0].toFixed(0)}-${gate[1].toFixed(0)}ps.csv`, csvColumns([['주파수 (GHz)', sp[0].xs], ...sp.map(x => [`${x.name} (${gateTxt}, 공통 눈금)`, x.ys])]));
      })),
    dm.complex && mode !== 'off' ? h('div', { class: 'note', style: 'margin-bottom:6px' }, '이 구조는 같은 깊이에 음속이 다른 재료가 섞여 있어, 시간 ↔ 깊이 대응이 하나로 정해지지 않습니다. 깊이 눈금은 층별 평균 음속 기준의 대략값입니다.') : null,
    h('div', { class: 'small muted', style: 'margin-bottom:4px' }, raw ? '데워진 막이 천천히 식는 변화까지 포함한 계산 그대로' : '음파 성분만: 느린 열 변화(20 ps 이동 평균)를 뺀 신호 — 실측 데이터 처리와 같음'),
    wallNote(runs, u.drSkip),
    cmpNote ? h('div', { class: 'note', style: 'margin-bottom:6px' }, cmpNote) : null,
    zoomBar,
    u.drZoom ? h('div', { class: 'small muted', style: 'margin-bottom:4px' }, `확대 중: 처음 ${u.drSkip} ps는 세로 범위에서 뺐습니다 (첫 표면 신호는 그래프 위아래로 잘림). 옅은 색 띠 = 주파수로 바꾼 구간.`) : null,
    h('div', { style: 'display:flex;gap:8px;align-items:center;margin-top:14px' }, h('span', { class: 'small' }, '보는 구조'),
      h('div', { class: 'seg' }, ...[['ref', '정상'], ['def', '불량']].map(([w, l]) =>
        h('button', { class: on.includes(w) ? 'on' : '', disabled: !hasW[w], title: hasW[w] ? '눌러서 켜기 / 끄기 (둘 다 켜면 불량 − 정상 차이 그래프도 나옴)' : '불량 구조를 함께 계산하면 볼 수 있습니다',
          onclick: () => { const nx = { ...sel, [w]: !on.includes(w) }; if (!nx.ref && !nx.def) return; for (const k of ['ref', 'def']) nx[k] = nx[k] && hasW[k]; u.drWhich = nx.ref || nx.def ? nx : sel; renderCenter(app); } }, l))),
      canCmp ? h('span', { class: 'small muted' }, cmp ? '둘 다 켬: 정상 · 불량 신호와 불량 − 정상 차이' : '하나만 켬: 그 구조의 신호만') : null),
    ...titled('측정 신호 — 반사율 변화 ΔR/R', ch1), ...(chD ? titled('불량 − 정상 (신호 차이)', chD) : []), ...titled('표면 움직임', ch2),
    h('div', { class: 'small', style: 'margin-top:18px;font-weight:600' }, '주파수 성분'),
    h('div', { class: 'small', style: 'margin-top:2px' }, `주파수 성분 — ${gateTxt} 구간만 변환 (Tukey 창: 구간 대부분은 그대로, 양 끝 10%씩만 부드럽게 줄임). 모든 곡선이 같은 눈금이라 크기를 서로 비교할 수 있습니다${diffs.length ? '; 빨간 선 = 불량 − 정상 신호의 주파수 성분' : ''}.`),
    lineChart(sp, { height: 200, xlabel: '주파수 (GHz)', ylabel: `주파수 성분 (${gateTxt}, 공통 눈금)`, zeroFloor: true, legend: true }),
    h('div', { class: 'small muted' }, `측정 신호 = 측정 레이저가 본 반사율 변화. 절대 크기는 재료 계수(대략값) 때문에 참고용이고, 모양과 시간(메아리 도착 시간)이 의미 있습니다. 깊이 눈금과 점선은 1D 계산에서 잰 펄스 도착 시간 기준이며(회색 선 = 층별 평균 음속) 첫 메아리에만 맞습니다 (두 번 왕복한 메아리는 두 배 깊게 읽힘, 3D의 횡파 성분은 더 느림). 음원 깊이 ${dm.zs.toFixed(0)} nm (발생 레이저 흡수 최대). 주파수 그래프의 좁은 봉우리는 투명한 막의 브릴루앙 진동(f = 2nv/λ)이나 막 공진입니다.`));
}
