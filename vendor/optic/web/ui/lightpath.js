// Stage 3 tab "빛 경로": how the light of one condition reaches the defect drawn in stage 1, and how light scattered
// at the defect gets back to the objective (by reciprocity: light sent in from the detection directions), on a
// vertical cut through the defect of the perfect structure. Flow lines follow the time-averaged power flow; the
// highlighted ones are traced back from the defect to the surface. Also |E|² versus depth over the defect's
// footprint (all, down-going and up-going light: a standing wave shows as ripples that the down-going part lacks)
// and the energy budget (reflection with the share the substrate reflection makes, absorption per material).
import { h } from '../core/util.js';
import { resultKey } from '../core/state.js';
import { LAM_MIN, LAM_MAX } from '../model/materials.js';
import { f32 } from '../api.js';
import { mapView } from './fieldmap.js';
import { lineChart, colorbar, SERIES, fmtTick } from './plot.js';
import { illumSamples, detPoints } from './pupilView.js';
import { modelFor } from './stageInspect.js';

const POLS = [['unpol', '무편광'], ['s', 's'], ['p', 'p'], ['x', 'X'], ['y', 'Y']];
const pct = v => (v == null ? '–' : (100 * v).toFixed(Math.abs(v) < 0.1 ? 2 : 1) + '%');
const f2 = v => (v == null ? '–' : v >= 10 ? v.toFixed(0) : v.toFixed(2));
const rad = d => d * Math.PI / 180;

// Path-only options; the wavelength, angle and polarization are the 단일 조건 inputs on the left (app.P.calc).
export function lpState(app) {
  const v = app.ui.lp ??= { src: 'plane', mode: app.P.insp.mode, mpol: null, rth: 0, rphi: 0, dir: 'a1', part: 'all', q: 'log', flow: true, views: {} };
  v.band ??= { on: false, width: 100, shape: 'flat', n: '' };
  return v;
}

// Broadband illumination around the 단일 조건 wavelength: [[lam, weight]]. flat = equal power over lam +- width/2;
// gauss = Gaussian spectrum of FWHM width sampled over lam +- width. Wavelength count: enough that the standing
// wave of the deepest point (bottom of the stack) changes phase by less than about pi/2 between samples.
export function bandOf(lam, b, depth) {
  const W = Math.max(1, +b.width || 100), half = b.shape === 'gauss' ? W : W / 2;
  const step = lam * lam / (4 * 1.5 * Math.max(200, depth || 1000)) / 2;
  const auto = Math.min(25, Math.max(5, 2 * Math.ceil(2 * half / step / 2) + 1));
  const n = Math.max(2, Math.min(41, Math.round(+b.n) || auto));
  const out = [];
  for (let i = 0; i < n; i++) {
    const l = lam - half + 2 * half * i / (n - 1);
    if (l < LAM_MIN || l > LAM_MAX) continue;
    const w = b.shape === 'gauss' ? Math.exp(-4 * Math.LN2 * ((l - lam) / W) ** 2) : 1;
    out.push([+l.toFixed(2), w]);
  }
  return { band: out, auto };
}
const stackDepth = app => app.cell?.L?.layers?.reduce((t, L) => t + L.d, 0) || 1000;
const condPol = C => (C.pol === 's' || C.pol === 'p' ? C.pol : 'unpol');

// Settings of the job: illumination source positions (sx, sy, w) and return directions in the same convention
// (a source at (sx, sy) sends light toward -(sx, sy); light scattered toward (sx, sy) is, by reciprocity, light
// sent in from there).
function settingsOf(app, v) {
  const C = app.P.calc, I = app.P.insp;
  let ill, ret, pol, nharm;
  if (v.src === 'mode') {
    const m = I.modes.find(x => x.id === v.mode) || I.modes[0];
    const na = Math.max(0.05, +m.col.na || 0.8), nr = 3;
    ill = illumSamples(m.ill, Math.max(1, +I.illPts || 7));
    ret = detPoints(m.col, na, nr).map(([i, j]) => [i * na / nr, j * na / nr, 1]);
    pol = v.mpol || m.pol; nharm = +(I.nharm || C.nharm);
  } else {
    const t = rad(+C.theta || 0), p = rad(+C.phi || 0), rt = rad(+v.rth || 0), rp = rad(+v.rphi || 0);
    ill = [[-Math.sin(t) * Math.cos(p), -Math.sin(t) * Math.sin(p), 1]];
    ret = [[Math.sin(rt) * Math.cos(rp), Math.sin(rt) * Math.sin(rp), 1]];
    pol = condPol(C); nharm = +C.nharm;
  }
  const band = v.band.on ? bandOf(+C.lam, v.band, stackDepth(app)).band : null;
  return { lam: +C.lam, nharm, factor: C.factor, dir: v.dir, nx: 160, nz: 300, ill, ret, pol, src: v.src, mode: v.mode, ...(band && band.length > 1 ? { band } : {}) };
}
const bandText = R => (R.band ? `λ ${R.band[0][0].toFixed(0)}–${R.band[R.band.length - 1][0].toFixed(0)} nm 광대역 (${R.band.length}파장)` : `λ ${R.lam} nm`);

export async function runPath(app) {
  const v = lpState(app), s = settingsOf(app, v);
  if (!(s.lam >= LAM_MIN && s.lam <= LAM_MAX)) { app.tray.error(`파장은 ${LAM_MIN}–${LAM_MAX} nm`); return; }
  if (s.band && !app.server?.caps?.includes('band')) { app.tray.error('계산 서버가 이전 버전이라 광대역을 모릅니다 — 서버 창을 닫고 OPTIC_SIMULATOR.bat를 다시 실행하세요'); return; }
  let model;
  try { model = await modelFor(app); } catch { model = null; }       // no defect drawn: the cut through the cell center
  app.ui.kmode = 'single'; app.ui.ktab = 'path';
  await app.run('path', s, `빛 경로 계산 (${bandText(s)}, 조명 ${s.ill.length} · 귀환 ${s.ret.length}방향)`, model || undefined);
}

// Open the tab for a condition from elsewhere (resonance tables, the condition search): the wavelength, angle and
// polarization go to the 단일 조건 inputs, the rest to the path options.
export function openPath(app, o, from = null) {
  const v = lpState(app), C = app.P.calc;
  const { lam, theta, phi, pol, ...rest } = o;
  if (lam != null) C.lam = lam;
  if (theta != null) C.theta = theta;
  if (phi != null) C.phi = phi;
  if (pol === 's' || pol === 'p') C.pol = pol; else if (pol) C.pol = 'avg';
  Object.assign(v, { mpol: null, ...rest });
  app.changed('calc', { rerender: false });
  app.ui.lpFrom = from;
  app.stage = 'calc'; app.ui.kmode = 'single'; app.ui.ktab = 'path';
  app.renderFlow(); app.renderStage();
  runPath(app);
}

// Flow lines through the in-plane power flow (u along the cut, w downward), RK2 with a fixed step.
function trace(u, w, s, z, x0, y0, sign, maxLen) {
  const nx = s.length, nz = z.length, ds = s[1] - s[0], dz = z[1] - z[0];
  let vmax = 0; for (let k = 0; k < u.length; k++) vmax = Math.max(vmax, Math.hypot(u[k], w[k]));
  const vel = (x, y) => {
    const fi = (x - s[0]) / ds, fj = (y - z[0]) / dz;
    if (fi < 0 || fj < 0 || fi > nx - 1 || fj > nz - 1) return null;
    const i = Math.min(nx - 2, Math.floor(fi)), j = Math.min(nz - 2, Math.floor(fj)), a = fi - i, b = fj - j;
    const at = (A) => (1 - a) * (1 - b) * A[j * nx + i] + a * (1 - b) * A[j * nx + i + 1] + (1 - a) * b * A[(j + 1) * nx + i] + a * b * A[(j + 1) * nx + i + 1];
    return [sign * at(u), sign * at(w)];
  };
  const step = 0.6 * Math.min(Math.abs(ds), Math.abs(dz)), pts = [[x0, y0]];
  let x = x0, y = y0;
  for (let n = 0; n < maxLen; n++) {
    const v1 = vel(x, y); if (!v1) break;
    const m1 = Math.hypot(...v1); if (!(m1 > 2e-3 * vmax)) break;
    const xm = x + 0.5 * step * v1[0] / m1, ym = y + 0.5 * step * v1[1] / m1;
    const v2 = vel(xm, ym); if (!v2) break;
    const m2 = Math.hypot(...v2); if (!(m2 > 0)) break;
    x += step * v2[0] / m2; y += step * v2[1] / m2;
    pts.push([x, y]);
    if (y < z[0] + 2 * Math.abs(dz)) break;
  }
  return pts;
}

// Seeds inside the defect (spread along the cut) and the lines traced back from them to the surface.
function defectLines(mask, u, w, s, z, color) {
  const nx = s.length, cells = [];
  for (let k = 0; k < mask.length; k++) if (mask[k]) cells.push([s[k % nx], z[Math.floor(k / nx)]]);
  if (!cells.length) return [];
  cells.sort((a, b) => a[0] - b[0] || a[1] - b[1]);
  const n = Math.min(7, cells.length), seeds = [];
  for (let i = 0; i < n; i++) seeds.push(cells[Math.floor((i + 0.5) * cells.length / n)]);
  return seeds.map(([x, y]) => ({ pts: trace(u, w, s, z, x, y, -1, 4000), color, width: 2.2 }));
}
function backgroundLines(u, w, s, z) {
  const out = [], n = 14, z0 = Math.max(z[0], 0) + 1;
  for (let i = 0; i < n; i++) {
    const x = s[0] + (i + 0.5) * (s[s.length - 1] - s[0]) / n;
    out.push({ pts: trace(u, w, s, z, x, z0, 1, 4000), color: 'rgba(255,255,255,.45)', width: 0.9 });
  }
  return out;
}

const matName = (app, m) => app.P.materials.find(x => x.id === m)?.name || m;
const matColor = (app, m) => app.P.materials.find(x => x.id === m)?.color || '#999';

export function pathView(app) {
  const v = lpState(app), C = app.P.calc, I = app.P.insp, R = app.res.path;
  const ch = () => app.renderStage();
  const num = (k, label, step, w = 80) => h('label', { class: 'small', style: 'display:inline-flex;gap:4px;align-items:center' }, label,
    h('input', { type: 'number', step, value: v[k], style: `width:${w}px`, onchange: e => { v[k] = +e.target.value; ch(); } }));
  const s = settingsOf(app, v);
  const controls = h('div', { class: 'panel' },
    h('div', { style: 'display:flex;gap:10px;align-items:center;flex-wrap:wrap' },
      app.ui.lpFrom === 'explore' ? h('button', { class: 'ghost', onclick: () => { app.stage = 'insp'; app.ui.itab = 'explore'; app.renderFlow(); app.renderStage(); } }, '← 조건 탐색으로') : null,
      h('span', { class: 'small' }, `λ ${C.lam} nm`),
      h('label', { class: 'small', style: 'display:inline-flex;gap:4px;align-items:center', title: '여러 파장을 세기로 더한 빛 (램프·LED 같은 넓은 스펙트럼). 파장마다 정상파의 띠 위치가 달라 서로 지워집니다' },
        h('input', { type: 'checkbox', checked: v.band.on, onchange: e => { v.band.on = e.target.checked; ch(); } }), '광대역'),
      h('div', { class: 'seg' }, ...[['plane', '평면파 한 방향'], ['mode', '검사 모드 평균']].map(([k, l]) => h('button', { class: v.src === k ? 'on' : '', onclick: () => { v.src = k; ch(); } }, l))),
      ...(v.src === 'plane' ? [h('span', { class: 'small' }, `입사 θ ${C.theta}° · φ ${C.phi}° · ${POLS.find(p => p[0] === condPol(C))?.[1]}`),
        num('rth', '귀환 θ°', 1, 60), num('rphi', 'φ°', 5, 60)]
        : [h('select', { onchange: e => { v.mode = e.target.value; v.mpol = null; ch(); } }, ...I.modes.map(m => h('option', { value: m.id, selected: v.mode === m.id }, m.name))),
          h('select', { title: '조명 편광 (모드의 설정 대신)', onchange: e => { v.mpol = e.target.value; ch(); } }, ...POLS.map(([k, l]) => h('option', { value: k, selected: (v.mpol || I.modes.find(m => m.id === v.mode)?.pol) === k }, l)))]),
      h('div', { class: 'seg' }, ...[['a1', 'a1 방향'], ['perp', 'a1에 수직']].map(([k, l]) => h('button', { class: v.dir === k ? 'on' : '', onclick: () => { v.dir = k; ch(); } }, l))),
      app.busy ? h('button', { class: 'stop', onclick: () => { if (app.job) app.job.cancelled = true; } }, '중지')
        : h('button', { class: 'pri', disabled: !app.server?.caps?.includes('path') || !app.cell, onclick: () => runPath(app) }, '계산')),
    v.band.on ? (() => {
      const B = v.band, { band, auto } = bandOf(+C.lam, B, stackDepth(app));
      const bn = (k, label, step, w, title) => h('label', { class: 'small', style: 'display:inline-flex;gap:4px;align-items:center', title }, label,
        h('input', { type: 'number', step, value: B[k], placeholder: k === 'n' ? `자동 ${auto}` : '', style: `width:${w}px`, onchange: e => { B[k] = e.target.value === '' ? '' : +e.target.value; ch(); } }));
      return h('div', { style: 'display:flex;gap:10px;align-items:center;flex-wrap:wrap;margin-top:8px' },
        h('span', { class: 'small', style: 'font-weight:600' }, '광대역'),
        bn('width', '대역폭 (nm)', 10, 70, '평탄: 이 폭 전체를 같은 세기로. 가우시안: 반치폭'),
        h('div', { class: 'seg' }, ...[['flat', '평탄'], ['gauss', '가우시안']].map(([k, l]) => h('button', { class: B.shape === k ? 'on' : '', onclick: () => { B.shape = k; ch(); } }, l))),
        bn('n', '파장 수', 1, 70, '비우면 자동: 구조 바닥의 정상파가 파장 간격마다 위상 π/2 안쪽으로 바뀌도록'),
        h('span', { class: 'small muted' }, band.length ? `${band[0][0].toFixed(0)}–${band[band.length - 1][0].toFixed(0)} nm, ${band.length}파장 · RCWA 풀이 ${band.length * (s.ill.length + s.ret.length)}회` : '파장 범위 밖입니다'));
    })() : null,
    h('div', { class: 'small muted', style: 'margin-top:6px' }, '파장·입사각·편광은 왼쪽 "조건"에서 바꿉니다. ', v.src === 'plane'
      ? `조명: 입사각 θ ${C.theta}° 방향의 평면파 하나. 귀환: 결함에서 θ ${v.rth}° 방향으로 나가는 빛 (상반 정리로, 그 방향에서 거꾸로 넣은 빛의 길). 차수 ${s.nharm}.`
      : `조명: 모드의 조명 조리개 ${s.ill.length}방향 평균 (결함 검사의 ① 도달과 같은 기준). 귀환: 검출 조리개 ${s.ret.length}방향 평균. 차수 ${s.nharm}. RCWA 풀이 ${s.ill.length + s.ret.length}회.`),
    !app.server?.caps?.includes('path') ? h('div', { class: 'small', style: 'color:var(--bad-ink)' }, '계산 서버가 이전 버전입니다 — OPTIC_SIMULATOR.bat를 다시 실행하세요') : null);
  if (!R) return h('div', { style: 'display:flex;flex-direction:column;gap:12px' }, controls,
    h('div', { class: 'panel' }, h('div', { class: 'muted' }, app.busy === 'path' ? '계산 중…' : '조건을 고르고 "계산"을 누르세요. 1단계에서 그린 결함을 지나는 단면에 결함 윤곽과 빛의 길을 그립니다 (결함이 없으면 셀 중심 단면).')));
  return h('div', { style: 'display:flex;flex-direction:column;gap:12px' }, controls, result(app, v, R));
}

function result(app, v, R) {
  const st = R.settings, stale = app.res.pathKey !== resultKey('path', app.P);
  const s = R.s, z = R.z, nx = s.length, nz = z.length;
  const mask = f32(R.mask), mat = f32(R.mat);
  const key = { all: 'E2', down: 'E2d', up: 'E2u' }[v.part];
  const pick = G => (v.q === 'ab' ? f32(G.maps.Ab) : f32(G.maps[key]));
  const dI = pick(R.ill), dR = pick(R.ret);
  let hi = 0; for (const a of [dI, dR]) for (const x of a) if (x > hi) hi = x;
  const log = v.q === 'log', dec = 2.5;
  const range = log ? [Math.log10(hi || 1e-30) - dec, Math.log10(hi || 1e-30)] : [0, hi];
  // two maps side by side inside the panel: each map adds 62 px of axes, the panel 2 x 16 px of padding, 16 px gap
  const panelW = Math.max(520, (document.getElementById('kCenter')?.clientWidth || 1000) - 40);
  const cssW = Math.max(200, Math.floor((panelW - 2 * 62 - 32 - 16) / 2)), cssH = Math.max(240, Math.min(560, Math.round(cssW * (z[nz - 1] - z[0]) / (s[nx - 1] - s[0]))));
  const ext = { x0: s[0], x1: s[nx - 1], y0: z[0], y1: z[nz - 1] };
  const label = v.q === 'ab' ? '흡수 밀도' : { all: '|E|²', down: '|E|² (아래로 가는 빛만)', up: '|E|² (위로 가는 빛만)' }[v.part];
  const hover = (G, d) => (i, j, k) => `깊이 ${z[j].toFixed(1)} nm · 위치 ${s[i].toFixed(1)} nm<br>${label} = ${fmtTick(d[k])}<br>${mat[k] ? matName(app, R.mats[mat[k] - 1]) : (z[j] < 0 ? '공기' : '빈 공간')}${mask[k] ? '<br><b>결함 자리</b>' : ''}`;
  const views = v.views[bandText(R) + '|' + st.dir] ??= {};
  const mk = (G, d, which) => {
    const Su = f32(G.maps.Su), Sz = f32(G.maps.Sz);
    const lines = v.flow ? [...backgroundLines(Su, Sz, s, z), ...(R.defect ? defectLines(mask, Su, Sz, s, z, '#5DCAA5').map(L => (which === 'ill' ? { ...L, pts: [...L.pts].reverse(), arrow: 'end' } : { ...L, arrow: 'end' })) : [])] : [];
    return mapView({ data: d, nx, ny: nz, ext, cmap: v.q === 'ab' ? 'heat' : 'inferno', range, log, mat, cssW, cssH, view: views[which] ??= {},
      outline: R.defect ? { mask, color: '#5DCAA5' } : null, lines, xlabel: '위치 (nm)', ylabel: '깊이 (nm)', hover: hover(G, d) });
  };
  const tile = (l, val, sub) => h('div', { class: 'tile' }, h('div', { class: 'small muted' }, l), h('div', { class: 'big' }, val), sub ? h('div', { class: 'small muted' }, sub) : null);
  const B = R.ill.budget;
  const dRb = B ? B.R - B.R_nosub : null;
  // reach relative to the stack's average along the footprint: antinode or node?
  const P = R.ill.profile, zr = R.zrange;
  const inBand = (a, lo, hi2) => { let sum = 0, n = 0; z.forEach((zz, i) => { if (zz >= lo && zz <= hi2) { sum += a[i]; n++; } }); return n ? sum / n : NaN; };
  // at the defect's depth: the full intensity against the down-going light alone (> 1: the returning light adds,
  // an antinode; < 1: it cancels, a node); absorption lowers both alike, so it does not count as a node
  const rel = zr ? inBand(P.all, zr[0], zr[1]) / inBand(P.down, zr[0], zr[1]) : NaN;
  const lamN = R.lam / 2 / 1.5;
  // broadband: the band against its center wavelength alone (ripple of |E|^2 near the defect, or over the stack)
  const Bs = R.ill.bands, c0 = Bs ? Bs.reduce((b, q) => (Math.abs(q.lam - R.lam) < Math.abs(b.lam - R.lam) ? q : b)) : null;
  const win = zr ? [zr[0] - 2 * lamN, zr[1] + 2 * lamN] : [0, R.depth];
  // standing-wave ripple: rms deviation from the curve averaged over one fringe period (lamN), relative to that
  // average, so the slow fade with depth (absorption) does not count
  const ripple = a => {
    let dev = 0, ref = 0;
    z.forEach((zz, i) => {
      if (zz < win[0] || zz > win[1]) return;
      let sm = 0, k = 0;
      z.forEach((z2, j) => { if (Math.abs(z2 - zz) <= lamN / 2) { sm += a[j]; k++; } });
      sm /= k; dev += (a[i] - sm) ** 2; ref += sm;
    });
    return ref > 0 ? Math.sqrt(dev / (ref * ref) * (z.filter(zz => zz >= win[0] && zz <= win[1]).length)) : NaN;
  };
  // standing-wave share near the defect: how far the full intensity departs from the down-going light alone
  const sw = zr ? (() => { let dev = 0, ref = 0; z.forEach((zz, i) => { if (zz >= zr[0] - 2 * lamN && zz <= zr[1] + 2 * lamN) { dev += Math.abs(P.all[i] - P.down[i]); ref += P.down[i]; } });
    return ref > 0 ? dev / ref : NaN; })() : NaN;
  const sentences = [];
  if (R.defect) {
    sentences.push(`결함 자리에 닿는 빛 ① = ${f2(R.ill.reach)} (입사 = 1)${Number.isFinite(rel) ? `; 되돌아온 빛과의 간섭이 결함 깊이의 세기를 ${rel.toFixed(2)}배로 만듭니다 → ${rel > 1.15 ? '결함이 정상파의 밝은 띠(배) 쪽에 있습니다' : rel < 0.85 ? '결함이 정상파의 어두운 띠(마디) 쪽에 있습니다' : '간섭의 영향이 작거나 배와 마디 사이입니다'}` : ''}.`);
    if (Number.isFinite(sw)) sentences.push(`결함 근처에서 되돌아온 빛(위로 가는 빛)과의 간섭이 세기를 평균 ${(100 * sw).toFixed(0)}% 바꿉니다 → ${sw > 0.25 ? '정상파가 강합니다. 막 두께가 바뀌면 밝고 어두운 띠가 움직여 ①이 크게 변할 수 있습니다 (시료 간 흔들림).' : sw > 0.08 ? '정상파가 중간 정도입니다.' : '정상파가 약합니다 (아래에서 되돌아오는 빛이 적음: 흡수가 크거나 바닥 반사가 약함).'}`);
    sentences.push(`결함에서 나온 빛이 렌즈로 돌아가는 정도 ② = ${f2(R.ret.reach)}. 초록 굵은 선은 결함에서 출발해 거꾸로 추적한 에너지 흐름선입니다 (왼쪽: 조명이 결함에 오는 길, 오른쪽: 결함에서 렌즈 쪽으로 나가는 길).`);
  } else sentences.push('1단계에서 그린 결함이 없어 셀 중심 단면을 보여 줍니다. 결함을 그리면 윤곽, 흐름선, ①②가 함께 나옵니다.');
  if (c0) {
    const r1 = ripple(c0.all), rb = ripple(P.all);
    sentences.push(`광대역 ${bandText(R)}: ${zr ? '결함 근처' : '구조 전체'}에서 정상파 출렁임(한 주기 평균에서 벗어난 정도, 흡수로 줄어드는 것은 제외)이 중심 파장 ${c0.lam.toFixed(0)} nm 하나일 때 ${r1.toFixed(2)} → 광대역 ${rb.toFixed(2)}${rb < 0.6 * r1 ? ' (정상파가 크게 약해짐)' : rb < 0.9 * r1 ? ' (조금 약해짐)' : ' (거의 그대로: 반사면에 가깝거나 대역이 좁음)'}.${R.defect && c0.reach != null ? ` ① 도달은 ${f2(c0.reach)} → ${f2(R.ill.reach)} (파장마다 ${f2(Math.min(...Bs.map(q => q.reach)))}–${f2(Math.max(...Bs.map(q => q.reach)))}).` : ''} 반사면(바닥) 바로 옆은 모든 파장의 위상이 거의 같아 잘 지워지지 않습니다.`);
  }
  if (B) sentences.push(`반사 R ${pct(B.R)}; 기판이 반사하지 않는다면 ${pct(B.R_nosub)} → 바닥 반사의 영향 ${dRb >= 0 ? '+' : ''}${(100 * dRb).toFixed(1)}%p (${Math.abs(dRb) > 0.02 ? '바닥에서 돌아온 빛이 배경과 정상파를 크게 바꿉니다' : '배경은 주로 윗부분에서 생깁니다'}).`);
  const budgetBar = B ? (() => {
    const mats = Object.entries(B.materials).filter(([, a]) => a > 0.005).sort((a, b) => b[1] - a[1]);
    const segs = [['반사', B.R, '#85B7EB'], ...mats.map(([m, a]) => [`흡수 ${matName(app, m)}`, a, matColor(app, m)]), [`기판 ${matName(app, B.substrate)}`, B.T, '#D3D1C7']];
    return h('div', {}, h('div', { style: 'display:flex;height:26px;border-radius:6px;overflow:hidden;border:1px solid var(--line)' },
      ...segs.filter(x => x[1] > 0.002).map(([l, a, c]) => h('div', { title: `${l} ${pct(a)}`, style: `width:${100 * a}%;background:${c};display:flex;align-items:center;justify-content:center;font-size:11px;color:#222;overflow:hidden;white-space:nowrap` }, a > 0.08 ? `${l} ${pct(a)}` : ''))),
      h('div', { class: 'small muted', style: 'margin-top:4px' }, segs.map(([l, a]) => `${l} ${pct(a)}`).join(' · ')));
  })() : null;
  const prof = lineChart([
    { name: '조명: 전체', color: SERIES[1], xs: z, ys: P.all }, { name: '조명: 아래로 가는 빛만', color: SERIES[0], xs: z, ys: P.down, dash: true },
    { name: '조명: 위로 가는 빛만', color: SERIES[4], xs: z, ys: P.up, dash: true }, { name: '귀환 (결함 → 렌즈)', color: SERIES[2], xs: z, ys: R.ret.profile.all },
    ...(c0 ? [{ name: `조명: 중심 파장 ${c0.lam.toFixed(0)} nm 하나`, color: '#888780', xs: z, ys: c0.all }] : [])],
  { height: 240, xlabel: '깊이 (nm, 0 = 표면)', ylabel: '|E|² (입사 = 1)', legend: true, zeroFloor: true, xband: zr ? { x0: zr[0], x1: zr[1] } : null });
  return h('div', { style: 'display:flex;flex-direction:column;gap:12px' },
    stale ? h('div', { class: 'note', style: 'background:var(--warn-soft);color:var(--warn-ink)' }, '구조·재료·RCWA 설정이 바뀌었습니다 — 다시 계산하세요.') : null,
    h('div', { class: 'tiles' }, tile('① 도달 (결함 자리 빛)', f2(R.ill.reach), '입사 = 1'), tile('② 귀환 (렌즈로)', f2(R.ret.reach), '상반 정리'),
      tile('반사 R', pct(B?.R), B ? `기판 반사 없으면 ${pct(B.R_nosub)}` : null), tile('바닥 반사 영향', dRb == null ? '–' : `${dRb >= 0 ? '+' : ''}${(100 * dRb).toFixed(1)}%p`, '반사 중 바닥이 만드는 몫')),
    h('div', { class: 'panel' }, h('h2', {}, '해설'), ...sentences.map(t => h('p', { style: 'margin:4px 0' }, t))),
    h('div', { class: 'panel' },
      h('div', { class: 'panel-h' }, h('h2', {}, `단면 (${bandText(R)}, 결함 중심을 지나는 ${st.dir === 'a1' ? 'a1 방향' : 'a1에 수직'})`), h('span', { class: 'sp' }),
        h('div', { class: 'seg' }, ...[['all', '전체'], ['down', '아래로만'], ['up', '위로만']].map(([k, l]) => h('button', { class: v.part === k ? 'on' : '', onclick: () => { v.part = k; app.renderStage(); } }, l))),
        h('div', { class: 'seg' }, ...[['log', '|E|² 로그'], ['lin', '|E|² 선형'], ['ab', '흡수 밀도']].map(([k, l]) => h('button', { class: v.q === k ? 'on' : '', onclick: () => { v.q = k; app.renderStage(); } }, l))),
        h('label', { class: 'small', style: 'display:inline-flex;gap:4px;align-items:center' }, h('input', { type: 'checkbox', checked: v.flow, onchange: e => { v.flow = e.target.checked; app.renderStage(); } }), '흐름선')),
      h('div', { style: 'display:flex;gap:16px;flex-wrap:wrap' },
        h('div', {}, h('div', { class: 'small', style: 'font-weight:600;margin-bottom:2px' }, `들어가는 길: 조명 → 결함 (${R.ill.n}방향)`), mk(R.ill, dI, 'ill')),
        h('div', {}, h('div', { class: 'small', style: 'font-weight:600;margin-bottom:2px' }, `돌아나오는 길: 결함 → 렌즈 (${R.ret.n}방향)`), mk(R.ret, dR, 'ret'))),
      h('div', { style: 'display:flex;gap:14px;align-items:center;flex-wrap:wrap;margin-top:6px' },
        colorbar(v.q === 'ab' ? 'heat' : 'inferno', log ? 10 ** range[0] : 0, log ? 10 ** range[1] : range[1], `${label}${log ? ` (로그, ${dec}자릿수)` : ''} · 두 그림 같은 색 범위`),
        h('span', { class: 'small muted' }, h('span', { style: 'color:#1D9E75;font-weight:600' }, '초록 윤곽'), ' = 결함 자리 (결함 하나라 가운데에만), ', h('span', { style: 'color:#1D9E75;font-weight:600' }, '초록 굵은 선'), ' = 결함을 지나는 에너지 흐름, 흰 선 = 표면에서 내려가는 에너지 흐름. 휠: 확대, 끌기: 이동, 더블클릭: 전체.'))),
    h('div', { class: 'panel' }, h('h2', {}, `결함 자리 깊이별 세기 (결함 바로 위아래 기둥 평균${R.band ? ', 광대역 평균' : ''})`), prof,
      Bs && (R.defect || new Set(Bs.map(q => q.w.toFixed(6))).size > 1) ? bandReach(R, Bs) : null,
      h('div', { class: 'small muted', style: 'margin-top:4px' }, '초록 띠 = 결함 깊이. "전체"는 출렁이는데 "아래로 가는 빛만"은 매끈하면, 출렁임은 아래에서 되돌아온 빛과의 간섭(정상파)입니다.')),
    B ? h('div', { class: 'panel' }, h('h2', {}, '에너지 장부 (조명 100%)'), budgetBar) : null);
}

// Reach versus wavelength inside the band (with the source spectrum as bars): which wavelengths carry the light.
function bandReach(R, Bs) {
  const wmax = Math.max(...Bs.map(q => q.w)) || 1;
  const series = [{ name: '광원 스펙트럼 (상대)', color: SERIES[4], xs: Bs.map(q => q.lam), ys: Bs.map(q => q.w / wmax), dash: true, markers: true }];
  if (R.defect && Bs[0].reach != null) series.unshift({ name: '① 도달 (파장마다)', color: SERIES[1], xs: Bs.map(q => q.lam), ys: Bs.map(q => q.reach), markers: true });
  return h('div', { style: 'margin-top:10px' },
    h('div', { class: 'small', style: 'font-weight:600;margin-bottom:2px' }, `대역 안의 파장들${R.defect ? ` · 광대역 ① = ${f2(R.ill.reach)} (스펙트럼 가중 평균)` : ''}`),
    lineChart(series, { height: 170, xlabel: '파장 (nm)', ylabel: R.defect ? '① 도달 · 상대 세기' : '상대 세기', legend: true, zeroFloor: true }));
}
