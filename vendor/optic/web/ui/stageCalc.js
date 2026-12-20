// Stage 3 — transmission analysis with the 2D RCWA engine, in two modes with their own inputs on the left:
//   단일 조건  one wavelength / angle: energy balance, light path to the drawn defect, cross-section and plan-view
//             fields with the power flow, region indices, flux and absorption versus depth, diffraction orders,
//             layer modes, truncation convergence
//   스펙트럼   a wavelength range at one angle (spectrum) or at several (angle x wavelength map), with resonance
//             finding, region indices and the light at the defect
import { h, hashOf } from '../core/util.js';
import { calcKey, resultKey } from '../core/state.js';
import { LAM_MIN, LAM_MAX } from '../model/materials.js';
import { f32, runJob, LITE_MISSING } from '../api.js';
import { mapView } from './fieldmap.js';
import { saveCSV, saveJSON, savePNG, recordCanvases, recordGIF, safeName } from './export.js';
import { lineChart, cmaps, colorbar, tip, SERIES, fmtTick } from './plot.js';
import { pathView, openPath } from './lightpath.js';
import { modelFor } from './stageInspect.js';
import { cellNums, taskGB as solveGB, matNotes, substrateNote, defectNums, card } from './judge.js';
import { QTY, QTY_REACH, valueOf, detect, detectState, detectControls, peakTable, refinedKey, rayleighLines, dispersionMap, markedChart } from './resonance.js';

const TABS = [['sum', '요약'], ['path', '빛 경로'], ['xz', '단면 장 분포'], ['plan', '평면 장 분포'], ['reg', '영역 지수'], ['depth', '깊이별 에너지'], ['orders', '회절 차수'],
  ['modes', '층 모드'], ['conv', '수렴 확인']];
const MODES = [['single', '단일 조건'], ['scan', '스펙트럼']];
// the mode a tab belongs to (old projects / links may still ask for 'spec' or 'disp')
const modeOf = app => { if (['spec', 'disp'].includes(app.ui.ktab)) { app.ui.kmode = 'scan'; app.ui.ktab = 'sum'; } return app.ui.kmode ??= 'single'; };
const ADV_TABS = new Set(['plan', 'orders', 'modes']);   // shown in the advanced view only
const HARM_2D = [25, 49, 81, 121, 169, 225, 289, 361, 441, 529, 625, 729, 841, 961, 1225, 1521, 1681, 2025, 2401, 2809, 3249, 3721];
const HARM_1D = [11, 21, 41, 61, 81, 121, 161, 241, 321, 401, 481, 641, 801];
// the Lite (browser) engine stops at maxHarm (841)
const harmsOf = (app, oneD) => (oneD ? HARM_1D : HARM_2D).filter(n => !app.server?.maxHarm || n <= app.server.maxHarm);
// Raster pixels per cell side the orders need: harmonics differ by up to +-2M (M = largest index), and the raster
// must hold more than twice that or the Fourier coefficients alias. 2D orders are cut round (M ~ sqrt(N / pi));
// a 1D raster is 4 x Ns wide (model/cell.js). Rounded up to a multiple of 32, with a little room for oblique cells.
export function rasterNeed(nharm, oneD) {
  if (oneD) return Math.max(128, Math.ceil((nharm + 2) / 2 / 32) * 32);
  const M = Math.ceil(Math.sqrt(nharm / Math.PI) * 1.15) + 1;
  return Math.max(128, Math.ceil((4 * M + 2) / 32) * 32);
}
// Memory one RCWA task can hold (engine/aos/jobs.py task_bytes): modes of every distinct layer plus work arrays.
const taskGB = (nharm, nd) => (4 * Math.max(1, nd) + 8) * (2 * nharm) ** 2 * 16 / 2 ** 30;
const pct = v => { if (Math.abs(v) < 5e-6) v = 0; return (100 * v).toFixed(Math.abs(v) < 0.001 ? 3 : Math.abs(v) < 0.1 ? 2 : 1) + '%'; };

export function render(app, root) {
  if (root.dataset.stage !== 'calc') {
    root.dataset.stage = 'calc';
    root.replaceChildren(h('div', { class: 'grid2', style: 'grid-template-columns:300px minmax(0,1fr)' },
      h('div', { class: 'pane left', id: 'kLeft', style: 'padding:12px' }), h('div', { class: 'center', id: 'kCenter' })));
  }
  if (!app.cell && !app.cellBusy && !app.cellFailed()) app.ensureCell();
  renderLeft(app); renderCenter(app);
}

// Spectrum / convergence partial results arrive while the job runs.
export function refreshLive(app) {
  if (modeOf(app) === 'scan' || app.ui.ktab === 'conv') renderCenter(app);
}
// Switch to a mode (and tab) from elsewhere: a peak's "빛 경로", the condition search.
export function showMode(app, mode, tab = null) {
  app.ui.kmode = mode;
  if (tab) app.ui.ktab = tab;
}

const polIdx = pol => (pol === 'p' ? [1] : pol === 's' ? [0] : [0, 1]);
const polVal = (arr, pol) => { const ix = polIdx(pol); return ix.reduce((a, i) => a + arr[i], 0) / ix.length; };

function settingsOf(app) {
  const C = app.P.calc;
  const depths = String(C.depths || '').split(/[,\s]+/).map(Number).filter(v => isFinite(v) && v >= 0);
  return { lam: +C.lam, theta: +C.theta, phi: +C.phi, nharm: +C.nharm, factor: C.factor, outputs: { depths: depths.length ? depths : null } };
}

function setOrders(app, n) {
  const P = app.P;
  P.calc.nharm = n;
  // more orders need a finer raster: raise it (the layers are made again) rather than alias
  const ns = rasterNeed(n, app.cell?.oneD);
  if ((+P.cell.Ns || 128) < ns) { P.cell.Ns = ns; app.tray.done(`차수 ${n}에 맞춰 래스터 해상도를 ${ns}로 올렸습니다 (층을 다시 나눔)`); app.changed('cell'); }
  else app.changed('calc');
}

// Orders to start from, for this cell and the shortest wavelength of the calculation: the propagating orders in
// air are about pi (P/lambda)^2; the fields need more. N ~ pi alpha^2 (cell area) / lambda^2 (1D: 2 alpha P / lambda + 1),
// alpha 1.5 for R and T, 2.5 for defect signals and field maps. Calibrated on deep Si holes: P 1600 nm at 266 nm
// converged within 0.3% at 225-441 orders, P 5000 nm within 0.3% at 1685-2409.
function orderAdvice(app, mode) {
  const c = app.cell, C = app.P.calc;
  if (!c) return null;
  const lam = mode === 'scan' ? Math.min(+C.lam0 || Infinity, +C.lam1 || Infinity) : +C.lam;
  if (!(lam > 0 && isFinite(lam))) return null;
  const list = harmsOf(app, c.oneD), top = list.at(-1);
  const pick = n => list.find(v => v >= n) ?? top;
  let per, need;
  if (c.oneD) { per = Math.hypot(...c.a1); need = a => 2 * Math.ceil(a * per / lam) + 1; }
  else {
    const A = Math.abs(c.a1[0] * c.a2[1] - c.a1[1] * c.a2[0]);
    per = Math.sqrt(A); need = a => Math.ceil(Math.PI * a * a * A / lam ** 2);
  }
  const rt = Math.max(need(1.5), c.oneD ? 21 : 49), fd = Math.max(need(2.5), c.oneD ? 41 : 81);
  const say = n => n > top ? `${top}차 (${app.server?.lite ? 'Lite 최대 — 더 크게는 exe' : '목록 최대'}, 필요 약 ${n})` : `${pick(n)}차`;
  return h('div', { class: 'small muted', style: 'margin-top:4px', title: '필요 차수 ≈ π·α²·(셀 면적)/λ² (1D: 2α·주기/λ + 1). α = 1.5 (반사·투과), 2.5 (결함 신호·빛 분포). 공기로 나가는 회절 차수 수의 2배쯤입니다.' },
    `추천 (λ ${lam} nm, 주기 ${per.toFixed(0)} nm${c.oneD ? '' : ' 상당'}): 반사·투과 ${say(rt)} · 결함 신호·빛 분포 ${say(fd)}. 가장 짧은 파장에서 "수렴 확인"으로 확정하세요. `,
    pick(rt) !== +C.nharm ? h('button', { class: 'ghost small', style: 'padding:0 6px', onclick: () => setOrders(app, pick(rt)) }, `${pick(rt)}로`) : null);
}

// Memory and raster note for large orders: what one calculation holds, how many run at once on this PC.
function memNote(app, nharm) {
  const nd = Object.keys(app.cell?.L?.rasters || {}).length || 1, gb = taskGB(nharm, nd), ram = app.server?.ramGB;
  const ns = rasterNeed(nharm, app.cell?.oneD), low = (+app.P.cell.Ns || 128) < ns;
  if (gb < 0.5 && !low) return null;
  const par = ram ? Math.max(1, Math.min(app.server.workers || 1, Math.floor(ram * 0.6 / gb))) : null;
  const over = ram && gb > ram * 0.85;
  return h('div', { class: 'small', style: `margin-top:4px;color:${over ? 'var(--bad-ink)' : 'var(--muted)'}` },
    `계산 하나에 메모리 약 ${gb < 10 ? gb.toFixed(1) : gb.toFixed(0)} GB (서로 다른 단면 ${nd}개)` +
    (ram ? ` · 이 PC ${ram} GB → ${over ? '부족합니다: 차수나 서로 다른 단면 수를 줄이세요' : `동시 계산 ${par}개`}` : '') +
    (low ? ` · 래스터 해상도 ${ns} 이상 필요 (지금 ${+app.P.cell.Ns || 128})` : ''));
}

function renderLeft(app) {
  const P = app.P, C = P.calc, el = document.getElementById('kLeft'), c = app.cell;
  const oneD = c?.oneD;
  const harm = harmsOf(app, oneD);
  if (!harm.includes(+C.nharm)) C.nharm = oneD ? 41 : 121;
  C.sphi ??= +C.phi || 0;
  C.specReach ||= !!C.dispReach;
  const num = (k, label, step, title) => h('div', { class: 'field' }, h('label', { title }, label),
    h('input', { type: 'number', step, value: C[k], onchange: e => { C[k] = +e.target.value; app.changed('calc'); } }));
  const busy = app.busy, mode = modeOf(app);
  const polSeg = h('div', { class: 'field' }, h('label', {}, '편광 (보기)'), h('div', { class: 'seg' }, ...[['s', 's'], ['p', 'p'], ['avg', '평균']].map(([k, l]) =>
    h('button', { class: C.pol === k ? 'on' : '', title: { s: 's 편광: 전기장이 입사면에 수직 (수직 입사 φ=0이면 Y 방향)', p: 'p 편광: 전기장이 입사면 안 (수직 입사 φ=0이면 X 방향)', avg: '무편광 (s, p 평균)' }[k],
      onclick: () => { C.pol = k; app.changed('ui'); } }, l))));
  const rcwa = [h('h3', {}, 'RCWA 설정'),
    h('div', { class: 'field' }, h('label', { title: '푸리에 차수(회절 차수) 개수. 클수록 정확하지만 계산량이 차수³로 늘어납니다' }, oneD ? '푸리에 차수 (1D)' : '푸리에 차수 (2D, 원형으로 자름)'),
      h('select', { onchange: e => setOrders(app, +e.target.value) }, ...harm.map(n => h('option', { value: n, selected: +C.nharm === n }, `${n}${n === (oneD ? 41 : 121) ? ' (기본)' : ''}`))),
      orderAdvice(app, mode), memNote(app, +C.nharm)),
    !app.adv ? null : h('div', { class: 'field' }, h('label', {}, '유전율 인수분해'), h('div', { class: 'seg' }, ...[['nv', '법선 벡터 (권장)'], ['laurent', 'Laurent']].map(([k, l]) =>
      h('button', { class: C.factor === k ? 'on' : '', title: k === 'nv' ? '경계에 수직인 전기장 성분은 1/ε의 역행렬로 계산 (Li 규칙의 2D 확장). 금속에서 수렴이 훨씬 빠름' : '모든 성분을 ε의 푸리에 행렬로 계산 (단순, 금속에서 느린 수렴)',
        onclick: () => { C.factor = k; app.changed('calc'); } }, l))))];
  const stop = h('button', { class: 'stop', style: 'flex:1', onclick: () => { if (app.job) app.job.cancelled = true; } }, '중지');
  const head = [
    app.oldServer ? h('div', { class: 'note err', style: 'margin-bottom:10px' }, app.oldServer) : null,
    !app.server ? h('div', { class: 'note err', style: 'margin-bottom:10px' }, '계산 서버가 연결되지 않았습니다. 이 페이지를 AOS.bat (또는 .venv\\Scripts\\python scripts\\server.py)로 열어야 RCWA 계산이 됩니다.')
      : app.server.lite ? h('div', { class: 'small muted', style: 'margin-bottom:8px', title: '계산 서버 없이 이 브라우저 안에서 RCWA를 계산합니다 (인터넷 연결 불필요). 전체 프로그램보다 몇 배 느리고, 결함 검사·조건 탐색·영역 지수는 없습니다.' }, `Lite: 브라우저 안에서 계산 · 병렬 작업 ${app.server.workers}개`)
      : h('div', { class: 'small muted', style: 'margin-bottom:8px' }, `계산 서버 연결됨 · 병렬 작업 ${app.server.workers}개${app.server.workerMode === 'thread' ? ' (스레드)' : ''}`),
    h('div', { class: 'seg', style: 'display:flex;margin-bottom:10px' }, ...MODES.map(([k, l]) => h('button', { class: mode === k ? 'on' : '', style: 'flex:1',
      title: k === 'single' ? '한 파장·한 각도를 깊게 봅니다 (요약, 빛 경로, 단면 장, 영역 지수, 깊이별 에너지, 수렴 확인)' : '파장 범위를 한 각도(스펙트럼) 또는 여러 각도(각도 × 파장 지도)로 훑습니다',
      onclick: () => { app.ui.kmode = k; app.renderStage(); } }, l)))];
  const foot = c ? h('div', { class: 'small muted', style: 'margin-top:12px' }, `구조: ${c.oneD ? '1D' : '2D'} 단위셀 · ${c.L.layers.length}층 (서로 다른 단면 ${Object.keys(c.L.rasters).length}개) + 기판`) : null;
  if (mode === 'single') {
    el.replaceChildren(...head,
      h('h2', {}, '조건'),
      h('div', { class: 'pair' }, num('lam', `파장 λ (nm, ${LAM_MIN}–${LAM_MAX})`, 1), num('theta', '입사각 θ (°)', 1, '수직(0°)에서 기운 각')),
      h('div', { class: 'pair' }, num('phi', '방위각 φ (°)', 1, '입사면의 방향: 0° = X축 방향으로 기움'), polSeg),
      ...rcwa,
      !app.adv ? null : h('div', { class: 'field' }, h('label', { title: '평면 장 분포를 그릴 깊이 (표면에서 nm, 쉼표로 구분). 비우면 위·가운데·아래 자동' }, '평면 그림 깊이 (nm, 선택)'),
        h('input', { type: 'text', value: C.depths || '', placeholder: '예: 20, 400, 1200', onchange: e => { C.depths = e.target.value; app.changed('calc'); } })),
      h('div', { style: 'display:flex;gap:6px;margin:10px 0' },
        busy ? stop : h('button', { class: 'pri', style: 'flex:1', disabled: !app.server || !c, onclick: () => { if (['conv', 'path'].includes(app.ui.ktab)) app.ui.ktab = 'sum'; app.run('solve', settingsOf(app), `RCWA 계산 중 (λ ${C.lam} nm)`); } }, '이 조건 계산')),
      h('div', { class: 'small muted' }, '빛 경로·수렴 확인은 각 탭의 버튼으로 이 조건을 계산합니다.'),
      foot);
    return;
  }
  const g = dispGrid(C), n = g.thetas.length * g.lams.length;
  el.replaceChildren(...head,
    h('h2', {}, '파장 · 각도 범위'),
    h('div', { class: 'pair' }, num('lam0', '시작 λ (nm)', 5), num('lam1', '끝 λ (nm)', 5)),
    h('div', { class: 'pair' }, num('dlam', '간격 Δλ (nm)', 1), num('sphi', '방위각 φ (°)', 5, '입사면의 방향: 0° = X축 방향으로 기움')),
    h('div', { class: 'pair' }, num('th0', '시작 θ (°)', 1, '수직(0°)에서 기운 각'), num('th1', '끝 θ (°)', 1, '시작과 같으면 그 각도 하나의 스펙트럼')),
    h('div', { class: 'pair' }, num('dth', '간격 Δθ (°)', 0.5), polSeg),
    h('div', { class: 'small', style: 'margin:2px 0 8px' }, g.thetas.length === 1
      ? `θ ${g.thetas[0]}° 하나 → 스펙트럼 (${g.lams.length}파장)` : `${g.thetas.length}각도 × ${g.lams.length}파장 = ${n}조건 → 각도 × 파장 지도`),
    ...rcwa,
    h('h3', {}, '함께 계산'),
    h('label', { class: 'small', style: 'display:flex;gap:6px;align-items:flex-start;margin:2px 0 6px', title: '파장마다 영역 지수(바닥 도달, 흡수, 집중도 등)도 계산합니다. 사용자 영역 포함. 파장당 몇 초 더 걸립니다.' },
      h('input', { type: 'checkbox', checked: !!C.specRegions && regionsOK(app), disabled: g.thetas.length > 1 || !regionsOK(app), onchange: e => { C.specRegions = e.target.checked; app.changed('ui', { rerender: false }); } }),
      h('span', {}, `영역 지수 (자동 영역 + 사용자 영역 ${P.rois.length}개, 느려짐${g.thetas.length > 1 ? '; 각도가 하나일 때만' : ''}${regionsOK(app) ? '' : '; Lite 판에는 없음 — exe·서버 판에서'})`)),
    h('label', { class: 'small', style: 'display:flex;gap:6px;align-items:flex-start;margin:2px 0 6px', title: '1단계에서 그린 결함 자리에 닿는 빛(① 도달, 입사 = 1)과 결함의 산란 세기도 계산합니다. 점마다 장까지 풀어 몇 배 느립니다.' },
      h('input', { type: 'checkbox', checked: !!C.specReach, onchange: e => { C.specReach = e.target.checked; app.changed('ui', { rerender: false }); } }),
      h('span', {}, `결함 위치 도달 (그린 결함 필요, 결함 검사 차수 ${reachOrders(app)}로 계산, 느려짐)`)),
    h('div', { style: 'display:flex;gap:6px;margin:10px 0' },
      busy ? stop : h('button', { class: 'pri', style: 'flex:1', disabled: !app.server || !c || !g.lams.length || !g.thetas.length, onclick: () => runScan(app) },
        g.thetas.length === 1 ? '스펙트럼 계산' : '각도 × 파장 지도 계산')),
    h('div', { class: 'small muted' }, '각도에 따라 움직이는 공진 = 표면 플라즈몬·도파 모드, 움직이지 않는 공진 = 국소(홀·기둥 안) 공진. 표나 지도에서 "빛 경로 보기"를 누르면 그 조건이 단일 조건으로 넘어갑니다.'),
    foot);
}

// Region indices along a spectrum: the Python server only (the Lite engine has no region analysis).
const regionsOK = app => !!app.server?.caps?.includes('specRegions');

// The model with the drawn defect, when the light at the defect is wanted (null and a message otherwise).
// Reach runs use the defect inspection's Fourier orders (61 by default): a full solve per point instead of the fast
// R/T path, and the same reach the inspection computes.
const reachOrders = app => +(app.P.insp.nharm || app.P.calc.nharm);
async function reachModel(app) {
  if (!app.server?.caps?.includes('reach')) { app.tray.error(app.oldServer || '계산 서버가 이전 버전입니다 — 서버 창을 닫고 AOS.bat를 다시 실행하세요'); return null; }
  try { return await modelFor(app); } catch (e) { app.tray.error(e.message); return null; }
}
// The scan of the 스펙트럼 mode: one angle -> spectrum job (region indices possible), several -> map job.
function runScan(app) {
  const g = dispGrid(app.P.calc);
  return g.thetas.length === 1 ? runSpectrum(app, g.thetas[0]) : runDispersion(app);
}
async function runSpectrum(app, theta) {
  const C = app.P.calc, s = { ...settingsOf(app), theta, phi: +C.sphi || 0 };
  const lams = lamList(C);
  const model = C.specReach ? await reachModel(app) : null;
  if (C.specReach && !model) return;
  app.ui.kmode = 'scan'; app.ui.scan = 'spectrum';
  const regions = C.specRegions && regionsOK(app) ? { side: +(app.ui.reg?.side || 10), nz: 60, rois: roisForEngine(app) } : null;
  if (model) s.nharm = reachOrders(app);
  app.run('spectrum', { ...s, lams, regions, reach: !!model }, `스펙트럼 계산 중 (${lams.length}파장${regions ? ', 영역 지수 포함' : ''}${model ? ', 결함 위치 도달 포함' : ''})`, model || undefined);
}
function lamList(C) {
  const lams = [];
  for (let l = Math.max(LAM_MIN, +C.lam0); l <= Math.min(LAM_MAX, +C.lam1) + 1e-9; l += Math.max(0.5, +C.dlam)) lams.push(+l.toFixed(3));
  return lams;
}
function dispGrid(C) {
  C.th0 ??= 0; C.th1 ??= 30; C.dth ??= 2;
  const thetas = [];
  for (let t = Math.max(0, +C.th0); t <= Math.min(89, +C.th1) + 1e-9; t += Math.max(0.1, +C.dth)) thetas.push(+t.toFixed(3));
  return { thetas, lams: lamList(C) };
}
async function runDispersion(app) {
  const C = app.P.calc, s = { ...settingsOf(app), phi: +C.sphi || 0 }, g = dispGrid(C);
  if (g.thetas.length * g.lams.length > 4000 && !confirm(`${g.thetas.length * g.lams.length}조건입니다. 오래 걸릴 수 있습니다. 계속할까요?`)) return;
  const model = C.specReach ? await reachModel(app) : null;
  if (C.specReach && !model) return;
  app.ui.kmode = 'scan'; app.ui.scan = 'dispersion';
  app.ui.dispSel = null;
  if (model) s.nharm = reachOrders(app);
  app.run('dispersion', { ...s, ...g, reach: !!model }, `각도 × 파장 지도 계산 중 (${g.thetas.length}각도 × ${g.lams.length}파장${model ? ', 결함 위치 도달 포함' : ''})`, model || undefined);
}
// Relative signal potential of every row: defect strength x reach (illumination) x return. ret(lam) is the return
// for that wavelength (rows' mean reach over the detection angles, both polarizations): by reciprocity the light
// reaching the defect from a direction equals the light scattered back into that direction.
function addSignal(rows, pol, ret) {
  let mx = 0;
  for (const r of rows) { if (!r.reach) continue; r.sig = (r.Sd || 0) * valueOf(r, 'reach', pol) * ret(r); mx = Math.max(mx, r.sig); }
  if (mx > 0) for (const r of rows) if (r.reach) r.sig /= mx;
}
// One resonance measured precisely in the engine (finer and finer sweeps around it); kept per line.
async function refineReso(app, p, w, seed, theta, st) {
  const v = detectState(app), pol = app.P.calc.pol;
  const set = { lam: p.lam, w, sign: p.sign, qty: v.qty, pol, theta, phi: st.phi ?? 0, nharm: st.nharm, factor: st.factor, seed,
    lamMin: Math.max(LAM_MIN, seed.lams[0]), lamMax: Math.min(LAM_MAX, seed.lams[seed.lams.length - 1]) };   // stay inside the spectrum the line was found in
  await app.run('resonance', set, `공진 정밀화 (λ ≈ ${p.lam.toFixed(1)} nm, θ ${theta}°)`);
  const r = app.res.resonance;
  if (r?.peak && r.settings.lam === p.lam) v.refined[refinedKey(theta, p, v.qty, pol)] = r;
  app.renderStage();
}
// Likely type of every line of one spectrum (engine 'classify'); kept per line like the refinements.
async function classifyReso(app, peaks, seed, theta, st) {
  const v = detectState(app), pol = app.P.calc.pol;
  const names = Object.fromEntries(app.P.materials.map(m => [m.id, m.name]));
  await app.run('classify', { peaks: peaks.map(({ key, ...p }) => p), qty: v.qty, pol, theta, phi: +(st.phi ?? 0), nharm: st.nharm, factor: st.factor,
    seed, names, lamMin: LAM_MIN, lamMax: LAM_MAX }, `공진 유형 판정 (${peaks.length}개)`);
  const r = app.res.classify;
  if (r?.peaks?.length === peaks.length) r.peaks.forEach((q, i) => { v.types[peaks[i].key] = q; });
  app.renderStage();
}
// The light path (cut through the defect, flow lines, reach) at this wavelength and angle.
function openAt(app, lam, theta, st) {
  openPath(app, { lam, theta, phi: +(st.phi ?? 0), src: 'plane', pol: app.P.calc.pol === 's' || app.P.calc.pol === 'p' ? app.P.calc.pol : 'unpol' });
}
function refinedSeries(app, theta, pol) {
  const v = detectState(app);
  return Object.values(v.refined).filter(r => r.settings.theta === theta && r.qty === v.qty && r.pol === pol)
    .map((r, i) => ({ name: `정밀화 계산점${i ? ' ' + (i + 1) : ''}`, color: SERIES[3 + (i % 4)], xs: r.lams, ys: r.values, markers: true, r: 2.5 }));
}

function runConverge(app) {
  const s = settingsOf(app), oneD = app.cell?.oneD;
  const list = harmsOf(app, oneD).filter(n => n <= Math.max(+app.P.calc.nharm * 2, oneD ? 81 : 169));
  app.ui.ktab = 'conv';
  app.run('converge', { ...s, nharms: list, factors: ['nv', 'laurent'] }, `수렴 확인 중 (${list.length * 2}조건)`);
}

/* ---------------- center ---------------- */
function renderCenter(app) {
  const el = document.getElementById('kCenter'); if (!el) return;
  if (modeOf(app) === 'scan') { el.replaceChildren(...[judgeCard(app, dispGrid(app.P.calc).lams), scanView(app)].filter(Boolean)); return; }
  app.ui.ktab ??= 'sum';
  if (!app.adv && ADV_TABS.has(app.ui.ktab)) app.ui.ktab = 'sum';
  const tab = app.ui.ktab;
  const r = app.res.solve;
  const tabs = h('div', { style: 'display:flex;gap:8px;align-items:center;flex-wrap:wrap' },
    h('div', { class: 'seg', style: 'flex-wrap:wrap' }, ...TABS.filter(([k]) => app.adv || !ADV_TABS.has(k)).map(([k, l]) => h('button', { class: tab === k ? 'on' : '', onclick: () => { app.ui.ktab = k; renderCenter(app); } }, l))),
    h('span', { style: 'flex:1' }),
    r ? h('button', { class: 'ghost', title: '이 계산의 모든 결과(장 분포 포함)와 조건, 단위셀·층 정보를 JSON 파일로 저장', onclick: () => saveAll(app) }, '💾 결과 전체 (JSON)') : null,
    r ? h('button', { class: 'ghost', title: 'R·T·흡수, 재료별 흡수, 층별 흡수, 회절 차수를 CSV로 저장 (엑셀에서 열림)', onclick: () => saveSummaryCSV(app, r) }, '요약 CSV') : null);
  let body;
  if (tab === 'path') body = pathView(app);
  else if (tab === 'conv') body = convView(app);
  else if (!r) body = h('div', { class: 'panel' }, h('div', { class: 'muted' }, app.busy === 'solve' ? '계산 중…' : '왼쪽에서 "이 조건 계산"을 누르세요.'));
  else {
    const stale = app.res.solveKey !== calcKey(app.P);
    const banner = stale ? h('div', { class: 'note', style: 'background:var(--warn-soft);color:var(--warn-ink)' }, '설정이 바뀌었습니다 — 지금 보이는 결과는 이전 설정(λ ' + r.lam + ' nm)입니다. 다시 계산하세요.') : null;
    let view;
    try { view = { sum: summaryView, xz: xzView, plan: planView, reg: regionsView, depth: depthView, orders: ordersView, modes: modesView }[tab](app, r); }
    catch (e) { console.error(e); view = h('div', { class: 'note err' }, `이 화면을 그리지 못했습니다: ${e.message}. "이 조건 계산"을 다시 눌러 보세요.`); }
    body = h('div', { style: 'display:flex;flex-direction:column;gap:12px' }, banner,
      app.server && !serverHasDetail(app) && ['xz', 'plan', 'modes', 'reg'].includes(tab) ? h('div', { class: 'note err' }, OLD_SERVER) : null, view);
  }
  const jc = tab === 'sum' ? judgeCard(app, [+app.P.calc.lam]) : null;
  el.replaceChildren(...[tabs, jc, body].filter(Boolean));
}

// Judgment card: are the orders enough (advice and the convergence check), does it fit this PC, are the material
// data and the model complete at these wavelengths, and a caution on the light index 1 for strong defects.
function convVerdict(app, s) {
  const pol = app.P.calc.pol, nv = s.rows.filter(r => r.factor === 'nv').sort((a, b) => a.nharm - b.nharm);
  if (nv.length < 2) return null;
  const a = nv[nv.length - 1], b = nv[nv.length - 2];
  const d = Math.max(Math.abs(polVal(a.R, pol) - polVal(b.R, pol)), Math.abs(polVal(a.T, pol) - polVal(b.T, pol)));
  return { d, text: `차수 ${b.nharm} → ${a.nharm}에서 R, T 변화 ${pct(d)}` + (d < 0.005 ? ' — 수렴' : d < 0.02 ? ' — 거의 수렴 (경향은 충분)' : ' — 수렴 안 됨: 차수를 늘리거나 경향으로만 보세요') };
}
function judgeCard(app, lams) {
  const c = app.cell, C = app.P.calc;
  lams = lams.filter(l => l > 0);
  if (!c || !lams.length) return null;
  const lmin = Math.min(...lams), lmax = Math.max(...lams), cn = cellNums(app, lmin), N = +C.nharm;
  const ram = app.server?.ramGB, gb = solveGB(N, cn.nd, cn.nl), ratio = cn.per / lmin;
  const s = app.res.converge, cv = s && s.settings?.lam === lmin && !s.partial ? convVerdict(app, s) : null;
  const goConv = h('button', { class: 'ghost small', style: 'padding:0 6px', disabled: !!app.busy || !app.server,
    title: `λ ${lmin} nm(가장 짧은 파장)에서 차수를 바꿔 가며 R, T를 계산합니다`,
    onclick: () => { C.lam = lmin; app.ui.kmode = 'single'; app.renderStage(); runConverge(app); } }, '수렴 확인');
  const rows = [
    [N >= cn.rt ? 'ok' : 'warn', `차수 ${N}: 반사 · 투과에 약 ${cn.rt}, 결함 신호 · 빛 분포에 약 ${cn.fd}개 필요 (λ ${lmin} nm, 주기 ${cn.per.toFixed(0)} nm).`],
    cv ? [cv.d < 0.005 ? 'ok' : cv.d < 0.02 ? 'warn' : 'bad', `수렴 확인 (λ ${lmin} nm): ${cv.text}.`]
      : ['info', `수렴 확인을 아직 안 했습니다 (가장 짧은 파장 ${lmin} nm에서 하면 됩니다).`, goConv],
    [ram && gb > ram * 0.85 ? 'bad' : ratio > 10 ? 'warn' : 'ok', `계산 하나에 메모리 ${gb < 0.1 ? '0.1 GB 미만' : `약 ${gb < 10 ? gb.toFixed(1) : gb.toFixed(0)} GB`}${ram ? ` (이 PC ${ram} GB)` : ''} · 주기/λ = ${ratio.toFixed(1)}` +
      (ratio > 10 ? ' — 파장보다 아주 큰 구조라 RCWA가 무겁습니다. 평평한 영역은 박막 반사율로 보는 근사가 맞습니다.' : '.')],
    ...matNotes(app, lams).map(t => ['warn', t + '.']),
  ];
  const sn = substrateNote(app, lmax);
  if (sn) rows.push(['warn', sn]);
  const D = app.ui.drawn?.D;
  if ((C.specReach || C.dispReach) && D) {
    const dn = defectNums(app, D, lmin);
    if (dn && dn.phase > 1) rows.push(['warn', `① 결함 위치 도달은 결함이 없는 구조의 빛입니다. 이 결함은 강해서 (위상 ≈ ${dn.phase.toFixed(1)} rad, |Δε| ${dn.de.toFixed(1)}) 결함 안의 실제 빛과 다를 수 있습니다 — 4단계 결함 검사의 확인 계산으로 보세요.`]);
  }
  return card(`판정 — ${rows.some(r => r[0] === 'bad') ? '먼저 고칠 것이 있습니다' : rows.some(r => r[0] === 'warn') ? '주의할 점이 있습니다' : '이 조건으로 계산해도 됩니다'}`, rows);
}

// The 스펙트럼 mode's result: the latest scan (spectrum of one angle, or the angle x wavelength map), with a switch
// to the other one when both exist.
function scanView(app) {
  const sp = app.res.spectrum, dp = app.res.dispersion;
  let which = app.ui.scan || (dp && !sp ? 'dispersion' : 'spectrum');
  if (which === 'dispersion' && !dp && sp) which = 'spectrum';
  if (which === 'spectrum' && !sp && dp) which = 'dispersion';
  const sw = sp && dp ? h('div', { class: 'seg', style: 'margin-bottom:8px' }, ...[['spectrum', `스펙트럼 (θ ${sp.settings?.theta ?? 0}°)`], ['dispersion', '각도 × 파장 지도']].map(([k, l]) =>
    h('button', { class: which === k ? 'on' : '', onclick: () => { app.ui.scan = k; renderCenter(app); } }, l))) : null;
  if (!sp && !dp) return h('div', { class: 'panel' }, h('div', { class: 'muted' }, app.busy === 'spectrum' || app.busy === 'dispersion' ? '계산 중…'
    : '왼쪽에서 파장·각도 범위를 정하고 계산하세요. 시작 θ = 끝 θ면 그 각도의 스펙트럼, 다르면 각도 × 파장 지도입니다. 파장마다(점마다) 병렬로 계산합니다.'));
  return h('div', {}, sw, which === 'dispersion' ? dispView(app) : specView(app));
}

const baseName = app => `${safeName(app.P.name)}_λ${app.res.solve.lam}nm_θ${app.res.solve.settings?.theta ?? 0}`;

function saveAll(app) {
  const c = app.cell;
  saveJSON({ project: app.P.name, saved: new Date().toISOString(), condition: app.res.solve.settings,
    cell: c && { a1: c.a1, a2: c.a2, oneD: c.oneD, center: c.center, info: c.info, layers: c.L.layers.map(L => ({ z_from_top: c.L.top - L.z0, d: L.d, key: L.key })) },
    materials: app.matMap(), result: app.res.solve,
    note: '장 분포 배열(E2, E, Su, Sz, Ab, mat 등)은 base64로 인코딩한 float32 (little-endian) 입니다.' }, baseName(app) + '_결과.json');
}

function saveSummaryCSV(app, r) {
  const E = r.energy, rows = [['항목', 's', 'p', '평균']];
  const add = (n, a) => rows.push([n, a[0], a[1], (a[0] + a[1]) / 2]);
  rows.push(['파장 (nm)', r.lam], ['입사각 θ (°)', r.settings?.theta], ['방위각 φ (°)', r.settings?.phi], ['푸리에 차수', r.nharm], []);
  add('반사 R', E.R); add('투과 T (기판)', E.T); add('흡수 (구조 안)', [1 - E.R[0] - E.T[0], 1 - E.R[1] - E.T[1]]); rows.push([]);
  rows.push(['재료별 흡수']);
  for (const [m, a] of Object.entries(r.absorption.materials)) add(matName(app, m), a);
  rows.push([], ['층', '깊이 (nm)', '두께 (nm)', '흡수 s', '흡수 p']);
  r.layers.forEach((L, i) => rows.push([i + 1, L.z0, L.d, E.A[0][i], E.A[1][i]]));
  rows.push([], ['회절 차수 m', 'n', '반사각 (°)', '방위 (°)', 'R s', 'R p', '투과각 (°)', 'T s', 'T p']);
  for (const o of r.orders) rows.push([o.m, o.n, o.thetaR, o.phi, o.R?.[0], o.R?.[1], o.thetaT, o.T?.[0], o.T?.[1]]);
  saveCSV(rows, baseName(app) + '_요약.csv');
}

const matName = (app, m) => app.P.materials.find(x => x.id === m)?.name || m;
const matColor = (app, m) => app.P.materials.find(x => x.id === m)?.color || '#999';

function tile(label, value, sub) {
  return h('div', { class: 'tile' }, h('div', { class: 'small muted' }, label), h('div', { class: 'big' }, value), sub ? h('div', { class: 'small muted' }, sub) : null);
}

function summaryView(app, r) {
  const pol = app.P.calc.pol, E = r.energy;
  const R = polVal(E.R, pol), T = polVal(E.T, pol), Atot = 1 - R - T;
  const bal = Math.max(...E.balance.map(Math.abs), ...(E.spurious || []));
  const mats = Object.entries(r.absorption.materials).map(([m, a]) => [m, polVal(a, pol)]).filter(([, a]) => a > 1e-5).sort((a, b) => b[1] - a[1]);
  const prop = r.orders.filter(o => o.R).length, propT = r.orders.filter(o => o.T).length;
  const S = r.flux.S.map(row => row), z = r.flux.z;
  const half = (() => { const ix = polIdx(pol); for (let i = 0; i < z.length; i++) { const v = ix.reduce((a, p) => a + S[p][i], 0) / ix.length; if (z[i] > 0 && v < 0.5 * (1 - R)) return z[i]; } return null; })();
  const sub = r.absorption.substrate;
  const text = [
    `λ ${r.lam} nm, ${pol === 'avg' ? '무편광' : pol + ' 편광'}: 들어온 빛의 ${pct(R)}가 반사되고, ${pct(Atot)}는 구조 안에서 흡수, ${pct(T)}는 기판(${matName(app, sub.mat)})으로 들어갑니다.`,
    mats.length ? `구조 안에서는 ${mats.slice(0, 3).map(([m, a]) => `${matName(app, m)} ${pct(a)}`).join(', ')} 순으로 흡수합니다.` : '구조 안의 재료는 이 파장에서 거의 흡수하지 않습니다.',
    half != null ? `구조로 들어간 빛의 절반이 표면에서 약 ${half.toFixed(0)} nm 깊이까지 사라집니다 (흡수 + 위로 되돌아감).` : `구조로 들어간 빛의 절반 이상이 바닥(${r.depth.toFixed(0)} nm)까지 내려갑니다.`,
    prop > 1 ? `반사 쪽 회절 차수가 0차 외에 ${prop - 1}개 더 전파합니다 (피치가 파장에 비해 큼).` : '반사 쪽은 0차(정반사)만 전파합니다 — 나머지 차수는 표면 근처에서 사라지는 소멸파입니다.',
  ];
  return h('div', { style: 'display:flex;flex-direction:column;gap:12px' },
    h('div', { class: 'tiles' }, tile('반사 R', pct(R), `s ${pct(E.R[0])} · p ${pct(E.R[1])}`), tile('흡수 (구조 안)', pct(Atot)),
      tile('투과 T (기판으로)', pct(T), `s ${pct(E.T[0])} · p ${pct(E.T[1])}`),
      tile('에너지 검산 오차', bal.toExponential(1), bal < 1e-3 ? '좋음 (투명 층의 가짜 흡수 포함)' : '차수를 늘려 보세요 (수렴 확인 탭)'),
      tile('계산', `${r.time.total.toFixed(1)} s`, `차수 ${r.nharm}개 · 전파 차수 R ${prop} / T ${propT}`)),
    h('div', { class: 'panel' }, h('h2', {}, '해설'), ...text.map(t => h('p', { style: 'margin:4px 0' }, t))),
    h('div', { class: 'panel' }, h('h2', {}, '재료별 흡수'), absorptionTable(app, r)));
}

function absorptionTable(app, r) {
  const rows = Object.entries(r.absorption.materials).sort((a, b) => (b[1][0] + b[1][1]) - (a[1][0] + a[1][1]));
  return h('table', { class: 'tbl' }, h('thead', {}, h('tr', {}, h('th', {}, '재료'), h('th', {}, 's'), h('th', {}, 'p'), h('th', {}, '평균'))),
    h('tbody', {}, ...rows.map(([m, a]) => h('tr', {}, h('td', {}, h('span', { class: 'sw', style: `background:${matColor(app, m)}` }), ' ', matName(app, m)),
      h('td', { class: 'mono' }, pct(a[0])), h('td', { class: 'mono' }, pct(a[1])), h('td', { class: 'mono' }, pct((a[0] + a[1]) / 2)))),
      h('tr', {}, h('td', {}, '기판 ', matName(app, r.absorption.substrate.mat), ' (투과)'), ...r.absorption.substrate.T.map(v => h('td', { class: 'mono' }, pct(v))),
        h('td', { class: 'mono' }, pct((r.absorption.substrate.T[0] + r.absorption.substrate.T[1]) / 2)))));
}

/* ---------- field maps ---------- */
function polArrays(list, pol) {
  const ix = polIdx(pol);
  const arrs = ix.map(i => f32(list[i]));
  if (arrs.length === 1) return arrs[0];
  const out = new Float32Array(arrs[0].length);
  for (let k = 0; k < out.length; k++) out[k] = (arrs[0][k] + arrs[1][k]) / 2;
  return out;
}

// |E_c|^2 of one Cartesian component (c = 0, 1, 2), polarization-averaged like polArrays.
function compIntensity(E, c, pol) {
  const ix = polIdx(pol);
  let out = null;
  for (const p of ix) {
    const re = f32(E[p][c][0]), im = f32(E[p][c][1]);
    if (!out) out = new Float32Array(re.length);
    for (let k = 0; k < re.length; k++) out[k] += (re[k] * re[k] + im[k] * im[k]) / ix.length;
  }
  return out;
}

const maxOf = a => { let m = 0; for (const x of a) if (x > m) m = x; return m; };
const ARROW_STEP = { off: 0, sparse: 24, normal: 15, dense: 9 };
const segBtns = (cur, list, set, title) => h('div', { class: 'seg', title }, ...list.map(([k, l, t]) => h('button', { class: cur === k ? 'on' : '', title: t, onclick: () => set(k) }, l)));

// Re-runs a detail picture against the solution of the shown result (the server keeps it, so this is quick).
const OLD_SERVER = '계산 서버가 이전 버전입니다 — AOS.bat 검은 창을 닫고 다시 실행하세요 (확대·사용자 단면·평면 깊이 추가·모드 애니메이션에 필요)';
const serverHasDetail = app => !!app.server?.caps?.includes('detail');

async function detail(app, requests, label) {
  if (!app.server || !app.res.solve || app.detailBusy) return null;
  if (!serverHasDetail(app)) { app.tray.error(OLD_SERVER); return null; }
  app.detailBusy = true;
  app.tray.start(label, false);
  try {
    const r = await runJob('detail', app.model(), { ...app.res.solve.settings, requests }, { onProgress: (f, m) => app.tray.progress(f, m) });
    app.tray.done(label.replace(/ 중$/, '') + ' 완료');
    return r;
  } catch (e) { app.tray.error('계산 오류: ' + e.message); console.error(e); return null; }
  finally { app.detailBusy = false; }
}

// Settings of the cross-section view (kept per browser session).
function xzState(app) {
  return app.ui.xz ??= { src: 'a1', q: 'log', dec: 3, arrows: 'normal', aspect: 'fit', comp: 1, views: {},
    custom: { dir: 'x', angle: 30, offset: 0, width: 1 }, pick: null };
}

// The cut M with only the down- or up-going light, from the server's cached solution (same direction, range and
// grid). Returns it when ready, else starts the request and returns null (the view shows the full field meanwhile).
function partCut(app, v, M, part) {
  const spec = { dir: M.axis === 'angle' ? M.angle : M.axis, offset: M.offset, s0: M.s[0], s1: M.s[M.s.length - 1],
    z0: M.z[0], z1: M.z[M.z.length - 1], nx: M.s.length, nz: M.z.length, part };
  const key = app.res.solveKey + '|' + JSON.stringify(spec);
  v.partRes ??= {};
  if (v.partRes[key]) return v.partRes[key];
  if (v.partBusy === key || app.detailBusy) return null;
  v.partBusy = key;
  detail(app, { cuts: [spec] }, part === 'down' ? '아래로 가는 빛 계산 중' : '위로 가는 빛 계산 중').then(d => {
    v.partBusy = null;
    if (d?.cuts?.[0]) { v.partRes = { [key]: d.cuts[0], ...Object.fromEntries(Object.entries(v.partRes).slice(-5)) }; app.renderStage(); }
  });
  return null;
}

function cutData(app, r, v) {
  const key = app.res.solveKey;
  if (v.src === 'custom' && v.customRes?.key === key) return v.customRes.cut;
  if (v.src === 'zoom' && v.zoomRes?.key === key) return v.zoomRes.cut;
  if (v.src === 'custom' || v.src === 'zoom') v.src = 'a1';
  return r.maps[v.src === 'perp' ? 1 : 0];
}

const cutTitle = M => {
  const a = M.axis === 'a1' ? 'a1 방향' : M.axis === 'perp' ? 'a1에 수직' : M.axis === 'x' ? 'X 방향' : M.axis === 'y' ? 'Y 방향' : `${M.angle.toFixed(0)}° 방향`;
  return `${a}${Math.abs(M.offset || 0) > 1e-6 ? `, 중심에서 ${M.offset.toFixed(1)} nm 옆` : ', 셀 중심을 지남'}`;
};

function xzView(app, r) {
  const v = xzState(app), pol = app.P.calc.pol;
  const M = cutData(app, r, v);
  if (!M.Ab && v.q === 'ab') v.q = 'log';                    // result from an older server: no absorption map
  const nx = M.s.length, nz = M.z.length;
  const mat = f32(M.mat);
  const ext = { x0: M.s[0], x1: M.s[nx - 1], y0: M.z[0], y1: M.z[nz - 1] };
  const barW = v.q === 'wave' && r.flux ? 140 : 0;          // the depth energy bar beside the animation
  const panelW = Math.max(360, (document.getElementById('kCenter')?.clientWidth || 900) - 300 - barW);
  const span = ext.x1 - ext.x0, depth = ext.y1 - ext.y0;
  let cssH = Math.min(640, Math.max(360, window.innerHeight - 360)), cssW = Math.min(panelW, cssH * span / depth);
  if (v.aspect === 'fit') cssW = Math.min(panelW, Math.max(cssW, 460));
  else if (cssW > panelW) { cssW = panelW; cssH = Math.max(120, cssW * depth / span); }
  cssW = Math.max(160, Math.round(cssW)); cssH = Math.round(cssH);
  const viewKey = v.src + '|' + app.res.solveKey;
  const view = v.views[viewKey] ??= {};
  const matLabel = (k, z) => (mat[k] ? matName(app, M.mats[mat[k] - 1]) : (z < 0 ? '공기' : '빈 공간'));
  // quantity
  let data, range, log = false, cmap = 'inferno', label, unit = '';
  if (v.q === 'log' || v.q === 'lin') { data = polArrays(M.E2, pol); label = '|E|²'; }
  else if (v.q === 'ex' || v.q === 'ey' || v.q === 'ez') { data = compIntensity(M.E, { ex: 0, ey: 1, ez: 2 }[v.q], pol); label = `|${{ ex: 'Ex', ey: 'Ey', ez: 'Ez' }[v.q]}|²`; }
  else if (v.q === 'ab' && M.Ab) { data = polArrays(M.Ab, pol); label = '흡수 밀도'; unit = ' /nm'; cmap = 'heat'; }
  if (data) {
    const hi = maxOf(data);
    log = v.q !== 'lin';
    range = log ? [Math.log10(hi || 1e-30) - v.dec, Math.log10(hi || 1e-30)] : [0, hi];
  }
  const arrows = ARROW_STEP[v.arrows] ? { u: polArrays(M.Su, pol), w: polArrays(M.Sz, pol), step: ARROW_STEP[v.arrows] } : null;
  const profileBox = h('div', { style: 'display:flex;gap:12px;flex-wrap:wrap;margin-top:10px' });
  let map;
  const opts = {
    nx, ny: nz, ext, cmap, range, log, mat, arrows, cssW, cssH, view, xlabel: '위치 (nm)', ylabel: '깊이 (nm, 아래로 +)',
    marker: v.pick && v.pick.key === viewKey ? v.pick : null,
    hover: (i, j, k, x, y, d) => `깊이 ${M.z[j].toFixed(1)} nm · 위치 ${M.s[i].toFixed(1)} nm<br>${v.q === 'wave' ? '순간값' : label} = ${fmtTick(d[k])}${unit}<br>${matLabel(k, M.z[j])}`,
    onClick: (x, y) => { v.pick = { x, y, key: viewKey }; app.renderStage(); },
    onView: () => { const b = document.getElementById('kZoomBtn'); if (b) b.disabled = !map?.zoomed(); },
  };
  let legend;
  if (v.q !== 'wave') {
    map = mapView({ ...opts, data });
    legend = colorbar(cmap, log ? 10 ** range[0] : 0, range[1] && log ? 10 ** range[1] : range[1], `${label}${unit}${log ? ` (로그, ${v.dec}자릿수)` : ''}`);
  } else {
    const p = pol === 'p' ? 1 : 0;
    // only the down- or up-going light: the same cut again from the server's solution, with that part
    const part = v.part || 'both', MP = part === 'both' ? M : partCut(app, v, M, part);
    const W = MP || M;
    const re = f32(W.E[p][v.comp][0]), im = f32(W.E[p][v.comp][1]);
    let mx = 0, over = 0; for (let k = 0; k < re.length; k++) { const a = Math.hypot(re[k], im[k]); mx = Math.max(mx, a); if (a > 1) over++; }
    // colour reference: the incident amplitude (the engine's fields are per unit incident |E|), its log, or this cut's
    // largest value (each picture on its own scale)
    const ws = v.wscale || 'inc', wdec = v.wdec || 2, ref = ws === 'max' ? mx || 1 : 1, cn = ['Ex', 'Ey', 'Ez'][v.comp];
    const buf = new Float32Array(re.length);
    let bar = null;
    const pctx = a => (a >= 0.1 ? (a * 100).toFixed(0) : (a * 100).toPrecision(2)) + ' %';
    map = mapView({ ...opts, data: buf, cmap: 'div', range: [-1, 1], log: false,
      onView: () => { opts.onView(); bar?.redraw(); },
      hover: (i, j, k) => { const a = Math.hypot(re[k], im[k]);
        return `깊이 ${M.z[j].toFixed(1)} nm · 위치 ${M.s[i].toFixed(1)} nm<br>진폭 |${cn}| = ${fmtTick(a)} (입사 대비 ${pctx(a)}, 에너지로 ${pctx(a * a)})<br>${matLabel(k, M.z[j])}`; } });
    const drawAt = frac => {
      const ph = -2 * Math.PI * frac, c = Math.cos(ph), s = Math.sin(ph);
      if (ws === 'log') for (let k = 0; k < re.length; k++) { const e = re[k] * c - im[k] * s, a = Math.abs(e); buf[k] = a > 0 ? Math.sign(e) * Math.max(0, 1 + Math.log10(a) / wdec) : 0; }
      else for (let k = 0; k < re.length; k++) buf[k] = (re[k] * c - im[k] * s) / ref;
      map.setData(buf);
    };
    bar = barW ? depthBar(app, r, view, cssH) : null;
    if (bar) map.bar = bar;
    map.renderAt = drawAt;
    const t0 = performance.now();
    const loop = () => {
      if (!map.isConnected) return;
      drawAt((performance.now() - t0) / (1000 * gifState(app).period) % 1);
      requestAnimationFrame(loop);
    };
    requestAnimationFrame(loop);
    legend = h('div', { class: 'small muted' },
      ws === 'inc' ? colorbar('div', -1, 1, `${cn} 순간값, 입사 진폭 = 1${over ? ` (입사보다 센 곳 ${pctx(over / re.length)}는 끝 색으로 포화, 최대 ${mx.toFixed(2)})` : ''}`)
        : ws === 'log' ? colorbar('div', -1, 1, `로그 진폭: 끝 색 = ±1 (입사), 가운데 회색 = ${10 ** -wdec} 이하 · 한 칸 = 10배`)
          : colorbar('div', -mx, mx, `${cn} 순간값, 이 단면의 최대 기준 (입사 = 1과 비교 불가)`),
      `${cn} 순간값 (${pol === 'p' ? 'p' : 's'} 편광, 파랑 − / 빨강 +). 색은 진폭이고 에너지는 진폭의 제곱입니다 (진폭 10 % = 에너지 1 %). `,
      part === 'both' ? '아래로 가는 빛과 경계에서 위로 반사된 빛이 겹친 전체 장입니다 — 반사가 크면 정상파(제자리에서 깜빡이는 무늬)가 섞여 파면이 끊기듯 움직입니다.'
        : part === 'down' ? (MP ? '각 층에서 아래로 가는 빛만: 파면이 아래로 내려가며 흡수로 약해지는 모습입니다 (공기 위는 입사광).' : '아래로 가는 빛을 계산하는 중… (지금은 전체 장)')
          : (MP ? '각 층에서 위로 가는 빛만: 경계와 패턴에서 반사되어 올라오는 빛입니다 (공기 위는 반사광, 기판에는 없음).' : '위로 가는 빛을 계산하는 중… (지금은 전체 장)'));
  }
  // profiles through the picked point
  if (v.pick && v.pick.key === viewKey && data) {
    const i = Math.max(0, Math.min(nx - 1, Math.round((v.pick.x - ext.x0) / span * (nx - 1))));
    const j = Math.max(0, Math.min(nz - 1, Math.round((v.pick.y - ext.y0) / depth * (nz - 1))));
    const col = M.z.map((_, jj) => data[jj * nx + i]), row = M.s.map((_, ii) => data[j * nx + ii]);
    profileBox.append(
      h('div', { style: 'flex:1;min-width:300px' }, h('div', { class: 'small', style: 'margin-bottom:2px' }, `깊이 방향 프로파일 (위치 ${M.s[i].toFixed(1)} nm)`),
        lineChart([{ name: label, color: SERIES[0], xs: M.z, ys: col }], { height: 180, xlabel: '깊이 (nm)', ylabel: label, logY: log && v.q !== 'ab' })),
      h('div', { style: 'flex:1;min-width:300px' }, h('div', { class: 'small', style: 'margin-bottom:2px' }, `가로 프로파일 (깊이 ${M.z[j].toFixed(1)} nm)`),
        lineChart([{ name: label, color: SERIES[1], xs: M.s, ys: row }], { height: 180, xlabel: '위치 (nm)', ylabel: label, logY: log && v.q !== 'ab' })));
  }
  const set = (k, val) => { v[k] = val; app.renderStage(); };
  const src = segBtns(v.src, [['a1', '① a1 방향'], ['perp', '② a1에 수직'],
    ...(v.customRes?.key === app.res.solveKey ? [['custom', '③ 사용자 단면']] : []), ...(v.zoomRes?.key === app.res.solveKey ? [['zoom', '🔍 확대 계산']] : [])], k => set('src', k), '보여 줄 단면');
  const ctrl = h('div', { style: 'display:flex;flex-direction:column;gap:6px;margin-bottom:8px' },
    h('div', { class: 'chips' }, src,
      segBtns(v.q, [['log', '|E|² 로그'], ['lin', '|E|² 선형'], ['ex', '|Ex|²'], ['ey', '|Ey|²'], ['ez', '|Ez|²'], ...(M.Ab ? [['ab', '흡수 밀도', '빛이 실제로 열로 사라지는 곳: k0·Im(ε)·|E|² (1/nm, 입사 에너지 기준)']] : []), ['wave', '순간 전기장']], k => set('q', k), '보여 줄 양')),
    h('div', { class: 'chips' },
      v.q === 'wave' ? segBtns(v.comp, [[0, 'Ex'], [1, 'Ey'], [2, 'Ez']], k => set('comp', k)) : null,
      v.q === 'wave' ? segBtns(v.wscale || 'inc', [['inc', '입사 = 1', '색 기준을 입사 진폭 1로 고정: 색이 곧 입사 대비 비율이고 다른 파장·구조와 같은 잣대'],
        ['log', '로그 진폭', '부호는 그대로, 크기를 로그로: 1, 0.1, 0.01이 같은 간격이라 깊은 곳의 약한 빛도 보임'], ['max', '단면 최대', '이 그림의 가장 센 곳을 끝 색으로 (그림마다 기준이 다름)']], k => set('wscale', k), '색 기준') : null,
      v.q === 'wave' && v.wscale === 'log' ? h('label', { class: 'small' }, '범위 ', h('select', { onchange: e => set('wdec', +e.target.value) }, ...[1, 2, 3, 4].map(n => h('option', { value: n, selected: (v.wdec || 2) === n }, `${n}자릿수 (진폭 ${10 ** -n}까지)`)))) : null,
      v.q === 'wave' ? segBtns(v.part || 'both', [['both', '전체', '아래로 가는 빛 + 위로 반사된 빛 (실제 장)'], ['down', '↓ 아래로 가는 빛', '각 층의 아래로 가는 모드만 (투과되는 빛의 흐름)'],
        ['up', '↑ 위로 가는 빛', '각 층의 위로 가는 모드만 (반사되어 올라오는 빛)']], k => set('part', k), '진행 방향') : null,
      v.q !== 'lin' && v.q !== 'wave' ? h('label', { class: 'small' }, '범위 ', h('select', { onchange: e => set('dec', +e.target.value) }, ...[2, 3, 4, 5, 6].map(n => h('option', { value: n, selected: v.dec === n }, `${n}자릿수`)))) : null,
      h('label', { class: 'small' }, '에너지 흐름 ', h('select', { onchange: e => set('arrows', e.target.value) }, ...[['off', '끔'], ['sparse', '성김'], ['normal', '보통'], ['dense', '촘촘']].map(([k, l]) => h('option', { value: k, selected: v.arrows === k }, l)))),
      segBtns(v.aspect, [['fit', '폭 맞춤'], ['true', '실제 비율']], k => set('aspect', k)),
      h('button', { id: 'kZoomBtn', disabled: true, title: '지금 확대해 보이는 범위만 고해상도로 다시 계산합니다 (서버에 남은 해를 써서 빠름)', onclick: () => zoomRecalc(app, v, M, view) }, '🔍 보이는 범위 고해상도'),
      h('button', { class: 'ghost', title: '확대를 풀고 전체 보기 (더블클릭과 같음)', onclick: () => { for (const k of ['x0', 'x1', 'y0', 'y1']) delete view[k]; v.pick = null; app.renderStage(); } }, '⤢ 전체'),
      h('span', { style: 'flex:1' }),
      h('button', { class: 'ghost', title: '지금 보이는 그림(축 포함)을 PNG로 저장', onclick: () => savePNG(map, `${baseName(app)}_단면_${v.q}.png`) }, 'PNG'),
      data ? h('button', { class: 'ghost', title: '이 단면의 값 전체를 CSV 표로 저장 (행 = 깊이, 열 = 위치)', onclick: () => saveMapCSV(M, data, `${label}${unit}`, `${baseName(app)}_단면_${v.q}.csv`) }, 'CSV') : null,
      v.q === 'wave' ? h('button', { class: 'ghost', title: '순간 전기장 애니메이션을 동영상(2주기)으로 저장', onclick: () => saveVideo(app, [map], 3.2, `${baseName(app)}_단면_${['Ex', 'Ey', 'Ez'][v.comp]}${v.part && v.part !== 'both' ? '_' + v.part : ''}`) }, '🎬 동영상 저장') : null,
      v.q === 'wave' ? gifButton(app, 'xz') : null),
    v.q === 'wave' && gifState(app).open === 'xz' ? gifPanel(app, () => saveGIF(app, [map], map.renderAt, `${baseName(app)}_단면_${['Ex', 'Ey', 'Ez'][v.comp]}${v.part && v.part !== 'both' ? '_' + v.part : ''}`)) : null);
  const side = h('div', { style: 'width:230px;flex:none;display:flex;flex-direction:column;gap:10px' },
    cutLocator(app, r, M), customCutForm(app, v),
    h('div', { class: 'small muted' }, '휠 = 확대 · 드래그 = 이동 · 더블클릭 = 전체 · 클릭 = 그 점의 프로파일. 흰 선 = 재료 경계, 하늘색 화살표 = 에너지 흐름(포인팅 벡터, 길이 ∝ √세기).'));
  setTimeout(() => { const b = document.getElementById('kZoomBtn'); if (b) b.disabled = !map.zoomed(); }, 0);
  return h('div', { class: 'panel' },
    h('div', { class: 'panel-h' }, h('h2', {}, '단면 장 분포'), h('span', { class: 'sp' }), h('span', { class: 'small muted' }, `${cutTitle(M)} · ${pol === 'avg' ? '무편광' : pol + ' 편광'}`)),
    ctrl,
    h('div', { style: 'display:flex;gap:14px;align-items:flex-start' }, h('div', { style: 'display:flex;gap:4px;align-items:flex-start' }, h('div', {}, map, h('div', { style: 'margin:6px 0 0 54px' }, legend)), map?.bar || null), side),
    profileBox);
}

// Net downward energy versus depth beside the animation, on the map's depth axis (follows its zoom): the cell
// average of the period-averaged flow (incident = 1, the same curve as the 깊이별 에너지 tab), with the depths where it
// falls to 50 %, 10 % and 1 % of the incident light.
function depthBar(app, r, view, cssH) {
  const ix = polIdx(app.P.calc.pol), z = r.flux.z;
  const S = z.map((_, i) => ix.reduce((a, p) => a + r.flux.S[p][i], 0) / ix.length);
  const Wd = 136, Mt = 6, Mb = 30, H = cssH + Mt + Mb, xl = 6, xr = Wd - 8, dpr = devicePixelRatio || 1;
  const cv = h('canvas', { style: `width:${Wd}px;height:${H}px;display:block` });
  cv.width = Math.round(Wd * dpr); cv.height = Math.round(H * dpr);
  const g = cv.getContext('2d'), css = k => getComputedStyle(document.documentElement).getPropertyValue(k).trim();
  const pc = a => (a >= 0.1 ? (a * 100).toFixed(0) : (a * 100).toPrecision(2)) + ' %';
  const cross = [0.5, 0.1, 0.01].map(t => { for (let i = 1; i < z.length; i++) if (z[i] > 0 && S[i] < t && S[i - 1] >= t) return [t, z[i - 1] + (S[i - 1] - t) / (S[i - 1] - S[i]) * (z[i] - z[i - 1])]; return null; }).filter(Boolean);
  const at = zz => { let i = 1; while (i < z.length - 1 && z[i] < zz) i++; const f = Math.min(1, Math.max(0, (zz - z[i - 1]) / ((z[i] - z[i - 1]) || 1))); return S[i - 1] + f * (S[i] - S[i - 1]); };
  const draw = () => {
    const Y = zz => Mt + (zz - view.y0) / (view.y1 - view.y0) * cssH, X = a => xl + Math.max(0, Math.min(1, a)) * (xr - xl);
    g.setTransform(dpr, 0, 0, dpr, 0, 0); g.clearRect(0, 0, Wd, H);
    const ink = css('--muted') || '#888';
    g.save(); g.beginPath(); g.rect(xl, Mt, xr - xl, cssH); g.clip();
    g.fillStyle = 'rgba(128,128,128,.08)'; g.fillRect(xl, Mt, xr - xl, cssH);
    g.strokeStyle = 'rgba(128,128,128,.35)'; g.lineWidth = 1;
    for (const a of [0.5, 1]) { g.beginPath(); g.moveTo(X(a), Mt); g.lineTo(X(a), Mt + cssH); g.stroke(); }
    g.fillStyle = 'rgba(28,126,214,.35)'; g.strokeStyle = '#1c7ed6'; g.lineWidth = 1.5;
    g.beginPath(); g.moveTo(X(0), Y(z[0])); z.forEach((zz, i) => g.lineTo(X(S[i]), Y(zz))); g.lineTo(X(0), Y(z[z.length - 1])); g.closePath(); g.fill();
    g.beginPath(); z.forEach((zz, i) => (i ? g.lineTo(X(S[i]), Y(zz)) : g.moveTo(X(S[i]), Y(zz)))); g.stroke();
    g.font = '11px sans-serif'; g.setLineDash([4, 3]); g.strokeStyle = '#d03b3b'; g.fillStyle = '#d03b3b';
    for (const [t, zz] of cross) { const y = Y(zz); g.beginPath(); g.moveTo(xl, y); g.lineTo(xr, y); g.stroke(); g.fillText(`${pc(t)} · ${zz.toFixed(0)} nm`, xl + 3, y - 3); }
    g.setLineDash([]); g.restore();
    g.fillStyle = ink; g.font = '10px sans-serif'; g.textAlign = 'center';
    [[0, '0'], [0.5, '50'], [1, '100 %']].forEach(([a, l]) => g.fillText(l, Math.min(X(a), xr - 14), Mt + cssH + 12));
    g.fillText('아래로 흐르는 에너지', (xl + xr) / 2, Mt + cssH + 25); g.textAlign = 'left';
  };
  draw();
  cv.onmousemove = e => { const b = cv.getBoundingClientRect(), y = e.clientY - b.top; if (y < Mt || y > Mt + cssH) return;
    const zz = view.y0 + (y - Mt) / cssH * (view.y1 - view.y0); cv.title = `깊이 ${zz.toFixed(0)} nm: 입사의 ${pc(Math.max(0, at(zz)))}가 이 깊이를 아래로 지나감 (셀 평균, 아래 − 위)`; };
  cv.redraw = draw;
  return cv;
}

function saveMapCSV(M, data, label, name) {
  const nx = M.s.length, rows = [[`${label} — 행: 깊이 (nm), 열: 위치 (nm)`], ['깊이 \\ 위치', ...M.s]];
  M.z.forEach((z, j) => rows.push([z, ...Array.from(data.subarray(j * nx, (j + 1) * nx))]));
  saveCSV(rows, name);
}

async function saveVideo(app, canvases, seconds, name) {
  app.tray.start('동영상 녹화 중', false);
  try { const ext = await recordCanvases(canvases, seconds, name, f => app.tray.progress(f)); app.tray.done(`동영상 저장 완료 (${ext})`); }
  catch (e) { app.tray.error(e.message); }
}

// GIF settings (kept in this browser): period = seconds per wave cycle (also the speed on screen), frames per cycle,
// maximum width, repeat count.
const GIF_KEY = 'aos.gif.v1';
function gifState(app) {
  if (!app.ui.gif) {
    let saved = {};
    try { saved = JSON.parse(localStorage.getItem(GIF_KEY) || '{}'); } catch {}
    app.ui.gif = { period: 1.6, frames: 24, maxW: 760, loops: 0, ...saved, open: null };
  }
  return app.ui.gif;
}
const keepGif = g => { try { localStorage.setItem(GIF_KEY, JSON.stringify({ period: g.period, frames: g.frames, maxW: g.maxW, loops: g.loops })); } catch {} };

function gifButton(app, where) {
  const g = gifState(app);
  return h('button', { class: g.open === where ? 'on-tool' : 'ghost', title: '반복 GIF로 저장 — 속도·부드러움·크기·반복 횟수를 정합니다',
    onclick: () => { g.open = g.open === where ? null : where; app.renderStage(); } }, g.open === where ? 'GIF 설정 닫기' : 'GIF 저장 ▾');
}

function gifPanel(app, save) {
  const g = gifState(app);
  const set = (k, v) => { g[k] = v; keepGif(g); app.renderStage(); };
  const delay = Math.max(2, Math.round(g.period * 100 / g.frames));
  const real = delay * g.frames / 100;
  const opt = (k, list, fmt) => h('select', { onchange: e => set(k, +e.target.value) }, ...list.map(x => h('option', { value: x, selected: +g[k] === x }, fmt(x))));
  return h('div', { class: 'tile', style: 'display:flex;gap:14px;align-items:flex-end;flex-wrap:wrap;margin:6px 0 10px;padding:10px 12px' },
    h('div', { class: 'field', style: 'margin:0' }, h('label', { title: '파면이 한 주기 움직이는 데 걸리는 시간. 작을수록 빠름. 화면 애니메이션도 이 속도로 바뀝니다' }, '한 주기 시간 (초, 작을수록 빠름)'),
      h('div', { style: 'display:flex;gap:6px;align-items:center' },
        h('input', { type: 'range', min: 0.3, max: 6, step: 0.1, value: g.period, style: 'width:140px', oninput: e => { g.period = +e.target.value; keepGif(g); e.target.nextSibling.textContent = `${g.period.toFixed(1)} s`; }, onchange: () => app.renderStage() }),
        h('span', { class: 'mono small', style: 'width:42px' }, `${g.period.toFixed(1)} s`))),
    h('div', { class: 'field', style: 'margin:0' }, h('label', { title: '한 주기를 몇 장으로 나눌지. 많을수록 부드럽지만 파일이 커짐' }, '주기당 프레임 (부드러움)'), opt('frames', [8, 12, 16, 24, 36, 48, 60], x => `${x}장`)),
    h('div', { class: 'field', style: 'margin:0' }, h('label', {}, '최대 폭'), opt('maxW', [400, 560, 760, 1000, 1400, 0], x => (x ? `${x} px` : '원본 크기'))),
    h('div', { class: 'field', style: 'margin:0' }, h('label', {}, '반복'), opt('loops', [0, 1, 2, 3, 5], x => (x === 0 ? '무한 반복' : x === 1 ? '1번만 재생' : `${x}번 재생`))),
    h('div', { class: 'small muted', style: 'max-width:230px' }, `프레임 간격 ${delay * 10} ms (약 ${(100 / delay).toFixed(0)} fps), 한 주기 실제 ${real.toFixed(2)} s.${delay === 2 ? ' 20 ms보다 짧게는 브라우저가 느리게 재생하므로 프레임 수를 줄였습니다.' : ''}`),
    h('button', { class: 'pri', disabled: !!app.gifBusy, onclick: save }, 'GIF 만들기'));
}

async function saveGIF(app, canvases, renderAt, name) {
  const g = gifState(app);
  const delay = Math.max(2, Math.round(g.period * 100 / g.frames));
  app.gifBusy = true;
  app.tray.start('GIF 만드는 중', false);
  try {
    const r = await recordGIF(canvases, renderAt, name, f => app.tray.progress(f, f < 0.3 ? '프레임 그리기' : '압축'), { frames: g.frames, delay, maxW: g.maxW, loops: g.loops });
    app.tray.done(`GIF 저장 완료 · ${r.W}×${r.H}, ${g.frames}장, ${(r.size / 1e6).toFixed(1)} MB`);
  } catch (e) { app.tray.error('GIF 저장 오류: ' + e.message); console.error(e); }
  app.gifBusy = false;
}

// Re-computes the zoomed window of the current cut at full resolution.
async function zoomRecalc(app, v, M, view) {
  const spec = { dir: M.axis === 'angle' ? M.angle : M.axis, offset: M.offset, s0: view.x0, s1: view.x1, z0: view.y0, z1: view.y1, nx: 220, nz: 320 };
  const d = await detail(app, { cuts: [spec] }, '확대 범위 다시 계산 중');
  if (!d) return;
  v.zoomRes = { key: app.res.solveKey, cut: d.cuts[0] }; v.src = 'zoom'; v.pick = null;
  app.renderStage();
}

function customCutForm(app, v) {
  const c = v.custom;
  const run = async () => {
    const dir = c.dir === 'angle' ? +c.angle : c.dir;
    const L = (app.res.solve.maps[0].L + app.res.solve.maps[1].L) / 2;   // only to scale the width choice
    const spec = { dir, offset: +c.offset || 0, nx: 220, nz: 400 };
    if (+c.width !== 1) { spec.s0 = -L * c.width; spec.s1 = L * c.width; }
    const d = await detail(app, { cuts: [spec] }, '단면 계산 중');
    if (!d) return;
    v.customRes = { key: app.res.solveKey, cut: d.cuts[0] }; v.src = 'custom'; v.pick = null;
    app.renderStage();
  };
  return h('div', { class: 'tile', style: 'padding:8px 10px' },
    h('div', { class: 'small', style: 'font-weight:600;margin-bottom:4px' }, '사용자 단면'),
    h('div', { class: 'field' }, h('label', {}, '방향'), h('select', { onchange: e => { c.dir = e.target.value; app.renderStage(); } },
      ...[['x', 'X 축'], ['y', 'Y 축'], ['a1', 'a1 방향'], ['perp', 'a1에 수직'], ['angle', '각도 지정']].map(([k, l]) => h('option', { value: k, selected: c.dir === k }, l)))),
    c.dir === 'angle' ? h('div', { class: 'field' }, h('label', {}, '각도 (°, X축에서)'), h('input', { type: 'number', step: 5, value: c.angle, onchange: e => { c.angle = +e.target.value; } })) : null,
    h('div', { class: 'field' }, h('label', { title: '단면을 셀 중심에서 옆으로 옮기는 거리. 0 = 홀 중심을 지남' }, '옆으로 이동 (nm)'), h('input', { type: 'number', step: 5, value: c.offset, onchange: e => { c.offset = +e.target.value; } })),
    h('div', { class: 'field' }, h('label', {}, '폭'), h('select', { onchange: e => { c.width = +e.target.value; } }, ...[[1, '반복 2개'], [2, '반복 4개'], [3, '반복 6개']].map(([k, l]) => h('option', { value: k, selected: +c.width === k }, l)))),
    h('button', { class: 'pri', style: 'width:100%', disabled: !!app.detailBusy, onclick: run }, '이 단면 계산'));
}

// Small top view (first plan-view depth) with the cut line drawn on it.
function cutLocator(app, r, M) {
  const P = r.plan, m = P.maps[0], c = app.cell;
  if (!m || !c || !M.center || !M.dir || P.nu == null) return null;
  const size = 220, { nu, nw, Lu, Lw } = P;
  const cssW = Lu >= Lw ? size : Math.round(size * Lu / Lw), cssH = Lu >= Lw ? Math.round(size * Lw / Lu) : size;
  const cv = h('canvas', { width: nu, height: nw, style: `width:${cssW}px;height:${cssH}px;image-rendering:pixelated;border-radius:6px;display:block` });
  const g = cv.getContext('2d'), img = g.createImageData(nu, nw), mat = f32(m.mat);
  const hex = s => [1, 3, 5].map(i => parseInt(s.slice(i, i + 2), 16));
  for (let k = 0; k < nu * nw; k++) {
    const col = mat[k] ? hex(matColor(app, m.mats[mat[k] - 1])) : [235, 238, 243];
    img.data[k * 4] = col[0]; img.data[k * 4 + 1] = col[1]; img.data[k * 4 + 2] = col[2]; img.data[k * 4 + 3] = 255;
  }
  g.putImageData(img, 0, 0);
  const ov = h('canvas', { style: `position:absolute;left:0;top:0;width:${cssW}px;height:${cssH}px;pointer-events:none` });
  ov.width = cssW * 2; ov.height = cssH * 2;
  const o = ov.getContext('2d'); o.scale(2, 2);
  // plan coordinates: origin at the cell center, u along a1 (right), w perpendicular (up)
  const a1 = c.a1, L1 = Math.hypot(...a1), u = [a1[0] / L1, a1[1] / L1], w = [-u[1], u[0]], c0 = [(c.a1[0] + c.a2[0]) / 2, (c.a1[1] + c.a2[1]) / 2];
  const toPx = p => { const d = [p[0] - c0[0], p[1] - c0[1]]; const pu = d[0] * u[0] + d[1] * u[1], pw = d[0] * w[0] + d[1] * w[1]; return [(pu + Lu) / (2 * Lu) * cssW, (Lw - pw) / (2 * Lw) * cssH]; };
  const p0 = toPx([M.center[0] + M.s[0] * M.dir[0], M.center[1] + M.s[0] * M.dir[1]]), p1 = toPx([M.center[0] + M.s.at(-1) * M.dir[0], M.center[1] + M.s.at(-1) * M.dir[1]]);
  o.strokeStyle = '#ffd400'; o.lineWidth = 3; o.beginPath(); o.moveTo(...p0); o.lineTo(...p1); o.stroke();
  o.strokeStyle = '#111'; o.lineWidth = 1; o.beginPath(); o.moveTo(...p0); o.lineTo(...p1); o.stroke();
  return h('div', {}, h('div', { class: 'small', style: 'margin-bottom:4px' }, `단면 위치 (위에서 본 깊이 ${m.z.toFixed(0)} nm)`),
    h('div', { style: `position:relative;width:${cssW}px;height:${cssH}px` }, cv, ov));
}

// Plan views: the depths computed with the result, plus any depth on demand.
function planView(app, r) {
  const pol = app.P.calc.pol, P = r.plan;
  const v = app.ui.plan ??= { log: true, dec: 3, z: Math.round(r.depth / 2), extra: null, views: {} };
  const key = app.res.solveKey;
  const maps = [...P.maps, ...(v.extra?.key === key ? v.extra.maps : [])];
  const size = 280, { nu, nw, Lu, Lw } = P;
  const cssW = Lu >= Lw ? size : Math.round(size * Lu / Lw), cssH = Lu >= Lw ? Math.round(size * Lw / Lu) : size;
  const cards = maps.map((m, idx) => {
    const data = polArrays(m.E2, pol), mat = f32(m.mat), hi = maxOf(data);
    const view = v.views[key + '|' + m.z] ??= {};
    const map = mapView({ data, nx: nu, ny: nw, ext: { x0: -Lu, x1: Lu, y0: -Lw, y1: Lw }, cmap: 'inferno', mat, view, cssW, cssH,
      log: v.log, range: v.log ? [Math.log10(hi || 1e-30) - v.dec, Math.log10(hi || 1e-30)] : [0, hi], xlabel: 'a1 방향 (nm)', ylabel: '수직 방향 (nm)',
      hover: (i, j, k, x, y, d) => `|E|² = ${fmtTick(d[k])}<br>${mat[k] ? matName(app, m.mats[mat[k] - 1]) : '빈 공간'}` });
    return h('div', {}, h('div', { class: 'small', style: 'margin-bottom:4px;display:flex;gap:6px;align-items:center' }, `깊이 ${m.z.toFixed(0)} nm · 최대 |E|² ${fmtTick(hi)}${idx >= P.maps.length ? ' (추가)' : ''}`,
      h('button', { class: 'ghost', style: 'padding:0 6px', title: 'PNG 저장', onclick: () => savePNG(map, `${baseName(app)}_평면_${m.z.toFixed(0)}nm.png`) }, 'PNG')), map);
  });
  const depthIn = h('input', { type: 'number', step: 1, value: v.z, style: 'width:90px', onchange: e => { v.z = +e.target.value; slider.value = v.z; add(); } });
  const slider = h('input', { type: 'range', min: 0, max: Math.round(r.depth), step: 1, value: v.z, style: 'width:260px', title: '놓으면 그 깊이의 평면 그림을 계산해 추가합니다',
    oninput: e => { v.z = +e.target.value; depthIn.value = v.z; }, onchange: () => add() });
  async function add() {
    const d = await detail(app, { plan: { depths: [v.z], ng: 110 } }, `깊이 ${v.z} nm 평면 계산 중`);
    if (!d) return;
    const prev = v.extra?.key === key ? v.extra.maps : [];
    v.extra = { key, maps: [...prev.filter(x => Math.abs(x.z - v.z) > 1e-6), ...d.plan.maps].slice(-6) };
    app.renderStage();
  }
  return h('div', { class: 'panel' }, h('div', { class: 'panel-h' }, h('h2', {}, '평면 장 분포'), h('span', { class: 'sp' }),
    h('span', { class: 'small muted' }, `가로 = a1 방향, 세로 = 그에 수직 (실제 비율) · ${pol === 'avg' ? '무편광' : pol + ' 편광'}`)),
    h('div', { class: 'chips', style: 'margin-bottom:8px' },
      h('span', { class: 'small' }, '깊이'), slider, depthIn, h('span', { class: 'small' }, 'nm'),
      h('button', { class: 'pri', disabled: !!app.detailBusy, onclick: add }, '이 깊이 추가'),
      v.extra?.key === key ? h('button', { class: 'ghost', onclick: () => { v.extra = null; app.renderStage(); } }, '추가한 그림 지우기') : null,
      segBtns(v.log, [[true, '로그'], [false, '선형']], k => { v.log = k; app.renderStage(); }),
      v.log ? h('select', { onchange: e => { v.dec = +e.target.value; app.renderStage(); } }, ...[2, 3, 4, 5].map(n => h('option', { value: n, selected: v.dec === n }, `${n}자릿수`))) : null),
    h('div', { class: 'small muted', style: 'margin-bottom:8px' }, '슬라이더를 놓거나 깊이를 입력하면 그 깊이의 그림이 계산되어 오른쪽에 추가됩니다 (최근 6개). 휠 = 확대 · 드래그 = 이동 · 더블클릭 = 전체. 층 경계 바로 위·아래를 비교하면 빛이 어느 재료로 옮겨 가는지 보입니다.'),
    h('div', { style: 'display:flex;gap:16px;flex-wrap:wrap' }, ...cards));
}

function depthView(app, r) {
  const z = r.flux.z, S = r.flux.S;
  const series = [0, 1].map(p => ({ name: `${'sp'[p]} 편광`, color: SERIES[p], xs: z, ys: S[p], dash: p === 1 }));
  const layers = r.layers, pol = app.P.calc.pol;
  const A = layers.map((_, i) => [r.energy.A[0][i], r.energy.A[1][i]]);     // energy.A is [pol][layer]
  // absorbed fraction per nm of depth for every layer, drawn as steps
  const xs = [], ys = [];
  layers.forEach((L, i) => { const a = polVal(A[i], pol) / L.d; xs.push(L.z0, L.z0 + L.d); ys.push(a, a); });
  const top = layers.map((L, i) => [i, polVal(A[i], pol)]).sort((a, b) => b[1] - a[1]).slice(0, 8);
  return h('div', { style: 'display:flex;flex-direction:column;gap:12px' },
    h('div', { class: 'panel' }, h('div', { class: 'panel-h' }, h('h2', {}, '아래로 흐르는 에너지 (주기 평균)'), h('span', { class: 'sp' }),
      h('button', { class: 'ghost', onclick: () => saveCSV([['깊이 (nm)', '아래 흐름 s', '아래 흐름 p'], ...z.map((zz, i) => [zz, S[0][i], S[1][i]])], `${baseName(app)}_깊이별에너지.csv`) }, 'CSV')),
      h('div', { class: 'small muted', style: 'margin-bottom:6px' }, '깊이 z에서 아래로 지나가는 빛의 양 (입사 = 1). 표면 위에서는 1 − R, 기판에 닿으면 T. 줄어든 만큼 그 사이에서 흡수된 것입니다.'),
      lineChart(series, { height: 240, xlabel: '깊이 (nm)', ylabel: '아래로 흐르는 에너지', zeroFloor: true })),
    h('div', { class: 'panel' }, h('h2', {}, '깊이별 흡수 밀도'),
      h('div', { class: 'small muted', style: 'margin-bottom:6px' }, `층마다 흡수량을 두께로 나눈 값 (1/nm, ${pol === 'avg' ? '무편광' : pol + ' 편광'}).`),
      xs.length ? lineChart([{ name: '흡수 밀도', color: SERIES[1], xs, ys }], { height: 200, xlabel: '깊이 (nm)', ylabel: '흡수 / nm', zeroFloor: true }) : h('div', { class: 'muted' }, '층 없음'),
      h('h3', {}, '흡수가 큰 층'),
      h('table', { class: 'tbl' }, h('thead', {}, h('tr', {}, h('th', {}, '층'), h('th', {}, '깊이 (nm)'), h('th', {}, '두께'), h('th', {}, '흡수'), h('th', {}, '재료별'))),
        h('tbody', {}, ...top.map(([i, a]) => h('tr', {}, h('td', {}, i + 1), h('td', { class: 'mono' }, layers[i].z0.toFixed(1)), h('td', { class: 'mono' }, layers[i].d.toFixed(1)), h('td', { class: 'mono' }, pct(a)),
          h('td', { class: 'small' }, Object.entries(r.absorption.layers[i]).filter(([, v]) => polVal(v, pol) > 1e-6).map(([m, v]) => `${matName(app, m)} ${pct(polVal(v, pol))}`).join(' · '))))))));
}

function ordersView(app, r) {
  const pol = app.P.calc.pol;
  const S = 300, cv = h('canvas', { width: S * 2, height: S * 2, style: `width:${S}px;height:${S}px` });
  const g = cv.getContext('2d'); g.scale(2, 2);
  const css = v => getComputedStyle(document.documentElement).getPropertyValue(v).trim();
  const maxK = Math.max(1.05, ...r.orders.map(o => Math.hypot(o.kx, o.ky) * 1.1));
  const X = k => S / 2 + k / maxK * S / 2 * 0.95, Y = k => S / 2 - k / maxK * S / 2 * 0.95;
  g.strokeStyle = css('--line-2'); g.lineWidth = 1;
  g.beginPath(); g.arc(S / 2, S / 2, (X(1) - S / 2), 0, 7); g.stroke();
  g.fillStyle = css('--muted'); g.font = '11px system-ui'; g.fillText('공기 (전파 한계)', X(0.72), Y(-0.98));
  g.beginPath(); g.moveTo(X(-maxK), Y(0)); g.lineTo(X(maxK), Y(0)); g.moveTo(X(0), Y(-maxK)); g.lineTo(X(0), Y(maxK)); g.stroke();
  for (const o of r.orders) {
    if (o.R) { const p = polVal(o.R, pol); g.fillStyle = SERIES[0]; g.globalAlpha = 0.85; g.beginPath(); g.arc(X(o.kx), Y(o.ky), 3 + 18 * Math.sqrt(p), 0, 7); g.fill(); g.globalAlpha = 1; }
    if (o.T) { const p = polVal(o.T, pol); g.strokeStyle = SERIES[1]; g.lineWidth = 2; g.beginPath(); g.arc(X(o.kx), Y(o.ky), 3 + 18 * Math.sqrt(p), 0, 7); g.stroke(); }
    g.fillStyle = css('--ink-2'); g.fillText(`(${o.m},${o.n})`, X(o.kx) + 6, Y(o.ky) - 6);
  }
  const rows = r.orders.map(o => h('tr', {}, h('td', { class: 'mono' }, `(${o.m}, ${o.n})`),
    h('td', { class: 'mono' }, o.R ? o.thetaR.toFixed(1) + '°' : '—'), h('td', { class: 'mono' }, o.phi.toFixed(0) + '°'),
    h('td', { class: 'mono' }, o.R ? pct(o.R[0]) : '—'), h('td', { class: 'mono' }, o.R ? pct(o.R[1]) : '—'),
    h('td', { class: 'mono' }, o.T ? o.thetaT.toFixed(1) + '°' : '—'), h('td', { class: 'mono' }, o.T ? pct(o.T[0]) : '—'), h('td', { class: 'mono' }, o.T ? pct(o.T[1]) : '—')));
  return h('div', { class: 'panel' }, h('div', { class: 'panel-h' }, h('h2', {}, '전파하는 회절 차수'), h('span', { class: 'sp' }),
    h('button', { class: 'ghost', onclick: () => saveCSV([['m', 'n', '반사각 (°)', '방위 (°)', 'R s', 'R p', '투과각 (°)', 'T s', 'T p'], ...r.orders.map(o => [o.m, o.n, o.thetaR, o.phi, o.R?.[0], o.R?.[1], o.thetaT, o.T?.[0], o.T?.[1]])], `${baseName(app)}_회절차수.csv`) }, 'CSV')),
    h('div', { class: 'small muted', style: 'margin-bottom:8px' }, '(m, n) = 역격자 벡터 m·b1 + n·b2 만큼 꺾인 빛. 큰 원 = 공기에서 전파할 수 있는 한계 (|k∥| = k0). 채운 점 = 반사, 빈 원 = 기판으로 투과, 크기 ∝ √세기.'),
    h('div', { style: 'display:flex;gap:18px;flex-wrap:wrap;align-items:flex-start' }, cv,
      h('table', { class: 'tbl' }, h('thead', {}, h('tr', {}, h('th', {}, '차수'), h('th', {}, '반사각'), h('th', {}, '방위'), h('th', {}, 'R s'), h('th', {}, 'R p'), h('th', {}, '투과각'), h('th', {}, 'T s'), h('th', {}, 'T p'))),
        h('tbody', {}, ...rows))));
}

function modesView(app, r) {
  const list = r.modes.filter(m => !m.uniform);
  if (!list.length) return h('div', { class: 'panel' }, h('div', { class: 'muted' }, '패턴이 있는 층이 없습니다 (평면 막).'));
  app.ui.modeSel = Math.min(app.ui.modeSel ?? 0, list.length - 1);
  const M = list[app.ui.modeSel], pol = app.P.calc.pol;
  const k0 = 2 * Math.PI / r.lam;
  const anim = app.ui.modeAnim;
  const sel = h('select', { onchange: e => { app.ui.modeSel = +e.target.value; app.renderStage(); } },
    ...list.map((m, i) => h('option', { value: i, selected: i === app.ui.modeSel }, `층 ${m.layer + 1} (깊이 ${m.z0.toFixed(0)} nm, 두께 ${m.d.toFixed(1)} nm)`)));
  const mat = f32(M.mat);
  const prof = M.modes.filter(x => x.profile).map((x, i) => {
    const size = 180, { nu, nw, Lu, Lw } = M;
    const cssW = Lu >= Lw ? size : Math.round(size * Lu / Lw), cssH = Lu >= Lw ? Math.round(size * Lw / Lu) : size;
    return h('div', {}, h('div', { class: 'small', style: 'margin-bottom:4px' }, `모드 ${i + 1} · n_eff ${x.neff.toFixed(3)}`),
      mapView({ data: f32(x.profile), nx: nu, ny: nw, ext: { x0: -Lu, x1: Lu, y0: -Lw, y1: Lw }, cmap: 'inferno', range: [0, 1], mat, cssW, cssH, view: {},
        hover: (ii, jj, kk, xx, yy, d) => `|E|² = ${d[kk].toFixed(3)} (최대 1)<br>${mat[kk] ? matName(app, M.mats[mat[kk] - 1]) : '빈 공간'}` }));
  });
  const play = async (x, i) => {
    const d = await detail(app, { mode: { layer: M.layer, k: x.k } }, `모드 ${i + 1} 계산 중`);
    if (!d) return;
    app.ui.modeAnim = { key: app.res.solveKey, layer: M.layer, idx: i, comp: app.ui.modeAnim?.comp ?? 1, depthX: app.ui.modeAnim?.depthX ?? 'auto', data: d.mode };
    app.renderStage();
    document.getElementById('kModeAnim')?.scrollIntoView({ behavior: 'smooth', block: 'start' });
  };
  const rows = M.modes.map((x, i) => h('tr', { style: x.carry ? '' : 'color:var(--muted)', class: anim?.key === app.res.solveKey && anim.layer === M.layer && anim.data.k === x.k ? 'sel' : '' },
    h('td', {}, i + 1), h('td', { class: 'mono' }, x.neff.toFixed(4)), h('td', { class: 'mono' }, x.kappa.toExponential(2)),
    h('td', { class: 'mono' }, x.L == null ? '∞' : x.L > 1e5 ? '>100 µm' : x.L.toFixed(x.L < 10 ? 2 : 0) + ' nm'), h('td', { class: 'mono' }, pct(polVal(x.P, pol))),
    h('td', {}, h('button', { class: 'ghost', style: 'padding:1px 8px', disabled: !!app.detailBusy, title: '이 모드가 층 안을 내려가는 모습을 애니메이션으로 봅니다', onclick: () => play(x, i) }, '▶ 보기'))));
  const showAnim = anim && anim.key === app.res.solveKey && anim.layer === M.layer;
  return h('div', { style: 'display:flex;flex-direction:column;gap:12px' },
    h('div', { class: 'panel' },
      h('div', { class: 'panel-h' }, h('h2', {}, '층 안의 고유 모드'), h('span', { class: 'sp' }), sel),
      h('div', { class: 'small muted', style: 'margin-bottom:8px' },
        `층 안에서 빛은 고유 모드들의 합으로 아래로 내려갑니다. n_eff = 실효 굴절률 (위상 속도), 감쇠 길이 = 세기가 1/e로 줄어드는 깊이 = 1/(2·k0·Im q), 전달 = 그 층 윗면에서 이 모드가 실어 나르는 에너지 (k0 = ${k0.toFixed(4)} /nm). 감쇠 길이가 층 두께(${M.d.toFixed(1)} nm)보다 길면 그 모드가 층을 통과합니다. 회색 줄 = 에너지를 거의 싣지 않는 모드. "▶ 보기"로 모드가 내려가는 모습을 봅니다.`),
      h('div', { style: 'display:flex;gap:16px;flex-wrap:wrap;align-items:flex-start' },
        h('table', { class: 'tbl' }, h('thead', {}, h('tr', {}, h('th', {}, '#'), h('th', {}, 'n_eff'), h('th', {}, 'Im q'), h('th', {}, '감쇠 길이'), h('th', {}, '전달'), h('th', {}, ''))), h('tbody', {}, ...rows)),
        ...prof)),
    showAnim ? modeAnimation(app, r, M, anim) : null);
}

// One mode going down its layer: side view (cut along a1 through the cell center) of
// Re(E_c(s) exp(i k0 q z) exp(-i w t)), and the top view of Re(E_c(x, y) exp(-i w t)).
function modeAnimation(app, r, M, anim) {
  const D = anim.data, k0 = D.k0, [qr, qi] = D.q, c = anim.comp;
  // automatic depth range: about 1.5 wavelengths in the mode or 2 decay lengths, at least the layer thickness
  const lamM = Math.abs(qr) > 1e-6 ? r.lam / Math.abs(qr) : Infinity, Ld = qi > 1e-12 ? 1 / (2 * k0 * qi) : Infinity;
  const autoX = Math.max(1, Math.min(40, Math.min(1.5 * lamM, 2 * Ld) / D.d));
  const depthX = anim.depthX === 'auto' || anim.depthX == null ? autoX : anim.depthX;
  const zMax = D.d * depthX, nz = 140;
  const line = D.line, nx = line.s.length;
  const are = f32(line.E[c][0]), aim = f32(line.E[c][1]), lmat = f32(line.mat);
  const ext = { x0: line.s[0], x1: line.s[nx - 1], y0: 0, y1: zMax };
  // static parts per row: decay and phase advance
  const dec = new Float32Array(nz), cph = new Float32Array(nz), sph = new Float32Array(nz);
  for (let j = 0; j < nz; j++) { const z = j / (nz - 1) * zMax; dec[j] = Math.exp(-k0 * qi * z); cph[j] = Math.cos(k0 * qr * z); sph[j] = Math.sin(k0 * qr * z); }
  let mx = 0; for (let i = 0; i < nx; i++) mx = Math.max(mx, Math.hypot(are[i], aim[i]));
  const mat = new Float32Array(nz * nx); for (let j = 0; j < nz; j++) for (let i = 0; i < nx; i++) mat[j * nx + i] = lmat[i];
  const side = new Float32Array(nz * nx);
  const panelW = Math.max(300, Math.min(560, (document.getElementById('kCenter')?.clientWidth || 900) - 420));
  const sideMap = mapView({ data: side, nx, ny: nz, ext, cmap: 'div', range: [-mx || -1, mx || 1], mat, cssW: panelW, cssH: Math.round(Math.min(420, Math.max(200, panelW * 0.75))), view: {},
    hline: depthX > 1.001 ? D.d : null,
    xlabel: 'a1 방향 위치 (nm)', ylabel: '층 윗면에서 깊이 (nm)', hover: (i, j, k, x, y, d) => `깊이 ${y.toFixed(1)} nm · 위치 ${x.toFixed(1)} nm<br>순간값 ${d[k].toFixed(3)}` });
  const P = D.plan, pre = f32(P.E[c][0]), pim = f32(P.E[c][1]), pmat = f32(P.mat);
  let pmx = 0; for (let k = 0; k < pre.length; k++) pmx = Math.max(pmx, Math.hypot(pre[k], pim[k]));
  const top = new Float32Array(pre.length), size = 240;
  const cssW = P.Lu >= P.Lw ? size : Math.round(size * P.Lu / P.Lw), cssH = P.Lu >= P.Lw ? Math.round(size * P.Lw / P.Lu) : size;
  const topMap = mapView({ data: top, nx: P.nu, ny: P.nw, ext: { x0: -P.Lu, x1: P.Lu, y0: -P.Lw, y1: P.Lw }, cmap: 'div', range: [-pmx || -1, pmx || 1], mat: pmat, cssW, cssH, view: {},
    xlabel: 'a1 방향 (nm)', ylabel: '수직 (nm)' });
  const drawAt = frac => {
    const ph = -2 * Math.PI * frac, ct = Math.cos(ph), st = Math.sin(ph);
    for (let j = 0; j < nz; j++) {
      // Re((a_r + i a_i)(cos + i sin)_z (ct + i st)_t) with the decay
      const zr = cph[j] * ct - sph[j] * st, zi = cph[j] * st + sph[j] * ct, f = dec[j];
      for (let i = 0; i < nx; i++) side[j * nx + i] = f * (are[i] * zr - aim[i] * zi);
    }
    for (let k = 0; k < pre.length; k++) top[k] = pre[k] * ct - pim[k] * st;
    sideMap.setData(side); topMap.setData(top);
  };
  const t0 = performance.now();
  const loop = () => {
    if (!sideMap.isConnected) return;
    drawAt((performance.now() - t0) / (1000 * gifState(app).period) % 1);
    requestAnimationFrame(loop);
  };
  requestAnimationFrame(loop);
  const neff = qr, L = qi > 1e-12 ? 1 / (2 * k0 * qi) : null, lamIn = Math.abs(neff) > 1e-6 ? r.lam / Math.abs(neff) : null;
  const set = (k, val) => { anim[k] = val; app.renderStage(); };
  return h('div', { class: 'panel', id: 'kModeAnim' },
    h('div', { class: 'panel-h' }, h('h2', {}, `모드 ${anim.idx + 1} 애니메이션 (층 ${M.layer + 1})`), h('span', { class: 'sp' }),
      segBtns(c, [[0, 'Ex'], [1, 'Ey'], [2, 'Ez']], k => set('comp', k), '보여 줄 전기장 성분'),
      segBtns(anim.depthX ?? 'auto', [['auto', `자동 (×${autoX < 10 ? autoX.toFixed(1) : autoX.toFixed(0)})`], [1, '층 두께'], [3, '×3'], [10, '×10']], k => set('depthX', k), '옆에서 본 그림의 깊이 범위. 자동 = 모드 파장 1.5개 또는 감쇠 길이 2배'),
      h('button', { class: 'ghost', title: '옆·위 애니메이션을 함께 동영상(2주기)으로 저장', onclick: () => saveVideo(app, [sideMap, topMap], 3.6, `${baseName(app)}_층${M.layer + 1}_모드${anim.idx + 1}_${['Ex', 'Ey', 'Ez'][c]}`) }, '🎬 동영상 저장'),
      gifButton(app, 'mode'),
      h('button', { class: 'ghost', onclick: () => { app.ui.modeAnim = null; app.renderStage(); } }, '닫기')),
    h('div', { class: 'small muted', style: 'margin-bottom:8px' },
      `n_eff ${neff.toFixed(3)} → 이 모드 안에서 파장 ${lamIn ? lamIn.toFixed(1) + ' nm' : '∞ (위상이 깊이에 따라 거의 안 바뀜)'}, 한 주기에 그만큼 내려갑니다. ` +
      (L ? `세기가 1/e로 줄어드는 깊이 ${L.toFixed(L < 10 ? 2 : 0)} nm (층 두께 ${D.d.toFixed(1)} nm). ` : '손실 없이 내려갑니다. ') +
      `Im q가 Re q보다 크면 진동보다 감쇠가 빨라 빛이 사실상 못 내려가는 모드(소멸 모드)입니다. 크기는 최댓값 1로 맞춘 상대값.` +
      (depthX > 1.001 ? ' 흰 점선 아래는 이 층이 그만큼 더 두껍다고 가정한 모습입니다 (실제로는 아래 층의 모드로 바뀜).' : '')),
    gifState(app).open === 'mode' ? gifPanel(app, () => saveGIF(app, [sideMap, topMap], drawAt, `${baseName(app)}_층${M.layer + 1}_모드${anim.idx + 1}_${['Ex', 'Ey', 'Ez'][c]}`)) : null,
    h('div', { style: 'display:flex;gap:18px;flex-wrap:wrap;align-items:flex-start' },
      h('div', {}, h('div', { class: 'small', style: 'margin-bottom:4px' }, '옆에서 본 모드 진행 (셀 중심, a1 방향 단면)'), sideMap),
      h('div', {}, h('div', { class: 'small', style: 'margin-bottom:4px' }, '위에서 본 모드 (층 가운데 깊이)'), topMap)));
}

/* ---------- region indices ---------- */
const ZCOL = ['#8fb3d9', '#ffcf5c', '#ef6f3c'];          // film between holes, hole core, band along the wall
const RCOL = ['#2a78d6', '#1baf7a', '#d6409f', '#6250d6', '#008300', '#b8860b', '#e34948', '#00a3b8'];
const regColor = (G, q) => (q < 3 ? ZCOL[q] : RCOL[(q - 3) % RCOL.length]);
const roiKey = app => hashOf(app.P.rois.map(r => ({ ...r, id: undefined })));

function regionState(app) { return app.ui.reg ??= { side: 10, data: null, t: null, failed: null, tool: null }; }

const roisForEngine = app => app.P.rois.map(r => ({ name: r.name, shape: r.shape, cu: +r.cu, cw: +r.cw, r: +r.r, hu: +r.hu, hw: +r.hw,
  z0: r.z0 === '' || r.z0 == null ? null : +r.z0, z1: r.z1 === '' || r.z1 == null ? null : +r.z1 }));

async function computeRegions(app) {
  const v = regionState(app);
  v.running = true;
  const rk = roiKey(app);
  const d = await detail(app, { regions: { side: +v.side || 10, nz: 150, rois: roisForEngine(app) } }, '영역 지수 계산 중');
  v.running = false;
  if (!d) { v.failed = app.res.solveKey + rk; app.renderStage(); return; }
  v.data = { key: app.res.solveKey, roi: rk, side: +v.side, res: d.regions }; v.failed = null;
  if (v.t == null) v.t = 0;
  app.renderStage();
}

// value of a [pol] array for the shown polarization; 'avg' averages s and p
const pv = (arr, pol) => (arr == null ? null : polVal(arr, pol));
const fmtPct = v => (v == null || !Number.isFinite(v) ? '—' : pct(v));
const penText = (row, pol) => {
  const show = p => (row.penetration[p] == null ? '바닥까지' : `${row.penetration[p].toFixed(0)} nm`);
  return pol === 's' ? show(0) : pol === 'p' ? show(1) : `s ${show(0)} / p ${show(1)}`;
};

// Stacked areas of the zone fluxes versus depth (the three zones split the cell), with the total as a dashed line.
function stackedChart(G, pol, { height = 260 } = {}) {
  const cv = h('canvas', { class: 'plot', style: `height:${height}px` });
  const draw = () => {
    const w = cv.clientWidth || 600, H = height, dpr = devicePixelRatio || 1;
    cv.width = w * dpr; cv.height = H * dpr;
    const g = cv.getContext('2d'); g.scale(dpr, dpr);
    const m = { l: 52, r: 12, t: 10, b: 34 }, z = G.z, n = z.length;
    const vals = [1, 2, 0].map(zz => z.map((_, t) => Math.max(0, pv(G.flux[zz].map(a => a[t]), pol) ?? 0)));
    const tot = z.map((_, t) => pv(G.total.map(a => a[t]), pol));
    const top = Math.max(0.05, ...tot, ...z.map((_, t) => vals[0][t] + vals[1][t] + vals[2][t]));
    const step = [0.01, 0.02, 0.05, 0.1, 0.2, 0.25].find(s => top / s <= 5) || 0.25, ymax = Math.ceil(top / step - 1e-9) * step;
    const X = v => m.l + v / (z[n - 1] || 1) * (w - m.l - m.r), Y = v => m.t + (1 - v / ymax) * (H - m.t - m.b);
    const ink = getComputedStyle(document.documentElement).getPropertyValue('--muted').trim(), line = getComputedStyle(document.documentElement).getPropertyValue('--line').trim();
    g.font = '11px system-ui, sans-serif';
    for (let v = 0; v <= ymax + 1e-9; v += step) { g.strokeStyle = line; g.beginPath(); g.moveTo(m.l, Y(v)); g.lineTo(w - m.r, Y(v)); g.stroke(); g.fillStyle = ink; g.textAlign = 'right'; g.textBaseline = 'middle'; g.fillText((100 * v).toFixed(0) + '%', m.l - 6, Y(v)); }
    g.textAlign = 'center'; g.textBaseline = 'top';
    for (let k = 0; k <= 5; k++) { const v = z[n - 1] * k / 5; g.fillText(v.toFixed(0), X(v), H - m.b + 6); }
    g.fillText('깊이 (nm)', (m.l + w - m.r) / 2, H - 14);
    const base = new Array(n).fill(0);
    [[1, 0], [2, 1], [0, 2]].forEach(([zz, s]) => {
      g.fillStyle = ZCOL[zz]; g.globalAlpha = 0.85; g.beginPath();
      for (let t = 0; t < n; t++) g.lineTo(X(z[t]), Y(base[t] + vals[s][t]));
      for (let t = n - 1; t >= 0; t--) g.lineTo(X(z[t]), Y(base[t]));
      g.closePath(); g.fill(); g.globalAlpha = 1;
      for (let t = 0; t < n; t++) base[t] += vals[s][t];
    });
    g.strokeStyle = getComputedStyle(document.documentElement).getPropertyValue('--ink').trim(); g.setLineDash([5, 4]); g.lineWidth = 1.5; g.beginPath();
    tot.forEach((v, t) => (t ? g.lineTo(X(z[t]), Y(v)) : g.moveTo(X(z[t]), Y(v)))); g.stroke(); g.setLineDash([]);
    if (G.depth) { g.strokeStyle = ink; g.setLineDash([2, 3]); g.beginPath(); g.moveTo(X(G.depth), m.t); g.lineTo(X(G.depth), H - m.b); g.stroke(); g.setLineDash([]); }
    cv.onmousemove = e => {
      const rc = cv.getBoundingClientRect(), zx = (e.clientX - rc.left - m.l) / (w - m.l - m.r) * z[n - 1];
      if (zx < 0 || zx > z[n - 1]) return tip(null);
      let t = 0; for (let k = 1; k < n; k++) if (Math.abs(z[k] - zx) < Math.abs(z[t] - zx)) t = k;
      tip(`깊이 ${z[t].toFixed(1)} nm<br>${[1, 2, 0].map((zz, s) => `<div><span class="sw" style="background:${ZCOL[zz]}"></span> ${G.zones[zz]}: <b>${pct(vals[s][t])}</b></div>`).join('')}<div>전체: <b>${pct(tot[t])}</b></div>`, e.clientX, e.clientY);
    };
    cv.onmouseleave = () => tip(null);
  };
  requestAnimationFrame(draw);
  new ResizeObserver(() => draw()).observe(cv);
  return cv;
}

// Zone picture of depth sample t with the user regions drawn on it; in a drawing tool, a drag adds a region.
function zoneEditor(app, G, t, size) {
  const P = G.plan, ids = f32(P.maps[G.keys[t]]), v = regionState(app), c = app.cell;
  const { nu, nw, Lu, Lw } = P;
  const cssW = Lu >= Lw ? size : Math.round(size * Lu / Lw), cssH = Lu >= Lw ? Math.round(size * Lw / Lu) : size;
  const base = document.createElement('canvas'); base.width = nu; base.height = nw;
  const bg = base.getContext('2d'), img = bg.createImageData(nu, nw);
  const rgb = ZCOL.map(col => [1, 3, 5].map(i => parseInt(col.slice(i, i + 2), 16)));
  for (let k = 0; k < nu * nw; k++) { const col = rgb[ids[k] | 0]; img.data[k * 4] = col[0]; img.data[k * 4 + 1] = col[1]; img.data[k * 4 + 2] = col[2]; img.data[k * 4 + 3] = 255; }
  bg.putImageData(img, 0, 0);
  const dpr = devicePixelRatio || 1;
  const cv = h('canvas', { style: `width:${cssW}px;height:${cssH}px;border-radius:6px;display:block;touch-action:none;cursor:${v.tool ? 'crosshair' : 'default'}` });
  cv.width = cssW * dpr; cv.height = cssH * dpr;
  const g = cv.getContext('2d');
  // plan coordinates (u right, w up, nm) <-> canvas
  const X = u => (u + Lu) / (2 * Lu) * cssW, Y = w => (Lw - w) / (2 * Lw) * cssH;
  const U = px => px / cssW * 2 * Lu - Lu, Wf = py => Lw - py / cssH * 2 * Lw;
  const L1 = Math.hypot(...c.a1), uh = [c.a1[0] / L1, c.a1[1] / L1], wh = [-uh[1], uh[0]];
  const b1 = [L1, 0], b2 = [c.a2[0] * uh[0] + c.a2[1] * uh[1], c.a2[0] * wh[0] + c.a2[1] * wh[1]];
  const z = G.z[t];
  let preview = null;
  const shapePath = (r, du, dw) => {
    g.beginPath();
    if (r.shape === 'rect') g.rect(X(+r.cu + du - +r.hu), Y(+r.cw + dw + +r.hw), (2 * +r.hu) / (2 * Lu) * cssW, (2 * +r.hw) / (2 * Lw) * cssH);
    else g.ellipse(X(+r.cu + du), Y(+r.cw + dw), +r.r / (2 * Lu) * cssW, +r.r / (2 * Lw) * cssH, 0, 0, 7);
  };
  const draw = () => {
    g.setTransform(dpr, 0, 0, dpr, 0, 0);
    g.imageSmoothingEnabled = false;
    g.drawImage(base, 0, 0, cssW, cssH);
    const list = preview ? [...app.P.rois, preview] : app.P.rois;
    list.forEach((r, q) => {
      const col = r === preview ? '#111' : RCOL[q % RCOL.length];
      const active = r.z0 == null || r.z0 === '' || z >= +r.z0 ? (r.z1 == null || r.z1 === '' || z <= +r.z1) : false;
      for (let i = -2; i <= 2; i++) for (let j = -2; j <= 2; j++) {
        const du = i * b1[0] + j * b2[0], dw = i * b1[1] + j * b2[1];
        g.strokeStyle = col; g.lineWidth = i || j ? 1 : 2.2; g.globalAlpha = (i || j ? 0.45 : 1) * (active ? 1 : 0.35);
        g.setLineDash(active ? [] : [4, 3]);
        shapePath(r, du, dw); g.stroke();
      }
      g.globalAlpha = 1; g.setLineDash([]);
      if (r !== preview) { g.fillStyle = col; g.font = 'bold 11px system-ui'; g.fillText(String(q + 1), X(+r.cu) + 3, Y(+r.cw) - 3); }
    });
  };
  draw();
  let start = null;
  const pos = e => { const rc = cv.getBoundingClientRect(); return [U(e.clientX - rc.left), Wf(e.clientY - rc.top)]; };
  cv.addEventListener('pointerdown', e => { if (!v.tool) return; start = pos(e); cv.setPointerCapture(e.pointerId); });
  cv.addEventListener('pointermove', e => {
    const [pu, pw] = pos(e);
    if (start) {
      preview = v.tool === 'rect' ? { shape: 'rect', cu: (start[0] + pu) / 2, cw: (start[1] + pw) / 2, hu: Math.abs(pu - start[0]) / 2, hw: Math.abs(pw - start[1]) / 2 }
        : { shape: 'circle', cu: start[0], cw: start[1], r: Math.hypot(pu - start[0], pw - start[1]) };
      draw();
    }
    tip(`u ${pu.toFixed(1)} nm, w ${pw.toFixed(1)} nm (셀 중심 기준)${v.tool ? '<br>드래그해서 ' + (v.tool === 'rect' ? '사각형' : '원') + '을 그립니다' : ''}`, e.clientX, e.clientY);
  });
  cv.addEventListener('pointerleave', () => tip(null));
  cv.addEventListener('pointerup', () => {
    if (!start) return;
    start = null;
    const p = preview; preview = null;
    if (!p || (p.shape === 'circle' ? p.r < 1 : p.hu < 0.5 || p.hw < 0.5)) { draw(); return; }
    const n = app.P.rois.length + 1;
    const rnd = x => +(+x).toFixed(1);
    app.P.rois.push({ id: Math.random().toString(36).slice(2, 8), name: `영역 ${n}`, shape: p.shape, cu: rnd(p.cu), cw: rnd(p.cw), r: rnd(p.r ?? 10), hu: rnd(p.hu ?? 10), hw: rnd(p.hw ?? 10), z0: '', z1: '' });
    roisChanged(app);
  });
  return cv;
}

let roiTimer = 0;
function roisChanged(app) {
  app.changed('ui', { rerender: false });
  app.renderStage();
  clearTimeout(roiTimer);
  roiTimer = setTimeout(() => { if (app.ui.ktab === 'reg' && !app.detailBusy) computeRegions(app); }, 700);
}

function roiList(app) {
  const rois = app.P.rois;
  const num = (r, k, w = 58) => h('input', { type: 'number', step: 1, value: r[k], style: `width:${w}px`, onchange: e => { r[k] = e.target.value === '' ? '' : +e.target.value; roisChanged(app); } });
  return h('div', {},
    rois.length ? h('table', { class: 'tbl' },
      h('thead', {}, h('tr', {}, ...['#', '이름', '모양', 'u (nm)', 'w (nm)', '크기 (nm)', '깊이 범위 (nm, 비우면 전체)', ''].map(x => h('th', {}, x)))),
      h('tbody', {}, ...rois.map((r, q) => h('tr', {},
        h('td', {}, h('span', { class: 'sw', style: `background:${RCOL[q % RCOL.length]}` }), ' ', q + 1),
        h('td', {}, h('input', { type: 'text', value: r.name, style: 'width:110px', onchange: e => { r.name = e.target.value; roisChanged(app); } })),
        h('td', {}, h('select', { onchange: e => { r.shape = e.target.value; roisChanged(app); } }, h('option', { value: 'circle', selected: r.shape === 'circle' }, '원'), h('option', { value: 'rect', selected: r.shape === 'rect' }, '사각형'))),
        h('td', {}, num(r, 'cu')), h('td', {}, num(r, 'cw')),
        h('td', {}, r.shape === 'rect' ? h('span', {}, '반폭 ', num(r, 'hu', 50), ' × ', num(r, 'hw', 50)) : h('span', {}, '반지름 ', num(r, 'r'))),
        h('td', {}, num(r, 'z0'), ' – ', num(r, 'z1')),
        h('td', {}, h('button', { class: 'ghost', style: 'padding:1px 8px', onclick: () => { rois.splice(q, 1); roisChanged(app); } }, '삭제')))))) :
      h('div', { class: 'small muted' }, '아직 사용자 영역이 없습니다. 위 "원 그리기" / "사각형 그리기"를 누르고 영역 지도 위를 드래그하세요.'));
}

function zoneSwatch(G, q) { return h('span', { class: 'sw', style: `background:${regColor(G, q)}` }); }

function regionsView(app, r) {
  const v = regionState(app), pol = app.P.calc.pol, key = app.res.solveKey, rk = roiKey(app);
  const fresh = v.data?.key === key, roiFresh = fresh && v.data.roi === rk;
  const sideIn = h('input', { type: 'number', step: 1, min: 1, value: v.side, style: 'width:70px', onchange: e => { v.side = Math.max(1, +e.target.value || 10); } });
  const head = h('div', { class: 'panel-h' }, h('h2', {}, '영역 지수'), h('span', { class: 'sp' }),
    h('label', { class: 'small', title: '홀 벽에서 이 거리 안쪽을 "가장자리 띠"로 봅니다 (측벽 결함이 생기는 곳)' }, '가장자리 띠 폭 ', sideIn, ' nm'),
    h('button', { disabled: !!app.detailBusy, onclick: () => computeRegions(app) }, fresh ? '다시 계산' : '계산'));
  if (app.server?.lite) return h('div', { class: 'panel' }, head, h('div', { class: 'note err' }, '영역 지수: ' + LITE_MISSING));
  if (!app.server?.caps?.includes('rois')) return h('div', { class: 'panel' }, head, h('div', { class: 'note err' }, OLD_SERVER.replace('모드 애니메이션', '모드 애니메이션·영역 지수·사용자 영역')));
  if (!fresh) {
    if (!v.running && v.failed !== key + rk && serverHasDetail(app) && !app.detailBusy) setTimeout(() => computeRegions(app), 0);
    return h('div', { class: 'panel' }, head, h('div', { class: 'muted' }, v.running ? '영역 지수를 계산하는 중…' : '계산 버튼을 누르세요.'));
  }
  const G = v.data.res, nz = G.z.length, NR = G.zones.length;
  const inStruct = G.z.map(z => z < G.depth);
  if (v.t == null || v.t >= nz) v.t = 0;
  const t = v.t;
  const short = n => n.replace(/ \(.*\)/, '');
  const slider = h('input', { type: 'range', min: 0, max: nz - 1, step: 1, value: t, style: 'width:300px', oninput: e => { v.t = +e.target.value; app.renderStage(); } });
  const tools = h('div', { class: 'chips', style: 'margin:6px 0' },
    segBtns(v.tool || '', [['', '보기'], ['circle', '◯ 원 그리기'], ['rect', '▭ 사각형 그리기']], k => { v.tool = k || null; app.renderStage(); }, '영역 지도 위를 드래그해서 사용자 영역을 그립니다'),
    app.P.rois.length ? h('button', { class: 'ghost', onclick: () => { if (confirm('사용자 영역을 모두 지울까요?')) { app.P.rois.length = 0; roisChanged(app); } } }, '모두 지우기') : null);
  const atDepth = h('table', { class: 'tbl', style: 'margin-top:6px' },
    h('thead', {}, h('tr', {}, h('th', {}, '영역'), h('th', {}, '면적'), h('th', {}, '아래로 흐름'), h('th', {}, '평균 |E|²'))),
    h('tbody', {}, ...G.zones.map((n, q) => h('tr', {}, h('td', {}, zoneSwatch(G, q), ' ', short(n)),
      h('td', { class: 'mono' }, pct(G.area[q][t])), h('td', { class: 'mono' }, G.area[q][t] ? pct(pv(G.flux[q].map(a => a[t]), pol)) : '—'),
      h('td', { class: 'mono' }, G.area[q][t] ? fmtTick(pv(G.E2[q].map(a => a[t]), pol)) : '—')))));
  const xs = G.z.filter((_, k) => inStruct[k]);
  const series = (arr, q, dash) => ({ name: short(G.zones[q]), color: regColor(G, q), dash, xs, ys: G.z.map((_, k) => (G.area[q][k] ? pv(arr[q].map(a => a[k]), pol) : NaN)).filter((_, k) => inStruct[k]) });
  const e2series = [1, 2, 0].map(q => series(G.E2, q)).concat(G.kinds.map((k, q) => (k === 'roi' ? series(G.E2, q, true) : null)).filter(Boolean));
  const roiFlux = G.kinds.map((k, q) => (k === 'roi' ? series(G.flux, q) : null)).filter(Boolean);
  const rows = G.indices.map((row, q) => !row.present ? h('tr', {}, h('td', {}, zoneSwatch(G, q), ' ', row.name), h('td', { colspan: 9, class: 'muted' }, '이 구조(또는 깊이 범위)에는 없음')) :
    h('tr', {}, h('td', {}, zoneSwatch(G, q), ' ', row.name, row.kind === 'roi' ? h('span', { class: 'small muted' }, ' (사용자)') : null),
      h('td', { class: 'mono' }, pct(row.area_top)), h('td', { class: 'mono' }, `${fmtPct(pv(row.flux_top, pol))}${row.top_z > 1 ? ` @${row.top_z.toFixed(0)}` : ''}`), h('td', { class: 'mono' }, fmtPct(pv(row.flux_max, pol))),
      h('td', { class: 'mono' }, penText(row, pol)), h('td', { class: 'mono' }, `${fmtPct(pv(row.flux_bottom, pol))} @${row.bottom_z.toFixed(0)}`),
      h('td', { class: 'mono' }, fmtTick(pv(row.E2_mean, pol))), h('td', { class: 'mono' }, `${fmtTick(pol === 'p' ? row.E2_peak[1] : row.E2_peak[0])} @${(pol === 'p' ? row.peak_at[1] : row.peak_at[0])[0].toFixed(0)}`),
      h('td', { class: 'mono' }, fmtPct(pv(row.Ez_frac, pol))), h('td', { class: 'mono' }, fmtPct(pv(row.absorbed, pol)))));
  const sc = pv(G.sideCore, pol);
  return h('div', { style: 'display:flex;flex-direction:column;gap:12px' },
    h('div', { class: 'panel' }, head,
      h('div', { class: 'small muted', style: 'margin-bottom:8px' }, '위에서 본 셀을 자동 영역 셋(홀 사이 막 · 홀 중심부 · 홀 가장자리 띠, 층마다 그 단면으로 다시 나눔)과 직접 그린 사용자 영역으로 나눠, 들어온 빛이 깊이에 따라 어느 영역으로 내려가고 어디서 사라지는지 숫자로 봅니다. 사용자 영역은 그린 모양의 기둥이며(모든 셀에 반복), 깊이 범위를 주면 그 깊이에서만 셉니다.'),
      !roiFresh ? h('div', { class: 'note', style: 'margin-bottom:8px' }, '사용자 영역이 바뀌었습니다 — 곧 자동으로 다시 계산합니다 (또는 "다시 계산").') : null,
      h('div', { style: 'display:flex;gap:18px;flex-wrap:wrap;align-items:flex-start' },
        h('div', {}, h('div', { class: 'small', style: 'margin-bottom:4px' }, `영역 지도 · 깊이 ${G.z[t].toFixed(1)} nm${inStruct[t] ? ` (층 ${G.layerIdx[t] + 1})` : ' (기판)'} · 가로 = a1 방향, 세로 = 그 수직 (u, w)`),
          zoneEditor(app, G, t, 320), h('div', { style: 'margin-top:6px' }, slider), tools,
          h('div', { class: 'small', style: 'display:flex;gap:10px;flex-wrap:wrap' }, ...[0, 1, 2].map(q => h('span', {}, zoneSwatch(G, q), ' ', short(G.zones[q])))), atDepth),
        h('div', { style: 'flex:1;min-width:380px' },
          h('div', { class: 'small', style: 'margin-bottom:4px' }, `깊이별 흐름 분배 (자동 영역) — 각 깊이에서 아래로 흐르는 빛(입사 = 100%)이 어느 영역을 지나는가 (${pol === 'avg' ? '무편광' : pol + ' 편광'}). 점선 = 전체, 세로 점선 = 구조 바닥.`),
          stackedChart(G, pol),
          roiFlux.length ? h('div', {}, h('div', { class: 'small', style: 'margin:10px 0 4px' }, '사용자 영역을 지나 아래로 흐르는 빛 (입사 대비)'),
            lineChart(roiFlux, { height: 180, xlabel: '깊이 (nm)', ylabel: '아래 흐름', legend: true, zeroFloor: true })) : null,
          h('div', { class: 'small', style: 'margin:10px 0 4px' }, '영역별 평균 |E|² (전기장 집중도, 입사 = 1; 점선 = 사용자 영역)'),
          lineChart(e2series, { height: 200, xlabel: '깊이 (nm)', ylabel: '|E|²', logY: true, legend: true }))),
      h('h3', {}, '사용자 영역'), roiList(app)),
    h('div', { class: 'panel' }, h('div', { class: 'panel-h' }, h('h2', {}, '지수 표'), h('span', { class: 'sp' }),
      h('button', { class: 'ghost', onclick: () => saveRegionCSV(app, G, 'indices') }, '지수 CSV'),
      h('button', { class: 'ghost', onclick: () => saveRegionCSV(app, G, 'depth') }, '깊이별 CSV')),
      h('div', { style: 'overflow:auto' }, h('table', { class: 'tbl' },
        h('thead', {}, h('tr', {}, ...['영역', '면적 (맨 위)', '유입 (맨 위)', '최대 유입', '침투 깊이', '바닥 도달 (nm)', '평균 |E|²', '최대 |E|² (깊이)', '|Ez|² 비율', '흡수'].map(x => h('th', {}, x)))),
        h('tbody', {}, ...rows))),
      h('p', { style: 'margin:8px 0 4px' }, sc == null ? '' : `가장자리/중심 |E|² 비 = ${sc.toFixed(2)} — ${sc > 1.3 ? '빛이 벽 쪽에 몰립니다: 측벽 결함(잔류물, 라이너 이상)에 민감한 조건입니다.' : sc < 0.77 ? '빛이 홀 중심에 몰립니다: 홀 중심부·바닥 결함에 상대적으로 민감한 조건입니다.' : '벽과 중심이 비슷하게 밝습니다.'}`),
      h('div', { class: 'small muted' },
        h('div', {}, '유입 (맨 위): 그 영역의 가장 위 깊이(@ 표시)에서 영역을 지나 아래로 흐르는 빛 (입사 대비). 최대 유입: 깊이 중 가장 많이 흐를 때.'),
        h('div', {}, '침투 깊이: 그 영역의 흐름이 최댓값의 1/e로 줄어드는 데 걸리는 깊이. "바닥까지" = 구조 바닥(또는 깊이 범위 끝)까지 1/e 아래로 안 떨어짐.'),
        h('div', {}, '바닥 도달: 그 영역이 있는 가장 깊은 곳에서 아직 아래로 흐르는 빛 (예: 홀 바닥 결함을 비추는 빛).'),
        h('div', {}, '평균·최대 |E|²: 전기장 집중도 (입사파 = 1). |Ez|² 비율: 세로 성분 비중 — 크면 벽을 향한 전기장이 강함. 흡수: 그 영역에서 열로 사라진 빛. 사용자 영역은 자동 영역과 겹칠 수 있어 합계에 더하지 않습니다.'))));
}

function saveRegionCSV(app, G, kind) {
  const base = safeName(app.P.name) + `_λ${app.res.solve.lam}nm`;
  if (kind === 'indices') {
    const rows = [['영역', '종류', '면적 (맨 위)', '맨 위 깊이 (nm)', '유입 s', '유입 p', '최대 유입 s', '최대 유입 p', '침투 깊이 s (nm)', '침투 깊이 p (nm)', '바닥 깊이 (nm)', '바닥 도달 s', '바닥 도달 p',
      '평균 |E|2 s', '평균 |E|2 p', '최대 |E|2 s', '최대 |E|2 s 깊이', '최대 |E|2 p', '최대 |E|2 p 깊이', '|Ez|2 비율 s', '|Ez|2 비율 p', '흡수 s', '흡수 p']];
    for (const r of G.indices) {
      if (!r.present) { rows.push([r.name, r.kind === 'roi' ? '사용자' : '자동']); continue; }
      rows.push([r.name, r.kind === 'roi' ? '사용자' : '자동', r.area_top, r.top_z, ...r.flux_top, ...r.flux_max, ...r.penetration, r.bottom_z, ...r.flux_bottom, ...r.E2_mean, r.E2_peak[0], r.peak_at[0][0], r.E2_peak[1], r.peak_at[1][0], ...r.Ez_frac, ...r.absorbed]);
    }
    rows.push([], ['가장자리/중심 |E|2 비 s', G.sideCore[0]], ['가장자리/중심 |E|2 비 p', G.sideCore[1]]);
    if (app.P.rois.length) { rows.push([], ['사용자 영역', '모양', 'u (nm)', 'w (nm)', '반지름 / 반폭 u', '반폭 w', '깊이 시작', '깊이 끝']); for (const r of app.P.rois) rows.push([r.name, r.shape, r.cu, r.cw, r.shape === 'rect' ? r.hu : r.r, r.shape === 'rect' ? r.hw : '', r.z0, r.z1]); }
    return saveCSV(rows, base + '_영역지수.csv');
  }
  const hdr = ['깊이 (nm)', '층'];
  for (const n of G.zones) hdr.push(`${n} 면적`, `${n} 흐름 s`, `${n} 흐름 p`, `${n} |E|2 s`, `${n} |E|2 p`);
  hdr.push('전체 흐름 s', '전체 흐름 p');
  const rows = [hdr];
  G.z.forEach((z, t) => {
    const row = [z, z < G.depth ? G.layerIdx[t] + 1 : '기판'];
    G.zones.forEach((_, q) => row.push(G.area[q][t], G.flux[q][0][t], G.flux[q][1][t], G.E2[q][0][t], G.E2[q][1][t]));
    row.push(G.total[0][t], G.total[1][t]);
    rows.push(row);
  });
  saveCSV(rows, base + '_영역별깊이.csv');
}

/* ---------- spectrum / convergence ---------- */
function specView(app) {
  const s = app.res.spectrum;
  if (!s) return h('div', { class: 'panel' }, h('div', { class: 'muted' }, app.busy === 'spectrum' ? '계산 중…' : '왼쪽 "스펙트럼 계산"을 누르세요. 파장마다 병렬로 계산합니다.'));
  const pol = app.P.calc.pol, rows = s.rows;
  const xs = rows.map(r => r.lam);
  const R = rows.map(r => polVal(r.R, pol)), T = rows.map(r => polVal(r.T, pol)), A = rows.map((r, i) => 1 - R[i] - T[i]), R0 = rows.map(r => polVal(r.R0, pol));
  const series = [{ name: '반사 R (전체)', color: SERIES[0], xs, ys: R }, { name: '0차 반사', color: SERIES[0], xs, ys: R0, dash: true },
    { name: '흡수 (구조 안)', color: SERIES[1], xs, ys: A }, { name: '투과 T (기판으로)', color: SERIES[2], xs, ys: T }];
  const stale = app.res.spectrumKey !== resultKey('spectrum', app.P);
  const withReg = rows.some(q => q.regions);
  const withReach = rows.some(q => q.reach);
  if (withReach) addSignal(rows, pol, r => valueOf(r, 'reach', 'avg'));
  const csv = () => {
    const hdr = ['파장 (nm)', 'R s', 'R p', 'T s', 'T p', '흡수 s', '흡수 p', '0차 반사 s', '0차 반사 p'];
    const names = withReg ? rows.find(q => q.regions).regions.zones : [];
    if (withReg) { for (const n of names) for (const [k] of SPEC_IDX) hdr.push(`${n} ${SPEC_LABEL[k]} s`, `${n} ${SPEC_LABEL[k]} p`); hdr.push('가장자리/중심 |E|2 비 s', '가장자리/중심 |E|2 비 p'); }
    if (withReach) hdr.push('결함 위치 도달 s', '결함 위치 도달 p', '결함 산란 세기 (nm2)', '신호 잠재력 (상대)');
    saveCSV([hdr, ...rows.map(q => {
      const row = [q.lam, q.R[0], q.R[1], q.T[0], q.T[1], 1 - q.R[0] - q.T[0], 1 - q.R[1] - q.T[1], q.R0[0], q.R0[1]];
      if (withReach) row.push(q.reach?.[0], q.reach?.[1], q.Sd, q.sig);
      if (withReg && q.regions) { q.regions.indices.forEach(ix => { for (const [k] of SPEC_IDX) row.push(...(ix.present ? ix[k] ?? [null, null] : [null, null])); }); row.push(...q.regions.sideCore); }
      return row;
    })], `${safeName(app.P.name)}_스펙트럼.csv`);
  };
  return h('div', { class: 'panel' }, h('div', { class: 'panel-h' }, h('h2', {}, `스펙트럼 (${pol === 'avg' ? '무편광' : pol + ' 편광'})`), h('span', { class: 'sp' }),
    h('button', { class: 'ghost', onclick: csv }, 'CSV'),
    h('span', { class: 'small muted' }, `${rows.length}파장${s.partial ? ' · 계산 중' : ''}${rows.some(q => q.fast) ? ' · 반복 층 배가(빠른 R/T)' : ''} · 차수 ${s.settings.nharm} · θ ${s.settings.theta}°${stale ? ' · (이전 설정)' : ''}`)),
    lineChart(series, { height: 320, xlabel: '파장 (nm)', ylabel: '비율', yRange: [0, 1], legend: true }),
    h('div', { class: 'small muted', style: 'margin-top:6px' }, '0차 반사와 전체 반사의 차이 = 회절로 다른 방향으로 나간 빛. 흡수 = 1 − R − T.'),
    withReach ? reachPanel(app, rows, pol) : null,
    s.partial ? null : resoPanel(app, rows, +s.settings.theta, s.settings, pol, withReach),
    withReg ? specRegionCharts(app, rows, pol) : h('div', { class: 'small muted', style: 'margin-top:10px' }, '왼쪽에서 "영역 지수도 파장별로 계산"을 켜고 다시 계산하면, 파장별 바닥 도달·흡수·집중도 같은 영역 지수 그래프가 여기에 나옵니다.'));
}

// Resonances of one spectrum: chart with the lines marked, and the table (refine, open the cross-section).
function reachPanel(app, rows, pol) {
  const rs = rows.filter(r => r.reach), xs = rs.map(r => r.lam);
  const best = rs.reduce((a, r) => (r.sig > (a?.sig ?? -1) ? r : a), null);
  return h('div', { style: 'margin-top:14px' },
    h('div', { class: 'panel-h' }, h('h2', {}, '결함 위치 도달과 신호 잠재력')),
    h('div', { style: 'display:grid;grid-template-columns:repeat(auto-fit,minmax(300px,1fr));gap:12px' },
      h('div', {}, h('div', { class: 'small', style: 'font-weight:600' }, '① 결함 자리에 닿는 빛 |E|² (입사 = 1)'),
        lineChart([{ name: 's 편광', color: SERIES[0], xs, ys: rs.map(r => r.reach[0]), dash: true }, { name: 'p 편광', color: SERIES[1], xs, ys: rs.map(r => r.reach[1]), dash: true },
          { name: '평균', color: SERIES[2], xs, ys: rs.map(r => (r.reach[0] + r.reach[1]) / 2) }], { height: 220, xlabel: '파장 (nm)', ylabel: '|E|²', legend: true, zeroFloor: true, hline: 1 })),
      h('div', {}, h('div', { class: 'small', style: 'font-weight:600' }, '신호 잠재력 (상대) = 결함 산란 세기 × ① 도달 × ② 귀환'),
        lineChart([{ name: '신호 잠재력', color: SERIES[3], xs, ys: rs.map(r => r.sig) }, { name: '결함 산란 세기 (상대)', color: SERIES[4], xs, ys: (() => { const m = Math.max(...rs.map(r => r.Sd || 0)) || 1; return rs.map(r => (r.Sd || 0) / m); })(), dash: true }],
          { height: 220, xlabel: '파장 (nm)', ylabel: '상대값', legend: true, zeroFloor: true }))),
    h('div', { class: 'small muted', style: 'margin-top:6px;line-height:1.6' },
      best ? `가장 큰 신호 잠재력: λ ${best.lam} nm. ` : '',
      '결함 산란 세기 = 결함의 재료 차이(|Δε|)와 부피로 정해지는 값으로 파장마다 달라집니다 (재료 치환 결함은 특히 큼). ② 귀환은 이 입사각에서 거꾸로 나가는 빛으로 근사했습니다 (수직 입사면 같은 방향). 배경·노이즈는 들어 있지 않으니, 후보 파장을 고른 뒤 결함 검사(조건 탐색)로 SNR을 확인하세요.'));
}

function resoPanel(app, rows, theta, st, pol, withReach = false) {
  const v = detectState(app), xs = rows.map(r => r.lam), ys = rows.map(r => valueOf(r, v.qty, pol));
  const t = peakTable(app, { xs, rows, theta, settings: st, pol, onRefine: (p, w, seed) => refineReso(app, p, w, seed, theta, st), onClassify: (pk, seed) => classifyReso(app, pk, seed, theta, st), onOpen: (lam, th) => openAt(app, lam, th, st) });
  return h('div', { style: 'margin-top:14px' },
    h('div', { class: 'panel-h' }, h('h2', {}, '공진 자동 탐지'), h('span', { class: 'sp' }), detectControls(app, () => app.renderStage(), withReach)),
    markedChart(xs, ys, t.peaks, [...QTY, ...QTY_REACH].find(q => q[0] === v.qty)[1], refinedSeries(app, theta, pol)), t.el);
}

/* ---------- dispersion map ---------- */
function dispView(app) {
  const d = app.res.dispersion;
  if (!d) return h('div', { class: 'panel' }, h('div', { class: 'muted' }, app.busy === 'dispersion' ? '계산 중…' : '왼쪽에서 각도 범위(시작 θ ≠ 끝 θ)를 정하고 "각도 × 파장 지도 계산"을 누르세요.'));
  const pol = app.P.calc.pol, v = detectState(app), st = d.settings;
  const lams = st.lams.map(Number), thetas = st.thetas.map(Number);
  const il = new Map(lams.map((l, i) => [l, i])), it = new Map(thetas.map((t, i) => [t, i]));
  const withReach = d.rows.some(r => r.reach);
  if (!withReach && QTY_REACH.some(q => q[0] === v.qty)) v.qty = 'A';
  // return for each wavelength: mean reach (both polarizations) over the angles inside the detection NA
  const naDet = app.ui.dispNA ??= Math.max(0.1, ...app.P.insp.modes.map(m => +m.col?.na || 0)) || 0.8;
  const thDet = Math.asin(Math.min(0.999, naDet)) * 180 / Math.PI;
  if (withReach) {
    const ret = new Map();
    for (const r of d.rows) if (r.reach && r.theta <= thDet + 1e-9) { const a = ret.get(r.lam) || [0, 0]; a[0] += valueOf(r, 'reach', 'avg'); a[1]++; ret.set(r.lam, a); }
    addSignal(d.rows, pol, r => { const a = ret.get(r.lam); return a && a[1] ? a[0] / a[1] : valueOf(r, 'reach', 'avg'); });
  }
  const byT = thetas.map(() => []);
  const grid = thetas.map(() => lams.map(() => NaN));
  for (const r of d.rows) { const a = it.get(+r.theta), b = il.get(+r.lam); if (a == null || b == null) continue; grid[a][b] = valueOf(r, v.qty, pol); byT[a].push(r); }
  const qname = [...QTY, ...QTY_REACH].find(q => q[0] === v.qty)[1];
  const marks = [];
  if (!d.partial) byT.forEach((rs, a) => { rs.sort((p, q) => p.lam - q.lam); for (const p of detect(app, rs.map(r => r.lam), rs.map(r => valueOf(r, v.qty, pol)))) marks.push([p.lam, thetas[a], p.sign]); });
  let lo = Infinity, hi = -Infinity;
  for (const row of grid) for (const x of row) if (Number.isFinite(x)) { lo = Math.min(lo, x); hi = Math.max(hi, x); }
  if (!(hi > lo)) { lo = 0; hi = 1; }
  const sel = app.ui.dispSel ?? thetas[0];
  const a = it.get(sel) ?? 0, rs = byT[a];
  const stale = app.res.dispersionKey !== resultKey('dispersion', app.P);
  const lines = app.cell ? rayleighLines(app.cell, +st.phi || 0, thetas, lams[0], lams[lams.length - 1]) : [];
  if (withReach && thDet <= thetas[thetas.length - 1]) lines.push({ label: `검출 NA ${naDet}`, color: 'rgba(160,240,170,0.95)', pts: [[lams[0], thDet], [lams[lams.length - 1], thDet]] });
  const csv = () => {
    const hdr = ['입사각 θ (°)', '파장 (nm)', 'R s', 'R p', 'T s', 'T p', '흡수 s', '흡수 p', '0차 반사 s', '0차 반사 p', ...(withReach ? ['결함 위치 도달 s', '결함 위치 도달 p', '결함 산란 세기 (nm2)', '신호 잠재력 (상대)'] : [])];
    saveCSV([hdr, ...[...d.rows].sort((p, q) => p.theta - q.theta || p.lam - q.lam).map(q => [q.theta, q.lam, q.R[0], q.R[1], q.T[0], q.T[1], 1 - q.R[0] - q.T[0], 1 - q.R[1] - q.T[1], q.R0[0], q.R0[1],
      ...(withReach ? [q.reach?.[0], q.reach?.[1], q.Sd, q.sig] : [])])],
      `${safeName(app.P.name)}_분산지도_φ${st.phi}.csv`);
  };
  return h('div', { style: 'display:flex;flex-direction:column;gap:12px' },
    stale ? h('div', { class: 'note', style: 'background:var(--warn-soft);color:var(--warn-ink)' }, '구조·재료·RCWA 설정이 바뀌었습니다 — 지금 지도는 이전 설정입니다. 다시 계산하세요.') : null,
    h('div', { class: 'panel' },
      h('div', { class: 'panel-h' }, h('h2', {}, `각도 × 파장 지도: ${qname} (${pol === 'avg' ? '무편광' : pol + ' 편광'}, φ ${st.phi}°)`), h('span', { class: 'sp' }),
        h('select', { onchange: e => { v.qty = e.target.value; app.renderStage(); } }, ...(withReach ? [...QTY, ...QTY_REACH] : QTY).map(([k, l]) => h('option', { value: k, selected: v.qty === k }, l))),
        withReach ? h('label', { class: 'small', title: '신호 잠재력의 ② 귀환: 이 NA 안의 각도들(이 방위각 단면)에서 결함 자리 도달을 평균' }, '검출 NA ',
          h('input', { type: 'number', step: 0.05, min: 0.1, max: 0.99, value: naDet, style: 'width:64px', onchange: e => { app.ui.dispNA = Math.min(0.99, Math.max(0.05, +e.target.value || 0.8)); renderCenter(app); } })) : null,
        h('button', { class: 'ghost', onclick: csv }, 'CSV'),
        h('span', { class: 'small muted' }, `${d.rows.length}/${thetas.length * lams.length}조건${d.partial ? ' · 계산 중' : ''} · 차수 ${st.nharm}`)),
      dispersionMap({ lams, thetas, grid, range: [lo, hi], sel, qname, onPick: t => { app.ui.dispSel = t; renderCenter(app); },
        // Rayleigh-Wood lines and the peak / dip marks can be hidden (the detection NA line stays)
        lines: (v.mapShow ??= { lines: true, marks: true }).lines ? lines : lines.filter(L => L.color), marks: v.mapShow.marks ? marks : [],
        show: v.mapShow, onShow: (k, on) => { v.mapShow[k] = on; renderCenter(app); } }),
      withReach ? h('div', { class: 'small muted', style: 'margin-top:6px' }, `결함 위치 도달 ①: 그 각도·파장의 평면파가 결함 자리에 만드는 |E|² (입사 = 1). 상반 정리로 같은 값이 그 방향으로 산란된 빛이 렌즈로 돌아가는 정도이기도 해서, 초록 선(검출 NA ${naDet}) 아래 영역의 평균이 ② 귀환입니다. 신호 잠재력 = 결함 산란 세기 × ① × ② (그 파장의 ②, 최댓값 = 1). 조명 각도 범위(조리개)에 해당하는 행들을 보면 그 모드의 ①입니다.`) : null,
      h('div', { class: 'small muted', style: 'margin-top:6px' }, '읽는 법: 각도에 따라 비스듬히 움직이는 밝은·어두운 띠 = 표면을 따라 전파하는 공진(표면 플라즈몬, 도파 모드)으로, 보통 점선(새 회절 차수가 생기는 파장) 가까이에서 그 기울기를 따라갑니다. 각도와 무관하게 수평으로 서 있는 띠 = 홀·기둥·틈 안에 갇힌 국소 공진. 편광(s/p)을 바꿔 보면 금속 line의 플라즈몬은 p(TM)에서만 나타납니다.')),
    d.partial ? null : h('div', { class: 'panel' },
      h('div', { class: 'panel-h' }, h('h2', {}, `θ ${thetas[a]}° 스펙트럼의 공진`), h('span', { class: 'sp' }),
        h('select', { onchange: e => { app.ui.dispSel = +e.target.value; renderCenter(app); } }, ...thetas.map(t => h('option', { value: t, selected: t === thetas[a] }, `θ ${t}°`))),
        detectControls(app, () => app.renderStage(), withReach)),
      (() => {
        const xs = rs.map(r => r.lam), ys = rs.map(r => valueOf(r, v.qty, pol));
        const t = peakTable(app, { xs, rows: rs, theta: thetas[a], settings: st, pol, onRefine: (p, w, seed) => refineReso(app, p, w, seed, thetas[a], st), onClassify: (pk, seed) => classifyReso(app, pk, seed, thetas[a], st), onOpen: (lam, th) => openAt(app, lam, th, st) });
        return h('div', {}, markedChart(xs, ys, t.peaks, qname, refinedSeries(app, thetas[a], pol)), t.el);
      })()));
}

const SPEC_IDX = [['flux_bottom', '바닥 도달 (입사 대비)'], ['absorbed', '흡수 (입사 대비)'], ['E2_mean', '평균 |E|²'], ['flux_top', '유입 (맨 위)'], ['penetration', '침투 깊이 (nm)'], ['Ez_frac', '|Ez|² 비율']];
const SPEC_LABEL = { flux_bottom: '바닥 도달', absorbed: '흡수', E2_mean: '평균 |E|2', flux_top: '유입', penetration: '침투 깊이', Ez_frac: '|Ez|2 비율' };

// Region indices versus wavelength (one line per region), with the best wavelength of every region.
function specRegionCharts(app, rows, pol) {
  const v = app.ui.specReg ??= { idx: 'flux_bottom', show: null };
  const first = rows.find(q => q.regions).regions, names = first.zones, kinds = first.kinds;
  if (!v.show || v.show.length !== names.length) v.show = names.map(() => true);
  const rs = rows.filter(q => q.regions);
  const xs = rs.map(q => q.lam);
  const val = (ix, k) => { if (!ix.present) return NaN; const a = ix[k]; if (!a) return NaN; if (k === 'penetration') { const p = polIdx(pol).map(i => a[i]).filter(x => x != null); return p.length ? p.reduce((s, x) => s + x, 0) / p.length : (first.depth ?? NaN); } return polVal(a, pol); };
  const logY = v.idx === 'E2_mean' || v.idx === 'flux_bottom';
  // on a log axis, values at the numerical noise floor (or slightly negative) are left out instead of plunging
  const clip = y => (logY && !(y > 1e-9) ? NaN : y);
  const series = names.map((n, q) => v.show[q] ? { name: n.replace(/ \(.*\)/, ''), color: q < 3 ? ZCOL[q] : RCOL[(q - 3) % RCOL.length], dash: kinds[q] === 'roi', xs, ys: rs.map(r => clip(val(r.regions.indices[q], v.idx))) } : null).filter(Boolean);
  const scs = rs.map(r => polVal(r.regions.sideCore.map(x => x ?? NaN), pol));
  const best = names.map((n, q) => {
    let bi = -1, bv = -Infinity;
    rs.forEach((r, i) => { const y = val(r.regions.indices[q], v.idx); if (Number.isFinite(y) && y > bv) { bv = y; bi = i; } });
    return bi < 0 ? null : h('div', {}, h('span', { class: 'sw', style: `background:${q < 3 ? ZCOL[q] : RCOL[(q - 3) % RCOL.length]}` }), ` ${n.replace(/ \(.*\)/, '')}: 가장 큰 파장 `, h('b', {}, `${xs[bi]} nm`), ` (${v.idx === 'penetration' ? bv.toFixed(0) + ' nm' : ['E2_mean'].includes(v.idx) ? fmtTick(bv) : pct(bv)})`);
  });
  return h('div', { style: 'margin-top:14px' },
    h('div', { class: 'panel-h' }, h('h2', {}, '파장별 영역 지수'), h('span', { class: 'sp' }),
      h('select', { onchange: e => { v.idx = e.target.value; app.renderStage(); } }, ...SPEC_IDX.map(([k, l]) => h('option', { value: k, selected: v.idx === k }, l)))),
    h('div', { class: 'chips', style: 'margin-bottom:6px' }, ...names.map((n, q) => h('label', { class: 'small', style: 'display:inline-flex;gap:4px;align-items:center;margin-right:8px' },
      h('input', { type: 'checkbox', checked: v.show[q], onchange: e => { v.show[q] = e.target.checked; app.renderStage(); } }),
      h('span', { class: 'sw', style: `background:${q < 3 ? ZCOL[q] : RCOL[(q - 3) % RCOL.length]}` }), n.replace(/ \(.*\)/, '')))),
    lineChart(series, { height: 280, xlabel: '파장 (nm)', ylabel: SPEC_IDX.find(x => x[0] === v.idx)[1], legend: true, zeroFloor: !logY, logY }),
    h('div', { class: 'small', style: 'margin-top:6px;display:flex;flex-direction:column;gap:2px' }, ...best),
    scs.some(Number.isFinite) ? h('div', { style: 'margin-top:12px' }, h('div', { class: 'small', style: 'margin-bottom:4px' }, '가장자리/중심 |E|² 비 (1보다 크면 벽 쪽이 밝음: 측벽 결함에 민감)'),
      lineChart([{ name: '가장자리/중심', color: SERIES[3], xs, ys: scs }], { height: 200, xlabel: '파장 (nm)', ylabel: '비', hline: 1 })) : null,
    h('div', { class: 'small muted', style: 'margin-top:6px' }, '점선 = 사용자 영역. "바닥 도달"과 "평균 |E|²"은 로그 축이며 1e-9 아래(계산 잡음 수준)는 그리지 않습니다. 영역 지수는 스펙트럼 계산 때의 사용자 영역 기준입니다.'));
}

function convView(app) {
  const s = app.res.converge;
  const oneD = app.cell?.oneD, top = Math.max(+app.P.calc.nharm * 2, oneD ? 81 : 169);
  const list = harmsOf(app, oneD).filter(n => n <= top);
  const runBtn = (label) => h('button', { class: s ? 'ghost' : 'pri', disabled: !!app.busy || !app.server || !app.cell, onclick: () => runConverge(app),
    title: '지금 파장·각도에서 차수를 바꿔 가며 R, T를 계산합니다 (법선 벡터 방식과 단순 방식 둘 다)' }, label);
  if (!s) return h('div', { class: 'panel' },
    h('div', { class: 'muted', style: 'margin-bottom:10px' }, app.busy === 'converge' ? '계산 중…'
      : `왼쪽 파장(가장 짧은 파장 권장)·각도에서 차수 ${list[0]} ~ ${list[list.length - 1]} (${list.length}단계 × 2방식)를 계산해 R, T가 언제 안정되는지 봅니다. 큰 차수까지 보려면 왼쪽 푸리에 차수를 먼저 올리세요 (지금 차수의 2배까지 계산).`),
    app.busy === 'converge' ? null : runBtn('수렴 확인 실행'));
  const pol = app.P.calc.pol, rows = s.rows;
  const by = f => rows.filter(r => r.factor === f).sort((a, b) => a.nharm - b.nharm);
  const series = [];
  ['nv', 'laurent'].forEach((f, i) => {
    const rr = by(f); if (!rr.length) return;
    series.push({ name: `R (${f === 'nv' ? '법선 벡터' : 'Laurent'})`, color: SERIES[0], dash: i === 1, markers: true, xs: rr.map(r => r.nharm), ys: rr.map(r => polVal(r.R, pol)) });
    series.push({ name: `T (${f === 'nv' ? '법선 벡터' : 'Laurent'})`, color: SERIES[2], dash: i === 1, markers: true, xs: rr.map(r => r.nharm), ys: rr.map(r => polVal(r.T, pol)) });
  });
  const nv = by('nv');
  let verdict = '';
  if (nv.length >= 2) {
    const a = nv[nv.length - 1], b = nv[nv.length - 2];
    const d = Math.max(Math.abs(polVal(a.R, pol) - polVal(b.R, pol)), Math.abs(polVal(a.T, pol) - polVal(b.T, pol)));
    verdict = `법선 벡터 방식: 차수 ${b.nharm} → ${a.nharm}에서 R, T 변화 ${pct(d)}. ` + (d < 0.005 ? '수렴했습니다 — 작은 차수로 계산해도 됩니다.' : d < 0.02 ? '거의 수렴 (경향 분석에는 충분).' : '아직 수렴하지 않았습니다 — 차수를 늘리거나 결과를 경향으로만 보세요.');
  }
  return h('div', { class: 'panel' }, h('div', { class: 'panel-h' }, h('h2', {}, '수렴 확인'), h('span', { class: 'sp' }), runBtn('다시 실행'),
    h('button', { class: 'ghost', onclick: () => saveCSV([['방식', '차수', 'R s', 'R p', 'T s', 'T p', '에너지 오차'], ...rows.map(q => [q.factor, q.nharm, q.R[0], q.R[1], q.T[0], q.T[1], Math.max(...q.balance.map(Math.abs), ...(q.spurious || []))])], `${safeName(app.P.name)}_수렴.csv`) }, 'CSV'), h('span', { class: 'small muted' }, `λ ${s.settings.lam} nm${s.partial ? ' · 계산 중' : ''}`)),
    lineChart(series, { height: 300, xlabel: '푸리에 차수 개수', ylabel: '비율', legend: true }),
    verdict ? h('p', {}, verdict) : null,
    h('table', { class: 'tbl' }, h('thead', {}, h('tr', {}, h('th', {}, '방식'), h('th', {}, '차수'), h('th', {}, 'R'), h('th', {}, 'T'), h('th', {}, '에너지 오차'))),
      h('tbody', {}, ...rows.map(r => h('tr', {}, h('td', {}, r.factor === 'nv' ? '법선 벡터' : 'Laurent'), h('td', { class: 'mono' }, r.nharm), h('td', { class: 'mono' }, pct(polVal(r.R, pol))),
        h('td', { class: 'mono' }, pct(polVal(r.T, pol))), h('td', { class: 'mono' }, Math.max(...r.balance.map(Math.abs), ...(r.spurious || [])).toExponential(1)))))));
}
