// Stage 4 — defect inspection of the defect drawn in the structure (stage 1: the active defect case; the defect
// structure minus the reference, sliced around the defect). Its scattering follows from the distorted-wave Born
// approximation on top of the RCWA solution of the perfect array. The analysis conditions are rows of a table
// (wavelength x inspection mode x focus); the conditions of one wavelength share the RCWA solves. For every condition:
// images, the die-to-die difference on sensor pixels with detector and wafer noise, SNR and detection (P5), and
// optionally SNR through focus; the defect size can be swept (the drawn defect rebuilt for each value).
import { h, hashOf } from '../core/util.js';
import { cellKey, buildKey, activeCase, MODE_PRESETS, DEFAULT_INSP } from '../core/state.js';
import { uid } from '../geom/studio.js';
import { DEFECT_KINDS, DEFECT_FIELDS } from '../geom/defects.js';
import { LAM_MIN, LAM_MAX } from '../model/materials.js';
import { drawnDefect } from '../model/defectRaster.js';
import { f32, LITE_MISSING } from '../api.js';
import { mapView } from './fieldmap.js';
import { saveCSV, saveJSON, savePNG, safeName } from './export.js';
import { lineChart, cmaps, cssColor, colorbar, SERIES, fmtTick } from './plot.js';
import { pupilSvg, shapeEditor, illumSamples, detPoints, maskB64, modeKind, ILL_PRESETS, COL_PRESETS } from './pupilView.js';
import { exploreView } from './explore.js';
import { decideMethod, METHOD_NAME, gradeOf, gradeColor, card, taskGB } from './judge.js';

const TABS = [['optics', '광학 설정 · 조건'], ['explore', '조건 탐색'], ['sum', '요약 · SNR'], ['img', '영상'], ['size', '결함 크기 스윕'], ['pupil', 'Pupil'], ['depth', '깊이별 기여'], ['geo', '결함 형상'], ['cmp', '비교']];
const FIELDS = [['auto', '자동 (권장)'], ['local', '국소장 보정 (1차)'], ['periodic', '주기 결함 RCWA (자기 일관)'], ['area', '면적 반사율 (넓은 결함 영역)'], ['born', '순수 Born (비교용)']];
// kinds whose wide versions are a patch of changed cells (the area field): hole defects, a local step skip, a residue
const WIDE = d => IN_HOLE.has(d.kind) || d.kind === 'skip' || d.kind === 'residue';
const HARM = [25, 49, 61, 81, 121, 169];
const POLS = [['unpol', '무편광'], ['s', 's (TE, 웨이퍼면에 평행)'], ['p', 'p (TM, 입사면 안)'], ['x', '선형 X'], ['y', '선형 Y']];
const ANALYZERS = [['none', '없음'], ['x', 'X'], ['y', 'Y']];
const LAM_CHOICES = [193, 213, 248, 266, 300, 355, 365, 405, 436, 488, 532, 546, 633];
// defect kinds that stay inside their hole: the field of the array with the change in every cell suits them
const IN_HOLE = new Set(['plug', 'holecd', 'holeshift', 'swap', 'unetch']);
// A local step skip is a hole defect when its region is a cylinder (one hole), or when the step it undoes is a hole
// etch (holes or a rectangle list, e.g. a rectangular contact): the region then stays inside a hole or contact
// (an unetched bottom, a residue on a contact wall). A box after another step is a line piece or one recess.
const HOLE_MASKS = new Set(['holes', 'rects']);
const inHole = (d, P) => IN_HOLE.has(d.kind) || (d.kind === 'skip' && (d.shape === 'cyl' ||
  (() => { const st = P.steps?.find(s => s.id === d.afterStep); return st?.type === 'etch' && HOLE_MASKS.has(st.mask); })()));
// defect-step parameters that make sense as a "size" to sweep
const SWEEPABLE = { particle: ['d'], bridge: ['w', 'h', 'len'], open: ['w', 'len', 'depth'], void: ['d'], residue: ['t', 'sx', 'sy'],
  plug: ['h'], holecd: ['delta', 'd1'], holeshift: ['dx', 'dy', 'tilt'], swap: ['d1', 'd0', 'a1'], unetch: ['h'],
  skip: ['len', 'w', 'r', 'keep'] };
const NOISE = [['shot', '광자 샷'], ['read', '읽기'], ['wafer', '웨이퍼']];

export const inspKey = P => hashOf([buildKey(P), cellKey(P), P.matMap, P.customNK, P.insp, P.calc.nharm, P.calc.factor]);

const modeOf = (I, id) => I.modes.find(m => m.id === id);
const condsOf = I => I.conds.filter(c => modeOf(I, c.mode));
const lamsOf = I => [...new Set(condsOf(I).map(c => +c.lam))].sort((a, b) => a - b);
const blank = v => v === '' || v == null || !isFinite(+v);
// Supercell of the periodic-defect field: cells along a1, a2 (1 x 1 = the defect in every cell).
export function superOf(app) {
  const s = app.P.insp.sc || [1, 1], c = v => Math.max(1, Math.min(8, Math.round(+v) || 1));
  return [c(s[0]), app.cell?.oneD ? 1 : c(s[1])];
}
// The defect as the engine reads it: drawn, its field, and the supercell when the field is the periodic one.
export function defectSpec(app) {
  const field = fieldOf(app), sc = superOf(app);
  if (field === 'area') { const L = userRegion(app); return L ? { kind: 'drawn', field, region: L } : { kind: 'drawn', field }; }
  return field === 'periodic' && sc[0] * sc[1] > 1 ? { kind: 'drawn', field, supercell: sc } : { kind: 'drawn', field };
}
export function fieldOf(app) {
  const I = app.P.insp;
  if (I.field && I.field !== 'auto') return I.field;
  const items = activeCase(app.P).items.filter(d => d.on !== false);
  if (app.cell && judgeCached(app)?.method === 'area') return 'area';
  return items.length && items.every(d => inHole(d, app.P)) ? 'periodic' : 'local';
}
// Area field: the region size the user gave (nm, [Lx, Ly]) or null (automatic: the change rounded to whole cells).
const userRegion = app => { const r = app.P.insp.areaL; return r && +r[0] > 0 && +r[1] > 0 ? [+r[0], +r[1]] : null; };
// Region size for the pupil sampling: the user's, else the drawn change's extent (whole cells are at most one more).
function regionSize(app) {
  const u = userRegion(app); if (u) return Math.max(...u);
  const D = app.ui.drawn?.D, c = app.cell; if (!D?.box) return 0;
  const [lo, hi] = D.box, p = c ? Math.max(Math.hypot(...c.a1), c.oneD ? 0 : Math.hypot(...c.a2)) : 0;
  return Math.max(hi[0] - lo[0], hi[1] - lo[1]) + p;
}
// Detection samples (pupil radius) the area field needs: the image repeats every 2 pi / dk = lam nr / (NA n), which
// must hold the region about 2.5 times (else its copies alias into the image).
export function areaPupil(app, lam, naMax) {
  if (fieldOf(app) !== 'area') return 0;
  const L = regionSize(app);
  return L > 0 ? Math.min(40, Math.ceil(2.5 * L * naMax / lam) + 1) : 0;
}
// Optics of one wavelength: every condition at that wavelength becomes one entry (its own focus, polarization,
// analyzer); the engine shares illumination directions and detection points between them.
function opticsOf(I, conds, app = null, finer = 1) {
  const naMax = Math.max(0.05, ...conds.map(c => +modeOf(I, c.mode).col.na || 0));
  const nr = Math.round(Math.max(2, +I.pupil || 5, app ? areaPupil(app, Math.min(...conds.map(c => +c.lam)), naMax) : 0) * finer);
  // area field: the image shows the whole region and its edges
  const L = app && fieldOf(app) === 'area' ? regionSize(app) : 0, win = Math.max(+I.win || 1000, Math.ceil(0.7 * L / 100) * 100);
  const ill = new Map();
  return { naMax, pupil: nr, win, npx: 121, det: I.det,
    focusSweep: !I.focusSweep.on ? null : I.focusSweep.auto ? { auto: true, n: Math.max(2, +I.focusSweep.n || 11) }
      : { z0: +I.focusSweep.z0 || 0, z1: +I.focusSweep.z1 || 0, n: Math.max(2, +I.focusSweep.n || 11) },
    modes: conds.map(c => {
      const m = modeOf(I, c.mode);
      if (!ill.has(m.id)) ill.set(m.id, illumSamples(m.ill, Math.max(1, +I.illPts || 7)));
      return { id: m.id, cid: c.id, name: m.name, pol: m.pol, analyzer: m.analyzer || 'none', focus: +c.focus || 0, colNA: +m.col.na,
        ill: ill.get(m.id), det: detPoints(m.col, naMax, nr), mask: maskB64(m.col) };
    }) };
}
const settingsOf = (app, lam, conds) => ({ lam, nharm: +(app.P.insp.nharm || app.P.calc.nharm), factor: app.P.calc.factor,
  defect: defectSpec(app), optics: opticsOf(app.P.insp, conds, app) });
const serverOK = app => !!app.server?.caps?.includes('snr');

// RCWA solves of one run (all wavelengths, one defect size).
function solveCount(app) {
  const I = app.P.insp;
  let per = 0, total = 0, pill = 0;
  for (const lam of lamsOf(I)) {
    const o = opticsOf(I, condsOf(I).filter(c => +c.lam === lam), app);
    const ill = new Set(o.modes.flatMap(m => m.ill.map(p => p[0].toFixed(4) + ',' + p[1].toFixed(4)))), det = new Set(o.modes.flatMap(m => m.det.map(p => p.join(','))));
    const n = fieldOf(app) === 'area' ? 2 * ill.size : ill.size * (fieldOf(app) === 'periodic' ? 2 : 1) + det.size;
    per = Math.max(per, n); total += n;
    if (fieldOf(app) === 'periodic') pill += ill.size;
  }
  const sizes = sizeSweepOf(app)?.values.length || 1;
  return { per, total: total * sizes, sizes, pill: pill * sizes };
}

// The size sweep: one numeric parameter of one defect step of the active case, set to each value in turn.
function sizeSweepOf(app) {
  const S = app.P.insp.sizeSweep;
  if (!S.on) return null;
  const item = activeCase(app.P).items.find(d => d.id === S.item);
  const values = String(S.values || '').split(/[,\s]+/).map(Number).filter(v => isFinite(v));
  if (!item || !S.param || !values.length) return null;
  return { item, param: S.param, values, orig: item[S.param] };
}

// The drawn defect sliced for the engine (cached per structure, cell and slice thickness).
async function drawnFor(app) {
  const key = hashOf([buildKey(app.P), cellKey(app.P), app.P.insp.slice]);
  if (app.ui.drawn?.key === key) return app.ui.drawn.D;
  const b = await app.ensureBuild(), c = await app.ensureCell();
  if (!b || !c) return null;
  app.tray.start('그린 결함을 얇게 자르는 중', false);
  const D = await drawnDefect(b, c, { slice: +app.P.insp.slice || 3 }, f => app.tray.progress(f));
  app.ui.drawn = { key, D };
  return D;
}
export async function modelFor(app) {
  const D = await drawnFor(app);
  if (!D || !D.slices.length) throw new Error('결함이 없습니다 — 1단계(구조)에서 공정 단계 사이 "+ 결함"으로 결함을 넣으세요.');
  return { ...app.model(), defect: { ...D, name: activeCase(app.P).name } };
}

export function render(app, root) {
  if (root.dataset.stage !== 'insp') {
    root.dataset.stage = 'insp';
    root.replaceChildren(h('div', { class: 'grid2', style: 'grid-template-columns:310px minmax(0,1fr)' },
      h('div', { class: 'pane left', id: 'iLeft', style: 'padding:12px' }), h('div', { class: 'center', id: 'iCenter' })));
  }
  if (!app.cell && !app.cellBusy && !app.cellFailed()) app.ensureCell();
  renderLeft(app); renderCenter(app);
}

/* ---------------- left: defect, sweeps, run ---------------- */
function renderLeft(app) {
  const P = app.P, I = P.insp, el = document.getElementById('iLeft'), c = app.cell;
  const set = (k, v) => { I[k] = v; app.changed('calc'); };
  const num = (obj, k, label, step, title) => h('div', { class: 'field' }, h('label', { title }, label),
    h('input', { type: 'number', step, value: obj[k] ?? '', onchange: e => { obj[k] = e.target.value === '' ? '' : +e.target.value; app.changed('calc'); } }));
  const busy = app.busy, n = solveCount(app), conds = condsOf(I);
  const FS = I.focusSweep;
  el.replaceChildren(
    app.oldServer ? h('div', { class: 'note err', style: 'margin-bottom:8px' }, app.oldServer) : null,
    !app.server ? h('div', { class: 'note err' }, '계산 서버가 연결되지 않았습니다 (OPTIC_SIMULATOR.bat로 여세요).')
      : app.server.lite ? h('div', { class: 'note err' }, `결함 검사(영상·SNR)와 조건 탐색: ${LITE_MISSING}. Lite 판에서는 3단계 투과 해석의 빛 경로와 스펙트럼의 "결함 위치 도달"로 빛이 결함까지 가는지 볼 수 있습니다.`)
      : !serverOK(app) ? h('div', { class: 'note err' }, '계산 서버가 이전 버전입니다 — 검은 창을 닫고 OPTIC_SIMULATOR.bat를 다시 실행하세요.') : null,
    h('h2', {}, '결함'), ...defectLeft(app), sizeSweepLeft(app),
    !app.adv ? null : h('div', { class: 'field', style: 'margin-top:8px' }, h('label', { title: '결함 안의 전기장을 어떻게 잡을지' }, '결함 안의 장'),
      h('select', { onchange: e => set('field', e.target.value) }, ...FIELDS.map(([k, l]) => h('option', { value: k, selected: (I.field || 'auto') === k },
        k === 'auto' ? `${l} → ${METHOD_NAME[fieldOf({ P: { ...P, insp: { ...I, field: 'auto' } }, cell: app.cell, ui: app.ui, server: app.server, matMap: app.matMap })] || ''}` : l)))),
    !app.adv ? null : h('div', { class: 'small muted', style: 'margin:-2px 0 6px' }, '자동: 홀 안에서 끝나는 결함(홀 메움·막힘, 홀 CD, 홀 이탈, 홀·사각 contact 식각의 국소 공정 누락)은 주기 결함 RCWA, 그 밖(파티클, 브리지 등)은 국소장 보정.'),
    methodPanel(app),
    superUI(app), areaUI(app),
    h('button', { disabled: !!busy || !serverOK(app) || !c, onclick: () => runGeo(app) }, '결함 형상 미리보기'),
    h('h2', { style: 'margin-top:14px' }, '분석 조건'),
    h('div', { class: 'small', style: 'margin-bottom:6px' }, conds.length ? `${conds.length}개 조건 · 파장 ${lamsOf(I).length}개 (${lamsOf(I).join(', ')} nm)` : '조건이 없습니다', ' ',
      h('button', { class: 'ghost small', onclick: () => { app.ui.itab = 'optics'; renderCenter(app); } }, '조건 표 편집')),
    h('label', { class: 'small', style: 'display:flex;gap:6px;align-items:center;margin:4px 0', title: '조건마다 초점을 바꿔 가며 SNR을 계산하고 가장 좋은 초점을 찾습니다. RCWA를 다시 풀지 않아 시간이 거의 들지 않습니다.' },
      h('input', { type: 'checkbox', checked: !!FS.on, onchange: e => { FS.on = e.target.checked; app.changed('calc'); } }), '초점 스윕 (최적 초점 찾기, 추가 계산 거의 없음)'),
    FS.on ? h('label', { class: 'small', style: 'display:flex;gap:6px;align-items:center;margin:0 0 4px 22px', title: '표면(0)부터 결함 바닥보다 조금 아래까지' },
      h('input', { type: 'checkbox', checked: FS.auto !== false, onchange: e => { FS.auto = e.target.checked; app.changed('calc'); } }), '범위 자동 (표면 ~ 결함 바닥)') : null,
    FS.on ? h('div', { class: 'pair', style: `grid-template-columns:${FS.auto !== false ? '1fr' : '1fr 1fr 1fr'}` }, ...(FS.auto !== false ? [] : [num(FS, 'z0', '시작 (nm)', 50), num(FS, 'z1', '끝 (nm)', 50)]), num(FS, 'n', '점 수', 1)) : null,
    h('details', { style: 'margin:6px 0', open: !!app.ui.iprec, ontoggle: e => { app.ui.iprec = e.target.open; } }, h('summary', { class: 'small', style: 'cursor:pointer;font-weight:600' }, '계산 정밀도'),
      h('div', { style: 'margin-top:6px' },
        h('div', { class: 'field' }, h('label', { title: '결함 검사는 RCWA를 100번 넘게 풀므로 기본 61차수 (121은 약 4배 느림)' }, '푸리에 차수'), h('select', { onchange: e => set('nharm', +e.target.value || '') },
          h('option', { value: '', selected: !I.nharm }, `투과 해석과 같게 (${P.calc.nharm})`), ...HARM.map(v => h('option', { value: v, selected: +I.nharm === v }, String(v))))),
        h('div', { class: 'pair' }, num(I, 'illPts', '모드당 조명 방향 수', 1, '조명 조리개를 이만큼의 평면파로 나눔 (넓이 비례 가중)'), num(I, 'pupil', '검출 pupil 샘플 (반지름)', 1, '검출 방향을 가장 큰 검출 NA 안에서 몇 칸으로 나눌지 (≈ π n² 점)')),
        h('div', { class: 'pair' }, num(I, 'slice', '결함 자르기 두께 (nm)', 0.5, '그린 결함을 이 두께로 잘라 계산'), num(I, 'win', '영상 반폭 (nm)', 100, '결함 중심에서 ± 이 범위의 영상')))),
    h('div', { class: 'small muted' }, `RCWA 풀이: ${n.total}회${n.sizes > 1 ? ` (결함 크기 ${n.sizes}개 × 파장별)` : ''}. `,
      superCost(app, n), '초점·조명 편광·검출 편광·노이즈만 바꾸면 이전 풀이를 재사용해 바로 끝납니다.'),
    h('div', { style: 'display:flex;gap:6px;margin:10px 0' },
      busy ? h('button', { class: 'stop', onclick: () => { if (app.job) app.job.cancelled = true; app.ui.istop = true; } }, '중지')
        : h('button', { class: 'pri', style: 'flex:1', disabled: !serverOK(app) || !c || !conds.length, onclick: () => runInspect(app) },
          `결함 검사 계산 (${conds.length}조건${n.sizes > 1 ? ` × 크기 ${n.sizes}` : ''})`)),
    h('div', { class: 'small muted' }, fieldOf(app) === 'area'
      ? '계산법 (면적 반사율): 정상 구조와 "모든 셀에 결함" 구조를 조명 방향마다 RCWA로 풀고, 두 반사의 차이를 결함 영역 모양으로 결상한 뒤 센서 노이즈로 SNR을 냅니다.'
      : '계산법: 완전한 어레이를 RCWA로 풀고, 결함이 만드는 산란광을 상반 정리를 쓴 왜곡파 보른 근사(DWBA)로 구한 뒤, 조건마다 검출 조리개 안의 빛으로 영상을 만들고 센서 노이즈로 SNR을 냅니다.'));
}

function defectLeft(app) {
  const P = app.P, c = activeCase(P), items = c.items.filter(d => d.on !== false);
  const go = () => { app.stage = 'structure'; app.ui.sel = items[0] ? { type: 'defect', id: items[0].id } : null; app.renderFlow(); app.renderStage(); };
  return [
    P.defects.cases.length > 1 ? h('div', { class: 'chips', style: 'margin-bottom:4px' }, ...P.defects.cases.map(k => h('span', { class: 'chip def' + (k.id === c.id ? ' on' : ''),
      title: '결함 케이스 전환', onclick: () => { P.defects.active = k.id; app.changed('geom'); } }, `${k.name} (${k.items.length})`))) : h('div', { class: 'small', style: 'margin-bottom:4px' }, h('b', {}, c.name)),
    items.length ? h('ul', { class: 'small', style: 'margin:0 0 6px 16px;padding:0' }, ...items.map(d => h('li', {}, `${DEFECT_KINDS[d.kind]?.label || d.kind}${d.mat ? ' · ' + (P.materials.find(m => m.id === d.mat)?.name || d.mat) : ''}`)))
      : h('div', { class: 'note', style: 'margin-bottom:6px' }, '이 케이스에는 결함이 없습니다. 1단계(구조)에서 공정 단계 사이 "+ 결함"으로 넣으세요 (파티클, 브리지, 홀 메움·막힘, 홀 CD, 홀 이탈·기울어짐 등).'),
    h('button', { class: 'ghost', style: 'margin-bottom:4px', onclick: go }, items.length ? '1단계에서 결함 편집' : '1단계로 가서 결함 그리기')];
}

function sizeSweepLeft(app) {
  const P = app.P, S = P.insp.sizeSweep, items = activeCase(P).items.filter(d => d.on !== false && SWEEPABLE[d.kind]);
  if (!items.length) return null;
  const ch = () => app.changed('calc');
  if (!items.some(d => d.id === S.item)) { S.item = items[0].id; S.param = SWEEPABLE[items[0].kind][0]; }
  const item = items.find(d => d.id === S.item);
  const params = SWEEPABLE[item.kind];
  if (!params.includes(S.param)) S.param = params[0];
  const label = k => (DEFECT_FIELDS[item.kind].find(f => f[0] === k)?.[1] || k);
  return h('div', { style: 'margin-top:6px' },
    h('label', { class: 'small', style: 'display:flex;gap:6px;align-items:center', title: '결함 단계의 숫자 하나를 바꿔 가며 구조를 다시 만들고 모든 조건을 계산합니다 (값마다 RCWA를 새로 풂)' },
      h('input', { type: 'checkbox', checked: !!S.on, onchange: e => { S.on = e.target.checked; ch(); } }), '결함 크기 스윕'),
    S.on ? h('div', { style: 'margin-top:4px' },
      h('div', { class: 'pair' },
        h('select', { onchange: e => { S.item = e.target.value; S.param = SWEEPABLE[items.find(d => d.id === S.item).kind][0]; ch(); } }, ...items.map(d => h('option', { value: d.id, selected: d.id === S.item }, DEFECT_KINDS[d.kind]?.label || d.kind))),
        h('select', { onchange: e => { S.param = e.target.value; ch(); } }, ...params.map(k => h('option', { value: k, selected: k === S.param }, label(k))))),
      h('div', { class: 'field', style: 'margin-top:4px' }, h('label', {}, `값들 (쉼표로, 지금 값 ${item[S.param]})`),
        h('input', { type: 'text', value: S.values || '', placeholder: '예: 2, 4, 8, 16', onchange: e => { S.values = e.target.value; ch(); } })),
      h('div', { class: 'small muted' }, '값마다 결함 구조를 다시 만들고 모든 조건을 계산합니다. 계산이 끝나면 원래 값으로 돌아갑니다.')) : null);
}

async function runGeo(app) {
  app.ui.itab = 'geo';
  try {
    const model = await modelFor(app);
    await app.run('defectgeo', { lam: lamsOf(app.P.insp)[0] || +app.P.calc.lam, defect: defectSpec(app) }, '결함 형상 만드는 중', model);
    app.res.defectgeoKey = inspKey(app.P);
  } catch (e) { app.tray.error(e.message); }
  renderCenter(app);
}

// One job per (defect size, wavelength). Results: set.runs = [{ size, lam, r }]. only: condition ids to compute
// (the exploration's best candidates), else the whole table.
export async function runInspect(app, only = null) {
  app.ui.itab = app.ui.itab && !['geo', 'optics', 'explore'].includes(app.ui.itab) ? app.ui.itab : 'sum';
  if (only) app.ui.itab = 'sum';
  app.ui.istop = false;
  const I = app.P.insp, conds = condsOf(I).filter(c => !only || only.includes(c.id)), SZ = sizeSweepOf(app);
  const lams = [...new Set(conds.map(c => +c.lam))].sort((a, b) => a - b);
  const sizes = SZ ? SZ.values : [null];
  const set = { runs: [], sizes: [], conds: conds.map(c => ({ ...c, modeName: modeOf(I, c.mode)?.name })), sweep: SZ && { param: SZ.param, kind: SZ.item.kind, orig: SZ.orig },
    key: inspKey(app.P), caseName: activeCase(app.P).name, when: new Date().toISOString() };
  const total = sizes.length * lams.length;
  let k = 0;
  try {
    for (const size of sizes) {
      if (app.ui.istop) break;
      if (size != null) { SZ.item[SZ.param] = String(size); app.changed('geom', { rerender: false }); await app.ensureBuild(); }
      const model = await modelFor(app);
      for (const lam of lams) {
        if (app.ui.istop) break;
        k++;
        app.res.defect = null;
        const lc = conds.filter(c => +c.lam === lam);
        const t0 = performance.now();
        await app.run('defect', settingsOf(app, lam, lc), `결함 검사 (${k}/${total}: λ ${lam} nm${size != null ? `, ${SZ.param} = ${size}` : ''}, 조건 ${lc.length}개)`, model);
        const r = app.res.defect;
        if (!r || r.lam !== lam) { app.ui.istop = true; break; }
        set.runs.push({ size, lam, r, t: (performance.now() - t0) / 1000 });
        if (!set.sizes.includes(size)) set.sizes.push(size);
        app.res.defectSet = set;
        app.ui.icond ??= conds[0]?.id; app.ui.isize = size;
        renderCenter(app);
      }
    }
  } catch (e) { app.tray.error(e.message); }
  finally {
    if (SZ) { SZ.item[SZ.param] = SZ.orig; app.changed('geom', { rerender: false }); }
  }
  if (set.runs.length) {
    app.res.defectSet = set;
    if (!conds.some(c => c.id === app.ui.icond)) app.ui.icond = conds[0].id;
    if (!set.sizes.includes(app.ui.isize)) app.ui.isize = set.sizes[0];
    app.res.defect = set.runs[0].r; app.res.defectKey = inspKey(app.P);
    if (set.runs.length < total) app.tray.done(`결함 검사: ${set.runs.length}/${total}개 계산 완료`);
  }
  app.renderFlow(); renderLeft(app); renderCenter(app);
}

/* ---------------- results helpers ---------------- */
const condResult = (S, cid, size) => {
  const c = S.conds.find(x => x.id === cid); if (!c) return null;
  const run = S.runs.find(x => x.size === size && x.lam === +c.lam); if (!run) return null;
  const m = run.r.modes.find(x => x.cid === cid);
  return m ? { c, run, m } : null;
};
const condLabel = (I, c) => `${c.lam} nm · ${modeOf(I, c.mode)?.name || c.modeName || c.mode}${+c.focus ? ` · 초점 ${c.focus} nm` : ''}`;
const sizeLabel = (S, v) => (v == null ? '' : `${S.sweep?.param} = ${v}`);

/* ---------------- center ---------------- */
// Exploration results arrive wavelength by wavelength.
export function refreshLive(app) {
  if (app.ui.itab === 'explore') renderCenter(app);
}
const EX = { modelFor, fieldOf, defectSpec, areaPupil, runInspect, renderCenter: a => renderCenter(a) };

export function renderCenter(app) {
  const el = document.getElementById('iCenter'); if (!el) return;
  app.ui.itab ??= 'optics';
  const tab = app.ui.itab, S = app.res.defectSet;
  const tabs = h('div', { style: 'display:flex;gap:8px;align-items:center;flex-wrap:wrap' },
    h('div', { class: 'seg', style: 'flex-wrap:wrap' }, ...TABS.filter(([k]) => (k !== 'size' || S?.sizes.length > 1) && (k !== 'focus' || S?.runs.some(r => r.r.modes.some(m => m.focusSweep))))
      .map(([k, l]) => h('button', { class: tab === k ? 'on' : '', onclick: () => { app.ui.itab = k; renderCenter(app); } }, l))),
    h('span', { style: 'flex:1' }),
    S ? h('button', { class: 'ghost', title: '이 결과의 요약(조건별 SNR·판정·신호·검출 한계)을 프로젝트에 보관 — "비교" 탭에서 다른 결과와 나란히 봄', onclick: () => keepResult(app) }, '📌 결과 보관') : null,
    S ? h('button', { class: 'ghost', title: '영상까지 모든 결과를 파일로 저장 (나중에 "결과 열기"로 다시 봄)', onclick: () => saveJSON(resultFile(app, S), baseName(app) + '_결함검사.json') }, '💾 결과 (JSON)') : null,
    h('button', { class: 'ghost', title: '저장해 둔 결과 JSON을 열어 다시 봄 (계산 없이)', onclick: () => openResult(app) }, '📂 결과 열기'),
    S ? h('button', { class: 'ghost', onclick: () => saveSummary(app) }, '요약 CSV') : null,
    S ? h('button', { class: 'pri', title: '구조·재료·조건·결과·영상·해설을 한 HTML 문서로 (브라우저에서 PDF로 인쇄 가능)', onclick: () => exportReport(app) }, '📄 리포트') : null);
  let body;
  if (tab === 'optics') body = opticsView(app);
  else if (tab === 'explore') body = exploreView(app, EX);
  else if (tab === 'geo') body = geoView(app);
  else if (tab === 'cmp') body = cmpView(app);
  else if (!S) body = h('div', { class: 'panel' }, h('div', { class: 'muted' }, app.busy === 'defect' ? '계산 중… (아래 진행 표시)' : '"광학 설정 · 조건" 탭에서 분석 조건을 만들고 왼쪽 "결함 검사 계산"을 누르세요.'));
  else {
    const stale = S.key !== inspKey(app.P) && !S.loaded;
    let view;
    if (tab === 'focus') app.ui.itab = 'sum';
    try { view = { sum: sumView, img: imgView, focus: sumView, size: sizeView, pupil: pupilView, depth: depthView }[tab](app, S); }
    catch (e) { console.error(e); view = h('div', { class: 'note err' }, `이 화면을 그리지 못했습니다: ${e.message}`); }
    body = h('div', { style: 'display:flex;flex-direction:column;gap:12px' },
      S.loaded ? h('div', { class: 'note info' }, `파일에서 불러온 결과입니다: ${S.loaded}`) : null,
      stale ? h('div', { class: 'note' }, '설정이 바뀌었습니다 — 지금 보이는 결과는 이전 설정입니다. 다시 계산하세요 (초점·편광·노이즈만 바뀌었으면 바로 끝납니다).') : null, view);
  }
  el.replaceChildren(tabs, body);
}

// Condition / size pickers for the result views.
function pickers(app, S, { size = true } = {}) {
  const I = app.P.insp;
  return h('div', { style: 'display:flex;gap:10px;align-items:center;flex-wrap:wrap' },
    h('span', { class: 'small' }, '조건'),
    h('select', { onchange: e => { app.ui.icond = e.target.value; renderCenter(app); } }, ...S.conds.map(c => h('option', { value: c.id, selected: c.id === app.ui.icond }, condLabel(I, c)))),
    size && S.sizes.length > 1 ? h('span', { class: 'small' }, S.sweep.param) : null,
    size && S.sizes.length > 1 ? h('div', { class: 'seg' }, ...S.sizes.map(v => h('button', { class: v === app.ui.isize ? 'on' : '', onclick: () => { app.ui.isize = v; renderCenter(app); } }, String(v)))) : null);
}

/* ---------------- optics: condition table, modes, detector ---------------- */
function opticsView(app) {
  const I = app.P.insp, ch = () => { app.changed('calc'); };
  const m = modeOf(I, I.mode) || I.modes[0];
  const nPts = Math.max(1, +I.illPts || 7);
  return h('div', { style: 'display:flex;flex-direction:column;gap:12px' },
    condTable(app),
    h('div', { class: 'panel' }, h('div', { class: 'panel-h' }, h('h2', {}, '검사 모드 (조리개)'), h('span', { class: 'sp' }),
      h('span', { class: 'small muted' }, '카드를 누르면 아래에서 그 모드의 조명·검출 조리개와 편광을 편집합니다')),
    h('div', { class: 'imgs' }, ...I.modes.map(x => h('button', {
      class: 'imgcard', style: `text-align:left;${x.id === m.id ? 'outline:2px solid var(--accent)' : ''}`, onclick: () => { I.mode = x.id; ch(); },
    }, h('div', { style: 'display:flex;justify-content:center' }, pupilSvg(x, 110, { n: nPts })),
      h('div', { class: 'cap' }, h('b', {}, x.name), h('span', {}, `${modeKind(x)} · 조건 ${I.conds.filter(c => c.mode === x.id).length}`)))),
    h('button', { class: 'imgcard', style: 'min-height:150px', onclick: () => {
      const c = { ...structuredClone(m), id: uid(), name: m.name + ' 복사' }; I.modes.push(c); I.mode = c.id; ch();
    } }, '+ 모드 복제'))),
    modePanel(app, m, ch),
    detPanel(app));
}

function condTable(app) {
  const I = app.P.insp, ch = () => app.changed('calc');
  const A = app.ui.iadd ??= { lams: [lamsOf(I)[0] || +app.P.calc.lam], modes: [I.mode], focus: '0' };
  const toggle = (arr, v) => (arr.includes(v) ? arr.filter(x => x !== v) : [...arr, v]);
  const focuses = () => String(A.focus || '0').split(/[,\s]+/).map(Number).filter(v => isFinite(v));
  const add = () => {
    let n = 0;
    for (const lam of A.lams) for (const mid of A.modes) for (const f of focuses()) {
      if (!modeOf(I, mid) || I.conds.some(c => +c.lam === +lam && c.mode === mid && +c.focus === f)) continue;
      I.conds.push({ id: uid(), lam: +lam, mode: mid, focus: f }); n++;
    }
    I.conds.sort((a, b) => a.lam - b.lam || I.modes.findIndex(m => m.id === a.mode) - I.modes.findIndex(m => m.id === b.mode) || a.focus - b.focus);
    ch(); app.tray.done(n ? `조건 ${n}개 추가` : '추가할 새 조건이 없습니다 (이미 있음)');
  };
  const nAdd = A.lams.length * A.modes.length * focuses().length;
  const conds = condsOf(I);
  return h('div', { class: 'panel' },
    h('div', { class: 'panel-h' }, h('h2', {}, '분석 조건'), h('span', { class: 'sp' }), h('span', { class: 'small muted' }, '파장 × 모드 × 초점을 골라 "조건 추가" — 같은 파장의 조건들은 RCWA 풀이를 함께 씁니다')),
    h('div', { style: 'display:grid;grid-template-columns:minmax(0,1.3fr) minmax(0,1fr) 160px auto;gap:12px;align-items:start' },
      h('div', {}, h('div', { class: 'small', style: 'font-weight:600;margin-bottom:4px' }, '파장 (nm)'),
        h('div', { class: 'chips' }, ...[...new Set([...LAM_CHOICES, ...A.lams])].sort((a, b) => a - b).map(l => h('span', { class: 'chip' + (A.lams.includes(l) ? ' on' : ''), onclick: () => { A.lams = toggle(A.lams, l); renderCenter(app); } }, l))),
        h('input', { type: 'number', min: LAM_MIN, max: LAM_MAX, placeholder: '직접 입력', style: 'width:110px;margin-top:4px', onchange: e => { const v = Math.round(+e.target.value); if (v >= LAM_MIN && v <= LAM_MAX && !A.lams.includes(v)) { A.lams = [...A.lams, v]; renderCenter(app); } } })),
      h('div', {}, h('div', { class: 'small', style: 'font-weight:600;margin-bottom:4px' }, '모드 (조리개)'),
        ...I.modes.map(m => h('label', { class: 'small', style: 'display:flex;gap:6px;align-items:center' },
          h('input', { type: 'checkbox', checked: A.modes.includes(m.id), onchange: () => { A.modes = toggle(A.modes, m.id); renderCenter(app); } }), m.name, h('span', { class: 'muted' }, modeKind(m))))),
      h('div', {}, h('div', { class: 'small', style: 'font-weight:600;margin-bottom:4px' }, '초점 (nm)'),
        h('input', { type: 'text', value: A.focus, placeholder: '0 또는 0, 500, 1000', onchange: e => { A.focus = e.target.value; renderCenter(app); } }),
        h('div', { class: 'small muted', style: 'margin-top:2px' }, '표면에서 아래로 (공기 기준). 쉼표로 여러 개.'),
        h('button', { class: 'ghost small', style: 'margin-top:4px', disabled: !app.res.defectgeo && !app.res.defectSet, onclick: () => {
          const r = app.res.defectSet?.runs[0]?.r || app.res.defectgeo; const zr = r?.info?.z_range;
          if (zr) { A.focus = String(Math.max(0, Math.round((zr[0] + zr[1]) / 2))); renderCenter(app); }
        } }, '결함 깊이로')),
      h('div', { style: 'align-self:end' }, h('button', { class: 'pri', disabled: !nAdd, onclick: add }, `조건 추가 (${nAdd})`))),
    h('div', { style: 'overflow-x:auto;margin-top:10px' }, h('table', { class: 't' },
      h('tr', {}, ...['#', '파장 (nm)', '모드', '종류', '조명 편광', '검출 편광', '초점 (nm)', ''].map(t => h('th', {}, t))),
      ...conds.map((c, i) => {
        const m = modeOf(I, c.mode);
        return h('tr', {},
          h('td', {}, i + 1), h('td', {}, c.lam), h('td', {}, m.name), h('td', {}, modeKind(m)),
          h('td', {}, POLS.find(p => p[0] === m.pol)?.[1] || m.pol), h('td', {}, ANALYZERS.find(p => p[0] === (m.analyzer || 'none'))?.[1]),
          h('td', {}, h('input', { type: 'number', step: 50, value: c.focus, style: 'width:80px', onchange: e => { c.focus = +e.target.value || 0; ch(); } })),
          h('td', {}, h('button', { class: 'ghost small', title: '이 조건 삭제', onclick: () => { I.conds = I.conds.filter(x => x.id !== c.id); ch(); } }, '삭제')));
      }),
      !conds.length ? h('tr', {}, h('td', { colspan: 8, class: 'muted' }, '조건이 없습니다. 위에서 파장·모드·초점을 고르고 "조건 추가"를 누르세요.')) : null)),
    conds.length ? h('div', { style: 'display:flex;gap:8px;margin-top:6px' },
      h('button', { class: 'ghost small', onclick: () => { if (confirm('조건을 모두 지울까요?')) { I.conds = []; ch(); } } }, '모두 지우기'),
      h('span', { class: 'small muted' }, '조명 편광·검출 편광은 모드의 설정입니다 (아래 모드 편집).')) : null);
}

function modePanel(app, m, ch) {
  const I = app.P.insp;
  const pts = illumSamples(m.ill, Math.max(1, +I.illPts || 7));
  const kind = modeKind(m);
  const nDet = detPoints(m.col, Math.max(0.05, +m.col.na), Math.max(2, +I.pupil || 5)).length;
  const fig = (svg, title, note) => h('div', { style: 'display:flex;flex-direction:column;align-items:center;gap:2px' }, h('div', { class: 'small', style: 'font-weight:600' }, title), svg, h('div', { class: 'small muted', style: 'text-align:center;max-width:160px' }, note));
  return h('div', { style: 'display:grid;grid-template-columns:minmax(0,1fr) 330px;gap:12px;align-items:start' },
    h('div', { class: 'panel' },
      h('div', { class: 'panel-h' }, h('h2', {}, `Pupil — ${m.name}`), h('span', { class: 'sp' }),
        h('span', { class: 'chip on' }, kind === 'BF' ? 'Bright Field Mode (BF)' : kind === 'DF' ? 'Dark Field Mode (DF)' : kind === 'BF+DF' ? 'Bright + Dark Field 혼합' : kind)),
      h('div', { style: 'display:flex;gap:14px;flex-wrap:wrap;justify-content:center' },
        fig(pupilSvg(m, 150, { show: 'ill', points: pts }), '조명 조리개', `빛이 들어오는 방향 · 점 = 계산 방향 ${pts.length}개`),
        fig(pupilSvg(m, 150, { show: 'col' }), '검출 조리개', `대물렌즈가 받는 방향 · 검출 점 약 ${nDet}개`),
        fig(pupilSvg(m, 150, { show: 'both', points: pts }), '겹쳐 보기', '주황 고리 = 조명의 정반사: 파랑 안이면 BF, 밖이면 DF')),
      h('div', { class: 'small muted', style: 'margin-top:8px' }, '좌표 = 방향 sin θ (바깥 점선 원 = NA 1, 수평), 가로 X · 세로 Y (3D 그림의 축). 조명 점은 빛이 오는 쪽이고, 그 정반사는 반대쪽(원점 대칭)으로 나갑니다.')),
    h('div', { class: 'panel' }, modeEditor(app, m, ch)));
}

function modeEditor(app, m, ch) {
  const I = app.P.insp, ill = m.ill, col = m.col;
  const deg = v => Math.asin(Math.min(1, v)) * 180 / Math.PI, toNa = d => Math.sin(d * Math.PI / 180);
  const numF = (obj, k, label, opts = {}) => h('div', { class: 'field' }, h('label', { title: opts.title }, label), h('input', { type: 'number', step: opts.step ?? 'any', min: opts.min, max: opts.max,
    value: opts.get ? +opts.get(obj[k] ?? 0).toFixed(3) : obj[k] ?? '', onchange: e => { let v = +e.target.value; if (opts.set) v = opts.set(v); obj[k] = v; ch(); } }));
  const sel = (val, options, on) => h('select', { onchange: e => on(e.target.value) }, ...options.map(([v, l]) => h('option', { value: v, selected: String(val) === String(v) }, l)));
  return h('div', {},
    h('h2', {}, '모드 설정'),
    h('div', { class: 'field' }, h('label', {}, '이름'), h('input', { type: 'text', value: m.name, onchange: e => { m.name = e.target.value; ch(); } })),
    h('h3', {}, '조명'),
    h('div', { class: 'field' }, h('label', {}, '조명 조리개 모양'), sel(ill.type, [['disk', '원형 (σ)'], ['ring', '링 (환형)'], ['custom', '사용자 정의 (도형 조합)'], ['oblique', '경사 단일 방향 (레이저)']], v => {
      ill.type = v; ill.naIn ??= 0.6; ill.naOut ??= 0.8; ill.na ??= 0.94; ill.azimuth ??= 0;
      if (v === 'custom' && !ill.shapes?.length) ill.shapes = ILL_PRESETS[0][1]();
      ch();
    })),
    ill.type === 'oblique' ? h('div', { class: 'pair' }, numF(ill, 'na', '입사각 (°, 수직 = 0)', { get: deg, set: toNa, min: 0, max: 89 }), numF(ill, 'azimuth', '빛이 오는 방위 (°, +X = 0)'))
      : ill.type === 'custom' ? shapeEditor(ill, 'shapes', ILL_PRESETS, ch, '조명 도형', '프리셋을 누르면 도형 목록이 바뀝니다. 여는 도형이 하나도 없으면 조명이 없습니다.')
        : h('div', {},
          h('div', { class: 'pair' }, ill.type === 'ring' ? numF(ill, 'naIn', '안쪽 NA', { min: 0, max: 1, step: 0.01 }) : h('div'), numF(ill, 'naOut', '바깥 NA', { min: 0.01, max: 0.99, step: 0.01 })),
          h('div', { class: 'field' }, h('label', {}, '방향 제한 (폴)'), sel(ill.poles || 0, [[0, '없음 (전 방향)'], [1, '1방향'], [2, '다이폴'], [4, '쿼드폴']], v => { ill.poles = +v; ill.spread ??= 30; ill.azimuth ??= 0; ch(); })),
          ill.poles ? h('div', { class: 'pair' }, numF(ill, 'azimuth', '방위각 (°, +X = 0)'), numF(ill, 'spread', '폭 (°)', { min: 1, max: 180 })) : null),
    h('div', { class: 'pair' }, h('div', { class: 'field' }, h('label', {}, '조명 편광'), sel(m.pol, POLS, v => { m.pol = v; ch(); })),
      h('div', { class: 'field' }, h('label', { title: '검출 쪽 편광자: 영상에 X 또는 Y 성분만 남김' }, '검출 편광 (analyzer)'), sel(m.analyzer || 'none', ANALYZERS, v => { m.analyzer = v; ch(); }))),
    h('h3', {}, '검출 (대물렌즈)'),
    h('div', { class: 'pair' }, numF(col, 'na', '검출 NA', { min: 0.05, max: 0.99, step: 0.01 }), numF(col, 'naIn', '중앙 차폐 NA', { min: 0, max: 0.95, step: 0.01, title: '이 NA 안쪽을 막음. 조명 정반사가 이 안에 오면 막혀서 DF가 됨' })),
    shapeEditor(col, 'shapes', COL_PRESETS, ch, '검출 추가 도형 (차단 띠 · 일부만 열기)', '검출 NA 원 안에서 추가로 막거나(막기) 일부만 엽니다(열기). 프리셋은 목록에 더해집니다.', true),
    h('div', { class: 'chips', style: 'margin:10px 0' },
      h('button', { disabled: I.modes.length < 2, onclick: () => { if (I.conds.some(c => c.mode === m.id) && !confirm('이 모드를 쓰는 분석 조건도 함께 지워집니다. 계속할까요?')) return;
        I.conds = I.conds.filter(c => c.mode !== m.id); I.modes.splice(I.modes.indexOf(m), 1); I.mode = I.modes[0].id; ch(); } }, '이 모드 삭제'),
      h('button', { onclick: () => { if (!confirm('검사 모드를 기본 4개로 되돌릴까요? (없는 모드를 쓰는 조건은 지워집니다)')) return; I.modes = structuredClone(MODE_PRESETS); I.mode = I.modes[0].id; ch(); } }, '기본 모드로 초기화')));
}

function detPanel(app) {
  const d = app.P.insp.det, ch = () => app.changed('calc');
  const num = (k, label, title, step = 'any') => h('div', { class: 'field' }, h('label', { title }, label),
    h('input', { type: 'number', step, value: d[k], onchange: e => { d[k] = +e.target.value; ch(); } }));
  return h('div', { class: 'panel' },
    h('div', { class: 'panel-h' }, h('h2', {}, '검출기 · 노이즈 (모든 조건 공통)'), h('span', { class: 'sp' }),
      h('button', { class: 'ghost small', onclick: () => { app.P.insp.det = structuredClone(DEFAULT_INSP.det); ch(); } }, '기본값')),
    h('div', { style: 'display:grid;grid-template-columns:repeat(auto-fill,minmax(170px,1fr));gap:8px' },
      num('pixel', '센서 픽셀 (웨이퍼 기준 nm)', '영상을 이 크기의 픽셀로 묶어 신호·노이즈를 셈', 5),
      num('source', '광원 한도 (광자/픽셀, 반사율 100%)', '가장 긴 노출에서 100% 반사 픽셀이 받는 광자 수. 어두운 DF는 이 값이 노출을 정함'),
      num('fullWell', '센서 포화 (full well, e⁻)', '노출은 가장 밝은 픽셀이 이 값의 80%가 될 때까지 (밝은 BF는 포화가 노출을 정함)'),
      num('read', '읽기 노이즈 (e⁻)', '픽셀마다 읽을 때 생기는 노이즈'),
      num('wafer', '웨이퍼 노이즈 (배경 대비)', '공정 편차(CD, 두께, 거칠기)로 다이마다 배경이 다른 정도. 0.01 = 1%. 광학 해상도만큼 상관됨', 0.001),
      num('haze', '배경 산란 (헤이즈, 입사 대비)', '패턴 거칠기·편차가 검출기로 보내는 빛. 패턴 웨이퍼 1e-5–1e-3, 맨 실리콘 1e-7 이하. DF SNR을 크게 좌우'),
      num('threshold', '검출 기준 SNR', 'Rose 기준 5', 0.5)),
    h('div', { class: 'small muted', style: 'margin-top:6px' }, 'SNR = 차분 영상(결함 − 참조)의 최대 신호 ÷ 그 픽셀의 노이즈 (광자 샷 + 읽기 + 웨이퍼). optics-inspect-sim과 같은 모델 (Barnes et al. 2013, Rose 기준). 이 값들만 바꾸면 RCWA를 다시 풀지 않습니다.'));
}

/* ---------------- results ---------------- */
const baseName = app => `${safeName(app.P.name)}_${safeName(activeCase(app.P).name)}`;
const pctS = v => (v == null ? '–' : (v >= 0 ? '+' : '') + (100 * v).toFixed(Math.abs(v) < 0.01 ? 3 : 2) + '%');
const sci = v => (v == null ? '–' : Math.abs(v) >= 0.01 && Math.abs(v) < 1e4 ? (+v.toPrecision(3)).toString() : v.toExponential(2));
const MCOL = i => SERIES[i % SERIES.length];
const signalText = N => (N.Iref_mean > 1e-9 ? pctS(N.contrast) : `${sci(N.Idef_max)} (배경 0)`);
const snrColor = (snr, th) => (snr >= th ? 'var(--good-soft)' : snr >= th / 2 ? 'var(--warn-soft)' : 'var(--bad-soft)');
const verdict = s => (s.detected ? h('b', { style: 'color:var(--good-ink)' }, '검출') : h('span', { style: 'color:var(--bad-ink)' }, '미검출'));
const mainNoise = s => { const [k] = Object.entries(s.share).sort((a, b) => b[1] - a[1])[0]; return `${NOISE.find(n => n[0] === k)[1]} ${(100 * s.share[k]).toFixed(0)}%`; };

// Smallest swept size at which SNR reaches the threshold (linear interpolation between neighbours).
function detectionLimit(S, cid) {
  const pts = S.sizes.map(v => [v, condResult(S, cid, v)?.m.snr]).filter(([, s]) => s).map(([v, s]) => [v, s.snr, s.threshold]).sort((a, b) => a[0] - b[0]);
  if (!pts.length) return null;
  const th = pts[0][2];
  if (pts[0][1] >= th) return { v: pts[0][0], below: true };
  for (let i = 1; i < pts.length; i++) if (pts[i][1] >= th) {
    const [v0, s0] = pts[i - 1], [v1, s1] = pts[i];
    return { v: v0 + (th - s0) / (s1 - s0) * (v1 - v0) };
  }
  return { none: true };
}

function sumView(app, S) {
  const I = app.P.insp, multi = S.sizes.length > 1;
  const size = S.sizes.includes(app.ui.isize) ? app.ui.isize : S.sizes[0];
  const r0 = S.runs.find(x => x.size === size)?.r || S.runs[0].r, info = r0.info;
  const rows = S.conds.map(c => {
    const R = condResult(S, c.id, size);
    if (!R) return h('tr', {}, h('td', {}, condLabel(I, c)), h('td', { colspan: 11, class: 'muted' }, '계산 안 됨'));
    const L = R.m.light, f2 = v => (v == null ? '–' : v >= 10 ? v.toFixed(0) : v.toFixed(2));
    const B = R.m.focusSweep?.best;
    const s = R.m.snr, th = s.threshold;
    return h('tr', { style: `cursor:pointer;${c.id === app.ui.icond ? 'outline:2px solid var(--accent);outline-offset:-2px' : ''}`, onclick: () => { app.ui.icond = c.id; app.ui.itab = 'img'; renderCenter(app); } },
      h('td', {}, `${c.lam} nm`), h('td', {}, modeOf(I, c.mode)?.name || c.mode), h('td', { class: 'num' }, c.focus),
      h('td', { class: 'num' }, signalText(R.m.num)),
      h('td', { class: 'num', style: `background:${snrColor(s.snr, th)};font-weight:600` }, s.snr.toFixed(1)), h('td', {}, verdict(s)),
      h('td', { class: 'small' }, s.limit === 'saturation' ? '센서 포화' : '광원 한도'), h('td', { class: 'small' }, mainNoise(s)),
      h('td', { class: 'num' }, B ? `${B.z.toFixed(0)}` : '–'),
      h('td', { class: 'num', style: B ? `background:${snrColor(B.snr, th)}` : '' }, B ? B.snr.toFixed(1) : '–'),
      h('td', { class: 'num' }, f2(L?.reach)), h('td', { class: 'num' }, f2(L?.ret)),
      ...(multi ? [...S.sizes.map(v => { const x = condResult(S, c.id, v)?.m.snr; return h('td', { class: 'num', style: x ? `background:${snrColor(x.snr, x.threshold)}` : '' }, x ? x.snr.toFixed(1) : '–'); }),
        h('td', { class: 'num' }, (() => { const L = detectionLimit(S, c.id); return !L ? '–' : L.none ? '최대값에서도 미검출' : L.below ? `≤ ${L.v}` : `≈ ${(+L.v.toPrecision(3))}`; })())] : []));
  });
  const best = S.conds.map(c => [c, condResult(S, c.id, size)?.m.snr]).filter(([, s]) => s).sort((a, b) => b[1].snr - a[1].snr)[0];
  return h('div', { style: 'display:flex;flex-direction:column;gap:12px' },
    h('div', { class: 'panel' },
      h('div', { class: 'panel-h' }, h('h2', {}, `${info.name}${multi ? ` · ${sizeLabel(S, size)}` : ''}: 조건별 SNR · 검출`), h('span', { class: 'sp' }),
        multi ? h('div', { class: 'seg' }, ...S.sizes.map(v => h('button', { class: v === size ? 'on' : '', onclick: () => { app.ui.isize = v; renderCenter(app); } }, String(v)))) : null),
      best ? h('div', { style: 'font-size:13px;margin-bottom:6px' }, '가장 좋은 조건: ', h('b', {}, condLabel(I, best[0])), ` — SNR ${best[1].snr.toFixed(1)} (${best[1].detected ? '검출' : `기준 ${best[1].threshold} 미만, 미검출`}).`) : null,
      h('div', { style: 'overflow-x:auto' }, h('table', { class: 't' },
        h('tr', {}, ...['파장', '모드', '초점', '신호 (대비/세기)', 'SNR', '판정', '노출 한계', '주 노이즈'].map(t => h('th', {}, t)),
          h('th', { title: '초점 스윕에서 SNR이 가장 큰 초점 (표면 아래 nm, 공기 기준)' }, '최적 초점'), h('th', { title: '최적 초점에서의 SNR' }, 'SNR @최적'),
          h('th', { title: '조명이 결함 자리에 만드는 빛의 세기 (입사광 = 1)' }, '① 도달'), h('th', { title: '결함에서 산란된 빛이 검출 조리개로 돌아오는 정도 (상반 정리)' }, '② 귀환'),
          ...(multi ? [...S.sizes.map(v => h('th', { class: 'num' }, `SNR @ ${v}`)), h('th', {}, `검출 한계 (${S.sweep.param})`)] : [])),
        ...rows)),
      h('div', { class: 'small muted', style: 'margin-top:6px' }, `줄을 누르면 그 조건의 영상. SNR 색: 초록 ≥ ${I.det.threshold} (검출), 노랑 ≥ ${I.det.threshold / 2}, 빨강 그 아래. 신호는 배경이 있으면 대비 |ΔI|/배경, 없으면(Dark Field) 결함 세기. ① 도달 = 결함 자리에 닿는 빛(입사 = 1), ② 귀환 = 산란광이 렌즈로 돌아오는 정도 — 신호 ≈ ① × ② × 재료 대비 ("조건 탐색" 탭 설명 참고).`)),
    checkCard(app, S),
    focusPanel(app, S, size),
    snrMap(app, S, size),
    infoPanel(r0));
}

/* ---------------- judgment: method before the run, reliability after it ---------------- */
const fmt = v => (v >= 100 ? v.toFixed(0) : v >= 10 ? v.toFixed(1) : v.toFixed(2));
function judgeArgs(app) {
  const I = app.P.insp, conds = condsOf(I), items = activeCase(app.P).items.filter(d => d.on !== false);
  if (!app.cell || !conds.length || !items.length) return null;
  const naMax = Math.max(0.05, ...conds.map(c => +modeOf(I, c.mode).col.na || 0));
  const dkey = hashOf([buildKey(app.P), cellKey(app.P), app.P.insp.slice]);
  const D = app.ui.drawn?.key === dkey ? app.ui.drawn.D : null;
  const args = { lams: lamsOf(I), naMax, hole: items.every(d => inHole(d, app.P)), wide: items.every(WIDE), D, area: true };
  return { args, dkey, key: hashOf([dkey, args.lams, naMax, args.hole, args.wide, !!D, app.server?.ramGB]) };
}
// The method judgment, kept per structure and conditions (the automatic field reads it).
function judgeCached(app) {
  const a = app.P?.insp && app.ui && judgeArgs(app);
  if (!a?.args.D) return null;                    // without the defect's slices the area rule cannot be judged
  if (app.ui.judge?.key !== a.key) app.ui.judge = { key: a.key, d: decideMethod(app, a.args) };
  return app.ui.judge.d;
}
function judgeOf(app) {
  const a = judgeArgs(app); if (!a) return null;
  if (!a.args.D && !app.busy && app.ui.judgeAsk !== a.dkey) {      // the defect's numbers need its slices: made once per structure
    app.ui.judgeAsk = a.dkey;
    drawnFor(app).then(() => { renderLeft(app); }).catch(() => {});
  }
  if (app.ui.judge?.key !== a.key) app.ui.judge = { key: a.key, d: decideMethod(app, a.args) };
  return app.ui.judge.d;
}
// Area field: the region (blank = automatic) and what it costs.
function areaUI(app) {
  if (fieldOf(app) !== 'area') return null;
  const I = app.P.insp, L = userRegion(app), auto = app.ui.drawn?.D ? regionSize(app) : null;
  const set = (i, v) => { const r = (I.areaL || ['', '']).slice(); r[i] = v === '' ? '' : Math.max(0, +v); I.areaL = r; app.changed('calc'); };
  const lam = Math.min(...lamsOf(I)), naMax = Math.max(0.05, ...condsOf(I).map(c => +modeOf(I, c.mode).col.na || 0));
  return h('div', { style: 'margin:6px 0 8px;padding:8px;border:1px solid var(--line);border-radius:8px' },
    h('div', { style: 'font-weight:600;margin-bottom:4px', title: '영역 안의 모든 셀이 그린 결함 셀과 같다고 봅니다 (가운데가 셀 주기를 유지하는 넓은 결함)' }, '면적 반사율 영역'),
    h('div', { class: 'pair' }, ...[0, 1].map(i => h('div', { class: 'field' }, h('label', {}, `${'XY'[i]} 크기 (nm, 비우면 자동)`),
      h('input', { type: 'number', step: 50, value: I.areaL?.[i] ?? '', onchange: e => set(i, e.target.value) })))),
    h('div', { class: 'small muted' }, `${L ? `영역 ${L[0]} × ${L[1]} nm` : `자동: 그린 결함이 바꾼 셀들 (약 ${auto ? auto.toFixed(0) : '…'} nm)`}. 조명 방향마다 RCWA 2번 (정상·결함 셀), 검출 방향 풀이는 없습니다. ` +
      `영상이 영역을 담도록 검출 샘플을 ${areaPupil(app, lam, naMax) || '–'}로 올립니다. 가장자리 산란은 근사라 Dark Field 값은 거칩니다.`));
}
// Before the run: the numbers, the method they point to with its reason, and what differs from the current choice.
function methodPanel(app) {
  const d = judgeOf(app); if (!d) return null;
  const I = app.P.insp, n = d.nums, f = fieldOf(app), sc = superOf(app), N = +(I.nharm || app.P.calc.nharm);
  const rows = [['info', h('span', {}, '판정: ', h('b', {}, METHOD_NAME[d.method] + (d.method === 'periodic' && d.sc[0] * d.sc[1] > 1 ? ` (슈퍼셀 ${d.sc.join(' × ')})` : '')), ' — ', d.why)]];
  if (['local', 'periodic', 'area'].includes(d.method) && f !== d.method && f !== 'born')
    rows.push(['warn', `지금 고른 방법은 ${METHOD_NAME[f]}입니다.`, h('button', { class: 'ghost small', style: 'padding:0 6px', onclick: () => { I.field = 'auto'; app.changed('calc'); } }, '판정대로')]);
  if (d.method === 'periodic' && f === 'periodic' && (sc[0] < d.sc[0] || sc[1] < d.sc[1]))
    rows.push(['warn', `결함이 셀보다 커서 슈퍼셀 ${d.sc.join(' × ')}칸이 필요합니다 (지금 ${sc.join(' × ')}).`, h('button', { class: 'ghost small', style: 'padding:0 6px', onclick: () => { I.sc = d.sc.slice(); app.changed('calc'); } }, '적용')]);
  if (d.method === 'out') rows.push(['bad', '이 조건은 결과를 믿기 어렵습니다 — 파장을 늘리거나 구조를 단순화하세요.']);
  rows.push([N >= n.cn.fd ? 'ok' : 'warn', `차수 ${N} (결함 신호에 약 ${n.cn.fd}개 필요, λ ${n.lmin} nm) · 계산 하나에 ${(g => (g < 0.1 ? '0.1 GB 미만' : `약 ${fmt(g)} GB`))(taskGB(N, n.cn.nd, n.cn.nl))}`]);
  const dn = n.dn;
  rows.push(['info', `주기/λ ${fmt(n.cn.per / n.lmin)} · 분해능 λ/NA ${fmt(n.res)} nm` + (dn ? ` · 결함 폭 ${fmt(dn.s)} nm, 깊이 ${fmt(dn.depth)} nm, 등가 지름 ${fmt(dn.seq)} nm · |Δε| ${dn.de.toFixed(1)}${dn.pair ? ` (${dn.pair.join(' ↔ ')})` : ''}` : ' · 결함 수치 읽는 중…')]);
  for (const w of d.warn) rows.push(['warn', w]);
  return h('div', { style: 'margin:6px 0 8px' }, card('방법 판정', rows));
}

// The condition the checks use: the best SNR of the first defect size.
function bestOf(S) {
  const size = S.sizes[0];
  return S.conds.map(c => condResult(S, c.id, size)).filter(Boolean).sort((a, b) => b.m.snr.snr - a.m.snr.snr)[0] || null;
}
// Checks after a run, at the best condition: fewer orders (truncation), the other field method, and for the
// periodic field one more supercell cell along the shorter period (the neighbouring copies). Their spread gives the
// grade A-D.
function checkPlan(app, S) {
  const B = bestOf(S); if (!B) return null;
  const I = app.P.insp, lam = +B.c.lam, lc = condsOf(I).filter(x => +x.lam === lam);
  const base = settingsOf(app, lam, lc), N = base.nharm, f = fieldOf(app), out = [];
  const n2 = N > 40 ? Math.max(25, Math.round(N * 0.6)) : Math.round(N * 1.7);
  out.push({ key: 'orders', label: `차수 ${N} → ${n2}`, s: { ...base, nharm: n2 }, cost: (n2 / N) ** 3 });
  if (f === 'area') out.push({ key: 'pupil', label: '검출 샘플 1.5배 (영상 범위)', s: { ...base, optics: opticsOf(I, lc, app, 1.5) }, cost: 1 });
  if (f === 'local' || f === 'periodic') {
    const o = f === 'local' ? 'periodic' : 'local';
    out.push({ key: 'method', label: `다른 방법: ${METHOD_NAME[o]}`, s: { ...base, defect: { kind: 'drawn', field: o } }, cost: o === 'periodic' ? 1.5 : 0.7 });
  }
  if (f === 'periodic') {
    const sc = superOf(app), c = app.cell, ax = c.oneD || Math.hypot(...c.a1) <= Math.hypot(...c.a2) ? 0 : 1, s2 = sc.slice();
    s2[ax] = Math.min(8, s2[ax] + 1);
    if (s2[ax] !== sc[ax]) out.push({ key: 'super', label: `슈퍼셀 ${sc.join('×')} → ${s2.join('×')}`, s: { ...base, defect: { kind: 'drawn', field: 'periodic', supercell: s2 } }, cost: 0.5 + 0.5 * (s2[0] * s2[1] / (sc[0] * sc[1])) ** 3 });
  }
  return { B, lam, plan: out, t: S.runs.find(r => r.lam === lam && r.size === S.sizes[0])?.t };
}
async function runChecks(app) {
  const S = app.res.defectSet, P = checkPlan(app, S); if (!P) return;
  app.ui.istop = false;
  const keep = app.res.defect, rows = [];
  const save = () => { app.res.check = { key: S.key, when: S.when, cid: P.B.c.id, lam: P.lam, base: { snr: P.B.m.snr.snr, det: P.B.m.snr.detected, t: P.t }, rows: rows.slice(), done: rows.length === P.plan.length }; };
  try {
    const model = await modelFor(app);
    for (const v of P.plan) {
      if (app.ui.istop) break;
      const t0 = performance.now();
      app.res.defect = null;
      await app.run('defect', v.s, `확인 계산 ${rows.length + 1}/${P.plan.length}: ${v.label} (λ ${P.lam} nm)`, model);
      const r = app.res.defect;
      if (!r || r.lam !== P.lam) break;
      const m = r.modes.find(x => x.cid === P.B.c.id);
      if (!m) break;
      rows.push({ key: v.key, label: v.label, snr: m.snr.snr, det: m.snr.detected, t: (performance.now() - t0) / 1000 });
      save(); renderCenter(app);
    }
  } catch (e) { app.tray.error(e.message); }
  app.res.defect = keep;
  save(); renderLeft(app); renderCenter(app);
}
const mins = t => (t < 90 ? `${Math.max(1, Math.round(t))}초` : `${(t / 60).toFixed(t < 600 ? 1 : 0)}분`);
// After the run: the check results, the grade, and what to do to be surer (with its expected time).
function checkCard(app, S) {
  const P = checkPlan(app, S); if (!P) return null;
  const C = app.res.check?.key === S.key && app.res.check?.when === S.when && app.res.check?.cid === P.B.c.id ? app.res.check : null;
  const est = P.t ? P.plan.reduce((a, v) => a + v.cost * P.t, 0) : null;
  const go = h('button', { class: C ? 'ghost small' : 'pri small', disabled: !!app.busy || !serverOK(app), onclick: () => runChecks(app),
    title: '가장 좋은 조건 하나에서 차수를 바꾸고, 다른 방법으로 풀고, (주기 결함 RCWA면) 슈퍼셀 칸을 하나 늘려 SNR이 얼마나 변하는지 봅니다' },
    `${C ? '다시 ' : ''}확인 계산 (${P.plan.length}회${est ? `, 약 ${mins(est)}` : ''})`);
  const head = `${condLabel(app.P.insp, P.B.c)} — SNR ${P.B.m.snr.snr.toFixed(1)}`;
  if (!C) return card('결과 판정', [['info', `가장 좋은 조건 (${head})에서 계산 방법을 바꿔 결과가 얼마나 흔들리는지 봅니다: ${P.plan.map(v => v.label).join(' · ')}.`, go]]);
  const b = C.base.snr, rel = v => Math.abs(v - b) / Math.max(Math.abs(b), 1e-9);
  const rows = C.rows.map(r => [rel(r.snr) <= 0.1 ? 'ok' : rel(r.snr) <= 0.25 ? 'warn' : 'bad',
    `${r.label}: SNR ${r.snr.toFixed(1)} (${rel(r.snr) < 0.0005 ? '같음' : `${r.snr >= b ? '+' : '−'}${(100 * rel(r.snr)).toFixed(0)} %`}${r.det !== C.base.det ? ', 검출 판정이 바뀜' : ''}) · ${mins(r.t)}`]);
  const G = gradeOf(C.rows.map(r => rel(r.snr)), C.rows.some(r => r.det !== C.base.det));
  const worst = C.rows.slice().sort((a, b2) => rel(b2.snr) - rel(a.snr))[0];
  const N = +(app.P.insp.nharm || app.P.calc.nharm), t = C.base.t;
  let more = null;
  if (worst && rel(worst.snr) > 0.1) {
    if (worst.key === 'orders') more = `차수에 따라 변합니다 — 차수를 ${Math.round(N * 1.5)}로 올려 다시 계산하세요${t ? ` (이 파장 약 ${mins(t * 3.4)})` : ''}.`;
    else if (worst.key === 'method') more = `두 방법이 다릅니다 — ${fieldOf(app) === 'periodic' ? '홀 안 결함이면 주기 결함 RCWA 쪽이 더 정확합니다' : '결함이 강하면 주기 결함 RCWA로 바꿔 보세요 (결함이 홀 밖이면 국소장 보정이 맞음)'}. 결정은 두 값의 범위로 보세요.`;
    else if (worst.key === 'super') { const sc = superOf(app), m = (sc[0] * sc[1] + 1) / (sc[0] * sc[1]); more = `이웃 결함의 영향이 남아 있습니다 — 슈퍼셀 칸을 더 늘리세요${t ? ` (한 칸 더: 약 ${mins(t * (0.5 + 0.5 * m ** 3 * 2))})` : ''}.`; }
  }
  if (!C.done) rows.push(['warn', '확인 계산이 끝나지 않았습니다 (중지 또는 오류).']);
  return h('div', { style: `border-left:4px solid ${gradeColor(G.g)};border-radius:8px` },
    card(`결과 판정: ${G.g} — ${G.text}`, [['info', `기준: ${head} (λ ${C.lam} nm)`], ...rows, more ? ['warn', '더 확실히 하려면: ' + more] : null], h('div', { style: 'margin-top:6px' }, go)));
}

// SNR map: wavelength x mode (best focus of each pair).
function snrMap(app, S, size) {
  const I = app.P.insp;
  const lams = [...new Set(S.conds.map(c => +c.lam))].sort((a, b) => a - b), mids = [...new Set(S.conds.map(c => c.mode))];
  if (lams.length < 2 && mids.length < 2) return null;
  const cell = (lam, mid) => {
    const xs = S.conds.filter(c => +c.lam === lam && c.mode === mid).map(c => condResult(S, c.id, size)?.m.snr).filter(Boolean);
    if (!xs.length) return h('td', { class: 'muted' }, '–');
    const s = xs.sort((a, b) => b.snr - a.snr)[0];
    return h('td', { class: 'num', style: `background:${snrColor(s.snr, s.threshold)};font-weight:600` }, s.snr.toFixed(1));
  };
  return h('div', { class: 'panel' }, h('div', { class: 'panel-h' }, h('h2', {}, 'SNR 지도 (파장 × 모드)'), h('span', { class: 'sp' }), h('span', { class: 'small muted' }, '초점이 여러 개면 가장 좋은 초점')),
    h('div', { style: 'overflow-x:auto' }, h('table', { class: 't' },
      h('tr', {}, h('th', {}, '파장'), ...mids.map(id => h('th', { class: 'num' }, modeOf(I, id)?.name || id))),
      ...lams.map(l => h('tr', {}, h('td', {}, `${l} nm`), ...mids.map(id => cell(l, id)))))));
}

// Size of the Born-type error for one defect, measured against an exact RCWA solve of 2x2-4x4 supercells with one
// defective cell (2026-12-19: holes r 50 nm in a 200 nm square lattice under SiO2, 500 nm; amplitude of the
// scattered orders). It grows with the permittivity change: weak 1-2 %, oxide in a hole (|de| 1.1) local 13 % /
// periodic 8 %, Si plug (|de| 17.5) local 55-58 % / periodic 18-20 %. One geometry: a guide, not a bound.
function bornError(field, de) {
  if (!(de > 0.3) || !['local', 'periodic'].includes(field)) return null;
  const strong = de > 4, e = field === 'local' ? (strong ? '50 % 이상' : '10–15 %') : (strong ? '약 20 %' : '약 8 %');
  return `유전율 변화가 큽니다 (최대 |Δε| ${de.toFixed(1)}): 결함 하나의 산란 진폭 오차가 ${e} 정도일 수 있습니다 ` +
    `(${field === 'local' ? '국소장 보정' : '주기 결함 RCWA'}, 결함 하나를 넣은 슈퍼셀 정밀 계산과 비교한 값 — 한 가지 구조에서 잰 기준이라 참고용). ` +
    (field === 'local' ? '"주기 결함 RCWA"가 더 정확합니다. ' : '') + '신호 세기는 진폭 오차의 약 2배만큼 틀립니다. 파장·조건 사이 비교는 절대값보다 덜 틀립니다.';
}

// Supercell of the periodic-defect field (shown only with that field): cells along a1, a2. 1 x 1 puts the defect in
// every cell; n1 x n2 puts one defect per n1 x n2 cells, so the copies are n1 |a1|, n2 |a2| apart and the value
// tends to the isolated defect's as they grow. The local-field correction and Born use the perfect array: no cell
// size enters them.
function superUI(app) {
  if (fieldOf(app) !== 'periodic') return null;
  const I = app.P.insp, c = app.cell, sc = superOf(app), m = sc[0] * sc[1];
  const L = v => Math.hypot(...v), ax = v => (Math.abs(v[1]) < 1e-9 ? 'x ' : Math.abs(v[0]) < 1e-9 ? 'y ' : '');
  const setN = (i, v) => { const s = superOf(app); s[i] = Math.max(1, Math.min(8, Math.round(+v) || 1)); I.sc = s; app.changed('calc'); };
  const nh = +(I.nharm || app.P.calc.nharm);
  const box = (i, label) => h('div', { class: 'field' }, h('label', {}, label),
    h('input', { type: 'number', min: 1, max: 8, step: 1, value: sc[i], disabled: i === 1 && c?.oneD, onchange: e => setN(i, e.target.value) }));
  return h('div', { style: 'margin:6px 0 8px;padding:8px;border:1px solid var(--line);border-radius:8px' },
    h('div', { style: 'font-weight:600;margin-bottom:4px', title: '주기 결함 RCWA는 계산 셀마다 결함이 하나씩 있다고 봅니다. 셀을 여러 칸으로 늘리면 결함 사이가 멀어져 결함 하나에 가까워집니다.' }, '슈퍼셀 (결함 하나에 가깝게)'),
    h('div', { class: 'pair' },
      box(0, c ? `a1 방향 칸 (${ax(c.a1)}${L(c.a1).toFixed(0)} nm)` : 'a1 방향 칸'),
      box(1, c ? (c.oneD ? 'a2 방향 (1D: 1칸)' : `a2 방향 칸 (${ax(c.a2)}${L(c.a2).toFixed(0)} nm)`) : 'a2 방향 칸')),
    h('div', { class: 'small muted' }, m === 1
      ? '1 × 1: 모든 셀에 같은 결함이 있는 경우입니다. 이웃 결함이 가까운 방향(피치가 작은 쪽)의 칸 수를 2–4로 늘려, 값이 더 변하지 않으면 그것이 결함 하나의 값입니다.'
      : `결함 ${sc[0]} × ${sc[1]} = ${m}칸에 하나 (결함 사이 ${c ? [L(c.a1) * sc[0], c.oneD ? null : L(c.a2) * sc[1]].filter(Boolean).map(v => v.toFixed(0) + ' nm').join(', ') : ''}). ` +
        `결함 장 풀이만 차수 ${nh} × ${m} = ${nh * m}로 풀어 한 번에 약 ${m ** 3}배 시간, ${m ** 2}배 메모리가 듭니다. 칸 수를 늘려 가며 값이 수렴하는지 보세요.`),
    h('div', { class: 'small muted', style: 'margin-top:2px' }, '국소장 보정·순수 Born은 결함 없는 어레이의 빛을 써서 칸 수와 관계없습니다.'));
}
const superCost = (app, n) => {
  const sc = superOf(app), m = sc[0] * sc[1];
  return fieldOf(app) === 'periodic' && m > 1 && n.pill ? `그중 결함 장 ${n.pill}회는 슈퍼셀 ${sc[0]} × ${sc[1]}이라 한 번이 약 ${m ** 3}배 걸립니다. ` : '';
};

function infoPanel(r) {
  const info = r.info, st = info.strength || {};
  const warn = [];
  if (info.field === 'born') warn.push('순수 Born 근사입니다 (국소장 보정 없음) — 비교용.');
  const sc = info.supercell || [1, 1], many = sc[0] * sc[1] > 1;
  if (info.field === 'periodic') warn.push(many
    ? `결함 안의 장은 슈퍼셀 ${sc[0]} × ${sc[1]}칸마다 결함 하나인 구조의 정확한 장입니다. 칸 수를 늘려도 값이 거의 같으면 결함 하나의 값으로 볼 수 있습니다.`
    : '결함 안의 장은 "모든 셀에 같은 결함"인 구조의 정확한 장입니다. 결함이 하나뿐이면 이웃 결함의 영향만큼 달라집니다(아래 오차). 왼쪽 "슈퍼셀" 칸 수를 늘려 확인할 수 있습니다.');
  const bornErr = many ? null : bornError(info.field, st.de_max);
  if (bornErr) warn.push(bornErr);
  return h('div', { class: 'panel' }, h('h3', {}, '계산 정보'),
    h('table', { class: 'kvt small' },
      h('tr', {}, h('td', {}, '결함 안의 장'), h('td', {}, { local: '국소장 보정 (같은 크기 회전타원체의 탈분극)', periodic: '주기 결함 RCWA (자기 일관)', area: '면적 반사율 (영역 안 모든 셀이 결함 셀)', born: '순수 Born' }[info.field] || info.field)),
      info.region ? h('tr', {}, h('td', {}, '결함 영역'), h('td', {}, `${info.region.L[0].toFixed(0)} × ${info.region.L[1].toFixed(0)} nm${info.region.auto ? ' (자동: 바뀐 셀들)' : ''}`)) : null,
      h('tr', {}, h('td', {}, '결함 깊이'), h('td', {}, `${info.z_range[0].toFixed(0)} – ${info.z_range[1].toFixed(0)} nm (표면 아래 +)`)),
      info.req ? h('tr', {}, h('td', {}, '결함 크기 (등가 반지름)'), h('td', {}, `${info.req.toFixed(1)} nm`)) : null,
      h('tr', {}, h('td', {}, '복셀'), h('td', {}, `${info.nvox.toLocaleString()}개 (가로 ${info.voxel_nm.toFixed(1)} nm, 깊이 ≤ ${info.dz_nm.toFixed(1)} nm)`)),
      h('tr', {}, h('td', {}, '최대 |Δε|'), h('td', {}, sci(st.de_max))),
      h('tr', {}, h('td', {}, 'RCWA 풀이 (이 파장)'), h('td', {}, `조명 ${r.solves.ill} + 검출 ${r.solves.det}회 · 차수 ${r.solves.nharm}${r.solves.reused ? ' · 이전 풀이 재사용' : ''}`)),
      h('tr', {}, h('td', {}, '영상 주기 (겹침 없는 범위)'), h('td', {}, `${(r.fov / 1000).toFixed(2)} µm`))),
    ...[...warn, ...(info.notes || [])].map(t => h('div', { class: 'note', style: 'margin-top:6px' }, t)));
}

function imgView(app, S) {
  if (!S.conds.some(c => c.id === app.ui.icond)) app.ui.icond = S.conds[0].id;
  if (!S.sizes.includes(app.ui.isize)) app.ui.isize = S.sizes[0];
  const R = condResult(S, app.ui.icond, app.ui.isize);
  if (!R) return h('div', {}, pickers(app, S), h('div', { class: 'note' }, '이 조건은 계산되지 않았습니다.'));
  const M = R.m, n = M.npx, w = M.win, s = M.snr;
  const Iref = f32(M.Iref), Idef = f32(M.Idef), dI = f32(M.dI);
  // display: size, colour range, peak marker. Intensity ranges: 'abs' 0 to the maximum (the brightness is the real
  // level: a Bright Field background is grey-white, a Dark Field one black), 'stretch' minimum to maximum (small
  // changes visible, but a uniform background lands at an arbitrary grey), 'p99' 1-99 % (falls back to min-max when
  // the background is uniform and the percentiles coincide), 'manual'
  const V = app.ui.imgOpt ??= { size: 240, scale: 'abs', lo: '', hi: '', dmax: '', marker: true };
  if (V.scale === 'auto') V.scale = 'abs';
  const pct = (arrs, q) => { const a = []; for (const x of arrs) for (const y of x) a.push(y); a.sort((p, r) => p - r); return a[Math.min(a.length - 1, Math.max(0, Math.floor(q * (a.length - 1))))]; };
  let lo = Infinity, hi = -Infinity, dm = 0;
  for (let k = 0; k < Iref.length; k++) { lo = Math.min(lo, Iref[k], Idef[k]); hi = Math.max(hi, Iref[k], Idef[k]); dm = Math.max(dm, Math.abs(dI[k])); }
  const span = hi - lo;
  if (V.scale === 'abs') lo = 0;
  if (V.scale === 'p99') {
    const pl = pct([Iref, Idef], 0.01), ph = pct([Iref, Idef], 0.99);
    if (ph - pl > 0.05 * span) { lo = pl; hi = ph; }
    const pd = pct([dI.map(Math.abs)], 0.99); if (pd > 0.05 * dm) dm = pd;
  }
  if (V.scale === 'manual') { if (!blank(V.lo)) lo = +V.lo; if (!blank(V.hi)) hi = +V.hi; if (!blank(V.dmax)) dm = Math.abs(+V.dmax); }
  if (!(hi > lo)) hi = lo + Math.max(1e-12, Math.abs(lo) * 1e-3);
  const ext = { x0: -w, x1: w, y0: -w, y1: w };
  const v = (app.ui.iview ??= {})[M.cid] ??= {};
  const pk = M.num.peak_xy;
  const sz = +V.size || 240;
  const mk = (data, nn, cmap, range, label, unit = '') => {
    const cv = mapView({ data, nx: nn, ny: nn, ext, cmap, range, cssW: sz, cssH: sz, view: v, xlabel: 'x (nm)', ylabel: 'y (nm)', marker: V.marker ? { x: pk[0], y: pk[1] } : null,
      hover: (ii, jj, k, x, y, d) => `x ${x.toFixed(0)} · y ${y.toFixed(0)} nm<br>${label} = ${fmtTick(d[k])}${unit}` });
    return h('div', {}, h('div', { class: 'small', style: 'margin-bottom:2px;display:flex;gap:6px;align-items:center' }, label,
      h('button', { class: 'ghost small', onclick: () => savePNG(cv, `${baseName(app)}_${R.c.lam}nm_${safeName(M.name)}_${label.replace(/[^\w가-힣]+/g, '')}.png`) }, 'PNG')), cv, colorbar(cmap, range[0], range[1]));
  };
  const Nd = f32(s.noisy);
  let sm = 0; for (const x of Nd) sm = Math.max(sm, Math.abs(x));
  if (V.scale === 'p99') sm = pct([Nd.map(Math.abs)], 0.99);
  const re = () => renderCenter(app);
  const controls = h('div', { class: 'panel', style: 'display:flex;gap:14px;align-items:center;flex-wrap:wrap;padding:8px 12px' },
    h('span', { class: 'small' }, '크기'),
    h('div', { class: 'seg' }, ...[[180, '작게'], [240, '보통'], [340, '크게']].map(([k, l]) => h('button', { class: sz === k ? 'on' : '', onclick: () => { V.size = k; re(); } }, l))),
    h('span', { class: 'small' }, '색 범위'),
    h('div', { class: 'seg' }, ...[['abs', '절대 (0–최대)', '밝기 = 실제 세기. Bright Field 배경은 밝게, Dark Field 배경(0)은 검게'], ['stretch', '최소–최대', '작은 변화가 잘 보이게 늘림 (균일한 배경은 회색 아무 값으로 보임)'],
      ['p99', '대비 강조 (99%)', '양 끝 1%를 잘라 대비를 키움'], ['manual', '직접', '세기 범위와 차이 범위를 직접 입력']].map(([k, l, t]) => h('button', { class: V.scale === k ? 'on' : '', title: t, onclick: () => { V.scale = k; re(); } }, l))),
    V.scale === 'manual' ? h('div', { style: 'display:flex;gap:6px;align-items:center' },
      h('span', { class: 'small muted' }, '세기'), h('input', { type: 'number', step: 'any', style: 'width:80px', placeholder: fmtTick(lo), value: V.lo, onchange: e => { V.lo = e.target.value; re(); } }),
      h('span', { class: 'small muted' }, '–'), h('input', { type: 'number', step: 'any', style: 'width:80px', placeholder: fmtTick(hi), value: V.hi, onchange: e => { V.hi = e.target.value; re(); } }),
      h('span', { class: 'small muted' }, '차이 ±'), h('input', { type: 'number', step: 'any', style: 'width:80px', placeholder: fmtTick(dm), value: V.dmax, onchange: e => { V.dmax = e.target.value; re(); } })) : null,
    h('label', { class: 'small', style: 'display:flex;gap:6px;align-items:center' }, h('input', { type: 'checkbox', checked: V.marker, onchange: e => { V.marker = e.target.checked; re(); } }), '최대 신호 표시선'));
  const jp = Math.round((pk[1] + w) / (2 * w) * (n - 1));
  const xs = Array.from({ length: n }, (_, k) => -w + 2 * w * k / (n - 1));
  const prof = lineChart([{ name: '결함 없음', color: SERIES[0], xs, ys: xs.map((_, k) => Iref[jp * n + k]) },
    { name: '결함 있음', color: SERIES[1], xs, ys: xs.map((_, k) => Idef[jp * n + k]) }], { height: 160, xlabel: `x (nm), y = ${pk[1].toFixed(0)} nm`, ylabel: '세기', legend: true });
  return h('div', { style: 'display:flex;flex-direction:column;gap:12px' },
    pickers(app, S), controls,
    h('div', { class: 'panel' },
      h('div', { class: 'panel-h' }, h('h2', {}, `${condLabel(app.P.insp, R.c)}${R.run.size != null ? ` · ${sizeLabel(S, R.run.size)}` : ''}`), h('span', { class: 'sp' }),
        h('span', { class: 'small muted', style: 'margin-right:8px' }, M.num.Iref_mean > 1e-9 ? `배경 ${(100 * M.num.Iref_mean).toFixed(2)}% (Bright Field)` : '배경 0 (Dark Field)'),
        h('span', { class: 'chip on', style: `background:${snrColor(s.snr, s.threshold)}` }, `SNR ${s.snr.toFixed(1)} · `, verdict(s))),
      h('div', { style: 'display:flex;gap:14px;flex-wrap:wrap' },
        mk(Iref, n, 'gray', [lo, hi], '결함 없음 (참조)'), mk(Idef, n, 'gray', [lo, hi], '결함 있음'), mk(dI, n, 'div', [-dm || -1, dm || 1], '차이 ΔI'),
        mk(Nd, s.n, 'div', [-sm || -1, sm || 1], `센서 차분 영상 (노이즈 포함, 픽셀 ${s.pixel.toFixed(0)} nm)`, ' e⁻')),
      h('div', { style: 'display:grid;grid-template-columns:minmax(0,1fr) 280px;gap:14px;margin-top:8px' }, prof,
        h('div', { class: 'small' },
          h('table', { class: 'kvt' },
            h('tr', {}, h('td', {}, '광자/픽셀 (100% 기준)'), h('td', {}, `${sci(s.N0)} (${s.limit === 'saturation' ? '센서 포화로 제한' : '광원 한도로 제한'})`)),
            h('tr', {}, h('td', {}, '최대 신호'), h('td', {}, `${sci(s.peak)} e⁻`)),
            h('tr', {}, h('td', {}, '노이즈 (σ)'), h('td', {}, `${sci(s.sigma)} e⁻`)),
            h('tr', {}, h('td', {}, '대비 / 결함 세기'), h('td', {}, signalText(M.num)))),
          h('div', { style: 'margin-top:6px;font-weight:600' }, '노이즈 구성'),
          ...NOISE.map(([k, l], i) => h('div', { style: 'display:grid;grid-template-columns:70px 1fr 40px;gap:6px;align-items:center;margin-top:3px' }, h('span', {}, l),
            h('div', { style: 'height:8px;background:var(--line);border-radius:4px' }, h('div', { style: `height:8px;border-radius:4px;width:${(100 * s.share[k]).toFixed(1)}%;background:${SERIES[i]}` })),
            h('span', { class: 'mono' }, `${(100 * s.share[k]).toFixed(0)}%`)))))),
    h('div', { class: 'small muted' }, '영상은 무수차 대물렌즈(사인 조건, √cosθ)의 상, 웨이퍼 좌표 기준 (검출 조리개 안의 빛). 센서 차분 영상 = (결함 − 참조) 광자 수 + 노이즈 한 번의 예 (광자 샷, 읽기, 웨이퍼 노이즈). 노란 점선 = 신호가 가장 큰 곳.'));
}

// SNR versus focus of every condition (part of the summary).
function focusPanel(app, S, size) {
  const I = app.P.insp;
  const series = [], series2 = [];
  let th = I.det.threshold;
  S.conds.forEach((c, i) => {
    const R = condResult(S, c.id, size); const F = R?.m.focusSweep; if (!F) return;
    th = R.m.snr.threshold;
    series.push({ name: condLabel(I, c), color: MCOL(i), xs: F.z, ys: F.snr });
    series2.push({ name: condLabel(I, c), color: MCOL(i), xs: F.z, ys: F.contrast.map((v, k) => (v != null ? 100 * v : F.Idef_max[k])) });
  });
  if (!series.length) return h('div', { class: 'note' }, '초점 스윕 결과가 없습니다. 왼쪽 "초점 스윕"을 켜고 다시 계산하세요 (RCWA를 다시 풀지 않아 바로 끝납니다).');
  const best = series.map(s => { let k = 0; s.ys.forEach((y, i) => { if (y > s.ys[k]) k = i; }); return h('div', {}, h('span', { class: 'sw', style: `background:${s.color}` }), ` ${s.name}: 가장 좋은 초점 `, h('b', {}, `${s.xs[k].toFixed(0)} nm`), ` (SNR ${s.ys[k].toFixed(1)})`); });
  return h('div', { class: 'panel' }, h('div', { class: 'panel-h' }, h('h2', {}, `초점 스윕 (through focus)${size != null ? ` · ${sizeLabel(S, size)}` : ''}`)),
    lineChart(series, { height: 260, xlabel: '초점 (nm, 표면 아래 +)', ylabel: 'SNR', legend: true, zeroFloor: true, hline: th }),
    h('div', { class: 'small', style: 'margin:6px 0;display:flex;flex-direction:column;gap:2px' }, ...best),
    h('div', { class: 'small', style: 'margin:8px 0 4px' }, '신호 (배경이 있으면 대비 %, 없으면 결함 세기)'),
    lineChart(series2, { height: 200, xlabel: '초점 (nm)', ylabel: '대비 % / 세기', legend: false, zeroFloor: true }),
    h('div', { class: 'small muted', style: 'margin-top:6px' }, `빨간 점선 = 검출 기준 SNR ${th}. 초점은 각 조건의 초점과 별개로 이 범위를 훑습니다 (영상 해상도를 낮춰 계산). 깊은 결함은 막의 굴절 때문에 실제 깊이보다 얕은 곳(대략 깊이/n)에서 가장 선명합니다. 최적 초점으로 영상을 보려면 조건 표에서 그 조건의 초점을 바꾸세요 (다시 풀지 않음).`));
}

function sizeView(app, S) {
  const I = app.P.insp;
  const series = [];
  let th = I.det.threshold;
  S.conds.forEach((c, i) => {
    const pts = S.sizes.map(v => [v, condResult(S, c.id, v)?.m.snr]).filter(([, s]) => s);
    if (!pts.length) return;
    th = pts[0][1].threshold;
    series.push({ name: condLabel(I, c), color: MCOL(i), markers: true, xs: pts.map(p => p[0]), ys: pts.map(p => p[1].snr) });
  });
  const lim = S.conds.map((c, i) => { const L = detectionLimit(S, c.id); return h('div', {}, h('span', { class: 'sw', style: `background:${MCOL(i)}` }), ` ${condLabel(I, c)}: `,
    h('b', {}, !L ? '–' : L.none ? '스윕 범위에서 미검출' : L.below ? `가장 작은 값(${L.v})에서도 검출` : `${S.sweep.param} ≈ ${+L.v.toPrecision(3)}부터 검출`)); });
  return h('div', { class: 'panel' }, h('div', { class: 'panel-h' }, h('h2', {}, `결함 크기 스윕: ${DEFECT_KINDS[S.sweep.kind]?.label || S.sweep.kind} · ${S.sweep.param}`)),
    lineChart(series, { height: 280, xlabel: `${S.sweep.param} (결함 단계 값)`, ylabel: 'SNR', legend: true, zeroFloor: true, hline: th }),
    h('div', { class: 'small', style: 'margin:6px 0;display:flex;flex-direction:column;gap:2px' }, h('b', {}, '검출 한계 (SNR = 기준이 되는 크기, 선형 보간)'), ...lim),
    h('div', { class: 'small muted' }, `빨간 점선 = 검출 기준 SNR ${th}. 원래 값 ${S.sweep.orig}.`));
}

// Result pupil: the defect's scattering over the detection points, with the condition's apertures drawn over it.
function pupilPanel(M, r, modeDef) {
  const S = 240, P = r.pupil;
  const wrap = h('div', { style: `position:relative;width:${S}px;height:${S}px` });
  const dpr = devicePixelRatio || 1;
  const cv = h('canvas', { style: `width:${S}px;height:${S}px;position:absolute;left:0;top:0` }); cv.width = S * dpr; cv.height = S * dpr;
  const g = cv.getContext('2d'); g.scale(dpr, dpr);
  const sc = S / 2.24, X = u => S / 2 + u * sc, Y = v => S / 2 - v * sc;
  g.fillStyle = '#000'; g.fillRect(0, 0, S, S);
  let mx = 0; for (const v of M.pupil) mx = Math.max(mx, v);
  const cell = r.naMax / P.nr * sc;
  M.det.forEach((di, k) => {
    const [u, v] = P.k[di];
    const t = mx > 0 ? (Math.log10(Math.max(M.pupil[k], 1e-30) / mx) + 3) / 3 : 0;
    g.fillStyle = cssColor(cmaps.inferno(t)); g.fillRect(X(u) - cell / 2, Y(v) - cell / 2, cell + 0.5, cell + 0.5);
  });
  for (const [u, v, , inside] of M.orders) { g.strokeStyle = inside ? '#7CFC00' : 'rgba(124,252,0,.35)'; g.lineWidth = 1.2; g.beginPath(); g.arc(X(u), Y(v), 5, 0, 7); g.stroke(); }
  wrap.append(cv);
  if (modeDef) { const ov = pupilSvg(modeDef, S, { show: 'outline', points: M.ill.map(p => [p[0], p[1]]) }); ov.style.cssText = 'position:absolute;left:0;top:0'; wrap.append(ov); }
  return h('div', {}, h('div', { class: 'small', style: 'margin-bottom:4px' }, `${M.name}${M.focus ? ` · 초점 ${M.focus}` : ''}`), wrap);
}
function runOf(app, S) {
  const R = condResult(S, app.ui.icond, S.sizes.includes(app.ui.isize) ? app.ui.isize : S.sizes[0]);
  return R ? R.run : S.runs[0];
}
function pupilView(app, S) {
  const run = runOf(app, S), r = run.r;
  return h('div', { style: 'display:flex;flex-direction:column;gap:12px' }, pickers(app, S),
    h('div', { class: 'panel' }, h('div', { class: 'panel-h' }, h('h2', {}, `Pupil: 결함이 빛을 보내는 방향 (λ ${r.lam} nm)`)),
      h('div', { style: 'display:flex;gap:18px;flex-wrap:wrap' }, ...r.modes.map(M => pupilPanel(M, r, modeOf(app.P.insp, M.id)))),
      colorbar('inferno', 1e-3, 1, '산란 세기 (로그, 최대 대비 3자릿수)'),
      h('div', { class: 'small muted', style: 'margin-top:6px' }, '칸 = 결함이 그 방향으로 보내는 빛 (검출 조리개가 통과시키는 방향만). 파란 선 = 검출 조리개, 주황 선 = 조명 조리개, 주황 고리 = 조명 정반사 방향, 초록 원 = 어레이의 반사 차수 (진함 = 검출 조리개 안 → 배경). 가로 X · 세로 Y (sin θ).')));
}

function depthView(app, S) {
  const run = runOf(app, S), r = run.r;
  const e = r.depth.edges, zc = e.slice(0, -1).map((z, i) => (z + e[i + 1]) / 2);
  if (zc.length < 2) return h('div', { class: 'panel' }, h('div', { class: 'muted' }, '결함이 얇아 깊이 방향으로 나눌 수 없습니다.'));
  const ser = (which, dash) => r.modes.map((m, i) => ({ name: m.name + (m.focus ? ` (초점 ${m.focus})` : ''), color: MCOL(i), dash, xs: zc, ys: r.depth.modes[i][which] }));
  return h('div', { style: 'display:flex;flex-direction:column;gap:12px' }, pickers(app, S),
    h('div', { class: 'panel' }, h('div', { class: 'panel-h' }, h('h2', {}, `깊이별 기여: 결함의 어느 깊이가 신호를 만드나 (λ ${r.lam} nm)`)),
      h('div', { class: 'small', style: 'margin-bottom:4px' }, '그 깊이 조각만'),
      lineChart(ser('alone', false), { height: 220, xlabel: '깊이 (nm, 표면 아래 +)', ylabel: '검출 조리개 안 산란 (nm²)', legend: true, zeroFloor: true }),
      h('div', { class: 'small', style: 'margin:10px 0 4px' }, '맨 위부터 이 깊이까지의 결함'),
      lineChart(ser('cum', true), { height: 220, xlabel: '깊이 (nm, 표면 아래 +)', ylabel: '검출 조리개 안 산란 (nm²)', legend: true, zeroFloor: true })));
}

function geoView(app) {
  const S = app.res.defectSet;
  const g = S && S.key === inspKey(app.P) ? runOf(app, S).r : app.res.defectgeo;
  if (!g) return h('div', { class: 'panel' }, h('div', { class: 'muted' }, app.busy === 'defectgeo' ? '만드는 중…' : '왼쪽 "결함 형상 미리보기"를 누르세요.'));
  const p = g.preview, info = g.info;
  const stale = (g === app.res.defectgeo ? app.res.defectgeoKey : S?.key) !== inspKey(app.P);
  const head = h('div', { class: 'panel-h' }, h('h2', {}, `결함 형상: ${info.name}`), h('span', { class: 'small muted' }, `깊이 ${info.z_range[0].toFixed(0)}–${info.z_range[1].toFixed(0)} nm · 복셀 ${info.nvox.toLocaleString()}개`));
  const range = arr => {
    const a = []; for (const v of arr) if (v) a.push(Math.abs(v));
    if (!a.length) return [-1, 1];
    a.sort((x, y) => x - y);
    const m = a[Math.min(a.length - 1, Math.floor(0.98 * a.length))];
    return [-m, m];
  };
  const rng2 = arr => { let lo = Infinity, hi = -Infinity; for (const v of arr) { lo = Math.min(lo, v); hi = Math.max(hi, v); } return hi > lo ? [lo, hi] : [lo - 1, hi + 1]; };
  const nx = p.n, ny = p.ny || p.n, ext = { x0: p.x0, x1: p.x1, y0: p.y0 ?? p.x0, y1: p.y1 ?? p.x1 };
  const sz = (ext.y1 - ext.y0) / (ext.x1 - ext.x0), W0 = 240, H0 = Math.max(120, Math.min(360, W0 * sz));
  const de = f32(p.plan_de), ep = f32(p.plan_eps);
  const xe = f32(p.xz_eps), xd = f32(p.xz_de), ex2 = { x0: p.x0, x1: p.x1, y0: p.z0, y1: p.z1 };
  const hgt = Math.max(160, Math.min(420, 240 * (p.z1 - p.z0) / (p.x1 - p.x0)));
  const items = [
    h('div', {}, h('div', { class: 'small' }, `위에서 본 Re ε (깊이 ${p.plan_z.toFixed(0)} nm)`),
      mapView({ data: ep, nx, ny, ext, cmap: 'gray', range: rng2(ep), cssW: W0, cssH: H0, view: {}, xlabel: 'x (nm)', ylabel: 'y (nm)', hover: (i, j, k, x, y, d) => `Re ε = ${fmtTick(d[k])}` })),
    h('div', {}, h('div', { class: 'small' }, '결함이 바꾼 Re Δε (같은 깊이)'),
      mapView({ data: de, nx, ny, ext, cmap: 'div', range: range(de), cssW: W0, cssH: H0, view: {}, xlabel: 'x (nm)', ylabel: 'y (nm)', hover: (i, j, k, x, y, d) => `Re Δε = ${fmtTick(d[k])}` })),
    h('div', {}, h('div', { class: 'small' }, '옆 단면 (결함 중심): 구조 Re ε'),
      mapView({ data: xe, nx, ny: p.nz, ext: ex2, cmap: 'gray', range: rng2(xe), cssW: 240, cssH: hgt, view: {}, xlabel: 'x (nm)', ylabel: '깊이 (nm)', hover: (i, j, k, x, y, d) => `깊이 ${y.toFixed(0)} nm · Re ε = ${fmtTick(d[k])}` })),
    h('div', {}, h('div', { class: 'small' }, '옆 단면: 결함 Re Δε'),
      mapView({ data: xd, nx, ny: p.nz, ext: ex2, cmap: 'div', range: range(xd), cssW: 240, cssH: hgt, view: {}, xlabel: 'x (nm)', ylabel: '깊이 (nm)', hover: (i, j, k, x, y, d) => `깊이 ${y.toFixed(0)} nm · Re Δε = ${fmtTick(d[k])}` }))];
  return h('div', { class: 'panel' }, head, stale ? h('div', { class: 'note', style: 'margin-bottom:8px' }, '설정이 바뀌었습니다 — 다시 미리보기 하세요.') : null,
    h('div', { style: 'display:flex;gap:14px;flex-wrap:wrap' }, ...items),
    h('div', { class: 'small muted', style: 'margin-top:6px' }, '빨강 = 유전율이 커진 곳(재료가 생김), 파랑 = 작아진 곳(재료가 빠짐). 좌표는 결함 중심 기준, y·깊이는 아래로 +.'),
    ...(info.notes || []).map(t => h('div', { class: 'note', style: 'margin-top:6px' }, t)));
}

function saveSummary(app) {
  const S = app.res.defectSet; if (!S) return;
  const I = app.P.insp, r0 = S.runs[0].r;
  const rows = [['결함', r0.info.name], ['결함 안의 장', r0.info.field], ['검출 기준 SNR', I.det.threshold], ...(S.sweep ? [['크기 스윕', S.sweep.param, '원래 값', S.sweep.orig]] : []), [],
    ['크기', '파장 (nm)', '모드', '초점 (nm)', '조명 편광', '검출 편광', '배경 평균 세기', 'ΔI 최대', 'ΔI 최소', '대비 |ΔI|/배경', '결함 영상 최대 세기', '산란 단면적 (nm2)',
      'SNR', '검출', '광자/픽셀', '노출 한계', '샷 비율', '읽기 비율', '웨이퍼 비율']];
  for (const v of S.sizes) for (const c of S.conds) {
    const R = condResult(S, c.id, v); if (!R) continue;
    const N = R.m.num, s = R.m.snr, m = modeOf(I, c.mode);
    rows.push([v ?? '', c.lam, m?.name || c.mode, c.focus, R.m.pol, R.m.analyzer || 'none', N.Iref_mean, N.dI_max, N.dI_min, N.contrast, N.Idef_max, N.sigma_na,
      s.snr, s.detected ? '검출' : '미검출', s.N0, s.limit, s.share.shot, s.share.read, s.share.wafer]);
  }
  for (const v of S.sizes) for (const c of S.conds) {
    const F = condResult(S, c.id, v)?.m.focusSweep; if (!F) continue;
    rows.push([], [`초점 스윕 · ${condLabel(I, c)}${v != null ? ` · ${S.sweep.param} = ${v}` : ''}`], ['초점 (nm)', 'SNR', '대비', '결함 세기']);
    F.z.forEach((z, i) => rows.push([z, F.snr[i], F.contrast[i], F.Idef_max[i]]));
  }
  saveCSV(rows, baseName(app) + '_결함검사_SNR.csv');
}

/* ---------------- keeping, reopening and comparing results ---------------- */
// Everything of a result set (images included) as a file; "결과 열기" reads it back without calculating.
const resultFile = (app, S) => ({ kind: 'optic_RCWA_inspect.defect', version: 1, project: app.P.name, saved: new Date().toISOString(),
  caseName: S.caseName, conds: S.conds, sweep: S.sweep, sizes: S.sizes, runs: S.runs, det: app.P.insp.det, modes: app.P.insp.modes,
  note: '영상·형상 배열은 base64 float32 (little-endian), 행 = y (아래로 +), 열 = x' });

function openResult(app) {
  const inp = h('input', { type: 'file', accept: '.json', style: 'display:none' });
  inp.onchange = async () => {
    const f = inp.files[0]; inp.remove(); if (!f) return;
    try {
      const d = JSON.parse(await f.text());
      if (!Array.isArray(d.runs) || !Array.isArray(d.conds)) throw new Error('결함 검사 결과 파일이 아닙니다');
      const sizes = d.sizes || [...new Set(d.runs.map(r => r.size ?? null))];
      app.res.defectSet = { runs: d.runs.map(r => ({ ...r, size: r.size ?? null })), sizes, conds: d.conds, sweep: d.sweep || null, caseName: d.caseName, when: d.saved, key: null, loaded: f.name };
      app.ui.icond = d.conds[0]?.id; app.ui.isize = sizes[0]; app.ui.itab = 'sum';
      app.tray.done(`결과를 열었습니다: ${f.name}`);
      renderCenter(app);
    } catch (e) { app.tray.error(`결과 파일을 읽지 못했습니다: ${e.message}`); }
  };
  document.body.append(inp); inp.click();
}

// Compact summary of a result set (kept in the project: survives reloads and goes into the project file).
function snapshotOf(app, S, name) {
  const I = app.P.insp, r0 = S.runs[0].r;
  return { id: uid(), name, when: S.when || new Date().toISOString(), caseName: S.caseName, defectName: r0.info.name, field: r0.info.field,
    det: { ...(r0.det || I.det) }, sweep: S.sweep, sizes: S.sizes,
    rows: S.conds.map(c => ({ label: condLabel(I, c), lam: c.lam, mode: c.modeName || modeOf(I, c.mode)?.name, focus: c.focus,
      bySize: S.sizes.map(v => {
        const R = condResult(S, c.id, v); if (!R) return { size: v };
        const N = R.m.num, s = R.m.snr;
        return { size: v, snr: s.snr, detected: s.detected, threshold: s.threshold, signal: signalText(N), limit: s.limit, sigma_na: N.sigma_na };
      }),
      dl: S.sizes.length > 1 ? detectionLimit(S, c.id) : null })) };
}
function keepResult(app) {
  const S = app.res.defectSet; if (!S) return;
  const def = `${S.caseName || activeCase(app.P).name} · ${new Date().toLocaleString('ko-KR', { month: 'numeric', day: 'numeric', hour: '2-digit', minute: '2-digit' })}`;
  const name = prompt('보관할 결과의 이름', def);
  if (name == null) return;
  (app.P.inspSaved ??= []).push(snapshotOf(app, S, name || def));
  app.changed('ui', { rerender: false });
  app.tray.done(`결과를 보관했습니다: ${name || def} — "비교" 탭에서 봅니다`);
  app.ui.itab = 'cmp'; renderCenter(app);
}

function cmpView(app) {
  const P = app.P, saved = P.inspSaved || [], S = app.res.defectSet;
  const cols = [...(S ? [{ id: '__cur', name: '지금 결과 (보관 안 함)', snap: snapshotOf(app, S, '지금') }] : []), ...saved.map(s => ({ id: s.id, name: s.name, snap: s }))];
  const show = app.ui.cmpShow ??= {};
  const vis = cols.filter(c => show[c.id] !== false);
  if (!cols.length) return h('div', { class: 'panel' }, h('div', { class: 'muted' }, '보관한 결과가 없습니다. 결과 화면 위의 "📌 결과 보관"으로 결과를 모아 두면 여기서 나란히 비교합니다 (결함 종류·크기, 노이즈 설정, 조건이 달라도 됨).'));
  const labels = [...new Set(vis.flatMap(c => c.snap.rows.map(r => r.label)))];
  const cell = (snap, label) => {
    const r = snap.rows.find(x => x.label === label);
    if (!r) return h('td', { class: 'muted' }, '–');
    if (snap.sizes.length > 1) {
      const L = r.dl;
      return h('td', { class: 'num' }, !L ? '–' : L.none ? '미검출' : L.below ? `≤ ${L.v}` : `${snap.sweep?.param} ≈ ${+L.v.toPrecision(3)}`);
    }
    const b = r.bySize[0];
    if (b?.snr == null) return h('td', { class: 'muted' }, '–');
    return h('td', { class: 'num', style: `background:${snrColor(b.snr, b.threshold)}` }, h('b', {}, b.snr.toFixed(1)), ' ', h('span', { class: 'small' }, b.detected ? '검출' : '미검출'), h('div', { class: 'small muted' }, b.signal));
  };
  const del = c => { if (!confirm(`"${c.name}" 결과를 지울까요?`)) return; P.inspSaved = saved.filter(s => s.id !== c.id); app.changed('ui', { rerender: false }); renderCenter(app); };
  return h('div', { style: 'display:flex;flex-direction:column;gap:12px' },
    h('div', { class: 'panel' }, h('div', { class: 'panel-h' }, h('h2', {}, '보관한 결과')),
      h('table', { class: 't' }, h('tr', {}, ...['보기', '이름', '결함', '조건', '노이즈 (광원 · 웨이퍼 · 헤이즈)', '보관 시각', ''].map(t => h('th', {}, t))),
        ...cols.map(c => h('tr', {},
          h('td', {}, h('input', { type: 'checkbox', checked: show[c.id] !== false, onchange: e => { show[c.id] = e.target.checked; renderCenter(app); } })),
          h('td', {}, c.id === '__cur' ? h('i', {}, c.name) : h('input', { type: 'text', value: c.name, onchange: e => { c.snap.name = e.target.value; app.changed('ui', { rerender: false }); renderCenter(app); } })),
          h('td', { class: 'small' }, `${[...new Set([c.snap.caseName, c.snap.defectName].filter(Boolean))].join(' · ')}${c.snap.sizes.length > 1 ? ` · 크기 스윕 ${c.snap.sweep?.param} ${c.snap.sizes.join(', ')}` : ''}`),
          h('td', { class: 'small' }, `${c.snap.rows.length}개`),
          h('td', { class: 'small' }, `${sci(c.snap.det.source)} · ${c.snap.det.wafer} · ${sci(c.snap.det.haze)}`),
          h('td', { class: 'small' }, new Date(c.snap.when).toLocaleString('ko-KR')),
          h('td', {}, c.id === '__cur' ? null : h('button', { class: 'ghost small', onclick: () => del(c) }, '삭제')))))),
    h('div', { class: 'panel' }, h('div', { class: 'panel-h' }, h('h2', {}, '조건별 비교'), h('span', { class: 'sp' }), h('span', { class: 'small muted' }, '칸 = SNR · 판정 · 신호 (크기 스윕 결과는 검출 한계 크기)')),
      h('div', { style: 'overflow-x:auto' }, h('table', { class: 't' },
        h('tr', {}, h('th', {}, '조건'), ...vis.map(c => h('th', { class: 'num' }, c.name))),
        ...labels.map(l => h('tr', {}, h('td', {}, l), ...vis.map(c => cell(c.snap, l)))))),
      h('div', { class: 'small muted', style: 'margin-top:6px' }, '같은 이름의 조건(파장 · 모드 · 초점)끼리 한 줄에 놓습니다. 보관한 결과는 프로젝트에 저장됩니다 (영상은 빼고 요약만 — 영상까지 남기려면 "💾 결과 (JSON)").')));
}

async function exportReport(app) {
  const S = app.res.defectSet; if (!S) return;
  try {
    const { buildReport } = await import('./report.js');
    const html = await buildReport(app, S, { condResult, condLabel, detectionLimit, signalText, modeOf, sizeLabel,
      fieldName: f => ({ local: '국소장 보정 (1차)', periodic: '주기 결함 RCWA (자기 일관)', born: '순수 Born' })[f] || f });
    const { download } = await import('./export.js');
    download(new Blob([html], { type: 'text/html;charset=utf-8' }), baseName(app) + '_결함검사_리포트.html');
    app.tray.done('리포트를 저장했습니다 (브라우저로 열어 인쇄 → PDF로 저장 가능)');
  } catch (e) { console.error(e); app.tray.error('리포트를 만들지 못했습니다: ' + e.message); }
}
