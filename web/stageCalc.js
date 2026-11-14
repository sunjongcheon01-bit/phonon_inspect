// Stage 3 — acoustic transmission and ARRAY defects (every hole carries the same defect: the unit cell repeats).
// Measuring condition (pump / probe), the defect definition (none, the stage-1 defect case, or one variable changed),
// RCWA optical maps, the 1D effective-medium and 3D voxel FDTD. With a defect, the reference and the defect structure
// are computed together on the server (3D in lockstep, so the defect-minus-reference field is exact) and the
// comparison views (verdict, scattered wave, sweep) open next to the single-structure views.
// Settings go through settings.js (filled in place, written at the moment of the edit); jobs through jobs.js (stop
// button, re-attach after a page reload, orphan check).
import { h, hashOf } from '/optic/web/core/util.js';
import { renderCenter } from './calcViews.js';
import { acKey, missingMats } from './stageCell.js';
import { voxFile } from './voxel.js';
import { runJob, pollJob, decodeRun, decodeOptics, checkOrphans } from './jobs.js';
import { calcOf, defOf, setCalc, setDef, defectDef, hasDefect, resultKey } from './settings.js';
import { pairOf, metrics, verdict } from './compareViews.js';

export function matsCfg(app) {
  const c = app.cell, out = {};
  for (const id of new Set([...c.ref.mats, ...(c.def?.mats || [])])) out[id] = { key: acKey(app, id), edit: app.P.phonon.matEdit[id] || {} };
  return out;
}

// the structure shown (a view choice): 'ref' | 'def'
export const whichOf = app => (app.ui.which3 ??= 'ref');
export function selectWhich(app, k) {
  app.ui.which3 = k;
  app.res3 = app.res3s?.[k] || null;
  app.renderStage(); app.renderFlow();
}

const dur = s => (s < 90 ? `${Math.max(1, s).toFixed(0)}초` : s < 5400 ? `${(s / 60).toFixed(0)}분` : `${(s / 3600).toFixed(1)}시간`);
const bytes = b => (b < 1e9 ? `${(b / 1e6).toFixed(0)} MB` : `${(b / 1e9).toFixed(1)} GB`);

// Rough cost of a run on this PC class (measured 2026-11): 1D = light optics per voxel row + a tiny FDTD; 3D = full
// optical maps + the 3D FDTD (2.7e-7 s per cell-step, ~140 B per cell). A pair doubles memory and is ~2.6x the time.
export function estimates(app) {
  const g = app.cell?.ref;
  if (!g) return null;
  const C = calcOf(app.P), pair = hasDefect(app), k = pair ? 2 : 1;
  const rows = g.nz + 3, nxy = g.nx * g.ny;
  const t1 = k * rows * (0.004 + nxy * 0.6e-6) + 0.5 * k;
  const cells = nxy * (g.nz + Math.round(300 / g.hz) + 3);
  const vmax = Math.max(1000, ...Object.values(matsCfg(app)).map(m => (m.key && app.server?.materials[m.key]?.vL) || 0));
  const dt = 0.8 / (vmax * Math.sqrt(2 / (g.hx * 1e-9) ** 2 + 1 / (g.hz * 1e-9) ** 2));
  const steps = C.tEnd * 1e-12 / dt;
  const t3 = cells * steps * 2.7e-7 * (pair ? 2.6 : 1) + 3 * t1;
  return { pair, t1, t3, mem3: cells * 140 * k, cells, steps, vox: g.nx * g.ny * g.nz };
}
const WARN_T = 1800, WARN_M = 6e9;

// Voxel grids of the reference and the defect structure (overrides: structure variables changed, e.g. for a sweep).
async function grids(app, overrides = {}) {
  const I = defOf(app.P), any = Object.keys(overrides).length;
  if (I.src === 'case') {
    const v = any ? await app.buildVariant(overrides, true) : { ref: app.cell.ref, def: app.cell.def };
    if (!v.def) throw new Error('결함 케이스로 결함 구조를 만들지 못했습니다');
    return v;
  }
  const A = any ? (await app.buildVariant(overrides)).ref : app.cell.ref;
  if (I.src === 'none') return { ref: A, def: null };
  return { ref: A, def: (await app.buildVariant({ ...overrides, [I.varName]: I.varVal })).ref };
}

async function precheck(app, needDefect) {
  if (app.busy) return false;
  if (!app.server) { app.tray.error('계산 서버가 연결되지 않았습니다 — PHONON.bat로 여세요'); return false; }
  if (!await app.ensureCell()) return false;
  const miss = missingMats(app);
  if (miss.length) { app.tray.error(`음향 물성이 없는 재료: ${miss.join(', ')} — 셀 · 복셀 단계 오른쪽에서 고르세요`); return false; }
  const d = defectDef(app);
  if (d?.error && needDefect) { app.tray.error(d.error); return false; }
  return true;
}

// Stores a (partial) result. ctx: { kind, dims, pair, which, keyA, keyB, pairKey, desc, settings, gA, gB }.
function put(app, ctx, got) {
  const R = (app.res3s ??= {});
  const one = (w, key, g, opt, r1, r3) => {
    const keep = R[w]?.key === key ? R[w] : null;
    R[w] = { key, which: w, settings: ctx.settings, grid: g, optics: decodeOptics(opt) || keep?.optics,
      r1: decodeRun(r1) || keep?.r1, r3: decodeRun(r3) || (ctx.dims === '3d' ? null : keep?.r3) };
  };
  if (ctx.pair) {
    one('ref', ctx.keyA, ctx.gA, got.optA, got.r1A, got.r3A);
    one('def', ctx.keyB, ctx.gB, got.optB, got.r1B, got.r3B);
    const keep = R.pair?.key === ctx.pairKey ? R.pair : null;
    R.pair = { key: ctx.pairKey, desc: ctx.desc, store: got.store || (ctx.dims === '3d' ? null : keep?.store) };
  } else if (ctx.which === 'def') one('def', ctx.keyB, ctx.gB, got.optics, got.r1, got.r3);
  else one('ref', ctx.keyA, ctx.gA, got.optics, got.r1, got.r3);
  app.res3 = R[whichOf(app)] || null;
  app.renderStage(); app.renderFlow();
}

// kind 'optics' (the structure shown) | 'run' (with a defect: reference + defect together), dims '1d' | '3d'
export async function runCalc(app, kind, dims = '1d') {
  const pair = kind === 'run' && hasDefect(app);
  if (!await precheck(app, pair || whichOf(app) === 'def')) return;
  const which = pair ? null : kind === 'optics' && hasDefect(app) ? whichOf(app) : 'ref';
  const C = calcOf(app.P), est = estimates(app);
  if (kind === 'run' && dims === '3d' && est && (est.t3 > WARN_T || est.mem3 > WARN_M)
    && !confirm(`3D 계산이 큽니다: 약 ${dur(est.t3)}, 메모리 약 ${bytes(est.mem3)} (${(est.cells / 1e6).toFixed(1)}백만 칸 × ${Math.round(est.steps)} 걸음${pair ? ', 정상 · 결함 두 구조' : ''}).\n복셀을 키우거나(셀 · 복셀 단계) 계산 시간을 줄이면 빨라집니다.\n그래도 시작할까요?`)) return;
  await checkOrphans();
  const label = kind === 'optics' ? `빛 흡수 · 측정 감도 (${which === 'def' ? '결함' : '정상'})` : `${dims.toUpperCase()} 계산${pair ? ' (정상 · 결함)' : ''}`;
  const job = app.job = { cancelled: false };
  app.busy = kind; app.renderStage();
  app.tray.start(label);
  try {
    app.tray.progress(0, '구조 준비');
    const g = pair || which === 'def' ? await grids(app) : { ref: app.cell.ref, def: null };
    const ctx = { kind, dims, pair, which, keyA: resultKey(app, 'ref'), keyB: resultKey(app, 'def'), desc: defectDef(app)?.desc || null,
      settings: { pump: C.pump, probe: C.probe, tEnd: C.tEnd, atten: C.atten, nharm: C.nharm }, label };
    ctx.pairKey = hashOf([ctx.keyA, ctx.keyB]);
    const settings = { ...C, dims }, mats = matsCfg(app);
    const body = pair ? { kind: 'pair', vox: voxFile(g.ref, 'ref'), vox2: voxFile(g.def, 'def'), mats, settings }
      : { kind, vox: voxFile(which === 'def' ? g.def : g.ref, app.P.name), mats, settings };
    body.meta = { stage: 3, ...ctx };
    await follow(app, { ...ctx, gA: g.ref, gB: g.def }, opts => runJob(body, opts), job);
  } catch (e) { app.tray.error('계산 오류: ' + e.message); console.error(e); }
  app.busy = null; app.job = null; app.renderStage(); app.renderFlow();
}

async function follow(app, ctx, start, job, apply = true) {
  const t0 = performance.now();
  const res = await start({ job, onProgress: (f, m) => app.tray.progress(f, m), onPartial: p => apply && put(app, ctx, p) });
  if (!res) { app.tray.done('계산을 중지했습니다'); return; }
  if (apply) put(app, ctx, res);
  const el = (performance.now() - t0) / 1000;
  app.tray.done(apply ? `${ctx.label} 완료 · ${dur(el)}` : `${ctx.label} 끝남 — 그 사이 설정이 바뀌어 결과는 쓰지 않았습니다`);
}

// After a page reload: keep watching a stage-3 job still running on the server; its result is used only when it
// still matches the current settings.
export async function reattach(app, j) {
  const m = j.meta || {};
  if (m.stage !== 3 || app.busy) return false;
  const job = app.job = { cancelled: false, id: j.id };
  app.busy = 'reattach'; app.renderStage();
  app.tray.start(`이어서 받는 중: ${m.label || j.kind}`);
  try {
    await app.ensureCell();
    app.tray.start(`이어서 받는 중: ${m.label || j.kind}`);
    const match = !!app.cell && m.keyA === resultKey(app, 'ref') && (!(m.pair || m.which === 'def') || m.keyB === resultKey(app, 'def'));
    const g = match ? (m.pair || m.which === 'def' ? await grids(app) : { ref: app.cell.ref, def: null }) : {};
    await follow(app, { ...m, gA: g.ref, gB: g.def }, opts => pollJob(j.id, opts), job, match);
  } catch (e) { app.tray.error('계산 오류: ' + e.message); console.error(e); }
  app.busy = null; app.job = null; app.renderStage(); app.renderFlow();
  return true;
}

export function parseVals(s) {
  const out = [];
  for (const part of String(s).split(',')) {
    const m = part.trim().match(/^(-?[\d.]+)\s*-\s*(-?[\d.]+)(?:\s*:\s*([\d.]+))?$/);
    if (m) { const a = +m[1], b = +m[2], st = +(m[3] || 1); for (let v = a; v <= b + 1e-9; v += st) out.push(+v.toPrecision(10)); }
    else if (part.trim()) out.push(+part.trim());
  }
  return out.filter(Number.isFinite);
}
async function runSweep(app) {
  if (!hasDefect(app)) { app.tray.error('스윕은 결함을 정한 뒤에 씁니다'); return; }
  if (!await precheck(app, true)) return;
  const I = defOf(app.P), C = calcOf(app.P), vals = parseVals(I.sweepVals), name = I.sweepItem === '__atten' ? '감쇠' : I.sweepItem;
  if (!vals.length) { app.tray.error('스윕 값을 넣으세요 (예: 1-29, 또는 0.3, 1, 3)'); return; }
  await checkOrphans();
  const job = app.job = { cancelled: false };
  app.busy = 'sweep'; app.renderStage();
  app.tray.start(`스윕 (${name}, ${vals.length}개, 1D)`);
  const rows = [];
  app.res3sweep = { item: I.sweepItem, rows };
  try {
    for (let i = 0; i < vals.length && !job.cancelled; i++) {
      const v = vals[i], msg = `${name} = ${v} (${i + 1}/${vals.length})`;
      app.tray.progress(i / vals.length, msg);
      const g = I.sweepItem === '__atten' ? await grids(app) : await grids(app, { [I.sweepItem]: v });
      const settings = { ...C, dims: '1d', ...(I.sweepItem === '__atten' ? { atten: v } : {}) };
      const res = await runJob({ kind: 'pair', vox: voxFile(g.ref, 'ref'), vox2: voxFile(g.def, 'def'), mats: matsCfg(app), settings, meta: { stage: 'sweep', label: `스윕 ${msg}` } },
        { job, onProgress: f => app.tray.progress((i + f) / vals.length, msg) });
      if (!res) break;
      rows.push({ v, ...metrics(res.optA, res.optB, decodeRun(res.r1A), decodeRun(res.r1B)) });
      app.renderStage();
    }
    app.tray.done(job.cancelled ? `스윕 중지 · ${rows.length}개 완료` : `스윕 완료 · ${rows.length}개`);
  } catch (e) { app.tray.error('스윕 오류: ' + e.message); console.error(e); }
  app.busy = null; app.job = null; app.renderStage(); app.renderFlow();
}

export function status(app) {
  const p = pairOf(app);
  if (p && hasDefect(app)) {
    const v = verdict(app, p);
    const best = v.rows.find(x => x.kind !== 'opt' && x.ok) ? '음향으로 보임' : v.rows.find(x => x.kind === 'opt' && x.ok) ? '광학으로 보임' : '안 보임';
    return [p.fresh ? 'ok' : 'stale', `${p.fresh ? '' : '(이전 설정) '}배열 결함 ${best} · ${p.B.r3 ? '3D' : '1D'}`];
  }
  const r = app.res3s?.ref;
  if (!r) return ['stale', app.busy === 'reattach' ? '이어서 받는 중…' : '아직 계산 안 함'];
  const fresh = r.key === resultKey(app, 'ref');
  return [fresh ? 'ok' : 'stale', `${fresh ? '' : '(이전 설정) '}정상 · ${r.r3 ? '3D' : r.r1 ? '1D' : '광학 맵'}${r.optics ? ` · R ${(100 * r.optics.R).toFixed(1)}%` : ''}`];
}

export function render(app, root) {
  if (root.dataset.stage !== 'calc') {
    root.dataset.stage = 'calc';
    root.replaceChildren(h('div', { class: 'grid3', style: 'grid-template-columns:300px minmax(0,1fr)' },
      h('div', { class: 'pane left', id: 'kLeft', style: 'padding:12px' }),
      h('div', { class: 'center', id: 'kCenter' })));
  }
  if (!app.cellFresh() && !app.cellBusy && !app.cellFailed()) app.ensureCell();
  app.selectWhich = k => selectWhich(app, k);
  if (!hasDefect(app) && !app.res3s?.def && whichOf(app) === 'def') app.ui.which3 = 'ref';
  app.res3 = app.res3s?.[whichOf(app)] || null;
  calcOf(app.P); defOf(app.P);
  renderLeft(app); renderCenter(app);
}

function renderLeft(app) {
  const P = app.P, C = calcOf(P), I = defOf(P), el = document.getElementById('kLeft'), busy = !!app.busy;
  // Number fields write on every keystroke WITHOUT re-rendering this panel (a re-render on blur replaced the button
  // under the mouse, so "edit, then click" lost the click); labels and notes that depend on them refresh in place.
  const num = (get, set, k, label, step, hint, min = 0, round = false) => h('div', { class: 'field' }, h('label', { title: hint }, label),
    h('input', { type: 'number', step, min, value: get()[k],
      oninput: e => { if (e.target.value === '') return; const v = Math.max(min, round ? Math.round(+e.target.value) : +e.target.value); if (Number.isFinite(v)) { set(k, v); refresh(); } },
      onchange: e => { const v = Math.max(min, round ? Math.round(+e.target.value) : +e.target.value); if (Number.isFinite(v)) { e.target.value = v; set(k, v); refresh(); } } }));
  const cnum = (...a) => num(() => calcOf(app.P), (k, v) => setCalc(app, k, v, { rerender: false }), ...a);
  const dnum = (...a) => num(() => defOf(app.P), (k, v) => { setDef(app, k, v, { rerender: false }); renderCenter(app); }, ...a);

  const descEl = h('div', { style: 'margin-bottom:8px' });
  const btn1 = h('button', { class: 'pri', disabled: busy, onclick: () => runCalc(app, 'run', '1d') });
  const btn3 = h('button', { disabled: busy, onclick: () => runCalc(app, 'run', '3d') });
  const estEl = h('div', { class: 'small muted', style: 'margin-top:6px' });
  const sweepBtn = h('button', { disabled: busy, style: 'width:100%', onclick: () => runSweep(app) });
  const stale = h('div', { class: 'note', style: 'margin-top:8px' }, '보이는 결과는 이전 설정의 결과입니다 — 다시 계산하세요');
  const refresh = () => {
    const d = defectDef(app), est = estimates(app), pair = !!d && !d.error, tag = pair ? ' — 정상 + 결함' : '';
    descEl.className = d?.error ? 'note err' : 'small muted';
    descEl.textContent = d ? d.error || d.desc : '결함 없음: 정상 구조만 계산합니다';
    btn1.textContent = `1D 계산 — 층별 평균${tag}${est ? ` (약 ${dur(est.t1)})` : ''}`;
    btn3.textContent = `3D 계산 — 실제 형상${tag}${est ? ` (약 ${dur(est.t3)})` : ''}`;
    if (est) {
      const big = est.t3 > WARN_T || est.mem3 > WARN_M;
      estEl.replaceChildren(`복셀 ${est.vox.toLocaleString()}칸 · 3D 계산 ${(est.cells / 1e6).toFixed(2)}백만 칸 × ${Math.round(est.steps).toLocaleString()} 걸음 · 3D 메모리 약 ${bytes(est.mem3)}`,
        big ? h('div', { class: 'note', style: 'margin-top:4px' }, '3D가 큽니다 — 셀 · 복셀 단계에서 복셀을 키우거나(가로 dx, 깊이 dz) 계산 시간을 줄이세요. 1D는 빠릅니다.') : '');
    }
    sweepBtn.textContent = `스윕 실행 (${parseVals(defOf(app.P).sweepVals).length}개 × 약 ${dur(est?.t1 || 5)})`;
    const shown = app.res3s?.[whichOf(app)];
    stale.hidden = !(shown && shown.key !== resultKey(app, whichOf(app)));
    app.renderFlow();
  };

  const d = defectDef(app), varOpts = P.vars.map(v => h('option', { value: v.n, selected: I.varName === v.n }, `${v.n} (지금 ${v.v})`));
  const stop = busy ? h('button', { class: 'danger', style: 'width:100%;margin-top:6px', onclick: () => { if (app.job) { app.job.cancelled = true; app.tray.progress(0, '중지하는 중…'); } } }, '■ 계산 중지') : null;
  el.replaceChildren(
    h('h2', {}, '결함 (배열)'),
    h('div', { class: 'seg', style: 'margin-bottom:6px;flex-wrap:wrap' }, ...[['none', '없음'], ['case', '결함 케이스'], ['var', '변수 바꾸기']].map(([k, l]) =>
      h('button', { class: I.src === k ? 'on' : '', disabled: busy, title: { none: '정상 구조만 계산', case: '구조 단계에서 그린 결함 케이스 (예: 홀 미식각)', var: '구조 변수 하나를 바꾼 구조를 결함으로 (예: U = 2 → 1쌍 미식각)' }[k],
        onclick: () => setDef(app, 'src', k) }, l))),
    I.src === 'var' ? h('div', { class: 'pair' },
      h('div', { class: 'field' }, h('label', {}, '변수'), h('select', { disabled: busy, onchange: e => setDef(app, 'varName', e.target.value) }, ...varOpts)),
      h('div', { class: 'field' }, h('label', { title: '결함 구조에서 쓸 값 (정상 구조는 지금 값)' }, '결함일 때 값'),
        h('input', { value: I.varVal, oninput: e => { setDef(app, 'varVal', e.target.value, { rerender: false }); refresh(); } }))) : null,
    descEl,
    d ? h('div', { class: 'small muted', style: 'margin:-4px 0 8px' }, '계산 셀이 반복되므로 모든 홀이 같은 결함인 경우(배열 결함)입니다. 콘택 하나만 결함인 경우는 4단계에서 봅니다.') : null,
    h('h2', {}, '측정 조건'),
    h('div', { class: 'pair' }, cnum('pump', '발생 레이저 λ (nm)', 10, '음파를 만드는 레이저 펄스 (펌프, pump). 흡수된 곳이 순간적으로 데워져 팽창하면서 음파가 생깁니다', 150),
      cnum('probe', '측정 레이저 λ (nm)', 10, '시간차를 두고 쏘아 표면 반사율 변화를 읽는 약한 레이저 펄스 (프로브, probe)', 150)),
    h('div', { class: 'pair' }, cnum('tEnd', '계산 시간 (ps)', 50, '펌프 뒤 몇 ps까지 계산할지. 깊이 z의 메아리는 약 2z / (6–7 nm/ps)에 돌아옵니다', 50),
      cnum('atten', '감쇠 배율', 0.1, '재료표 α₁₀₀(100 GHz에서의 음파 감쇠)에 곱하는 배율 (0이면 무손실). SiO₂ 외 재료는 추정값이라 0.3–3으로 범위를 보세요')),
    h('div', { class: 'pair' }, cnum('framePs', '애니메이션 프레임 간격 (ps)', 5, '3D 음파 애니메이션의 저장 간격. 작을수록 부드럽지만 저장이 커집니다 (계산 결과에는 영향 없음)', 2),
      cnum('nharm', 'RCWA 차수', 20, 'RCWA 푸리에 차수 개수. 단위셀(셀 < 파장)은 121이면 충분, 슈퍼셀·짧은 파장·금속 채움은 더 필요', 1, true)),
    d && !d.error ? h('h3', {}, '판정 기준 (가정)') : null,
    d && !d.error ? h('div', { class: 'pair' },
      dnum('noiseR', '반사율 반복성 (%)', 0.05, '정적 반사율 측정의 반복 정밀도. 이보다 3배 이상 크면 "보임"'),
      dnum('noiseA', '음향 잡음 (%)', 0.5, '측정 신호 잡음을 정상 신호 최대값에 대한 %로. 이보다 3배 이상 크면 "보임"')) : null,
    h('h3', {}, '계산'),
    h('div', { style: 'display:grid;gap:6px' },
      h('button', { disabled: busy, onclick: () => runCalc(app, 'optics') }, `빛 흡수 · 측정 감도만 (RCWA)${hasDefect(app) ? ` — ${whichOf(app) === 'def' ? '결함' : '정상'} 구조` : ''}`),
      btn1, btn3),
    stop, estEl,
    h('div', { class: 'small muted', style: 'margin-top:8px' },
      '1D 층별 평균: 각 깊이를 가로로 평균한 막으로 계산 (홀 산란 없음, 빠름). 3D 실제 형상: 복셀 구조 그대로 (홀 산란 포함). 3D는 1D 결과를 먼저 보여 주고 이어서 계산합니다. 결함이 있으면 정상과 결함을 같은 조건으로 함께 계산해, 결함 − 정상(결함 산란파)을 정확히 구합니다.'),
    d && !d.error ? h('h3', {}, '스윕 (1D)') : null,
    d && !d.error ? h('div', { class: 'pair' },
      h('div', { class: 'field' }, h('label', {}, '바꿀 항목'), h('select', { disabled: busy, onchange: e => setDef(app, 'sweepItem', e.target.value) },
        ...P.vars.map(v => h('option', { value: v.n, selected: I.sweepItem === v.n }, v.n)), h('option', { value: '__atten', selected: I.sweepItem === '__atten' }, '감쇠 배율'))),
      h('div', { class: 'field' }, h('label', { title: '예: 1-29 (1부터 29까지), 2-20:2 (2 간격), 0.3, 1, 3' }, '값'),
        h('input', { value: I.sweepVals, oninput: e => { setDef(app, 'sweepVals', e.target.value, { rerender: false }); refresh(); } }))) : null,
    d && !d.error ? sweepBtn : null,
    stale);
  refresh();
}
