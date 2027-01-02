// Stage 3 — acoustic transmission: measuring condition (pump / probe), RCWA optical maps, the 1D effective-medium
// and 3D voxel FDTD, and what they show (optics, waves, signal, surface motion). With a defective structure (불량 구조,
// the stage-1 defect case) the normal and the defective structure are computed together on the server (3D in lockstep,
// so defect - normal is exact); stage 3 only SHOWS both, the inspection verdict is stage 4 (stageInsp.js), heat stage 5
// (stageHeat.js). The job runners of those stages live here too (sweep, condition comparison, heat), as they share
// the structure grids and the pair results.
// Settings go through settings.js (filled in place, written at the moment of the edit); jobs through jobs.js (stop
// button, re-attach after a page reload, orphan check).
import { h, hashOf } from '/optic/web/core/util.js';
import { renderCenter } from './calcViews.js';
import { acKey, missingMats } from './stageCell.js';
import { voxFile, narrow } from './voxel.js';
import { runJob, pollJob, decodeRun, decodeOptics, checkOrphans } from './jobs.js';
import { calcOf, defOf, setCalc, setDef, defectDef, hasDefect, resultKey, speed, timeStep } from './settings.js';
import { pairOf, metrics, verdict, judgeOpts, echoChoices } from './compareViews.js';
import { heatKey, decodeHeat } from './heatViews.js';
import { parseConds, condRow, condKey } from './condViews.js';
import { checkPanel } from './checks.js';
import { cellsButton, wideButton } from './cellCheck.js';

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

export const dur = s => (s < 90 ? `${Math.max(1, s).toFixed(0)}초` : s < 5400 ? `${(s / 60).toFixed(0)}분` : `${(s / 3600).toFixed(1)}시간`);
export const bytes = b => (b < 1e9 ? `${(b / 1e6).toFixed(0)} MB` : `${(b / 1e9).toFixed(1)} GB`);

// Rough cost of a run on this PC class (measured 2026-11): 1D = light optics per voxel row + a tiny FDTD; 3D = full
// optical maps + the 3D FDTD (settings.speed: compiled kernels or numpy per cell-step, ~180 B per cell held, measured 2026-12-18). A pair
// doubles memory and takes ~2.2-2.6x the time. RCWA (1D and 3D alike): one eigen-solve per distinct patterned voxel
// row, ~0.7 s at 121 orders (measured 2026-11-28, ∝ orders^3) - a tapered contact makes every row distinct, so a
// DRAM cell with 400+ rows spends minutes here; uniform rows are free.
const GROUPS = { 0: [0, 0], fast: [0.02, 150], faster: [0.05, 200] };     // as optics_rcwa.GROUP_PRESETS
function patternedRows(g, preset = 0) {
  const [tol, skip] = GROUPS[preset] || [0, 0], key = `_rows_${preset}`;
  if (g[key] != null) return g[key];
  const n = g.nx * g.ny, seen = new Set(), row = k => g.ids.subarray(k * n, (k + 1) * n);
  // the same grouping as optics_rcwa.build_stack: a run continues while a row differs from the run's first row in at
  // most tol of the cells; it is solved with its middle row
  for (let k = 0; k < g.nz;) {
    const a = row(k);
    let k1 = k + 1;
    for (; k1 < g.nz; k1++) {
      const b = row(k1); let d = 0;
      for (let i = 0; i < n; i++) if (a[i] !== b[i]) d++;
      if (tol > 0 && k * g.hz >= skip ? d > tol * n : d > 0) break;
    }
    const r = row((k + k1 - 1) >> 1);
    let uni = true, hsh = 2166136261;
    for (let i = 0; i < n; i++) { if (r[i] !== r[0]) uni = false; hsh = Math.imul(hsh ^ r[i], 16777619); }
    if (!uni) seen.add(hsh);
    k = k1;
  }
  return (g[key] = seen.size);
}
export function estimates(app) {
  const g = app.cell?.ref;
  if (!g) return null;
  const C = calcOf(app.P), pair = hasDefect(app), k = pair ? 2 : 1;
  const rows = g.nz + 3, nxy = g.nx * g.ny;
  const layers = C.optMode === 'local' ? 0 : patternedRows(g, C.optGroup || 0);
  const tOpt = k * layers * speed(app).rcwa * (C.nharm / 121) ** 3 * (C.pump === C.probe ? 1 : 2);
  const t1 = tOpt + k * rows * (0.004 + nxy * 0.6e-6) + 0.5 * k;
  const cells = nxy * (g.nz + Math.round(300 / g.hz) + 3);
  const ms = Object.values(matsCfg(app)).map(m => m.key && app.server?.materials[m.key]).filter(Boolean);
  const dt = timeStep(ms, 1 / (g.hx * 1e-9) ** 2 + 1 / (g.hy * 1e-9) ** 2 + 1 / (g.hz * 1e-9) ** 2, C.atten);
  const steps = C.tEnd * 1e-12 / dt;
  const tFd = cells * steps * speed(app).cs * (pair ? speed(app).pair : 1), t3 = tFd + tOpt + 3 * (t1 - tOpt);
  return { pair, t1, t3, tOpt, tFd, layers, mem3: cells * 180 * k, cells, steps, vox: g.nx * g.ny * g.nz };
}
const WARN_T = 1800, WARN_M = 6e9;

// Voxel grids of the normal and the defective structure (overrides: structure variables changed, e.g. for a sweep).
export async function grids(app, overrides = {}) {
  const any = Object.keys(overrides).length;
  if (!hasDefect(app)) return { ref: any ? (await app.buildVariant(overrides)).ref : app.cell.ref, def: null };
  const v = any ? await app.buildVariant(overrides, true) : { ref: app.cell.ref, def: app.cell.def };
  if (!v.def) throw new Error('1단계 결함 케이스로 불량 구조를 만들지 못했습니다');
  return v;
}

export async function precheck(app, needDefect) {
  if (app.busy) return false;
  if (!app.server) { app.tray.error('계산 서버에 연결되지 않았습니다. PHONON.bat을 실행해 주세요'); return false; }
  if (!await app.ensureCell()) return false;
  const miss = missingMats(app);
  if (miss.length) { app.tray.error(`음향 물성이 없는 재료가 있습니다: ${miss.join(', ')}. 셀 · 복셀 단계의 오른쪽 표에서 비슷한 재료를 고르세요`); return false; }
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
    && !confirm(`3D 계산이 큽니다: 약 ${dur(est.t3)}, 메모리 약 ${bytes(est.mem3)} (${(est.cells / 1e6).toFixed(1)}백만 복셀 × ${Math.round(est.steps)} 스텝${pair ? ', 정상 · 불량 두 구조' : ''}).\n복셀을 키우거나(셀 · 복셀 단계) 계산 시간을 줄이면 빨라집니다.\n그래도 시작할까요?`)) return;
  await checkOrphans();
  const label = kind === 'optics' ? `빛 흡수 · 측정 감도 (${which === 'def' ? '불량' : '정상'})` : `${dims.toUpperCase()} 계산${pair ? ' (정상 · 불량)' : ''}`;
  const job = app.job = { cancelled: false };
  app.busy = kind; app.renderStage();
  app.tray.start(label);
  try {
    app.tray.progress(0, '구조 준비');
    const g = pair || which === 'def' ? await grids(app) : { ref: app.cell.ref, def: null };
    const ctx = { kind, dims, pair, which, keyA: resultKey(app, 'ref'), keyB: resultKey(app, 'def'), desc: defectDef(app)?.desc || null,
      settings: { pump: C.pump, probe: C.probe, tEnd: C.tEnd, atten: C.atten, nharm: C.nharm, fluence: C.fluence, siCut: C.siCut }, label };
    ctx.pairKey = hashOf([ctx.keyA, ctx.keyB]);
    const settings = { ...C, dims }, mats = matsCfg(app);
    const body = pair ? { kind: 'pair', vox: voxFile(g.ref, 'ref'), vox2: voxFile(g.def, 'def'), mats, settings }
      : { kind, vox: voxFile(which === 'def' ? g.def : g.ref, app.P.name), mats, settings };
    body.meta = { stage: 3, ...ctx };
    await follow(app, { ...ctx, gA: g.ref, gB: g.def }, opts => runJob(body, opts), job);
  } catch (e) { app.tray.error('계산 오류: ' + e.message); console.error(e); }
  app.busy = null; app.job = null; app.renderStage(); app.renderFlow();
}

// after each job: the speed the server measured (RCWA per layer, FDTD per cell-step) for the next estimates
export async function refreshSpeed(app) {
  try { const s = await (await fetch('/api/speed')).json(); if (app.server) app.server.speed = s; } catch { /* keep the old */ }
}
async function follow(app, ctx, start, job, apply = true) {
  const t0 = performance.now();
  const res = await start({ job, onProgress: (f, m) => app.tray.progress(f, m), onPartial: p => apply && put(app, ctx, p) });
  refreshSpeed(app);
  if (!res) { app.tray.done('계산을 중지했습니다'); return; }
  if (apply) put(app, ctx, res);
  const el = (performance.now() - t0) / 1000;
  app.tray.done(apply ? `${ctx.label} 완료 · ${dur(el)}` : `${ctx.label} 끝남. 계산하는 동안 설정이 바뀌어 결과를 쓰지 않았습니다`);
}

// After a page reload: keep watching a stage-3 job still running on the server, but only when it belongs to the
// structure and settings now open (then its result is used and it can be stopped here). A job of another project
// or other settings (e.g. another window) is only shown, never taken over or stopped from here.
export async function reattach(app, j) {
  const m = j.meta || {};
  if (m.stage !== 3 || app.busy) return false;
  try { await app.ensureCell(); } catch { /* match stays false */ }
  if (app.busy) return false;
  const match = !!app.cell && m.keyA === resultKey(app, 'ref') && (!(m.pair || m.which === 'def') || m.keyB === resultKey(app, 'def'));
  const since = j.elapsed > 0 ? Date.now() - 1000 * j.elapsed : null;    // time since the job started, not this page
  if (!match) {
    app.tray.start(`다른 구조나 설정의 계산이 진행 중입니다: ${m.label || j.kind}`, false);
    if (since) app.tray.t0 = since;
    try {
      const res = await pollJob(j.id, { onProgress: (f, msg) => { if (!app.busy) app.tray.progress(f, msg); }, mine: false });
      if (!app.busy) app.tray.done(res ? `다른 계산 끝남: ${m.label || j.kind} (이 화면과 설정이 달라 결과를 쓰지 않았습니다)` : '다른 계산이 중지되었습니다');
    } catch (e) { if (!app.busy) app.tray.error('다른 계산 오류: ' + e.message); }
    return false;
  }
  const job = app.job = { cancelled: false, id: j.id };
  app.busy = 'reattach'; app.renderStage();
  app.tray.start(`이어서 받는 중: ${m.label || j.kind}`);
  if (since) app.tray.t0 = since;
  try {
    const g = m.pair || m.which === 'def' ? await grids(app) : { ref: app.cell.ref, def: null };
    await follow(app, { ...m, gA: g.ref, gB: g.def }, opts => pollJob(j.id, opts), job, true);
  } catch (e) { app.tray.error('계산 오류: ' + e.message); console.error(e); }
  app.busy = null; app.job = null; app.renderStage(); app.renderFlow();
  return true;
}

// Heat after the pump (server job 'heat'): the normal structure and, with a defect, the defect structure too.
export async function runHeat(app, dims) {
  const pair = hasDefect(app);
  if (!await precheck(app, pair)) return;
  await checkOrphans();
  const C = calcOf(app.P), job = app.job = { cancelled: false }, label = `열 계산 ${dims.toUpperCase()}${pair ? ' (정상 · 불량)' : ''}`;
  app.busy = 'heat'; app.renderStage();
  app.tray.start(label);
  const t0 = performance.now();
  try {
    const g = pair ? await grids(app) : { ref: app.cell.ref, def: null };
    const keys = { ref: heatKey(app, 'ref'), def: heatKey(app, 'def') };
    const res = await runJob({ kind: 'heat', vox: voxFile(g.ref, 'ref'), ...(pair ? { vox2: voxFile(g.def, 'def') } : {}), mats: matsCfg(app),
      settings: { ...C, heatDims: dims }, meta: { stage: 'heat', label } }, { job, onProgress: (f, m) => app.tray.progress(f, m) });
    if (res) {
      app.res3heat = { ref: decodeHeat(res.heatA, g.ref, keys.ref), def: pair ? decodeHeat(res.heatB, g.def, keys.def) : null };
      app.tray.done(`${label} 완료 · ${dur((performance.now() - t0) / 1000)}`);
    } else app.tray.done('계산을 중지했습니다');
  } catch (e) { app.tray.error('열 계산 오류: ' + e.message); console.error(e); }
  app.busy = null; app.job = null; app.renderStage(); app.renderFlow();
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
// P6: the defect under several measuring conditions (condViews.js), one pair job each
export async function runConds(app) {
  if (!hasDefect(app)) { app.tray.error('1단계 "결함 케이스"에서 불량을 먼저 만들어 주세요'); return; }
  if (!await precheck(app, true)) return;
  const I = defOf(app.P), C = calcOf(app.P), conds = parseConds(I.conds), dims = I.condDims || '1d';
  if (!conds.length) { app.tray.error('조건을 한 줄에 하나씩 넣으세요 (예: 400 400 1 0)'); return; }
  await checkOrphans();
  const job = app.job = { cancelled: false };
  app.busy = 'cond'; app.renderStage();
  app.tray.start(`측정 조건 비교 (${conds.length}개, ${dims.toUpperCase()})`);
  const rows = [];
  app.res3cond = { key: condKey(app), rows };
  try {
    const g = await grids(app);
    for (let i = 0; i < conds.length && !job.cancelled; i++) {
      const c = conds[i], msg = `${c.pump} / ${c.probe} nm, ${c.fluence} mJ/cm² (${i + 1}/${conds.length})`;
      app.tray.progress(i / conds.length, msg);
      const settings = { ...C, dims, pump: c.pump, probe: c.probe, fluence: c.fluence, spot: 0, spotX: 0, spotY: 0 };
      const res = await runJob({ kind: 'pair', vox: voxFile(g.ref, 'ref'), vox2: voxFile(g.def, 'def'), mats: matsCfg(app), settings, meta: { stage: 'cond', slot: 'cond', label: `조건 비교 ${msg}` } },
        { job, onProgress: f => app.tray.progress((i + f) / conds.length, msg) });
      if (!res) break;
      rows.push(condRow(app, c, { optA: decodeOptics(res.optA), optB: decodeOptics(res.optB), r1A: decodeRun(res.r1A), r1B: decodeRun(res.r1B), r3A: decodeRun(res.r3A), r3B: decodeRun(res.r3B) }, g));
      app.renderStage();
    }
    app.tray.done(job.cancelled ? `조건 비교 중지 · ${rows.length}개 완료` : `조건 비교 완료 · ${rows.length}개`);
  } catch (e) { app.tray.error('조건 비교 오류: ' + e.message); console.error(e); }
  app.busy = null; app.job = null; app.renderStage(); app.renderFlow();
}

export async function runSweep(app) {
  if (!hasDefect(app)) { app.tray.error('1단계 "결함 케이스"에서 불량을 먼저 만들어 주세요'); return; }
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
      const jo = judgeOpts(app, { grid: g.ref, optics: decodeOptics(res.optA) }, { grid: g.def, optics: decodeOptics(res.optB) });
      rows.push({ v, ...metrics(res.optA, res.optB, decodeRun(res.r1A), decodeRun(res.r1B), jo) });
      app.renderStage();
    }
    app.tray.done(job.cancelled ? `스윕 중지 · ${rows.length}개 완료` : `스윕 완료 · ${rows.length}개`);
  } catch (e) { app.tray.error('스윕 오류: ' + e.message); console.error(e); }
  app.busy = null; app.job = null; app.renderStage(); app.renderFlow();
}

// RCWA order advice for the cell: the orders that really leave the cell (|m| <= L / lambda in air) must all be in, and
// metal edges / high contrast want ~1.5x that plus a margin. Also flags too many orders (more than voxel columns, or
// matrices that get big) and wavelengths whose n, k come only from the rough acoustic table.
export function rcwaAdvice(app) {
  const g = app.cell?.ref;
  if (!g) return null;
  const C = calcOf(app.P), lam = Math.min(C.pump, C.probe), Lx = g.nx * g.hx, Ly = g.ny * g.hy;
  let prop = 0;                                       // propagating orders: inside the circle (m lam / Lx)^2 + (n lam / Ly)^2 <= 1
  for (let m = -Math.floor(Lx / lam); m <= Math.floor(Lx / lam); m++) for (let n = -Math.floor(Ly / lam); n <= Math.floor(Ly / lam); n++) if ((m * lam / Lx) ** 2 + (n * lam / Ly) ** 2 <= 1) prop++;
  const Mx = Math.ceil(1.5 * Lx / lam) + 2, My = Math.ceil(1.5 * Ly / lam) + 2;
  const rec = Math.min(g.nx * g.ny, Math.max(81, (2 * Mx + 1) * (2 * My + 1)));
  const warn = [];
  // cells much wider than the wavelength: local thin-film optics is the practical (and adequate) choice
  const wide = Math.min(Lx, Ly) / lam > 4 || rec > 1500;
  if (C.optMode === 'local') return { Lx, Ly, lam, prop, rec, warn, wide, local: true };
  if (C.nharm < prop) warn.push(`차수가 부족합니다. 실제로 생기는 회절 차수(${prop}개)보다 적어 반사율과 흡수가 틀립니다`);
  else if (C.nharm < rec * 0.6) warn.push('추천 차수보다 적습니다. 아래 "수렴 확인"으로 오차를 확인하세요');
  if (C.nharm > g.nx * g.ny) warn.push(`가로 복셀 수(${g.nx}×${g.ny} = ${g.nx * g.ny})보다 많습니다. 더 늘려도 정확해지지 않습니다`);
  if (C.nharm > 1500) warn.push(`차수가 많아 느리고 메모리를 많이 씁니다 (행렬 ${2 * C.nharm}×${2 * C.nharm}, 약 ${(16 * (2 * C.nharm) ** 2 * 6 / 1e9).toFixed(1)} GB)`);
  const om = app.server?.optMap || {};
  const rough = [...new Set([...g.mats, ...(app.cell.def?.mats || [])])].filter(id => !om[String(id).toLowerCase()]);
  for (const wl of new Set([C.pump, C.probe])) {
    if (wl < 150 || wl > 1700) warn.push(`${wl} nm는 광학 재료 DB의 범위(150–1700 nm)를 벗어납니다`);
    else if (rough.length && wl !== 400 && wl !== 800) warn.push(`${rough.join(', ')}: 광학 DB에 없는 재료입니다. ${wl} nm의 n, k 대신 400 nm와 800 nm 중 가까운 쪽의 값을 씁니다`);
  }
  const nl = patternedRows(g, 0);
  if (nl > 60 && !C.optGroup) warn.push(`모양이 다른 층이 ${nl}개라서 광학 계산이 오래 걸립니다. 아래 "광학 층 묶음"을 "빠르게"로 바꾸는 것을 권합니다. 빛이 강한 윗부분은 그대로 두고, 그 아래에서 모양이 비슷한 층을 묶어 계산합니다.`);
  if (wide) warn.push(`셀이 파장의 ${(Math.min(Lx, Ly) / lam).toFixed(0)}배로 넓어 RCWA 계산이 느립니다. "국소 박막 근사"를 권합니다. 홀 가장자리 근처는 덜 정확하지만 훨씬 빠릅니다. 피치가 파장보다 몇 배 크면 실제 대물렌즈는 회절된 빛도 함께 받습니다. 국소 박막 근사는 이 빛까지 포함하고, RCWA는 정반사(0차)만 계산합니다.`);
  return { Lx, Ly, lam, prop, rec, warn, wide };
}

// Convergence check: optics only, the structure shown, at three orders; R, absorption, peak temperature rise.
async function runConv(app) {
  if (!await precheck(app, whichOf(app) === 'def')) return;
  const C = calcOf(app.P), n0 = C.nharm, ns = [...new Set([Math.max(9, Math.round(n0 / 2)), n0, Math.round(n0 * 2)])];
  const which = hasDefect(app) ? whichOf(app) : 'ref';
  await checkOrphans();
  const job = app.job = { cancelled: false };
  app.busy = 'conv'; app.renderStage();
  app.tray.start(`RCWA 수렴 확인 (${ns.join(' · ')})`);
  const rows = [];
  app.res3conv = { key: hashOf([resultKey(app, which), which]), which, rows };
  try {
    const g = which === 'def' ? (await grids(app)).def : app.cell.ref;
    for (let i = 0; i < ns.length && !job.cancelled; i++) {
      const res = await runJob({ kind: 'optics', vox: voxFile(g, app.P.name), mats: matsCfg(app), settings: { ...C, nharm: ns[i], dims: '1d' }, meta: { stage: 'conv', label: `RCWA 수렴 확인 ${ns[i]}차` } },
        { job, onProgress: (f, m) => app.tray.progress((i + f) / ns.length, `${ns[i]}차 · ${m || ''}`) });
      if (!res) break;
      const o = res.optics;
      rows.push({ n: ns[i], R: o.R, Rp: o.Rprobe, A: o.absGrid, dT: o.dTmean });
      app.renderStage();
    }
    app.tray.done(job.cancelled ? '수렴 확인 중지' : '수렴 확인 완료');
  } catch (e) { app.tray.error('수렴 확인 오류: ' + e.message); console.error(e); }
  app.busy = null; app.job = null; app.renderStage(); app.renderFlow();
}
function convView(app) {
  const V = app.res3conv;
  if (!V?.rows.length) return null;
  const last = V.rows[V.rows.length - 1], pct = (a, b) => (b ? `${(100 * (a / b - 1)).toFixed(2)}%` : '—');
  const td = (x, st = '') => h('td', { class: 'mono', style: 'padding:2px 6px;' + st }, x);
  return h('div', { style: 'margin-top:6px' },
    h('table', { class: 'kvt small' },
      h('tr', {}, ...['차수', '반사율', '흡수 (격자 안)', '평균 ΔT', `가장 큰 차수와의 차이`].map(t => h('th', { style: 'text-align:left;padding:2px 6px' }, t))),
      ...V.rows.map(x => h('tr', {}, td(x.n), td(`${(100 * x.R).toFixed(2)}%`), td(`${(100 * x.A).toFixed(2)}%`), td(x.dT == null ? '—' : x.dT.toPrecision(3) + ' K'),
        td(x === last ? '기준' : `R ${pct(x.R, last.R)}, ΔT ${x.dT && last.dT ? pct(x.dT, last.dT) : '—'}`)))),
    h('div', { class: 'small muted' }, `${V.which === 'def' ? '불량' : '정상'} 구조. 차수를 늘려도 값이 1% 이내로만 변하면 지금 차수로 충분합니다.${V.key !== hashOf([resultKey(app, V.which), V.which]) ? ' (이전 설정의 결과)' : ''}`));
}

// verdict time window and normalisation (stage 3 settings, used by stages 3 and 4)
export function judgeControls(app, dnum, busy) {
  const I = defOf(app.P), R = app.res3s || {};
  const ch = echoChoices(app, R.ref || (app.cell?.ref && { grid: app.cell.ref }), R.def || (app.cell?.def && { grid: app.cell.def }));
  const set = (k, v) => { setDef(app, k, v); };
  return h('div', {},
    h('div', { class: 'field' }, h('label', { title: '불량 신호의 크기를 구할 시간 구간입니다. 측정 신호 그래프에 보라색 점선으로 표시됩니다' }, '판정 시간 구간'),
      h('select', { disabled: busy, onchange: e => set('winMode', e.target.value) },
        ...[['auto', '자동: 차이가 가장 큰 40 ps'], ['echo', '예상 메아리에 맞추기'], ['manual', '직접 정하기']].map(([k, l]) => h('option', { value: k, selected: I.winMode === k }, l)))),
    I.winMode === 'manual' ? h('div', { class: 'pair' }, dnum('winT0', '시작 (ps)', 10, '판정 구간 시작', 0), dnum('winT1', '끝 (ps)', 10, '판정 구간 끝', 0)) : null,
    I.winMode === 'echo' ? h('div', { class: 'pair' },
      h('div', { class: 'field' }, h('label', { title: '음속으로 계산한 메아리의 예상 도착 시간입니다. 측정 신호 그래프의 점선과 같습니다. 불량 구조의 메아리는 불량 구조를 계산한 뒤에 나옵니다' }, '메아리'),
        h('select', { disabled: busy, onchange: e => set('echoKey', e.target.value) },
          ...(ch.length ? ch.map(x => h('option', { value: x.key, selected: I.echoKey === x.key }, x.label)) : [h('option', {}, '계산 후 고를 수 있음')]))),
      dnum('echoHalf', '± 폭 (ps)', 5, '메아리 도착 시간의 앞뒤로 이 시간만큼을 구간으로 씁니다', 1)) : null,
    h('div', { class: 'field' }, h('label', { title: '불량 신호를 %로 나타낼 때 100%로 삼을 값입니다. 처음에 나오는 표면 신호는 구조에 따라 크기가 크게 달라집니다. 메아리의 크기를 비교하려면 "처음 N ps 빼고"를 고르세요' }, '% 기준 (100%로 삼을 정상 신호)'),
      h('select', { disabled: busy, onchange: e => set('norm', e.target.value) },
        ...[['all', '전체 (처음 표면 신호 포함)'], ['skip', '처음 N ps 빼고 (메아리 크기 기준)']].map(([k, l]) => h('option', { value: k, selected: I.norm === k }, l)))),
    I.norm === 'skip' ? dnum('normSkip', 'N (ps)', 10, '이 시간 뒤에 나오는 정상 신호의 최대값을 100%로 삼습니다', 0) : null);
}

export function status(app) {
  const R = app.res3s || {}, r = R.ref;
  if (!r) return ['stale', app.busy === 'reattach' ? '이어서 받는 중…' : '아직 계산 안 함'];
  const fresh = r.key === resultKey(app, 'ref') && (!hasDefect(app) || R.def?.key === resultKey(app, 'def'));
  const dim = r.r3 ? '3D' : r.r1 ? '1D' : '빛 흡수 · 측정 감도';
  return [fresh ? 'ok' : 'stale', `${fresh ? '' : '(이전 설정) '}${hasDefect(app) && R.def ? '정상 + 불량' : '정상'} · ${dim}${r.optics ? ` · R ${(100 * r.optics.R).toFixed(1)}%` : ''}`];
}

// The stop button of this page's job, on the stage it was started from; elsewhere a note where it runs.
const STAGE_NAME = { calc: '3단계 음향 투과', insp: '4단계 불량 검사', heat: '5단계 열', cell: '2단계', structure: '1단계' };
export function stopOrNote(app) {
  if (!app.busy) return null;
  if (app.busyFrom === app.stage) return h('button', { class: 'danger', style: 'width:100%;margin-top:6px', onclick: () => { if (app.job) { app.job.cancelled = true; app.tray.progress(0, '중지하는 중…'); } } }, '■ 계산 중지');
  return h('div', { class: 'small muted', style: 'margin-top:6px' }, `${STAGE_NAME[app.busyFrom] || '다른 단계'}에서 계산이 진행 중입니다. 중지하려면 그 단계로 가세요.`);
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
  const P = app.P, C = calcOf(P), el = document.getElementById('kLeft'), busy = !!app.busy;
  // Number fields write on every keystroke WITHOUT re-rendering this panel (a re-render on blur replaced the button
  // under the mouse, so "edit, then click" lost the click); labels and notes that depend on them refresh in place.
  const num = (get, set, k, label, step, hint, min = 0, round = false) => h('div', { class: 'field' }, h('label', { title: hint }, label),
    h('input', { type: 'number', step, min, value: get()[k],
      oninput: e => { if (e.target.value === '') return; const v = Math.max(min, round ? Math.round(+e.target.value) : +e.target.value); if (Number.isFinite(v)) { set(k, v); refresh(); } },
      onchange: e => { const v = Math.max(min, round ? Math.round(+e.target.value) : +e.target.value); if (Number.isFinite(v)) { e.target.value = v; set(k, v); refresh(); } } }));
  const cnum = (...a) => num(() => calcOf(app.P), (k, v) => setCalc(app, k, v, { rerender: false }), ...a);

  const descEl = h('div', { style: 'margin-bottom:8px' });
  const btn1 = h('button', { class: 'pri', disabled: busy, onclick: () => runCalc(app, 'run', '1d') });
  const btn3 = h('button', { disabled: busy, onclick: () => runCalc(app, 'run', '3d') });
  const estEl = h('div', { class: 'small muted', style: 'margin-top:6px' });
  const stale = h('div', { class: 'note', style: 'margin-top:8px' }, '설정을 바꾸기 전의 결과입니다. 다시 계산하세요');
  const advEl = h('div', { class: 'small', style: 'margin:-4px 0 8px' });
  const chkEl = h('div'), cellsEl = h('div');
  const refresh = () => {
    chkEl.replaceChildren(checkPanel(app, [], { busy }));
    const adv = rcwaAdvice(app);
    if (adv?.local) advEl.replaceChildren(h('div', { class: 'muted' }, `국소 박막 근사: 위치마다 그 아래의 막을 평평한 박막으로 보고 계산합니다 (셀 ${adv.Lx.toFixed(0)} × ${adv.Ly.toFixed(0)} nm, 파장 ${adv.lam} nm${adv.wide ? ', 적합' : '. 셀이 파장에 비해 좁아 홀 가장자리의 회절을 무시할 수 없습니다. RCWA를 권합니다'}). RCWA 차수는 쓰지 않습니다.`));
    else if (adv) advEl.replaceChildren(
      h('div', { class: 'muted' }, `셀 ${adv.Lx.toFixed(0)} × ${adv.Ly.toFixed(0)} nm, 짧은 파장 ${adv.lam} nm: 실제로 생기는 회절 차수 ${adv.prop}개 · 추천 약 ${adv.rec}개 `,
        calcOf(app.P).nharm !== adv.rec ? h('button', { class: 'ghost small', disabled: busy, onclick: () => setCalc(app, 'nharm', adv.rec) }, `${adv.rec} 쓰기`) : null),
      ...adv.warn.map(w => h('div', { class: 'note', style: 'margin-top:4px' }, w)),
      h('button', { class: 'ghost small', disabled: busy, style: 'margin-top:4px', title: '지금 차수의 절반, 지금 차수, 2배 차수로 광학만 계산해, 반사율과 흡수와 평균 온도 상승이 얼마나 달라지는지 비교합니다', onclick: () => runConv(app) },
        `수렴 확인 (차수 ${[...new Set([Math.max(9, Math.round(calcOf(app.P).nharm / 2)), calcOf(app.P).nharm, calcOf(app.P).nharm * 2])].join(' · ')})`),
      convView(app));
    const d = defectDef(app), est = estimates(app), pair = !!d && !d.error, tag = pair ? ': 정상 + 불량' : '';
    descEl.className = d?.error ? 'note err' : 'small muted';
    descEl.textContent = d ? d.error || `${d.desc}. 정상 구조와 불량 구조를 함께 계산합니다. 비교 결과는 4단계 "불량 검사"에 나옵니다.` : '불량 구조가 없어 정상 구조만 계산합니다. 불량은 1단계 "결함 케이스"에서 만듭니다.';
    btn1.textContent = `1D 계산 (층별 평균)${tag}${est ? ` (약 ${dur(est.t1)})` : ''}`;
    btn3.textContent = `3D 계산 (실제 형상)${tag}${est ? ` (약 ${dur(est.t3)})` : ''}`;
    cellsEl.replaceChildren(cellsButton(app, busy, est?.t1), ...(narrow(app.cell?.ref) < Infinity ? [wideButton(app, busy)] : []));
    if (est) {
      const big = est.t3 > WARN_T || est.mem3 > WARN_M;
      estEl.replaceChildren(`복셀 ${est.vox.toLocaleString()}개 · 3D 계산 ${(est.cells / 1e6).toFixed(2)}백만 복셀 × ${Math.round(est.steps).toLocaleString()} 스텝 · 3D 메모리 약 ${bytes(est.mem3)}`,
        est.layers ? h('div', {}, `예상 시간: 광학(RCWA) 약 ${dur(est.tOpt)}. 모양이 다른 층 ${est.layers}개${calcOf(app.P).optGroup ? ` (묶음, 정확히는 ${patternedRows(app.cell.ref, 0)}개)` : ''} × 차수 ${calcOf(app.P).nharm} (1D와 3D에 똑같이 걸림) · 3D 음파 약 ${dur(est.tFd)}. ${speed(app).measured ? '이 PC에서 최근 잰 속도 기준.' : '전원을 연결하지 않으면 2~3배 걸립니다.'}`) : '',
        big ? h('div', { class: 'note', style: 'margin-top:4px' }, '3D 계산이 너무 큽니다. 셀 · 복셀 단계에서 복셀(dx, dz)을 키우거나 아래의 계산 시간을 줄이세요. 1D 계산은 빠릅니다.') : '',
        app.server && !app.server.caps?.includes('numba') ? h('div', { class: 'note', style: 'margin-top:4px' }, '빠른 계산에 필요한 numba가 없어 3D 계산이 약 60배 느립니다. PHONON.bat을 다시 실행하고 설치를 묻는 질문에 Y를 입력하세요.') : '');
    }
    const shown = app.res3s?.[whichOf(app)];
    stale.hidden = !(shown && shown.key !== resultKey(app, whichOf(app)));
    app.renderFlow();
  };

  const stop = stopOrNote(app);
  el.replaceChildren(
    h('h2', {}, '음향 투과'),
    descEl,
    app.cell?.ref?.over > 0 ? h('div', { class: 'note', style: 'margin-bottom:8px' }, `윗면 아래 ${app.cell.ref.over} nm부터 계산합니다(셀 · 복셀 단계의 시작 깊이). 그 위는 두꺼운 덮개층으로 처리합니다. 그래프의 깊이와 시간은 시작 깊이를 0으로 합니다. 빛이 덮개층을 통과할 수 있는 파장을 쓰세요(Si는 약 1.1 µm 이상).`) : null,
    h('h2', {}, '측정 조건'),
    h('div', { class: 'pair' }, cnum('pump', '발생 레이저 λ (nm)', 10, '음파를 만드는 레이저 펄스(펌프, pump)입니다. 빛을 흡수한 곳이 순간적으로 뜨거워져 팽창하면서 음파가 생깁니다', 150),
      cnum('probe', '측정 레이저 λ (nm)', 10, '음파 때문에 생긴 반사율 변화를 측정하는 약한 레이저 펄스(프로브, probe)입니다. 발생 레이저보다 조금씩 늦게 쏩니다', 150)),
    h('div', { class: 'pair' }, cnum('tEnd', '계산 시간 (ps)', 50, '발생 레이저를 쏜 뒤 몇 ps까지 계산할지 정합니다. 깊이 z에서 반사된 메아리는 약 2z ÷ (6~7 nm/ps) 뒤에 돌아옵니다', 50),
      cnum('atten', '감쇠 배율', 0.1, '재료 표의 음파 감쇠(α₁₀₀)에 곱하는 배율입니다. 0이면 감쇠가 없습니다. 감쇠 값이 추정값인 재료가 많으므로, 0.3과 3으로도 계산해 결과가 얼마나 달라지는지 확인하세요')),
    cnum('fluence', '발생 레이저 펄스 에너지 밀도 (mJ/cm²)', 0.1, '펄스 하나의 에너지를 면적으로 나눈 값(플루언스)입니다. 이 값으로 실제 온도 상승을 계산합니다. 같은 값을 쓰면 파장이나 구조가 달라도 신호 크기를 비교할 수 있습니다. 피코초 초음파 장비는 보통 0.1~5 mJ/cm²를 씁니다', 0),
    h('div', { class: 'field' }, h('label', { title: '음파를 만드는 원인입니다. "열 + 전자"는 전자의 효과 두 가지를 더합니다. ① Si, poly-Si, a-Si, SiGe: 빛이 만든 전자와 정공이 결정을 수축시킵니다. Si에서는 열팽창과 반대 방향이고 400 nm에서 열팽창보다 큽니다. ② 금속: 뜨거운 전자가 열을 더 깊이 옮깁니다(Cu 약 70, Al 약 40, W 약 15, TiN 약 10 nm). "열만"은 빛을 흡수한 곳의 열팽창만 계산합니다' }, '음원'),
      h('div', { class: 'seg' }, ...[[true, '열 + 전자'], [false, '열만']].map(([v, l]) =>
        h('button', { class: (C.elec !== false) === v ? 'on' : '', disabled: busy, onclick: () => setCalc(app, 'elec', v) }, l)))),
    app.cell?.ref && Object.values(matsCfg(app)).some(m => ['si', 'sige'].includes(m.key)) ? h('div', { class: 'field' }, h('label', { title: 'Si와 SiGe는 결정 방향에 따라 강성이 달라, 옆으로 가는 음파의 속도도 다릅니다(Si 종파: <110> 9130, <100> 8430 m/s). 보통 웨이퍼에서 칩의 변은 <110> 방향입니다. 3D 계산에만 영향을 줍니다. poly-Si와 a-Si는 모든 방향의 성질이 같다고 계산합니다.' }, '구조의 x축 방향 (Si · SiGe 결정, 3D)'),
      h('div', { class: 'seg' }, ...[['110', '<110> (보통)'], ['100', '<100>']].map(([v, l]) =>
        h('button', { class: C.siCut === v ? 'on' : '', disabled: busy, onclick: () => setCalc(app, 'siCut', v) }, l)))) : null,
    h('div', { class: 'pair' }, cnum('framePs', '애니메이션 프레임 간격 (ps)', 5, '3D 음파 애니메이션을 저장하는 간격입니다. 작을수록 부드럽지만 파일이 커집니다. 계산 결과에는 영향이 없습니다', 2),
      cnum('nharm', 'RCWA 차수', 20, '광학 계산(RCWA)의 정밀도를 정하는 차수의 총 개수입니다(예: 11 × 11 = 121). 셀이 파장보다 크거나 금속이 있으면 더 많이 필요합니다. 아래의 추천 차수와 수렴 확인을 참고하세요', 1, true)),
    h('div', { class: 'field' }, h('label', { title: 'RCWA는 회절까지 정확하게 계산하지만, 셀이 파장의 몇 배를 넘으면 느립니다. 국소 박막 근사는 위치마다 평평한 박막으로 보고 계산해 빠르지만, 홀 가장자리 근처는 덜 정확합니다. 피치가 파장보다 훨씬 클 때 쓰세요' }, '광학 계산 방식'),
      h('div', { class: 'seg' }, ...[['rcwa', 'RCWA (회절 포함)'], ['local', '국소 박막 근사']].map(([k, l]) =>
        h('button', { class: C.optMode === k ? 'on' : '', disabled: busy, onclick: () => setCalc(app, 'optMode', k) }, l)))),
    C.optMode !== 'local' ? h('div', { class: 'field' }, h('label', { title: '벽이 기울어진 콘택은 깊이마다 모양이 조금씩 달라 광학 계산이 오래 걸립니다. 모양이 비슷한 이웃 층을 묶으면 빨라집니다. "빠르게"는 모양 차이가 2% 이하인 층을, "더 빠르게"는 5% 이하인 층을 묶습니다. 빛이 강한 윗부분(각각 150 nm, 200 nm)은 묶지 않습니다. 기울어진 W 콘택에서 "빠르게"는 약 4배 빨랐고, 반사율 차이는 0.1%, 흡수와 감도의 깊이 분포 차이는 3.5% 이내였습니다' }, '광학 층 묶음'),
      h('div', { class: 'seg' }, ...[[0, '정확'], ['fast', '빠르게'], ['faster', '더 빠르게']].map(([v, l]) =>
        h('button', { class: (C.optGroup || 0) === v ? 'on' : '', disabled: busy, onclick: () => setCalc(app, 'optGroup', v) }, l)))) : null,
    advEl,
    h('h3', {}, '계산'),
    chkEl, cellsEl,
    h('div', { style: 'display:grid;gap:6px' },
      h('button', { disabled: busy, onclick: () => runCalc(app, 'optics') }, `빛 흡수 · 측정 감도만 (RCWA)${hasDefect(app) ? `: ${whichOf(app) === 'def' ? '불량' : '정상'} 구조` : ''}`),
      btn1, btn3),
    stop, estEl,
    h('div', { class: 'small muted', style: 'margin-top:8px' },
      '1D는 같은 깊이의 재료를 평균해 평평한 막으로 계산합니다. 빠르지만 홀이나 콘택에서 옆으로 퍼지는 음파는 나오지 않습니다. 3D는 실제 형상 그대로 계산합니다. 3D를 고르면 1D 결과를 먼저 보여 주고 이어서 계산합니다. 불량 구조가 있으면 정상과 불량을 같은 조건으로 함께 계산해 차이를 구합니다.'),
    stale);
  refresh();
}
