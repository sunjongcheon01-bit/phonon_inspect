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
import { calcOf, defOf, setCalc, setDef, defectDef, hasDefect, resultKey, speed } from './settings.js';
import { pairOf, metrics, verdict, judgeOpts, echoChoices } from './compareViews.js';
import { heatKey, decodeHeat } from './heatViews.js';
import { parseConds, condRow, condKey } from './condViews.js';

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
// optical maps + the 3D FDTD (settings.speed: compiled kernels or numpy per cell-step, ~140 B per cell). A pair
// doubles memory and takes ~2.2-2.6x the time. RCWA (1D and 3D alike): one eigen-solve per distinct patterned voxel
// row, ~0.7 s at 121 orders (measured 2026-11-28, ∝ orders^3) - a tapered contact makes every row distinct, so a
// DRAM cell with 400+ rows spends minutes here; uniform rows are free.
function patternedRows(g) {
  if (g._rows != null) return g._rows;
  const n = g.nx * g.ny, seen = new Set();
  for (let k = 0; k < g.nz; k++) {
    const r = g.ids.subarray(k * n, (k + 1) * n);
    let uni = true, hsh = 2166136261;
    for (let i = 0; i < n; i++) { if (r[i] !== r[0]) uni = false; hsh = Math.imul(hsh ^ r[i], 16777619); }
    if (!uni) seen.add(hsh);
  }
  return (g._rows = seen.size);
}
export function estimates(app) {
  const g = app.cell?.ref;
  if (!g) return null;
  const C = calcOf(app.P), pair = hasDefect(app), k = pair ? 2 : 1;
  const rows = g.nz + 3, nxy = g.nx * g.ny;
  const layers = C.optMode === 'local' ? 0 : patternedRows(g);
  const tOpt = k * layers * 0.7 * (C.nharm / 121) ** 3 * (C.pump === C.probe ? 1 : 2);
  const t1 = tOpt + k * rows * (0.004 + nxy * 0.6e-6) + 0.5 * k;
  const cells = nxy * (g.nz + Math.round(300 / g.hz) + 3);
  const vmax = Math.max(1000, ...Object.values(matsCfg(app)).map(m => (m.key && app.server?.materials[m.key]?.vL) || 0));
  const dt = 0.8 / (vmax * Math.sqrt(2 / (g.hx * 1e-9) ** 2 + 1 / (g.hz * 1e-9) ** 2));
  const steps = C.tEnd * 1e-12 / dt;
  const tFd = cells * steps * speed(app).cs * (pair ? speed(app).pair : 1), t3 = tFd + tOpt + 3 * (t1 - tOpt);
  return { pair, t1, t3, tOpt, tFd, layers, mem3: cells * 140 * k, cells, steps, vox: g.nx * g.ny * g.nz };
}
const WARN_T = 1800, WARN_M = 6e9;

// Voxel grids of the reference and the defect structure (overrides: structure variables changed, e.g. for a sweep).
export async function grids(app, overrides = {}) {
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

export async function precheck(app, needDefect) {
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
      settings: { pump: C.pump, probe: C.probe, tEnd: C.tEnd, atten: C.atten, nharm: C.nharm, fluence: C.fluence }, label };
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
    app.tray.start(`서버에서 다른 계산 진행 중 (이 화면의 구조 · 설정과 다름): ${m.label || j.kind}`, false);
    if (since) app.tray.t0 = since;
    try {
      const res = await pollJob(j.id, { onProgress: (f, msg) => { if (!app.busy) app.tray.progress(f, msg); }, mine: false });
      if (!app.busy) app.tray.done(res ? `다른 계산 끝남: ${m.label || j.kind} (이 화면과 설정이 달라 결과는 쓰지 않음)` : '다른 계산이 중지되었습니다');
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
async function runHeat(app, dims) {
  const pair = hasDefect(app);
  if (!await precheck(app, pair)) return;
  await checkOrphans();
  const C = calcOf(app.P), job = app.job = { cancelled: false }, label = `열 계산 ${dims.toUpperCase()}${pair ? ' (정상 · 결함)' : ''}`;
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
      app.ui.calcTab = 'heat';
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
async function runConds(app) {
  if (!hasDefect(app)) { app.tray.error('조건 비교는 결함을 정한 뒤에 씁니다'); return; }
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
      const c = conds[i], msg = `${c.pump} / ${c.probe} nm, ${c.fluence} mJ/cm²${c.spot ? `, 점 ${c.spot} nm` : ''} (${i + 1}/${conds.length})`;
      app.tray.progress(i / conds.length, msg);
      const settings = { ...C, dims, pump: c.pump, probe: c.probe, fluence: c.fluence, spot: c.spot, spotX: 0, spotY: 0 };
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
  const prop = (2 * Math.floor(Lx / lam) + 1) * (2 * Math.floor(Ly / lam) + 1);
  const Mx = Math.ceil(1.5 * Lx / lam) + 2, My = Math.ceil(1.5 * Ly / lam) + 2;
  const rec = Math.min(g.nx * g.ny, Math.max(81, (2 * Mx + 1) * (2 * My + 1)));
  const warn = [];
  // cells much wider than the wavelength: local thin-film optics is the practical (and adequate) choice
  const wide = Math.min(Lx, Ly) / lam > 4 || rec > 1500;
  if (C.optMode === 'local') return { Lx, Ly, lam, prop, rec, warn, wide, local: true };
  if (C.nharm < prop) warn.push(`실제로 셀 밖으로 나가는 회절 차수(${prop}개)보다 적습니다 — 반사율·흡수가 틀립니다`);
  else if (C.nharm < rec * 0.6) warn.push('추천보다 적습니다 — 아래 "수렴 확인"으로 확인하세요');
  if (C.nharm > g.nx * g.ny) warn.push(`가로 복셀 수(${g.nx}×${g.ny} = ${g.nx * g.ny})보다 많아 의미가 없습니다`);
  if (C.nharm > 1500) warn.push(`차수가 많아 느리고 메모리를 많이 씁니다 (행렬 ${2 * C.nharm}×${2 * C.nharm}, 약 ${(16 * (2 * C.nharm) ** 2 * 6 / 1e9).toFixed(1)} GB)`);
  const om = app.server?.optMap || {};
  const rough = [...new Set([...g.mats, ...(app.cell.def?.mats || [])])].filter(id => !om[String(id).toLowerCase()]);
  for (const wl of new Set([C.pump, C.probe])) {
    if (wl < 150 || wl > 1700) warn.push(`${wl} nm는 광학 재료 DB 범위(150–1700 nm) 밖입니다`);
    else if (rough.length && wl !== 400 && wl !== 800) warn.push(`${rough.join(', ')}: 광학 DB에 없어 ${wl} nm의 n, k를 가장 가까운 400 / 800 nm 값으로 씁니다`);
  }
  if (wide) warn.push(`셀이 파장의 ${(Math.min(Lx, Ly) / lam).toFixed(0)}배로 넓습니다 — RCWA는 차수가 많이 들어 느립니다. "국소 박막 근사"를 권합니다 (홀 가장자리 근처만 덜 정확). 또 RCWA 측정 신호는 정반사(0차)만 받는 것으로 계산하는데, 피치가 파장보다 몇 배 크면 실제 대물렌즈는 회절된 빛도 함께 받습니다 — 국소 박막 근사는 이것까지 받는 것으로 계산합니다.`);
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
      h('tr', {}, ...['차수', '반사율', '흡수 (격자 안)', '평균 ΔT', `최대 차수 대비`].map(t => h('th', { style: 'text-align:left;padding:2px 6px' }, t))),
      ...V.rows.map(x => h('tr', {}, td(x.n), td(`${(100 * x.R).toFixed(2)}%`), td(`${(100 * x.A).toFixed(2)}%`), td(x.dT == null ? '—' : x.dT.toPrecision(3) + ' K'),
        td(x === last ? '기준' : `R ${pct(x.R, last.R)}, ΔT ${x.dT && last.dT ? pct(x.dT, last.dT) : '—'}`)))),
    h('div', { class: 'small muted' }, `${V.which === 'def' ? '결함' : '정상'} 구조. 차수를 늘려도 값이 1% 안쪽으로 변하면 충분합니다.${V.key !== hashOf([resultKey(app, V.which), V.which]) ? ' (이전 설정의 결과)' : ''}`));
}

// verdict time window and normalisation (stage 3 settings, used by stages 3 and 4)
function judgeControls(app, dnum, busy) {
  const I = defOf(app.P), R = app.res3s || {};
  const ch = echoChoices(app, R.ref || (app.cell?.ref && { grid: app.cell.ref }), R.def || (app.cell?.def && { grid: app.cell.def }));
  const set = (k, v) => { setDef(app, k, v); };
  return h('div', {},
    h('div', { class: 'field' }, h('label', { title: '음향 판정에 쓸 차이 신호의 시간 구간. 고른 구간은 측정 신호 그래프에 보라색 점선으로 표시됩니다' }, '판정 시간 구간'),
      h('select', { disabled: busy, onchange: e => set('winMode', e.target.value) },
        ...[['auto', '자동: 차이가 가장 큰 40 ps'], ['echo', '예상 메아리에 맞추기'], ['manual', '직접 정하기']].map(([k, l]) => h('option', { value: k, selected: I.winMode === k }, l)))),
    I.winMode === 'manual' ? h('div', { class: 'pair' }, dnum('winT0', '시작 (ps)', 10, '판정 구간 시작', 0), dnum('winT1', '끝 (ps)', 10, '판정 구간 끝', 0)) : null,
    I.winMode === 'echo' ? h('div', { class: 'pair' },
      h('div', { class: 'field' }, h('label', { title: '층별 평균 음속으로 계산한 예상 메아리 도착 (측정 신호의 점선과 같음). 결함 쪽 메아리는 결함 구조를 계산해야 나옵니다' }, '메아리'),
        h('select', { disabled: busy, onchange: e => set('echoKey', e.target.value) },
          ...(ch.length ? ch.map(x => h('option', { value: x.key, selected: I.echoKey === x.key }, x.label)) : [h('option', {}, '계산 후 고를 수 있음')]))),
      dnum('echoHalf', '± 폭 (ps)', 5, '메아리 도착 시각 앞뒤로 이만큼', 1)) : null,
    h('div', { class: 'field' }, h('label', { title: '결함 신호를 무엇으로 나눠 %로 만들지. 처음 표면 신호는 구조에 따라 크기가 크게 달라, 메아리끼리 비교하려면 "처음 N ps 빼고"가 공정합니다' }, '% 기준 (정상 신호 최대)'),
      h('select', { disabled: busy, onchange: e => set('norm', e.target.value) },
        ...[['all', '전체 (처음 표면 신호 포함)'], ['skip', '처음 N ps 빼고 (메아리 크기 기준)']].map(([k, l]) => h('option', { value: k, selected: I.norm === k }, l)))),
    I.norm === 'skip' ? dnum('normSkip', 'N (ps)', 10, '이 시간 이후의 정상 신호 최대로 나눕니다', 0) : null);
}

export function status(app) {
  const p = pairOf(app);
  if (p && hasDefect(app)) {
    const v = verdict(app, p);
    const best = v.rows.find(x => (x.kind === '1d' || x.kind === '3d') && x.ok) ? '음향으로 보임' : v.rows.find(x => x.kind === 'heat' && x.ok) ? '열반사로 보임' : v.rows.find(x => x.kind === 'opt' && x.ok) ? '광학으로 보임' : '안 보임';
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
  app.runConds = () => runConds(app);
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
  const advEl = h('div', { class: 'small', style: 'margin:-4px 0 8px' }), spotEl = h('div', { class: 'small', style: 'margin:-4px 0 8px' });
  const refresh = () => {
    const adv = rcwaAdvice(app), Cs = calcOf(app.P), gc = app.cell?.ref;
    if (gc && Cs.spot > 0) {
      const L = Math.min(gc.nx * gc.hx, gc.ny * gc.hy);
      spotEl.replaceChildren(L < 1.5 * Cs.spot ? h('div', { class: 'note' }, `셀(${L.toFixed(0)} nm)이 점 지름의 1.5배보다 좁아, 점이 이웃 셀의 점과 겹칩니다 — 결과는 "점이 ${L.toFixed(0)} nm마다 반복"인 경우입니다.`)
        : h('div', { class: 'muted' }, `점 지름 ${Cs.spot} nm, 중심 (${Cs.spotX}, ${Cs.spotY}) nm — 발생 레이저 세기는 점 중심 값이 펄스 에너지 밀도, 측정은 점 안 가중 평균.`));
    } else spotEl.replaceChildren();
    if (adv?.local) advEl.replaceChildren(h('div', { class: 'muted' }, `국소 박막 근사: 가로 위치마다 아래 막들을 평평한 박막으로 계산합니다 (셀 ${adv.Lx.toFixed(0)} × ${adv.Ly.toFixed(0)} nm, 파장 ${adv.lam} nm${adv.wide ? ' — 적합' : ' — 셀이 파장에 비해 좁아 홀 가장자리 회절이 빠집니다. RCWA를 권합니다'}). RCWA 차수는 쓰지 않습니다.`));
    else if (adv) advEl.replaceChildren(
      h('div', { class: 'muted' }, `셀 ${adv.Lx.toFixed(0)} × ${adv.Ly.toFixed(0)} nm, 짧은 파장 ${adv.lam} nm: 셀 밖으로 나가는 차수 ${adv.prop}개 · 추천 약 ${adv.rec}개 `,
        calcOf(app.P).nharm !== adv.rec ? h('button', { class: 'ghost small', disabled: busy, onclick: () => setCalc(app, 'nharm', adv.rec) }, `${adv.rec} 쓰기`) : null),
      ...adv.warn.map(w => h('div', { class: 'note', style: 'margin-top:4px' }, w)),
      h('button', { class: 'ghost small', disabled: busy, style: 'margin-top:4px', title: '보고 있는 구조의 광학만 차수 3개(지금의 ½, 지금, 2배)로 계산해 반사율 · 흡수 · 평균 온도 상승이 얼마나 변하는지 봅니다', onclick: () => runConv(app) },
        `수렴 확인 (차수 ${[...new Set([Math.max(9, Math.round(calcOf(app.P).nharm / 2)), calcOf(app.P).nharm, calcOf(app.P).nharm * 2])].join(' · ')})`),
      convView(app));
    const d = defectDef(app), est = estimates(app), pair = !!d && !d.error, tag = pair ? ' — 정상 + 결함' : '';
    descEl.className = d?.error ? 'note err' : 'small muted';
    descEl.textContent = d ? d.error || d.desc : '결함 없음: 정상 구조만 계산합니다';
    btn1.textContent = `1D 계산 — 층별 평균${tag}${est ? ` (약 ${dur(est.t1)})` : ''}`;
    btn3.textContent = `3D 계산 — 실제 형상${tag}${est ? ` (약 ${dur(est.t3)})` : ''}`;
    if (est) {
      const big = est.t3 > WARN_T || est.mem3 > WARN_M;
      estEl.replaceChildren(`복셀 ${est.vox.toLocaleString()}칸 · 3D 계산 ${(est.cells / 1e6).toFixed(2)}백만 칸 × ${Math.round(est.steps).toLocaleString()} 걸음 · 3D 메모리 약 ${bytes(est.mem3)}`,
        est.layers ? h('div', {}, `시간 내역: 광학(RCWA) 약 ${dur(est.tOpt)} — 모양이 다른 층 ${est.layers}개 × 차수 ${calcOf(app.P).nharm} (1D · 3D 공통) · 3D 음파 약 ${dur(est.tFd)}. 전원을 연결하지 않으면 2~3배 걸립니다.`) : '',
        big ? h('div', { class: 'note', style: 'margin-top:4px' }, '3D가 큽니다 — 셀 · 복셀 단계에서 복셀을 키우거나(가로 dx, 깊이 dz) 계산 시간을 줄이세요. 1D는 빠릅니다.') : '',
        app.server && !app.server.caps?.includes('numba') ? h('div', { class: 'note', style: 'margin-top:4px' }, '빠른 계산 엔진(numba)이 없어 3D가 약 60배 느립니다. PHONON.bat을 다시 실행해 설치를 고르거나, 명령 창에서 "python -m pip install numba" 후 서버를 다시 켜세요.') : '');
    }
    sweepBtn.textContent = `스윕 실행 (${parseVals(defOf(app.P).sweepVals).length}개 × 약 ${dur(est?.t1 || 5)})`;
    const shown = app.res3s?.[whichOf(app)];
    stale.hidden = !(shown && shown.key !== resultKey(app, whichOf(app)));
    app.renderFlow();
  };

  const d = defectDef(app), varOpts = P.vars.map(v => h('option', { value: v.n, selected: I.varName === v.n }, `${v.n} (지금 ${v.v})`));
  const stop = busy && app.busy !== 'super' && app.busy !== 'heat4' ? h('button', { class: 'danger', style: 'width:100%;margin-top:6px', onclick: () => { if (app.job) { app.job.cancelled = true; app.tray.progress(0, '중지하는 중…'); } } }, '■ 계산 중지') : null;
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
    app.cell?.ref?.over > 0 ? h('div', { class: 'note', style: 'margin-bottom:8px' }, `깊이 창 계산: 윗면 아래 ${app.cell.ref.over} nm부터 (셀 · 복셀 단계). 그 위는 두꺼운 덮개층으로 처리하고, 그래프의 깊이 · 시간은 창 윗면 기준입니다. 덮개층이 투명한 파장(예: Si는 약 1.1 µm 이상)을 쓰세요.`) : null,
    h('h2', {}, '측정 조건'),
    h('div', { class: 'pair' }, cnum('pump', '발생 레이저 λ (nm)', 10, '음파를 만드는 레이저 펄스 (펌프, pump). 흡수된 곳이 순간적으로 데워져 팽창하면서 음파가 생깁니다', 150),
      cnum('probe', '측정 레이저 λ (nm)', 10, '시간차를 두고 쏘아 표면 반사율 변화를 읽는 약한 레이저 펄스 (프로브, probe)', 150)),
    h('div', { class: 'pair' }, cnum('tEnd', '계산 시간 (ps)', 50, '펌프 뒤 몇 ps까지 계산할지. 깊이 z의 메아리는 약 2z / (6–7 nm/ps)에 돌아옵니다', 50),
      cnum('atten', '감쇠 배율', 0.1, '재료표 α₁₀₀(100 GHz에서의 음파 감쇠)에 곱하는 배율 (0이면 무손실). SiO₂ 외 재료는 추정값이라 0.3–3으로 범위를 보세요')),
    cnum('fluence', '발생 레이저 펄스 에너지 밀도 (mJ/cm²)', 0.1, '시료 표면에 닿는 펄스 하나의 에너지 ÷ 면적 (플루언스). 흡수된 에너지 ÷ 열용량으로 실제 온도 상승을 계산하므로, 파장이나 구조가 달라도 같은 펄스 에너지 기준으로 신호 크기를 비교할 수 있습니다. 피코초 초음파 장비는 보통 0.1–5 mJ/cm²', 0),
    h('div', { class: 'pair' }, cnum('framePs', '애니메이션 프레임 간격 (ps)', 5, '3D 음파 애니메이션의 저장 간격. 작을수록 부드럽지만 저장이 커집니다 (계산 결과에는 영향 없음)', 2),
      cnum('nharm', 'RCWA 차수', 20, 'RCWA 푸리에 차수 개수 (가로 · 세로 합친 총 개수, 예: 11 × 11 = 121). 셀이 파장보다 크거나 금속이 있으면 더 필요합니다 — 아래 추천과 수렴 확인을 보세요', 1, true)),
    h('div', { class: 'field' }, h('label', { title: 'RCWA: 회절까지 정확 (셀이 파장 몇 배까지). 국소 박막 근사: 가로 위치마다 평평한 박막으로 계산, 셀 크기와 상관없이 빠름 (피치가 파장보다 훨씬 클 때, 홀 가장자리 근처는 덜 정확)' }, '광학 계산 방식'),
      h('div', { class: 'seg' }, ...[['rcwa', 'RCWA (회절 포함)'], ['local', '국소 박막 근사']].map(([k, l]) =>
        h('button', { class: C.optMode === k ? 'on' : '', disabled: busy, onclick: () => setCalc(app, 'optMode', k) }, l)))),
    advEl,
    h('h3', {}, '레이저 점 (장비)'),
    h('div', { class: 'pair' }, cnum('spotD', '점 지름 (nm, 1/e²)', 100, '장비의 발생 · 측정 레이저 점 지름 (가우시안 1/e², 둘이 같다고 봄). 장비는 보통 1–3 µm. 열 쌓임 추정, 윗면 스캔 영상, 4단계 단일 콘택이 모두 이 값을 씁니다', 100),
      h('div', { class: 'field' }, h('label', { title: '켜면 이 계산(1D · 3D)에 점을 넣습니다. 끄면 셀 전체를 고르게 비춥니다(배열 결함 판정의 기본). 계산 셀이 반복되므로 셀이 점보다 충분히 넓을 때(1.5배 이상)만 "점 하나"입니다 — 피치가 수 µm인 구조에서 Cu 위 / Si 위처럼 쏘는 자리를 고를 때 씁니다' }, '이 계산에서'),
        h('label', { class: 'small', style: 'display:inline-flex;gap:4px;align-items:center' },
          h('input', { type: 'checkbox', checked: !!C.spotOn, disabled: busy, onchange: e => setCalc(app, 'spotOn', e.target.checked) }), '점을 넣어 계산 (끄면 고른 조명)'))),
    C.spotOn ? h('div', { class: 'pair' }, cnum('spotX', '점 중심 X (nm, 셀 중심 기준)', 50, '셀 중심에서 점 중심까지', -1e6), cnum('spotY', '점 중심 Y (nm)', 50, '셀 중심에서 점 중심까지', -1e6)) : null,
    spotEl,
    d && !d.error ? h('h3', {}, '판정 기준 (가정)') : null,
    d && !d.error ? h('div', { class: 'pair' },
      dnum('noiseR', '반사율 반복성 (%)', 0.05, '정적 반사율 측정의 반복 정밀도. 이보다 3배 이상 크면 "보임"'),
      dnum('noiseA', '음향 잡음 (%)', 0.5, '측정 신호 잡음을 정상 신호 최대값에 대한 %로. 이보다 3배 이상 크면 "보임"')) : null,
    d && !d.error ? judgeControls(app, dnum, busy) : null,
    h('h3', {}, '계산'),
    h('div', { style: 'display:grid;gap:6px' },
      h('button', { disabled: busy, onclick: () => runCalc(app, 'optics') }, `빛 흡수 · 측정 감도만 (RCWA)${hasDefect(app) ? ` — ${whichOf(app) === 'def' ? '결함' : '정상'} 구조` : ''}`),
      btn1, btn3),
    stop, estEl,
    h('h3', {}, '열 (확산 · 열반사)'),
    h('div', { class: 'pair' },
      cnum('heatEnd', '계산 시간 (ns)', 0.5, '열을 몇 ns까지 계산할지. 레이저 반복 주기(80 MHz면 12.5 ns) 동안 열이 얼마나 빠지는지 봅니다', 0.01),
      cnum('rInt', '계면 열저항 (m²K/GW)', 1, '서로 다른 재료 사이 계면의 열저항 (Kapitza). 0이면 없음. 보통 1–20 (금속/유전체 ~5, 결함 · 박리 계면은 더 큼)', 0)),
    h('div', { class: 'pair' },
      h('button', { disabled: busy, onclick: () => runHeat(app, '1d') }, '열 계산 1D (빠름)'),
      h('button', { disabled: busy, onclick: () => runHeat(app, '3d') }, '열 계산 3D')),
    h('div', { class: 'small muted', style: 'margin-top:4px' }, '흡수된 발생 레이저 에너지가 퍼지고 기판으로 빠져나가는 과정, 열반사 신호(온도로 바뀌는 반사율)를 계산합니다. 결함이 있으면 정상 · 결함을 함께 계산합니다. 결과는 가운데 "열" 탭.'),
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
