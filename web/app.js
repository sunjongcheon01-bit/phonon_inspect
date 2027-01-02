// phonon_inspect application shell: 구조 -> 셀 · 복셀 -> 음향 투과 -> 불량 검사 -> 열 (stages 1-2 as in optic_RCWA_inspect).
// The structure stage IS the optical app's stage (imported read-only from /optic/), so a Studio project or an optical
// app project opens and builds identically here. The acoustic project fields live under P.phonon (ignored by Studio
// and by the optical app, so the same file opens in all three).
import ManifoldModule from '/optic/vendor/manifold/manifold.js';
import { $, h } from '/optic/web/core/util.js';
import { initManifold, isDead } from '/optic/web/geom/studio.js';
import { buildProject, freeBuild } from '/optic/web/geom/build.js';
import { detectLattice, featureCenter, manualLattice, reduceBasis, regionNotes, latInfo } from '/optic/web/model/cell.js';
import { pitchLattice } from '/optic/web/model/pitch.js';
import { prepareProject, geomKey, buildKey, activeCase } from '/optic/web/core/state.js';
import { hashOf } from '/optic/web/core/util.js';
import { BLANK } from '/optic/web/geom/templates.js';
import * as SStructure from '/optic/web/ui/stageStructure.js';
import * as SCell from './stageCell.js';
import * as SCalc from './stageCalc.js';
import * as SInsp from './stageInsp.js';
import * as SHeat from './stageHeat.js';
import { voxelize, rectCell } from './voxel.js';
import { listJobs } from './jobs.js';

const STAGES = [
  { id: 'structure', title: '구조', mod: SStructure },
  { id: 'cell', title: '셀 · 복셀', mod: SCell },
  { id: 'calc', title: '음향 투과', mod: SCalc },
  { id: 'insp', title: '불량 검사', mod: SInsp },
  { id: 'heat', title: '열', mod: SHeat },
];
const KEY = 'phonon.project.v1';
export const DEFAULT_PHONON = { cell: { mode: 'unit', dx: 5, dz: 5 }, matKey: {}, matEdit: {} };

export const app = {
  P: null, stage: 'structure', ready: false, server: null,
  build: null, buildKey: null, buildErr: null, building: false,
  cell: null, cellKey: null, cellErr: null, cellBusy: false,
  ui: {}, job: null,
};
// app.busy: the kind of job this page runs (null = none); app.busyFrom: the stage it was started from (its stop
// button is shown there only)
let busy = null;
Object.defineProperty(app, 'busy', { enumerable: true, get: () => busy, set: v => { busy = v; if (v) app.busyFrom = app.stage; } });
globalThis.phononApp = app;

const store = {
  get() { try { return localStorage.getItem(KEY); } catch { return null; } },
  set(v) { try { localStorage.setItem(KEY, v); } catch {} },
};
let areaMigrated = false;
function preparePhonon(p) {
  p = prepareProject(p);
  const d = structuredClone(DEFAULT_PHONON);
  p.phonon = { ...d, ...(p.phonon || {}), cell: { ...d.cell, ...(p.phonon?.cell || {}) } };
  // "the whole drawn area" as the cell is gone (2026-12-20): the smallest cell, the supercell in stage 4
  if (p.phonon.cell.mode === 'area') { p.phonon.cell.mode = 'unit'; areaMigrated = true; }
  return p;
}
// the lattice settings are the optical app's (P.cell: source, type, pitches, vectors, centre), shared by both apps
const latKey = C => (C ? [C.latSrc, C.latType, C.p1, C.p2, C.ang, C.v1, C.v2, C.center] : null);
export const cellKeyOf = P => hashOf([geomKey(P), P.phonon.cell, latKey(P.cell)]);

/* ---------------- tray ---------------- */
const fmtDur = s => (s < 90 ? `${Math.max(1, s).toFixed(0)}초` : s < 5400 ? `${(s / 60).toFixed(0)}분` : `${(s / 3600).toFixed(1)}시간`);
const tray = {
  start(label, cancellable = true) {
    $('#trayState').textContent = label; $('#trayState').className = 'tray-state';
    $('#trayBar').style.width = '0%'; $('#trayCancel').hidden = !cancellable; $('#trayEta').textContent = '';
    this.t0 = Date.now(); this.smp = [];
  },
  // Remaining time from the speed of the last ~2 min within the current step (the message): the steps of a run
  // (optics, 1D, 3D) take very different shares of the time, a re-attached job's page has not seen its start, and
  // a pause (PC asleep) must not count. Wall clock, so a sleep shows up as a gap between polls.
  progress(f, msg) {
    $('#trayBar').style.width = (100 * f).toFixed(1) + '%';
    const now = Date.now(), s = this.smp ??= [], last = s[s.length - 1];
    if (last && (last.m !== msg || now - last.t > 20000 || f < last.f)) s.length = 0;
    s.push({ t: now, f, m: msg });
    while (s.length > 2 && now - s[0].t > 120000) s.shift();
    const dt = (now - s[0].t) / 1000, df = f - s[0].f;
    const el = (now - (this.t0 ?? now)) / 1000;
    const eta = f < 1 && dt >= 8 && df > 0 ? `남은 시간 약 ${fmtDur((1 - f) * dt / df)} (지금 속도로)` : f < 1 ? '남은 시간 재는 중' : '';
    $('#trayEta').textContent = [msg, eta, `${fmtDur(el)} 지남`].filter(Boolean).join(' · ');
  },
  done(label) { $('#trayState').textContent = label; $('#trayBar').style.width = '100%'; $('#trayCancel').hidden = true; $('#trayEta').textContent = ''; },
  error(label) { $('#trayState').textContent = label; $('#trayState').className = 'tray-state err'; $('#trayCancel').hidden = true; $('#trayEta').textContent = ''; },
};
app.tray = tray;
$('#trayCancel').onclick = () => { if (app.job) app.job.cancelled = true; };

/* ---------------- pipeline ---------------- */
let buildTimer = 0;
// kind: 'geom' (structure), 'cell' (cell / voxel settings), 'calc', 'ui' (view only)
app.changed = (kind, opts = {}) => {
  store.set(JSON.stringify(app.P));
  if (kind === 'geom') { clearTimeout(buildTimer); buildTimer = setTimeout(() => app.ensureBuild(), opts.delay ?? 400); }
  renderFlow();
  if (opts.rerender !== false) renderStage();
};

async function loadEngine() { const w = await ManifoldModule(); w.setup(); initManifold(w); }
// Out of memory (4 GB, whatever the PC has) the geometry engine is unusable: load it afresh. Every structure made before is gone with it.
async function freshEngine() { tray.start('메모리가 부족해 구조 엔진을 다시 불러오는 중'); app.build = null; app.buildKey = null; app.cell = null; app.cellKey = null; await loadEngine(); }
// Another structure beside the one that is open (a changed variable). When it does not fit, the open one is built again before the error goes on.
app.buildOther = async (P, items) => {
  try { return await buildProject(P, items); }
  catch (e) { if (e.outOfMemory) { await freshEngine(); await app.ensureBuild(); } throw e; }
};
app.ensureBuild = async () => {
  const key = buildKey(app.P);
  if (app.build && app.buildKey === key) return app.build;
  if (app.building) { app.buildPending = true; return app.buildPromise; }
  app.building = true;
  const job = app.job = { cancelled: false };
  tray.start('구조 계산 중');
  renderFlow();
  app.buildPromise = (async () => {
    try {
      const run = stop => buildProject(app.P, activeCase(app.P).items, { progress: f => tray.progress(f), cancelled: () => job.cancelled || app.buildPending, stop });
      // out of memory: the structure before took up some too, so try the whole once more; then up to the step that did not fit
      let stop = null, full = !app.build, res;
      for (;;) {
        try { res = await run(stop); break; }
        catch (e) { if (!e.outOfMemory || stop) throw e; if (full) stop = { ...e.outOfMemory }; full = true; await freshEngine(); }
      }
      if (res) {
        freeBuild(app.build);
        app.build = res; app.buildKey = key; app.buildErr = null;
        if (app.cell) { app.cell.state = res.ref[res.ref.length - 1]; }
        const n = Object.keys(res.errors).length, nd = activeCase(app.P).items.filter(d => d.on !== false).length;
        res.stop ? tray.error(res.stop.def ? '메모리 부족 · 불량 구조를 만들지 못했습니다' : `메모리 부족 · ${res.stop.i + 1}단계에서 멈췄습니다`) : tray.done(n ? `구조 완료 · 오류 ${n}건` : `구조 완료 · ${res.ref.length}단계${nd ? ` · 불량 ${nd}개` : ''}`);
      } else tray.done('구조 계산 취소됨');
    } catch (e) {
      app.buildErr = e.message; freeBuild(app.build); app.build = null; app.buildKey = null; app.cell = null; app.cellKey = null;
      tray.error('구조 오류: ' + e.message); console.error(e);
    }
    app.building = false;
    if (app.buildPending) { app.buildPending = false; return app.ensureBuild(); }
    renderFlow(); renderStage();
    return app.build;
  })();
  return app.buildPromise;
};

app.cellFailed = () => (app.cellErr && app.cellErrKey === cellKeyOf(app.P) ? app.cellErr : null);

// the step or defect an error of the build belongs to
function errorAt(P, [id, text]) {
  const i = P.steps.findIndex(s => s.id === id), d = (P.defects?.cases || []).flatMap(c => c.items).find(q => q.id === id);
  return `${i >= 0 ? `${i + 1}단계${P.steps[i].name ? ` "${P.steps[i].name}"` : ''}` : `불량${d?.name ? ` "${d.name}"` : ''}`}: ${text}`;
}

// Calculation cell and voxel grids of the reference structure and (with an active defect case) the defect structure.
app.ensureCell = async () => {
  const b = await app.ensureBuild();
  if (!b) return null;
  const key = cellKeyOf(app.P) + '|' + app.buildKey;
  if (app.cell && app.cellKey === key) return app.cell;
  if (app.cellBusy) return app.cellPromise;
  app.cellBusy = true;
  tray.start('복셀 만드는 중', false);
  renderFlow();
  app.cellPromise = (async () => {
    try {
      if (b.stop) throw new Error('메모리가 부족해 구조를 끝까지 만들지 못했습니다. 구조 단계에서 적층 수나 영역을 줄이세요');
      const bad = Object.entries(b.errors || {})[0];
      if (bad) throw new Error(`구조에 오류가 있어 계산하지 않습니다. ${errorAt(app.P, bad)}. 구조 단계에서 고치세요`);
      const C = app.P.phonon.cell, st = b.ref[b.ref.length - 1];
      const { region, det, center, note } = chooseCell(app.P, st, b);
      const half = f => tray.progress(f);
      const win = { from: C.zFrom, to: C.zTo };
      const ref = await voxelize(st, b.W, b.D, region, C.dx, C.dz, f => half(f * (b.def ? 0.5 : 1)), win);
      let def = null;
      if (b.def) {
        const ds = b.def.states[b.def.states.length - 1];
        def = await voxelize(ds, b.W, b.D, region, C.dx, C.dz, f => half(0.5 + 0.5 * f), win);
      }
      app.cell = { ...det, center, region, note, ref, def, state: st };
      app.cellKey = key; app.cellErr = null;
      tray.done(`복셀 완료 · ${ref.nx} × ${ref.ny} × ${ref.nz}${def ? ' · 불량 구조 포함' : ''}`);
    } catch (e) {
      app.cellErr = isDead(e) ? '복셀을 만드는 중에 메모리가 부족해졌습니다. 구조 단계에서 적층 수나 영역을 줄이세요' : e.message;
      if (isDead(e)) await freshEngine();
      app.cellErrKey = cellKeyOf(app.P); app.cell = null; tray.error('복셀 오류: ' + app.cellErr); console.error(e);
    }
    app.cellBusy = false;
    renderFlow(); renderStage();
    return app.cell;
  })();
  return app.cellPromise;
};
// The calculation cell: the smallest RECTANGULAR cell of the lattice (the acoustic grid is x-y; a hexagonal lattice
// gives a cell with 2 holes), the lattice as in the optical app (P.cell.latSrc: found in the picture - the process
// pitches when that finds none -, the process pitches, or typed). Placed on the drawn defect when there is one (the
// lattice copy of the feature nearest to it), so the defect is in the cell. The whole drawn area only when nothing
// repeats (one pattern) or the film is flat.
function chooseCell(P, st, b) {
  const L = P.cell || {}, src = L.latSrc || 'auto', W = b.W, D = b.D;
  const det = detectLattice(st, W, D), notes = [];
  if (areaMigrated) notes.push('이 파일의 "그린 영역 전체" 설정은 이제 쓰지 않습니다. 가장 작은 반복 단위로 바꿔 계산합니다. 콘택 하나만 불량인 경우는 4단계 "단일 콘택"에서 계산하세요.');
  const given = (G, info, how) => {
    let [a1, a2] = G.oneD ? [G.a1, G.a2] : reduceBasis(G.a1, G.a2);
    const ax = [a1, a2].find(v => Math.abs(v[1]) < 1e-9), ay = [a1, a2].find(v => Math.abs(v[0]) < 1e-9);
    if (!G.oneD && ax && ay) { a1 = [Math.abs(ax[0]), 0]; a2 = [0, Math.abs(ay[1])]; }
    const lat = { ...det, a1, a2, oneD: !!G.oneD, uniform: false, nonPeriodic: false, note: null, suggest: null, how };
    lat.info = info + ' · ' + latInfo(lat);
    regionNotes(lat, W, D);
    return lat;
  };
  let lat = det;
  if (src === 'pitch' || (src === 'auto' && det.nonPeriodic) || src === 'manual') {
    const pit = src === 'manual' ? null : pitchLattice(P);
    const v = (L.v1 || []).map(Number), ln = L.latType === 'line' && v.length === 2 && v.every(isFinite) && Math.hypot(...v) > 1e-6;
    const B = src !== 'manual' ? null : L.latType === 'line'
      ? (ln ? (Math.abs(v[0]) >= Math.abs(v[1]) ? [[Math.abs(v[0]), 0], [0, D]] : [[0, Math.abs(v[1])], [-W, 0]]) : null) : manualLattice(L);
    if (src === 'manual' && B) lat = given({ a1: B[0], a2: B[1], oneD: L.latType === 'line' }, '직접 입력한 반복 간격', 'manual');
    else if (src === 'manual') notes.push('직접 입력한 반복 간격이 없거나 맞지 않아, 자동으로 찾은 값을 씁니다.');
    else if (!pit.error) lat = given(pit, src === 'pitch' ? '공정 단계의 피치를 씀' : '구조에서 반복 간격을 찾지 못해 공정 단계의 피치를 씀', 'pitch');
    else if (src === 'pitch') throw new Error(pit.error);
  }
  const whole = () => ({ region: { x0: 0, y0: 0, Lx: W, Ly: D, mode: 'area' }, det: { ...lat, perCell: 1 }, center: [W / 2, D / 2], note: notes.join(' · ') || null });
  if (lat.uniform || lat.nonPeriodic) return whole();
  // a 1D lattice repeats along a1 only: the cell spans the whole area across the lines
  const alongX = Math.abs(lat.a1[1]) < 1e-9, b2 = lat.oneD ? (alongX ? [0, D] : [W, 0]) : lat.a2;
  const rc = rectCell(lat.a1, b2);
  if (!rc || rc.Lx > W + 1e-6 || rc.Ly > D + 1e-6) {
    notes.push('반복 단위가 그린 영역보다 커서, 그린 영역 전체를 셀로 씁니다.');
    return whole();
  }
  const perCell = lat.oneD ? 1 : Math.max(1, Math.round(rc.Lx * rc.Ly / Math.abs(lat.a1[0] * lat.a2[1] - lat.a1[1] * lat.a2[0])));
  let center = L.center || featureCenter(st, W, D, lat);
  // the drawn defect(s): the cell goes to the lattice copy of the feature nearest to their centre
  const bx = b.def?.boxes || [];
  if (bx.length) {
    const x0 = Math.min(...bx.map(q => q[0])), x1 = Math.max(...bx.map(q => q[3])), y0 = Math.min(...bx.map(q => q[1])), y1 = Math.max(...bx.map(q => q[4]));
    const dc = [(x0 + x1) / 2, (y0 + y1) / 2], [a1, a2] = [lat.a1, b2];
    const det2 = a1[0] * a2[1] - a1[1] * a2[0], rx = dc[0] - center[0], ry = dc[1] - center[1];
    const u = (rx * a2[1] - ry * a2[0]) / det2, v = (a1[0] * ry - a1[1] * rx) / det2;
    let best = center, bd = Infinity;
    for (const i of [Math.floor(u), Math.ceil(u)]) for (const j of lat.oneD ? [0] : [Math.floor(v), Math.ceil(v)]) {
      const c = [center[0] + i * a1[0] + j * a2[0], center[1] + i * a1[1] + j * a2[1]], d = Math.hypot(c[0] - dc[0], c[1] - dc[1]);
      if (d < bd) { bd = d; best = c; }
    }
    center = best;
    if (lat.oneD) { if (alongX) center[1] = D / 2; else center[0] = W / 2; }     // the cell spans the area across the lines
    const inX = (lat.oneD && !alongX) || (x0 >= center[0] - rc.Lx / 2 - 1e-6 && x1 <= center[0] + rc.Lx / 2 + 1e-6);
    const inY = (lat.oneD && alongX) || (y0 >= center[1] - rc.Ly / 2 - 1e-6 && y1 <= center[1] + rc.Ly / 2 + 1e-6);
    if (!inX || !inY) notes.push(`불량(약 ${(x1 - x0).toFixed(0)} × ${(y1 - y0).toFixed(0)} nm)이 계산 셀(${rc.Lx.toFixed(0)} × ${rc.Ly.toFixed(0)} nm) 밖으로 나갑니다. 셀 밖의 부분은 계산에서 빠집니다. 브리지처럼 이웃 셀까지 이어지는 불량은 아직 계산할 수 없습니다.`);
  }
  // keep the cell inside the drawn area when the area does not repeat exactly (the voxels wrap into W x D)
  const x0c = center[0] - rc.Lx / 2, y0c = center[1] - rc.Ly / 2;
  if (det.regionPeriodic === false && (x0c < -1e-6 || y0c < -1e-6 || x0c + rc.Lx > W + 1e-6 || y0c + rc.Ly > D + 1e-6))
    notes.push('그린 영역의 크기가 반복 주기의 정수배가 아닙니다. 셀 안에서 구조가 어긋날 수 있으니, 영역 크기를 주기의 정수배로 맞추세요' + (lat.suggest ? ` (${lat.suggest})` : '') + '.');
  return { region: { x0: x0c, y0: y0c, Lx: rc.Lx, Ly: rc.Ly, mode: 'unit' }, det: { ...lat, perCell }, center, note: notes.join(' · ') || null };
}
app.cellFresh = () => app.cell && app.cellKey === cellKeyOf(app.P) + '|' + app.buildKey;

// Voxel grids of the structure with some variables changed (e.g. { U: 2 } or { K: 12 }), on the same calculation
// cell as the current one. withDefect: also the defect structure of the active defect case. Used by stage 3 (defect
// by a changed variable, sweeps). dz, dx: other voxels (cellCheck.js).
app.buildVariant = async (overrides, withDefect = false, dz = app.P.phonon.cell.dz, dx = app.P.phonon.cell.dx) => {
  const cell = await app.ensureCell();
  if (!cell) throw new Error('셀 · 복셀 단계를 먼저 완료해 주세요');
  const P2 = structuredClone(app.P);
  for (const [n, v] of Object.entries(overrides || {})) {
    const x = P2.vars.find(q => q.n === n);
    if (!x) throw new Error('구조 변수가 없습니다: ' + n);
    x.v = String(v);
  }
  const b = await app.buildOther(P2, withDefect ? activeCase(P2).items : []);
  if (!b) throw new Error('구조를 만들지 못했습니다');
  try {
    if (Math.abs(b.W - cell.ref.W) > 1e-6 || Math.abs(b.D - cell.ref.D) > 1e-6) throw new Error('이 변수를 바꾸면 영역 크기(W × D)가 달라져 스윕에 쓸 수 없습니다. 영역 크기를 바꾸지 않는 변수를 골라 주세요');
    const errs = Object.values(b.errors);
    if (errs.length) throw new Error('구조 오류: ' + errs[0]);
    const C = app.P.phonon.cell;
    const win = { from: C.zFrom, to: C.zTo };
    const ref = await voxelize(b.ref[b.ref.length - 1], b.W, b.D, cell.region, dx, dz, null, win);
    const def = withDefect && b.def ? await voxelize(b.def.states[b.def.states.length - 1], b.W, b.D, cell.region, dx, dz, null, win) : null;
    return { ref, def };
  } finally { freeBuild(b); }
};

/* ---------------- flow bar ---------------- */
function stageStatus(id) {
  const P = app.P;
  if (id === 'structure') {
    if (app.buildErr) return ['err', '오류: ' + app.buildErr];
    if (app.building || app.buildKey !== buildKey(P)) return ['run', '계산 중…'];
    const n = Object.keys(app.build?.errors || {}).length, nd = activeCase(P).items.filter(d => d.on !== false).length;
    return [n ? 'err' : 'ok', `${P.name} · ${P.steps.filter(s => s.on !== false).length}단계${nd ? ` · 불량 ${nd}` : ''}${n ? ` · 오류 ${n}` : ''}`];
  }
  if (id === 'cell') {
    if (app.cellFailed()) return ['err', '오류: ' + app.cellErr];
    if (app.cellBusy) return ['run', '계산 중…'];
    if (!app.cellFresh()) return ['stale', '계산 필요'];
    const miss = SCell.missingMats(app);
    if (miss.length) return ['err', `음향 물성 없는 재료 ${miss.length}개`];
    const g = app.cell.ref;
    return ['ok', `${g.nx}×${g.ny}×${g.nz} 복셀 · ${app.cell.region.mode === 'unit' ? '셀 하나' : '영역 전체'}`];
  }
  if (!app.server) return ['err', '계산 서버 연결 안 됨'];
  if (id === 'calc') return SCalc.status(app);
  if (id === 'insp') return SInsp.status(app);
  if (id === 'heat') return SHeat.status(app);
  return ['stale', '다음 단계에서 구현 (U-c)'];
}

const ICON = {
  logo: '<svg viewBox="0 0 24 24" aria-hidden="true"><g fill="none" stroke="currentColor" stroke-width="1.8" stroke-linecap="round"><path d="M3 12h3l2-6 3 12 3-9 2 5 2-2h3"/></g></svg>',
  new: '<svg viewBox="0 0 24 24" aria-hidden="true"><path d="M6 3h8l4 4v14H6z M14 3v4h4 M12 11v6 M9 14h6" fill="none" stroke="currentColor" stroke-width="1.8" stroke-linejoin="round" stroke-linecap="round"/></svg>',
  open: '<svg viewBox="0 0 24 24" aria-hidden="true"><path d="M3 7a2 2 0 0 1 2-2h4l2 2h8a2 2 0 0 1 2 2v8a2 2 0 0 1-2 2H5a2 2 0 0 1-2-2z" fill="none" stroke="currentColor" stroke-width="1.8" stroke-linejoin="round"/></svg>',
  save: '<svg viewBox="0 0 24 24" aria-hidden="true"><path d="M5 4h11l3 3v12a1 1 0 0 1-1 1H6a1 1 0 0 1-1-1z M8 4v5h7V4 M8 20v-6h8v6" fill="none" stroke="currentColor" stroke-width="1.8" stroke-linejoin="round"/></svg>',
  sample: '<svg viewBox="0 0 24 24" aria-hidden="true"><path d="M4 6h16M4 10h16M4 14h16M4 18h16" stroke="currentColor" stroke-width="1.8" stroke-linecap="round"/><rect x="9" y="4" width="6" height="10" fill="var(--surface, #fff)" stroke="currentColor" stroke-width="1.6"/></svg>',
  dark: '<svg viewBox="0 0 24 24" aria-hidden="true"><path d="M20 14.5A8 8 0 1 1 9.5 4a6.5 6.5 0 0 0 10.5 10.5z" fill="none" stroke="currentColor" stroke-width="1.8" stroke-linejoin="round"/></svg>',
  auto: '<svg viewBox="0 0 24 24" aria-hidden="true"><circle cx="12" cy="12" r="8.5" fill="none" stroke="currentColor" stroke-width="1.8"/><path d="M12 3.5a8.5 8.5 0 0 1 0 17z" fill="currentColor"/></svg>',
  light: '<svg viewBox="0 0 24 24" aria-hidden="true"><circle cx="12" cy="12" r="4" fill="none" stroke="currentColor" stroke-width="1.8"/><path d="M12 2.5v2.2M12 19.3v2.2M2.5 12h2.2M19.3 12h2.2M5.3 5.3l1.6 1.6M17.1 17.1l1.6 1.6M5.3 18.7l1.6-1.6M17.1 6.9l1.6-1.6" stroke="currentColor" stroke-width="1.8" stroke-linecap="round"/></svg>',
};
const THEME_KEY = 'phonon.theme', THEMES = { auto: '자동', light: '라이트', dark: '다크' };
let theme = (() => { try { return localStorage.getItem(THEME_KEY) || 'auto'; } catch { return 'auto'; } })();
const applyTheme = t => { if (t === 'auto') delete document.documentElement.dataset.theme; else document.documentElement.dataset.theme = t; };
applyTheme(theme);
function cycleTheme() {
  const order = ['auto', 'light', 'dark'];
  theme = order[(order.indexOf(theme) + 1) % order.length];
  try { localStorage.setItem(THEME_KEY, theme); } catch {}
  applyTheme(theme); renderFlow(); renderStage();
}
const iconBtn = (icon, label, title, onclick) => h('button', { class: 'tool', title, onclick }, h('span', { class: 'ic', html: ICON[icon] }), label);

function renderFlow() {
  $('#flow').replaceChildren(
    h('div', { class: 'brand' }, h('span', { class: 'logo', html: ICON.logo }),
      h('div', {}, h('b', {}, 'phonon inspect'), h('span', { class: 'proj' }, '피코초 레이저 초음파 불량 검사 시뮬레이터'))),
    h('nav', { class: 'steps', 'aria-label': '단계' }, ...STAGES.map((s, i) => {
      const [st, txt] = stageStatus(s.id), on = app.stage === s.id;
      const mark = on ? String(i + 1) : st === 'ok' ? '✓' : st === 'err' ? '!' : String(i + 1);
      return h('button', { class: `step st-${st}${on ? ' on' : ''}`, title: txt, 'aria-current': on ? 'step' : false,
        onclick: () => { app.stage = s.id; renderFlow(); renderStage(); } },
        h('span', { class: 'num' }, mark), h('span', { class: 'txt' }, h('b', {}, s.title), h('small', {}, txt)));
    })),
    h('div', { class: 'tools' },
      iconBtn('new', '새로 만들기', '빈 구조(기판만)로 시작', newBlank),
      iconBtn('sample', '예제', 'stair-free WL 콘택 예제 (OP / ON 30쌍) 열기', sampleDialog),
      iconBtn('open', '열기', '프로젝트 열기: Cell Stack Studio 프로젝트, optic RCWA inspect 프로젝트, 이 프로그램의 프로젝트 (파일 또는 붙여넣기)', openDialog),
      iconBtn('save', '저장', '프로젝트를 JSON으로 저장 (Studio와 광학 프로그램에서도 열림)', saveFile),
      iconBtn(theme, THEMES[theme], `화면 테마: ${THEMES[theme]}`, cycleTheme)),
  );
}

function renderStage() {
  if (!app.ready) return;
  const s = STAGES.find(x => x.id === app.stage), root = $('#stage');
  s.mod.render(app, root);
  root.dataset.stage = s.id;
}
app.renderStage = renderStage;
app.renderFlow = renderFlow;

// Long grey explanations (stages 2-5) show their first sentence only; the rest is behind "ⓘ" (click to open, the
// whole text also on hover). Applied to every view as it is drawn (a MutationObserver on the stage), never to the
// shared structure stage, notes, warnings or table cells.
const TIDY_MAX = 110;
function tidy(el) {
  if (el.dataset.tidy || el.children.length || el.closest('td, th, .note, .modal-bg') || $('#stage').dataset.stage === 'structure') return;
  const full = el.textContent.trim();
  if (full.length <= TIDY_MAX) return;
  const m = full.match(/^(.{15,110}?(?:다\.|\.)) /);
  const head = m ? m[1] : full.slice(0, 90).replace(/\s+\S*$/, '') + '…';
  if (head.length >= full.length - 10) return;
  el.dataset.tidy = '1'; el.title = full;
  const more = h('span', { style: 'cursor:pointer;color:var(--accent,#3b6fd8);margin-left:4px', title: '설명 펼치기' }, 'ⓘ');
  let open = false;
  const show = () => { el.replaceChildren(open ? full + ' ' : head + ' ', more); more.textContent = open ? '접기' : 'ⓘ'; };
  more.onclick = e => { e.stopPropagation(); open = !open; show(); };
  show();
}
const tidyAll = root => root.querySelectorAll('.small.muted, div.muted').forEach(tidy);
let tidyQueued = false;
new MutationObserver(() => {
  if (tidyQueued) return;
  tidyQueued = true;
  requestAnimationFrame(() => { tidyQueued = false; tidyAll($('#stage')); });
}).observe($('#stage'), { childList: true, subtree: true });

/* ---------------- files ---------------- */
function download(name, text) {
  const a = h('a', { href: URL.createObjectURL(new Blob([text], { type: 'application/json' })), download: name });
  document.body.append(a); a.click(); a.remove();
}
function saveFile() {
  download((app.P.name || 'project').replace(/[\\/:*?"<>|\s]+/g, '_') + '.json', JSON.stringify(app.P, null, 1));
}
function parseProject(text) {
  const t = text.replace(/^﻿/, '').trim().replace(/^```[a-z]*\s*/i, '').replace(/\s*```$/, '');
  if (!t) throw new Error('내용이 비어 있습니다');
  let p;
  try { p = JSON.parse(t); } catch (e) { throw new Error('JSON 형식이 아닙니다: ' + e.message); }
  if (!p || typeof p !== 'object' || !Array.isArray(p.steps) || !p.steps.length || !p.steps.every(s => typeof s?.type === 'string'))
    throw new Error('프로젝트 JSON이 아닙니다 (공정 단계 steps가 없음)');
  delete p.results;              // optical-app results are not used here
  return p;
}
function modal(title, body, buttons) {
  const onKey = e => { if (e.key === 'Escape') close(); };
  const close = () => { bg.remove(); document.removeEventListener('keydown', onKey); };
  const bg = h('div', { class: 'modal-bg' }, h('div', { class: 'modal', role: 'dialog', 'aria-modal': 'true', 'aria-label': title, style: 'display:grid;gap:10px' },
    h('h2', { style: 'margin:0' }, title), ...body, h('div', { style: 'display:flex;gap:8px;align-items:center;justify-content:flex-end;flex-wrap:wrap' }, ...buttons(close))));
  document.addEventListener('keydown', onKey);
  document.body.append(bg);
  return close;
}
let closeOpen = null;
function openDialog() {
  const msg = h('span', { class: 'small', style: 'flex:1;color:var(--bad-ink)', role: 'alert' });
  const ta = h('textarea', { 'aria-label': '프로젝트 JSON 붙여넣기', spellcheck: 'false', placeholder: '프로젝트 JSON을 붙여넣거나 파일을 고르세요',
    style: 'width:100%;min-height:240px;box-sizing:border-box;resize:vertical;font-family:ui-monospace,Consolas,monospace;font-size:12px;color:inherit;background:var(--surface);border:1px solid var(--line);border-radius:8px;padding:8px' });
  closeOpen = modal('프로젝트 열기', [
    h('div', { class: 'small muted' }, 'Cell Stack Studio 프로젝트, optic RCWA inspect에서 저장한 프로젝트(결과가 들어 있으면 구조만 읽음), 이 프로그램의 프로젝트를 모두 열 수 있습니다. 광학 프로그램의 "저장"으로 받은 파일을 그대로 고르면 같은 구조가 열립니다.'),
    ta], close => [msg,
    h('button', { class: 'ghost', onclick: close }, '취소'),
    h('button', { class: 'ghost', onclick: () => $('#fileIn').click() }, '파일 선택…'),
    h('button', { class: 'pri', onclick: () => { try { app.loadProject(parseProject(ta.value)); close(); } catch (e) { msg.textContent = '불러오지 못했습니다: ' + e.message; } } }, '불러오기')]);
  ta.focus();
}
$('#fileIn').onchange = async e => {
  const f = e.target.files[0]; if (!f) return;
  try { app.loadProject(parseProject(await f.text())); closeOpen?.(); }
  catch (err) { tray.error('파일을 읽을 수 없습니다: ' + err.message); }
  e.target.value = '';
};
const SAMPLES = [['stairfree_OP.json', 'Stair-free WL 콘택 · OP 30쌍 (SiO₂/poly-Si 35/35 nm, 홀 100 nm / 피치 160 nm)'],
  ['stairfree_ON.json', 'Stair-free WL 콘택 · ON 30쌍 (SiO₂/SiN 35/35 nm)']];
async function loadSample(f) {
  const r = await fetch('/studio/projects/' + f);
  app.loadProject(parseProject(await r.text()));
}
function sampleDialog() {
  modal('예제 열기', [h('div', { class: 'small muted' }, '변수 K는 콘택이 닿는 막 쌍의 번호, U는 식각되지 않고 남은 막의 수(U = 2이면 한 쌍 미식각), NX와 NY는 그릴 홀의 개수입니다. 구조 단계 오른쪽의 "변수"에서 바꿉니다.'),
    ...SAMPLES.map(([f, l]) => h('button', { style: 'text-align:left', onclick: () => { document.querySelector('.modal-bg')?.remove(); loadSample(f); } }, l))],
  close => [h('button', { class: 'ghost', onclick: close }, '닫기')]);
}
app.loadProject = p => {
  app.P = preparePhonon(p);
  app.cell = null; app.cellKey = null; app.cellErr = null; app.res3 = null; app.res3s = null; app.res3sweep = null; app.res3conv = null; app.res3cells = null; app.res3cellsX = null; app.res4 = null; app.res3heat = null; app.res4heat = null; app.res3cond = null;
  app.ui = { view3d: app.ui.view3d, vpEl: app.ui.vpEl };
  $('#stage').dataset.stage = '';
  app.changed('geom', { delay: 10 });
};
function newBlank() {
  if (!confirm('지금 구조를 지우고 빈 구조(기판만)로 시작합니다. 저장하지 않은 내용은 사라집니다. 계속할까요?')) return;
  app.loadProject({ ...BLANK(), tpl: 'blank' });
  app.stage = 'structure'; renderFlow(); renderStage();
}

/* ---------------- boot ---------------- */
async function boot() {
  let saved = null;
  try { const s = JSON.parse(store.get()); if (s?.steps) saved = s; } catch {}
  if (saved) app.P = preparePhonon(saved);
  else {
    try { app.P = preparePhonon(parseProject(await (await fetch('/studio/projects/stairfree_OP.json')).text())); }
    catch { app.P = preparePhonon({ ...BLANK(), tpl: 'blank' }); }
  }
  renderFlow();
  tray.start('구조 엔진 불러오는 중', false);
  try {
    await loadEngine();
  } catch (e) { tray.error('구조 엔진을 불러오지 못했습니다 (optic_RCWA_inspect 경로 확인): ' + (e.message || e)); console.error(e); return; }
  try { app.server = await (await fetch('/api/info')).json(); } catch { app.server = null; }
  app.ready = true;
  renderStage();
  app.ensureBuild();
  // a calculation still running on the server from before a page reload: keep watching it (the newest one; others
  // are offered for stopping when the next calculation starts)
  if (app.server?.caps?.includes('jobs')) {
    const run = (await listJobs()).filter(j => j.status === 'running' && j.meta?.stage === 3);
    if (run.length) SCalc.reattach(app, run[run.length - 1]);
  }
}
boot();
