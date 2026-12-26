// Application shell: project state, the four-stage flow bar, the pipeline (build -> unit cell and layers ->
// RCWA results) with cache keys per stage, and the job tray.
import ManifoldModule from '../vendor/manifold/manifold.js';
import { $, h } from './core/util.js';
import { initManifold } from './geom/studio.js';
import { buildProject, freeBuild } from './geom/build.js';
import { detectLattice, featureCenter, cellInside, repCell, makeLayers, engineModel, manualLattice, reduceBasis, regionNotes, latInfo, checkLattice } from './model/cell.js';
import { pitchLattice, sameLattice } from './model/pitch.js';
import { materialMap, materialSource, customForEngine } from './model/materials.js';
import { loadSaved, saveLocal, prepareProject, starterProject, geomKey, cellKey, calcKey, resultKey, buildKey, activeCase } from './core/state.js';
import { serverInfo, runJob, LITE_MISSING } from './api.js';
import { BLANK } from './geom/templates.js';
import * as SStructure from './ui/stageStructure.js';
import * as SCell from './ui/stageCell.js';
import * as SCalc from './ui/stageCalc.js';
import * as SInsp from './ui/stageInspect.js';
import { exploreKey } from './ui/explore.js';
import { saveResults, restoreResults, resultNames, emptyRes } from './core/results.js';

const STAGES = [
  { id: 'structure', title: '구조', mod: SStructure },
  { id: 'cell', title: '단위셀 · 층', mod: SCell },
  { id: 'calc', title: '투과 해석', mod: SCalc },
  { id: 'insp', title: '결함 검사', mod: SInsp },
];

export const app = {
  P: null, stage: 'structure', ready: false, server: null,
  build: null, buildKey: null, buildErr: null, building: false,
  cell: null, cellKey: null, cellErr: null, cellBusy: false,
  res: emptyRes(),
  busy: null, ui: {}, job: null,
};
globalThis.aosApp = app;   // for inspection from the browser console

/* ---------------- tray ---------------- */
const tray = {
  start(label, cancellable = true) {
    $('#trayState').textContent = label; $('#trayState').className = 'tray-state';
    $('#trayBar').style.width = '0%'; $('#trayCancel').hidden = !cancellable; $('#trayEta').textContent = '';
    this.t0 = performance.now();
  },
  progress(f, msg) {
    $('#trayBar').style.width = (100 * f).toFixed(1) + '%';
    const el = (performance.now() - this.t0) / 1000;
    $('#trayEta').textContent = (msg ? msg + ' · ' : '') + (f > 0.05 && f < 1 ? `남은 시간 약 ${Math.max(1, Math.round(el / f - el))}초` : `${el.toFixed(0)}초`);
  },
  done(label) { $('#trayState').textContent = label; $('#trayBar').style.width = '100%'; $('#trayCancel').hidden = true; $('#trayEta').textContent = ''; },
  error(label) { $('#trayState').textContent = label; $('#trayState').className = 'tray-state err'; $('#trayCancel').hidden = true; $('#trayEta').textContent = ''; },
};
app.tray = tray;
$('#trayCancel').onclick = () => { if (app.job) app.job.cancelled = true; };

/* ---------------- pipeline ---------------- */
let buildTimer = 0;
// kind: 'geom' (structure), 'cell' (cell / layer settings), 'calc' (optical condition), 'ui' (view only)
app.changed = (kind, opts = {}) => {
  saveLocal(app.P);
  if (kind === 'geom') { clearTimeout(buildTimer); buildTimer = setTimeout(() => app.ensureBuild(), opts.delay ?? 400); }
  renderFlow();
  if (opts.rerender !== false) renderStage();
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
      const res = await buildProject(app.P, activeCase(app.P).items, { progress: f => tray.progress(f), cancelled: () => job.cancelled || app.buildPending });
      if (res) {
        // a defect-only change keeps the unit cell; it must point at the new (same) reference geometry
        if (app.cell && app.cellKey === cellKey(app.P)) app.cell.state = res.ref[res.ref.length - 1];
        freeBuild(app.build);
        app.build = res; app.buildKey = key; app.buildErr = null;
        const n = Object.keys(res.errors).length, nd = activeCase(app.P).items.filter(d => d.on !== false).length;
        tray.done(n ? `구조 완료 · 오류 ${n}건` : `구조 완료 · ${res.ref.length}단계${nd ? ` · 결함 ${nd}개` : ''}`);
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

// The unit-cell error, if it belongs to the current structure and cell settings; any change to either retries.
app.cellFailed = () => (app.cellErr && app.cellErrKey === cellKey(app.P) ? app.cellErr : null);

// Unit cell (lattice + center) and layer rasters of the final structure.
app.ensureCell = async () => {
  const b = await app.ensureBuild();
  if (!b) return null;
  const key = cellKey(app.P);
  if (app.cell && app.cellKey === key) return app.cell;
  if (app.cellBusy) return app.cellPromise;
  app.cellBusy = true;
  tray.start('단위셀 · 층 나누는 중', false);
  renderFlow();
  app.cellPromise = (async () => {
    try {
      const st = b.ref[b.ref.length - 1], C = app.P.cell;
      const det = detectLattice(st, b.W, b.D);
      // The lattice: detected from the picture (auto; the process pitches when that finds none), the process steps'
      // pitches, or typed / picked by the user. Always the smallest cell of that lattice.
      const pit = pitchLattice(app.P), src = C.latSrc || 'auto';
      const given = (L, info, how) => {
        let [a1, a2] = L.oneD ? [L.a1, L.a2] : reduceBasis(L.a1, L.a2);
        // a rectangular cell reads as (x pitch, 0), (0, y pitch), as the detection gives it
        const ax = [a1, a2].find(v => Math.abs(v[1]) < 1e-9), ay = [a1, a2].find(v => Math.abs(v[0]) < 1e-9);
        if (!L.oneD && ax && ay) { a1 = [Math.abs(ax[0]), 0]; a2 = [0, Math.abs(ay[1])]; }
        const lat = { ...det, a1, a2, oneD: !!L.oneD, uniform: false, nonPeriodic: false, note: null, suggest: null, how };
        lat.info = info + ' · ' + latInfo(lat);
        regionNotes(lat, b.W, b.D);
        return lat;
      };
      let base = det;
      if (src === 'pitch') {
        if (pit.error) throw new Error(pit.error);
        base = given(pit, '공정 단계 피치로 정한 격자', 'pitch');
      } else if (src === 'manual') {
        // lines and spaces: one period vector, taken along x or y (its larger part); the other side is the area's
        const v = (C.v1 || []).map(Number), ln = C.latType === 'line' && v.length === 2 && v.every(isFinite) && Math.hypot(...v) > 1e-6;
        const B = C.latType === 'line' ? (ln ? (Math.abs(v[0]) >= Math.abs(v[1]) ? [[Math.abs(v[0]), 0], [0, b.D]] : [[0, Math.abs(v[1])], [-b.W, 0]]) : null) : manualLattice(C);
        // nothing valid typed yet: the detected lattice, so the picture is there to pick holes on
        base = B ? given({ a1: B[0], a2: B[1], oneD: C.latType === 'line' }, '직접 지정한 격자', 'manual')
          : { ...det, note: '직접 지정한 반복 간격이 아직 없거나 맞지 않아 자동으로 찾은 격자를 보여 줍니다 — 값을 넣거나 그림에서 홀 3개를 클릭하세요.' };
      } else if (det.nonPeriodic && !pit.error) {
        base = given(pit, '그림에서 반복을 찾지 못해 공정 단계 피치로 정한 격자', 'pitch');
      }
      let lat = base, center = C.center || featureCenter(st, b.W, b.D, base), rep = null;
      if (C.mode === 'rep' && !base.uniform && !base.oneD) {
        rep = repCell(st, b.W, b.D, center, src === 'manual' ? C : { ...C, latSrc: 'auto' }, base);
        if (rep.error) throw new Error(rep.error);
        lat = { ...det, a1: rep.a1, a2: rep.a2, nonPeriodic: false, info: rep.info, note: rep.warn, isolate: true };
        center = rep.center;
      }
      const O = [center[0] - (lat.a1[0] + lat.a2[0]) / 2, center[1] - (lat.a1[1] + lat.a2[1]) / 2];
      const cell = { ...lat, center, O, W: b.W, D: b.D, auto: !C.center, mode: rep ? 'rep' : 'auto', detected: det, repSrc: rep?.src };
      cell.inside = cellInside(cell);
      cell.pitch = pit;
      cell.pitchAgree = pit.error || det.nonPeriodic || det.uniform ? null : sameLattice(pit, det);
      cell.check = lat.uniform ? null : checkLattice(st, b.W, b.D, lat.a1, lat.a2, lat.oneD);
      const L = await makeLayers(st, b.W, b.D, cell, C, f => tray.progress(f));
      app.cell = { ...cell, L, state: st }; app.cellKey = key; app.cellErr = null;
      const nk = Object.keys(L.rasters).length;
      tray.done(`단위셀 완료 · ${L.layers.length}층 (서로 다른 단면 ${nk}개)`);
    } catch (e) { app.cellErr = e.message; app.cellErrKey = key; app.cell = null; tray.error('단위셀 오류: ' + e.message); console.error(e); }
    app.cellBusy = false;
    renderFlow(); renderStage();
    return app.cell;
  })();
  return app.cellPromise;
};

app.matMap = () => materialMap(app.P);
// Studio materials the calculation uses: those in the unit cell, and with a defect drawn everything around it. Null
// before the cell is known. A material only listed in the project needs no optical data.
app.neededMats = () => {
  if (!app.cell) return null;
  const out = new Set(Object.values(app.cell.L.rasters).flatMap(r => Object.keys(r.cov)));
  const def = app.build?.def, last = def?.states?.[def.states.length - 1];
  if (def?.boxes?.length && last) for (const s of last.solids) out.add(s.mat);
  return out;
};
app.unmapped = () => {
  const need = app.neededMats();
  return need ? Object.entries(app.matMap()).filter(([k, v]) => !v && need.has(k)).map(([k]) => k) : [];
};
// Needed materials linked automatically whose name does not say the same thing.
app.matDoubts = () => {
  const need = app.neededMats();
  return need ? app.P.materials.filter(m => need.has(m.id) && materialSource(app.P, m).doubt) : [];
};
app.model = () => { const map = app.matMap(); return { ...engineModel(app.cell, app.cell.L, map), custom: customForEngine(app.P, map) }; };

// Engine version this page needs, and job kinds newer servers announce in caps: an older server still running
// (the page files update at once, the Python server only on restart) is named as such instead of failing with a
// KeyError.
const SERVER_VERSION = 12;
const NEW_KINDS = ['dispersion', 'resonance', 'explore', 'path', 'classify'];
const OLD_SERVER = '계산 서버가 이전 버전입니다 — 서버 창(검은 창)을 닫고 OPTIC_SIMULATOR.bat를 다시 실행한 뒤 이 페이지를 새로고침하세요';

// Runs an engine job ('solve' | 'spectrum' | 'dispersion' | 'resonance' | 'converge' | 'defectgeo' | 'defect') and stores its result under app.res[kind].
app.run = async (kind, settings, label, model = null) => {
  if (app.busy) return;
  if (!app.server) { tray.error('계산 서버가 연결되지 않았습니다 — OPTIC_SIMULATOR.bat (또는 scripts/server.py)로 여세요'); return; }
  if (app.server.lite && !app.server.caps.includes(kind)) { tray.error(LITE_MISSING); return; }
  if (NEW_KINDS.includes(kind) && !app.server.caps?.includes(kind)) { tray.error(OLD_SERVER); return; }
  app.busy = kind; renderStage();
  const cell = await app.ensureCell();
  if (!cell) { app.busy = null; renderStage(); return; }
  const um = app.unmapped();
  if (um.length) {
    const names = um.map(id => app.P.materials.find(m => m.id === id)?.name || id).join(', ');
    tray.error(`광학 재료가 정해지지 않았습니다: ${names} — 단위셀 · 층 단계 오른쪽에서 고르세요`);
    app.busy = null; renderFlow(); renderStage(); return;
  }
  const job = app.job = { cancelled: false };
  tray.start(label);
  try {
    const t0 = performance.now();
    const r = await runJob(kind, model || app.model(), settings, {
      cancelled: () => job.cancelled,
      onProgress: (f, msg, partial) => { tray.progress(f, msg); if (partial?.length && kind !== 'solve') { app.res[kind] = { rows: partial, settings, partial: true }; app.res[kind + 'Key'] = resultKey(kind, app.P); if (app.stage === 'calc') SCalc.refreshLive?.(app); if (app.stage === 'insp') SInsp.refreshLive?.(app); } },
    });
    const el = (performance.now() - t0) / 1000;
    if (r) { app.res[kind] = { ...r, settings }; app.res[kind + 'Key'] = resultKey(kind, app.P); tray.done(`${{ solve: 'RCWA 계산', spectrum: '스펙트럼', dispersion: '각도 × 파장 지도', resonance: '공진 정밀화', explore: '조건 탐색', path: '빛 경로', classify: '공진 유형 판정', converge: '수렴 확인', defect: '결함 검사', defectgeo: '결함 형상', defectimg: '영상 다시 그리기' }[kind]} 완료 · ${el < 90 ? el.toFixed(1) + '초' : (el / 60).toFixed(1) + '분'}`); }
    else tray.done('계산을 중지했습니다');
  } catch (e) { tray.error('계산 오류: ' + e.message); console.error(e); }
  app.busy = null;
  renderFlow(); renderStage();
};

/* ---------------- flow bar ---------------- */
const sci0 = v => (v >= 0.01 ? v.toPrecision(3) : v.toExponential(1));
function stageStatus(id) {
  const P = app.P;
  if (id === 'structure') {
    if (app.buildErr) return ['err', '오류: ' + app.buildErr];
    if (app.building || app.buildKey !== buildKey(P)) return ['run', '계산 중…'];
    const n = Object.keys(app.build?.errors || {}).length;
    return [n ? 'err' : 'ok', `${P.name} · ${P.steps.filter(s => s.on !== false).length}단계${n ? ` · 오류 ${n}` : ''}`];
  }
  if (id === 'cell') {
    const um = app.unmapped().length;
    if (um) return ['err', `재료 ${um}개 광학상수 지정 필요`];
    if (app.cellFailed()) return ['err', '오류: ' + app.cellErr];
    if (app.cellBusy) return ['run', '계산 중…'];
    if (!app.cell || app.cellKey !== cellKey(P)) return ['stale', '계산 필요'];
    const doubts = app.matDoubts().length;
    return ['ok', `${app.cell.oneD ? '1D' : '2D'} 셀 · ${app.cell.L.layers.length}층${doubts ? ` · 재료 ${doubts}개 확인` : ''}`];
  }
  if (!app.server) return ['err', '계산 서버 연결 안 됨'];
  if (id === 'insp') {
    const d = app.res.defect;
    if (!d) return ['stale', '아직 계산 안 함'];
    const fresh = app.res.defectKey === SInsp.inspKey(P);
    const m0 = d.modes?.find(m => m.num.Iref_mean > 1e-9) || d.modes?.[0];
    return [fresh ? 'ok' : 'stale', `${fresh ? '' : '(이전 설정) '}${d.info.name}${m0 ? ` · ${m0.name} ${m0.num.contrast != null ? (100 * Math.abs(m0.num.contrast)).toFixed(2) + '%' : sci0(m0.num.Idef_max)}` : ''}`];
  }
  const s = app.res.solve;
  if (!s) return ['stale', '아직 계산 안 함'];
  const fresh = app.res.solveKey === calcKey(P);
  return [fresh ? 'ok' : 'stale', `${fresh ? '' : '(이전 설정) '}λ ${s.lam} nm · R ${(100 * s.energy.R[0]).toFixed(1)}% (s)`];
}

const ICON = {
  logo: '<svg viewBox="0 0 24 24" aria-hidden="true"><g fill="none" stroke="currentColor" stroke-width="1.8"><rect x="3" y="3" width="18" height="18" rx="3"/><circle cx="8" cy="8" r="2"/><circle cx="16" cy="8" r="2"/><circle cx="12" cy="15" r="2"/></g><path d="M12 1v4" stroke="currentColor" stroke-width="1.8" stroke-linecap="round"/></svg>',
  new: '<svg viewBox="0 0 24 24" aria-hidden="true"><path d="M6 3h8l4 4v14H6z M14 3v4h4 M12 11v6 M9 14h6" fill="none" stroke="currentColor" stroke-width="1.8" stroke-linejoin="round" stroke-linecap="round"/></svg>',
  open: '<svg viewBox="0 0 24 24" aria-hidden="true"><path d="M3 7a2 2 0 0 1 2-2h4l2 2h8a2 2 0 0 1 2 2v8a2 2 0 0 1-2 2H5a2 2 0 0 1-2-2z" fill="none" stroke="currentColor" stroke-width="1.8" stroke-linejoin="round"/></svg>',
  save: '<svg viewBox="0 0 24 24" aria-hidden="true"><path d="M5 4h11l3 3v12a1 1 0 0 1-1 1H6a1 1 0 0 1-1-1z M8 4v5h7V4 M8 20v-6h8v6" fill="none" stroke="currentColor" stroke-width="1.8" stroke-linejoin="round"/></svg>',
  auto: '<svg viewBox="0 0 24 24" aria-hidden="true"><circle cx="12" cy="12" r="8.5" fill="none" stroke="currentColor" stroke-width="1.8"/><path d="M12 3.5a8.5 8.5 0 0 1 0 17z" fill="currentColor"/></svg>',
  light: '<svg viewBox="0 0 24 24" aria-hidden="true"><circle cx="12" cy="12" r="4" fill="none" stroke="currentColor" stroke-width="1.8"/><path d="M12 2.5v2.2M12 19.3v2.2M2.5 12h2.2M19.3 12h2.2M5.3 5.3l1.6 1.6M17.1 17.1l1.6 1.6M5.3 18.7l1.6-1.6M17.1 6.9l1.6-1.6" stroke="currentColor" stroke-width="1.8" stroke-linecap="round"/></svg>',
  adv: '<svg viewBox="0 0 24 24" aria-hidden="true"><path d="M4 7h10M18 7h2M4 17h4M12 17h8" fill="none" stroke="currentColor" stroke-width="1.8" stroke-linecap="round"/><circle cx="16" cy="7" r="2" fill="none" stroke="currentColor" stroke-width="1.8"/><circle cx="10" cy="17" r="2" fill="none" stroke="currentColor" stroke-width="1.8"/></svg>',
  dark: '<svg viewBox="0 0 24 24" aria-hidden="true"><path d="M20 14.5A8 8 0 1 1 9.5 4a6.5 6.5 0 0 0 10.5 10.5z" fill="none" stroke="currentColor" stroke-width="1.8" stroke-linejoin="round"/></svg>',
};

const THEME_KEY = 'aos.theme', THEMES = { auto: '자동', light: '라이트', dark: '다크' };
let theme = (() => { try { return localStorage.getItem(THEME_KEY) || 'auto'; } catch { return 'auto'; } })();
const applyTheme = t => { if (t === 'auto') delete document.documentElement.dataset.theme; else document.documentElement.dataset.theme = t; };
applyTheme(theme);
function cycleTheme() {
  const order = ['auto', 'light', 'dark'];
  theme = order[(order.indexOf(theme) + 1) % order.length];
  try { localStorage.setItem(THEME_KEY, theme); } catch {}
  applyTheme(theme); renderFlow(); renderStage();
}
// Advanced view: expert tabs and settings (plan-view fields, diffraction orders, layer modes, factorization, the
// field model inside the defect) are hidden in the basic view; remembered in the browser.
const ADV_KEY = 'aos.adv';
app.adv = (() => { try { return localStorage.getItem(ADV_KEY) === '1'; } catch { return false; } })();
const toggleAdv = () => { app.adv = !app.adv; try { localStorage.setItem(ADV_KEY, app.adv ? '1' : '0'); } catch {} renderFlow(); renderStage(); };
const iconBtn = (icon, label, title, onclick) => h('button', { class: 'tool', title, onclick }, h('span', { class: 'ic', html: ICON[icon] }), label);

function renderFlow() {
  $('#flow').replaceChildren(
    h('div', { class: 'brand' }, h('span', { class: 'logo', html: ICON.logo }),
      h('div', {}, h('b', {}, 'optic RCWA inspect'), h('span', { class: 'proj' }, '어레이 구조 2D RCWA 투과 해석 · 결함 검사'))),
    h('nav', { class: 'steps', 'aria-label': '단계' }, ...STAGES.map((s, i) => {
      const [st, txt] = stageStatus(s.id), on = app.stage === s.id;
      const mark = on ? String(i + 1) : st === 'ok' ? '✓' : st === 'err' ? '!' : String(i + 1);
      return h('button', { class: `step st-${st}${on ? ' on' : ''}`, title: txt, 'aria-current': on ? 'step' : false,
        onclick: () => { app.stage = s.id; renderFlow(); renderStage(); } },
        h('span', { class: 'num' }, mark), h('span', { class: 'txt' }, h('b', {}, s.title), h('small', {}, txt)));
    })),
    h('div', { class: 'tools' },
      iconBtn('new', '새로 만들기', '구조와 결과를 모두 지우고 빈 구조(기판만)로 시작', newBlank),
      iconBtn('open', '열기', '프로젝트 열기: JSON 파일을 고르거나 코드를 붙여넣기 (Cell Stack Studio 프로젝트도 가능)', openDialog),
      iconBtn('save', '저장', '프로젝트를 JSON으로 저장 (구조만, 또는 계산 결과까지 모두)', saveDialog),
      iconBtn('adv', app.adv ? '고급 보기' : '기본 보기', app.adv ? '전문가용 탭·설정(평면 장 분포, 회절 차수, 층 모드, 인수분해, 결함 안의 장 모델)을 모두 보여 줍니다. 누르면 기본 보기로' : '자주 쓰는 탭·설정만 보여 줍니다. 누르면 전문가용 탭·설정까지 보이는 고급 보기로', toggleAdv),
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

/* ---------------- files ---------------- */
function saveFile() {
  const blob = new Blob([JSON.stringify(app.P, null, 1)], { type: 'application/json' });
  const a = h('a', { href: URL.createObjectURL(blob), download: (app.P.name || 'project').replace(/[\\/:*?"<>|\s]+/g, '_') + '.json' });
  document.body.append(a); a.click(); a.remove();
}
// The checks each kind of result is marked current or out of date with.
const resultChecks = P => ({ inspect: SInsp.inspKey(P), explore: exploreKey(P), result: kind => resultKey(kind, P) });
function saveAllFile() {
  if (app.busy) { tray.error('계산이 끝난 뒤에 저장하세요'); return; }
  try {
    const blob = saveResults(app, resultChecks(app.P));
    const a = h('a', { href: URL.createObjectURL(blob), download: (app.P.name || 'project').replace(/[\\/:*?"<>|\s]+/g, '_') + '_결과포함.json' });
    document.body.append(a); a.click(); a.remove();
    tray.done(`구조와 결과를 저장했습니다 · ${(blob.size / 1e6).toFixed(1)} MB`);
  } catch (e) { tray.error('결과를 저장하지 못했습니다: ' + e.message); console.error(e); }
}
// With results to keep: structure only, or everything in one file. Without any: the structure, as ever.
function saveDialog() {
  const names = resultNames(app);
  if (!names.length) { saveFile(); return; }
  const onKey = e => { if (e.key === 'Escape') close(); };
  const close = () => { bg.remove(); document.removeEventListener('keydown', onKey); };
  const bg = h('div', { class: 'modal-bg' }, h('div', { class: 'modal', role: 'dialog', 'aria-modal': 'true', 'aria-label': '프로젝트 저장', style: 'display:grid;gap:10px' },
    h('h2', { style: 'margin:0' }, '프로젝트 저장'),
    h('div', {}, h('b', {}, '구조만 저장'), h('div', { class: 'small muted' }, '구조, 재료 연결, 계산 설정. 파일이 작고 Cell Stack Studio에 붙여넣을 수도 있습니다.')),
    h('div', {}, h('b', {}, '결과까지 모두 저장'), h('div', { class: 'small muted' }, `구조와 함께 지금 있는 결과: ${names.join(', ')}. "열기"로 열면 다시 계산하지 않고 그대로 봅니다. 수십 MB가 될 수 있습니다.`)),
    h('div', { style: 'display:flex;gap:8px;justify-content:flex-end;flex-wrap:wrap' },
      h('button', { class: 'ghost', onclick: close }, '취소'),
      h('button', { class: 'ghost', onclick: () => { close(); saveFile(); } }, '구조만 저장'),
      h('button', { class: 'pri', onclick: () => { close(); saveAllFile(); } }, '결과까지 모두 저장'))));
  document.addEventListener('keydown', onKey);
  document.body.append(bg);
}
// Project JSON text -> project. Checked before anything is replaced: valid JSON that is not a project (say a saved
// result) would otherwise load as an empty structure. A BOM or a pasted code fence around the JSON is fine.
function parseProject(text) {
  const t = text.replace(/^﻿/, '').trim().replace(/^```[a-z]*\s*/i, '').replace(/\s*```$/, '');
  if (!t) throw new Error('내용이 비어 있습니다');
  let p;
  try { p = JSON.parse(t); } catch (e) { throw new Error('JSON 형식이 아닙니다 — ' + e.message); }
  if (!p || typeof p !== 'object' || !Array.isArray(p.steps) || !p.steps.length || !p.steps.every(s => typeof s?.type === 'string'))
    throw new Error('프로젝트 JSON이 아닙니다 (공정 단계 steps가 없음) — 이 프로그램이나 Cell Stack Studio에서 저장한 프로젝트를 넣으세요');
  return p;
}
let closeOpenDialog = null;
function openDialog() {
  closeOpenDialog?.();
  const msg = h('span', { class: 'small', style: 'flex:1;color:var(--bad-ink)', role: 'alert' });
  const ta = h('textarea', { 'aria-label': '프로젝트 JSON 붙여넣기', spellcheck: 'false', placeholder: '저장한 프로젝트 JSON을 붙여넣거나 파일을 고르세요', oninput: () => { msg.textContent = ''; },
    style: 'width:100%;min-height:260px;box-sizing:border-box;resize:vertical;font-family:ui-monospace,Consolas,monospace;font-size:12px;color:inherit;background:var(--surface);border:1px solid var(--line);border-radius:8px;padding:8px' });
  const onKey = e => { if (e.key === 'Escape') close(); };
  const close = () => { bg.remove(); document.removeEventListener('keydown', onKey); closeOpenDialog = null; };
  const load = () => {
    try { app.loadProject(parseProject(ta.value)); close(); }
    catch (e) { msg.textContent = '불러오지 못했습니다: ' + e.message; }
  };
  const bg = h('div', { class: 'modal-bg' }, h('div', { class: 'modal', role: 'dialog', 'aria-modal': 'true', 'aria-label': '프로젝트 열기', style: 'display:grid;gap:10px' },
    h('h2', { style: 'margin:0' }, '프로젝트 열기'),
    h('div', { class: 'small muted' }, 'Cell Stack Studio의 "저장 → JSON 복사"로 복사한 코드도 그대로 붙여넣으면 됩니다. 불러오면 지금 구조와 계산 결과가 이 프로젝트로 바뀝니다. 먼저 받아 두려면 위쪽 "저장"을 쓰세요.'),
    ta,
    h('div', { style: 'display:flex;gap:8px;align-items:center;flex-wrap:wrap' }, msg,
      h('button', { class: 'ghost', onclick: close }, '취소'),
      h('button', { class: 'ghost', onclick: () => $('#fileIn').click() }, '파일 선택…'),
      h('button', { class: 'pri', onclick: load }, '불러오기'))));
  closeOpenDialog = close;
  document.addEventListener('keydown', onKey);
  document.body.append(bg);
  ta.focus();
}
$('#fileIn').onchange = async e => {
  const f = e.target.files[0]; if (!f) return;
  try { app.loadProject(parseProject(await f.text())); closeOpenDialog?.(); }
  catch (err) { tray.error('파일을 읽을 수 없습니다: ' + err.message); }
  e.target.value = '';
};
app.loadProject = p => {
  // results saved with the project stay out of it: it is written to browser storage on every change
  const saved = p.results;
  delete p.results;
  app.P = prepareProject(p);
  app.res = emptyRes();
  app.cell = null; app.cellKey = null; app.cellErr = null;
  app.ui = { view3d: app.ui.view3d, vpEl: app.ui.vpEl };
  if (saved) restoreResults(app, saved, resultChecks(app.P));
  $('#stage').dataset.stage = '';
  app.changed('geom', { delay: 10 });
};
app.newStarter = () => app.loadProject(starterProject());
// Clears the structure, the cell settings and every result, and starts from an empty page (Si substrate only).
function newBlank() {
  if (!confirm('지금 구조와 계산 결과를 모두 지우고 빈 구조(기판만)로 시작합니다.\n저장하지 않은 내용은 사라집니다. 계속할까요?\n(필요하면 먼저 "저장"으로 프로젝트를 받아 두세요)')) return;
  app.ui.reg = null; app.ui.xz = null; app.ui.plan = null; app.ui.modeAnim = null;
  app.loadProject({ ...BLANK(), tpl: 'blank' });
  app.stage = 'structure'; renderFlow(); renderStage();
  tray.done('빈 구조로 시작했습니다 — 왼쪽 목록 아래 "+ 공정 단계 추가"로 막·패턴을 쌓으세요');
}

/* ---------------- boot ---------------- */
async function boot() {
  app.P = loadSaved();
  renderFlow();
  tray.start('형상 엔진 불러오는 중', false);
  try {
    // the single-file Lite page carries the wasm itself (window.AOS_WASM)
    const wasm = await ManifoldModule(window.AOS_WASM ? { wasmBinary: window.AOS_WASM, locateFile: f => f } : undefined);
    wasm.setup(); initManifold(wasm);
  } catch (e) { tray.error('형상 엔진을 불러오지 못했습니다: ' + (e.message || e)); console.error(e); return; }
  app.server = await serverInfo();
  app.oldServer = app.server && (!(app.server.version >= SERVER_VERSION) || app.server.codeChanged)
    ? (app.server.codeChanged ? '계산 엔진 코드가 서버를 켠 뒤에 바뀌었습니다 — 서버 창(검은 창)을 닫고 OPTIC_SIMULATOR.bat를 다시 실행한 뒤 이 페이지를 새로고침하세요 (그 전까지는 이전 코드로 계산됨)' : OLD_SERVER) : null;
  if (app.oldServer) tray.error(OLD_SERVER);
  app.ready = true;
  renderStage();
  app.ensureBuild();
}
boot();
