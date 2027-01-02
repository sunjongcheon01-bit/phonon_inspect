// Stage 4 — defect inspection (불량 검사): does the defect show, and how strongly. The verdict settings (assumed noise,
// time window, normalisation), and the two cases side by side:
//   * array (배열 불량): every cell carries the defect (the stage-3 cell repeats) - the stage-3 normal + defective
//     pair, computed from here or from stage 3 (same results);
//   * single contact (단일 콘택): the stage-3 cell tiled N x N with only the centre cell defective (server job 'super',
//     phonon/supercell.py: unit-cell optics tiled, 3D normal + defect in lockstep).
//       - uniform illumination (default): the supercell result times N^2 is the strength of ONE defective cell;
//         compared with the array result it shows how much the defects interact (multiple scattering; ~4 % for OP
//         unetch). Under a Gaussian spot of size d (1/e^2 diameter) the single contact is that strength times the
//         centre cell's share of the spot, 16 A / (pi d^2), relative to the normal signal under the same spot.
//       - spot inside the supercell ('direct'): the Gaussian pump / probe are put on the supercell itself; meaningful
//         only when the supercell is wider than the spot (else the spot and the defect repeat every L = N * cell).
// Also the scan image (C-scan), the defect sweep (1D, a structure variable or the attenuation) and the measuring
// condition comparison (P6). The spot 지름 is set here only.
import { h, hashOf } from '/optic/web/core/util.js';
import { lineChart, SERIES } from '/optic/web/ui/plot.js';
import { pairOf, verdict, verdictView as arrayVerdict, sweepView, metrics, grade, judgeOpts, needTxt } from './compareViews.js';
import { animView } from './calcViews.js';
import { calcOf, defOf, setDef, defectDef, hasDefect, resultKey, speed } from './settings.js';
import { estimates, grids, precheck, matsCfg, runCalc, runSweep, runConds, judgeControls, parseVals, stopOrNote, refreshSpeed } from './stageCalc.js';
import { condView } from './condViews.js';
import { voxFile } from './voxel.js';
import { runJob, decodeRun, decodeOptics, checkOrphans } from './jobs.js';
import { download, csvColumns, dlButton, fileBase } from './export.js';
import { decodeHeat } from './heatViews.js';
import { topView, cscanSpot } from './topViews.js';
import { checkPanel } from './checks.js';

const singleOf = P => {
  const s = (P.phonon.single ??= {});
  for (const [k, v] of Object.entries({ tiles: 5, offX: 0, offY: 0, direct: false, superEnd: 0, cut: false, cutMargin: 300 })) if (s[k] === undefined) s[k] = v;
  s.spot = calcOf(P).spotD;                     // the spot 지름 (stored with the measuring condition; set in this stage)
  if (s.tiles % 2 === 0) s.tiles += 1;           // odd: the defect sits in the middle
  return s;
};
const nOdd = x => { const n = Math.max(3, Math.ceil(x)); return n % 2 ? n : n + 1; };
const dur = s => (s < 90 ? `${Math.max(1, s).toFixed(0)}초` : s < 5400 ? `${(s / 60).toFixed(0)}분` : `${(s / 3600).toFixed(1)}시간`);
const bytes = b => (b < 1e9 ? `${(b / 1e6).toFixed(0)} MB` : `${(b / 1e9).toFixed(1)} GB`);

// area of the calculation cell (nm²): one defect per cell in stage 3
const cellArea = app => { const g = app.cell?.ref; return g ? g.nx * g.hx * g.ny * g.hy : null; };
// the defective cell's share of the reference signal under a Gaussian spot (pump x probe at the defect, offset r)
const share = (d, A, r = 0) => Math.min(1, 16 * A / (Math.PI * d * d)) * Math.exp(-16 * r * r / (d * d));
const superKey = (app, S) => hashOf([resultKey(app, 'def'), S.tiles, S.direct ? [S.spot, S.offX, S.offY] : null, S.superEnd || 0, !!S.cut]);

// Mirror symmetry the server can use (supercell.mirror_axes): the unit cells (normal and defective) mirror-symmetric
// about their centre with an even voxel count in that direction, and the spot (when put on the supercell) on the
// defect. The server also checks the optical maps and falls back to the full supercell when they are not symmetric.
function symAxes(app, S) {
  const A = app.cell?.ref, B = app.cell?.def;
  if (!A || !B || !app.server?.caps?.includes('numba')) return [false, false];
  const sym = (g, ax) => {
    const { nx, ny, nz, ids } = g, n = ax === 'x' ? nx : ny;
    if (n % 2) return false;
    for (let k = 0; k < nz; k++) for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) {
      const i2 = ax === 'x' ? nx - 1 - i : i, j2 = ax === 'x' ? j : ny - 1 - j;
      if (ids[(k * ny + j) * nx + i] !== ids[(k * ny + j2) * nx + i2]) return false;
    }
    return true;
  };
  const key = `${app.cellKey}|${!!B}`;
  if (app._sym?.key !== key) app._sym = { key, x: sym(A, 'x') && sym(B, 'x'), y: sym(A, 'y') && sym(B, 'y') };
  const off = S.direct && (S.offX || S.offY);
  return [app._sym.x && !(S.direct && S.offX), app._sym.y && !(S.direct && S.offY)].map(v => v && !off);
}
function cost(app, S) {
  const e = estimates(app);
  if (!e) return null;
  // uniform illumination: the reference is the unit cell (1 + N^2 cells instead of 2 N^2); a shorter time scales the
  // steps; mirror symmetry computes the supercell(s) on 1/2 or 1/4
  const n2 = S.tiles * S.tiles, sp = speed(app), C = calcOf(app.P), fT = S.superEnd > 0 ? S.superEnd / C.tEnd : 1;
  const [sx, sy] = symAxes(app, S), f = (sx ? 0.5 : 1) * (sy ? 0.5 : 1);
  const k = S.direct ? 2 * n2 * f : n2 * f + 1;
  // the unit-cell optics are reused from stage 3 when it was computed with the same settings (phonon/cache.py)
  const optReused = !!pairOf(app)?.fresh;
  return { t: e.cells * k * e.steps * fT * sp.cs * (sp.pair / 2) + (optReused ? 0 : e.tOpt) + 10, mem: e.cells * k * 170, cells: e.cells * n2, sym: [sx, sy], optReused };
}

// tiled voxel grid (for the structure overlay of the animation): centre cell from `def`
function tileGrid(ref, def, N) {
  const mats = [...ref.mats], lut = new Uint8Array(def.mats.length + 1);
  def.mats.forEach((m, i) => { if (!mats.includes(m)) mats.push(m); lut[i + 1] = mats.indexOf(m) + 1; });
  const { nx, ny, nz } = ref, NX = N * nx, NY = N * ny, ids = new Uint8Array(nz * NY * NX), c = Math.floor(N / 2);
  for (let k = 0; k < nz; k++) for (let J = 0; J < NY; J++) for (let I = 0; I < NX; I++) {
    const j = J % ny, i = I % nx, centre = Math.floor(J / ny) === c && Math.floor(I / nx) === c;
    ids[(k * NY + J) * NX + I] = centre ? lut[def.ids[(k * ny + j) * nx + i]] : ref.ids[(k * ny + j) * nx + i];
  }
  return { ...ref, nx: NX, ny: NY, ids, mats, W: ref.W * N, D: ref.D * N };
}

async function runSuper(app) {
  if (!hasDefect(app)) { app.tray.error('1단계 결함 케이스에서 불량을 먼저 그리세요'); return; }
  if (!await precheck(app, true)) return;
  const S = singleOf(app.P), C = calcOf(app.P), c = cost(app, S);
  if (c && (c.t > 1800 || c.mem > 6e9) && !confirm(`슈퍼셀 ${S.tiles} × ${S.tiles} 계산이 큽니다. 예상 시간 약 ${dur(c.t)}, 메모리 약 ${bytes(c.mem)}.\nN을 줄이거나 셀 · 복셀 단계에서 가로 복셀(dx)을 키우면 빨라집니다. 그래도 시작할까요?`)) return;
  await checkOrphans();
  const job = app.job = { cancelled: false }, key = superKey(app, S), N = S.tiles;
  app.busy = 'super'; app.renderStage();
  app.tray.start(`슈퍼셀 ${N} × ${N} 3D (정상 · 가운데 불량)`);
  const t0 = performance.now();
  try {
    const g = await grids(app);
    const put = res => {
      app.res4 = { key, N, direct: S.direct, spot: S.spot, off: [S.offX, S.offY], desc: defectDef(app)?.desc, info: res.info,
        optA: decodeOptics(res.optA), optB: decodeOptics(res.optB), r3A: decodeRun(res.r3A), r3B: decodeRun(res.r3B), store: res.store || null,
        gridB: app.res4?.key === key && app.res4.gridB ? app.res4.gridB : tileGrid(g.ref, g.def, N) };
      app.renderStage(); app.renderFlow();
    };
    const res = await runJob({ kind: 'super', vox: voxFile(g.ref, 'ref'), vox2: voxFile(g.def, 'def'), mats: matsCfg(app),
      settings: { ...C, N, spot: S.direct ? S.spot : 0, offX: S.offX, offY: S.offY, superEnd: S.superEnd, cut: S.cut }, meta: { stage: 4, label: `슈퍼셀 ${N} × ${N}` } },
    { job, onProgress: (f, m) => app.tray.progress(f, m), onPartial: p => { if (p.r3A) put(p); } });
    if (res) { put(res); app.tray.done(`슈퍼셀 ${N} × ${N} 완료 · ${dur((performance.now() - t0) / 1000)}`); }
    else app.tray.done('계산을 중지했습니다');
  } catch (e) { app.tray.error('슈퍼셀 계산 오류: ' + e.message); console.error(e); }
  refreshSpeed(app);
  app.busy = null; app.job = null; app.renderStage(); app.renderFlow();
}

// heat of the supercell (server job 'heat' with N): reference and centre-defect supercells, 3D
const heatKey4 = (app, S) => { const C = calcOf(app.P); return hashOf([superKey(app, S), C.heatEnd, C.rInt]); };
async function runSuperHeat(app) {
  if (!hasDefect(app)) { app.tray.error('1단계 결함 케이스에서 불량을 먼저 그리세요'); return; }
  if (!await precheck(app, true)) return;
  await checkOrphans();
  const S = singleOf(app.P), C = calcOf(app.P), N = S.tiles, job = app.job = { cancelled: false }, key = heatKey4(app, S);
  app.busy = 'heat4'; app.renderStage();
  app.tray.start(`슈퍼셀 ${N} × ${N} 열 계산 (3D)`);
  const t0 = performance.now();
  try {
    const g = await grids(app);
    const res = await runJob({ kind: 'heat', vox: voxFile(g.ref, 'ref'), vox2: voxFile(g.def, 'def'), mats: matsCfg(app),
      settings: { ...C, heatDims: '3d', N, superSpot: S.direct ? S.spot : 0, offX: S.offX, offY: S.offY }, meta: { stage: 'heat4', label: `슈퍼셀 ${N} × ${N} 열` } },
    { job, onProgress: (f, m) => app.tray.progress(f, m) });
    if (res) {
      app.res4heat = { key, N, direct: S.direct, A: decodeHeat(res.heatA, null, key), B: decodeHeat(res.heatB, null, key) };
      app.tray.done(`슈퍼셀 열 계산 완료 · ${dur((performance.now() - t0) / 1000)}`);
    } else app.tray.done('계산을 중지했습니다');
  } catch (e) { app.tray.error('슈퍼셀 열 계산 오류: ' + e.message); console.error(e); }
  refreshSpeed(app);
  app.busy = null; app.job = null; app.renderStage(); app.renderFlow();
}
const heatDiff = (A, B, k = 1) => { let pk = 0, d = 0, ti = 0; for (let i = 1; i < A.dR.length; i++) { pk = Math.max(pk, Math.abs(A.dR[i])); const x = Math.abs(B.dR[i] - A.dR[i]) * k; if (x > d) { d = x; ti = i; } } return { pk, d, t: A.t[ti] }; };

// all the numbers of the verdict
function analysis(app) {
  const S = singleOf(app.P), I = defOf(app.P), A = cellArea(app), p = pairOf(app), r = app.res4;
  const arr = p ? verdict(app, p) : null;
  const arrAc = arr ? (arr.m3?.ac ?? arr.m1.ac) : null, arrDim = arr?.m3 ? '3D' : '1D', arrOpt = arr?.m1.dR ?? null;
  const out = { S, I, A, p, r, arrAc, arrDim, arrOpt, rows: [] };
  if (!A) return out;
  const roff = Math.hypot(S.offX, S.offY), sh = share(S.spot, A, roff);
  out.sh = sh;
  const row = (name, val, noise, note) => out.rows.push({ name, val, noise, note, g: grade(val, noise) });
  if (arrOpt != null) row('광학: 반사율 변화 (배열 결과 × spot 안 불량 비율)', arrOpt * sh, I.noiseR, '슈퍼셀의 광학은 따로 계산하지 않고, 배열 결과에서 비례로 추정했습니다');
  if (arrAc != null) row(`음향(추정): 배열(${arrDim}) × spot 안 불량 비율`, arrAc * sh, I.noiseA, `배열 ${arrAc.toPrecision(3)}% × ${(100 * sh).toPrecision(2)}%`);
  if (r) {
    const jo = judgeOpts(app, p?.A || { grid: app.cell?.ref }, p?.B || (app.cell?.def && { grid: app.cell.def }));
    const m = metrics(null, null, r.r3A, r.r3B, jo);
    out.jo = jo;
    out.mSuper = m;
    if (r.direct) row(`음향 슈퍼셀 ${r.N} × ${r.N}, spot 직접 넣기 (${r.spot} nm)`, m.ac, I.noiseA, `판정 구간 ${m.tWin[0].toFixed(0)}–${m.tWin[1].toFixed(0)} ps · spot과 불량이 ${r.info.L[0].toFixed(0)} nm마다 반복됨`);
    else {
      out.per = m.ac * r.N * r.N;
      out.corr = arrAc && arr?.m3 ? out.per / arrAc : null;
      row(`음향 슈퍼셀 ${r.N} × ${r.N}: 콘택 1개의 신호 × spot 안 불량 비율`, out.per * sh, I.noiseA,
        `판정 구간 ${m.tWin[0].toFixed(0)}–${m.tWin[1].toFixed(0)} ps · 슈퍼셀 차이 ${m.ac.toPrecision(3)}% × ${r.N * r.N} = 콘택 1개의 신호 ${out.per.toPrecision(3)}%${out.corr ? ` (배열 3D 대비 ×${out.corr.toFixed(3)})` : ''}`);
    }
  }
  const HR = app.res4heat;
  if (HR?.A && HR?.B) {
    const x = heatDiff(HR.A, HR.B, HR.direct ? 1 : HR.N * HR.N), val = x.pk ? 100 * x.d / x.pk * (HR.direct ? 1 : sh) : 0;
    row(`열반사 슈퍼셀 ${HR.N} × ${HR.N}${HR.direct ? ', spot 직접 넣기' : ': 콘택 1개의 신호 × spot 안 불량 비율'}`, val, I.noiseA,
      `최대 차이 ${x.t < 1000 ? x.t.toFixed(0) + ' ps' : (x.t / 1000).toFixed(2) + ' ns'}${HR.key !== heatKey4(app, S) ? ' (이전 설정)' : ''}`);
  } else {
    const H3 = app.res3heat;
    if (H3?.ref && H3?.def) { const x = heatDiff(H3.ref, H3.def); row(`열반사(추정): 배열(${H3.ref.dims.toUpperCase()}) × spot 안 불량 비율`, x.pk ? 100 * x.d / x.pk * sh : 0, I.noiseA, '5단계 열 계산에서'); }
  }
  return out;
}

export function status(app) {
  if (!hasDefect(app)) return ['stale', '불량 구조 없음 (1단계 결함 케이스)'];
  const p = pairOf(app), a = analysis(app);
  const parts = [];
  const pct = v => (v == null ? '—' : v < 0.01 ? v.toExponential(1) : v >= 10 ? v.toFixed(0) : v.toPrecision(2)) + '%';
  if (p) {     // the numbers, no grade (2026-12-20): the acoustic difference of the array (3D when computed)
    const v = verdict(app, p), ac = v.rows.find(x => x.kind === '3d') || v.rows.find(x => x.kind === '1d');
    if (ac) parts.push(`배열 음향 차이 ${pct(ac.val)}`);
  }
  if (a.rows.length) {
    const ac = a.rows.filter(x => x.name.startsWith('음향')), x = ac[ac.length - 1] || a.rows[a.rows.length - 1];
    parts.push(`단일 콘택 ${pct(x.val)}${a.r ? '' : ' (추정)'}`);
  }
  if (!parts.length) return ['stale', '3단계 계산 필요'];
  const fresh = (!p || p.fresh) && (!a.r || a.r.key === superKey(app, a.S));
  return [fresh ? 'ok' : 'stale', `${fresh ? '' : '(이전 설정) '}${parts.join(' · ')}`];
}

export function render(app, root) {
  if (root.dataset.stage !== 'insp') {
    root.dataset.stage = 'insp';
    root.replaceChildren(h('div', { class: 'grid3', style: 'grid-template-columns:300px minmax(0,1fr)' },
      h('div', { class: 'pane left', id: 'iLeft', style: 'padding:12px' }),
      h('div', { class: 'center', id: 'iCenter' })));
  }
  if (!app.cellFresh() && !app.cellBusy && !app.cellFailed()) app.ensureCell();
  app.runConds = () => runConds(app);
  renderLeft(app); renderCenter(app);
}

function renderLeft(app) {
  const el = document.getElementById('iLeft'), S = singleOf(app.P), I = defOf(app.P), P = app.P, busy = !!app.busy, d = defectDef(app), ok = hasDefect(app);
  const costEl = h('div', { class: 'small muted', style: 'margin-top:6px' }), btn = h('button', { class: 'pri', disabled: busy || !ok, style: 'width:100%', onclick: () => runSuper(app) });
  const sweepBtn = h('button', { disabled: busy || !ok, style: 'width:100%', onclick: () => runSweep(app) });
  const chkEl = h('div');
  const refresh = () => {
    const S = singleOf(app.P), c = cost(app, S), A = cellArea(app), g0 = app.cell?.ref, L = g0 ? Math.min(g0.nx * g0.hx, g0.ny * g0.hy) * S.tiles : null, e = estimates(app);
    chkEl.replaceChildren(checkPanel(app, !ok || !S.direct ? [] : [L && L < 1.5 * S.spot
      ? { lv: 'warn', area: '슈퍼셀', text: `슈퍼셀 폭 약 ${L.toFixed(0)} nm < spot 지름 ${S.spot} nm의 1.5배. spot이 이웃 슈퍼셀까지 닿습니다`, fix: [`${nOdd(1.5 * S.spot * S.tiles / L)} × ${nOdd(1.5 * S.spot * S.tiles / L)}로`, () => { singleOf(app.P).tiles = nOdd(1.5 * S.spot * S.tiles / L); app.changed('single'); }] }
      : L ? { lv: 'ok', area: '슈퍼셀', text: `슈퍼셀 폭 약 ${L.toFixed(0)} nm ≥ spot 지름의 1.5배` } : null].filter(Boolean), { busy }));
    btn.textContent = `슈퍼셀 ${S.tiles} × ${S.tiles} 3D 계산 (정상 + 가운데 불량)${c ? `, 약 ${dur(c.t)}` : ''}`;
    sweepBtn.textContent = `불량 스윕 실행 (${parseVals(defOf(app.P).sweepVals).length}개 × 약 ${dur(e?.t1 || 5)})`;
    costEl.replaceChildren(c ? `${(c.cells / 1e6).toFixed(1)}백만 복셀 × 2 구조 · 메모리 약 ${bytes(c.mem)}${c.sym[0] || c.sym[1] ? ` · 대칭이라 ${c.sym[0] && c.sym[1] ? '1/4' : '1/2'}만 계산 (결과는 전체와 같음)` : ''}${c.optReused ? ' · 광학은 3단계 결과 재사용' : ''}` : '',
      S.direct && L && L < 1.5 * S.spot ? h('div', { class: 'note', style: 'margin-top:4px' }, `슈퍼셀 폭 약 ${L.toFixed(0)} nm가 spot 지름(${S.spot} nm)의 1.5배보다 작아 spot이 이웃 슈퍼셀까지 닿습니다. 그래서 불량이 하나가 아니라 ${L.toFixed(0)} nm마다 하나씩 있을 때의 결과가 나옵니다. N을 키우거나 "균일 조명"을 쓰세요.`) : '');
    app.renderFlow();
  };
  const num = (k, label, step, hint, min, after) => h('div', { class: 'field' }, h('label', { title: hint }, label),
    h('input', { type: 'number', step, min, value: S[k], oninput: e => { const v = +e.target.value; if (e.target.value !== '' && Number.isFinite(v) && v >= min) { singleOf(app.P)[k] = v; app.changed('single', { rerender: false }); refresh(); renderCenter(app); } },
      onchange: e => { after?.(e); } }));
  const dnum = (k, label, step, hint, min = 0) => h('div', { class: 'field' }, h('label', { title: hint }, label),
    h('input', { type: 'number', step, min, value: I[k], oninput: e => { const v = +e.target.value; if (e.target.value !== '' && Number.isFinite(v) && v >= min) { setDef(app, k, v, { rerender: false }); renderCenter(app); app.renderFlow(); } } }));
  el.replaceChildren(
    h('h2', {}, '불량 검사'),
    h('div', { class: d && !d.error ? 'small' : 'note err', style: 'margin-bottom:8px' }, d ? d.error || d.desc : '불량 구조가 없습니다. 1단계 "결함 케이스"에서 불량을 만드세요'),
    chkEl,
    h('h3', {}, '판정 구간'),
    judgeControls(app, (k, label, step, hint, min) => dnum(k, label, step, hint, min), busy),
    h('h3', {}, '배열 불량 (모든 셀)'),
    h('div', { class: 'small muted', style: 'margin-bottom:4px' }, pairOf(app) ? `3단계 결과 사용 (${pairOf(app).B.r3 ? '3D' : '1D'}${pairOf(app).fresh ? '' : ', 이전 설정'})` : '3단계에서 계산하면 나옵니다.',
      ' ', h('button', { class: 'ghost small', onclick: () => { app.stage = 'calc'; app.renderFlow(); app.renderStage(); } }, '3단계로')),
    h('h3', {}, '단일 콘택 (가운데 하나만 불량)'),
    h('div', { class: 'field' }, h('label', { title: '발생 레이저와 측정 레이저의 spot 지름입니다(가우시안, 세기가 1/e²이 되는 지름). 두 레이저의 크기가 같다고 계산합니다. 장비는 보통 1~3 µm이고, 파장보다 작게 만들 수는 없습니다. 3단계의 펄스 에너지 밀도는 spot 중심의 값입니다. 스캔 영상과 5단계의 반복 펄스 열 추정에도 이 값을 씁니다' }, 'Spot 지름 (nm, 1/e²)'),
      h('input', { type: 'number', step: 100, min: 100, value: S.spot, oninput: e => { const v = +e.target.value; if (e.target.value !== '' && v >= 100) { calcOf(app.P).spotD = v; app.changed('single', { rerender: false }); refresh(); renderCenter(app); } } })),
    h('div', { class: 'pair' },
      num('offX', 'Spot 중심 이동 X (nm)', 20, '불량에서 spot 중심까지의 거리입니다. 0이면 spot이 불량 바로 위에 있습니다', -1e6),
      num('offY', 'Spot 중심 이동 Y (nm)', 20, '불량에서 spot 중심까지의 거리입니다. 0이면 spot이 불량 바로 위에 있습니다', -1e6)),
    num('tiles', '슈퍼셀 N (N × N 셀, 홀수)', 2, '셀을 N × N개 이어 붙이고 가운데 하나만 불량으로 둡니다. 3이나 5로 계산하면 이웃 불량이 서로 영향을 주는지 확인할 수 있습니다' + (app.cell?.perCell > 1 ? ` (이 구조는 셀 하나에 반복 단위가 ${app.cell.perCell}개 있고, 불량은 그중 1개입니다)` : ''), 1,
      e => { const v = Math.max(1, Math.round(+e.target.value)); singleOf(app.P).tiles = v % 2 ? v : v + 1; app.changed('single'); }),
    h('div', { class: 'seg', style: 'margin:6px 0' }, ...[[false, '균일 조명 (권장)'], [true, 'Spot 직접 넣기']].map(([k, l]) =>
      h('button', { class: S.direct === k ? 'on' : '', disabled: busy, title: k ? '실제 spot 모양의 레이저를 슈퍼셀에 직접 넣어 계산합니다. 슈퍼셀의 폭이 spot 지름의 1.5배 이상일 때만 콘택 하나의 불량으로 볼 수 있습니다' : '슈퍼셀 전체를 고르게 비춰 콘택 1개의 신호를 구한 뒤, spot 안에서 불량이 차지하는 비율을 곱합니다. spot이 셀보다 훨씬 클 때 정확합니다',
        onclick: () => { singleOf(app.P).direct = k; app.changed('single'); } }, l))),
    h('details', { style: 'margin:4px 0 8px', open: !!(S.superEnd || S.cut) }, h('summary', { class: 'small' }, `계산 줄이기: 계산 시간 ${S.superEnd || calcOf(app.P).tEnd} ps${S.superEnd ? '' : ' (3단계 값)'} · 깊은 부분 빼기 ${S.cut ? '켬' : '끔'}`),
      h('div', { class: 'pair' },
        num('superEnd', '계산 시간 (ps, 0 = 3단계 값)', 50, '슈퍼셀을 이 시간까지만 계산합니다. 첫 메아리만 볼 때는 짧게(예: 300 ps) 정하면 빨라집니다', 0),
        h('div', { class: 'field' }, h('label', { title: '계산 시간 안에 음파가 다녀올 수 없는 깊은 부분은 빼고 계산합니다. 결과는 달라지지 않습니다. 계산 시간이 짧고 구조가 깊을수록 많이 빨라집니다' }, '깊은 부분 빼기 (결과는 같음)'),
          h('label', { class: 'small', style: 'display:inline-flex;gap:4px;align-items:center' },
            h('input', { type: 'checkbox', checked: !!S.cut, disabled: busy, onchange: e => { singleOf(app.P).cut = e.target.checked; app.changed('single'); } }), '켜기')))),
    btn, costEl,
    !S.direct ? h('div', { class: 'small muted', style: 'margin-top:4px' }, '균일 조명에서는 정상 구조를 셀 하나만 계산해 이어 붙입니다. 결과는 전체를 계산한 것과 같고 더 빠릅니다.') : null,
    h('button', { disabled: busy || !ok, style: 'width:100%;margin-top:6px', title: '가운데 하나만 불량인 슈퍼셀에서 열이 퍼지는 과정과 열반사 신호를 3D로 계산합니다. 계산 시간과 계면 열저항은 5단계에서 정한 값을 씁니다',
      onclick: () => runSuperHeat(app) }, `슈퍼셀 ${S.tiles} × ${S.tiles} 열 계산 (3D)`),
    h('h3', {}, '불량 스윕 (1D, 배열)'),
    h('div', { class: 'pair' },
      h('div', { class: 'field' }, h('label', { title: '구조 변수(예: K)나 감쇠 배율을 바꿔 가며 정상과 불량을 1D로 비교합니다' }, '바꿀 항목'), h('select', { disabled: busy, onchange: e => setDef(app, 'sweepItem', e.target.value) },
        ...P.vars.map(v => h('option', { value: v.n, selected: I.sweepItem === v.n }, v.n)), h('option', { value: '__atten', selected: I.sweepItem === '__atten' }, '감쇠 배율'))),
      h('div', { class: 'field' }, h('label', { title: '입력 예: 1-29 (1부터 29까지), 2-20:2 (2부터 20까지 2 간격), 0.3, 1, 3' }, '값'),
        h('input', { value: I.sweepVals, oninput: e => { setDef(app, 'sweepVals', e.target.value, { rerender: false }); refresh(); } }))),
    sweepBtn,
    h('div', { class: 'small muted', style: 'margin-top:6px' }, '측정 조건 비교(여러 파장 · 펄스)는 가운데 "측정 조건 비교" 탭에서 정하고 실행합니다.'),
    stopOrNote(app));
  refresh();
}

const TABS = [['verdict', '판정'], ['sigtop', '신호와 위에서 본 그림'], ['anim', '음파 애니메이션 (단일 콘택)'], ['sweep', '불량 스윕'], ['cond', '측정 조건 비교'], ['about', '계산 방식']];
function renderCenter(app) {
  const el = document.getElementById('iCenter'); if (!el) return;
  const u = (app.ui.insp4 ??= {});
  u.tab ??= 'verdict';
  if (['top', 'scan', 'signal'].includes(u.tab)) u.tab = 'sigtop';
  if (!TABS.some(([k]) => k === u.tab)) u.tab = 'verdict';
  const tabs = h('div', { class: 'seg', style: 'margin-bottom:10px;flex-wrap:wrap' }, ...TABS.map(([k, l]) => h('button', { class: u.tab === k ? 'on' : '', onclick: () => { u.tab = k; renderCenter(app); } }, l)));
  if (!hasDefect(app)) { el.replaceChildren(h('div', { class: 'panel' }, tabs, h('div', { class: 'muted' }, '1단계 "결함 케이스"에서 불량을 만들면 정상 구조와 비교한 결과가 나옵니다.'))); return; }
  const body = u.tab === 'verdict' ? h('div', {},
      h('h3', { style: 'margin-top:0' }, '배열 불량 (모든 셀이 같은 불량)'), arrayVerdict(app),
      h('h3', {}, '단일 콘택 (가운데 하나만 불량)'), verdictView(app))
    : u.tab === 'sigtop' ? sigTopTab(app) : u.tab === 'anim' ? animTab(app)
    : u.tab === 'sweep' ? sweepView(app) : u.tab === 'cond' ? condView(app, () => app.runConds?.()) : aboutView();
  el.replaceChildren(h('div', { class: 'panel' }, tabs, body));
}

function verdictView(app) {
  const a = analysis(app);
  if (!a.A) return h('div', { class: 'muted' }, '셀 · 복셀을 계산하는 중입니다…');
  const nSpot = Math.PI * (a.S.spot / 2) ** 2 / a.A;
  const stale = a.r && a.r.key !== superKey(app, a.S);
  return h('div', {},
    h('table', { class: 'kvt', style: 'margin-bottom:10px' },
      ...[['계산 셀 면적 (불량 1개당)', `${(a.A / 1e3).toFixed(1)} × 10³ nm² (√ ≈ ${Math.sqrt(a.A).toFixed(0)} nm)`],
        ['Spot 안 셀 수', `약 ${nSpot.toFixed(0)}개 (spot 지름 ${a.S.spot} nm 원 안)`],
        ['Spot 안 불량 비율', `${(100 * a.sh).toPrecision(2)} %${a.S.offX || a.S.offY ? ` (spot 중심에서 ${Math.hypot(a.S.offX, a.S.offY).toFixed(0)} nm 떨어짐)` : ''}`]]
        .map(([k, v]) => h('tr', {}, h('td', { style: 'padding:3px 10px 3px 0' }, k), h('td', { class: 'mono' }, v)))),
    stale ? h('div', { class: 'note', style: 'margin-bottom:8px' }, '슈퍼셀 결과는 설정을 바꾸기 전의 것입니다. 다시 계산하세요.') : null,
    !a.rows.length ? h('div', { class: 'muted' }, '3단계에서 정상과 불량을 계산하면 추정값이 나옵니다. 정확한 값은 왼쪽의 슈퍼셀 계산으로 구합니다.') :
      h('table', { class: 'kvt', style: 'width:100%;border-collapse:collapse' },
        h('tr', {}, ...['검사 방식', '단일 콘택 신호', '필요한 잡음 수준', '비고'].map(t => h('th', { style: 'text-align:left;padding:6px;border-bottom:1px solid var(--line)' }, t))),
        ...a.rows.map(x => h('tr', {},
          h('td', { style: 'padding:6px' }, x.name),
          h('td', { class: 'mono', style: 'padding:6px' }, x.val == null ? '—' : x.val < 0.01 ? x.val.toExponential(1) + ' %' : x.val.toPrecision(3) + ' %'),
          h('td', { class: 'mono', style: 'padding:6px', title: '불량 신호가 잡음의 3배 이상이어야 구별된다고 보고 구한 값입니다. 장비 잡음(정상 신호 대비 %)이 이 값 이하여야 합니다' }, needTxt(x.val)),
          h('td', { class: 'small muted', style: 'padding:6px' }, x.note)))),
    a.corr ? h('div', { class: 'small', style: 'margin-top:10px' }, `이웃 불량의 영향: 슈퍼셀로 구한 콘택 1개의 신호는 배열 결과의 ${a.corr.toFixed(3)}배입니다. 1에 가까우면 이웃 불량끼리 영향을 주지 않으므로, 슈퍼셀 없이 추정값만 써도 됩니다.`) : null,
    h('div', { class: 'small muted', style: 'margin-top:8px' }, `판정 구간: ${(a.jo || judgeOpts(app, a.p?.A || { grid: app.cell?.ref }, a.p?.B)).txt} · % 기준: ${(a.jo || judgeOpts(app, a.p?.A || { grid: app.cell?.ref }, a.p?.B)).normTxt} (같은 spot으로 측정한 정상 신호). 왼쪽 "판정 구간"에서 바꿀 수 있습니다.`));
}

function heatCompare(app) {
  const HR = app.res4heat;
  if (!HR?.A || !HR?.B) return null;
  const k = HR.direct ? 1 : HR.N * HR.N, xs = Array.from(HR.A.t).slice(1);
  const ser = [{ name: HR.direct ? '열반사 불량 − 정상 (spot 직접 넣기)' : `열반사 (불량 − 정상) × ${k} = 콘택 1개의 신호`, color: '#d03b3b', xs, ys: xs.map((_, i) => (HR.B.dR[i + 1] - HR.A.dR[i + 1]) * k) }];
  const H3 = app.res3heat;
  if (H3?.ref && H3?.def) ser.push({ name: '배열 (5단계) 열반사 불량 − 정상', color: SERIES[2], dash: true, xs: Array.from(H3.ref.t).slice(1), ys: Array.from(H3.ref.t).slice(1).map((_, i) => H3.def.dR[i + 1] - H3.ref.dR[i + 1]) });
  return h('div', {}, h('div', { class: 'small', style: 'margin-top:16px;font-weight:600' }, '열반사: 불량 − 정상'),
    lineChart(ser, { height: 240, xlabel: '시간 (ps, 로그 눈금)', ylabel: '불량 − 정상 ΔR/R (열반사)', logX: true, legend: true }));
}

// one wave animation with "what to see": normal / defect supercell (their own stores) or defect - normal (the
// scattered wave from the centre contact), as in stage 3
function animTab(app) {
  const r = app.res4;
  if (!r?.store) return h('div', { class: 'muted' }, '슈퍼셀 3D 계산을 하면 음파 애니메이션이 나옵니다. "불량 − 정상"을 고르면 가운데 불량에서 퍼지는 음파를 볼 수 있고, 가로(x–y) 단면에서 가장 잘 보입니다.');
  const st = (app.ui.insp4.anim ??= { animPlane: 'xy' }), u = app.ui.insp4;
  u.waveWhich ??= 'diff';
  const redraw = () => { if (app.stage === 'insp' && app.ui.insp4?.tab === 'anim') renderCenter(app); };
  const has = { ref: !!r.r3A?.store, def: !!r.r3B?.store, diff: true };
  if (!has[u.waveWhich]) u.waveWhich = 'diff';
  const bar = h('div', { style: 'display:flex;gap:10px;align-items:center;margin-bottom:8px' }, h('span', { class: 'small' }, '보는 것'),
    h('div', { class: 'seg' }, ...[['ref', '정상'], ['def', '불량 (가운데)'], ['diff', '불량 − 정상 (불량이 만든 음파)']].map(([k, l]) =>
      h('button', { class: u.waveWhich === k ? 'on' : '', disabled: !has[k], title: has[k] ? '' : '이 결과에는 저장되어 있지 않습니다. 슈퍼셀을 다시 계산하세요', onclick: () => { u.waveWhich = k; redraw(); } }, l))));
  let view;
  if (u.waveWhich === 'diff') {
    r.scatter ??= { r3: { store: r.store, kSurf: r.r3B.kSurf, dz: r.r3B.dz }, grid: r.gridB, optics: r.optB };
    view = animView(app, r.scatter, { ui: st, fileTag: `슈퍼셀${r.N}x${r.N}_불량산란파`, redraw,
      compNames: { all: '불량 − 정상 (가운데 불량이 만든 음파)', down: '불량 − 정상, 내려가는 음파', up: '불량 − 정상, 올라오는 음파 (표면으로 돌아와 측정되는 부분)' } });
  } else {
    const A = u.waveWhich === 'ref';
    if (A) r.gridA ??= app.cell?.ref ? tileGrid(app.cell.ref, app.cell.ref, r.N) : r.gridB;
    const src = A ? { r3: r.r3A, grid: r.gridA, optics: r.optA } : { r3: r.r3B, grid: r.gridB, optics: r.optB };
    view = animView(app, src, { ui: (u[`anim_${u.waveWhich}`] ??= { animPlane: 'xy' }), fileTag: `슈퍼셀${r.N}x${r.N}_${A ? '정상' : '불량'}`, redraw });
  }
  return h('div', {}, bar, view);
}

// Signal and top view in one tab (2026-12-20). The signal chart carries two time marks: a cursor (click; the
// surface-motion maps show the frame nearest to it, and moving through the frames moves it) and a view window (drag;
// the echo map and the scan image use it). The view window is not the verdict window (that one feeds the tables,
// condition comparison and sweeps): "이 구간을 판정 구간으로" copies it there.
function sigTopTab(app) {
  const u = app.ui.insp4, R = app.res3s || {}, r = app.res4, p = pairOf(app), T = (app.ui.top ??= {});
  u.scanOf ??= r?.r3A ? 'single' : 'array';
  T.part ??= 'maps';
  const bar = h('div', { style: 'display:flex;gap:10px;align-items:center;margin-bottom:8px' }, h('span', { class: 'small' }, '어느 계산'),
    h('div', { class: 'seg' }, ...[['array', '배열 불량 (3D)'], ['single', `단일 콘택 (슈퍼셀${r ? ` ${r.N} × ${r.N}` : ''})`]].map(([k, l]) =>
      h('button', { class: u.scanOf === k ? 'on' : '', onclick: () => { u.scanOf = k; renderCenter(app); } }, l))));
  const redraw = () => { if (app.stage === 'insp' && app.ui.insp4?.tab === 'sigtop') renderCenter(app); };
  let A, B, k = 1, src, cs, jo, extra = [];
  if (u.scanOf === 'array') {
    if (!R.ref?.r3 || !R.def?.r3) return h('div', {}, bar, h('div', { class: 'muted' }, '정상 · 불량을 3D로 함께 계산하면 나옵니다 (3단계 3D 계산).'));
    A = R.ref.r3; B = R.def.r3; jo = judgeOpts(app, R.ref, R.def);
    src = { r3: A, r3B: B, grid: R.ref.grid || app.cell?.ref, defName: '불량' };
    cs = { a: A.cols, b: B.cols, spot: cscanSpot(app), gate: null, tileable: true, tile: T.ctile ?? 3,
      why: !A.cols ? '이 3D 결과에는 위치별 신호가 저장되어 있지 않습니다. 3D를 다시 계산하세요.' : null, label: '배열 불량 (모든 셀이 같은 불량)' };
  } else {
    if (!r?.r3A) return h('div', {}, bar, h('div', { class: 'muted' }, '왼쪽 "슈퍼셀 3D 계산"을 하면 신호와 표면 움직임 · 스캔 영상(가운데 콘택 하나만 불량)이 나옵니다.'));
    A = r.r3A; B = r.r3B; k = r.direct ? 1 : r.N * r.N; jo = judgeOpts(app, p?.A || { grid: app.cell?.ref }, p?.B);
    src = { r3: A, r3B: B, grid: r.gridB, defName: '불량 (가운데 콘택)' };
    cs = { a: A.cols, b: B.cols, spot: cscanSpot(app), gate: null, tileable: false,
      why: !A.cols ? '이 결과에는 위치별 신호가 저장되어 있지 않습니다. 슈퍼셀 3D를 다시 계산하세요.' : null, label: `슈퍼셀 ${r.N} × ${r.N}, 가운데 콘택 하나만 불량${r.direct ? ' ("spot 직접 넣기"로 계산한 결과입니다. "균일 조명"으로 다시 계산하면 더 정확합니다)' : ''}` };
    if (p?.A.r3 && p?.B.r3) {
      const a3 = p.A.r3, b3 = p.B.r3, m3 = Math.min(a3.dRac.length, b3.dRac.length);
      extra.push({ name: '배열 불량 (3D) 불량 − 정상', color: SERIES[2], dash: true, xs: Array.from(a3.t).slice(0, m3), ys: Array.from({ length: m3 }, (_, i) => b3.dRac[i] - a3.dRac[i]) });
    }
  }
  const n = Math.min(A.dRac.length, B.dRac.length), ts = Array.from(A.t).slice(0, n);
  const diff = Array.from({ length: n }, (_, i) => (B.dRac[i] - A.dRac[i]) * k);
  const m = metrics(null, null, A, B, jo), t0 = ts[0], t1 = ts[n - 1];
  const ser = [{ name: u.scanOf === 'array' ? '정상' : '정상 (슈퍼셀)', color: SERIES[0], xs: ts, ys: Array.from(A.dRac).slice(0, n) },
    { name: u.scanOf === 'array' ? '불량 − 정상' : r.direct ? '불량 − 정상 (spot 직접 넣기)' : `(불량 − 정상) × ${k} = 콘택 1개의 신호`, color: '#d03b3b', xs: ts, ys: diff },
    ...extra.map(s => ({ ...s, xs: s.xs.filter(x => x <= t1), ys: s.ys.slice(0, s.xs.filter(x => x <= t1).length) }))];
  // the marks: cursor (default: the largest difference), view window (default: the verdict window)
  if (T.curOf !== u.scanOf || T.cur == null || T.cur < t0 || T.cur > t1) {
    let bi = 0; diff.forEach((v, i) => { if (Math.abs(v) > Math.abs(diff[bi])) bi = i; });
    T.cur = ts[bi]; T.curSeek = T.cur; T.curOf = u.scanOf;
  }
  const own = T.cg0 != null || T.cg1 != null, gate = own ? [T.cg0 ?? t0, T.cg1 ?? t1] : m.tWin;
  cs.gate = gate;
  const surf = T.part === 'maps';
  const chart = lineChart(ser, { height: 260, xRange: [t0, t1], xlabel: '시간 (ps)', ylabel: '반사율 변화 ΔR/R (음파 성분)', legend: true,
    xband: own ? { x0: m.tWin[0], x1: m.tWin[1], color: 'rgba(150,90,220,.10)' } : null });
  const marks = timeMarks(chart, t0, t1, 260, { cur: T.cur, gate, active: surf ? 'cur' : 'gate',
    onCursor: t => { T.cur = t; T.curSeek = t; if (!surf) T.part = 'maps'; redraw(); },
    onGate: (a, b) => { T.cg0 = Math.round(a); T.cg1 = Math.round(b); if (surf) T.part = 'tof'; redraw(); } });
  const curTxt = h('span', {}, `${T.cur.toFixed(0)} ps`);
  T.onFrame = t => { if (!curTxt.isConnected) return; T.cur = t; marks.setCursor(t); curTxt.textContent = `${t.toFixed(0)} ps`; };
  const I = defOf(app.P), sameAsVerdict = I.winMode === 'manual' && Math.round(I.winT0) === Math.round(gate[0]) && Math.round(I.winT1) === Math.round(gate[1]);
  const ctrl = h('div', { style: 'display:flex;gap:10px;align-items:center;flex-wrap:wrap;margin:4px 0 10px' },
    h('span', { class: 'small' }, '시간 ', curTxt, ` · 보기 구간 ${gate[0].toFixed(0)}–${gate[1].toFixed(0)} ps${own ? '' : ' (= 판정 구간)'}`),
    own && !sameAsVerdict ? h('button', { class: 'ghost small', title: '판정 표, 조건 비교, 스윕에 쓰는 판정 구간을 지금 보는 구간으로 바꿉니다', onclick: () => {
      Object.assign(I, { winMode: 'manual', winT0: Math.round(gate[0]), winT1: Math.round(gate[1]) }); delete T.cg0; delete T.cg1; app.changed('insp'); } }, '이 구간을 판정 구간으로') : null,
    own ? h('button', { class: 'ghost small', onclick: () => { delete T.cg0; delete T.cg1; redraw(); } }, '판정 구간으로 되돌리기') : null);
  return h('div', {}, bar,
    h('div', { class: 'small muted', style: 'margin-bottom:4px' }, '그래프를 클릭하면 그 시간의 표면 움직임이 아래에 나옵니다. 그래프를 끌어 구간을 정하면 그 구간의 메아리 지도와 스캔 영상이 나옵니다. 세로선은 고른 시간, 빨간 띠는 보는 구간입니다' + (own ? '. 보라색 띠는 판정 구간입니다.' : ' (처음에는 판정 구간과 같음).')),
    chart, ctrl,
    topView(app, src, cs, redraw),
    u.scanOf === 'single' ? heatCompare(app) : null);
}

// Cursor line and window band drawn over a lineChart (x range fixed to [x0, x1]; the chart's plot margins 52 / 12 px,
// top 10, bottom 34). Click: cursor; drag (> 4 px): window. The inactive mark is drawn faint.
function timeMarks(chart, x0, x1, H, o) {
  const cv = chart.querySelector('canvas'), box = h('div', { style: 'position:relative' });
  cv.replaceWith(box); box.append(cv);
  const NS = 'http://www.w3.org/2000/svg', svg = document.createElementNS(NS, 'svg');
  svg.setAttribute('style', `position:absolute;left:0;top:0;width:100%;height:${H}px;pointer-events:none;overflow:visible`);
  box.append(svg);
  const X = t => { const w = cv.clientWidth || 520; return 52 + (t - x0) / (x1 - x0 || 1) * (w - 64); };
  const T = px => { const w = cv.clientWidth || 520; return Math.min(x1, Math.max(x0, x0 + (px - 52) / (w - 64) * (x1 - x0))); };
  let cur = o.cur, gate = o.gate, drag = null;
  const el = (tag, at) => { const e = document.createElementNS(NS, tag); for (const [k, v] of Object.entries(at)) e.setAttribute(k, v); svg.append(e); return e; };
  const draw = () => {
    svg.replaceChildren();
    const g = drag ? [Math.min(drag.a, drag.b), Math.max(drag.a, drag.b)] : gate, ga = o.active === 'gate' || drag ? 1 : 0.35, ca = o.active === 'cur' && !drag ? 1 : 0.35;
    el('rect', { x: X(g[0]), y: 10, width: Math.max(1, X(g[1]) - X(g[0])), height: H - 44, fill: `rgba(208,59,59,${0.16 * ga})`, stroke: `rgba(208,59,59,${0.7 * ga})`, 'stroke-width': 1 });
    el('line', { x1: X(cur), x2: X(cur), y1: 10, y2: H - 34, stroke: `rgba(30,30,30,${ca})`, 'stroke-width': 1.5, 'stroke-dasharray': '4 3' });
    const tx = el('text', { x: X(cur) + 4, y: 22, 'font-size': 11, fill: `rgba(30,30,30,${ca})` }); tx.textContent = `${cur.toFixed(0)} ps`;
  };
  cv.style.cursor = 'crosshair';
  const pxOf = e => e.clientX - cv.getBoundingClientRect().left;
  cv.addEventListener('pointerdown', e => { try { cv.setPointerCapture(e.pointerId); } catch {} const px = pxOf(e); drag = { px, a: T(px), b: T(px), moved: false }; });
  cv.addEventListener('pointermove', e => { if (!drag) return; if (Math.abs(pxOf(e) - drag.px) > 4) drag.moved = true; if (drag.moved) { drag.b = T(pxOf(e)); draw(); } });
  cv.addEventListener('pointerup', e => {
    if (!drag) return;
    const d = drag; drag = null;
    if (d.moved && Math.abs(d.b - d.a) > 1) o.onGate(Math.min(d.a, d.b), Math.max(d.a, d.b));
    else o.onCursor(T(pxOf(e)));
  });
  new ResizeObserver(() => draw()).observe(cv);
  requestAnimationFrame(draw);
  return { setCursor: t => { if (!box.isConnected) return; cur = t; draw(); } };
}

function aboutView() {
  return h('div', { class: 'small', style: 'display:grid;gap:8px;max-width:900px' },
    h('div', {}, '슈퍼셀: 3단계의 셀을 N × N개 이어 붙이고 가운데 하나만 불량으로 바꿉니다. 정상과 불량을 같은 조건으로 함께 3D 계산해 차이를 구합니다.'),
    h('div', {}, '광학: 슈퍼셀 전체를 RCWA로 다시 계산하지 않습니다. 정상 셀과 불량 셀에서 각각 구한 빛 흡수와 측정 감도를 이어 붙입니다. 불량이 이웃 콘택의 빛에 주는 영향은 빠집니다. 빛이 닿지 않는 깊은 불량에서는 문제가 없습니다.'),
    h('div', {}, '균일 조명(권장): 슈퍼셀 전체를 고르게 비춥니다. (불량 − 정상) × N²이 콘택 1개의 신호입니다. 실제 spot은 셀보다 훨씬 크므로, 여기에 spot 안 불량 비율을 곱한 값이 실제로 측정되는 신호입니다. 불량이 spot 중심에 있을 때 이 비율은 16A / (πd²)입니다(A는 셀 면적, d는 spot 지름). 배열 결과와 비교하면 이웃 불량이 서로 얼마나 영향을 주는지도 알 수 있습니다.'),
    h('div', {}, 'Spot 직접 넣기: 실제 spot 모양의 레이저를 슈퍼셀에 넣습니다. 슈퍼셀은 옆으로 반복되므로, 슈퍼셀의 폭이 spot 지름의 1.5배 이상일 때만 불량이 하나인 경우로 볼 수 있습니다. 불량이 만든 음파가 spot 밖으로 퍼져 측정되지 않는 효과는 이 방식에서만 나타납니다.'),
    h('div', { class: 'muted' }, '확인: OP 예제(K = 10, 한 쌍 미식각, 300 ps)에서 N = 1은 3단계 배열 결과와 같습니다. N = 3에서는 불량 − 정상이 배열의 0.115배로, 이웃 불량의 영향이 없을 때의 값(1/9 = 0.111)과 약 4% 다릅니다.'));
}
