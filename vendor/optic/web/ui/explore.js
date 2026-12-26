// Condition search (stage 4): the defect inspection at coarse sampling over a wavelength range, every chosen mode and
// polarization at once, ranked by SNR, with the three light indices that explain it:
//   reach  (①) how strongly the illumination reaches the defect (|E|² at the defect, incident wave = 1)
//   return (②) how well light scattered at the defect gets back into the objective (reciprocity: |E|² at the defect
//              of light sent in from the detection directions)
//   background (③) how bright the perfect pattern is in the image (noise, saturation; in BF also the amplifier)
// The best candidates are then added to the condition table and computed at full precision.
import { h, hashOf } from '../core/util.js';
import { buildKey, cellKey } from '../core/state.js';
import { uid } from '../geom/studio.js';
import { LAM_MIN, LAM_MAX } from '../model/materials.js';
import { lineChart, SERIES } from './plot.js';
import { illumSamples, detPoints, maskB64, modeKind } from './pupilView.js';
import { saveCSV, safeName } from './export.js';
import { detect } from './resonance.js';
import { openPath } from './lightpath.js';
import { LITE_MISSING } from '../api.js';

export const EXPLORE_DEFAULT = { lam0: 250, lam1: 700, dlam: 25, reso: true, modes: null, pols: ['unpol', 'x', 'y'], pupil: 3, illPts: 3, nharm: '', topN: 5 };
const POLS = [['unpol', '무편광'], ['x', 'X'], ['y', 'Y'], ['s', 's'], ['p', 'p']];
const polName = p => POLS.find(x => x[0] === p)?.[1] || p;
const pct = v => (v == null ? '–' : (100 * v).toFixed(v < 0.001 ? 3 : v < 0.1 ? 2 : 1) + '%');
const f2 = v => (v == null ? '–' : v >= 10 ? v.toFixed(0) : v.toFixed(2));

export const exploreKey = P => hashOf([buildKey(P), cellKey(P), P.matMap, P.customNK, P.insp.det, P.insp.slice, P.insp.field, P.insp.modes, P.calc.factor]);

function stateOf(app) {
  const E = app.P.insp.explore ??= structuredClone(EXPLORE_DEFAULT);
  for (const [k, v] of Object.entries(EXPLORE_DEFAULT)) E[k] ??= structuredClone(v);
  if (!E.modes) E.modes = app.P.insp.modes.map(m => m.id);
  E.modes = E.modes.filter(id => app.P.insp.modes.some(m => m.id === id));
  return E;
}

// Wavelengths: the range, plus the resonances found in the transmission analysis spectrum (if one was computed).
function lamsOf(app, E) {
  const set = new Set();
  for (let l = Math.max(LAM_MIN, +E.lam0); l <= Math.min(LAM_MAX, +E.lam1) + 1e-9; l += Math.max(1, +E.dlam)) set.add(Math.round(l));
  const reso = new Set();
  const sp = app.res.spectrum;
  if (E.reso && sp?.rows?.length && !sp.partial) {
    const rows = sp.rows, xs = rows.map(r => r.lam);
    for (const q of ['A', 'R']) {
      const ys = rows.map(r => (q === 'A' ? 1 - (r.R[0] + r.R[1]) / 2 - (r.T[0] + r.T[1]) / 2 : (r.R[0] + r.R[1]) / 2));
      for (const p of detect({ ui: { reso: { qty: q, sign: 'both', minProm: 0.01, refined: {} } } }, xs, ys)) {
        const l = Math.round(p.lam);
        if (l >= LAM_MIN && l <= LAM_MAX) { set.add(l); reso.add(l); }
      }
    }
  }
  return { lams: [...set].sort((a, b) => a - b), reso };
}

// Coarse optics: every chosen mode in every chosen polarization (variants share all solves).
function opticsOf(app, E, X) {
  const I = app.P.insp, modes = I.modes.filter(m => E.modes.includes(m.id));
  const naMax = Math.max(0.05, ...modes.map(m => +m.col.na || 0));
  const lmin = Math.min(...lamsOf(app, E).lams), nr = Math.max(2, +E.pupil || 3, X?.areaPupil(app, lmin, naMax) || 0);
  return { naMax, pupil: nr, win: +I.win || 1000, npx: 61, det: I.det, focusSweep: { auto: true, n: 9 },
    modes: modes.flatMap(m => {
      const ill = illumSamples(m.ill, Math.max(1, +E.illPts || 3)), det = detPoints(m.col, naMax, nr), mask = maskB64(m.col);
      return E.pols.map(pol => ({ id: `${m.id}|${pol}`, cid: `${m.id}|${pol}`, name: `${m.name} · ${polName(pol)}`, pol, analyzer: m.analyzer || 'none',
        focus: 0, colNA: +m.col.na, ill, det, mask }));
    }) };
}

function solveCount(o, periodic) {
  const ill = new Set(o.modes.flatMap(m => m.ill.map(p => p[0].toFixed(4) + ',' + p[1].toFixed(4)))), det = new Set(o.modes.flatMap(m => m.det.map(p => p.join(','))));
  return ill.size * (periodic ? 2 : 1) + det.size;
}

export async function runExplore(app, I) {
  const E = stateOf(app), { lams } = lamsOf(app, E), optics = opticsOf(app, E, I);
  if (!optics.modes.length) { app.tray.error('탐색할 모드·편광을 하나 이상 고르세요'); return; }
  let model;
  try { model = await I.modelFor(app); } catch (e) { app.tray.error(e.message); return; }
  const nharm = +E.nharm || Math.min(+(app.P.insp.nharm || app.P.calc.nharm), 49);
  app.res.explore = null;
  await app.run('explore', { lams, nharm, factor: app.P.calc.factor, defect: I.defectSpec(app), optics },
    `조건 탐색 (${lams.length}파장 × ${optics.modes.length}조건)`, model);
  if (app.res.explore) app.res.exploreKey2 = exploreKey(app.P);
  I.renderCenter(app);
}

// All (wavelength, mode, polarization) results, best first (ties, e.g. saturation-limited DF, by the larger signal).
function ranked(R) {
  const out = [];
  for (const r of R.rows) for (const m of r.modes) {
    const [base, pol] = m.id.split('|');
    // ranked by the SNR at the best focus (the sweep costs no solves); without a sweep at focus 0
    out.push({ lam: r.lam, base, pol, m, snr: m.focus ? Math.max(m.focus.snr, m.snr.snr) : m.snr.snr, snr0: m.snr.snr, fz: m.focus && m.focus.snr > m.snr.snr ? m.focus.z : 0, sig: Math.abs(m.num.dI_peak) });
  }
  return out.sort((a, b) => b.snr - a.snr || b.sig - a.sig);
}

// The mode of the condition table for (base mode, polarization): the base itself, an earlier copy, or a new copy.
function modeFor(I, base, pol) {
  const b = I.modes.find(m => m.id === base);
  if (!b) return null;
  const same = m => (m.id === b.id || m.base === b.id) && m.pol === pol;
  let m = I.modes.find(same);
  if (!m) { m = { ...structuredClone(b), id: uid(), name: `${b.name} · ${polName(pol)}`, pol, base: b.id }; I.modes.push(m); }
  return m;
}
function precise(app, I, cands) {
  const P = app.P, ids = [];
  for (const c of cands) {
    const m = modeFor(P.insp, c.base, c.pol);
    if (!m) continue;
    const fz = Math.round((c.fz || 0) / 10) * 10;          // the condition at its best focus
    let cond = P.insp.conds.find(x => +x.lam === c.lam && x.mode === m.id && +x.focus === fz);
    if (!cond) { cond = { id: uid(), lam: c.lam, mode: m.id, focus: fz }; P.insp.conds.push(cond); }
    ids.push(cond.id);
  }
  P.insp.conds.sort((a, b) => a.lam - b.lam);
  app.changed('calc', { rerender: false });
  app.tray.done(`조건 표에 ${ids.length}개 조건 (탐색 상위) — 정밀 계산 시작`);
  I.runInspect(app, ids);
}
// SNR of the precise run of a candidate, when there is one.
function preciseSNR(app, c) {
  const S = app.res.defectSet, I = app.P.insp;
  if (!S) return null;
  const b = I.modes.find(m => m.id === c.base);
  const fz = Math.round((c.fz || 0) / 10) * 10;
  for (const cond of S.conds) {
    if (+cond.lam !== c.lam || +cond.focus !== fz) continue;
    const m = I.modes.find(x => x.id === cond.mode);
    if (!m || !(m.id === b?.id || m.base === b?.id) || m.pol !== c.pol) continue;
    const run = S.runs.find(x => x.lam === c.lam && x.size == null);
    const mm = run?.r.modes.find(x => x.cid === cond.id);
    if (mm) return mm.snr;
  }
  return null;
}

export function exploreView(app, I) {
  const P = app.P, E = stateOf(app), ch = () => { app.changed('calc', { rerender: false }); I.renderCenter(app); };
  const { lams, reso } = lamsOf(app, E), optics = opticsOf(app, E, I), fld = I.fieldOf(app);
  const per = !optics.modes.length ? 0 : fld === 'area' ? 2 * new Set(optics.modes.flatMap(m => m.ill.map(p => p.join(',')))).size : solveCount(optics, fld === 'periodic');
  const toggle = (arr, v) => (arr.includes(v) ? arr.filter(x => x !== v) : [...arr, v]);
  const num = (k, label, step, title) => h('div', { class: 'field' }, h('label', { title }, label),
    h('input', { type: 'number', step, value: E[k], onchange: e => { E[k] = e.target.value === '' ? '' : +e.target.value; ch(); } }));
  const R = app.res.explore;
  const setup = h('div', { class: 'panel' },
    h('div', { class: 'panel-h' }, h('h2', {}, '조건 탐색'), h('span', { class: 'sp' }),
      h('span', { class: 'small muted' }, '파장 × 모드 × 편광을 빠르게(성긴 계산) 훑어 SNR 순위를 매기고, 상위 조건만 정밀 계산합니다')),
    h('div', { style: 'display:grid;grid-template-columns:repeat(auto-fit,minmax(220px,1fr));gap:14px;align-items:start' },
      h('div', {},
        h('div', { class: 'small', style: 'font-weight:600;margin-bottom:4px' }, '파장 범위 (nm)'),
        h('div', { class: 'pair', style: 'grid-template-columns:1fr 1fr 1fr' }, num('lam0', '시작', 5), num('lam1', '끝', 5), num('dlam', '간격', 5)),
        h('label', { class: 'small', style: 'display:flex;gap:6px;align-items:flex-start', title: '투과 해석 스펙트럼에서 찾은 흡수·반사 봉우리와 골의 파장도 넣습니다 (스펙트럼을 먼저 계산해야 함)' },
          h('input', { type: 'checkbox', checked: !!E.reso, onchange: e => { E.reso = e.target.checked; ch(); } }),
          h('span', {}, `투과 해석의 공진 파장 포함${app.res.spectrum && !app.res.spectrum.partial ? ` (${reso.size}개)` : ' (스펙트럼 없음)'}`))),
      h('div', {},
        h('div', { class: 'small', style: 'font-weight:600;margin-bottom:4px' }, '모드 (조리개)'),
        ...P.insp.modes.filter(m => !m.base).map(m => h('label', { class: 'small', style: 'display:flex;gap:6px;align-items:center' },
          h('input', { type: 'checkbox', checked: E.modes.includes(m.id), onchange: () => { E.modes = toggle(E.modes, m.id); ch(); } }), m.name, h('span', { class: 'muted' }, modeKind(m))))),
      h('div', {},
        h('div', { class: 'small', style: 'font-weight:600;margin-bottom:4px', title: '편광은 영상만 바꾸므로 RCWA 풀이를 늘리지 않습니다' }, '조명 편광 (추가 계산 없음)'),
        h('div', { class: 'chips' }, ...POLS.map(([k, l]) => h('span', { class: 'chip' + (E.pols.includes(k) ? ' on' : ''), onclick: () => { E.pols = toggle(E.pols, k); ch(); } }, l))),
        h('details', { style: 'margin-top:8px' }, h('summary', { class: 'small', style: 'cursor:pointer' }, '빠른 계산의 정밀도'),
          h('div', { class: 'pair', style: 'margin-top:4px' }, num('illPts', '조명 방향 수', 1, '모드마다 조명 조리개를 이만큼으로 나눔 (정밀 계산은 왼쪽 설정)'), num('pupil', '검출 샘플 (반지름)', 1)),
          num('nharm', `푸리에 차수 (비우면 ${Math.min(+(P.insp.nharm || P.calc.nharm), 49)})`, 1)))),
    h('div', { style: 'display:flex;gap:10px;align-items:center;margin-top:10px;flex-wrap:wrap' },
      app.busy ? h('button', { class: 'stop', onclick: () => { if (app.job) app.job.cancelled = true; } }, '중지')
        : h('button', { class: 'pri', disabled: !lams.length || !optics.modes.length || !app.server?.caps?.includes('explore'), onclick: () => runExplore(app, I) },
          `탐색 시작 (${lams.length}파장 × ${optics.modes.length}조건)`),
      h('span', { class: 'small muted' }, `RCWA 풀이 파장당 ${per}회 × ${lams.length} = ${per * lams.length}회. 조건마다 초점을 훑어 가장 좋은 초점의 SNR로 순위를 매깁니다 (추가 풀이 없음).`),
      !app.server?.caps?.includes('explore') ? h('span', { class: 'small', style: 'color:var(--bad-ink)' }, app.server?.lite ? LITE_MISSING : '계산 서버가 이전 버전입니다 — OPTIC_SIMULATOR.bat를 다시 실행하세요') : null),
    h('div', { class: 'small muted', style: 'margin-top:8px;line-height:1.6' },
      h('b', {}, '읽는 법 — '), '결함 신호 ≈ ① 도달 × ② 귀환 × 결함의 재료 대비, 노이즈는 ③ 배경(밝을수록 샷 노이즈·포화)과 웨이퍼 산포가 정합니다. ',
      h('b', {}, '① 도달'), ' = 조명이 결함 자리에 만드는 빛의 세기(입사광 = 1; 1보다 크면 빛이 모임, 작으면 막히거나 흡수됨). 결함 없는 구조의 빛으로, 3단계 스펙트럼의 "결함 위치 도달"과 같은 정의입니다. 주기 결함 RCWA일 때 괄호 안은 결함이 든 구조에서 결함 안의 빛(강한 결함일수록 ①과 크게 다를 수 있음). ',
      h('b', {}, '② 귀환'), ' = 결함에서 산란된 빛이 렌즈(검출 조리개)로 돌아오는 정도 (상반 정리: 렌즈 방향에서 들어간 빛이 결함 자리에 닿는 세기). ',
      h('b', {}, '③ 배경'), ' = 정상 패턴의 영상 밝기 (반사율; BF는 결함 신호를 간섭으로 키우지만 너무 밝으면 포화로 노출이 줄어듦, DF는 거의 0).'));
  if (!R) return h('div', { style: 'display:flex;flex-direction:column;gap:12px' }, setup,
    h('div', { class: 'panel' }, h('div', { class: 'muted' }, app.busy === 'explore' ? '탐색 중… 파장마다 결과가 들어오는 대로 그립니다.' : '"탐색 시작"을 누르세요.')));
  const all = ranked(R);
  const stale = app.res.exploreKey2 && app.res.exploreKey2 !== exploreKey(P) && !R.partial;
  const baseIds = [...new Set(all.map(c => c.base))];
  const bname = id => P.insp.modes.find(m => m.id === id)?.name || id;
  const xs = R.rows.map(r => r.lam);
  // per mode: the best polarization at each wavelength (SNR), and the light indices (reach of unpolarized light)
  const pick = (r, base, f) => { const ms = r.modes.filter(m => m.id.startsWith(base + '|')); return ms.length ? f(ms) : NaN; };
  const best = ms => Math.max(...ms.map(m => Math.max(m.snr.snr, m.focus?.snr ?? 0)));
  const unp = (ms, k) => (ms.find(m => m.pol === 'unpol') || ms[0]).light?.[k] ?? NaN;
  const series = f => baseIds.map((b, i) => ({ name: bname(b), color: SERIES[i % SERIES.length], xs, ys: R.rows.map(r => pick(r, b, f)) }));
  const th = all[0]?.m.snr.threshold ?? 5;
  const top = all.slice(0, 15);
  const sel = app.ui.exSel ??= new Set();
  const csv = () => saveCSV([['파장 (nm)', '모드', '편광', 'SNR (빠른)', '판정', '제한', '① 도달', '② 귀환', '③ 배경', '신호 (차분 최대)'],
    ...all.map(c => [c.lam, bname(c.base), polName(c.pol), c.snr, c.m.snr.detected ? '검출' : '미검출', c.m.snr.limit, c.m.light?.reach, c.m.light?.ret, c.m.light?.bg, c.m.num.dI_peak])],
  `${safeName(P.name)}_조건탐색.csv`);
  const charts = h('div', { class: 'panel' },
    h('div', { class: 'panel-h' }, h('h2', {}, '파장별 결과'), h('span', { class: 'sp' }), h('button', { class: 'ghost', onclick: csv }, 'CSV'),
      h('span', { class: 'small muted' }, `${R.rows.length}파장${R.partial ? ' · 계산 중' : ''} · 빠른 계산 (검출 샘플 ${R.settings.optics.pupil}, 차수 ${R.settings.nharm})`)),
    lineChart(series(best), { height: 260, xlabel: '파장 (nm)', ylabel: 'SNR (가장 좋은 편광·초점)', legend: true, logY: true, hline: th,
      marks: [...reso].filter(l => xs.includes(l)).map(l => ({ x: l, y: Math.max(...baseIds.map(b => pick(R.rows.find(r => r.lam === l), b, best)).filter(Number.isFinite)), color: SERIES[3], label: '공진' })) }),
    h('div', { class: 'small muted', style: 'margin:4px 0 10px' }, `빨간 점선 = 검출 기준 SNR ${th}. 모드마다 그 파장에서 가장 좋은 편광의 SNR. ▼공진 = 투과 해석 스펙트럼의 공진 파장.`),
    h('div', { style: 'display:grid;grid-template-columns:repeat(auto-fit,minmax(260px,1fr));gap:12px' },
      h('div', {}, h('div', { class: 'small', style: 'font-weight:600' }, '① 도달 (결함 자리의 빛, 입사 = 1)'), lineChart(series(ms => unp(ms, 'reach')), { height: 190, xlabel: '파장 (nm)', ylabel: '|E|²', zeroFloor: true, hline: 1 })),
      h('div', {}, h('div', { class: 'small', style: 'font-weight:600' }, '② 귀환 (렌즈로 돌아오는 정도)'), lineChart(series(ms => unp(ms, 'ret')), { height: 190, xlabel: '파장 (nm)', ylabel: '|E|²', zeroFloor: true, hline: 1 })),
      h('div', {}, h('div', { class: 'small', style: 'font-weight:600' }, '③ 배경 (정상 패턴 밝기)'), lineChart(series(ms => unp(ms, 'bg')), { height: 190, xlabel: '파장 (nm)', ylabel: '반사율', zeroFloor: true }))));
  const row = (c, i) => {
    const ps = preciseSNR(app, c), L = c.m.light || {};
    return h('tr', {},
      h('td', {}, h('input', { type: 'checkbox', checked: sel.has(i), onchange: e => { e.target.checked ? sel.add(i) : sel.delete(i); } })),
      h('td', { class: 'mono' }, i + 1), h('td', { class: 'mono' }, c.lam, reso.has(c.lam) ? h('span', { class: 'small', style: 'color:var(--warn-ink)' }, ' 공진') : null),
      h('td', {}, bname(c.base)), h('td', {}, polName(c.pol)),
      h('td', { class: 'mono', style: `background:${c.snr >= th ? 'var(--good-soft)' : c.snr >= th / 2 ? 'var(--warn-soft)' : 'var(--bad-soft)'}` }, f2(c.snr)),
      h('td', { class: 'mono' }, ps ? h('b', {}, f2(ps.snr)) : '–'),
      h('td', { class: 'mono', title: `초점 0 nm에서 SNR ${f2(c.snr0)}` }, `${Math.round(c.fz || 0)}`),
      h('td', { class: 'mono', title: L.inside != null ? '괄호: 결함 안의 빛 (주기 결함 RCWA로 푼, 결함이 든 구조의 빛)' : '' }, f2(L.reach) + (L.inside != null ? ` (안 ${f2(L.inside)})` : '')), h('td', { class: 'mono' }, f2(L.ret)), h('td', { class: 'mono' }, pct(L.bg)),
      h('td', { class: 'small' }, c.m.snr.limit === 'saturation' ? '포화 (광량 충분)' : '광량'), h('td', { class: 'small' }, mainNoise(c.m.snr)),
      h('td', {}, h('button', { class: 'ghost small', disabled: !!app.busy, title: '이 조건에서 빛이 결함까지 가는 길과 돌아나오는 길을 투과 해석의 "빛 경로" 탭에 그립니다 (모드의 조명·검출 방향 평균)',
        onclick: () => openPath(app, { lam: c.lam, src: 'mode', mode: c.base, mpol: c.pol }, 'explore') }, '빛 경로')));
  };
  const table = h('div', { class: 'panel' },
    h('div', { class: 'panel-h' }, h('h2', {}, 'SNR 순위 (상위 15)'), h('span', { class: 'sp' }),
      h('label', { class: 'small' }, '상위 ', h('input', { type: 'number', min: 1, max: 15, value: E.topN, style: 'width:56px', onchange: e => { E.topN = Math.max(1, Math.min(15, +e.target.value || 5)); ch(); } }), '개 '),
      h('button', { class: 'pri', disabled: !!app.busy || R.partial, title: '이 조건들을 분석 조건 표에 넣고 왼쪽 정밀도 설정으로 결함 검사를 계산합니다 (영상·초점 스윕 포함)', onclick: () => precise(app, I, top.slice(0, E.topN)) }, `상위 ${E.topN}개 정밀 계산`),
      h('button', { class: 'ghost', disabled: !!app.busy || R.partial, onclick: () => { const c = [...sel].map(i => top[i]).filter(Boolean); if (c.length) precise(app, I, c); else app.tray.error('표에서 조건을 체크하세요'); } }, '체크한 조건 정밀 계산')),
    h('div', { style: 'overflow-x:auto' }, h('table', { class: 'tbl' },
      h('thead', {}, h('tr', {}, ...['', '#', 'λ (nm)', '모드', '편광', 'SNR (빠른, 최적 초점)', 'SNR (정밀)', '최적 초점 (nm)', '① 도달', '② 귀환', '③ 배경', '노출 제한', '주된 노이즈', ''].map(t => h('th', {}, t)))),
      h('tbody', {}, ...top.map(row)))),
    h('div', { class: 'small muted', style: 'margin-top:6px;line-height:1.6' },
      '빠른 계산은 조명·검출 방향을 성기게 나눠 순위를 매기는 용도입니다 (절대값은 정밀 계산과 다를 수 있음). "노출 제한: 포화"는 광원이 충분해 센서가 꽉 찰 때까지 노출을 늘린 경우로, 이때 SNR은 비슷해지고 신호가 큰 쪽(광량 여유)이 위로 갑니다. 정밀 계산 결과는 "요약 · SNR" 탭에서 영상과 함께 봅니다.'));
  return h('div', { style: 'display:flex;flex-direction:column;gap:12px' }, setup,
    stale ? h('div', { class: 'note' }, '구조·결함·검출기 설정이 바뀌었습니다 — 아래는 이전 설정의 탐색 결과입니다.') : null, charts, table);
}

const NOISE = { shot: '광자 샷', read: '읽기', wafer: '웨이퍼' };
const mainNoise = s => { const [k, v] = Object.entries(s.share || {}).sort((a, b) => b[1] - a[1])[0] || []; return k ? `${NOISE[k]} ${(100 * v).toFixed(0)}%` : '–'; };
