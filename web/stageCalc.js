// Stage 3 — acoustic transmission of one structure (reference, or the defect structure): pump / probe condition,
// RCWA optical maps (where the pump is absorbed = the sound source, where the probe looks), the 1D effective-medium
// and 3D voxel FDTD, and the results: strain space-time map, cross-section animation, dR/R(t), surface displacement,
// spectrum.
import { h } from '/optic/web/core/util.js';
import { hashOf } from '/optic/web/core/util.js';
import { renderCenter } from './calcViews.js';
import { acKey, missingMats } from './stageCell.js';
import { voxFile } from './voxel.js';

export const DEFAULT_CALC = { pump: 400, probe: 400, tEnd: 800, atten: 1, nharm: 121, which: 'ref', framePs: 10 };
const calcOf = P => (P.phonon.calc = { ...DEFAULT_CALC, ...(P.phonon.calc || {}) });
export const calcKey = app => hashOf([app.cellKey, app.P.phonon.matKey, app.P.phonon.matEdit, { ...calcOf(app.P), framePs: null }]);

export const f32 = b64 => { const s = atob(b64), u = new Uint8Array(s.length); for (let i = 0; i < s.length; i++) u[i] = s.charCodeAt(i); return new Float32Array(u.buffer); };
const i8 = b64 => { const s = atob(b64), u = new Int8Array(s.length); for (let i = 0; i < s.length; i++) u[i] = (s.charCodeAt(i) << 24) >> 24; return u; };
function decode(res) {
  const o = res.optics ? { ...res.optics, dTsec: f32(res.optics.dTsec), dTprof: f32(res.optics.dTprof), sensSec: f32(res.optics.sensSec), sensProf: f32(res.optics.sensProf) } : null;
  const run = r => r && { ...r, t: f32(r.t), dR: f32(r.dR), us: f32(r.us), dRac: f32(r.dRac), usac: f32(r.usac), eta: f32(r.eta), frames: r.frames ? i8(r.frames) : null };
  return { optics: o, r1: run(res.r1), r3: run(res.r3) };
}

export function matsCfg(app) {
  const c = app.cell, out = {};
  for (const id of new Set([...c.ref.mats, ...(c.def?.mats || [])])) out[id] = { key: acKey(app, id), edit: app.P.phonon.matEdit[id] || {} };
  return out;
}

// Runs a job on the server: kind 'optics' | 'run', dims '1d' | '3d'. Results go to app.res3 (partial results shown live).
export async function runCalc(app, kind, dims = '1d') {
  if (app.busy) return;
  const tray = app.tray;
  if (!app.server) { tray.error('계산 서버가 연결되지 않았습니다 — PHONON.bat로 여세요'); return; }
  app.busy = kind; app.renderStage();
  const cell = await app.ensureCell();
  if (!cell) { app.busy = null; app.renderStage(); return; }
  const miss = missingMats(app);
  if (miss.length) { tray.error(`음향 물성이 없는 재료: ${miss.join(', ')} — 셀 · 복셀 단계 오른쪽에서 고르세요`); app.busy = null; app.renderStage(); return; }
  const C = calcOf(app.P), g = C.which === 'def' && cell.def ? cell.def : cell.ref;
  const key = calcKey(app), job = app.job = { cancelled: false };
  tray.start(kind === 'optics' ? 'RCWA 광학 맵' : dims === '3d' ? '3D 계산' : '1D 계산');
  try {
    const r = await fetch('/api/job', { method: 'POST', headers: { 'Content-Type': 'application/json' },
      body: JSON.stringify({ kind, vox: voxFile(g, app.P.name), mats: matsCfg(app), settings: { ...C, dims } }) });
    const { id, error } = await r.json();
    if (!id) throw new Error(error || '작업을 시작하지 못했습니다');
    let seq = -1, fails = 0, lastP = 0;
    const keep = app.res3?.key === key ? app.res3 : null;
    for (;;) {
      await new Promise(res => setTimeout(res, 700));
      if (job.cancelled) { await fetch(`/api/job/${id}/cancel`, { method: 'POST' }); tray.done('계산을 중지했습니다'); break; }
      let st;
      try { st = await (await fetch(`/api/job/${id}?seq=${seq}`)).json(); fails = 0; }
      catch (e) {      // a dropped poll is not a failed job: the server keeps computing; give up only after ~1 min
        if (++fails > 60) throw new Error('계산 서버에 연결할 수 없습니다 (' + e.message + ')');
        tray.progress(lastP, '서버 응답 대기 중…');
        continue;
      }
      lastP = st.progress ?? lastP;
      if (st.status === 'error') throw new Error(st.error);
      if (st.status === 'cancelled') { tray.done('계산을 중지했습니다'); break; }
      tray.progress(st.progress, st.message);
      const got = st.status === 'done' ? st.result : st.partial;
      if (got) {
        seq = st.seq;
        const d = decode(got);
        app.res3 = { key, which: C.which, optics: d.optics || keep?.optics, r1: d.r1 || keep?.r1, r3: d.r3 || (dims === '3d' ? null : keep?.r3), grid: g };
        app.renderStage(); app.renderFlow();
      }
      if (st.status === 'done') { tray.done(`${kind === 'optics' ? '광학 맵' : dims === '3d' ? '3D 계산' : '1D 계산'} 완료 · ${st.elapsed < 90 ? st.elapsed.toFixed(1) + '초' : (st.elapsed / 60).toFixed(1) + '분'}`); break; }
    }
  } catch (e) { tray.error('계산 오류: ' + e.message); console.error(e); }
  app.busy = null; app.renderStage(); app.renderFlow();
}

export function status(app) {
  const r = app.res3;
  if (!r) return ['stale', '아직 계산 안 함'];
  const fresh = r.key === calcKey(app);
  return [fresh ? 'ok' : 'stale', `${fresh ? '' : '(이전 설정) '}${r.which === 'def' ? '결함' : '정상'} · ${r.r3 ? '3D' : r.r1 ? '1D' : '광학 맵'}${r.optics ? ` · R ${(100 * r.optics.R).toFixed(1)}%` : ''}`];
}

export function render(app, root) {
  if (root.dataset.stage !== 'calc') {
    root.dataset.stage = 'calc';
    root.replaceChildren(h('div', { class: 'grid3', style: 'grid-template-columns:290px minmax(0,1fr)' },
      h('div', { class: 'pane left', id: 'kLeft', style: 'padding:12px' }),
      h('div', { class: 'center', id: 'kCenter' })));
  }
  if (!app.cellFresh() && !app.cellBusy && !app.cellFailed()) app.ensureCell();
  renderLeft(app); renderCenter(app);
}

function renderLeft(app) {
  const P = app.P, C = calcOf(P), el = document.getElementById('kLeft'), c = app.cell;
  const set = (k, v) => { C[k] = v; app.changed('calc'); };
  // Number fields commit on every keystroke WITHOUT re-rendering this panel: a re-render on change (blur) replaced the
  // buttons under the mouse, so "edit a value, then click 계산" lost the click and nothing seemed to change.
  const commit = (k, v) => { if (!Number.isFinite(v)) return; C[k] = v; app.changed('calc', { rerender: false }); refresh(); };
  const num = (k, label, step, hint, min = 0, round = false) => h('div', { class: 'field' }, h('label', { title: hint }, label),
    h('input', { type: 'number', step, min, value: C[k],
      oninput: e => { if (e.target.value !== '') commit(k, Math.max(min, round ? Math.round(+e.target.value) : +e.target.value)); },
      onchange: e => { const v = Math.max(min, round ? Math.round(+e.target.value) : +e.target.value); e.target.value = v; commit(k, v); } }));
  const g = c?.ref, busy = !!app.busy;
  const estOf = () => {
    if (!g) return null;
    const cells = g.nx * g.ny * (g.nz + Math.round(300 / g.hz) + 3);
    const vmax = Math.max(...Object.values(matsCfg(app)).map(m => (m.key && app.server?.materials[m.key]?.vL) || 0), 1000);
    const dx = g.hx * 1e-9, dz = g.hz * 1e-9, dt = 0.8 / (vmax * Math.sqrt(2 / dx ** 2 + 1 / dz ** 2));
    return cells * (C.tEnd * 1e-12 / dt) * 2.7e-7;
  };
  const dur = s => (s < 90 ? `${s.toFixed(0)}초` : s < 5400 ? `${(s / 60).toFixed(0)}분` : `${(s / 3600).toFixed(1)}시간`);
  const label3 = () => { const est = estOf(); return `3D 계산 — 실제 형상${est ? ` (약 ${dur(est)})` : ''}`; };
  const btn3 = h('button', { disabled: busy, onclick: () => runCalc(app, 'run', '3d') }, label3());
  const stale = h('div', { class: 'note', style: 'margin-top:8px' }, '보이는 결과는 이전 설정의 결과입니다 — 다시 계산하세요');
  const refresh = () => { btn3.textContent = label3(); stale.hidden = !(app.res3 && app.res3.key !== calcKey(app)); };
  refresh();
  el.replaceChildren(
    h('h2', {}, '측정 조건'),
    c?.def ? h('div', { class: 'field' }, h('label', {}, '계산할 구조'), h('div', { class: 'seg' }, ...[['ref', '정상'], ['def', '결함']].map(([k, l]) =>
      h('button', { class: C.which === k ? 'on' : '', onclick: () => set('which', k) }, l)))) : null,
    h('div', { class: 'pair' }, num('pump', '발생 레이저 λ (nm)', 10, '음파를 만드는 레이저 펄스 (펌프, pump). 흡수된 곳이 순간적으로 데워져 팽창하면서 음파가 생깁니다', 150), num('probe', '측정 레이저 λ (nm)', 10, '시간차를 두고 쏘아 표면 반사율 변화를 읽는 약한 레이저 펄스 (프로브, probe)', 150)),
    h('div', { class: 'pair' }, num('tEnd', '계산 시간 (ps)', 50, '펌프 뒤 몇 ps까지 계산할지. 깊이 z의 에코는 약 2z / (6–7 nm/ps)에 돌아옵니다', 50),
      num('atten', '감쇠 배율', 0.1, '재료표 α₁₀₀에 곱하는 배율 (0이면 무손실). SiO₂ 외 재료는 추정값이라 0.3–3으로 범위를 보세요')),
    num('framePs', '애니메이션 프레임 간격 (ps)', 5, '3D 음파 애니메이션의 프레임 간격. 작을수록 부드럽지만 결과가 커집니다 (계산 결과에는 영향 없음)', 2),
    num('nharm', 'RCWA 차수', 20, 'RCWA 푸리에 차수 개수. 단위셀(셀 < 파장)은 121이면 충분, 슈퍼셀·짧은 파장·금속 채움은 더 필요', 1, true),
    h('h3', {}, '계산'),
    h('div', { style: 'display:grid;gap:6px' },
      h('button', { disabled: busy, onclick: () => runCalc(app, 'optics') }, '빛 흡수 · 측정 감도만 (RCWA, 몇 초)'),
      h('button', { class: 'pri', disabled: busy, onclick: () => runCalc(app, 'run', '1d') }, '1D 계산 — 층별 평균 (빠름)'),
      btn3),
    h('div', { class: 'small muted', style: 'margin-top:8px' },
      '1D 층별 평균: 각 깊이를 가로로 평균한 막으로 계산 (홀에 의한 산란 없음, 빠름). 3D 실제 형상: 복셀 구조 그대로 계산 (홀 산란 포함). 빛 흡수·측정 감도는 두 계산 모두 RCWA로 같습니다. 3D는 1D 결과를 먼저 보여 주고 이어서 계산합니다.'),
    stale);
}
