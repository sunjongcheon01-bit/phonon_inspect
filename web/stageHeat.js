// Stage 5 — heat: how the absorbed pump energy spreads and leaves the structure, and the thermoreflectance signal
// (reflectance changing with temperature). Heat settings (time, interface resistance) and the 1D / 3D heat jobs; with a
// defective structure (the stage-1 defect case) the normal and the defective structure are computed together. The
// verdict row "열반사" of stage 4 reads these results. Views: heatViews.js (time traces, depth x time map, 3D sections,
// repeated-pulse pile-up, top-down surface temperature).
import { h } from '/optic/web/core/util.js';
import { calcOf, setCalc, defectDef, hasDefect } from './settings.js';
import { runHeat, stopOrNote } from './stageCalc.js';
import { heatView, heatKey } from './heatViews.js';

export function status(app) {
  const H = app.res3heat;
  if (!H?.ref) return ['stale', app.busy === 'heat' ? '계산 중…' : '아직 계산 안 함'];
  const fresh = H.ref.key === heatKey(app, 'ref') && (!hasDefect(app) || H.def?.key === heatKey(app, 'def'));
  return [fresh ? 'ok' : 'stale', `${fresh ? '' : '(이전 설정) '}${H.def ? '정상 + 불량' : '정상'} · ${H.ref.dims.toUpperCase()} · ${(H.ref.tEnd / 1000).toFixed(1)} ns`];
}

export function render(app, root) {
  if (root.dataset.stage !== 'heat') {
    root.dataset.stage = 'heat';
    root.replaceChildren(h('div', { class: 'grid3', style: 'grid-template-columns:300px minmax(0,1fr)' },
      h('div', { class: 'pane left', id: 'hLeft', style: 'padding:12px' }),
      h('div', { class: 'center', id: 'hCenter' })));
  }
  if (!app.cellFresh() && !app.cellBusy && !app.cellFailed()) app.ensureCell();
  renderLeft(app);
  const el = document.getElementById('hCenter');
  el.replaceChildren(h('div', { class: 'panel' }, heatView(app)));
}

function renderLeft(app) {
  const el = document.getElementById('hLeft'), C = calcOf(app.P), busy = !!app.busy, d = defectDef(app);
  const num = (k, label, step, hint, min) => h('div', { class: 'field' }, h('label', { title: hint }, label),
    h('input', { type: 'number', step, min, value: C[k], onchange: e => { const v = Math.max(min, +e.target.value); if (Number.isFinite(v)) setCalc(app, k, v); } }));
  el.replaceChildren(
    h('h2', {}, '열 (확산 · 열반사)'),
    h('div', { class: d?.error ? 'note err' : 'small muted', style: 'margin-bottom:8px' },
      d ? d.error || `${d.desc} — 정상 구조와 불량 구조를 함께 계산합니다.` : '불량 구조 없음: 정상 구조만 계산합니다.'),
    h('div', { class: 'pair' },
      num('heatEnd', '계산 시간 (ns)', 0.5, '열을 몇 ns까지 계산할지. 레이저 반복 주기(80 MHz면 12.5 ns) 동안 열이 얼마나 빠지는지 봅니다', 0.01),
      num('rInt', '계면 열저항 (m²K/GW)', 1, '서로 다른 재료 사이 계면의 열저항 (Kapitza). 0이면 없음. 보통 1–20 (금속/유전체 ~5, 불량 · 박리 계면은 더 큼)', 0)),
    h('div', { class: 'pair' },
      h('button', { class: 'pri', disabled: busy, onclick: () => runHeat(app, '1d') }, '열 계산 1D (빠름)'),
      h('button', { disabled: busy, onclick: () => runHeat(app, '3d') }, '열 계산 3D')),
    stopOrNote(app),
    h('div', { class: 'small muted', style: 'margin-top:8px' }, '발생 레이저 파장 · 펄스 에너지 밀도 · 광학 계산 방식은 3단계 측정 조건을 씁니다. 1D는 층별 평균(가로로 열이 퍼지는 것 없음), 3D는 실제 형상.'),
    h('div', { class: 'small muted', style: 'margin-top:6px' }, '흡수된 발생 레이저 에너지가 퍼지고 기판으로 빠져나가는 과정, 열반사 신호(온도로 바뀌는 반사율)를 계산합니다. 불량 구조가 있으면 열반사 정상 · 불량 비교가 4단계 판정표에도 들어갑니다. 반복 펄스 열 쌓임의 spot size는 4단계에서 정합니다.'));
}
