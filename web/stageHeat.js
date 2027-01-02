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
      d ? d.error || `${d.desc}. 정상 구조와 불량 구조를 함께 계산합니다.` : '불량 구조가 없어 정상 구조만 계산합니다.'),
    h('div', { class: 'pair' },
      num('heatEnd', '계산 시간 (ns)', 0.5, '열을 몇 ns까지 계산할지 정합니다. 레이저 반복 주기(80 MHz이면 12.5 ns)로 정하면 다음 펄스가 오기 전에 열이 얼마나 빠지는지 볼 수 있습니다', 0.01),
      num('rInt', '계면 열저항 (m²K/GW)', 1, '서로 다른 재료가 만나는 면에서 열이 잘 통하지 않는 정도입니다. 보통 1~20이고, 금속과 절연막 사이는 약 5입니다. 박리되었거나 접착이 나쁜 면은 더 큽니다. 0이면 저항이 없습니다', 0)),
    h('div', { class: 'pair' },
      h('button', { class: 'pri', disabled: busy, onclick: () => runHeat(app, '1d') }, '열 계산 1D (빠름)'),
      h('button', { disabled: busy, onclick: () => runHeat(app, '3d') }, '열 계산 3D')),
    stopOrNote(app),
    h('div', { class: 'small muted', style: 'margin-top:8px' }, '레이저 파장, 펄스 에너지 밀도, 광학 계산 방식은 3단계에서 정한 것을 씁니다. 1D는 층마다 평균한 구조라 열이 옆으로 퍼지지 않고, 3D는 실제 형상으로 계산합니다.'),
    h('div', { class: 'small muted', style: 'margin-top:6px' }, '레이저로 뜨거워진 구조에서 열이 기판으로 빠져나가는 과정과, 온도 때문에 반사율이 변하는 신호(열반사)를 계산합니다. 불량 구조가 있으면 4단계 판정 표에도 열반사 결과가 추가됩니다.'));
}
