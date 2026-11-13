// Stage 4 — defect inspection (U-c): reference vs defect dR/R, difference signal and best time window, landing-depth
// and attenuation sweeps, optical (static R, RCWA) vs acoustic verdict. Placeholder for now.
import { h } from '/optic/web/core/util.js';

export function render(app, root) {
  root.dataset.stage = 'insp';
  root.replaceChildren(h('div', { style: 'padding:24px;max-width:760px' },
    h('h2', {}, '결함 검사 (다음 단계 U-c)'),
    h('div', { class: 'muted' }, '여기에 들어올 것: 정상 / 결함 ΔR/R 비교와 차이 신호, 최적 시간 창과 예상 에코 시간, 착지 깊이·감쇠 스윕, 광학(정적 반사율) 대 음향 판정 표, 단일 홀 슈퍼셀 결과.')));
}
