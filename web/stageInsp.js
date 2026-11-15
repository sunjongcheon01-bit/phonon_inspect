// Stage 4 — single-contact defect (supercell). Planned (P4): an N x N tiling of the unit cell with only the centre
// contact defective, so the defect's scattered wave and the probe spot weighting are computed for real. For now this
// page ESTIMATES the single-contact signal from the stage-3 array result: one defective contact among those under the
// laser spot gives roughly the array signal times the centre contact's share of the spot (linear, no neighbour
// coupling), and shows what the supercell computation would cost.
import { h } from '/optic/web/core/util.js';
import { pairOf, verdict, grade, chip } from './compareViews.js';
import { defOf, speed } from './settings.js';
import { estimates } from './stageCalc.js';

const singleOf = P => { const s = (P.phonon.single ??= {}); if (s.spot === undefined) s.spot = 2000; if (s.tiles === undefined) s.tiles = 5; return s; };
const dur = s => (s < 90 ? `${Math.max(1, s).toFixed(0)}초` : s < 5400 ? `${(s / 60).toFixed(0)}분` : `${(s / 3600).toFixed(1)}시간`);
const bytes = b => (b < 1e9 ? `${(b / 1e6).toFixed(0)} MB` : `${(b / 1e9).toFixed(1)} GB`);

// area per contact (nm²) from the detected lattice, or null (uniform films, line patterns). No repeat found inside
// the drawn area (e.g. one hole drawn): the area itself is the repeat, assumed to hold one contact.
function cellArea(app) {
  const c = app.cell;
  if (!c || c.uniform || c.oneD || !c.a1 || !c.a2) return null;
  return Math.abs(c.a1[0] * c.a2[1] - c.a1[1] * c.a2[0]) || null;
}
// Gaussian pump and probe with 1/e² diameter d: their product has the effective area pi d² / 16; the centre contact
// covers A_cell of it.
const share = (d, A) => Math.min(1, A / (Math.PI * d * d / 16));

function estimate(app) {
  const A = cellArea(app), p = pairOf(app), S = singleOf(app.P);
  if (!A || !p) return { A, p, S };
  const f = share(S.spot, A), v = verdict(app, p), I = defOf(app.P);
  const rows = v.rows.map(x => { const val = x.val == null ? null : x.val * f; return { ...x, single: val, g1: grade(val, x.kind === 'opt' ? I.noiseR : I.noiseA) }; });
  return { A, p, S, f, rows };
}

export function status(app) {
  const e = estimate(app);
  if (!e.rows) return ['stale', '추정 (3단계 결함 결과 필요)'];
  const best = e.rows.find(x => x.g1?.[1] === 'ok') ? '보일 수 있음' : e.rows.find(x => x.g1?.[1] === 'warn') ? '경계' : '안 보임';
  return ['stale', `추정: ${best} (슈퍼셀 계산은 다음 단계)`];
}

export function render(app, root) {
  if (root.dataset.stage !== 'insp') {
    root.dataset.stage = 'insp';
    root.replaceChildren(h('div', { class: 'grid3', style: 'grid-template-columns:300px minmax(0,1fr)' },
      h('div', { class: 'pane left', id: 'iLeft', style: 'padding:12px' }),
      h('div', { class: 'center', id: 'iCenter' })));
  }
  if (!app.cellFresh() && !app.cellBusy && !app.cellFailed()) app.ensureCell();
  renderLeft(app); renderCenter(app);
}

function renderLeft(app) {
  const el = document.getElementById('iLeft'), S = singleOf(app.P);
  const num = (k, label, step, hint, min) => h('div', { class: 'field' }, h('label', { title: hint }, label),
    h('input', { type: 'number', step, min, value: S[k], oninput: e => { const v = +e.target.value; if (e.target.value !== '' && Number.isFinite(v) && v >= min) { singleOf(app.P)[k] = v; app.changed('single', { rerender: false }); renderCenter(app); } } }));
  el.replaceChildren(
    h('h2', {}, '단일 콘택 결함'),
    h('div', { class: 'small muted', style: 'margin-bottom:8px' }, '3단계는 계산 셀이 반복되므로 모든 홀이 같은 결함(배열 결함)입니다. 실제로는 레이저 점 안의 많은 콘택 중 하나만 불량인 경우가 많습니다. 여기서는 그 경우를 봅니다.'),
    num('spot', '레이저 점 지름 (nm, 1/e²)', 100, '발생 · 측정 레이저 점의 지름 (가우시안 빔, 세기가 1/e²로 떨어지는 지름). 피코초 초음파 장비는 보통 1–3 µm', 100),
    num('tiles', '슈퍼셀 크기 N (N × N 콘택)', 1, '다음 단계(슈퍼셀 계산)에서 단위셀을 N × N으로 이어 붙이고 가운데 하나만 결함으로 둡니다. 비용 추정에만 쓰입니다', 3),
    h('div', { class: 'note', style: 'margin-top:10px' }, '지금은 추정만 합니다: 배열 결함 신호 × (가운데 콘택이 레이저 점에서 차지하는 비율). 이웃 콘택과의 결합 · 산란은 빠져 있습니다. 슈퍼셀 실제 계산은 다음 단계(P4)에서 붙입니다.'));
}

function renderCenter(app) {
  const el = document.getElementById('iCenter'); if (!el) return;
  const e = estimate(app), S = e.S, body = [];
  if (!app.cell) body.push(h('div', { class: 'muted' }, '셀 · 복셀을 계산하는 중입니다…'));
  else if (!e.A) body.push(h('div', { class: 'muted' }, app.cell.oneD ? '선(라인) 패턴입니다 — 콘택 하나의 개념이 없어 단일 콘택 추정을 하지 않습니다.' : '막만 있는 구조입니다 — 콘택이 없어 단일 콘택 추정을 하지 않습니다.'));
  else {
    const nSpot = Math.PI * (S.spot / 2) ** 2 / e.A, f = share(S.spot, e.A);
    body.push(h('table', { class: 'kvt', style: 'margin-bottom:12px' },
      ...[['콘택 하나의 면적', `${(e.A / 1e3).toFixed(1)} × 10³ nm² (피치 ≈ ${Math.sqrt(e.A).toFixed(0)} nm)`],
        ['레이저 점 안 콘택 수', `약 ${nSpot.toFixed(0)}개 (지름 ${S.spot} nm 원 안)`],
        ...(app.cell.nonPeriodic ? [['', '그린 영역 하나에 콘택 1개로 가정 (영역 안에서 반복을 찾지 못함)']] : []),
        ['가운데 콘택의 몫', `${(100 * f).toPrecision(2)} % (발생 × 측정 가우시안 겹침, 유효 면적 πd²/16 기준)`]]
        .map(([k, v]) => h('tr', {}, h('td', { style: 'padding:3px 10px 3px 0' }, k), h('td', { class: 'mono' }, v)))));
    if (!e.rows) body.push(h('div', { class: 'muted' }, '3단계에서 결함을 정하고 정상 · 결함을 계산하면 (1D 몇 초) 단일 콘택 신호를 추정합니다.'));
    else {
      body.push(h('div', { class: 'small muted', style: 'margin-bottom:6px' }, `${e.p.pair?.desc || ''} — 3단계 배열 결함 결과에서 추정${e.p.fresh ? '' : ' (3단계 결과가 이전 설정의 것입니다)'}`),
        h('table', { class: 'kvt', style: 'width:100%;border-collapse:collapse' },
          h('tr', {}, ...['검사 방식', '배열 결함 (3단계)', '단일 콘택 (추정)', '단일 판정'].map(t => h('th', { style: 'text-align:left;padding:6px;border-bottom:1px solid var(--line)' }, t))),
          ...e.rows.map(x => h('tr', {},
            h('td', { style: 'padding:6px' }, x.name),
            h('td', { style: 'padding:6px' }, h('span', { class: 'mono' }, x.val == null ? '—' : x.val.toPrecision(3) + ' % '), x.g ? chip(x.g) : ''),
            h('td', { class: 'mono', style: 'padding:6px' }, x.single == null ? '—' : x.single < 0.01 ? x.single.toExponential(1) + ' %' : x.single.toPrecision(2) + ' %'),
            h('td', { style: 'padding:6px' }, x.g1 ? chip(x.g1) : '—')))));
    }
    const est = estimates(app);
    if (est) {
      const n2 = S.tiles * S.tiles;
      body.push(h('h3', {}, `슈퍼셀 ${S.tiles} × ${S.tiles} 계산 비용 (다음 단계, 정상 · 결함 함께)`),
        h('div', { class: 'small' }, `3D: 약 ${dur(est.t3 / (est.pair ? 1 : speed(app).pair) * speed(app).pair * n2)}, 메모리 약 ${bytes(est.mem3 / (est.pair ? 2 : 1) * 2 * n2)} (단위셀의 ${n2}배). 1D 층별 평균은 가운데 결함이 평균에 1/${n2}로 묻혀 의미가 없어, 단일 콘택은 3D로만 봅니다.`),
        h('div', { class: 'small muted', style: 'margin-top:4px' }, '다음 단계에서 줄이는 방법: 결함 아래 깊이만 계산 (깊이 자르기), 빠른 계산 커널, 광학은 단위셀 결과를 이어 붙여 재사용.'));
    }
  }
  el.replaceChildren(h('div', { class: 'panel' }, h('h2', { style: 'margin-top:0' }, '단일 콘택 결함 — 추정'), ...body));
}
