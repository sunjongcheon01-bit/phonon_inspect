// Stage 2 panel "재료 물성 (파장별)": n, k, penetration depth, permittivity and the bare-surface reflectance of the
// optical materials versus wavelength, for the structure's materials and any others picked; tables saved as CSV
// (one material in the format the n, k import reads, or all shown side by side) and outside n, k data loaded.
import { h } from '../core/util.js';
import { OPT_MATS, nkAt, extrapolated, LAM_MIN, LAM_MAX, isCustom, customOf } from '../model/materials.js';
import { lineChart, SERIES } from './plot.js';
import { saveCSV, safeName } from './export.js';

const QTYS = [
  ['nk', 'n, k', '굴절률 n (빛이 느려지는 정도)과 흡광 계수 k (흡수)'],
  ['pen', '침투 깊이', '빛 세기가 1/e로 줄어드는 깊이 λ/(4πk), 로그 눈금. 두꺼운 막이 이보다 두꺼우면 빛이 바닥까지 거의 못 감'],
  ['eps', '유전율 ε', 'ε = (n + ik)²: ε1 = n² − k² (음수면 금속처럼 반사), ε2 = 2nk (흡수)'],
  ['R', '표면 반사율', '공기에서 수직으로 들어온 빛이 그 재료의 두꺼운 덩어리 표면에서 반사되는 몫 |(N−1)/(N+1)|²'],
];

const label = id => (isCustom(id) ? `${customOf(id)?.name || '측정값'} (측정)` : OPT_MATS[id]?.name || id);
const valid = id => (isCustom(id) ? !!customOf(id) : !!OPT_MATS[id]);

// The materials on the charts: the structure's (studio name -> optical id) and the extra ones picked here.
function shown(app) {
  const v = app.ui.mprop, map = app.matMap(), out = [], seen = new Set();
  for (const m of app.P.materials) {
    const id = map[m.id];
    if (!id || seen.has(id) || !valid(id) || v.hidden.includes(id)) continue;
    seen.add(id); out.push({ id, name: `${m.name} · ${label(id)}` });
  }
  for (const id of v.extra) if (!seen.has(id) && valid(id) && !v.hidden.includes(id)) { seen.add(id); out.push({ id, name: label(id) }); }
  return out;
}
function candidates(app) {
  const map = app.matMap(), ids = new Set();
  for (const m of app.P.materials) if (map[m.id] && valid(map[m.id])) ids.add(map[m.id]);
  return ids;
}

const grid = (a, b, step) => { const out = []; for (let l = a; l <= b + 1e-9; l += step) out.push(+l.toFixed(3)); return out; };

function values(id, lams, q) {
  return lams.map(l => {
    const [n, k] = nkAt(id, l);
    if (q === 'n') return n;
    if (q === 'k') return k;
    if (q === 'pen') return k > 1e-6 ? l / (4 * Math.PI * k) : NaN;
    if (q === 'e1') return n * n - k * k;
    if (q === 'e2') return 2 * n * k;
    return ((n - 1) ** 2 + k * k) / ((n + 1) ** 2 + k * k);
  });
}

// One material as lam, n, k (the format the n, k import reads back).
function saveOne(id, a, b) {
  const lams = grid(a, b, 1);
  saveCSV([['파장 (nm)', 'n', 'k'], ...lams.map(l => [l, ...nkAt(id, l).map(v => +v.toFixed(6))])], `${safeName(label(id))}_nk.csv`);
}
function saveAll(list, a, b) {
  const lams = grid(a, b, 1);
  const hdr = ['파장 (nm)', ...list.flatMap(m => [`${m.name} n`, `${m.name} k`, `${m.name} 침투 깊이 (nm)`])];
  saveCSV([hdr, ...lams.map(l => [l, ...list.flatMap(m => { const [n, k] = nkAt(m.id, l); return [+n.toFixed(6), +k.toFixed(6), k > 1e-6 ? +(l / (4 * Math.PI * k)).toFixed(2) : null]; })])], '재료_물성.csv');
}

// loadNK(app) -> new custom table id (stage 2's importer); refresh(): redraw the stage.
export function matPropsPanel(app, loadNK, refresh) {
  const v = app.ui.mprop ??= { q: 'nk', extra: [], hidden: [], lam0: LAM_MIN, lam1: LAM_MAX, open: true };
  const lam = +app.P.calc.lam;
  const list = shown(app);
  const a = Math.max(LAM_MIN, Math.min(+v.lam0 || LAM_MIN, LAM_MAX - 10)), b = Math.min(LAM_MAX, Math.max(+v.lam1 || LAM_MAX, a + 10));
  const lams = grid(a, b, Math.max(1, (b - a) / 400));
  const color = i => SERIES[i % SERIES.length];
  const chart = (q, ylabel, logY = false) => lineChart(list.map((m, i) => ({ name: m.name, color: color(i), xs: lams, ys: values(m.id, lams, q) })),
    { height: 230, xlabel: '파장 (nm)', ylabel, logY, vline: lam >= a && lam <= b ? lam : null, legend: false, zeroFloor: !logY && q !== 'e1' });
  let charts;
  if (!list.length) charts = [h('div', { class: 'muted' }, '그릴 재료가 없습니다. 오른쪽에서 구조 재료의 광학 재료를 고르거나, 아래에서 재료를 추가하세요.')];
  else if (v.q === 'nk') charts = [chart('n', '굴절률 n'), chart('k', '흡광 계수 k')];
  else if (v.q === 'eps') charts = [chart('e1', 'ε1 = n² − k²'), chart('e2', 'ε2 = 2nk')];
  else if (v.q === 'pen') charts = [chart('pen', '침투 깊이 (nm, 로그)', true)];
  else charts = [chart('R', '표면 반사율 (수직 입사)')];
  const twoUp = charts.length === 2;
  const struct = candidates(app), customs = Object.entries(app.P.customNK || {});
  const addSel = h('select', { onchange: e => { const id = e.target.value; if (id === '__load') { loadNK(app).then(nid => { if (nid) { v.extra.push('custom:' + nid); app.changed('calc'); } else refresh(); }); return; } if (id) { if (!v.extra.includes(id)) v.extra.push(id); v.hidden = v.hidden.filter(x => x !== id); refresh(); } } },
    h('option', { value: '' }, '+ 재료 추가…'),
    h('optgroup', { label: '문헌값 (refractiveindex.info)' }, ...Object.entries(OPT_MATS).map(([k, o]) => h('option', { value: k }, o.name))),
    h('optgroup', { label: '측정값·섞은 재료' }, ...customs.map(([id, c]) => h('option', { value: 'custom:' + id }, c.name)), h('option', { value: '__load' }, '+ 외부 n, k 파일 불러오기…')));
  // the structure's materials that are hidden, to show them again
  const hiddenStruct = [...struct].filter(id => v.hidden.includes(id));
  const chip = (m, i) => {
    const ext = isCustom(m.id) ? null : (OPT_MATS[m.id]?.extrap || []).map(([x, y]) => `${x}–${y} nm`).join(', ');
    const src = isCustom(m.id) ? customOf(m.id)?.src : OPT_MATS[m.id]?.src;
    const [n, k] = nkAt(m.id, lam);
    return h('div', { class: 'small', style: 'display:inline-flex;gap:6px;align-items:center;border:1px solid var(--line);border-radius:8px;padding:2px 4px 2px 8px;max-width:100%',
      title: `${src || ''}\nλ ${lam} nm: n ${n.toFixed(3)} · k ${k.toFixed(3)}${ext ? `\n데이터 없이 외삽한 구간: ${ext}` : ''}${extrapolated(m.id, lam) ? `\nλ ${lam} nm는 외삽 구간입니다` : ''}` },
      h('span', { style: `flex:none;display:inline-block;width:10px;height:10px;border-radius:2px;background:${color(i)}` }),
      h('span', { style: 'overflow:hidden;text-overflow:ellipsis;white-space:nowrap' }, m.name),
      h('button', { class: 'ghost small', style: 'flex:none;white-space:nowrap;padding:1px 6px', title: '이 재료의 n, k를 1 nm 간격 CSV로 저장 (다시 불러올 수 있는 형식)', onclick: () => saveOne(m.id, a, b) }, '저장'),
      h('button', { class: 'ghost small', style: 'flex:none;padding:1px 6px', title: '그래프에서 빼기', onclick: () => { v.extra = v.extra.filter(x => x !== m.id); if (struct.has(m.id)) v.hidden.push(m.id); refresh(); } }, '✕'));
  };
  const rng = (k, l) => h('label', { class: 'small', style: 'display:inline-flex;gap:4px;align-items:center' }, l,
    h('input', { type: 'number', step: 10, min: LAM_MIN, max: LAM_MAX, value: v[k], style: 'width:70px', onchange: e => { v[k] = +e.target.value; refresh(); } }));
  return h('div', { class: 'panel' },
    h('div', { class: 'panel-h' }, h('h2', {}, '재료 물성 (파장별)'), h('span', { class: 'sp' }),
      h('div', { class: 'seg' }, ...QTYS.map(([k, l, t]) => h('button', { class: v.q === k ? 'on' : '', title: t, onclick: () => { v.q = k; refresh(); } }, l))),
      rng('lam0', 'λ'), rng('lam1', '–'),
      h('button', { class: 'ghost', title: '그래프의 재료들: 1 nm 간격 n, k, 침투 깊이를 한 표로', onclick: () => saveAll(list, a, b), disabled: !list.length }, 'CSV 저장')),
    h('div', { style: 'display:flex;gap:6px;flex-wrap:wrap;align-items:center;margin-bottom:8px' }, ...list.map(chip), addSel,
      hiddenStruct.length ? h('button', { class: 'ghost small', onclick: () => { v.hidden = v.hidden.filter(x => !struct.has(x)); refresh(); } }, `구조 재료 다시 보이기 (${hiddenStruct.length})`) : null),
    h('div', { style: `display:grid;grid-template-columns:${twoUp ? 'repeat(auto-fit, minmax(300px, 1fr))' : '1fr'};gap:12px` }, ...charts),
    h('div', { class: 'small muted', style: 'margin-top:6px' }, QTYS.find(q => q[0] === v.q)[2], `. 점선 = 지금 계산 파장 λ ${lam} nm. `,
      '재료 칩의 "저장"은 그 재료 하나를 파장·n·k 세 열 CSV로 저장하고, 이 파일은 "외부 n, k 파일 불러오기"로 다시 불러올 수 있습니다. 불러온 외부 데이터는 오른쪽 광학 재료 목록에서 구조 재료에 지정할 수 있고 프로젝트에 함께 저장됩니다.'));
}
