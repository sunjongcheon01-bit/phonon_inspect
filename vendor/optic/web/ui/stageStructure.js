// Stage 1 — structure and defects in one list: process steps of a Cell Stack Studio project (templates are array
// structures) with defect steps between them (geom/defects.js; later steps act on the defect), 3D view and a
// vertical cross-section. The reference structure (all defect steps off) is what the unit cell and the RCWA use;
// the defect structure minus the reference is the defect the inspection stage computes.
import { h, svgEl } from '../core/util.js';
import { varEnv, TYPE_INFO, DEFAULTS, uid, ev, mf } from '../geom/studio.js';
import { ARRAY_TEMPLATES } from '../geom/templates.js';
import { DEFECT_KINDS, DEFECT_DEFAULTS, DEFECT_FIELDS } from '../geom/defects.js';
import { buildKey, activeCase } from '../core/state.js';
import { fieldForm, stepFields, varsEditor, materialsEditor, ensureMaterial } from './props.js';
import { View3D } from './view3d.js';
import { drawSection, resetSectionView, SEC_HINT } from './section.js';

// Build state shown for the current selection and view mode ('def' defect structure, 'ref' reference, 'diff').
function shownState(app) {
  const b = app.build; if (!b) return null;
  const sel = app.ui.sel, mode = app.ui.vmode || 'def';
  let i = b.ref.length - 1;
  if (sel?.type === 'defect') {
    if (mode !== 'ref' && b.def?.defStates[sel.id]) return b.def.defStates[sel.id];
    const d = activeCase(app.P).items.find(x => x.id === sel.id);
    i = Math.max(0, app.P.steps.findIndex(s => s.id === d?.afterStep));
  } else if (sel?.type === 'step') i = Math.max(0, app.P.steps.findIndex(s => s.id === sel.id));
  if (mode !== 'ref' && b.def && i >= b.def.first && b.def.states[i]) return b.def.states[i];
  return b.ref[i];
}

function envFor(app, idx) {
  const b = app.build, { env } = varEnv(app.P);
  const st = b?.ref[Math.max(0, idx - 1)] || b?.ref[0];
  return { ...env, top: st?.top ?? 0, bottom: st?.bottom ?? 0, W: b?.W ?? 0, D: b?.D ?? 0 };
}

export function render(app, root) {
  if (root.dataset.stage !== 'structure') {
    root.dataset.stage = 'structure';
    const list = h('div', { class: 'pane left', id: 'sList' });
    const vp = app.ui.vpEl || (app.ui.vpEl = h('div', { class: 'vp' }));
    const ov = h('div', { class: 'ov', id: 'sOv' });
    const hint = h('div', { class: 'hint', id: 'sHint' });
    const busy = h('div', { class: 'busy', id: 'sBusy', hidden: true }, h('div', {}, h('b', {}, '구조 계산 중'),
      h('div', { class: 'small muted' }, '공정이 많으면 수십 초 걸립니다.')));
    const secSvg = svgEl('svg');
    vp.style.minHeight = '0';                  // the drag bar sets the height (.vp keeps 280 px elsewhere)
    const top3d = h('div', { class: 'vp', style: 'padding:0;border:0;background:none;display:flex;flex-direction:column;position:relative;min-height:160px' }, vp, ov, hint, busy);
    const secBox = h('div', { class: 'panel sec', style: 'min-height:140px' }, h('div', { class: 'panel-h', id: 'sSecHead' }),
      h('div', { style: 'height:calc(100% - 34px);position:relative' }, secSvg, app.ui.secRead = h('div', { class: 'sec-read' }, SEC_HINT)));
    const center = h('div', { class: 'center', style: 'gap:2px' }, top3d, splitter(top3d, secBox), secBox);
    const insp = h('div', { class: 'pane right', id: 'sInsp' });
    root.replaceChildren(h('div', { class: 'grid3' + (app.ui.big ? ' big' : ''), id: 'sGrid' }, list, center, insp));
    if (!app.ui.bigKey) { app.ui.bigKey = true; document.addEventListener('keydown', e => { if (e.key === 'Escape' && app.ui.big && app.stage === 'structure') setBig(app, false); }); }
    app.ui.secSvg = secSvg;
    if (!app.ui.view3d) app.ui.view3d = new View3D(vp);
    app.ui.view3d.onPick = p => pick(app, p);
    const v3 = app.ui.view3d, name = id => app.P.materials.find(m => m.id === id)?.name || id;
    const f1 = v => (Math.abs(v) >= 100 ? v.toFixed(1) : v.toFixed(2));
    v3.onHover = h3 => {
      const el = document.getElementById('sHint'); if (!el) return;
      if (!h3) { el.textContent = hintText(app); return; }
      const top = v3.dims?.top ?? 0, p = h3.p;
      el.textContent = `X ${f1(p.x)} · Y ${f1(p.y)} · Z ${f1(p.z)} nm (표면에서 ${f1(top - p.z)} nm 아래) · ${name(h3.mat)}`;
    };
    app.ui.inspFor = null;
  }
  renderList(app);
  renderViews(app);
  renderInspector(app);
}
// Drag bar between the 3D view and the section: the 3D share of the height (kept in the browser). Double-click
// restores the default; arrow keys move it in steps.
const SPLIT_KEY = 'aos.split3d', SPLIT_DEFAULT = 0.58;
function splitter(a, b) {
  const set = r => { r = Math.min(0.85, Math.max(0.15, r)); a.style.flex = `${r * 100} 1 0`; b.style.flex = `${(1 - r) * 100} 1 0`; return r; };
  const save = r => { try { localStorage.setItem(SPLIT_KEY, String(r)); } catch {} };
  let r = SPLIT_DEFAULT;
  try { r = +localStorage.getItem(SPLIT_KEY) || SPLIT_DEFAULT; } catch {}
  r = set(r);
  const bar = h('div', { class: 'split-h', role: 'separator', 'aria-orientation': 'horizontal', 'aria-label': '3D와 단면의 높이 조절', tabindex: 0,
    title: '드래그해서 3D와 단면의 높이 조절 · 더블클릭하면 기본 크기',
    ondblclick: () => { r = set(SPLIT_DEFAULT); save(r); },
    onkeydown: e => { const d = e.key === 'ArrowUp' ? -0.03 : e.key === 'ArrowDown' ? 0.03 : 0; if (d) { e.preventDefault(); r = set(r + d); save(r); } } });
  bar.addEventListener('pointerdown', e => {
    if (e.button !== 0) return;
    e.preventDefault();
    const box = a.parentElement.getBoundingClientRect(), y0 = a.getBoundingClientRect().top, H = box.height - bar.offsetHeight - 4;
    bar.classList.add('drag'); bar.setPointerCapture(e.pointerId);
    const move = ev => { r = set((ev.clientY - y0) / H); };
    const up = () => { bar.classList.remove('drag'); bar.removeEventListener('pointermove', move); bar.removeEventListener('pointerup', up); bar.removeEventListener('pointercancel', up); save(r); };
    bar.addEventListener('pointermove', move); bar.addEventListener('pointerup', up); bar.addEventListener('pointercancel', up);
  });
  return bar;
}

const hintText = app => (app.ui.sel?.type === 'defect' ? '구조 표면을 클릭하면 결함 위치가 바뀝니다 · 드래그: 회전 · 휠: 확대' : '드래그: 회전 · 휠: 확대 · 오른쪽 드래그: 이동');

/* ---------------- list ---------------- */
function renderList(app) {
  const P = app.P, el = document.getElementById('sList'), c = activeCase(P);
  const sel = app.ui.sel, errs = app.build?.errors || {};
  const select = s => {
    // the section goes to a defect when it is picked (unless turned off): its slice height or its vertical cut
    const sec = app.ui.sec;
    if (s?.type === 'defect' && sec && sec.follow !== false && app.build?.def?.boxOf?.[s.id]) { sec.pos = null; sec.keep = false; }
    app.ui.sel = s; renderList(app); renderViews(app); renderInspector(app);
  };
  const caseChips = h('div', { class: 'chips' },
    ...P.defects.cases.map(k => h('span', { class: 'chip def' + (k.id === c.id ? ' on' : ''), title: '결함 케이스 전환 (검사 단계는 선택한 케이스를 계산)',
      onclick: () => { P.defects.active = k.id; app.ui.sel = null; app.changed('geom'); } }, `${k.name} (${k.items.length})`)),
    h('button', { class: 'icon', title: '새 결함 케이스 (결함 없는 빈 케이스)', onclick: () => {
      const k = { id: uid(), name: `결함 케이스 ${P.defects.cases.length + 1}`, items: [] };
      P.defects.cases.push(k); P.defects.active = k.id; app.ui.sel = null; app.changed('geom');
    } }, '+'));
  const head = h('div', { class: 'plist-head' },
    h('div', { style: 'display:flex;gap:6px' },
      h('select', { style: 'flex:1', title: '어레이 구조 템플릿', onchange: e => {
        const k = e.target.value; if (!k) return;
        app.loadProject({ ...ARRAY_TEMPLATES[k].make(), tpl: k });
      } }, h('option', { value: '' }, '템플릿 불러오기…'), ...Object.entries(ARRAY_TEMPLATES).map(([k, t]) => h('option', { value: k }, t.label))),
      h('button', { class: 'ghost', title: '프로젝트 설정 (영역, 변수, 재료)', onclick: () => select(null) }, '설정')),
    h('div', { class: 'small muted' }, '광학 계산은 결함 없는 구조(참조)가 끝없이 반복되는 어레이라고 보고, 결함은 그 위의 국소 변화로 계산합니다. 공정 단계 사이 "+ 결함"으로 결함을 그립니다.'),
    h('div', { class: 'small', style: 'margin-top:6px;font-weight:600' }, '결함 케이스'),
    caseChips);
  const rows = [];
  const byStep = new Map();
  for (const d of c.items) { if (!byStep.has(d.afterStep)) byStep.set(d.afterStep, []); byStep.get(d.afterStep).push(d); }
  const addDefectAfter = stepId => {
    const d = { id: uid(), kind: 'particle', afterStep: stepId, on: true, ...structuredClone(DEFECT_DEFAULTS.particle) };
    if (app.cell) { d.x = app.cell.center[0].toFixed(1); d.y = app.cell.center[1].toFixed(1); }
    ensureMaterial(P, d.mat);
    c.items.push(d); app.ui.sel = { type: 'defect', id: d.id }; app.changed('geom');
  };
  P.steps.forEach((s, i) => {
    rows.push(h('div', { class: 'row' + (sel?.type === 'step' && sel.id === s.id ? ' sel' : '') + (s.on === false ? ' off' : '') + (errs[s.id] ? ' err' : ''),
      title: errs[s.id] || TYPE_INFO[s.type]?.desc || '', onclick: () => select({ type: 'step', id: s.id }) },
      h('span', { class: 'n' }, i + 1), h('span', { class: 'nm' }, s.name || TYPE_INFO[s.type]?.label), h('span', { class: 'ty' }, errs[s.id] ? '오류' : TYPE_INFO[s.type]?.label)));
    for (const d of byStep.get(s.id) || []) {
      rows.push(h('div', { class: 'row defect' + (sel?.id === d.id ? ' sel' : '') + (d.on === false ? ' off' : '') + (errs[d.id] ? ' err' : ''), title: errs[d.id] || DEFECT_KINDS[d.kind]?.desc,
        onclick: () => select({ type: 'defect', id: d.id }) },
        h('span', { class: 'n' }, '!'), h('span', { class: 'nm' }, defectLabel(P, d)), h('span', { class: 'ty' }, errs[d.id] ? '오류' : app.build?.notes?.[d.id] ? '확인' : '결함')));
    }
    rows.push(h('div', { class: 'gap' }, h('button', { title: '이 공정 직후에 결함을 넣습니다 (이후 공정이 결함에도 적용됨)', onclick: e => { e.stopPropagation(); addDefectAfter(s.id); } }, '+ 결함')));
  });
  for (const d of c.items.filter(d => !P.steps.some(s => s.id === d.afterStep))) rows.push(h('div', { class: 'row defect', onclick: () => select({ type: 'defect', id: d.id }) },
    h('span', { class: 'n' }, '!'), h('span', { class: 'nm' }, defectLabel(P, d) + ' (기준 단계 없음)')));
  const add = h('div', { style: 'padding:10px;display:flex;gap:6px' },
    h('select', { style: 'flex:1', onchange: e => {
      const t = e.target.value; if (!t) return;
      const s = { id: uid(), type: t, name: TYPE_INFO[t].label, on: true, ...structuredClone(DEFAULTS[t]) };
      const at = sel?.type === 'step' ? P.steps.findIndex(x => x.id === sel.id) + 1 : P.steps.length;
      P.steps.splice(at, 0, s); app.ui.sel = { type: 'step', id: s.id }; app.changed('geom');
    } }, h('option', { value: '' }, '+ 공정 단계 추가 (선택한 단계 뒤)'), ...Object.entries(TYPE_INFO).map(([k, v]) => h('option', { value: k }, v.label))),
    h('button', { class: 'ghost', disabled: !sel || (sel.type !== 'step' && sel.type !== 'defect'), onclick: () => deleteSelected(app) }, '삭제'));
  el.replaceChildren(head, ...rows, add);
}

function deleteStep(app, id) {
  const P = app.P, i = P.steps.findIndex(s => s.id === id); if (i < 0) return;
  const prev = P.steps[i - 1];
  for (const k of P.defects.cases) for (const d of k.items) if (d.afterStep === id && prev) d.afterStep = prev.id;
  P.steps.splice(i, 1); app.ui.sel = null; app.changed('geom');
}
function deleteDefect(app, id) {
  const c = activeCase(app.P), j = c.items.findIndex(d => d.id === id); if (j < 0) return;
  c.items.splice(j, 1); app.ui.sel = null; app.changed('geom');
}
function deleteSelected(app) {
  const sel = app.ui.sel; if (!sel) return;
  if (sel.type === 'step') deleteStep(app, sel.id); else if (sel.type === 'defect') deleteDefect(app, sel.id);
}

function defectLabel(P, d) {
  const k = DEFECT_KINDS[d.kind]?.label || d.kind;
  const v = d.kind === 'void' && ['ellipsoid', 'cuboid', 'cyl'].includes(d.shape) ? (d.shape === 'cyl' ? [d.sx, d.sz] : [d.sx, d.sy, d.sz]).map(s => s ?? d.d).join('×') : null;
  const sz = v ?? d.d ?? d.len ?? d.sx ?? d.h;
  const mat = d.mat ? P.materials.find(m => m.id === d.mat)?.name || d.mat : '';
  return `${k}${sz ? ' ' + sz + ' nm' : ''}${mat ? ' · ' + mat : ''}`;
}

/* ---------------- views ---------------- */
function renderViews(app) {
  const P = app.P, b = app.build;
  const mode = app.ui.vmode || 'def';
  const ov = document.getElementById('sOv');
  const cam = app.ui.view3d.view || 'iso';
  const hasDef = !!b?.def;
  ov.replaceChildren(
    hasDef ? h('div', { class: 'seg', title: '결함 구조 / 참조 구조(결함 끔) / 결함만 강조' }, ...[['def', '결함'], ['ref', '참조'], ['diff', '차이 강조']].map(([k, l]) =>
      h('button', { class: mode === k ? 'on' : '', onclick: () => { app.ui.vmode = k; renderViews(app); } }, l))) : null,
    h('button', { title: '확대·이동·회전을 풀고 구조 전체가 보이게 맞춤', onclick: () => app.ui.view3d.setView(app.ui.view3d.view || 'iso') }, '⤢ 맞춤'),
    h('div', { class: 'seg' }, ...[['iso', '입체'], ['xy', 'XY (위)'], ['xz', 'XZ (앞)'], ['yz', 'YZ (옆)']].map(([k, l]) =>
      h('button', { class: cam === k ? 'on' : '', onclick: () => { app.ui.view3d.setView(k); renderViews(app); } }, l))),
    cutControls(app),
    h('button', { class: app.ui.big ? 'on' : '', title: '양옆 패널을 숨기고 3D와 단면을 크게 봅니다 (Esc로 돌아가기)', onclick: () => setBig(app, !app.ui.big) }, app.ui.big ? '원래 크기' : '크게 보기'));
  const st = shownState(app);
  const boxes = mode !== 'ref' ? (st?.boxes || b?.def?.boxes || []) : [];
  const sec = app.ui.sec || (app.ui.sec = { axis: 'y', pos: null });
  const W = b?.W ?? 1, D = b?.D ?? 1;
  // the defect the section goes to: the selected one, else the case's first
  const dc = (app.ui.sel?.type === 'defect' && (st?.boxOf || b?.def?.boxOf)?.[app.ui.sel.id]) || (st?.boxes || b?.def?.boxes)?.[0];
  // section range: 0..D (XZ), 0..W (YZ), bottom..top of the shown structure (XY slice)
  const [lo, hi] = sec.axis === 'z' ? [Math.min(st?.bottom ?? 0, dc?.[2] ?? Infinity), Math.max(st?.top ?? 1, dc?.[5] ?? -Infinity)] : [0, sec.axis === 'y' ? D : W];   // a particle can stand above the surface
  if (b && sec.forBuild !== b) { sec.forBuild = b; if (!sec.keep) sec.pos = null; }
  // a position outside a changed range (another defect picked, a new structure) stays as near as it can
  if (sec.pos != null && (sec.pos > hi || sec.pos < lo)) sec.pos = Math.min(hi, Math.max(lo, sec.pos));
  if (sec.pos == null) {
    const ai = { x: 0, y: 1, z: 2 }[sec.axis], zr = sec.axis === 'z' ? sec.zref || 'mid' : 'mid';
    // a slice just inside the defect's top or bottom face, or through its middle
    const at = !dc ? null : zr === 'top' ? dc[5] - Math.min(1, (dc[5] - dc[2]) / 4) : zr === 'bot' ? dc[2] + Math.min(1, (dc[5] - dc[2]) / 4) : (dc[ai] + dc[ai + 3]) / 2;
    sec.pos = dc ? at : sec.axis === 'z' ? hi - Math.min(50, (hi - lo) / 4) : (lo + hi) / 2;
    sec.pos = Math.min(hi, Math.max(lo, sec.pos));
  }
  app.ui.view3d.show(st, P.materials, W, D, { boxes, dim: mode === 'diff', clip: st && clipOf(app, st, W, D),
    cutPlane: st && { axis: sec.axis, pos: sec.pos, z0: st.bottom, z1: st.top + 20 } });
  const stale = app.building || app.buildKey !== buildKey(P);
  document.getElementById('sBusy').hidden = !stale || !!app.buildErr;
  document.getElementById('sHint').textContent = !b ? '구조 계산 중…' : hintText(app);
  const head = document.getElementById('sSecHead');
  const setPos = v => { sec.pos = Math.min(hi, Math.max(lo, v)); sec.keep = true; renderViews(app); };
  const num = h('input', { type: 'number', step: 0.5, value: sec.pos.toFixed(1), class: 'mono', style: 'width:76px', title: '단면 위치 (nm, Enter로 적용)', onkeydown: e => { if (e.key === 'Enter') e.target.blur(); }, onchange: e => { if (e.target.value !== '') setPos(+e.target.value); } });
  const slider = h('input', { type: 'range', min: lo, max: hi, step: Math.max(0.05, (hi - lo) / 400), value: sec.pos, style: 'flex:1', oninput: e => setPos(+e.target.value) });
  const placing = app.ui.sel?.type === 'defect';
  head.replaceChildren(h('h2', {}, '단면'),
    h('button', { class: 'ghost', onclick: () => resetSectionView(app.ui.secSvg) }, '⤢ 맞춤'),
    h('div', { class: 'seg' }, ...[['y', 'XZ (y 고정)'], ['x', 'YZ (x 고정)'], ['z', 'XY (z 고정)']].map(([k, l]) =>
      h('button', { class: sec.axis === k ? 'on' : '', title: k === 'z' ? '이 높이에서 수평으로 자른 슬라이스 (묻힌 층·선을 위에서 봄)' : '', onclick: () => { sec.axis = k; sec.pos = null; sec.keep = false; renderViews(app); } }, l))),
    dc ? h('button', { class: 'ghost', title: `단면을 ${app.ui.sel?.type === 'defect' && b.def.boxOf[app.ui.sel.id] ? '고른 결함' : '첫 번째 결함'}으로 옮김`, onclick: () => { sec.pos = null; sec.keep = false; renderViews(app); } }, '결함으로') : null,
    dc && sec.axis === 'z' ? h('select', { title: '"결함으로"와 결함을 고를 때 옮길 슬라이스 높이', onchange: e => { sec.zref = e.target.value; sec.pos = null; sec.keep = false; renderViews(app); } },
      ...[['mid', '가운데'], ['top', '윗면'], ['bot', '아랫면']].map(([k, l]) => h('option', { value: k, selected: (sec.zref || 'mid') === k }, l))) : null,
    b?.def ? h('label', { class: 'small', style: 'display:inline-flex;gap:4px;align-items:center', title: '결함 목록에서 결함을 고르면 단면이 그 결함으로 옮겨 갑니다' },
      h('input', { type: 'checkbox', checked: sec.follow !== false, onchange: e => { sec.follow = e.target.checked; } }), '결함 따라가기') : null,
    slider, num, h('span', { class: 'small muted' }, sec.axis === 'z' && st ? `nm (표면에서 ${(st.top - sec.pos).toFixed(1)} 아래)` : 'nm'));
  drawSection(app.ui.secSvg, st, P.materials, W, D, sec.axis, sec.pos, { boxes, above: 40, readout: app.ui.secRead,
    onPick: placing ? pt => placeAt(app, pt) : null, hint: placing ? '클릭: 선택한 결함을 이 위치로 (깊이 포함) · ' : '' });
}

// 3D cut: none, X / Y / Z / corner at a fraction of the extent, or along the section plane. The near part (seen from
// the default view: +X, -Y, above) is cut away.
const CUTS = [['none', '없음'], ['x', 'X'], ['y', 'Y'], ['z', 'Z'], ['corner', '코너'], ['sec', '단면']];
function cutControls(app) {
  const c = app.ui.cut3 ??= { mode: 'none', f: 0.5 };
  return h('div', { class: 'seg', title: '3D 절단: 앞쪽을 잘라 내부를 봅니다. "단면"은 아래 단면 위치를 따라 자릅니다 (XY 슬라이스면 그 높이 위를 걷어냄)' },
    h('span', { class: 'small', style: 'padding:0 4px' }, '절단'),
    ...CUTS.map(([k, l]) => h('button', { class: c.mode === k ? 'on' : '', onclick: () => { c.mode = k; renderViews(app); } }, l)),
    ['x', 'y', 'z', 'corner'].includes(c.mode) ? h('input', { type: 'range', min: 0, max: 1, step: 0.005, value: c.f, style: 'width:90px', 'aria-label': '절단 위치',
      oninput: e => { c.f = +e.target.value; renderViews(app); } }) : null);
}
function clipOf(app, st, W, D) {
  const c = app.ui.cut3 || { mode: 'none' }, sec = app.ui.sec;
  let mode = c.mode, f = c.f, at = {};
  if (mode === 'sec') { mode = sec.axis; at[mode] = sec.pos; }
  if (mode === 'none') return null;
  const px = at.x ?? f * W, py = at.y ?? f * D, pz = at.z ?? st.bottom + f * (st.top - st.bottom);
  // plane [nx, ny, nz, c]: kept where n·p + c >= 0
  if (mode === 'x') return { planes: [[-1, 0, 0, px]] };
  if (mode === 'y') return { planes: [[0, 1, 0, -py]] };
  if (mode === 'z') return { planes: [[0, 0, -1, pz]] };
  return { planes: [[-1, 0, 0, px], [0, 1, 0, -py]], intersection: true };
}
function setBig(app, on) {
  app.ui.big = on;
  document.getElementById('sGrid')?.classList.toggle('big', on);
  app.ui.view3d?.resize();
  renderViews(app);
}

// Click on the section: the selected defect moves there, depth included (each kind keeps its own reference:
// a particle's bottom, a void's center, a bridge's bottom, a residue's bottom, a line break's top face).
function placeAt(app, pt) {
  const d = activeCase(app.P).items.find(x => x.id === app.ui.sel?.id); if (!d) return;
  const i = app.P.steps.findIndex(s => s.id === d.afterStep), env = envFor(app, i + 1);
  const num = v => { try { return ev(String(v), env); } catch { return 0; } };
  const f = v => v.toFixed(1);
  d.x = f(pt.x); d.y = f(pt.y);
  if (d.kind === 'particle') d.z0 = f(pt.z - num(d.d) / 2);
  else if (d.kind === 'void') d.z = f(pt.z);
  else if (d.kind === 'bridge') d.z0 = f(pt.z - num(d.h) / 2);
  else if (d.kind === 'residue') d.z0 = f(pt.z);
  else if (d.kind === 'open') d.z1 = f(pt.z + num(d.depth) / 2);
  else if (d.kind === 'unetch') { d.ref = 'z'; d.h = f(pt.z); d.snap = true; }    // the clicked height becomes the new hole bottom
  app.changed('geom', { rerender: false });
  renderInspector(app, true);
}

// Line break: top face and thickness fitted to the selected material under (x, y) in the structure the defect is
// inserted into. Of several pieces in the column, the one around the current box center (else the nearest).
function fitOpenDepth(app, d) {
  const b = app.build, i = app.P.steps.findIndex(s => s.id === d.afterStep), st = b?.ref[i];
  if (!st) return '구조를 먼저 계산하세요';
  if (!d.mats?.length) return '"끊을 재료"를 먼저 고르세요';
  const env = envFor(app, i + 1), num = v => ev(String(v), env);
  let x, y; try { x = num(d.x); y = num(d.y); } catch { return 'X, Y 위치를 확인하세요'; }
  const { Mf } = mf(), col = Mf.cube([1, 1, st.top - st.bottom + 2]).translate([x - 0.5, y - 0.5, st.bottom - 1]);
  const iv = [];
  try {
    for (const s of st.solids) {
      if (!d.mats.includes(s.mat)) continue;
      const piece = s.m.intersect(col);
      for (const c of piece.decompose()) { const bb = c.boundingBox(); if (bb.max[2] > bb.min[2]) iv.push([bb.min[2], bb.max[2]]); c.delete(); }
      piece.delete();
    }
  } finally { col.delete(); }
  if (!iv.length) return `X ${x.toFixed(1)}, Y ${y.toFixed(1)}에서 위아래로 끊을 재료가 없습니다 — 위치를 확인하세요 (XY 단면에서 그 선을 클릭)`;
  iv.sort((p, q) => p[0] - q[0]);
  const runs = [iv[0].slice()];
  for (const [a, c] of iv.slice(1)) { const r = runs[runs.length - 1]; if (a <= r[1] + 0.5) r[1] = Math.max(r[1], c); else runs.push([a, c]); }
  let zc;
  try { zc = String(d.z1 ?? '').trim() ? num(d.z1) - num(d.depth) / 2 : (app.ui.sec?.axis === 'z' ? app.ui.sec.pos : st.top - num(d.depth) / 2); } catch { zc = st.top; }
  const dist = r => (zc >= r[0] && zc <= r[1] ? 0 : Math.min(Math.abs(zc - r[0]), Math.abs(zc - r[1])));
  const r = runs.reduce((p, q) => (dist(q) < dist(p) ? q : p));
  d.z1 = (r[1] + 1).toFixed(1); d.depth = (r[1] - r[0] + 2).toFixed(1);
  return null;
}

/* ---------------- inspector ---------------- */
// Lattice neighbours of the representative hole (from the unit cell stage), for placing a bridge between two holes.
function neighbours(cell) {
  const [a1, a2] = [cell.a1, cell.a2];
  const v = [['a1', a1], ['a2', a2], ['a2−a1', [a2[0] - a1[0], a2[1] - a1[1]]], ['a1+a2', [a1[0] + a2[0], a1[1] + a2[1]]]];
  return v.map(([n, x]) => [n, x, Math.hypot(x[0], x[1])]).sort((p, q) => p[2] - q[2]).slice(0, 3);
}

function snapTools(app, d, geom, rerender) {
  const c = app.cell;
  if (!c) return h('div', { class: 'small muted', style: 'margin:6px 0' }, '단위셀 · 층 단계를 한 번 계산하면 "대표 홀에 맞추기", "홀 사이에 맞추기"를 쓸 수 있습니다.');
  const f = v => v.toFixed(1);
  const toHole = () => { d.x = f(c.center[0]); d.y = f(c.center[1]); if (['plug', 'holecd', 'holeshift', 'swap', 'unetch', 'skip'].includes(d.kind)) d.snap = true; geom(); rerender(); };
  const tools = [h('button', { title: `단위셀 중심 홀 (${f(c.center[0])}, ${f(c.center[1])})으로 위치를 옮깁니다`, onclick: toHole }, '대표 홀에 맞추기')];
  if (d.kind === 'bridge' && !c.oneD) {
    tools.push(...neighbours(c).map(([n, v, L]) => h('button', {
      title: `대표 홀과 ${n} 방향 이웃 홀(중심 간 ${L.toFixed(1)} nm) 사이: 가운데·방향·길이를 맞춥니다. "대신할 재료"에 홀 사이 막을 고르면 홀 속은 그대로 둡니다`,
      onclick: () => {
        d.x = f(c.center[0] + v[0] / 2); d.y = f(c.center[1] + v[1] / 2);
        d.ang = (Math.atan2(v[1], v[0]) * 180 / Math.PI).toFixed(1); d.len = f(L);
        geom(); rerender();
      } }, `홀 사이 (${n}, ${L.toFixed(0)} nm)`)));
  }
  return h('div', {}, h('div', { class: 'small', style: 'font-weight:600;margin:8px 0 4px' }, '위치 맞추기'), h('div', { class: 'chips' }, ...tools));
}

function renderInspector(app, force) {
  const P = app.P, el = document.getElementById('sInsp'), sel = app.ui.sel;
  const key = JSON.stringify(sel) + '|' + P.steps.length + '|' + activeCase(P).id + '|' + activeCase(P).items.length + '|' + !!app.cell;
  if (!force && app.ui.inspFor === key) return;
  app.ui.inspFor = key;
  const geom = () => { app.changed('geom', { rerender: false }); renderList(app); };
  const rerender = () => renderInspector(app, true);
  if (sel?.type === 'step') {
    const i = P.steps.findIndex(s => s.id === sel.id), s = P.steps[i];
    if (!s) { app.ui.sel = null; return renderInspector(app, true); }
    const err = app.build?.errors[s.id];
    el.replaceChildren(
      h('h2', {}, `${i + 1}. ${TYPE_INFO[s.type]?.label}`),
      h('div', { class: 'small muted', style: 'margin-bottom:8px' }, TYPE_INFO[s.type]?.desc),
      err ? h('div', { class: 'note err', style: 'margin-bottom:8px' }, err) : null,
      h('div', { class: 'field' }, h('label', {}, '이름'), h('input', { type: 'text', value: s.name || '', oninput: e => { s.name = e.target.value; app.changed('ui', { rerender: false }); renderList(app); } })),
      ...fieldForm(P, s, stepFields(s.type), geom, () => envFor(app, i), { rerender }),
      h('div', { class: 'chips', style: 'margin-top:12px' },
        h('button', { onclick: () => { s.on = s.on === false; geom(); rerender(); } }, s.on === false ? '켜기' : '끄기'),
        h('button', { disabled: i === 0, onclick: () => { P.steps.splice(i - 1, 0, P.steps.splice(i, 1)[0]); app.changed('geom'); } }, '위로'),
        h('button', { disabled: i === P.steps.length - 1, onclick: () => { P.steps.splice(i + 1, 0, P.steps.splice(i, 1)[0]); app.changed('geom'); } }, '아래로'),
        h('button', { onclick: () => { const c = { ...structuredClone(s), id: uid(), name: s.name + ' 복사' }; P.steps.splice(i + 1, 0, c); app.ui.sel = { type: 'step', id: c.id }; app.changed('geom'); } }, '복제'),
        h('button', { onclick: () => deleteStep(app, s.id) }, '삭제')));
    return;
  }
  if (sel?.type === 'defect') {
    const c = activeCase(P), d = c.items.find(x => x.id === sel.id);
    if (!d) { app.ui.sel = null; return renderInspector(app, true); }
    const si = P.steps.findIndex(s => s.id === d.afterStep);
    const err = app.build?.errors[d.id], note = !err && app.build?.notes?.[d.id];
    const moveTo = j => { if (P.steps[j]) { d.afterStep = P.steps[j].id; app.changed('geom'); } };
    el.replaceChildren(
      h('h2', { style: 'color:var(--bad-ink)' }, '결함 단계'),
      h('div', { class: 'small muted', style: 'margin-bottom:8px' }, `${si + 1}. ${P.steps[si]?.name ?? '?'} 직후에 생김 · 이후 공정이 그대로 적용됩니다`),
      err ? h('div', { class: 'note err', style: 'margin-bottom:8px' }, err) : null,
      note ? h('div', { class: 'note', style: 'margin-bottom:8px' }, note) : null,
      h('div', { class: 'field' }, h('label', {}, '종류'), h('select', { onchange: e => {
        const kind = e.target.value, keep = { x: d.x, y: d.y };
        for (const k of Object.keys(d)) if (!['id', 'afterStep', 'on'].includes(k)) delete d[k];
        Object.assign(d, { kind, ...structuredClone(DEFECT_DEFAULTS[kind]), ...keep });
        ensureMaterial(P, d.mat);
        geom(); rerender();
      } }, ...Object.entries(DEFECT_KINDS).map(([k, v]) => h('option', { value: k, selected: d.kind === k }, v.label)))),
      h('div', { class: 'small muted', style: 'margin:-4px 0 8px' }, DEFECT_KINDS[d.kind]?.desc),
      ...fieldForm(P, d, DEFECT_FIELDS[d.kind], geom, () => envFor(app, si + 1), { rerender }),
      snapTools(app, d, geom, rerender),
      d.kind === 'open' ? h('div', { style: 'margin:6px 0' },
        h('button', { title: '이 X, Y에서 "끊을 재료"가 위아래로 있는 구간을 찾아 윗면 Z와 두께를 맞춥니다 (여러 구간이면 지금 상자 가운데에 가까운 것). 묻힌 선만 끊고 위쪽의 같은 재료는 그대로 둘 때',
          onclick: () => { const msg = fitOpenDepth(app, d); if (msg) app.tray.error(msg); else { geom(); rerender(); } } }, '끊을 재료 높이에 맞추기')) : null,
      h('div', { class: 'small muted', style: 'margin:6px 0 10px' }, '위치 식: W, D (영역 크기), top/bottom (그 시점의 표면/바닥 높이), 변수 사용 가능. 3D 표면을 클릭하면 X, Y가, 아래 단면(XZ · YZ · XY)을 클릭하면 깊이까지 정해집니다. 묻힌 층은 XY 단면으로 그 높이를 보면서 클릭하세요.'),
      h('div', { class: 'chips' },
        h('button', { onclick: () => { d.on = d.on === false; geom(); rerender(); } }, d.on === false ? '켜기' : '끄기'),
        h('button', { disabled: si <= 0, onclick: () => moveTo(si - 1) }, '더 이른 공정 뒤로'),
        h('button', { disabled: si >= P.steps.length - 1, onclick: () => moveTo(si + 1) }, '더 늦은 공정 뒤로'),
        h('button', { onclick: () => { const x = { ...structuredClone(d), id: uid() }; c.items.push(x); app.ui.sel = { type: 'defect', id: x.id }; app.changed('geom'); } }, '복제'),
        h('button', { onclick: () => deleteDefect(app, d.id) }, '삭제')),
      h('h3', {}, '케이스'),
      h('div', { class: 'field' }, h('label', {}, '케이스 이름'), h('input', { type: 'text', value: c.name, oninput: e => { c.name = e.target.value; app.changed('ui', { rerender: false }); renderList(app); } })),
      P.defects.cases.length > 1 ? h('button', { onclick: () => { P.defects.cases.splice(P.defects.cases.indexOf(c), 1); P.defects.active = P.defects.cases[0].id; app.ui.sel = null; app.changed('geom'); } }, '이 케이스 삭제') : null);
    return;
  }
  const c = activeCase(P);
  el.replaceChildren(
    h('h2', {}, '프로젝트'),
    h('div', { class: 'field' }, h('label', {}, '이름'), h('input', { type: 'text', value: P.name || '', oninput: e => { P.name = e.target.value; app.changed('ui', { rerender: false }); } })),
    h('div', { class: 'pair' },
      h('div', { class: 'field' }, h('label', {}, '영역 W (nm)'), h('input', { type: 'text', class: 'mono', value: P.W, oninput: e => { P.W = e.target.value; geom(); } })),
      h('div', { class: 'field' }, h('label', {}, '영역 D (nm)'), h('input', { type: 'text', class: 'mono', value: P.D, oninput: e => { P.D = e.target.value; geom(); } }))),
    h('div', { class: 'small muted' }, 'W, D는 패턴 주기의 정수배여야 합니다. 다음 단계에서 가장 작은 반복 단위(단위셀)를 자동으로 찾습니다.'),
    h('h3', {}, '변수'), varsEditor(P, structural => { app.changed('geom', { rerender: false }); if (structural) rerender(); }),
    h('h3', {}, '재료 (표시 색)'), materialsEditor(P, structural => { app.changed(structural ? 'geom' : 'ui', { rerender: false }); renderViews(app); if (structural) rerender(); }),
    h('h3', {}, '결함 케이스'),
    h('div', { class: 'small' }, `현재: ${c.name} · 결함 단계 ${c.items.length}개. 왼쪽 목록에서 공정 단계 사이의 "+ 결함"으로 추가합니다.`),
    h('div', { class: 'field', style: 'margin-top:6px' }, h('label', {}, '케이스 이름'), h('input', { type: 'text', value: c.name, oninput: e => { c.name = e.target.value; app.changed('ui', { rerender: false }); renderList(app); } })));
}

function pick(app, p) {
  const sel = app.ui.sel;
  if (sel?.type !== 'defect') return;
  const d = activeCase(app.P).items.find(x => x.id === sel.id);
  if (!d) return;
  d.x = p.x.toFixed(1); d.y = p.y.toFixed(1);
  if (d.kind === 'particle' || d.kind === 'residue') d.z0 = p.z.toFixed(1);
  app.changed('geom', { rerender: false });
  renderInspector(app, true);
}
