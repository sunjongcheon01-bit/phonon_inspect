// Property editors: Studio step fields (FIELDS schema), defect fields, variables and materials.
import { h } from '../core/util.js';
import { ev, varEnv, FIELDS, MAT_LIB, uid } from '../geom/studio.js';
import { OPT_MATS } from '../model/materials.js';

// Expression input with live validation against env().
export function exprInput(value, onChange, env, blankOk = false) {
  const inp = h('input', { type: 'text', value: String(value ?? ''), class: 'mono' });
  const err = h('div', { class: 'err' });
  const check = () => {
    try { if (!(blankOk && !inp.value.trim())) ev(inp.value, env()); inp.classList.remove('bad'); err.textContent = ''; return true; }
    catch (e) { inp.classList.add('bad'); err.textContent = e.message; return false; }
  };
  inp.oninput = () => { check(); onChange(inp.value); };
  check();
  return [inp, err];
}

// Add a library material to the project if it is not there yet (e.g. W for a particle on a template without W).
export function ensureMaterial(P, id) {
  if (!id || P.materials.some(m => m.id === id) || !MAT_LIB[id]) return false;
  P.materials.push({ id, ...MAT_LIB[id], visible: true, ghost: false });
  return true;
}

// A structure material made from an optical material ('opt:<id>', a built-in table or 'custom:<id>' for measured
// and mixed ones), with its optical mapping set: lets any n, k (e.g. a-Si, a mixed crystallinity) be used in the
// structure. Returns the structure material id (reused when one already maps to it).
const OPT_COLORS = ['#b5603a', '#7a6fcf', '#3f9e8f', '#c9a227', '#c2577f', '#5f8f3a'];
export function materialFromOptical(P, opt) {
  const have = P.materials.find(m => P.matMap?.[m.id] === opt && m.fromOpt);
  if (have) return have.id;
  const base = 'o_' + opt.replace(/^custom:/, 'c_').replace(/[^a-zA-Z0-9_]/g, '_');
  let id = base, k = 2;
  while (P.materials.some(m => m.id === id)) id = base + '_' + k++;
  const name = opt.startsWith('custom:') ? (P.customNK?.[opt.slice(7)]?.name || opt) : (OPT_MATS[opt]?.name || opt);
  P.materials.push({ id, name, color: OPT_COLORS[P.materials.length % OPT_COLORS.length], visible: true, ghost: false, fromOpt: true });
  P.matMap ??= {};
  P.matMap[id] = opt;
  return id;
}

// Project materials first, then the rest of the library (picking one adds it to the project), then every optical
// material (built-in, measured, mixed): picking one makes a structure material with that n, k.
const matOptions = (P, cur, allowNone, noneLabel = '(빈 공간)') => {
  const have = new Set(P.materials.map(m => m.id));
  const lib = Object.entries(MAT_LIB).filter(([id]) => !have.has(id));
  const customs = Object.entries(P.customNK || {});
  return [
    allowNone ? h('option', { value: '', selected: !cur }, noneLabel) : null,
    ...P.materials.map(m => h('option', { value: m.id, selected: m.id === cur }, m.name)),
    lib.length ? h('optgroup', { label: '다른 재료 (고르면 프로젝트에 추가)' },
      ...lib.map(([id, m]) => h('option', { value: id, selected: id === cur }, m.name))) : null,
    h('optgroup', { label: '광학 재료로 새로 만들기 (n, k 문헌값)' }, ...Object.entries(OPT_MATS).map(([id, o]) => h('option', { value: 'opt:' + id }, o.name))),
    customs.length ? h('optgroup', { label: '광학 재료로 새로 만들기 (측정값·섞은 재료)' }, ...customs.map(([id, c]) => h('option', { value: 'opt:custom:' + id }, c.name))) : null,
  ];
};

function matsChips(P, list, onChange) {
  const sel = new Set(list || []);
  return h('div', { class: 'mats' }, ...P.materials.map(m => h('span', {
    class: 'chip' + (sel.has(m.id) ? ' on' : ''),
    onclick: () => { sel.has(m.id) ? sel.delete(m.id) : sel.add(m.id); onChange([...sel]); },
  }, h('span', { class: 'sw', style: `background:${m.color}` }), m.name)));
}

// Generic field form. fields: [{k, label, kind, options, when, pair}] (Studio) or tuples [k, label, kind, options] (defects).
export function fieldForm(P, obj, fields, onChange, env, opts = {}) {
  const out = [];
  let pend = null;
  for (const f0 of fields) {
    const f = Array.isArray(f0) ? { k: f0[0], label: f0[1], kind: f0[2] || 'expr', options: f0[3] } : f0;
    if (f.when && !f.when(obj)) continue;
    const set = v => { obj[f.k] = v; onChange(f.k); };
    let ctrl;
    if (f.kind === 'expr' || f.kind === 'expr?') ctrl = exprInput(obj[f.k], set, env, f.kind === 'expr?');
    else if (f.kind === 'select') ctrl = [h('select', { onchange: e => { set(e.target.value); opts.rerender?.(); } },
      ...f.options.map(([v, l]) => h('option', { value: v, selected: obj[f.k] === v }, l)))];
    else if (f.kind === 'mat' || f.kind === 'mat?') ctrl = [h('select', { onchange: e => {
      let v = e.target.value, added;
      if (v.startsWith('opt:')) { v = materialFromOptical(P, v.slice(4)); added = true; } else added = ensureMaterial(P, v);
      set(v); if (added) opts.rerender?.();
    } }, ...matOptions(P, obj[f.k], f.kind === 'mat?' || !!f.none, f.none))];
    else if (f.kind === 'mats') ctrl = [matsChips(P, obj[f.k], v => { set(v); opts.rerender?.(); })];
    else if (f.kind === 'bool') ctrl = [h('label', { class: 'small' }, h('input', { type: 'checkbox', checked: !!obj[f.k], onchange: e => set(e.target.checked) }), ' 예')];
    else if (f.kind === 'text') { const t = h('textarea', { rows: 4 }); t.value = obj[f.k] ?? ''; t.oninput = () => set(t.value); ctrl = [t]; }
    const fld = h('div', { class: 'field' }, h('label', {}, f.label), ...ctrl);
    if (f.pair === 1) { pend = fld; continue; }
    if (f.pair === 2 && pend) { out.push(h('div', { class: 'pair' }, pend, fld)); pend = null; continue; }
    if (pend) { out.push(pend); pend = null; }
    out.push(fld);
  }
  if (pend) out.push(pend);
  return out;
}

export const stepFields = type => FIELDS[type];

// Variables editor (name = expression rows).
export function varsEditor(P, onChange) {
  const { errs } = varEnv(P);
  const rows = P.vars.map((v, i) => {
    const n = h('input', { type: 'text', value: v.n, class: 'mono', style: 'width:80px', oninput: e => { v.n = e.target.value; onChange(); } });
    const x = h('input', { type: 'text', value: v.v, class: 'mono' + (errs[v.id] ? ' bad' : ''), title: errs[v.id] || '', oninput: e => { v.v = e.target.value; onChange(); } });
    return h('div', { style: 'display:grid;grid-template-columns:80px 1fr auto;gap:4px;margin-bottom:4px' }, n, x,
      h('button', { class: 'icon', title: '삭제', onclick: () => { P.vars.splice(i, 1); onChange(true); } }, '✕'));
  });
  return h('div', {}, ...rows, h('button', { class: 'ghost small', onclick: () => { P.vars.push({ id: uid(), n: 'V' + (P.vars.length + 1), v: '0' }); onChange(true); } }, '+ 변수'));
}

// Materials list (Studio colors), add from the Studio library.
export function materialsEditor(P, onChange) {
  const have = new Set(P.materials.map(m => m.id));
  return h('div', {},
    ...P.materials.map(m => h('div', { style: 'display:flex;gap:6px;align-items:center;margin-bottom:4px' },
      h('input', { type: 'color', value: m.color, style: 'width:26px;height:22px;padding:0;border:0;background:none', oninput: e => { m.color = e.target.value; onChange(false); } }),
      h('input', { type: 'text', value: m.name, style: 'flex:1', oninput: e => { m.name = e.target.value; onChange(false); } }),
      h('span', { class: 'muted small mono' }, m.id))),
    h('select', { onchange: e => { const id = e.target.value; if (!id) return; P.materials.push({ id, ...MAT_LIB[id], visible: true, ghost: false }); onChange(true); } },
      h('option', { value: '' }, '+ 재료 추가'),
      ...Object.entries(MAT_LIB).filter(([id]) => !have.has(id)).map(([id, v]) => h('option', { value: id }, v.name))));
}
