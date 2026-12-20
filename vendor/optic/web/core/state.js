// Project model: a Cell Stack Studio project plus the simulator's own fields.
//   Studio:  name, W, D, vars, materials, steps, view, tpl
//   Added:   matMap { studioMatId: opticalMatId }, cell (unit cell and layer settings), calc (optical condition),
//            defects { cases: [{ id, name, items: [{ id, kind, afterStep, on, ...params }] }], active } (drawn defects,
//            geom/defects.js), insp (defect inspection: source, simple defect, inspection modes)
// Studio ignores the added fields, so a saved project still opens in Cell Stack Studio.
import { normalize, uid } from '../geom/studio.js';
import { ARRAY_TEMPLATES } from '../geom/templates.js';
import { hashOf } from './util.js';

const KEY = 'aos.project.v1';
export const store = {
  get(k) { try { return localStorage.getItem(k); } catch { return null; } },
  set(k, v) { try { localStorage.setItem(k, v); } catch {} },
};

// cell: mode 'auto' (the repeat found in the drawn area) or 'rep' (one picked hole repeated on an ideal lattice);
// center = null (automatic: a feature in the middle) or [x, y] picked by the user; in 'rep' mode the lattice is
// latSrc 'auto' (found or estimated from neighbours) or 'manual' (latType hex | square | rect | oblique, p1, p2, ang).
export const DEFAULT_CELL = { mode: 'auto', center: null, latSrc: 'auto', latType: 'hex', p1: 150, p2: 150, ang: 60,
  Ns: 128, minT: 1, splitThr: 0.03, mergeThr: 0.004, reuseThr: 0.002 };
// calc: one condition (lam, theta, phi, pol shown), truncation, factorization, spectrum range, plan-view depths.
export const DEFAULT_CALC = { lam: 400, theta: 0, phi: 0, pol: 's', nharm: 121, factor: 'nv', lam0: 190, lam1: 1000, dlam: 10, depths: '', specRegions: false, th0: 0, th1: 30, dth: 2 };

// Inspection modes (stage 4): illumination aperture (imaging/pupil.js: disk | ring | custom shapes | oblique, with
// optional poles) and detector (collection) aperture (NA, central obscuration, extra stop / opening shapes),
// illumination polarization. Pupil coordinates are direction cosines; an illumination point is where the light comes
// from, so its specular reflection leaves at the opposite point.
export const MODE_PRESETS = [
  { id: 'bf-disk', name: 'BF 원형 조명', on: true, ill: { type: 'disk', naOut: 0.5 }, col: { na: 0.8, naIn: 0, shapes: [] }, pol: 'unpol', analyzer: 'none' },
  { id: 'bf-ring', name: 'BF 링 조명', on: false, ill: { type: 'ring', naIn: 0.5, naOut: 0.75 }, col: { na: 0.8, naIn: 0, shapes: [] }, pol: 'unpol', analyzer: 'none' },
  { id: 'df-ring', name: 'DF 링 조명', on: true, ill: { type: 'ring', naIn: 0.85, naOut: 0.95 }, col: { na: 0.8, naIn: 0, shapes: [] }, pol: 'unpol', analyzer: 'none' },
  { id: 'df-obl', name: 'DF 사입사 70°', on: false, ill: { type: 'oblique', na: 0.94, azimuth: 0 }, col: { na: 0.7, naIn: 0, shapes: [] }, pol: 's', analyzer: 'none' },
];

// insp: defect inspection (stage 4) of the drawn defect (the active defect case of stage 1). field (how the field
// inside the defect is taken), lams (wavelengths to inspect; empty = the calc wavelength), modes (above, each with
// polarization and analyzer), focus, and precision: illumination points per mode, pupil sampling, slice thickness,
// image half-width, Fourier orders. source / kind / delta ... are the older built-in hole changes (engine tests).
export const DEFAULT_INSP = { source: 'drawn', kind: 'cd', delta: 3, z0: '', z1: '', fill: 'film', dx: 10, dy: 0, tilt: 0, az: 0,
  shape: 'sphere', size: 40, height: 40, pmat: 'si', px: 0, py: 0, field: 'auto',
  lams: [], nharm: 61, pupil: 5, illPts: 7, focus: 0, win: 1000, slice: 3,
  modes: MODE_PRESETS, mode: 'bf-disk',
  // analysis conditions (rows of the condition table): wavelength x mode x focus
  conds: [],
  // detector and noise (P5, as optics-inspect-sim): sensor pixel at the wafer (nm), read noise (e-), wafer (process)
  // noise relative to the background, haze (background scatter, fraction of the incident), full well (e-), source
  // (photons per pixel at 100 % reflectance, longest exposure), detection threshold (Rose SNR 5)
  det: { pixel: 50, read: 5, wafer: 0.01, haze: 1e-5, fullWell: 30000, source: 1e6, threshold: 5 },
  // sweeps: through-focus for every condition (no new solves); defect size (one parameter of one defect step)
  focusSweep: { on: true, auto: true, z0: 0, z1: 1000, n: 11 },
  sizeSweep: { on: false, item: '', param: '', values: '' } };

export function prepareProject(p) {
  p = normalize(p);
  p.matMap ??= {};
  // measured n, k tables (stage 2): { id: { name, src, lam: [nm], n: [], k: [] } }, optical material 'custom:<id>'
  p.customNK ??= {};
  // kept inspection results (stage 4 "결과 보관"): compact summaries for side-by-side comparison
  p.inspSaved ??= [];
  p.cell = { ...DEFAULT_CELL, ...(p.cell || {}) };
  p.calc = { ...DEFAULT_CALC, ...(p.calc || {}) };
  p.insp = { ...structuredClone(DEFAULT_INSP), ...(p.insp || {}) };
  if (!Array.isArray(p.insp.modes) || !p.insp.modes.length) p.insp.modes = structuredClone(MODE_PRESETS);
  if (!p.insp.modes.some(m => m.id === p.insp.mode)) p.insp.mode = p.insp.modes[0].id;
  p.insp.det = { ...DEFAULT_INSP.det, ...(p.insp.det || {}) };
  p.insp.focusSweep = { ...DEFAULT_INSP.focusSweep, ...(p.insp.focusSweep || {}) };
  // the sweep costs no solves: on by default, also in projects saved before it was (auto range from the defect depth)
  if (p.insp.focusSweep.auto === undefined || !p.insp.focusSweep.v2) Object.assign(p.insp.focusSweep, { on: true, auto: true, v2: 1 });
  p.insp.sizeSweep = { ...DEFAULT_INSP.sizeSweep, ...(p.insp.sizeSweep || {}) };
  if (!Array.isArray(p.insp.conds) || !p.insp.conds.length) {
    // from the earlier wavelength list x checked modes, or the calc wavelength x the first BF and DF modes
    const lams = p.insp.lams?.length ? p.insp.lams : [+p.calc.lam || 400];
    const ms = p.insp.modes.filter(m => m.on).map(m => m.id);
    p.insp.conds = lams.flatMap(l => (ms.length ? ms : ['bf-disk', 'df-ring']).filter(id => p.insp.modes.some(m => m.id === id))
      .map(id => ({ id: uid(), lam: +l, mode: id, focus: +p.insp.focus || 0 })));
  }
  p.defects ??= { cases: [], active: null };
  if (!p.defects.cases.length) p.defects.cases.push({ id: uid(), name: '결함 케이스 1', items: [] });
  if (!p.defects.cases.some(c => c.id === p.defects.active)) p.defects.active = p.defects.cases[0].id;
  for (const c of p.defects.cases) for (const d of c.items) { d.id ??= uid(); d.on ??= true; }
  // user regions of the region-index tab: { id, name, shape 'circle' | 'rect', cu, cw (nm, plan coordinates around the
  // cell center: u along a1, w perpendicular), r | hu, hw, z0, z1 (optional depth range, nm) }
  p.rois ??= [];
  return p;
}

export function starterProject() {
  return prepareProject({ ...ARRAY_TEMPLATES.holes.make(), tpl: 'holes' });
}

export function loadSaved() {
  try { const s = JSON.parse(store.get(KEY)); if (s && s.steps) return prepareProject(s); } catch {}
  return starterProject();
}
export const saveLocal = P => store.set(KEY, JSON.stringify(P));

// Cache keys of the pipeline stages: each covers everything its output depends on.
export const geomKey = P => hashOf([P.W, P.D, P.vars.map(v => [v.n, v.v]), P.materials.map(m => m.id), P.steps.map(s => ({ ...s, name: undefined }))]);
export const cellKey = P => hashOf([geomKey(P), P.cell]);
// the build also makes the defect structure of the active case (the unit cell and layers use the reference only)
export const activeCase = P => P.defects.cases.find(c => c.id === P.defects.active) || P.defects.cases[0];
export const buildKey = P => hashOf([geomKey(P), activeCase(P).items]);
export const calcKey = P => hashOf([cellKey(P), P.matMap, P.customNK, { ...P.calc, pol: null, lam0: null, lam1: null, dlam: null, th0: null, th1: null, dth: null, sphi: null, specReach: null, dispReach: null, specRegions: null }]);
// Key a result is checked against: a spectrum does not depend on the single-condition wavelength, a dispersion map
// or a refined resonance on neither wavelength nor angle (their own ranges are stored with them).
const IGNORE = { spectrum: ['lam', 'theta', 'phi'], dispersion: ['lam', 'theta', 'phi'], resonance: ['lam', 'theta'], path: ['lam', 'theta', 'phi'] };
export const resultKey = (kind, P) => (IGNORE[kind] ? calcKey({ ...P, calc: { ...P.calc, ...Object.fromEntries(IGNORE[kind].map(k => [k, null])) } }) : calcKey(P));
