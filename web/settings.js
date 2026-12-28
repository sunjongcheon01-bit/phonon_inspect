// Project settings of stages 3 / 4, in ONE place. Rules (they fixed the "typed value snaps back" bugs):
//   * the settings objects are created once and only ever filled in place (defaults added, values set);
//   * every input writes through setCalc / setDef, which look the object up at the moment of the edit, so an input
//     can never hold a stale object.
// P.phonon.calc: measuring condition. P.phonon.insp: defect definition, verdict noise levels, sweep.
import { hashOf } from '/optic/web/core/util.js';
import { DEFECT_KINDS } from '/optic/web/geom/defects.js';

// optics: 'rcwa' | 'local' (thin film per column). Stage 3 always illuminates the cell uniformly (a plane wave:
// spot = 0). spotD = the spot size (1/e^2 diameter, nm), set in stage 4 only; the heat pile-up estimate and the scan
// image read it too.
export const DEFAULT_CALC = { pump: 400, probe: 400, tEnd: 800, atten: 1, nharm: 121, framePs: 10, fluence: 1, heatEnd: 12.5, rInt: 5, repMHz: 80,
  optMode: 'rcwa', optGroup: 0, elec: true, siCut: '110', spot: 0, spotX: 0, spotY: 0 };   // optGroup: optical layer grouping (optics_rcwa.GROUP_TOL); siCut: x axis in crystalline Si (fdtd.SI_CUT)
const NL = String.fromCharCode(10);
export const DEFAULT_DEF = { noiseR: 0.1, noiseA: 1, sweepItem: 'K', sweepVals: '1-29',
  // verdict time window: 'auto' (the 40 ps with the largest difference), 'manual' [winT0, winT1], 'echo' (an expected
  // echo arrival, echoKey 'ref:i' / 'def:i', +- echoHalf); normalisation: 'all' (reference peak over the whole record)
  // or 'skip' (reference peak after the first normSkip ps, i.e. leaving out the surface spike)
  winMode: 'auto', winT0: 150, winT1: 300, echoKey: 'ref:0', echoHalf: 20, norm: 'all', normSkip: 30,
  // P6 condition comparison (condViews.js): one condition per line 'pump probe fluence', measuring-time inputs
  conds: '400 400 1' + NL + '800 800 1' + NL + '400 800 1' + NL + '1064 1064 1', condDims: '1d', scanNoise: 1, dwellMs: 10, asopsKHz: 10 };
const fill = (o, d) => { for (const [k, v] of Object.entries(d)) if (o[k] === undefined) o[k] = v; return o; };

export function calcOf(P) {
  const c = fill(P.phonon.calc ??= {}, DEFAULT_CALC);
  delete c.which;                 // the structure shown is a view choice now (app.ui.which3), not a setting
  if (c.spotD === undefined)      // older projects: stage-4 spot, else a stage-3 spot, else the heat tab's spot
    c.spotD = P.phonon.single?.spot > 0 ? P.phonon.single.spot : c.spot > 0 ? c.spot : c.heatSpot > 0 ? c.heatSpot : 2000;
  delete c.heatSpot; delete c.spotOn;
  c.spot = 0; c.spotX = 0; c.spotY = 0;     // stage 3: plane wave (uniform), always
  return c;
}
// stage-4 inspection settings (noise levels, verdict window, sweep, condition comparison). The defective (불량)
// structure is the stage-1 defect case only; the old "변수 바꾸기" source was dropped 2026-12-02
// (old projects that used it open with no defective structure).
export function defOf(P) {
  const I = fill(P.phonon.insp ??= {}, DEFAULT_DEF);
  delete I.varDropped;
  delete I.src; delete I.varName; delete I.varVal;
  if (P.vars.length && I.sweepItem !== '__atten' && !P.vars.some(v => v.n === I.sweepItem)) I.sweepItem = P.vars[0].n;
  return I;
}
export function setCalc(app, k, v, opts) { calcOf(app.P)[k] = v; app.changed('calc', opts); }
export function setDef(app, k, v, opts) { defOf(app.P)[k] = v; app.changed('insp', opts); }

// The defective structure: null (none: no enabled item in the active stage-1 defect case), { error } or { desc, key }.
export const caseItems = P => P.defects?.cases?.find(x => x.id === P.defects.active)?.items.filter(d => d.on !== false) || [];
export function defectDef(app) {
  const items = caseItems(app.P);
  if (!items.length) return null;
  if (!app.cell) return null;                    // not voxelised yet
  if (!app.cell.def) return { error: '1단계 결함 케이스로 불량 구조를 만들지 못했습니다 — 1단계에서 불량 위치 · 크기를 확인하세요' };
  return { desc: `불량: ${items.map(d => DEFECT_KINDS[d.kind]?.label?.replace(/ \(.*\)$/, '') || d.kind).join(', ')} (1단계 결함 케이스)`, key: hashOf(['case', items]) };
}
export const hasDefect = app => { const d = defectDef(app); return !!d && !d.error; };

// Keys a result is checked against: structure + cell + materials + measuring condition (+ the defect for 'def').
export const condKey = app => hashOf([app.cellKey, app.P.phonon.matKey, app.P.phonon.matEdit, { ...calcOf(app.P), framePs: null, heatEnd: null, rInt: null, repMHz: null, spotD: null }]);
export const resultKey = (app, which) => hashOf([condKey(app), which, which === 'def' ? defectDef(app)?.key ?? null : null]);

// 3D FDTD cost on this server: seconds per cell and step, and the pair (reference + defect) factor. Compiled kernels
// (numba, measured 2026-11-15: 4.3e-9 s, 8 cores) or numpy (2.7e-7 s).
export const speed = app => {
  const m = app.server?.speed || {}, nb = app.server?.caps?.includes('numba');
  // measured on this PC by the last jobs (phonon/cache.py): FDTD per cell-step, RCWA per distinct layer at 121 orders
  return { cs: nb ? (m.fdtd || 6e-9) : 2.7e-7, pair: nb ? 2.2 : 2.6, rcwa: m.rcwa || 0.7, measured: !!(m.fdtd || m.rcwa) };
};

// FDTD time step (s) as fdtd.Sim._setup: CFL 0.8 with the fastest material, and with attenuation the explicit
// viscous limit per material dt <= sqrt(tau^2 + dtc^2) - tau (tau = 2 vL alpha100 / (2 pi 100 GHz)^2 x atten).
// ms: material properties [{ vL, alpha100 }], inv = sum 1/h^2 over the directions used (1/m^2).
export function timeStep(ms, inv, atten) {
  const vmax = Math.max(1000, ...ms.map(m => m.vL || 0)), w = 2 * Math.PI * 1e11;
  let dt = 0.8 / (vmax * Math.sqrt(inv));
  if (atten > 0) for (const m of ms) {
    if (!(m.vL > 0)) continue;
    const tau = 2 * m.vL * (m.alpha100 || 0) / w ** 2 * atten, dtc = 0.8 / (m.vL * Math.sqrt(inv));
    dt = Math.min(dt, Math.sqrt(tau * tau + dtc * dtc) - tau);
  }
  return dt;
}
