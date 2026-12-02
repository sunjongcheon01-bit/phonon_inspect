// Project settings of stages 3 / 4, in ONE place. Rules (they fixed the "typed value snaps back" bugs):
//   * the settings objects are created once and only ever filled in place (defaults added, values set);
//   * every input writes through setCalc / setDef, which look the object up at the moment of the edit, so an input
//     can never hold a stale object.
// P.phonon.calc: measuring condition. P.phonon.insp: defect definition, verdict noise levels, sweep.
import { hashOf } from '/optic/web/core/util.js';

// optics: 'rcwa' | 'local' (thin film per column). The laser spot is set in ONE place: spotD = the instrument's spot
// (1/e^2 diameter, nm), used by the heat pile-up, the C-scan and stage 4; spotOn = the stage-3 calculation puts that
// spot into the cell (else uniform illumination). spot = the derived value the calculation and its keys use
// (spotOn ? spotD : 0); spotX / spotY = its centre offset.
export const DEFAULT_CALC = { pump: 400, probe: 400, tEnd: 800, atten: 1, nharm: 121, framePs: 10, fluence: 1, heatEnd: 12.5, rInt: 5, repMHz: 80,
  optMode: 'rcwa', spot: 0, spotX: 0, spotY: 0 };
const NL = String.fromCharCode(10);
export const DEFAULT_DEF = { varName: 'U', varVal: '2', noiseR: 0.1, noiseA: 1, sweepItem: 'K', sweepVals: '1-29',
  // verdict time window: 'auto' (the 40 ps with the largest difference), 'manual' [winT0, winT1], 'echo' (an expected
  // echo arrival, echoKey 'ref:i' / 'def:i', +- echoHalf); normalisation: 'all' (reference peak over the whole record)
  // or 'skip' (reference peak after the first normSkip ps, i.e. leaving out the surface spike)
  winMode: 'auto', winT0: 150, winT1: 300, echoKey: 'ref:0', echoHalf: 20, norm: 'all', normSkip: 30,
  // P6 condition comparison (condViews.js): one condition per line 'pump probe fluence spot', measuring-time inputs
  conds: '400 400 1 0' + NL + '800 800 1 0' + NL + '400 800 1 0' + NL + '1064 1064 1 0', condDims: '1d', scanNoise: 1, dwellMs: 10, asopsKHz: 10 };
const fill = (o, d) => { for (const [k, v] of Object.entries(d)) if (o[k] === undefined) o[k] = v; return o; };
const hasCase = P => (P.defects?.cases || []).some(c => c.items.some(d => d.on !== false));

export function calcOf(P) {
  const c = fill(P.phonon.calc ??= {}, DEFAULT_CALC);
  delete c.which;                 // the structure shown is a view choice now (app.ui.which3), not a setting
  if (c.spotD === undefined) {    // older projects: stage-3 spot, else stage-4 spot, else the heat tab's spot
    c.spotOn = c.spot > 0;
    c.spotD = c.spot > 0 ? c.spot : P.phonon.single?.spot > 0 ? P.phonon.single.spot : c.heatSpot > 0 ? c.heatSpot : 2000;
  }
  delete c.heatSpot;
  c.spot = c.spotOn ? c.spotD : 0;
  return c;
}
// defect source: 'none' (normal only), 'case' (stage 1 defect case), 'var' (one variable changed)
export function defOf(P) {
  const I = fill(P.phonon.insp ??= {}, DEFAULT_DEF);
  if (!I.src) I.src = hasCase(P) ? 'case' : 'none';
  if (P.vars.length && !P.vars.some(v => v.n === I.varName)) I.varName = P.vars[0].n;
  if (P.vars.length && I.sweepItem !== '__atten' && !P.vars.some(v => v.n === I.sweepItem)) I.sweepItem = P.vars[0].n;
  return I;
}
export function setCalc(app, k, v, opts) { const c = calcOf(app.P); c[k] = v; c.spot = c.spotOn ? c.spotD : 0; app.changed('calc', opts); }
export function setDef(app, k, v, opts) { defOf(app.P)[k] = v; app.changed('insp', opts); }

// The defect: null (none), { error } or { desc, key }.
export function defectDef(app) {
  const P = app.P, I = defOf(P);
  if (I.src === 'none') return null;
  if (I.src === 'case') {
    if (!app.cell?.def) return { error: '구조 단계의 결함 케이스에 결함이 없습니다 — 구조 단계에서 결함(예: 홀 미식각)을 그리거나, "변수 바꾸기"를 고르세요' };
    const items = P.defects.cases.find(x => x.id === P.defects.active)?.items.filter(d => d.on !== false) || [];
    return { desc: `결함 케이스: ${items.map(d => d.kind).join(', ') || '—'}`, key: hashOf(['case', items]) };
  }
  const v = P.vars.find(x => x.n === I.varName);
  if (!v) return { error: `구조 변수 ${I.varName}이(가) 없습니다` };
  if (String(v.v) === String(I.varVal)) return { error: `결함일 때 값이 지금 값(${v.v})과 같습니다` };
  return { desc: `변수 ${I.varName}: ${v.v} → ${I.varVal}`, key: hashOf(['var', I.varName, I.varVal, v.v]) };
}
export const hasDefect = app => { const d = defectDef(app); return !!d && !d.error; };

// Keys a result is checked against: structure + cell + materials + measuring condition (+ the defect for 'def').
export const condKey = app => hashOf([app.cellKey, app.P.phonon.matKey, app.P.phonon.matEdit, { ...calcOf(app.P), framePs: null, heatEnd: null, rInt: null, repMHz: null, spotD: null, spotOn: null }]);
export const resultKey = (app, which) => hashOf([condKey(app), which, which === 'def' ? defectDef(app)?.key ?? null : null]);

// 3D FDTD cost on this server: seconds per cell and step, and the pair (reference + defect) factor. Compiled kernels
// (numba, measured 2026-11-15: 4.3e-9 s, 8 cores) or numpy (2.7e-7 s).
export const speed = app => (app.server?.caps?.includes('numba') ? { cs: 6e-9, pair: 2.2 } : { cs: 2.7e-7, pair: 2.6 });
