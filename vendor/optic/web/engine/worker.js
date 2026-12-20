// Engine worker of the Lite (browser-only) version: the models it was sent, decoded once, and the tasks the
// job runner (lite.js) hands out, as engine/aos/jobs.py's task_* functions.
import { decodeRasters, makeStack } from './model.js';
import { harmonics, kvectors, layerModes, packModes, unpackModes } from './rcwa.js';
import { detail, incidence, quick, report, solveCondition } from './analysis.js';
import { buildDrawn, defectStrength, directionMaps, fieldGram } from './drawn.js';
import { solve } from './rcwa.js';

const models = new Map(), voxCache = new Map();
let last = null;                       // last solved condition, for detail requests (cuts, plan views, modes)

const condKey = (key, s) => key + '|' + JSON.stringify(['lam', 'theta', 'phi', 'nharm', 'factor'].map(k => s[k] ?? null));
const getModel = key => { const m = models.get(key); if (!m) throw new Error('엔진에 구조가 없습니다 — 다시 계산하세요'); return m; };

function defectModel(key, lam) {
  const k = key + '|' + lam;
  if (!voxCache.has(k)) {
    const { model, rasters } = getModel(key), st = makeStack(model, lam, rasters);
    if (voxCache.size >= 16) voxCache.delete(voxCache.keys().next().value);      // a band needs one per wavelength
    voxCache.set(k, { st, vox: buildDrawn(st, model, lam) });
  }
  return voxCache.get(k);
}

// modes: layer modes computed by other workers (packed), else all here
function solution(key, s, modes = null) {
  const ck = condKey(key, s);
  if (last && last.key === ck) return [last.sol, 0];
  const { model, rasters } = getModel(key), t0 = performance.now();
  const cache = modes ? Object.fromEntries(Object.entries(modes).map(([k, o]) => [k, unpackModes(o)])) : null;
  const st = makeStack(model, +s.lam, rasters), sol = solveCondition(st, s, cache);
  last = { key: ck, sol };
  return [sol, (performance.now() - t0) / 1000];
}

const TASKS = {
  solve(key, s, modes = null, tModes = 0) { const [sol, t] = solution(key, s, modes); return report(getModel(key).model, sol, s, t + tModes); },
  has(key, s) { return !!last && last.key === condKey(key, s); },
  // modes of one patterned layer for a solve on another worker (null for a uniform layer); s: lam, theta, phi
  // (degrees) or kx, ky (rad/nm), nharm, factor
  modes(key, s, layerKey) {
    const { model, rasters } = getModel(key), lam = +s.lam, st = makeStack(model, lam, rasters);
    if (st.uniformEps(layerKey)) return null;
    const [kx, ky] = 'kx' in s ? [+s.kx, +s.ky] : incidence(lam, s.theta || 0, s.phi || 0, st.ambient), mn = harmonics(st.a1, st.a2, +(s.nharm || 121), st.oneD);
    const [Kx, Ky] = kvectors(st.a1, st.a2, mn, kx, ky, 2 * Math.PI / lam);
    const [o, transfer] = packModes(layerModes(st, layerKey, Kx, Ky, mn, s.factor || 'nv'));
    return { __transfer: transfer, value: o };
  },
  detail(key, s) { return detail(solution(key, s)[0], s.requests || {}); },
  quick(key, lam, theta, phi, nharm, factor, fast) {
    const { model, rasters } = getModel(key);
    return quick(makeStack(model, lam, rasters), lam, theta, phi, nharm, factor, fast);
  },
  // R, T and the light reaching the drawn defect (mean |E|^2 over it for s and p) with its scattering strength
  reach(key, lam, theta, phi, nharm, factor) {
    const { st, vox } = defectModel(key, lam), [kx, ky] = incidence(lam, theta, phi, st.ambient);
    const sol = solve(st, lam, kx, ky, harmonics(st.a1, st.a2, +nharm, st.oneD), factor), en = sol.energy();
    const G = fieldGram(sol, vox);
    return { lam, theta, nharm: sol.N, R: en.R, T: en.T, A: [0, 1].map(p => en.A.map(a => a[p])), R0: sol.reflected().P[sol.i0],
      reach: [G[0][0][0], G[1][1][0]], Sd: defectStrength(vox, lam) };
  },
  path(key, withDefect, lam, kx, ky, nharm, factor, states, cut, budget, modes = null) {
    const { model, rasters } = getModel(key);
    const { st, vox } = withDefect ? defectModel(key, lam) : { st: makeStack(model, lam, rasters), vox: null };
    const cache = modes ? Object.fromEntries(Object.entries(modes).map(([k, o]) => [k, unpackModes(o)])) : null;
    const r = directionMaps(st, vox, lam, kx, ky, nharm, factor, states, cut, 150, budget, cache);
    delete r.n;
    return r;
  },
};

self.onmessage = e => {
  const { id, type } = e.data;
  try {
    if (type === 'model') {
      const { key, model } = e.data;
      if (!models.has(key)) {
        if (models.size >= 3) models.delete(models.keys().next().value);
        models.set(key, { model, rasters: decodeRasters(model) });
        last = null;
      }
      self.postMessage({ id, ok: true });
      return;
    }
    const fn = TASKS[e.data.task];
    if (!fn) throw new Error(`Lite 엔진에 없는 작업: ${e.data.task}`);
    const r = fn(e.data.key, ...e.data.args);
    if (r && r.__transfer) self.postMessage({ id, ok: true, result: r.value }, r.__transfer);
    else self.postMessage({ id, ok: true, result: r });
  } catch (err) {
    self.postMessage({ id, ok: false, error: err?.message || String(err), stack: err?.stack });
  }
};
