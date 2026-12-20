// Structure model sent by the page (app.model()) decoded into a Stack at one wavelength (port of
// engine/aos/model.py and materials.py). Raster bytes are row-major over (v, u); the engine keeps [u][v].
import { NK } from '../data/nk.js';
import { Stack } from './rcwa.js';

export function bytes(b64) {
  if (typeof b64 !== 'string') return b64;
  const s = atob(b64), u = new Uint8Array(s.length);
  for (let i = 0; i < s.length; i++) u[i] = s.charCodeAt(i);
  return u;
}

// coverage bytes (row-major over (v, u), nu fastest) -> Float64Array [u * nv + v]
export function decodeCov(b64, nu, nv) {
  const b = bytes(b64), a = new Float64Array(nu * nv);
  for (let j = 0; j < nv; j++) for (let i = 0; i < nu; i++) a[i * nv + j] = b[j * nu + i] / 255;
  return a;
}

export function decodeRasters(model) {
  const out = {};
  for (const [key, r] of Object.entries(model.rasters)) {
    const nu = +r.nu, nv = +r.nv;
    out[key] = { nu, nv, cov: Object.fromEntries(Object.entries(r.cov).map(([m, b]) => [m, decodeCov(b, nu, nv)])) };
  }
  return out;
}

const interp = (x, X, Y) => {
  if (x <= X[0]) return Y[0];
  const n = X.length;
  if (x >= X[n - 1]) return Y[n - 1];
  let lo = 0, hi = n - 1;
  while (hi - lo > 1) { const m = (lo + hi) >> 1; if (X[m] <= x) lo = m; else hi = m; }
  return Y[lo] + (x - X[lo]) / (X[hi] - X[lo]) * (Y[hi] - Y[lo]);
};

export function nk(mat, lam, custom = null) {
  if (!mat || mat === 'air') return [1, 0];
  if (custom && custom[mat]) { const c = custom[mat]; return [interp(lam, c.lam, c.n), interp(lam, c.lam, c.k)]; }
  const M = NK.mats[mat];
  if (!M) throw new Error(`알 수 없는 광학 재료: ${mat}`);
  const f = Math.min(NK.count - 1, Math.max(0, (lam - NK.lam0) / NK.dlam)), i = Math.min(NK.count - 2, Math.floor(f)), t = f - i;
  return [M.n[i] + t * (M.n[i + 1] - M.n[i]), M.k[i] + t * (M.k[i + 1] - M.k[i])];
}
export const eps = (mat, lam, custom) => { const [n, k] = nk(mat, lam, custom); return [n * n - k * k, 2 * n * k]; };

export function epsmap(model, lam) {
  const mm = model.matmap || {}, out = {};
  for (const r of Object.values(model.rasters)) for (const m of Object.keys(r.cov)) out[m] ??= eps(mm[m] || m, lam, model.custom);
  return out;
}

export const makeStack = (model, lam, rasters) => new Stack(model.a1, model.a2, model.layers, model.substrate, rasters, epsmap(model, lam), !!model.oneD);
