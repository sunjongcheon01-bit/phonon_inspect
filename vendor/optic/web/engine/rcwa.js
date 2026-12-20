// In-browser RCWA (Lite): a port of engine/aos/lattice.py, fourier.py and rcwa.py with the same conventions
// (z down, e^{-i w t}, Htilde = eta0 H, harmonics exp(i k0 (Kx x + Ky y))). Complex vectors are { re, im }
// Float64Arrays, complex matrices CM (cla.js). See the Python modules for the derivations.
import { CM, eye, mul, add, inv, eig } from './cla.js';

const TAU = 2 * Math.PI;

/* ---------------- lattice ---------------- */
export function reciprocal(a1, a2) {
  const det = a1[0] * a2[1] - a1[1] * a2[0];
  return [[TAU * a2[1] / det, -TAU * a2[0] / det], [-TAU * a1[1] / det, TAU * a1[0] / det]];
}

// Harmonics (m, n) of the nharm shortest reciprocal vectors, completed to whole shells; (0, 0) first.
export function harmonics(a1, a2, nharm, oneD = false) {
  if (oneD) {
    const M = Math.max(0, Math.floor((nharm - 1) / 2)), out = [[0, 0]];
    for (let m = 1; m <= M; m++) out.push([m, 0], [-m, 0]);
    return out;
  }
  const [b1, b2] = reciprocal(a1, a2);
  const n1 = Math.hypot(...b1), n2 = Math.hypot(...b2);
  let R = Math.ceil(Math.sqrt(nharm)) + 4;
  R = Math.floor(R * Math.max(1, Math.sqrt(Math.max(n1, n2) / Math.max(1e-30, Math.min(n1, n2))))) + 1;
  const all = [];
  for (let m = -R; m <= R; m++) for (let n = -R; n <= R; n++) all.push([m, n, Math.hypot(m * b1[0] + n * b2[0], m * b1[1] + n * b2[1])]);
  all.sort((p, q) => p[2] - q[2] || p[0] - q[0] || p[1] - q[1]);
  const k = Math.min(nharm, all.length), gmax = all[k - 1][2] * (1 + 1e-9) + 1e-12;
  return all.filter(p => p[2] <= gmax).map(p => [p[0], p[1]]);
}

export function kvectors(a1, a2, mn, kx, ky, k0) {
  const [b1, b2] = reciprocal(a1, a2), N = mn.length;
  const Kx = new Float64Array(N), Ky = new Float64Array(N);
  for (let i = 0; i < N; i++) { Kx[i] = (kx + mn[i][0] * b1[0] + mn[i][1] * b2[0]) / k0; Ky[i] = (ky + mn[i][0] * b1[1] + mn[i][1] * b2[1]) / k0; }
  return [Kx, Ky];
}

/* ---------------- Fourier transforms of rasters (grids [u][v], u-major: a[i * nv + j]) ---------------- */
const fftfreq = (k, N) => (k < Math.ceil(N / 2) ? k : k - N);

function fft1(re, im, inverse) {                       // in place, any length (radix 2 when possible, else DFT)
  const N = re.length;
  if (N <= 1) return;
  const sgn = inverse ? 1 : -1;
  if ((N & (N - 1)) === 0) {
    for (let i = 1, j = 0; i < N; i++) {
      let bit = N >> 1;
      for (; j & bit; bit >>= 1) j ^= bit;
      j ^= bit;
      if (i < j) { let t = re[i]; re[i] = re[j]; re[j] = t; t = im[i]; im[i] = im[j]; im[j] = t; }
    }
    for (let len = 2; len <= N; len <<= 1) {
      const ang = sgn * TAU / len, wr = Math.cos(ang), wi = Math.sin(ang);
      for (let i = 0; i < N; i += len) {
        let cr = 1, ci = 0;
        for (let k = 0; k < len / 2; k++) {
          const a = i + k, b = a + len / 2;
          const xr = re[b] * cr - im[b] * ci, xi = re[b] * ci + im[b] * cr;
          re[b] = re[a] - xr; im[b] = im[a] - xi; re[a] += xr; im[a] += xi;
          const t = cr * wr - ci * wi; ci = cr * wi + ci * wr; cr = t;
        }
      }
    }
    return;
  }
  const or = new Float64Array(N), oi = new Float64Array(N);
  for (let k = 0; k < N; k++) {
    let sr = 0, si = 0;
    for (let t = 0; t < N; t++) {
      const a = sgn * TAU * ((k * t) % N) / N, c = Math.cos(a), s = Math.sin(a);
      sr += re[t] * c - im[t] * s; si += re[t] * s + im[t] * c;
    }
    or[k] = sr; oi[k] = si;
  }
  re.set(or); im.set(oi);
}

// 2D DFT (unnormalized forward, 1/N inverse like numpy) of a complex grid { re, im } Nu x Nv.
function fft2(g, Nu, Nv, inverse = false) {
  const re = g.re.slice(), im = g.im.slice();
  const tr = new Float64Array(Math.max(Nu, Nv)), ti = new Float64Array(Math.max(Nu, Nv));
  if (Nv > 1) for (let i = 0; i < Nu; i++) {
    const r = re.subarray(i * Nv, i * Nv + Nv), m = im.subarray(i * Nv, i * Nv + Nv);
    fft1(r, m, inverse);
  }
  if (Nu > 1) for (let j = 0; j < Nv; j++) {
    const r = tr.subarray(0, Nu), m = ti.subarray(0, Nu);
    for (let i = 0; i < Nu; i++) { r[i] = re[i * Nv + j]; m[i] = im[i * Nv + j]; }
    fft1(r, m, inverse);
    for (let i = 0; i < Nu; i++) { re[i * Nv + j] = r[i]; im[i * Nv + j] = m[i]; }
  }
  if (inverse) { const s = 1 / (Nu * Nv); for (let k = 0; k < re.length; k++) { re[k] *= s; im[k] *= s; } }
  return { re, im };
}

// Fourier coefficients c(m, n) (pixel-center convention) at the needed index pairs -> lookup function.
function coefficientsAt(g, Nu, Nv, pairs) {
  const F = fft2(g, Nu, Nv);
  const s = 1 / (Nu * Nv);
  return (m, n) => {
    const i = ((m % Nu) + Nu) % Nu, j = ((n % Nv) + Nv) % Nv, k = i * Nv + j;
    const ph = -Math.PI * (fftfreq(i, Nu) / Nu + fftfreq(j, Nv) / Nv);
    const c = Math.cos(ph), sn = Math.sin(ph), a = F.re[k] * s, b = F.im[k] * s;
    return [a * c - b * sn, a * sn + b * c];
  };
}

function convMatrix(coef, mn, Nu = 0, Nv = 0) {
  const N = mn.length, C = new CM(N);
  // differences of harmonics up to +-D need a raster of more than 2D pixels, or they alias onto wrong coefficients
  if (Nu) {
    const span = k => Math.max(...mn.map(p => p[k])) - Math.min(...mn.map(p => p[k]));
    const Du = span(0), Dv = span(1);
    if ((Nu > 1 && 2 * Du >= Nu) || (Nv > 1 && 2 * Dv >= Nv))
      throw new Error(`래스터 해상도가 차수에 비해 낮습니다 (셀 한 변 ${Math.max(Nu, Nv)} 픽셀, 이 차수에는 ${2 * Math.max(Du, Dv) + 2} 픽셀 이상 필요). 단위셀 단계의 "래스터 해상도"를 올리세요.`);
  }
  for (let i = 0; i < N; i++) for (let j = 0; j < N; j++) {
    const [a, b] = coef(mn[i][0] - mn[j][0], mn[i][1] - mn[j][1]);
    C.re[i * N + j] = a; C.im[i * N + j] = b;
  }
  return C;
}

// Permittivity grid from coverages { mat: Float64Array(Nu * Nv) }; uncovered area is empty space (eps 1).
export function epsGrid(cov, epsmap, size) {
  const re = new Float64Array(size), im = new Float64Array(size), tot = new Float64Array(size);
  for (const c of Object.values(cov)) for (let k = 0; k < size; k++) tot[k] += c[k];
  for (const [m, c] of Object.entries(cov)) {
    const [er, ei] = epsmap[m];
    for (let k = 0; k < size; k++) { const sc = tot[k] > 1 ? 1 / tot[k] : 1, w = c[k] * sc; re[k] += w * er; im[k] += w * ei; }
  }
  for (let k = 0; k < size; k++) { const sc = tot[k] > 1 ? 1 / tot[k] : 1; re[k] += Math.min(1, Math.max(0, 1 - tot[k] * sc)); }
  return { re, im };
}

const ptp = a => { let lo = Infinity, hi = -Infinity; for (const v of a) { if (v < lo) lo = v; if (v > hi) hi = v; } return hi - lo; };
export const isUniform = cov => Object.values(cov).every(c => ptp(c) < 1e-6);

// Unit normal field of the material boundaries (structure tensor of smoothed indicators): [nxx, nxy, nyy] grids
// or null (as fourier.normal_field).
export function normalField(R, a1, a2) {
  const { nu: Nu, nv: Nv, cov } = R, size = Nu * Nv;
  const [b1, b2] = reciprocal(a1, a2);
  const Gx = new Float64Array(size), Gy = new Float64Array(size);
  for (let i = 0; i < Nu; i++) for (let j = 0; j < Nv; j++) {
    const m = fftfreq(i, Nu), n = fftfreq(j, Nv), k = i * Nv + j;
    Gx[k] = m * b1[0] + n * b2[0]; Gy[k] = m * b1[1] + n * b2[1];
  }
  const area = Math.abs(a1[0] * a2[1] - a1[1] * a2[0]);
  const h = Math.min(Nu > 1 ? Math.hypot(...a1) / Nu : Infinity, Nv > 1 ? Math.hypot(...a2) / Nv : Infinity);
  const s1 = h, s2 = 0.08 * Math.sqrt(area);
  const Txx = new Float64Array(size), Txy = new Float64Array(size), Tyy = new Float64Array(size);
  const tot = new Float64Array(size);
  for (const c of Object.values(cov)) for (let k = 0; k < size; k++) tot[k] += c[k];
  const rest = new Float64Array(size);
  for (let k = 0; k < size; k++) rest[k] = Math.min(1, Math.max(0, 1 - tot[k]));
  for (const chi of [...Object.values(cov), rest]) {
    if (ptp(chi) < 1e-6) continue;
    const F = fft2({ re: chi, im: new Float64Array(size) }, Nu, Nv);
    const ax = { re: new Float64Array(size), im: new Float64Array(size) }, ay = { re: new Float64Array(size), im: new Float64Array(size) };
    for (let k = 0; k < size; k++) {
      const g = Math.exp(-0.5 * (Gx[k] ** 2 + Gy[k] ** 2) * s1 * s1), fr = F.re[k] * g, fi = F.im[k] * g;
      ax.re[k] = -Gx[k] * fi; ax.im[k] = Gx[k] * fr; ay.re[k] = -Gy[k] * fi; ay.im[k] = Gy[k] * fr;   // i G F
    }
    const gx = fft2(ax, Nu, Nv, true).re, gy = fft2(ay, Nu, Nv, true).re;
    for (let k = 0; k < size; k++) { Txx[k] += gx[k] * gx[k]; Txy[k] += gx[k] * gy[k]; Tyy[k] += gy[k] * gy[k]; }
  }
  let mx = -Infinity, my = -Infinity;
  for (let k = 0; k < size; k++) { mx = Math.max(mx, Txx[k]); my = Math.max(my, Tyy[k]); }
  if (mx + my < 1e-20) return null;
  const sm = A => {
    const F = fft2({ re: A, im: new Float64Array(size) }, Nu, Nv);
    for (let k = 0; k < size; k++) { const g = Math.exp(-0.5 * (Gx[k] ** 2 + Gy[k] ** 2) * s2 * s2); F.re[k] *= g; F.im[k] *= g; }
    return fft2(F, Nu, Nv, true).re;
  };
  const xx = sm(Txx), xy = sm(Txy), yy = sm(Tyy);
  const nxx = new Float64Array(size), nxy = new Float64Array(size), nyy = new Float64Array(size);
  for (let k = 0; k < size; k++) {
    const th = 0.5 * Math.atan2(2 * xy[k], xx[k] - yy[k]), c = Math.cos(th), s = Math.sin(th);
    nxx[k] = c * c; nxy[k] = c * s; nyy[k] = s * s;
  }
  return [nxx, nxy, nyy];
}

function layerMatrices(R, epsmap, mn, a1, a2, factor, nfield) {
  const { nu: Nu, nv: Nv } = R, size = Nu * Nv;
  const g = epsGrid(R.cov, epsmap, size);
  const gi = { re: new Float64Array(size), im: new Float64Array(size) };
  for (let k = 0; k < size; k++) { const d = g.re[k] ** 2 + g.im[k] ** 2; gi.re[k] = g.re[k] / d; gi.im[k] = -g.im[k] / d; }
  const E = convMatrix(coefficientsAt(g, Nu, Nv), mn, Nu, Nv);
  const Einv = inv(convMatrix(coefficientsAt(gi, Nu, Nv), mn));
  const out = { E, grid: g, nu: Nu, nv: Nv };
  if (factor === 'laurent' || !nfield) return Object.assign(out, { exx: E, exy: null, eyx: null, eyy: E });
  const [Cxx, Cxy, Cyy] = nfield.map(a => convMatrix(coefficientsAt({ re: a, im: new Float64Array(size) }, Nu, Nv), mn));
  const D = add(E, Einv, -1), DCxy = mul(D, Cxy);
  const neg = A => { const B = A.clone(); for (let k = 0; k < B.re.length; k++) { B.re[k] = -B.re[k]; B.im[k] = -B.im[k]; } return B; };
  return Object.assign(out, { exx: add(E, mul(D, Cxx), -1), exy: neg(DCxy), eyx: neg(DCxy), eyy: add(E, mul(D, Cyy), -1), nfield });
}

/* ---------------- modes ---------------- */
// sqrt with Im >= 0 (decaying downward), Re >= 0 when (nearly) real; tiny values lifted to 1e-9.
function csqrtDown(ar, ai) {
  const md = Math.hypot(ar, ai);
  let r = Math.sqrt(Math.max(0, (md + ar) / 2)), i = Math.sqrt(Math.max(0, (md - ar) / 2));
  if (ai < 0) i = -i;
  if (i < -1e-14 || (Math.abs(i) <= 1e-14 && r < 0)) { r = -r; i = -i; }
  if (Math.hypot(r, i) < 1e-9) { r = 1e-9; i = 0; }
  return [r, i];
}

function uniformModes(eps, Kx, Ky) {
  const N = Kx.length, n2 = 2 * N;
  const qr = new Float64Array(n2), qi = new Float64Array(n2);
  const V = new CM(n2), Vi = new CM(n2);
  const cdiv = (ar, ai, br, bi) => { const d = br * br + bi * bi; return [(ar * br + ai * bi) / d, (ai * br - ar * bi) / d]; };
  for (let i = 0; i < N; i++) {
    const [r, im] = csqrtDown(eps[0] - Kx[i] ** 2 - Ky[i] ** 2, eps[1]);
    qr[i] = qr[N + i] = r; qi[i] = qi[N + i] = im;
    const a = cdiv(-Kx[i] * Ky[i], 0, r, im), b = cdiv(Kx[i] ** 2 - eps[0], -eps[1], r, im);
    const c = cdiv(eps[0] - Ky[i] ** 2, eps[1], r, im), d = cdiv(Kx[i] * Ky[i], 0, r, im);
    const set = (M, row, col, z) => { M.re[row * n2 + col] = z[0]; M.im[row * n2 + col] = z[1]; };
    set(V, i, i, a); set(V, i, N + i, b); set(V, N + i, i, c); set(V, N + i, N + i, d);
    // a d - b c = eps exactly; from the entries it cancels to 0 where an order grazes (q -> 0, lambda = period / m)
    const det = [eps[0], eps[1]];
    set(Vi, i, i, cdiv(d[0], d[1], ...det)); set(Vi, i, N + i, cdiv(-b[0], -b[1], ...det));
    set(Vi, N + i, i, cdiv(-c[0], -c[1], ...det)); set(Vi, N + i, N + i, cdiv(a[0], a[1], ...det));
  }
  const W = eye(n2), Ezi = new CM(N), e2 = eps[0] ** 2 + eps[1] ** 2;
  for (let i = 0; i < N; i++) { Ezi.re[i * N + i] = eps[0] / e2; Ezi.im[i * N + i] = -eps[1] / e2; }
  return { uniform: true, eps, qr, qi, W, Wi: W, V, Vi, Ezi, mat: null, grid: null };
}

function patternedModes(mats, Kx, Ky) {
  const N = Kx.length, n2 = 2 * N;
  const Ezi = inv(mats.E), er = Ezi.re, ei = Ezi.im;
  const P = new CM(n2), Q = new CM(n2);
  for (let i = 0; i < N; i++) for (let j = 0; j < N; j++) {
    const k = i * N + j, zr = er[k], zi = ei[k];
    const put = (M, r, c, a, b) => { M.re[r * n2 + c] = a; M.im[r * n2 + c] = b; };
    put(P, i, j, Kx[i] * zr * Ky[j], Kx[i] * zi * Ky[j]);
    put(P, i, N + j, (i === j ? 1 : 0) - Kx[i] * zr * Kx[j], -Kx[i] * zi * Kx[j]);
    put(P, N + i, j, Ky[i] * zr * Ky[j] - (i === j ? 1 : 0), Ky[i] * zi * Ky[j]);
    put(P, N + i, N + j, -Ky[i] * zr * Kx[j], -Ky[i] * zi * Kx[j]);
    const g = (M, kk) => (M ? [M.re[kk], M.im[kk]] : [0, 0]);
    const [xxr, xxi] = g(mats.exx, k), [xyr, xyi] = g(mats.exy, k), [yxr, yxi] = g(mats.eyx, k), [yyr, yyi] = g(mats.eyy, k);
    const d = i === j;
    put(Q, i, j, (d ? -Kx[i] * Ky[i] : 0) - yxr, -yxi);
    put(Q, i, N + j, (d ? Kx[i] ** 2 : 0) - yyr, -yyi);
    put(Q, N + i, j, xxr - (d ? Ky[i] ** 2 : 0), xxi);
    put(Q, N + i, N + j, (d ? Ky[i] * Kx[i] : 0) + xyr, xyi);
  }
  const { wr, wi, V: W } = eig(mul(P, Q));
  const qr = new Float64Array(n2), qi = new Float64Array(n2);
  for (let k = 0; k < n2; k++) [qr[k], qi[k]] = csqrtDown(wr[k], wi[k]);
  const V = mul(Q, W);
  for (let c = 0; c < n2; c++) {
    const d = qr[c] ** 2 + qi[c] ** 2, ir = qr[c] / d, ii = -qi[c] / d;
    for (let r = 0; r < n2; r++) { const k = r * n2 + c, a = V.re[k], b = V.im[k]; V.re[k] = a * ir - b * ii; V.im[k] = a * ii + b * ir; }
  }
  return { uniform: false, eps: null, qr, qi, W, V, Wi: inv(W), Vi: inv(V), Ezi, mat: mats, grid: mats.grid };
}

/* ---------------- stack ---------------- */
// rasters: { key: { nu, nv, cov: { mat: Float64Array(nu * nv) } } }; epsmap: { mat: [re, im] }.
export class Stack {
  constructor(a1, a2, layers, substrate, rasters, epsmap, oneD = false, ambient = [1, 0]) {
    Object.assign(this, { a1, a2, layers, substrate, rasters, epsmap, oneD, ambient });
    this._nf = {};
  }
  nfield(key) { if (!(key in this._nf)) this._nf[key] = normalField(this.rasters[key], this.a1, this.a2); return this._nf[key]; }
  uniformEps(key) {
    const R = this.rasters[key];
    if (!isUniform(R.cov)) return null;
    const one = {};
    for (const [m, c] of Object.entries(R.cov)) one[m] = new Float64Array([c[0]]);
    const g = epsGrid(one, this.epsmap, 1);
    return [g.re[0], g.im[0]];
  }
}

export function layerModes(st, key, Kx, Ky, mn, factor = 'nv') {
  const e = st.uniformEps(key);
  if (e) return uniformModes(e, Kx, Ky);
  const mats = layerMatrices(st.rasters[key], st.epsmap, mn, st.a1, st.a2, factor, factor === 'nv' ? st.nfield(key) : null);
  return patternedModes(mats, Kx, Ky);
}

const diagScaleRows = (x, A) => { const B = A.clone(), m = A.m; for (let i = 0; i < A.n; i++) for (let j = 0; j < m; j++) { const k = i * m + j, a = B.re[k], b = B.im[k]; B.re[k] = a * x.re[i] - b * x.im[i]; B.im[k] = a * x.im[i] + b * x.re[i]; } return B; };
const diagScaleCols = (A, x) => { const B = A.clone(), m = A.m; for (let i = 0; i < A.n; i++) for (let j = 0; j < m; j++) { const k = i * m + j, a = B.re[k], b = B.im[k]; B.re[k] = a * x.re[j] - b * x.im[j]; B.im[k] = a * x.im[j] + b * x.re[j]; } return B; };
const expq = (M, k0, d) => { const n = M.qr.length, re = new Float64Array(n), im = new Float64Array(n); for (let k = 0; k < n; k++) { const ar = -M.qi[k] * k0 * d, ai = M.qr[k] * k0 * d, e = Math.exp(Math.min(ar, 600)); re[k] = e * Math.cos(ai); im[k] = e * Math.sin(ai); } return { re, im }; };

function incidentPols(mn, kx, ky, k0, ambient, N) {
  const i0 = mn.findIndex(p => p[0] === 0 && p[1] === 0);
  const kp = Math.hypot(kx, ky), phi = kp > 1e-12 ? Math.atan2(ky, kx) : 0;
  const nam = Math.sqrt(ambient[0]);
  const c2 = 1 - (kp / (k0 * nam)) ** 2, cth = c2 >= 0 ? Math.sqrt(c2) : 0;
  const P = new CM(2 * N, 2);
  P.re[i0 * 2 + 0] = -Math.sin(phi); P.re[(N + i0) * 2 + 0] = Math.cos(phi);
  P.re[i0 * 2 + 1] = cth * Math.cos(phi); P.re[(N + i0) * 2 + 1] = cth * Math.sin(phi);
  return { pols: P, i0, phi, cth };
}

// Solve the stack for the s and p plane waves of in-plane wavevector (kx, ky) (rad/nm). modes: optional cache.
export function solve(st, lam, kx, ky, mn, factor = 'nv', modes = null) {
  const k0 = TAU / lam;
  const [Kx, Ky] = kvectors(st.a1, st.a2, mn, kx, ky, k0);
  const N = Kx.length, cache = modes || {};
  const modesOf = key => (cache[key] ??= layerModes(st, key, Kx, Ky, mn, factor));
  const amb = uniformModes(st.ambient, Kx, Ky);
  const seq = [[amb, 0]].concat(st.layers.map(L => [modesOf(L.key), +L.d]), [[modesOf(st.substrate), 0]]);
  const n = seq.length;
  const X = seq.map(([M, d]) => (d ? expq(M, k0, d) : { re: new Float64Array(2 * N).fill(1), im: new Float64Array(2 * N) }));
  const Gam = new Array(n).fill(null), Rb = new Array(n), Ai = new Array(n), pairs = new Map();
  const ids = new Map(); let nid = 0; const id = M => (ids.has(M) ? ids.get(M) : (ids.set(M, ++nid), nid));
  for (let j = n - 2; j >= 0; j--) {
    const Mj = seq[j][0], Mk = seq[j + 1][0], pk = id(Mj) + ',' + id(Mk);
    if (!pairs.has(pk)) {
      const Pw = Mj.uniform ? Mk.W : mul(Mj.Wi, Mk.W), Pv = mul(Mj.Vi, Mk.V);
      pairs.set(pk, [add(Pw, Pv), add(Pw, Pv, -1)]);
    }
    const [S, D] = pairs.get(pk), G = Gam[j + 1];
    let A, B;
    if (!G) { A = S; B = D; } else { A = add(S, mul(D, G)); B = add(D, mul(S, G)); }
    const half = M => { const C = M.clone(); for (let k = 0; k < C.re.length; k++) { C.re[k] *= 0.5; C.im[k] *= 0.5; } return C; };
    A = half(A); B = half(B);
    Ai[j] = inv(A);
    Rb[j] = mul(B, Ai[j]);
    Gam[j] = diagScaleCols(diagScaleRows(X[j], Rb[j]), X[j]);
  }
  const { pols, i0, phi, cth } = incidentPols(mn, kx, ky, k0, st.ambient, N);
  const cp = new Array(n), cm = new Array(n);
  cp[0] = pols;
  for (let j = 0; j < n - 1; j++) {
    const a = diagScaleRows(X[j], cp[j]);
    cm[j] = mul(Rb[j], a);
    cp[j + 1] = mul(Ai[j], a);
  }
  cm[n - 1] = new CM(2 * N, 2);
  return new Solution(st, lam, k0, kx, ky, mn, Kx, Ky, seq, cp, cm, i0, phi, cth, cache);
}

export class Solution {
  constructor(st, lam, k0, kx, ky, mn, Kx, Ky, seq, cp, cm, i0, phi, cth, modes) {
    Object.assign(this, { stack: st, lam, k0, kx, ky, mn, Kx, Ky, seq, cp, cm, i0, phi, cth, modes });
    this.N = Kx.length;
    this.tops = [0];
    for (let j = 1; j < seq.length - 1; j++) this.tops.push(this.tops[j - 1] + seq[j][1]);
    this.depth = this.tops[this.tops.length - 1];
    this.npol = 2;
  }
  locate(z) {
    const n = this.seq.length;
    if (z < 0) return [0, z];
    for (let j = 1; j < n - 1; j++) {
      const top = this.tops[j - 1], d = this.seq[j][1];
      if (z < top + d || (j === n - 2 && z <= top + d)) return [j, z - top];
    }
    return [n - 1, z - this.depth];
  }
  // Fourier amplitudes at depth z: { e: CM (2N x 2), h: CM, ez, hz (N x 2), layer, M }
  amplitudes(z, part = 'both') {
    const [j, t] = this.locate(z), [M, d] = this.seq[j], k0 = this.k0, n2 = 2 * this.N, N = this.N;
    const last = j === this.seq.length - 1;
    const fd = new CM(n2, 2), fu = new CM(n2, 2), cp = this.cp[j], cm = this.cm[j];
    for (let k = 0; k < n2; k++) {
      const ar = -M.qi[k] * k0 * t, ai = M.qr[k] * k0 * t, e = Math.exp(Math.min(ar, 600)), xr = e * Math.cos(ai), xi = e * Math.sin(ai);
      let ur = 0, ui = 0;
      if (!last) { const br = -M.qi[k] * k0 * (d - t), bi = M.qr[k] * k0 * (d - t), f = Math.exp(Math.min(br, 600)); ur = f * Math.cos(bi); ui = f * Math.sin(bi); }
      for (let p = 0; p < 2; p++) {
        const o = k * 2 + p;
        if (part !== 'up') { fd.re[o] = xr * cp.re[o] - xi * cp.im[o]; fd.im[o] = xr * cp.im[o] + xi * cp.re[o]; }
        if (part !== 'down' && !last) { fu.re[o] = ur * cm.re[o] - ui * cm.im[o]; fu.im[o] = ur * cm.im[o] + ui * cm.re[o]; }
      }
    }
    const e = mul(M.W, add(fd, fu)), h = mul(M.V, add(fd, fu, -1));
    // ez = -Ezi (Kx hy - Ky hx), hz = Kx ey - Ky ex
    const t1 = new CM(N, 2), hz = new CM(N, 2);
    for (let i = 0; i < N; i++) for (let p = 0; p < 2; p++) {
      const ix = i * 2 + p, iy = (N + i) * 2 + p, o = i * 2 + p;
      t1.re[o] = this.Kx[i] * h.re[iy] - this.Ky[i] * h.re[ix]; t1.im[o] = this.Kx[i] * h.im[iy] - this.Ky[i] * h.im[ix];
      hz.re[o] = this.Kx[i] * e.re[iy] - this.Ky[i] * e.re[ix]; hz.im[o] = this.Kx[i] * e.im[iy] - this.Ky[i] * e.im[ix];
    }
    const ez = mul(M.Ezi, t1);
    for (let k = 0; k < ez.re.length; k++) { ez.re[k] = -ez.re[k]; ez.im[k] = -ez.im[k]; }
    return { e, h, ez, hz, layer: j, M };
  }
  _flux(e, h) {                                  // sum over harmonics of Re(ex hy* - ey hx*) per polarization
    const N = this.N, out = [0, 0];
    for (let i = 0; i < N; i++) for (let p = 0; p < 2; p++) {
      const ex = i * 2 + p, ey = (N + i) * 2 + p;
      out[p] += e.re[ex] * h.re[ey] + e.im[ex] * h.im[ey] - (e.re[ey] * h.re[ex] + e.im[ey] * h.im[ex]);
    }
    return out;
  }
  incidentFlux() { if (!this._inc) { const M = this.seq[0][0]; this._inc = this._flux(this.cp[0], mul(M.V, this.cp[0])); } return this._inc; }
  flux(z) { const a = this.amplitudes(z), f = this._flux(a.e, a.h), inc = this.incidentFlux(); return [f[0] / inc[0], f[1] / inc[1]]; }
  _orderFlux(e, h) {                             // per harmonic (N x 2)
    const N = this.N, out = Array.from({ length: N }, () => [0, 0]);
    for (let i = 0; i < N; i++) for (let p = 0; p < 2; p++) {
      const ex = i * 2 + p, ey = (N + i) * 2 + p;
      out[i][p] = e.re[ex] * h.re[ey] + e.im[ex] * h.im[ey] - (e.re[ey] * h.re[ex] + e.im[ey] * h.im[ex]);
    }
    return out;
  }
  reflected() {
    const M = this.seq[0][0], e = mul(M.W, this.cm[0]), h = mul(M.V, this.cm[0]);
    for (let k = 0; k < h.re.length; k++) { h.re[k] = -h.re[k]; h.im[k] = -h.im[k]; }
    const inc = this.incidentFlux();
    return { P: this._orderFlux(e, h).map(r => [-r[0] / inc[0], -r[1] / inc[1]]), e };
  }
  transmitted() {
    const M = this.seq[this.seq.length - 1][0], e = mul(M.W, this.cp[this.cp.length - 1]), h = mul(M.V, this.cp[this.cp.length - 1]);
    const inc = this.incidentFlux();
    if (M.uniform) return this._orderFlux(e, h).map(r => [r[0] / inc[0], r[1] / inc[1]]);
    const f = this._flux(e, h);
    return [[f[0] / inc[0], f[1] / inc[1]]];
  }
  propagating(eps = null) {
    const e = eps ? eps[0] : this.stack.ambient[0];
    return Array.from(this.Kx, (kx, i) => kx * kx + this.Ky[i] ** 2 < e - 1e-12);
  }
  energy() {
    const n = this.seq.length, sum = rows => rows.reduce((a, r) => [a[0] + r[0], a[1] + r[1]], [0, 0]);
    const R = sum(this.reflected().P), T = sum(this.transmitted());
    const S = [];
    for (let j = 1; j < n - 1; j++) S.push(this.flux(this.tops[j - 1] + 1e-9));
    S.push(this.flux(this.depth + 1e-9));
    const A = [];
    for (let i = 0; i < S.length - 1; i++) A.push([S[i][0] - S[i + 1][0], S[i][1] - S[i + 1][1]]);
    return { R, T, A, S };
  }
  pixel(x, y, Nu, Nv) {
    const a1 = this.stack.a1, a2 = this.stack.a2, det = a1[0] * a2[1] - a1[1] * a2[0];
    let u = (a2[1] * x - a2[0] * y) / det, v = (-a1[1] * x + a1[0] * y) / det;
    u -= Math.floor(u); v -= Math.floor(v);
    return [Math.floor(u * Nu) % Nu, Math.floor(v * Nv) % Nv];
  }
  // Cartesian fields at points (x[], y[]) of depth z: { E: [pol][comp] -> {re, im}, H } (P points)
  // plane-wave phases of the harmonics at points (x[], y[]): P x N (reuse across depths with fieldsAt)
  phases(x, y) {
    const N = this.N, P = x.length, k0 = this.k0, ph = new CM(P, N);
    for (let p = 0; p < P; p++) for (let i = 0; i < N; i++) {
      const ang = k0 * (x[p] * this.Kx[i] + y[p] * this.Ky[i]);
      ph.re[p * N + i] = Math.cos(ang); ph.im[p * N + i] = Math.sin(ang);
    }
    return ph;
  }
  fieldsAt(z, x, y, which = ['E', 'H'], part = 'both', ph = null) {
    const a = this.amplitudes(z, part), N = this.N, P = x.length;
    ph ??= this.phases(x, y);
    const sub = (A, off) => { const B = new CM(N, 2); B.re.set(A.re.subarray(off * 2, off * 2 + 2 * N)); B.im.set(A.im.subarray(off * 2, off * 2 + 2 * N)); return B; };
    const pick = C => [0, 1].map(p => ({ re: Float64Array.from({ length: P }, (_, k) => C.re[k * 2 + p]), im: Float64Array.from({ length: P }, (_, k) => C.im[k * 2 + p]) }));
    const out = {};
    if (which.includes('E')) {
      let ex = mul(ph, sub(a.e, 0)), ey = mul(ph, sub(a.e, N)), ez = mul(ph, a.ez);
      const M = a.M;
      if (M.mat && M.mat.nfield) [ex, ey] = this._normalFix(ex, ey, a, ph, x, y, M);
      const X = pick(ex), Y = pick(ey), Z = pick(ez);
      out.E = [0, 1].map(p => [X[p], Y[p], Z[p]]);
    }
    if (which.includes('H')) {
      const X = pick(mul(ph, sub(a.h, 0))), Y = pick(mul(ph, sub(a.h, N))), Z = pick(mul(ph, a.hz));
      out.H = [0, 1].map(p => [X[p], Y[p], Z[p]]);
    }
    return out;
  }
  // in-plane normal component of E from D / eps (D_n continuous across vertical walls)
  _normalFix(ex, ey, a, ph, x, y, M) {
    const m = M.mat, N = this.N, P = x.length;
    const eX = new CM(N, 2), eY = new CM(N, 2);
    eX.re.set(a.e.re.subarray(0, 2 * N)); eX.im.set(a.e.im.subarray(0, 2 * N));
    eY.re.set(a.e.re.subarray(2 * N, 4 * N)); eY.im.set(a.e.im.subarray(2 * N, 4 * N));
    const dx = mul(ph, add(mul(m.exx, eX), mul(m.exy, eY))), dy = mul(ph, add(mul(m.eyx, eX), mul(m.eyy, eY)));
    const [nxx, nxy, nyy] = m.nfield, Nv = m.nv, Nu = m.nu;
    const Ex = ex.clone(), Ey = ey.clone();
    for (let p = 0; p < P; p++) {
      const [iu, iv] = this.pixel(x[p], y[p], Nu, Nv), g = iu * Nv + iv;
      const cxx = nxx[g], cxy = nxy[g], cyy = nyy[g], er = M.grid.re[g], ei = M.grid.im[g], e2 = er * er + ei * ei;
      for (let q = 0; q < 2; q++) {
        const o = p * 2 + q;
        const exr = ex.re[o], exi = ex.im[o], eyr = ey.re[o], eyi = ey.im[o];
        const tr = exr - (cxx * exr + cxy * eyr), ti = exi - (cxx * exi + cxy * eyi);
        const ur = eyr - (cxy * exr + cyy * eyr), ui = eyi - (cxy * exi + cyy * eyi);
        const nxr = cxx * dx.re[o] + cxy * dy.re[o], nxi = cxx * dx.im[o] + cxy * dy.im[o];
        const nyr = cxy * dx.re[o] + cyy * dy.re[o], nyi = cxy * dx.im[o] + cyy * dy.im[o];
        Ex.re[o] = tr + (nxr * er + nxi * ei) / e2; Ex.im[o] = ti + (nxi * er - nxr * ei) / e2;
        Ey.re[o] = ur + (nyr * er + nyi * ei) / e2; Ey.im[o] = ui + (nyi * er - nyr * ei) / e2;
      }
    }
    return [Ex, Ey];
  }
  epsAt(z, x, y) {
    const [j] = this.locate(z), M = this.seq[j][0], P = x.length, out = { re: new Float64Array(P), im: new Float64Array(P) };
    if (M.uniform) { out.re.fill(M.eps[0]); out.im.fill(M.eps[1]); return out; }
    for (let p = 0; p < P; p++) { const [iu, iv] = this.pixel(x[p], y[p], M.mat.nu, M.mat.nv), g = iu * M.mat.nv + iv; out.re[p] = M.grid.re[g]; out.im[p] = M.grid.im[g]; }
    return out;
  }
}

/* ---------------- fast R / T: S-matrices with doubling of repeated layer runs ---------------- */
function star(A, B) {
  if (A.x && B.x) { const re = new Float64Array(A.x.re.length), im = new Float64Array(re.length); for (let k = 0; k < re.length; k++) { re[k] = A.x.re[k] * B.x.re[k] - A.x.im[k] * B.x.im[k]; im[k] = A.x.re[k] * B.x.im[k] + A.x.im[k] * B.x.re[k]; } return { x: { re, im } }; }
  if (B.x) return { s: [A.s[0], diagScaleCols(A.s[1], B.x), diagScaleRows(B.x, A.s[2]), diagScaleCols(diagScaleRows(B.x, A.s[3]), B.x)] };
  if (A.x) return { s: [diagScaleCols(diagScaleRows(A.x, B.s[0]), A.x), diagScaleRows(A.x, B.s[1]), diagScaleCols(B.s[2], A.x), B.s[3]] };
  const [A11, A12, A21, A22] = A.s, [B11, B12, B21, B22] = B.s, I = eye(A11.n);
  const L1 = inv(add(I, mul(B11, A22), -1)), L2 = inv(add(I, mul(A22, B11), -1));
  return { s: [add(A11, mul(A12, mul(L1, mul(B11, A21)))), mul(A12, mul(L1, B12)), mul(B21, mul(L2, A21)), add(B22, mul(B21, mul(L2, mul(A22, B12))))] };
}
function iface(Mj, Mk) {
  const Pw = Mj.uniform ? Mk.W : mul(Mj.Wi, Mk.W), Pv = mul(Mj.Vi, Mk.V), I = eye(Pw.n);
  const Si = inv(add(Pw, Pv)), S21 = add(Si, Si);
  const S22 = mul(Si, add(Pw, Pv, -1)); for (let k = 0; k < S22.re.length; k++) { S22.re[k] = -S22.re[k]; S22.im[k] = -S22.im[k]; }
  return { s: [add(mul(Pw, S21), I, -1), mul(Pw, add(I, S22)), S21, S22] };
}
function power(S, r) { let out = null; while (r) { if (r & 1) out = out ? star(out, S) : S; r >>= 1; if (r) S = star(S, S); } return out; }
function runs(seq, maxp = 6, minr = 3) {
  const n = seq.length, same = (a, b) => seq[a][0] === seq[b][0] && Math.abs(seq[a][1] - seq[b][1]) < 1e-9, out = [];
  let i = 1;
  while (i < n - 1) {
    let best = [1, 1];
    for (let p = 1; p <= maxp; p++) {
      let r = 1;
      while (i + (r + 1) * p <= n - 1 && Array.from({ length: p }, (_, k) => k).every(k => same(i + k, i + r * p + k))) r++;
      if (r >= minr && p * r > best[0] * best[1]) best = [p, r];
    }
    out.push([i, best[0], best[1]]);
    i += best[0] * best[1];
  }
  return out;
}
export function doublingGain(st) {
  const seq = [[null, 0]].concat(st.layers.map(L => [L.key, +L.d]), [[null, 0]]);
  return runs(seq).filter(([, , r]) => r > 2).reduce((a, [, p, r]) => a + p * r - p * (1 + Math.floor(Math.log2(r - 1)) * 2), 0);
}

export function fastRT(st, lam, kx, ky, mn, factor = 'nv', modes = null) {
  const k0 = TAU / lam, [Kx, Ky] = kvectors(st.a1, st.a2, mn, kx, ky, k0), N = Kx.length, cache = modes || {};
  const modesOf = key => (cache[key] ??= layerModes(st, key, Kx, Ky, mn, factor));
  const amb = uniformModes(st.ambient, Kx, Ky);
  const seq = [[amb, 0]].concat(st.layers.map(L => [modesOf(L.key), +L.d]), [[modesOf(st.substrate), 0]]), n = seq.length;
  const ic = new Map(), ids = new Map(); let nid = 0; const id = M => (ids.has(M) ? ids.get(M) : (ids.set(M, ++nid), nid));
  const fc = (a, b) => { const k = id(seq[a][0]) + ',' + id(seq[b][0]); if (!ic.has(k)) ic.set(k, iface(seq[a][0], seq[b][0])); return ic.get(k); };
  const prop = j => ({ x: expq(seq[j][0], k0, seq[j][1]) });
  let S = n > 2 ? fc(0, 1) : fc(0, n - 1);
  for (const [i, p, r] of runs(seq)) {
    let blk = null, lastB = null;
    for (let k = 0; k < p; k++) { const j = i + k, nxt = k === p - 1 ? i : j + 1, e = star(prop(j), fc(j, nxt)); blk = blk ? star(blk, e) : e; }
    for (let k = 0; k < p; k++) { const j = i + (r - 1) * p + k, e = star(prop(j), fc(j, j + 1)); lastB = lastB ? star(lastB, e) : e; }
    if (r > 1) S = star(S, power(blk, r - 1));
    S = star(S, lastB);
  }
  const { pols, i0 } = incidentPols(mn, kx, ky, k0, st.ambient, N);
  const flux = (e, h) => { const out = Array.from({ length: N }, () => [0, 0]); for (let i = 0; i < N; i++) for (let p = 0; p < 2; p++) { const ex = i * 2 + p, ey = (N + i) * 2 + p; out[i][p] = e.re[ex] * h.re[ey] + e.im[ex] * h.im[ey] - (e.re[ey] * h.re[ex] + e.im[ey] * h.im[ex]); } return out; };
  const incR = flux(pols, mul(amb.V, pols)).reduce((a, r) => [a[0] + r[0], a[1] + r[1]], [0, 0]);
  const up = mul(S.s[0], pols), hu = mul(amb.V, up);
  for (let k = 0; k < hu.re.length; k++) { hu.re[k] = -hu.re[k]; hu.im[k] = -hu.im[k]; }
  const Rk = flux(mul(amb.W, up), hu).map(r => [-r[0] / incR[0], -r[1] / incR[1]]);
  const Ms = seq[n - 1][0], down = mul(S.s[2], pols);
  const Tk = flux(mul(Ms.W, down), mul(Ms.V, down)).map(r => [r[0] / incR[0], r[1] / incR[1]]);
  const sum = rows => rows.reduce((a, r) => [a[0] + r[0], a[1] + r[1]], [0, 0]);
  return { R: sum(Rk), T: sum(Tk), R0: Rk[i0], fast: true };
}

/* ---------------- layer modes between workers ---------------- */
// Plain object of a layer's modes and the buffers to transfer (postMessage); unpackModes restores the matrices.
const MATS = ['W', 'Wi', 'V', 'Vi', 'Ezi'], LMATS = ['E', 'exx', 'exy', 'eyx', 'eyy'];
export function packModes(M) {
  const tr = [], cm = A => { if (!A) return null; tr.push(A.re.buffer, A.im.buffer); return { n: A.n, m: A.m, re: A.re, im: A.im }; };
  const out = { uniform: M.uniform, eps: M.eps, qr: M.qr, qi: M.qi };
  tr.push(M.qr.buffer, M.qi.buffer);
  // a uniform layer's W and Wi are the same identity matrix: send it once
  for (const k of MATS) out[k] = k === 'Wi' && M.Wi === M.W ? 'W' : cm(M[k]);
  if (M.mat) {
    const m = M.mat;
    out.mat = { nu: m.nu, nv: m.nv, grid: m.grid, nfield: m.nfield || null };
    tr.push(m.grid.re.buffer, m.grid.im.buffer, ...(m.nfield || []).map(a => a.buffer));
    for (const k of LMATS) out.mat[k] = k !== 'E' && m[k] === m.E ? 'E' : cm(m[k]);
  }
  return [out, [...new Set(tr)]];
}
export function unpackModes(o) {
  const cm = A => (A ? new CM(A.n, A.m, A.re, A.im) : null), M = { uniform: o.uniform, eps: o.eps, qr: o.qr, qi: o.qi, mat: null, grid: null };
  for (const k of MATS) if (o[k] !== 'W') M[k] = cm(o[k]);
  if (o.Wi === 'W') M.Wi = M.W;
  if (o.mat) {
    const m = { nu: o.mat.nu, nv: o.mat.nv, grid: o.mat.grid, nfield: o.mat.nfield };
    for (const k of LMATS) if (o.mat[k] !== 'E') m[k] = cm(o.mat[k]);
    for (const k of LMATS) if (o.mat[k] === 'E') m[k] = m.E;
    M.mat = m; M.grid = m.grid;
  }
  return M;
}
// all transferable buffers of packed modes
export const modeBuffers = o => {
  const out = [], cm = A => { if (A && typeof A === 'object') out.push(A.re.buffer, A.im.buffer); };
  out.push(o.qr.buffer, o.qi.buffer);
  for (const k of MATS) cm(o[k]);
  if (o.mat) { out.push(o.mat.grid.re.buffer, o.mat.grid.im.buffer, ...(o.mat.nfield || []).map(a => a.buffer)); for (const k of LMATS) cm(o.mat[k]); }
  return [...new Set(out)];
};

// building blocks for tools that compose S-matrices themselves (tools/stairfree)
export { star, iface, expq, incidentPols, uniformModes };
