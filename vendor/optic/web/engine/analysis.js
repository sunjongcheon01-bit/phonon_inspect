// Transmission analysis of one condition (port of engine/aos/analysis.py without the region indices): energy
// balance, orders, flux and absorption versus depth, absorption per material, cross-section and plan-view maps,
// layer modes. Float arrays the Python engine sends as base64 float32 are Float32Arrays here (api.f32 takes both).
import { harmonics, solve, fastRT, doublingGain } from './rcwa.js';

const POL_NAMES = ['s', 'p'];
const RAD = Math.PI / 180;
export const linspace = (a, b, n) => Float64Array.from({ length: n }, (_, i) => (n > 1 ? a + (b - a) * i / (n - 1) : a));
const mean = a => { let s = 0; for (const v of a) s += v; return s / (a.length || 1); };
const f32 = a => Float32Array.from(a);

export function incidence(lam, thetaDeg, phiDeg, epsAmb = [1, 0]) {
  const k0 = 2 * Math.PI / lam, kp = k0 * Math.sqrt(epsAmb[0]) * Math.sin(thetaDeg * RAD);
  return [kp * Math.cos(phiDeg * RAD), kp * Math.sin(phiDeg * RAD)];
}

export function cutAxes(a1, a2) {
  const L1 = Math.hypot(...a1), u = [a1[0] / L1, a1[1] / L1], w = [-u[1], u[0]];
  let best = null;
  for (let m = -8; m <= 8; m++) for (let n = 1; n <= 8; n++) {
    const v = [m * a1[0] + n * a2[0], m * a1[1] + n * a2[1]], L = Math.hypot(...v);
    if (Math.abs((v[0] * u[0] + v[1] * u[1]) / L) < 1e-6 && (best === null || L < best)) best = L;
  }
  if (best === null) best = Math.abs(a1[0] * a2[1] - a1[1] * a2[0]) / L1;
  return [['a1', u, L1], ['perp', w, best]];
}

export function depthGrid(sol, nz, air) {
  const sub = Math.max(0.15 * sol.depth, 0.5 * sol.lam);
  return linspace(-air, sol.depth + sub, nz);
}

function layerTable(sol, model) {
  const rows = [];
  for (let j = 1; j < sol.seq.length - 1; j++) { const L = model.layers[j - 1]; rows.push({ z0: sol.tops[j - 1], d: +L.d, key: L.key }); }
  return rows;
}

export function solveCondition(st, s, modes = null) {
  const lam = +s.lam, [kx, ky] = incidence(lam, s.theta || 0, s.phi || 0, st.ambient);
  const mn = harmonics(st.a1, st.a2, +(s.nharm || 121), st.oneD);
  return solve(st, lam, kx, ky, mn, s.factor || 'nv', modes);
}

const sumCols = rows => rows.reduce((a, r) => [a[0] + r[0], a[1] + r[1]], [0, 0]);

export function report(model, sol, s, tSolve = 0) {
  const t0 = performance.now(), st = sol.stack, lam = sol.lam;
  const out = { lam, nharm: sol.N, pols: POL_NAMES, depth: sol.depth };
  const en = sol.energy(), Asum = sumCols(en.A);
  out.energy = { R: en.R, T: en.T, A: [0, 1].map(p => en.A.map(a => a[p])), balance: [0, 1].map(p => en.R[p] + en.T[p] + Asum[p] - 1), spurious: spurious(st, en) };
  out.layers = layerTable(sol, model);
  out.orders = orders(sol);
  const o = s.outputs || {}, nz = +(o.nz || 400), air = +(o.air ?? 0.25 * lam);
  out.flux = fluxProfile(sol, nz, air);
  out.absorption = absorptionByMaterial(sol, en);
  if (o.maps !== false) {
    out.maps = ['a1', 'perp'].map(dir => crossSection(sol, { dir, nx: +(o.nx || 160), nz }, air));
    out.plan = planViews(sol, o.depths || defaultDepths(sol), +(o.ng || 110));
  }
  if (o.modes !== false) out.modes = modeTable(sol);
  out.time = { solve: tSolve, total: tSolve + (performance.now() - t0) / 1000 };
  return out;
}

function spurious(st, en) {
  const out = [0, 0];
  st.layers.forEach((L, j) => {
    const cov = st.rasters[L.key].cov;
    if (Object.keys(cov).every(m => Math.abs(st.epsmap[m][1]) < 1e-9)) for (let p = 0; p < 2; p++) out[p] += Math.abs(en.A[j][p]);
  });
  return out;
}

function orders(sol) {
  const R = sol.reflected().P, T = sol.transmitted(), sub = sol.seq[sol.seq.length - 1][0];
  const propR = sol.propagating(), rows = [];
  sol.mn.forEach(([m, n], i) => {
    const k2 = sol.Kx[i] ** 2 + sol.Ky[i] ** 2, propT = sub.uniform && k2 < sub.eps[0] - 1e-12;
    if (!(propR[i] || propT)) return;
    const kp = Math.sqrt(k2);
    const row = { m, n, kx: sol.Kx[i], ky: sol.Ky[i], phi: Math.atan2(sol.Ky[i], sol.Kx[i]) / RAD };
    if (propR[i]) { row.R = R[i]; row.thetaR = Math.asin(Math.min(1, kp / Math.sqrt(sol.stack.ambient[0]))) / RAD; }
    if (propT && T.length === sol.N) { row.T = T[i]; row.thetaT = Math.asin(Math.min(1, kp / Math.sqrt(sub.eps[0]))) / RAD; }
    rows.push(row);
  });
  return rows;
}

function fluxProfile(sol, nz, air) {
  const z = depthGrid(sol, nz, air), S = [[], []];
  for (const zz of z) { const f = sol.flux(zz); S[0].push(f[0]); S[1].push(f[1]); }
  return { z: Array.from(z), S };
}

function gauss(nq) {                                    // Gauss-Legendre nodes / weights on [0, 1]
  const x = [], w = [];
  for (let i = 1; i <= nq; i++) {
    let t = Math.cos(Math.PI * (i - 0.25) / (nq + 0.5)), dp = 0;
    for (let it = 0; it < 100; it++) {
      let p0 = 1, p1 = t;
      for (let k = 2; k <= nq; k++) { const p2 = ((2 * k - 1) * t * p1 - (k - 1) * p0) / k; p0 = p1; p1 = p2; }
      dp = nq * (t * p1 - p0) / (t * t - 1);
      const dt = p1 / dp; t -= dt;
      if (Math.abs(dt) < 1e-15) break;
    }
    x.push(0.5 * (1 - t)); w.push(1 / ((1 - t * t) * dp * dp));
  }
  return [x, w];
}

const E2of = (E, p, k) => E[p][0].re[k] ** 2 + E[p][0].im[k] ** 2 + E[p][1].re[k] ** 2 + E[p][1].im[k] ** 2 + E[p][2].re[k] ** 2 + E[p][2].im[k] ** 2;
const biggest = cov => Object.keys(cov).reduce((b, m) => (b === null || mean(cov[m]) > mean(cov[b]) ? m : b), null);

export function absorptionByMaterial(sol, en, ng = 32) {
  const st = sol.stack, { a1, a2 } = st, x = [], y = [], U = [], V = [];
  for (let i = 0; i < ng; i++) for (let j = 0; j < ng; j++) {
    const u = (i + 0.5) / ng, v = (j + 0.5) / ng;
    U.push(u); V.push(v); x.push(u * a1[0] + v * a2[0]); y.push(u * a1[1] + v * a2[1]);
  }
  let ph = null;
  const perLayer = [], totals = {};
  for (let j = 1; j < sol.seq.length - 1; j++) {
    const [M, d] = sol.seq[j], R = st.rasters[st.layers[j - 1].key], cov = R.cov, Aj = en.A[j - 1];
    let split;
    if (M.uniform) { const m = biggest(cov); split = m ? { [m]: Aj.slice() } : {}; }
    else {
      const nq = Math.min(10, Math.max(2, Math.ceil(d / (sol.lam / 12)))), [zs, ws] = gauss(nq);
      const idx = U.map((u, k) => Math.floor(u * R.nu) * R.nv + Math.floor(V[k] * R.nv));
      const dens = Object.fromEntries(Object.keys(cov).map(m => [m, [0, 0]]));
      ph ??= sol.phases(x, y);
      zs.forEach((zq, q) => {
        const E = sol.fieldsAt(sol.tops[j - 1] + zq * d, x, y, ['E'], 'both', ph).E;
        for (const [m, c] of Object.entries(cov)) {
          const im = st.epsmap[m][1];
          for (let p = 0; p < 2; p++) { let s = 0; for (let k = 0; k < x.length; k++) s += c[idx[k]] * im * E2of(E, p, k); dens[m][p] += ws[q] * s / x.length; }
        }
      });
      const tot = [0, 1].map(p => Object.values(dens).reduce((a, v) => a + v[p], 0)), big = biggest(cov);
      split = {};
      for (const m of Object.keys(cov)) split[m] = [0, 1].map(p => (tot[p] > 0 ? dens[m][p] / tot[p] : m === big ? 1 : 0) * Aj[p]);
    }
    perLayer.push(split);
    for (const [m, a] of Object.entries(split)) totals[m] = [0, 1].map(p => (totals[m]?.[p] || 0) + a[p]);
  }
  const sc = st.rasters[st.substrate].cov;
  return { layers: perLayer, materials: totals, substrate: { mat: biggest(sc) || 'air', T: en.T } };
}

function repeatLength(a1, a2, d) {
  let best = null;
  for (let m = -8; m <= 8; m++) for (let n = -8; n <= 8; n++) {
    const v = [m * a1[0] + n * a2[0], m * a1[1] + n * a2[1]], L = Math.hypot(...v);
    if (L > 1e-9 && Math.abs(v[0] * d[1] - v[1] * d[0]) < 1e-6 * L && (best === null || L < best)) best = L;
  }
  return best || 2 * Math.max(Math.hypot(...a1), Math.hypot(...a2));
}

export function cutGeometry(st, spec) {
  const { a1, a2 } = st, dr = spec.dir ?? 'a1', L1 = Math.hypot(...a1);
  let d;
  if (dr === 'a1') d = [a1[0] / L1, a1[1] / L1];
  else if (dr === 'perp') d = [-a1[1] / L1, a1[0] / L1];
  else if (dr === 'x') d = [1, 0];
  else if (dr === 'y') d = [0, 1];
  else { const t = +dr * RAD; d = [Math.cos(t), Math.sin(t)]; }
  const L = repeatLength(a1, a2, d), n = [-d[1], d[0]], off = +(spec.offset || 0);
  const c = [0.5 * (a1[0] + a2[0]) + off * n[0], 0.5 * (a1[1] + a2[1]) + off * n[1]];
  return { d, n, c, L, s0: +(spec.s0 ?? -L), s1: +(spec.s1 ?? L) };
}

// Index (into mats, 0 = empty) of the dominant material at each point.
export function materialIndex(sol, z, x, y, mats) {
  const [j] = sol.locate(z), idx = new Uint8Array(x.length);
  if (j === 0) return idx;
  const st = sol.stack, R = st.rasters[j < sol.seq.length - 1 ? st.layers[j - 1].key : st.substrate];
  const best = new Float64Array(x.length);
  const pix = Array.from(x, (xx, p) => { const [iu, iv] = sol.pixel(xx, y[p], R.nu, R.nv); return iu * R.nv + iv; });
  for (const [m, c] of Object.entries(R.cov)) {
    if (!mats.includes(m)) mats.push(m);
    const id = mats.indexOf(m) + 1;
    for (let p = 0; p < x.length; p++) { const v = c[pix[p]]; if (v > Math.max(best[p], 0.5)) idx[p] = id; best[p] = Math.max(best[p], v); }
  }
  return idx;
}

// Re of a x conj(b) components for the Poynting vector (E, H as [pol][comp] {re, im}).
function poynting(E, H, p, k) {
  const r = (A, B) => A.re[k] * B.re[k] + A.im[k] * B.im[k];
  const [ex, ey, ez] = E[p], [hx, hy, hz] = H[p];
  return [r(ey, hz) - r(ez, hy), r(ez, hx) - r(ex, hz), r(ex, hy) - r(ey, hx)];
}

export function crossSection(sol, spec, air) {
  const part = spec.part || 'both', { d, c, L, s0, s1 } = cutGeometry(sol.stack, spec);
  const nx = +(spec.nx || 160), nz = +(spec.nz || 400);
  const z = 'z0' in spec ? linspace(+spec.z0, +spec.z1, nz) : depthGrid(sol, nz, air), s = linspace(s0, s1, nx);
  const x = Array.from(s, v => c[0] + v * d[0]), y = Array.from(s, v => c[1] + v * d[1]);
  const mk = () => [0, 1].map(() => new Float32Array(nz * nx));
  const E2 = mk(), Su = mk(), Sz = mk(), Ab = mk(), Ec = [0, 1].map(() => [0, 1, 2].map(() => [new Float32Array(nz * nx), new Float32Array(nz * nx)]));
  const mat = new Float32Array(nz * nx), mats = [], inc = sol.incidentFlux(), ph = sol.phases(x, y);
  z.forEach((zz, iz) => {
    const F = sol.fieldsAt(zz, x, y, ['E', 'H'], part, ph), im = zz >= 0 ? sol.epsAt(zz, x, y).im : new Float64Array(nx);
    const mi = materialIndex(sol, zz, x, y, mats);
    for (let k = 0; k < nx; k++) {
      const o = iz * nx + k;
      mat[o] = mi[k];
      for (let p = 0; p < 2; p++) {
        const e2 = E2of(F.E, p, k), S = poynting(F.E, F.H, p, k);
        E2[p][o] = e2; Su[p][o] = (S[0] * d[0] + S[1] * d[1]) / inc[p]; Sz[p][o] = S[2] / inc[p]; Ab[p][o] = sol.k0 * im[k] * e2 / inc[p];
        for (let q = 0; q < 3; q++) { Ec[p][q][0][o] = F.E[p][q].re[k]; Ec[p][q][1][o] = F.E[p][q].im[k]; }
      }
    }
  });
  const name = spec.dir ?? 'a1';
  return { axis: typeof name === 'string' ? name : 'angle', angle: Math.atan2(d[1], d[0]) / RAD, dir: d, offset: +(spec.offset || 0), center: c, L,
    s: Array.from(s), z: Array.from(z), part, E2, E: Ec, Su, Sz, Ab, mat, mats };
}

export function defaultDepths(sol) {
  return sol.depth <= 0 ? [0] : [0.02, 0.5, 0.95].map(f => f * sol.depth);
}

export function planGrid(st, ng) {
  const [[, u, L1], [, w, L2]] = cutAxes(st.a1, st.a2), nu = ng, nw = Math.max(8, Math.round(ng * L2 / L1));
  const c = [0.5 * (st.a1[0] + st.a2[0]), 0.5 * (st.a1[1] + st.a2[1])], x = [], y = [];
  for (let r = 0; r < nw; r++) {
    const t = -L2 + 2 * L2 * (nw - 1 - r) / nw + L2 / nw;          // row 0 at the top
    for (let q = 0; q < nu; q++) { const s = -L1 + 2 * L1 * q / nu + L1 / nu; x.push(c[0] + s * u[0] + t * w[0]); y.push(c[1] + s * u[1] + t * w[1]); }
  }
  return [x, y, { nu, nw, Lu: L1, Lw: L2 }];
}

export function planViews(sol, depths, ng) {
  const [x, y, dims] = planGrid(sol.stack, ng), ph = sol.phases(x, y);
  const maps = depths.map(zz => {
    const E = sol.fieldsAt(+zz, x, y, ['E'], 'both', ph).E, mats = [];
    const E2 = [0, 1].map(p => Float32Array.from(x, (_, k) => E2of(E, p, k)));
    return { z: +zz, E2, mat: f32(materialIndex(sol, +zz, x, y, mats)), mats };
  });
  return { ...dims, maps };
}

// field (ex, ey, ez) of mode column k of layer modes M at points with phases ph: 3 complex arrays
function modeField(sol, M, k, ph) {
  const N = sol.N, n2 = 2 * N, P = ph.n;
  const col = (A, off) => { const r = new Float64Array(N), i = new Float64Array(N); for (let t = 0; t < N; t++) { r[t] = A.re[(off + t) * n2 + k]; i[t] = A.im[(off + t) * n2 + k]; } return { re: r, im: i }; };
  const ex = col(M.W, 0), ey = col(M.W, N), hx = col(M.V, 0), hy = col(M.V, N);
  const t = { re: new Float64Array(N), im: new Float64Array(N) };
  for (let i = 0; i < N; i++) { t.re[i] = sol.Kx[i] * hy.re[i] - sol.Ky[i] * hx.re[i]; t.im[i] = sol.Kx[i] * hy.im[i] - sol.Ky[i] * hx.im[i]; }
  const ez = { re: new Float64Array(N), im: new Float64Array(N) };
  for (let i = 0; i < N; i++) { let ar = 0, ai = 0; for (let j = 0; j < N; j++) { const zr = M.Ezi.re[i * N + j], zi = M.Ezi.im[i * N + j]; ar += zr * t.re[j] - zi * t.im[j]; ai += zr * t.im[j] + zi * t.re[j]; } ez.re[i] = -ar; ez.im[i] = -ai; }
  return [ex, ey, ez].map(a => {
    const re = new Float64Array(P), im = new Float64Array(P);
    for (let p = 0; p < P; p++) { let sr = 0, si = 0; for (let i = 0; i < N; i++) { const pr = ph.re[p * N + i], pi = ph.im[p * N + i]; sr += pr * a.re[i] - pi * a.im[i]; si += pr * a.im[i] + pi * a.re[i]; } re[p] = sr; im[p] = si; }
    return { re, im };
  });
}

export function modeTable(sol, top = 10, nprof = 3, ng = 56) {
  const st = sol.stack, N = sol.N, n2 = 2 * N, k0 = sol.k0, inc = sol.incidentFlux(), seen = new Set();
  const [x, y, dims] = planGrid(st, ng), ph = sol.phases(x, y), out = [];
  for (let j = 1; j < sol.seq.length - 1; j++) {
    const key = st.layers[j - 1].key, M = sol.seq[j][0];
    if (seen.has(key)) continue;
    seen.add(key);
    const { W, V } = M, cp = sol.cp[j];
    const P = [], Ps = [];
    for (let k = 0; k < n2; k++) {
      let f = 0;
      for (let i = 0; i < N; i++) {
        const a = i * n2 + k, b = (N + i) * n2 + k;
        f += W.re[a] * V.re[b] + W.im[a] * V.im[b] - (W.re[b] * V.re[a] + W.im[b] * V.im[a]);
      }
      const row = [0, 1].map(p => (cp.re[k * 2 + p] ** 2 + cp.im[k * 2 + p] ** 2) * f / inc[p]);
      P.push(row); Ps.push(row[0] + row[1]);
    }
    const order = [...Ps.keys()].sort((a, b) => Ps[b] - Ps[a]), pmax = Math.max(...Ps, 1e-30);
    const carry = order.filter(k => Ps[k] > 1e-4 * pmax).slice(0, top);
    const rest = [...Ps.keys()].sort((a, b) => M.qi[a] - M.qi[b]).filter(k => !carry.includes(k)).slice(0, Math.max(0, top - carry.length));
    const rows = carry.concat(rest).map((k, r) => {
      const im = M.qi[k];
      const row = { k, neff: M.qr[k], kappa: im, L: im > 1e-12 ? 1 / (2 * k0 * im) : null, P: P[k], carry: carry.includes(k) };
      if (r < nprof) {
        const F = modeField(sol, M, k, ph), E2 = new Float32Array(x.length);
        let mx = 1e-30;
        for (let p = 0; p < x.length; p++) { E2[p] = F.reduce((a, c) => a + c.re[p] ** 2 + c.im[p] ** 2, 0); mx = Math.max(mx, E2[p]); }
        for (let p = 0; p < x.length; p++) E2[p] /= mx;
        row.profile = E2;
      }
      return row;
    });
    const mats = [];
    const mat = f32(materialIndex(sol, sol.tops[j - 1] + 0.5 * sol.seq[j][1], x, y, mats));
    out.push({ key, layer: j - 1, z0: sol.tops[j - 1], d: sol.seq[j][1], uniform: !!M.uniform, modes: rows, ...dims, mat, mats });
  }
  return out;
}

export function modeDetail(sol, layer, k, nx = 160, ng = 72) {
  const st = sol.stack, j = layer + 1, [M, d] = sol.seq[j];
  const { d: dv, c, s0, s1 } = cutGeometry(st, { dir: 'a1' }), s = linspace(s0, s1, nx);
  const xl = Array.from(s, v => c[0] + v * dv[0]), yl = Array.from(s, v => c[1] + v * dv[1]);
  const [xp, yp, dims] = planGrid(st, ng), zm = sol.tops[j - 1] + 0.5 * d;
  const fl = modeField(sol, M, k, sol.phases(xl, yl)), fp = modeField(sol, M, k, sol.phases(xp, yp));
  const amax = F => { let m = 0; for (let p = 0; p < F[0].re.length; p++) m = Math.max(m, Math.sqrt(F.reduce((a, q) => a + q.re[p] ** 2 + q.im[p] ** 2, 0))); return m; };
  const sc = 1 / Math.max(amax(fp), amax(fl), 1e-30);
  const pack = F => F.map(q => [Float32Array.from(q.re, v => v * sc), Float32Array.from(q.im, v => v * sc)]);
  const mats = [], mats2 = [];
  return { layer, k, q: [M.qr[k], M.qi[k]], k0: sol.k0, d, z0: sol.tops[j - 1],
    line: { s: Array.from(s), E: pack(fl), mat: f32(materialIndex(sol, zm, xl, yl, mats)), mats },
    plan: { ...dims, E: pack(fp), mat: f32(materialIndex(sol, zm, xp, yp, mats2)), mats: mats2 } };
}

export function detail(sol, req) {
  const out = {}, air = 0.25 * sol.lam;
  if (req.cuts) out.cuts = req.cuts.map(c => crossSection(sol, c, air));
  if (req.plan) out.plan = planViews(sol, req.plan.depths.map(Number), +(req.plan.ng || 110));
  if (req.mode) out.mode = modeDetail(sol, +req.mode.layer, +req.mode.k);
  return out;
}

// R, T, absorption per layer for both polarizations (spectrum / convergence); fast: S-matrix path when the stack
// has enough repeated layers (R, T, R0 only).
export function quick(st, lam, theta, phi, nharm, factor, fast = false) {
  const [kx, ky] = incidence(lam, theta, phi, st.ambient), mn = harmonics(st.a1, st.a2, +nharm, st.oneD);
  if (fast && doublingGain(st) >= 24) {
    const f = fastRT(st, lam, kx, ky, mn, factor);
    return { lam, nharm: mn.length, R: f.R, T: f.T, R0: f.R0, fast: true };
  }
  const sol = solve(st, lam, kx, ky, mn, factor), en = sol.energy(), As = sumCols(en.A);
  return { lam, nharm: mn.length, R: en.R, T: en.T, A: [0, 1].map(p => en.A.map(a => a[p])), R0: sol.reflected().P[sol.i0],
    balance: [0, 1].map(p => en.R[p] + en.T[p] + As[p] - 1), spurious: spurious(st, en) };
}
