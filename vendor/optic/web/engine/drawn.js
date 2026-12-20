// The drawn defect as voxel groups for the light indices (port of defect.build_drawn with the local field, plus
// voxel_weights, field_gram, defect_strength), and the light path view of one direction (lightpath.py).
import { bytes, eps as matEps } from './model.js';
import { harmonics, solve } from './rcwa.js';
import { absorptionByMaterial, cutGeometry, depthGrid, linspace, materialIndex } from './analysis.js';
import { Stack } from './rcwa.js';

const cdiv = (a, b) => { const d = b[0] * b[0] + b[1] * b[1]; return [(a[0] * b[0] + a[1] * b[1]) / d, (a[1] * b[0] - a[0] * b[1]) / d]; };
const cmul = (a, b) => [a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]];

// coverage of a slice: { mat: Float64Array [i * nj + j] } (bytes row-major over (j, i))
function sliceCov(c, ni, nj) {
  const out = {};
  for (const [m, b64] of Object.entries(c)) {
    const b = bytes(b64), a = new Float64Array(ni * nj);
    for (let j = 0; j < nj; j++) for (let i = 0; i < ni; i++) a[i * nj + j] = b[j * ni + i] / 255;
    out[m] = a;
  }
  return out;
}

export function drawnRuns(D, tol = 0.02) {
  const runs = [], same = (A, B) => Object.keys(B).every(m => { const a = A[m], b = B[m]; for (let k = 0; k < b.length; k++) if (Math.abs(a[k] - b[k]) >= tol) return false; return true; });
  const keys = o => Object.keys(o).sort().join('|');
  for (const sl of D.slices) {
    const ni = +sl.ni, nj = +sl.nj;
    const r = { z0: +sl.z0, z1: +sl.z1, i0: +sl.i0, j0: +sl.j0, ni, nj, ref: sliceCov(sl.ref, ni, nj), def: sliceCov(sl.def, ni, nj) };
    const p = runs[runs.length - 1];
    if (p && Math.abs(p.z1 - r.z0) < 1e-6 && p.i0 === r.i0 && p.j0 === r.j0 && p.ni === r.ni && p.nj === r.nj
        && keys(p.ref) === keys(r.ref) && keys(p.def) === keys(r.def) && same(p.ref, r.ref) && same(p.def, r.def)) { p.z1 = r.z1; continue; }
    runs.push(r);
  }
  return runs;
}

export function spheroidN(height, radius) {
  const c = 0.5 * Math.max(height, 1e-6), a = Math.max(radius, 1e-6);
  if (!(isFinite(c) && isFinite(a))) return [1 / 3, 1 / 3];
  const r = a / c;
  let Nz;
  if (Math.abs(r - 1) < 1e-6) Nz = 1 / 3;
  else if (r < 1e-3) Nz = r * r * (Math.log(2 / r) - 1);
  else if (r > 1e3) Nz = 1 - Math.PI / (2 * r);
  else if (r < 1) { const e = Math.sqrt(1 - r * r); Nz = (1 - e * e) / e ** 2 * (Math.atanh(e) / e - 1); }
  else { const e = Math.sqrt(1 - 1 / (r * r)); Nz = (1 + e * e) / e ** 3 * (e - Math.atan(e)); }
  Nz = Math.min(1, Math.max(0, Nz));
  return [(1 - Nz) / 2, Nz];
}

// Voxel groups { x, y, zs, wz, T: [[T0, T1, T2] complex diagonal per point] }, center, z range.
export function buildDrawn(st, model, lam, vmax = 40000) {
  const D = model.defect;
  if (!D || !D.slices?.length) throw new Error('구조에 그린 결함이 없습니다 — 1단계(구조)에서 공정 사이 "+ 결함"으로 결함을 넣으세요.');
  const mm = model.matmap || {}, runs = drawnRuns(D);
  const mats = [...new Set(runs.flatMap(r => Object.keys(r.ref).concat(Object.keys(r.def))))].sort();
  const epsv = mats.map(m => st.epsmap[m] || matEps(mm[m] || m, lam, model.custom)).concat([[1, 0]]), nm = epsv.length;
  const h = +D.h, x0 = +D.x0, y0 = +D.y0;
  const nkMax = Math.max(...epsv.map(e => Math.sqrt(Math.hypot(e[0], e[1]))));
  const dzmax = Math.min(30, Math.max(3, lam / (6 * nkMax))), gq = 0.5 / Math.sqrt(3);
  const Uof = (cov, n) => {
    const U = Array.from({ length: nm }, () => new Float64Array(n));
    for (const [m, a] of Object.entries(cov)) U[mats.indexOf(m)].set(a);
    for (let k = 0; k < n; k++) {
      let tot = 0; for (let q = 0; q < nm - 1; q++) tot += U[q][k];
      const sc = tot > 1 ? 1 / Math.max(tot, 1e-12) : 1;
      for (let q = 0; q < nm - 1; q++) U[q][k] *= sc;
      U[nm - 1][k] = Math.min(1, Math.max(0, 1 - tot * sc));
    }
    return U;
  };
  const dot = (U, k) => { let r = 0, i = 0; for (let q = 0; q < nm; q++) { r += epsv[q][0] * U[q][k]; i += epsv[q][1] * U[q][k]; } return [r, i]; };
  const rows = [];
  for (const r of runs) {
    const n = r.ni * r.nj, Ur = Uof(r.ref, n), Ud = Uof(r.def, n);
    const dc = Ud.map((u, q) => u.map((v, k) => v - Ur[q][k])), sel = [];
    for (let k = 0; k < n; k++) { let s = 0; for (let q = 0; q < nm; q++) s += Math.abs(dc[q][k]); if (s > 0.03) sel.push(k); }
    if (!sel.length) continue;
    rows.push(Object.assign(r, { Ur, dc, sel }));
  }
  if (!rows.length) throw new Error('결함 구조와 참조 구조가 같습니다 (결함이 아무것도 바꾸지 않음).');
  const zlo = Math.min(...rows.map(r => r.z0)), zhi = Math.max(...rows.map(r => r.z1));
  let deAll = 0;
  for (const r of rows) for (const k of r.sel) deAll = Math.max(deAll, Math.hypot(...dot(r.dc, k)));
  if (deAll < 1e-6) throw new Error('결함이 바꾼 재료들의 광학 상수(n, k)가 같아 광학적으로 달라진 것이 없습니다. 결함 재료를 바꾸거나 2단계에서 그 재료의 n, k 데이터를 다르게 지정하세요.');
  const area = Math.max(...rows.map(r => r.sel.length)) * h * h, N = spheroidN(zhi - zlo, Math.sqrt(area / Math.PI));
  const nfine = rows.reduce((a, r) => a + r.sel.length * 2 * Math.max(1, Math.ceil((r.z1 - r.z0) / dzmax)), 0);
  const b = Math.max(1, Math.ceil(Math.sqrt(nfine / vmax))), groups = [];
  for (const r of rows) {
    let X = [], Y = [], T = [];
    for (const k of r.sel) {
      const de = dot(r.dc, k), eo = dot(r.Ur, k), ii = Math.floor(k / r.nj), jj = k % r.nj;
      T.push([N[0], N[0], N[1]].map(Ni => cmul(cdiv(de, [1 + cmul([Ni, 0], cdiv(de, eo))[0], cmul([Ni, 0], cdiv(de, eo))[1]]), [h * h, 0])));
      X.push(x0 + (r.i0 + ii + 0.5) * h); Y.push(y0 + (r.j0 + jj + 0.5) * h);
    }
    if (b > 1) {
      const bins = new Map();
      r.sel.forEach((k, p) => {
        const ii = Math.floor(k / r.nj), jj = k % r.nj, key = Math.floor(ii / b) * (Math.floor(r.ni / b) + 2) + Math.floor(jj / b);
        let g = bins.get(key);
        if (!g) bins.set(key, g = { x: 0, y: 0, n: 0, T: [[0, 0], [0, 0], [0, 0]] });
        g.x += X[p]; g.y += Y[p]; g.n++;
        for (let a = 0; a < 3; a++) { g.T[a][0] += T[p][a][0]; g.T[a][1] += T[p][a][1]; }
      });
      const gs = [...bins.entries()].sort((p, q) => p[0] - q[0]).map(e => e[1]);
      X = gs.map(g => g.x / g.n); Y = gs.map(g => g.y / g.n); T = gs.map(g => g.T);
    }
    const d = r.z1 - r.z0, nsub = Math.max(1, Math.ceil(d / dzmax)), zs = [];
    for (let i = 0; i < nsub; i++) for (const s of [-gq, gq]) zs.push(r.z0 + (i + 0.5 + s) * d / nsub);
    groups.push({ x: X, y: Y, zs, wz: zs.map(() => d / nsub / 2), T });
  }
  let ws = 0, cx = 0, cy = 0;
  for (const g of groups) {
    const wzs = g.wz.reduce((a, v) => a + v, 0);
    g.T.forEach((t, p) => { const w = Math.hypot(t[0][0] + t[1][0] + t[2][0], t[0][1] + t[1][1] + t[2][1]) * wzs; ws += w; cx += w * g.x[p]; cy += w * g.y[p]; });
  }
  let c = ws > 1e-30 && isFinite(ws) ? [cx / ws, cy / ws] : null;
  if (!c || !c.every(isFinite)) {
    const xs = groups.flatMap(g => g.x), ys = groups.flatMap(g => g.y);
    c = [0.5 * (Math.min(...xs) + Math.max(...xs)), 0.5 * (Math.min(...ys) + Math.max(...ys))];
  }
  return { groups, center: c, zRange: [zlo, zhi] };
}

const trAbs = t => Math.hypot(t[0][0] + t[1][0] + t[2][0], t[0][1] + t[1][1] + t[2][1]);

export function voxelWeights(vox) {
  const ws = vox.groups.map(g => g.wz.map(wz => g.T.map(t => trAbs(t) * wz)));
  const tot = ws.reduce((a, w) => a + w.reduce((b, r) => b + r.reduce((c, v) => c + v, 0), 0), 0) || 1;
  return ws.map(w => w.map(r => r.map(v => v / tot)));
}

export function defectStrength(vox, lam) {
  const k0 = 2 * Math.PI / lam;
  let V = 0;
  for (const g of vox.groups) for (const wz of g.wz) for (const t of g.T) V += trAbs(t) / 3 * wz;
  return (k0 * k0 / (4 * Math.PI) * V) ** 2;
}

// Defect-weighted <E_a* E_b> of the solve's two columns (s, p): 2 x 2 complex [[re, im]].
export function fieldGram(sol, vox, ws = voxelWeights(vox)) {
  const G = [[[0, 0], [0, 0]], [[0, 0], [0, 0]]];
  vox.groups.forEach((g, gi) => {
    const ph = sol.phases(g.x, g.y);
    g.zs.forEach((z, iz) => {
      const E = sol.fieldsAt(z, g.x, g.y, ['E'], 'both', ph).E, w = ws[gi][iz];
      for (let p = 0; p < g.x.length; p++) {
        const wp = w[p];
        if (!wp) continue;
        for (let k = 0; k < 2; k++) for (let l = 0; l < 2; l++) for (let a = 0; a < 3; a++) {
          const er = E[k][a].re[p], ei = E[k][a].im[p], fr = E[l][a].re[p], fi = E[l][a].im[p];
          G[k][l][0] += wp * (er * fr + ei * fi); G[k][l][1] += wp * (er * fi - ei * fr);
        }
      }
    });
  });
  return G;
}

// |E|^2 of the combination c (complex [s, p]) from the Gram matrix: c^H G c
const quad = (G, c) => { let s = 0; for (let k = 0; k < 2; k++) for (let l = 0; l < 2; l++) { const a = [c[k][0], -c[k][1]], t = cmul(cmul(a, G[k][l]), c[l]); s += t[0]; } return s; };

/* ---------------- light path ---------------- */
export function polVectors(kx, ky, k0, ea = 1) {
  const kp = Math.hypot(kx, ky), phi = kp > 1e-12 ? Math.atan2(ky, kx) : 0, st = kp / (k0 * Math.sqrt(ea)), ct = Math.sqrt(Math.max(0, 1 - st * st));
  return [[-Math.sin(phi), Math.cos(phi), 0], [ct * Math.cos(phi), ct * Math.sin(phi), -st]];
}

// Coherent states of an illumination: [direction index, coefficients over (s, p) as complex pairs, weight].
export function modeStates(mode, dirs, k0, ea) {
  const out = [], wsum = mode.ill.reduce((a, [, w]) => a + w, 0) || 1;
  for (const [g, w0] of mode.ill) {
    const w = w0 / wsum, [kx, ky] = dirs[g], pol = mode.pol;
    if (pol === 'x' || pol === 'y') {
      const ps = polVectors(kx, ky, k0, ea), t = pol === 'x' ? [1, 0] : [0, 1];
      // least squares of [[s_x, p_x], [s_y, p_y]] c = t
      const A = [[ps[0][0], ps[1][0]], [ps[0][1], ps[1][1]]];
      const ata = [[A[0][0] ** 2 + A[1][0] ** 2, A[0][0] * A[0][1] + A[1][0] * A[1][1]], [0, A[0][1] ** 2 + A[1][1] ** 2]]; ata[1][0] = ata[0][1];
      const atb = [A[0][0] * t[0] + A[1][0] * t[1], A[0][1] * t[0] + A[1][1] * t[1]], det = ata[0][0] * ata[1][1] - ata[0][1] ** 2;
      let c = Math.abs(det) > 1e-14 ? [(ata[1][1] * atb[0] - ata[0][1] * atb[1]) / det, (ata[0][0] * atb[1] - ata[0][1] * atb[0]) / det] : [t[0], t[1]];
      const nrm = Math.hypot(...c) || 1; c = c.map(v => v / nrm);
      out.push([g, [[c[0], 0], [c[1], 0]], w]);
    } else if (pol === 's') out.push([g, [[1, 0], [0, 0]], w]);
    else if (pol === 'p') out.push([g, [[0, 0], [1, 0]], w]);
    else { out.push([g, [[1, 0], [0, 0]], w / 2]); out.push([g, [[0, 0], [1, 0]], w / 2]); }
  }
  return out;
}

// field component a of a state: sum over pols c_p E[p][a] at point k -> [re, im]
const comb = (F, c, a, k) => { let r = 0, i = 0; for (let p = 0; p < 2; p++) { const er = F[p][a].re[k], ei = F[p][a].im[k]; r += c[p][0] * er - c[p][1] * ei; i += c[p][0] * ei + c[p][1] * er; } return [r, i]; };

export function footprint(vox, nmax = 150) {
  const seen = new Map();
  for (const g of vox.groups) g.x.forEach((x, p) => { const k = [Math.round(x * 1000) / 1000, Math.round(g.y[p] * 1000) / 1000]; seen.set(k.join(','), k); });
  let pts = [...seen.values()].sort((a, b) => a[0] - b[0] || a[1] - b[1]);
  const step = Math.max(1, Math.floor(pts.length / nmax));
  pts = pts.filter((_, i) => i % step === 0);
  const zs = vox.groups.flatMap(g => g.zs);
  return [pts, [Math.min(...zs), Math.max(...zs)]];
}

export function noSubstrateR(st, lam, kx, ky, nharm, factor, modes = null) {
  if (!st.layers.length) return [0, 0];
  const cov = st.rasters[st.layers[st.layers.length - 1].key].cov;
  let er = 0, ei = 0, ws = 0;
  for (const [m, c] of Object.entries(cov)) { const w = c.reduce((a, v) => a + v, 0) / c.length; er += w * st.epsmap[m][0]; ei += w * st.epsmap[m][1]; ws += w; }
  ws ||= 1;
  const rast = { ...st.rasters, __nosub: { nu: 4, nv: 4, cov: { __match: new Float64Array(16).fill(1) } } };
  const s2 = new Stack(st.a1, st.a2, st.layers, '__nosub', rast, { ...st.epsmap, __match: [er / ws, ei / ws] }, st.oneD, st.ambient);
  return solve(s2, lam, kx, ky, harmonics(st.a1, st.a2, +nharm, st.oneD), factor, modes && { ...modes }).energy().R;
}

// One direction of the light path view, intensities summed over the states. modes: layer modes made elsewhere.
export function directionMaps(st, vox, lam, kx, ky, nharm, factor, states, spec, air = 150, budget = false, modes = null) {
  const sol = solve(st, lam, kx, ky, harmonics(st.a1, st.a2, +nharm, st.oneD), factor, modes && { ...modes });
  const g = cutGeometry(st, spec), { d, L, s0, s1 } = g;
  let c = g.c;
  if (vox) { const off = +(spec.offset || 0); c = [vox.center[0] + off * g.n[0], vox.center[1] + off * g.n[1]]; }
  const nx = +(spec.nx || 160), nz = +(spec.nz || 300), z = 'z0' in spec ? linspace(+spec.z0, +spec.z1, nz) : depthGrid(sol, nz, air), s = linspace(s0, s1, nx);
  const x = Array.from(s, v => c[0] + v * d[0]), y = Array.from(s, v => c[1] + v * d[1]);
  const inc = sol.incidentFlux(), ph = sol.phases(x, y);
  const maps = Object.fromEntries(['E2', 'E2d', 'E2u', 'Su', 'Sz', 'Ab'].map(k => [k, new Float32Array(nz * nx)]));
  const mats = [], mat = new Uint8Array(nz * nx);
  const nIn = states.map(([cf]) => (cf[0][0] ** 2 + cf[0][1] ** 2) * inc[0] + (cf[1][0] ** 2 + cf[1][1] ** 2) * inc[1] || 1);
  z.forEach((zz, iz) => {
    const Fb = sol.fieldsAt(zz, x, y, ['E', 'H'], 'both', ph), Ed = sol.fieldsAt(zz, x, y, ['E'], 'down', ph).E, Eu = sol.fieldsAt(zz, x, y, ['E'], 'up', ph).E;
    const im = zz >= 0 ? sol.epsAt(zz, x, y).im : new Float64Array(nx);
    states.forEach(([cf, w], si) => {
      for (let k = 0; k < nx; k++) {
        const E = [0, 1, 2].map(a => comb(Fb.E, cf, a, k)), H = [0, 1, 2].map(a => comb(Fb.H, cf, a, k));
        const e2 = E.reduce((a, v) => a + v[0] ** 2 + v[1] ** 2, 0), o = iz * nx + k;
        const r = (A, B) => A[0] * B[0] + A[1] * B[1];
        const Sx = r(E[1], H[2]) - r(E[2], H[1]), Sy = r(E[2], H[0]) - r(E[0], H[2]), Sz = r(E[0], H[1]) - r(E[1], H[0]);
        maps.E2[o] += w * e2;
        maps.E2d[o] += w * [0, 1, 2].reduce((a, q) => { const v = comb(Ed, cf, q, k); return a + v[0] ** 2 + v[1] ** 2; }, 0);
        maps.E2u[o] += w * [0, 1, 2].reduce((a, q) => { const v = comb(Eu, cf, q, k); return a + v[0] ** 2 + v[1] ** 2; }, 0);
        maps.Su[o] += w * (Sx * d[0] + Sy * d[1]) / nIn[si];
        maps.Sz[o] += w * Sz / nIn[si];
        maps.Ab[o] += w * sol.k0 * im[k] * e2 / nIn[si];
      }
    });
    mat.set(materialIndex(sol, zz, x, y, mats), iz * nx);
  });
  const res = { s, z, d, n: g.n, c, L, maps, mat, mats };
  let pts, zr = null;
  if (vox) [pts, zr] = footprint(vox); else pts = [[c[0], c[1]]];
  const px = pts.map(p => p[0]), py = pts.map(p => p[1]), pph = sol.phases(px, py);
  const prof = { all: new Array(nz).fill(0), down: new Array(nz).fill(0), up: new Array(nz).fill(0) };
  z.forEach((zz, iz) => {
    for (const [part, key] of [['both', 'all'], ['down', 'down'], ['up', 'up']]) {
      const E = sol.fieldsAt(zz, px, py, ['E'], part, pph).E;
      let v = 0;
      for (const [cf, w] of states) { let m = 0; for (let k = 0; k < px.length; k++) for (let a = 0; a < 3; a++) { const e = comb(E, cf, a, k); m += e[0] ** 2 + e[1] ** 2; } v += w * m / px.length; }
      prof[key][iz] = v;
    }
  });
  res.profile = prof;
  res.zrange = zr;
  if (vox) { const G = fieldGram(sol, vox); res.reach = states.reduce((a, [cf, w]) => a + w * quad(G, cf), 0); }
  if (budget) {
    const en = sol.energy(), ab = absorptionByMaterial(sol, en), pw = [0, 0];
    for (const [cf, w] of states) for (let p = 0; p < 2; p++) pw[p] += w * (cf[p][0] ** 2 + cf[p][1] ** 2);
    const dotp = a => a[0] * pw[0] + a[1] * pw[1];
    res.budget = { R: dotp(en.R), T: dotp(en.T), materials: Object.fromEntries(Object.entries(ab.materials).map(([m, a]) => [m, dotp(a)])),
      substrate: ab.substrate.mat, R_nosub: dotp(noSubstrateR(st, lam, kx, ky, nharm, factor, modes)) };
  }
  return res;
}

// Cells of the cut grid (nz x nx, Float32) where the drawn defect differs from the reference (lightpath.drawn_mask).
export function drawnMask(D, d, c, s, z, tol = 0.03) {
  const nz = z.length, nx = s.length, mask = new Float32Array(nz * nx), h = +D.h, x0 = +D.x0, y0 = +D.y0;
  const gi = Array.from(s, v => Math.floor((c[0] + v * d[0] - x0) / h)), gj = Array.from(s, v => Math.floor((c[1] + v * d[1] - y0) / h));
  for (const r of drawnRuns(D)) {
    const rows = [];
    z.forEach((zz, i) => { if (zz >= r.z0 && zz < r.z1) rows.push(i); });
    if (!rows.length) continue;
    const mats = [...new Set(Object.keys(r.ref).concat(Object.keys(r.def)))], n = r.ni * r.nj, diff = new Float64Array(n);
    for (let k = 0; k < n; k++) {
      let tr = 0, td = 0, s2 = 0;
      for (const m of mats) { const a = r.ref[m]?.[k] || 0, b = r.def[m]?.[k] || 0; tr += a; td += b; s2 += Math.abs(b - a); }
      diff[k] = s2 + Math.abs(Math.min(1, Math.max(0, 1 - td)) - Math.min(1, Math.max(0, 1 - tr)));
    }
    for (let q = 0; q < nx; q++) {
      const ii = gi[q] - r.i0, jj = gj[q] - r.j0;
      if (ii >= 0 && ii < r.ni && jj >= 0 && jj < r.nj && diff[ii * r.nj + jj] > tol) for (const iz of rows) mask[iz * nx + q] = 1;
    }
  }
  return mask;
}
