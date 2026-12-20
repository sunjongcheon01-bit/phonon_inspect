// Unit cell and layers of an array structure for the 2D RCWA engine.
//
// 1. Lattice: measured inside the drawn area (see the lattice section below), so the area need not be a whole
//    number of periods: features cut by its border are ignored and the cell is taken from the middle.
// 2. Layers: z is cut at every height where a solid starts or ends, and intervals whose cross-section changes
//    (taper, bowing, rounding) are halved until the change per layer is below a threshold; nearly identical
//    neighbours are merged. Every layer is a coverage raster per material in fractional cell coordinates
//    (pixel (i, j) = O + (i + .5)/nu a1 + (j + .5)/nv a2), identical rasters share one key.
import { mf } from '../geom/studio.js';
import { hashOf, tick } from '../core/util.js';
import { fft2 } from '../core/fft.js';

const polysOf = cs => cs.toPolygons().map(pl => pl.map(pt => (Array.isArray(pt) ? pt : [pt.x ?? pt[0], pt.y ?? pt[1]])));

// Polygons of every solid cut at height z: [{ mat, polys }].
export function slicePolys(state, z) {
  const out = [];
  for (const s of state.solids) {
    const b = s.m.boundingBox();
    if (z <= b.min[2] || z >= b.max[2]) continue;
    const cs = s.m.slice(z);
    const polys = polysOf(cs); cs.delete();
    if (polys.length) out.push({ mat: s.mat, polys });
  }
  return out;
}

let cv = null;
function canvas(nx, ny) {
  if (!cv || cv.width !== nx || cv.height !== ny) cv = new OffscreenCanvas(nx, ny);
  return cv.getContext('2d', { willReadFrequently: true });
}

// Coverage {mat: Float32Array(nu*nv)} of the slice polygons on an affine pixel grid: pixel (i, j) covers
// O + [i, i+1)/nu a1 + [j, j+1)/nv a2. The W x D supercell is drawn with periodic copies so any cell is covered.
export function rasterize(sl, O, a1, a2, nu, nv, W, D) {
  const g = canvas(nu, nv);
  const det = a1[0] * a2[1] - a1[1] * a2[0];
  const p = a2[1] / det, q = -a2[0] / det, r = -a1[1] / det, s = a1[0] / det;   // A^-1 = [[p, q], [r, s]]
  const out = {};
  for (const { mat, polys } of sl) {
    g.setTransform(1, 0, 0, 1, 0, 0);
    g.clearRect(0, 0, nu, nv);
    g.fillStyle = '#fff';
    for (let ci = -1; ci <= 2; ci++) for (let cj = -1; cj <= 2; cj++) {
      const ox = O[0] - ci * W, oy = O[1] - cj * D;
      g.setTransform(nu * p, nv * r, nu * q, nv * s, -nu * (p * ox + q * oy), -nv * (r * ox + s * oy));
      g.beginPath();
      for (const pl of polys) { pl.forEach(([x, y], k) => (k ? g.lineTo(x, y) : g.moveTo(x, y))); g.closePath(); }
      g.fill('evenodd');
    }
    const px = g.getImageData(0, 0, nu, nv).data;
    const arr = out[mat] || (out[mat] = new Float32Array(nu * nv));
    for (let k = 0; k < nu * nv; k++) arr[k] = Math.min(1, arr[k] + px[k * 4 + 3] / 255);
  }
  return out;
}

// Dominant material index map (0 = empty) of a coverage set, with the material list.
function idMap(cov, n, mats) {
  const id = new Uint8Array(n), best = new Float32Array(n).fill(0.5);
  for (const [m, a] of Object.entries(cov)) {
    let k = mats.indexOf(m); if (k < 0) { mats.push(m); k = mats.length - 1; }
    for (let i = 0; i < n; i++) if (a[i] > best[i]) { best[i] = a[i]; id[i] = k + 1; }
  }
  return id;
}

/* ---------------- lattice ---------------- */
//
// The repeat (lattice a1, a2) is found from material maps of the drawn area at probe heights:
//   A. If the area itself repeats (W, D whole numbers of periods), the exact lattice is found by testing shifts
//      with wrap-around: the axis periods W/k, D/k, then centered shifts (i px/m, j py/n).
//   B. Otherwise the area need not repeat: the pattern is compared only inside, away from the border, so patterns
//      cut by the border are ignored. Candidate lattice vectors are the peaks of the autocorrelation of the
//      interior maps (works with only a few whole features); each is checked by shifting the maps, refined to a
//      fraction of a pixel over several periods, and the two shortest non-parallel ones span the cell. A pattern that
//      does not change along one direction is 1D.
//   C. If neither finds a repeat, the whole drawn area is one cell.
// The cell is then cut from the middle of the area.

// Probe heights: the middle of every interval between solid start / end heights (at most `max`).
function probeHeights(state, max = 60) {
  const lv = new Set([state.top, state.bottom]);
  for (const s of state.solids) { const b = s.m.boundingBox(); for (const z of [b.min[2], b.max[2]]) if (z > state.bottom && z < state.top) lv.add(+z.toFixed(3)); }
  const L = [...lv].sort((a, b) => b - a), mids = [];
  for (let i = 0; i + 1 < L.length; i++) if (L[i] - L[i + 1] > 0.05) { mids.push((L[i] + L[i + 1]) / 2); mids.push(L[i] - 0.02 * (L[i] - L[i + 1])); }
  if (mids.length <= max) return mids;
  return Array.from({ length: max }, (_, k) => mids[Math.round(k * (mids.length - 1) / (max - 1))]);
}

function lcgSample(mask, n, count) {
  const out = [];
  let seed = 12345;
  for (let t = 0; t < 40 * count && out.length < count; t++) {
    seed = (Math.imul(seed, 1103515245) + 12345) >>> 0;     // 32-bit LCG (a plain product loses the low bits)
    const k = seed % n;
    if (mask[k]) out.push(k);
  }
  return out;
}

// Axis-aligned material maps of the drawn area at the probe heights (patterned ones only). Masks of comparable
// pixels: nb = not next to a material boundary (neighbours with wrap-around), ok = nb and not in the band along
// the border.
function probeMaps(state, W, D) {
  const nx = Math.min(400, Math.max(64, Math.round(W / 0.75))), ny = Math.min(400, Math.max(64, Math.round(D / 0.75)));
  const bx = Math.max(2, Math.round(0.02 * nx)), by = Math.max(2, Math.round(0.02 * ny));
  const mats = [], maps = [];
  for (const z of probeHeights(state)) {
    const cov = rasterize(slicePolys(state, z), [0, 0], [W, 0], [0, D], nx, ny, W, D);
    const id = idMap(cov, nx * ny, mats);
    let uni = true; for (let i = 1; i < id.length; i++) if (id[i] !== id[0]) { uni = false; break; }
    if (uni) continue;
    const nb = new Uint8Array(nx * ny), ok = new Uint8Array(nx * ny);
    let edges = 0;
    for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) {
      const k = j * nx + i, v = id[k];
      let e = false;
      for (const [di, dj] of [[1, 0], [-1, 0], [0, 1], [0, -1], [1, 1], [-1, -1], [1, -1], [-1, 1]]) if (id[((j + dj + ny) % ny) * nx + (i + di + nx) % nx] !== v) { e = true; break; }
      if (e) { edges++; continue; }
      nb[k] = 1;
      if (i >= bx && j >= by && i < nx - bx && j < ny - by) ok[k] = 1;
    }
    // continuous signature (anti-aliased coverage weighted per material) for sub-pixel refinement
    const g = new Float32Array(nx * ny);
    for (const [mat, a] of Object.entries(cov)) { const w = mats.indexOf(mat) + 1; for (let k = 0; k < nx * ny; k++) g[k] += w * a[k]; }
    const band = new Uint8Array(nx * ny);
    for (let j = by; j < ny - by; j++) for (let i = bx; i < nx - bx; i++) band[j * nx + i] = 1;
    maps.push({ z, id, nb, ok, edges, g, all: lcgSample(nb, nx * ny, 20000), inner: lcgSample(ok, nx * ny, 20000), band: lcgSample(band, nx * ny, 20000) });
  }
  maps.sort((a, b) => b.edges - a.edges);              // the most patterned first (fails fastest)
  return { nx, ny, W, D, maps, mats, bx, by };
}

// Mismatch of the maps under the shift (tx, ty) nm: fraction of compared pixel pairs whose material changes, the
// worst map. wrap: compare across the border with wrap-around (area repeats); else only inside pairs.
// A true lattice vector changes none (boundary pixels, where the sub-pixel rounding acts, are excluded); a wrong
// shift of a few pixels changes 0.1-0.3 %. stopAt: return early once a map exceeds it.
// A shift that moves a material's pixels mostly out of the area cannot be checked (a single hole shifted off the
// area compares only the film around it and would look repeating): unverifiable, Infinity.
function mismatch(P, tx, ty, wrap, stopAt = Infinity, maps = P.maps) {
  const { nx, ny, W, D } = P;
  const si = tx / W * nx, sj = ty / D * ny;
  let worst = 0;
  for (const m of maps) {
    const S = wrap ? m.all : m.inner, mask = wrap ? m.nb : m.ok;
    let bad = 0, n = 0;
    const lim = stopAt * S.length + 2, tot = [], cmp = [];
    for (const k of S) {
      const i = k % nx, j = (k - i) / nx, v = m.id[k];
      tot[v] = (tot[v] || 0) + 1;
      let ii = Math.round(i + si), jj = Math.round(j + sj);
      if (wrap) { ii = ((ii % nx) + nx) % nx; jj = ((jj % ny) + ny) % ny; }
      else if (ii < 0 || jj < 0 || ii >= nx || jj >= ny) continue;
      const k2 = jj * nx + ii;
      if (!mask[k2]) continue;
      n++;
      cmp[v] = (cmp[v] || 0) + 1;
      if (m.id[k2] !== v && ++bad > lim) return Infinity;
    }
    if (n < 200) return Infinity;
    for (let v = 0; v < tot.length; v++) if (tot[v] >= 50 && (cmp[v] || 0) < 0.2 * tot[v]) return Infinity;
    worst = Math.max(worst, bad / n);
  }
  return worst;
}
const TOL = 0.0005;
const invariant = (P, tx, ty, wrap = false) => mismatch(P, tx, ty, wrap, TOL) <= TOL;
// the refined (sub-pixel) vector still maps the pattern onto itself: the refinement cannot turn a check that
// passed into a wrong lattice
const holds = (P, v) => mismatch(P, v[0], v[1], false, 2 * TOL) <= 2 * TOL;

const gcd = (a, b) => (b ? gcd(b, a % b) : a);
const len = v => Math.hypot(v[0], v[1]);
const cross = (a, b) => a[0] * b[1] - a[1] * b[0];

// A. Exact lattice of an area that repeats with wrap-around, or null when nothing smaller than the area repeats.
function regionLattice(P) {
  const { W, D } = P;
  const axisPeriod = axis => {
    const L = axis === 'x' ? W : D, n = axis === 'x' ? P.nx : P.ny;
    // A shift within ~2 probe pixels of the true period passes (boundary pixels are not compared), so with many
    // periods in the area L/(k+1) or L/(k+2) would pass before the true L/k. Its error grows with every step:
    // a period also has to hold over 2, 3, ... steps.
    const ok = s => (axis === 'x' ? invariant(P, s, 0, true) : invariant(P, 0, s, true));
    for (let k = Math.min(256, Math.floor(n / 3)); k >= 2; k--) {
      if (!ok(L / k)) continue;
      let all = true;
      for (let m = 2; m <= Math.min(k - 1, 12) && all; m++) all = ok(m * L / k);
      if (all) return L / k;
    }
    return L;
  };
  const smallX = invariant(P, 3 * W / P.nx, 0, true) && invariant(P, W / 7.13, 0, true);
  const smallY = invariant(P, 0, 3 * D / P.ny, true) && invariant(P, 0, D / 7.13, true);
  if (smallY && !smallX) { const p = axisPeriod('x'); return p < W - 1e-9 ? { a1: [p, 0], a2: [0, D], oneD: true } : null; }
  if (smallX && !smallY) { const p = axisPeriod('y'); return p < D - 1e-9 ? { a1: [0, p], a2: [-W, 0], oneD: true } : null; }
  const px = axisPeriod('x'), py = axisPeriod('y');
  const found = [[0, 0]], seen = new Set();
  for (let m = 1; m <= 6; m++) for (let n = 1; n <= 6; n++) for (let i = 0; i < m; i++) for (let j = 0; j < n; j++) {
    if (!i && !j) continue;
    const g1 = gcd(i, m), g2 = gcd(j, n), key = `${i / g1}/${m / g1},${j / g2}/${n / g2}`;
    if (seen.has(key)) continue; seen.add(key);
    if (invariant(P, i / m * px, j / n * py, true)) found.push([i / m, j / n]);
  }
  if (found.length === 1 && px >= W - 1e-9 && py >= D - 1e-9) return null;
  if (found.length === 1) return { a1: [px, 0], a2: [0, py], oneD: false };
  const area = px * py / found.length, cand = [];
  for (const [fx, fy] of found) for (let i = -2; i <= 2; i++) for (let j = -2; j <= 2; j++) { const v = [(fx + i) * px, (fy + j) * py]; if (len(v) > 1e-9) cand.push(v); }
  const v1 = cand.reduce((a, b) => (len(b) < len(a) ? b : a));
  const span = cand.filter(v => Math.abs(Math.abs(cross(v1, v)) - area) < 1e-6 * area);
  if (!span.length) return null;
  const [a1, a2] = reduceBasis(v1, span.reduce((a, b) => (len(b) < len(a) ? b : a)));
  return { a1, a2, oneD: false };
}

// Smallest-mismatch shift near t (nm) within +-r pixels (step s pixels), interior comparison.
function polish(P, t, r, s, maps) {
  const px = P.W / P.nx, py = P.D / P.ny;
  let best = { t, e: mismatch(P, t[0], t[1], false, Infinity, maps) };
  for (let di = -r; di <= r + 1e-9; di += s) for (let dj = -r; dj <= r + 1e-9; dj += s) {
    const q = [t[0] + di * px, t[1] + dj * py], e = mismatch(P, q[0], q[1], false, best.e, maps);
    if (e < best.e) best = { t: q, e };
  }
  return best;
}

// Mean squared difference of the continuous signatures under the shift t (nm), inside pairs only (bilinear).
function ssd(P, t, maps) {
  const { nx, ny, W, D } = P, si = t[0] / W * nx, sj = t[1] / D * ny;
  let sum = 0, n = 0;
  for (const m of maps) {
    const g = m.g;
    for (const k of m.band) {
      const i = k % nx, j = (k - i) / nx, x = i + si, y = j + sj;
      const i0 = Math.floor(x), j0 = Math.floor(y);
      if (i0 < 0 || j0 < 0 || i0 >= nx - 1 || j0 >= ny - 1) continue;
      const fx = x - i0, fy = y - j0, q = j0 * nx + i0;
      const v = (g[q] * (1 - fx) + g[q + 1] * fx) * (1 - fy) + (g[q + nx] * (1 - fx) + g[q + nx + 1] * fx) * fy;
      const d = g[k] - v; sum += d * d; n++;
    }
  }
  return n > 200 ? sum / n : Infinity;
}

// Refine a lattice vector over k periods (k as large as fits in the inner part of the area): the minimum of the
// signature difference near k v, located to a fraction of a pixel by fitting parabolas, divided by k.
function refine(P, v, maps, axes = [0, 1]) {
  const ext = Math.min(Math.abs(v[0]) > 1e-9 ? 0.6 * P.W / Math.abs(v[0]) : Infinity, Math.abs(v[1]) > 1e-9 ? 0.6 * P.D / Math.abs(v[1]) : Infinity);
  const k = Math.max(1, Math.floor(ext));
  const px = [P.W / P.nx, P.D / P.ny];
  let t = [k * v[0], k * v[1]];
  for (const step of [1, 0.5, 0.25]) {
    for (let it = 0; it < 3; it++) {
      let moved = false;
      for (const a of axes) {
        const h = step * px[a], at = d => { const q = t.slice(); q[a] += d; return ssd(P, q, maps); };
        const f0 = at(0), fm = at(-h), fp = at(h);
        let d = 0;
        if (fm < f0 && fm <= fp) d = -h; else if (fp < f0) d = h;
        else { const den = fm - 2 * f0 + fp; if (den > 0) d = Math.max(-h / 2, Math.min(h / 2, 0.5 * h * (fm - fp) / den)); }
        if (Math.abs(d) > 1e-9) { t[a] += d; moved = Math.abs(d) >= h * 0.99 || moved; }
      }
      if (!moved) break;
    }
  }
  return [t[0] / k, t[1] / k];
}

// B. Interior lattice (the area need not repeat): autocorrelation peaks, checked and refined.
function interiorLattice(P) {
  const { W, D, nx, ny } = P;
  const px = W / nx, py = D / ny;
  const top = P.maps.slice(0, 3);
  // 1D: unchanged by small shifts along one axis
  const still = (tx, ty) => invariant(P, tx, ty) && invariant(P, 2.37 * tx, 2.37 * ty);
  const sx = still(3 * px, 0), sy = still(0, 3 * py);
  if (sx !== sy) {
    const along = sy ? 'x' : 'y', m = P.maps[0], n = along === 'x' ? nx : ny, step = along === 'x' ? px : py;
    const at = q => (along === 'x' ? m.id[(ny >> 1) * nx + q] : m.id[q * nx + (nx >> 1)]);
    const runs = [];
    for (let t = 0, s = 0; t <= n; t++) if (t === n || at(t) !== at(s)) { if (s > 0 && t < n) runs.push({ ph: at(s), c: (s + t) / 2 * step, w: t - s }); s = t; }
    const r0 = runs[0];
    const same = r0 ? runs.filter(r => r.ph === r0.ph && Math.abs(r.w - r0.w) <= 2) : [];
    for (let i = 1; i < same.length; i++) {
      const d = same[i].c - same[0].c, v = along === 'x' ? [d, 0] : [0, d];
      const b = polish(P, v, 1, 0.5, top);
      if (b.e <= TOL && invariant(P, ...b.t)) {
        const a1 = refine(P, b.t, top, along === 'x' ? [0] : [1]);
        if (holds(P, a1)) return { a1, a2: along === 'x' ? [0, D] : [-W, 0], oneD: true };
      }
    }
    return null;
  }
  // 2D: similarity S(t) = probability that two interior points t apart have the same material, from FFT
  // autocorrelations of every material indicator (downsampled), the minimum over the most patterned maps
  const ds = Math.max(1, Math.ceil(Math.max(nx, ny) / 200)), gx = Math.ceil(nx / ds), gy = Math.ceil(ny / ds);
  let N = 1; while (N < 2 * Math.max(gx, gy)) N *= 2;
  const ac = f => { const re = new Float64Array(N * N), im = new Float64Array(N * N); for (let j = 0; j < gy; j++) for (let i = 0; i < gx; i++) re[j * N + i] = f[j * gx + i];
    fft2(re, im, N, -1); for (let k = 0; k < N * N; k++) { re[k] = re[k] * re[k] + im[k] * im[k]; im[k] = 0; } fft2(re, im, N, +1); return re; };
  let S = null, M0 = null;
  for (const m of top) {
    const mask = new Float64Array(gx * gy), byPh = new Map();
    for (let j = 0; j < gy; j++) for (let i = 0; i < gx; i++) {
      const k = Math.min(ny - 1, j * ds) * nx + Math.min(nx - 1, i * ds);
      const inside = i * ds >= P.bx && j * ds >= P.by && i * ds < nx - P.bx && j * ds < ny - P.by;
      if (!inside) continue;
      mask[j * gx + i] = 1;
      const ph = m.id[k];
      if (!byPh.has(ph)) byPh.set(ph, new Float64Array(gx * gy));
      byPh.get(ph)[j * gx + i] = 1;
    }
    const Am = ac(mask), sum = new Float64Array(N * N);
    for (const f of byPh.values()) { const a = ac(f); for (let k = 0; k < N * N; k++) sum[k] += a[k]; }
    const s = new Float64Array(N * N);
    for (let k = 0; k < N * N; k++) s[k] = Am[k] > 0.3 * Am[0] ? sum[k] / Am[k] : 0;
    if (!S) { S = s; M0 = Am; } else for (let k = 0; k < N * N; k++) S[k] = Math.min(S[k], s[k]);
  }
  // local maxima (shift (di, dj) in downsampled pixels, wrapped indices of the FFT grid)
  const peaks = [];
  const val = (di, dj) => S[((dj + N) % N) * N + (di + N) % N];
  for (let dj = -(gy - 1); dj < gy; dj++) for (let di = -(gx - 1); di < gx; di++) {
    if (Math.hypot(di, dj) < 3) continue;
    const v = val(di, dj);
    if (v < 0.9) continue;
    let mx = true;
    for (const [a, b] of [[1, 0], [-1, 0], [0, 1], [0, -1], [1, 1], [-1, -1], [1, -1], [-1, 1]]) if (val(di + a, dj + b) > v) { mx = false; break; }
    if (mx) peaks.push([di * ds * px, dj * ds * py, v]);
  }
  peaks.sort((a, b) => len(a) - len(b));
  let v1 = null, v2 = null;
  for (const [tx, ty] of peaks.slice(0, 80)) {
    const v = [tx, ty];
    if (v1 && (Math.abs(cross(v1, v)) < 0.05 * len(v1) * len(v) || len(v) < len(v1) - 1e-9)) continue;
    const b = polish(P, v, ds, 0.5, top);
    if (b.e > TOL || !invariant(P, ...b.t)) continue;
    if (!v1) v1 = b.t; else { v2 = b.t; break; }
  }
  if (!v1 || !v2) return null;
  const [a1, a2] = reduceBasis(refine(P, v1, top), refine(P, v2, top));
  return holds(P, a1) && holds(P, a2) ? { a1, a2, oneD: false } : null;
}

// Shortest lattice basis: a1 the shortest (among lengths equal within 0.3 %, the one closest to +x), a2 the
// shortest non-parallel one with a positive determinant (same tie rule). Measured bases that are square,
// rectangular or hexagonal within 0.1 degree and 0.1 % are made exactly so, and tiny components are set to 0.
function reduceBasis(v1, v2) {
  const area = Math.abs(cross(v1, v2)), cand = [];
  for (let i = -3; i <= 3; i++) for (let j = -3; j <= 3; j++) if (i || j) cand.push([i * v1[0] + j * v2[0], i * v1[1] + j * v2[1]]);
  const ang = v => Math.abs(Math.atan2(v[1], v[0]));
  const pick = list => { const L0 = Math.min(...list.map(len)); return list.filter(v => len(v) <= L0 * 1.003).sort((a, b) => ang(a) - ang(b))[0]; };
  let a1 = pick(cand);
  let a2 = pick(cand.filter(v => Math.abs(Math.abs(cross(a1, v)) - area) < 1e-6 * area && cross(a1, v) > 0));
  // exact symmetry when the measurement is that close
  const l1 = len(a1), l2 = len(a2), ab = Math.acos((a1[0] * a2[0] + a1[1] * a2[1]) / l1 / l2);
  const deg = 180 / Math.PI, eq = Math.abs(l1 - l2) < 1e-3 * l1;
  const rot = (L, t) => [L * Math.cos(t), L * Math.sin(t)];
  let th = Math.atan2(a1[1], a1[0]);
  if (Math.abs(th * deg) < 0.05) { th = 0; a1 = [l1, 0]; }                // along x within 0.05 degree
  if (Math.abs(ab * deg - 90) < 0.1) { a2 = rot(eq ? l1 : l2, th + Math.PI / 2); if (eq) { const L = (l1 + l2) / 2; a1 = rot(L, th); a2 = rot(L, th + Math.PI / 2); } }
  else if (eq && Math.abs(ab * deg - 60) < 0.1) { const L = (l1 + l2) / 2; a1 = rot(L, th); a2 = rot(L, th + Math.PI / 3); }
  else if (eq && Math.abs(ab * deg - 120) < 0.1) { const L = (l1 + l2) / 2; a1 = rot(L, th); a2 = rot(L, th + 2 * Math.PI / 3); }
  const clean = v => v.map(x => (Math.abs(x) < 1e-4 * len(v) ? 0 : x));
  return [clean(a1), clean(a2)];
}

// Lattice of the built structure: { a1, a2, oneD, info, regionPeriodic, suggest, nonPeriodic, note }.
export function detectLattice(state, W, D) {
  const P = probeMaps(state, W, D);
  if (!P.maps.length) return { a1: [W, 0], a2: [0, D], oneD: true, uniform: true, regionPeriodic: true, info: '패턴이 없는 평면 막 — 박막 계산과 같습니다' };
  let lat = regionLattice(P), how = 'region';
  // The wrap-around check passes a vector within ~2 probe pixels of the true one (an area a fraction of a percent
  // off a whole number of periods). Located to a fraction of a pixel over many periods inside the area, the true
  // lattice vector has to be where the region lattice says; if not, the interior lattice is measured instead.
  const full0 = v => (Math.abs(v[1]) < 1e-6 && Math.abs(Math.abs(v[0]) - W) < 1e-6) || (Math.abs(v[0]) < 1e-6 && Math.abs(Math.abs(v[1]) - D) < 1e-6);
  if (lat) {
    const tol = 0.15 * Math.min(W / P.nx, D / P.ny);
    const off = v => { if (full0(v)) return false; const r = refine(P, v, P.maps); return Math.hypot(r[0] - v[0], r[1] - v[1]) > tol; };
    if (off(lat.a1) || (!lat.oneD && off(lat.a2))) lat = null;
  }
  // A region lattice with a whole side of the area as a vector only says the area does not wrap along that side
  // (W or D not a whole number of periods, or a seam): the interior may still repeat with a smaller cell.
  const full = v => (Math.abs(v[1]) < 1e-6 && Math.abs(Math.abs(v[0]) - W) < 1e-6) || (Math.abs(v[0]) < 1e-6 && Math.abs(Math.abs(v[1]) - D) < 1e-6);
  if (lat && !lat.oneD && (full(lat.a1) || full(lat.a2))) {
    const inner = interiorLattice(P);
    if (inner && !inner.oneD && Math.abs(cross(inner.a1, inner.a2)) < Math.abs(cross(lat.a1, lat.a2)) * 0.999) { lat = inner; how = 'interior'; }
  }
  if (!lat) { lat = interiorLattice(P); how = 'interior'; }
  // a measured (interior) lattice: components within 0.05 nm of a 0.5 nm step are taken as that step
  if (lat && how === 'interior') {
    const snap = v => v.map(x => { const r = Math.round(x * 2) / 2; return Math.abs(x - r) < 0.05 ? r : x; });
    const a1 = snap(lat.a1), a2 = lat.oneD ? lat.a2 : snap(lat.a2);
    if (holds(P, a1) && (lat.oneD || holds(P, a2))) { lat.a1 = a1; lat.a2 = a2; }
    // a rectangular cell reads as (x pitch, 0), (0, y pitch), as the region lattice gives it
    const ax = lat.oneD ? null : [lat.a1, lat.a2].find(v => v[1] === 0), ay = lat.oneD ? null : [lat.a1, lat.a2].find(v => v[0] === 0);
    if (ax && ay) { lat.a1 = [Math.abs(ax[0]), 0]; lat.a2 = [0, Math.abs(ay[1])]; }
  }
  if (!lat) return { a1: [W, 0], a2: [0, D], oneD: false, nonPeriodic: true, regionPeriodic: false,
    info: `반복을 찾지 못했습니다 — 그린 영역 전체(${W.toFixed(0)} × ${D.toFixed(0)} nm)를 한 셀로 계산합니다`,
    note: '영역 안쪽에서 같은 패턴이 되풀이되는 간격을 찾지 못했습니다. 패턴이 2–3주기 이상 들어가도록 영역을 넓히거나, 패턴 크기·간격이 고른지 확인하세요. ' +
      '홀을 하나만 그렸다면 이대로 맞습니다: RCWA는 주기 계산이라, 그 홀이 영역 크기(W × D) 간격으로 반복된 배열로 계산됩니다. 홀 간격을 정하려면 영역 크기를 바꾸거나 "대표 홀"에서 반복 간격을 직접 입력하세요.' };
  lat.info = latInfo(lat);
  lat.how = how;
  regionNotes(lat, W, D);
  return lat;
}

// One line describing a lattice (shape, lengths, angle, area).
export function latInfo(lat) {
  const { a1, a2 } = lat;
  if (lat.oneD) {
    const p = len(a1), ax = a1[0] ? 'X' : 'Y';
    return `1D 라인 패턴 · ${ax} 방향 주기 ${p.toFixed(2)} nm (라인은 ${ax === 'X' ? 'Y' : 'X'} 방향)`;
  }
  const area = Math.abs(cross(a1, a2)), ang = Math.acos((a1[0] * a2[0] + a1[1] * a2[1]) / len(a1) / len(a2)) * 180 / Math.PI;
  const eqL = Math.abs(len(a1) - len(a2)) < 2e-3 * len(a1);
  const shape = Math.abs(ang - 90) < 0.3 ? (eqL ? '정사각' : '직사각') : (eqL && (Math.abs(ang - 60) < 0.3 || Math.abs(ang - 120) < 0.3)) ? '육각' : '비스듬한';
  return `${shape} 격자 · |a1| ${len(a1).toFixed(2)} nm, |a2| ${len(a2).toFixed(2)} nm, 사잇각 ${ang.toFixed(1)}° · 셀 면적 ${area.toFixed(0)} nm²`;
}

// Tiling check of a chosen lattice against the drawn structure: the fraction of compared pixels (all probe heights,
// inside the area) whose material changes when shifted by a1 and by a2 (0 for a true lattice vector; Infinity when
// the shift leaves too little of the area to compare), and for a vector that fails, the nearest vector that holds
// (refined to a fraction of a pixel over many periods), if any. { e: [e1, e2], ok, fix: [f1 | null, f2 | null] }
export function checkLattice(state, W, D, a1, a2, oneD) {
  const P = probeMaps(state, W, D);
  if (!P.maps.length) return { e: [0, 0], ok: true, fix: [null, null] };
  const vs = oneD ? [a1] : [a1, a2];
  // one period, and as many as fit in the inner part of the area: an error below a probe pixel per period adds up
  const many = v => Math.max(1, Math.floor(Math.min(Math.abs(v[0]) > 1e-9 ? 0.6 * W / Math.abs(v[0]) : Infinity, Math.abs(v[1]) > 1e-9 ? 0.6 * D / Math.abs(v[1]) : Infinity)));
  const e = vs.map(v => { const k = many(v), e1 = mismatch(P, v[0], v[1], false); return k > 1 ? Math.max(e1, mismatch(P, k * v[0], k * v[1], false)) : e1; });
  // a vector off by less than a probe pixel passes the pixel comparison: located to a fraction of a pixel over
  // many periods (as the detection does), it is off when the refined vector is more than 0.15 pixel away
  const px = Math.min(W / P.nx, D / P.ny);
  const off = vs.map(() => 0);
  // components within 0.05 nm of a 0.5 nm step are taken as that step (as the detection does), if that still holds
  const tidy = r => { const q = r.map(x => { const t = Math.round(x * 2) / 2; return Math.abs(x - t) < 0.05 ? t : +x.toFixed(3); }); return holds(P, q) ? q : r.map(x => +x.toFixed(3)); };
  const fix = vs.map((v, i) => {
    const r = refine(P, v, P.maps), d = Math.hypot(r[0] - v[0], r[1] - v[1]);
    if (e[i] <= 2 * TOL) { if (d > 0.15 * px && holds(P, r)) { off[i] = d; return tidy(r); } return null; }
    return d < 0.25 * len(v) && holds(P, r) ? tidy(r) : null;
  });
  if (oneD) { e.push(0); fix.push(null); off.push(0); }
  return { e, off, ok: e.every(x => x <= 2 * TOL) && off.every(d => !d), fix, tol: 2 * TOL };
}

// Does the drawn area repeat exactly (W, D whole lattice vectors)? If not, suggest W, D that would.
export function regionNotes(lat, W, D) {
  const { a1, a2 } = lat;
  if (lat.oneD) {
    const p = len(a1), L = a1[0] ? W : D, k = L / p;
    lat.regionPeriodic = Math.abs(k - Math.round(k)) < 2e-3 * Math.max(1, k);
    if (!lat.regionPeriodic) lat.suggest = a1[0] ? { W: Math.max(1, Math.round(k)) * p, D } : { W, D: Math.max(1, Math.round(k)) * p };
    return;
  }
  const det = cross(a1, a2);
  const isLat = v => { const n1 = (v[0] * a2[1] - v[1] * a2[0]) / det, n2 = (a1[0] * v[1] - a1[1] * v[0]) / det; return Math.abs(n1 - Math.round(n1)) < 2e-3 && Math.abs(n2 - Math.round(n2)) < 2e-3; };
  lat.regionPeriodic = isLat([W, 0]) && isLat([0, D]);
  if (lat.regionPeriodic) return;
  const along = axis => {
    let best = null;
    for (let i = -12; i <= 12; i++) for (let j = -12; j <= 12; j++) {
      const v = [i * a1[0] + j * a2[0], i * a1[1] + j * a2[1]], L = len(v);
      if (L > 1e-9 && Math.abs(axis === 'x' ? v[1] : v[0]) < 1e-4 * L && (!best || L < best)) best = L;
    }
    return best;
  };
  const lx = along('x'), ly = along('y');
  if (lx && ly) lat.suggest = { W: Math.max(1, Math.round(W / lx)) * lx, D: Math.max(1, Math.round(D / ly)) * ly };
}

// Default cell center: the deepest interior point of a feature of the cell around the middle of the area, so a hole
// (or pillar) sits in the middle of the cell, moved to its copy nearest the middle. Among the phases covering less
// than half the cell, the one with the deepest interior point wins (a thin liner ring loses to the hole it lines).
export function featureCenter(state, W, D, lat) {
  const mid = [W / 2, D / 2];
  if (lat.nonPeriodic || lat.uniform) return mid;
  const n = 64, nv = lat.oneD ? 1 : n, r2 = Math.SQRT2;
  const O = [mid[0] - (lat.a1[0] + lat.a2[0]) / 2, mid[1] - (lat.a1[1] + lat.a2[1]) / 2];
  for (const z of probeHeights(state, 60)) {
    const cov = rasterize(slicePolys(state, z), O, lat.a1, lat.a2, n, nv, W, D);
    const mats = [], id = idMap(cov, n * nv, mats);
    const cnt = new Array(mats.length + 1).fill(0); for (const v of id) cnt[v]++;
    const phases = cnt.map((c, k) => [c, k]).filter(([c]) => c > 0);
    if (phases.length < 2) continue;
    let best = null;
    for (const [c, phase] of phases) {
      if (c > 0.5 * n * nv && phases.some(([c2]) => c2 <= 0.5 * n * nv)) continue;
      const dist = new Float32Array(n * nv).fill(1e9);
      for (let k = 0; k < n * nv; k++) if (id[k] !== phase) dist[k] = 0;
      const nb = nv > 1 ? [[1, 0, 1], [-1, 0, 1], [0, 1, 1], [0, -1, 1], [1, 1, r2], [-1, -1, r2], [1, -1, r2], [-1, 1, r2]] : [[1, 0, 1], [-1, 0, 1]];
      for (let it = 0; it < n; it++) {
        let ch = false;
        for (let j = 0; j < nv; j++) for (let i = 0; i < n; i++) {
          const k = j * n + i;
          for (const [di, dj, w] of nb) {
            const k2 = ((j + dj + nv) % nv) * n + (i + di + n) % n;
            if (dist[k2] + w < dist[k] - 1e-6) { dist[k] = dist[k2] + w; ch = true; }
          }
        }
        if (!ch) break;
      }
      let bk = 0; for (let k = 1; k < n * nv; k++) if (dist[k] > dist[bk]) bk = k;
      if (!best || dist[bk] > best.d) best = { d: dist[bk], bk, dist };
    }
    if (!best) continue;
    const bi = best.bk % n, bj = (best.bk - bi) / n;
    let su = 0, sv = 0, w = 0;
    for (let k = 0; k < n * nv; k++) {
      if (best.dist[k] < best.d - 0.75) continue;
      const i = k % n, j = (k - i) / n;
      let di = i - bi, dj = j - bj;
      di -= n * Math.round(di / n); dj -= nv * Math.round(dj / nv);
      if (Math.hypot(di, dj) > 0.25 * n) continue;
      su += di; sv += dj; w++;
    }
    const u = (bi + su / w + 0.5) / n, v = (bj + sv / w + 0.5) / nv;
    const r = [O[0] + u * lat.a1[0] + v * lat.a2[0], O[1] + u * lat.a1[1] + v * lat.a2[1]];
    // the copy of this point nearest the middle of the area
    let near = r;
    for (let i = -2; i <= 2; i++) for (let j = lat.oneD ? 0 : -2; j <= (lat.oneD ? 0 : 2); j++) {
      const q = [r[0] + i * lat.a1[0] + j * lat.a2[0], r[1] + i * lat.a1[1] + j * lat.a2[1]];
      if (len([q[0] - mid[0], q[1] - mid[1]]) < len([near[0] - mid[0], near[1] - mid[1]])) near = q;
    }
    return lat.oneD ? (lat.a1[0] ? [near[0], mid[1]] : [mid[0], near[1]]) : near;
  }
  return mid;
}

// Does the cell lie inside the drawn area? (Needed when the area does not repeat: the cell is cut from it.)
export function cellInside(cell) {
  const { O, a1, a2, W, D } = cell, tol = 1e-3 * Math.max(W, D);
  const pts = [O, [O[0] + a1[0], O[1] + a1[1]], [O[0] + a2[0], O[1] + a2[1]], [O[0] + a1[0] + a2[0], O[1] + a1[1] + a2[1]]];
  return pts.every(([x, y]) => x >= -tol && y >= -tol && x <= W + tol && y <= D + tol);
}

/* ---------------- representative feature ---------------- */
//
// "대표 홀" mode: the user picks one hole (or pillar); it is repeated on an ideal lattice and everything else that
// the cell cuts out of the drawn area (fragments of neighbouring holes, stray features) is replaced by the
// surrounding film, layer by layer. The lattice is the detected one when the area repeats, else estimated from the
// picked feature's nearest neighbours, or typed in.

// Connected regions (4-neighbour, no wrap) of every phase of a probe map: { phase, area, cx, cy (nm), edge }.
function components(P, m) {
  const { nx, ny, W, D } = P, id = m.id, lab = new Int32Array(nx * ny).fill(-1), out = [], stack = [];
  for (let k0 = 0; k0 < nx * ny; k0++) {
    if (lab[k0] >= 0) continue;
    const ph = id[k0], f = { phase: ph, area: 0, sx: 0, sy: 0, edge: false };
    lab[k0] = out.length; stack.push(k0);
    while (stack.length) {
      const k = stack.pop(), i = k % nx, j = (k - i) / nx;
      f.area++; f.sx += i + 0.5; f.sy += j + 0.5;
      if (i === 0 || j === 0 || i === nx - 1 || j === ny - 1) f.edge = true;
      for (const k2 of [i > 0 ? k - 1 : -1, i < nx - 1 ? k + 1 : -1, j > 0 ? k - nx : -1, j < ny - 1 ? k + nx : -1]) {
        if (k2 >= 0 && lab[k2] < 0 && id[k2] === ph) { lab[k2] = out.length; stack.push(k2); }
      }
    }
    f.cx = f.sx / f.area * W / nx; f.cy = f.sy / f.area * D / ny;
    out.push(f);
  }
  return { comps: out, lab };
}

// Lattice from typed values: type 'hex' (pitch p1), 'square' (p1), 'rect' (p1 along x, p2 along y), 'oblique'
// (|a1| = p1 along x, |a2| = p2 at angle ang degrees).
export function manualLattice(C) {
  if (C.latType === 'vec') {             // two vectors (picked holes or typed)
    const v1 = (C.v1 || []).map(Number), v2 = (C.v2 || []).map(Number);
    if (v1.length !== 2 || v2.length !== 2 || ![...v1, ...v2].every(isFinite) || Math.abs(cross(v1, v2)) < 1e-6 * (len(v1) * len(v2) || 1)) return null;
    return [v1, v2];
  }
  const p1 = +C.p1, p2 = +C.p2, t = (+C.ang || 60) * Math.PI / 180;
  if (!(p1 > 0)) return null;
  if (C.latType === 'hex') return [[p1, 0], [p1 / 2, p1 * Math.sqrt(3) / 2]];
  if (C.latType === 'square') return [[p1, 0], [0, p1]];
  if (!(p2 > 0)) return null;
  if (C.latType === 'rect') return [[p1, 0], [0, p2]];
  return [[p1, 0], [p2 * Math.cos(t), p2 * Math.sin(t)]];
}

// The picked feature and the lattice to repeat it on. click: [x, y] nm in the drawn area. Returns
// { a1, a2, center, src, info, warn } or { error }.
export function repCell(state, W, D, click, C, lat) {
  const P = probeMaps(state, W, D);
  if (!P.maps.length) return { error: '패턴이 없는 평면 막입니다' };
  const m = P.maps[0];                                   // the most patterned probe height
  const { comps } = components(P, m);
  const total = P.nx * P.ny;
  const matrixArea = Math.max(...comps.map(c => c.area));
  const cand = comps.filter(c => c.area < 0.5 * total && c.area !== matrixArea && c.area >= 6);
  if (!cand.length) return { error: '고를 수 있는 홀(패턴)이 없습니다' };
  const d = c => Math.hypot(c.cx - click[0], c.cy - click[1]);
  const f = cand.reduce((a, b) => (d(b) < d(a) ? b : a));
  const center = [f.cx, f.cy];
  let warn = f.edge ? '고른 패턴이 그린 영역 가장자리에서 잘려 있습니다 — 안쪽의 홀을 고르세요.' : null;
  let a1, a2, src, info;
  if (C.latSrc === 'manual') {
    const B = manualLattice(C);
    if (!B) return { error: '반복 간격(피치)을 입력하세요' };
    [a1, a2] = reduceBasis(B[0], B[1]);
    src = 'manual'; info = '직접 입력한 격자';
  } else if (lat && !lat.nonPeriodic && !lat.oneD && !lat.uniform) {
    ({ a1, a2 } = lat); src = 'detected'; info = '찾은 반복 격자';
  } else {
    // nearest neighbours of the same kind (phase and similar size), as lattice vectors
    const same = cand.filter(c => c !== f && c.phase === f.phase && Math.abs(c.area - f.area) < 0.4 * f.area + 4)
      .map(c => [c.cx - f.cx, c.cy - f.cy]).sort((p, q) => len(p) - len(q));
    const v1 = same[0];
    const v2 = v1 && same.find(v => Math.abs(cross(v1, v)) > 0.5 * len(v1) * len(v));
    if (!v1 || !v2) return { error: '고른 홀 주변에 같은 홀이 두 방향으로 있어야 간격을 추정할 수 있습니다 — 간격을 직접 입력하세요.' };
    // least-squares fit d = B n over the neighbours within ~3 spacings (averages out the scatter of single pairs)
    let B = [v1, v2];
    for (let it = 0; it < 3; it++) {
      const det = cross(B[0], B[1]);
      const Snn = [0, 0, 0], Sdn = [0, 0, 0, 0];
      let cnt = 0;
      for (const d of same) {
        if (len(d) > 3.2 * len(v1)) continue;
        const n1 = Math.round((d[0] * B[1][1] - d[1] * B[1][0]) / det), n2 = Math.round((B[0][0] * d[1] - B[0][1] * d[0]) / det);
        if (!n1 && !n2) continue;
        const r = [d[0] - n1 * B[0][0] - n2 * B[1][0], d[1] - n1 * B[0][1] - n2 * B[1][1]];
        if (len(r) > 0.3 * len(v1)) continue;
        Snn[0] += n1 * n1; Snn[1] += n1 * n2; Snn[2] += n2 * n2;
        Sdn[0] += d[0] * n1; Sdn[1] += d[0] * n2; Sdn[2] += d[1] * n1; Sdn[3] += d[1] * n2; cnt++;
      }
      const dn = Snn[0] * Snn[2] - Snn[1] * Snn[1];
      if (cnt < 3 || Math.abs(dn) < 1e-9) break;
      const i00 = Snn[2] / dn, i01 = -Snn[1] / dn, i11 = Snn[0] / dn;
      B = [[Sdn[0] * i00 + Sdn[1] * i01, Sdn[2] * i00 + Sdn[3] * i01], [Sdn[0] * i01 + Sdn[1] * i11, Sdn[2] * i01 + Sdn[3] * i11]];
    }
    [a1, a2] = reduceBasis(B[0], B[1]);
    const near = same.slice(0, 6).map(len), mean = near.reduce((s, x) => s + x, 0) / near.length;
    const spread = Math.sqrt(near.reduce((s, x) => s + (x - mean) ** 2, 0) / near.length);
    src = 'local';
    info = `고른 홀의 이웃 ${same.length}개에서 추정 (가까운 이웃 간격 ${mean.toFixed(1)} ± ${spread.toFixed(1)} nm)`;
    if (spread > 0.05 * mean) warn = (warn ? warn + ' ' : '') + '이웃 간격이 5% 넘게 들쭉날쭉합니다 — 필요하면 간격을 직접 입력하세요.';
  }
  const ang = Math.acos((a1[0] * a2[0] + a1[1] * a2[1]) / len(a1) / len(a2)) * 180 / Math.PI;
  return { a1, a2, center, src, warn, phase: f.phase,
    info: `대표 홀 · ${info} · |a1| ${len(a1).toFixed(2)} nm, |a2| ${len(a2).toFixed(2)} nm, 사잇각 ${ang.toFixed(1)}°` };
}

// Keeps only the picked feature in a cell raster (in place): the central region that differs from the surrounding
// film, plus regions that cross the whole cell (lines / films of another pattern); everything else becomes film.
export function isolate(cov, nu, nv) {
  const n = nu * nv, mats = [], id = idMap(cov, n, mats);
  // film = most common phase on the cell border
  const cnt = new Map(), add = k => cnt.set(id[k], (cnt.get(id[k]) || 0) + 1);
  for (let i = 0; i < nu; i++) { add(i); add((nv - 1) * nu + i); }
  for (let j = 0; j < nv; j++) { add(j * nu); add(j * nu + nu - 1); }
  let film = id[0], best = -1;
  for (const [p, c] of cnt) if (c > best) { best = c; film = p; }
  // regions of non-film pixels (8-neighbour)
  const lab = new Int32Array(n).fill(-1), regs = [], stack = [];
  for (let k0 = 0; k0 < n; k0++) {
    if (lab[k0] >= 0 || id[k0] === film) continue;
    const r = { L: false, R: false, B: false, T: false, sx: 0, sy: 0, a: 0, center: false };
    lab[k0] = regs.length; stack.push(k0);
    while (stack.length) {
      const k = stack.pop(), i = k % nu, j = (k - i) / nu;
      r.a++; r.sx += i; r.sy += j;
      if (i === 0) r.L = true; if (i === nu - 1) r.R = true; if (j === 0) r.B = true; if (j === nv - 1) r.T = true;
      if (Math.abs(i - (nu - 1) / 2) <= 1 && Math.abs(j - (nv - 1) / 2) <= 1) r.center = true;
      for (let dj = -1; dj <= 1; dj++) for (let di = -1; di <= 1; di++) {
        const ii = i + di, jj = j + dj;
        if ((di || dj) && ii >= 0 && jj >= 0 && ii < nu && jj < nv) { const k2 = jj * nu + ii; if (lab[k2] < 0 && id[k2] !== film) { lab[k2] = regs.length; stack.push(k2); } }
      }
    }
    regs.push(r);
  }
  if (!regs.length) return cov;
  // the picked feature: the region at the cell center, else the one whose centroid is nearest (within a quarter cell)
  let pick = regs.findIndex(r => r.center);
  if (pick < 0) {
    let bd = Infinity;
    regs.forEach((r, q) => { const dd = Math.hypot(r.sx / r.a - (nu - 1) / 2, r.sy / r.a - (nv - 1) / 2); if (dd < bd && dd < 0.25 * Math.min(nu, nv)) { bd = dd; pick = q; } });
  }
  const keepReg = regs.map((r, q) => q === pick || (r.L && r.R) || (r.B && r.T));
  if (keepReg.every(Boolean)) return cov;
  // keep mask: kept regions grown by one pixel (their anti-aliased rim)
  const keep = new Uint8Array(n);
  for (let k = 0; k < n; k++) if (lab[k] >= 0 && keepReg[lab[k]]) {
    const i = k % nu, j = (k - i) / nu;
    for (let dj = -1; dj <= 1; dj++) for (let di = -1; di <= 1; di++) { const ii = i + di, jj = j + dj; if (ii >= 0 && jj >= 0 && ii < nu && jj < nv) keep[jj * nu + ii] = 1; }
  }
  // everything else becomes film (pure)
  const fm = film ? mats[film - 1] : null;
  if (fm && !cov[fm]) cov[fm] = new Float32Array(n);
  for (let k = 0; k < n; k++) {
    if (keep[k]) continue;
    for (const [mat, a] of Object.entries(cov)) a[k] = mat === fm ? 1 : 0;
  }
  return cov;
}

/* ---------------- layers ---------------- */

const meanDiff = (A, B, n) => {
  let d = 0;
  for (const m of new Set([...Object.keys(A), ...Object.keys(B)])) {
    const a = A[m], b = B[m];
    for (let i = 0; i < n; i++) d += Math.abs((a ? a[i] : 0) - (b ? b[i] : 0));
  }
  return d / n;
};

// opts: { Ns, minT, splitThr, mergeThr, reuseThr, maxLayers }. Returns { layers: [{ z0, z1, d, key }], rasters, substrate, ... }.
export async function makeLayers(state, W, D, cell, opts = {}, progress) {
  const { Ns = 128, minT = 1, splitThr = 0.03, mergeThr = 0.004, reuseThr = 0.002, maxLayers = 600 } = opts;
  const { a1, a2, oneD, O } = cell;
  const nu = oneD ? Math.max(256, Ns * 4) : Ns, nv = oneD ? 1 : Ns;
  const cu = oneD ? 128 : 40, cvv = oneD ? 1 : 40;                    // coarse raster for split / merge decisions
  const top = state.top, bot = state.bottom;
  const lv = new Set([top, bot]);
  // levels: the z of every horizontal face, not only each solid's bounding box (a gate film wrapping stacked
  // sheets is one solid whose inner tops and bottoms would otherwise be averaged into the neighbouring metal)
  for (const s of state.solids) {
    const b = s.m.boundingBox();
    for (const z of [b.min[2], b.max[2]]) if (z > bot && z < top) lv.add(Math.round(z * 1000) / 1000);
    const { vertProperties: v, triVerts: t, numProp: np } = s.m.getMesh();
    for (let i = 0; i < t.length; i += 3) {
      const z = v[t[i] * np + 2];
      if (Math.abs(v[t[i + 1] * np + 2] - z) < 1e-4 && Math.abs(v[t[i + 2] * np + 2] - z) < 1e-4 && z > bot && z < top) lv.add(Math.round(z * 1000) / 1000);
    }
  }
  const levels = [...lv].sort((a, b) => b - a);
  const iso = cell.isolate ? (c, u, v) => isolate(c, u, v) : c => c;     // 대표 홀 mode: keep only the picked feature
  const coarse = z => iso(rasterize(slicePolys(state, z), O, a1, a2, cu, cvv, W, D), cu, cvv);
  const out = [];
  let steps = 0;
  const refine = async (za, zb, depth) => {
    const e = Math.min(0.05, (za - zb) / 10);
    const ca = coarse(za - e), cb = coarse(zb + e);
    if (za - zb > 2 * minT && depth < 12 && out.length < maxLayers && meanDiff(ca, cb, cu * cvv) > splitThr) {
      const zm = (za + zb) / 2;
      await refine(za, zm, depth + 1); await refine(zm, zb, depth + 1);
    } else out.push({ z0: za, z1: zb });
    if (++steps % 8 === 0) { progress?.(Math.min(0.6, 0.6 * (top - zb) / (top - bot || 1))); await tick(); }
  };
  for (let i = 0; i + 1 < levels.length; i++) if (levels[i] - levels[i + 1] > 1e-3) await refine(levels[i], levels[i + 1], 0);
  // full rasters at layer middles, merging neighbours that hardly differ
  const layers = [], rasters = {};
  let prev = null;
  for (let i = 0; i < out.length; i++) {
    const L = out[i], zm = (L.z0 + L.z1) / 2;
    const cov = iso(rasterize(slicePolys(state, zm), O, a1, a2, nu, nv, W, D), nu, nv);
    if (prev && meanDiff(prev.cov, cov, nu * nv) < mergeThr) { prev.z1 = L.z1; prev.d = prev.z0 - prev.z1; continue; }
    prev = { z0: L.z0, z1: L.z1, d: L.z0 - L.z1, cov };
    layers.push(prev);
    if (i % 6 === 0) { progress?.(0.6 + 0.4 * i / out.length); await tick(); }
  }
  // reuse: a layer whose cross-section hardly differs from a recent distinct one (not only its neighbour, e.g. the
  // oxide layers of an oxide/nitride stack along a slight taper) takes that one's raster. Fewer distinct cross
  // sections = fewer mode solves, and exact repeats let the engine double runs of layers for spectra.
  if (reuseThr > 0) {
    const reps = [];
    for (let i = 0; i < layers.length; i++) {
      const L = layers[i];
      let hit = null;
      for (let k = reps.length - 1; k >= Math.max(0, reps.length - 12) && !hit; k--) if (meanDiff(reps[k], L.cov, nu * nv) < reuseThr) hit = reps[k];
      if (hit) L.cov = hit; else reps.push(L.cov);
      if (i % 20 === 19) await tick();
    }
  }
  // quantize, key by content
  const qkey = new Map();
  for (const L of layers) {
    if (qkey.has(L.cov)) { L.key = qkey.get(L.cov); delete L.cov; continue; }
    const q = {};
    for (const [m, a] of Object.entries(L.cov)) {
      const b = new Uint8Array(a.length); let any = false;
      for (let i = 0; i < a.length; i++) { b[i] = Math.round(a[i] * 255); if (b[i]) any = true; }
      if (any) q[m] = b;
    }
    const key = hashOf(`${nu}x${nv}|` + Object.keys(q).sort().map(m => m + ':' + b64(q[m])).join('|'));
    rasters[key] ??= { nu, nv, cov: q };
    qkey.set(L.cov, key);
    L.key = key; delete L.cov;
  }
  // neighbours with the same cross-section are one layer
  for (let i = layers.length - 1; i > 0; i--) if (layers[i].key === layers[i - 1].key) { layers[i - 1].z1 = layers[i].z1; layers[i - 1].d = layers[i - 1].z0 - layers[i - 1].z1; layers.splice(i, 1); }
  // the bottom layer becomes the semi-infinite substrate
  const subL = layers.pop();
  const used = new Set([...layers.map(L => L.key), subL?.key]);
  for (const k of Object.keys(rasters)) if (!used.has(k)) delete rasters[k];
  progress?.(1);
  return { layers, rasters, substrate: subL?.key, subTop: subL?.z0, top, nu, nv };
}

// Uint8Array -> base64
export function b64(u8) {
  let s = '';
  for (let i = 0; i < u8.length; i += 0x8000) s += String.fromCharCode.apply(null, u8.subarray(i, i + 0x8000));
  return btoa(s);
}

// Model sent to the engine.
export function engineModel(cell, L, matMap) {
  const rasters = {};
  for (const [k, r] of Object.entries(L.rasters)) rasters[k] = { nu: r.nu, nv: r.nv, cov: Object.fromEntries(Object.entries(r.cov).map(([m, a]) => [m, b64(a)])) };
  return { a1: cell.a1, a2: cell.a2, oneD: !!cell.oneD, layers: L.layers.map(x => ({ d: +x.d.toFixed(4), key: x.key })), substrate: L.substrate, rasters, matmap: matMap };
}

// Material fractions of a raster ({ mat: fraction }).
export function fractions(r) {
  const n = r.nu * r.nv, out = {};
  for (const [m, a] of Object.entries(r.cov)) { let s = 0; for (let i = 0; i < n; i++) s += a[i]; out[m] = s / 255 / n; }
  return out;
}

export { mf, probeMaps, mismatch, reduceBasis };   // for checks from the browser console
