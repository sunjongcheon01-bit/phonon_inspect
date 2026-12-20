// Drawn defect -> slices for the engine: the defect structure and the reference structure (same process without
// the defect steps) are cut into thin horizontal slices around the defect and rasterized on a fine Cartesian grid;
// the engine takes their difference as the defect. Later process steps can carry the change beyond the box where the
// defect was inserted (a film over a particle bumps up), so a coarse pass first finds where the two differ.
import { slicePolys, rasterize, b64 } from './cell.js';
import { tick } from '../core/util.js';

const solidsTop = st => Math.max(st.top, ...st.solids.map(s => s.m.boundingBox().max[2]));

// Coverage of a window [x0, x0 + nx h] x [y0, y0 + ny h] at height Z (structure coordinates).
const rasterAt = (st, Z, x0, y0, h, nx, ny, W, D) => rasterize(slicePolys(st, Z), [x0, y0], [nx * h, 0], [0, ny * h], nx, ny, W, D);

function diffMax(A, B, n) {
  let d = new Float32Array(n);
  for (const m of new Set([...Object.keys(A), ...Object.keys(B)])) {
    const a = A[m], b = B[m];
    for (let k = 0; k < n; k++) d[k] += Math.abs((a ? a[k] : 0) - (b ? b[k] : 0));
  }
  return d;
}

// build: geom/build.js result with a defect case; cell: unit cell (O, L.top); opts: { slice (nm), h (nm) }.
// Returns { name, h, x0, y0, nx, ny (engine coordinates: x - O), slices: [{ z0, z1 (depth below the top of the
// stack, nm), i0, j0, ni, nj, ref: {mat: b64}, def: {mat: b64} }] } or null when there is no defect.
export async function drawnDefect(build, cell, opts = {}, progress) {
  const b = build;
  if (!b?.def || !b.def.boxes.length) return null;
  const N = b.ref.length, ref = b.ref[N - 1], def = b.def.states[N - 1];
  if (!def) return null;
  const W = b.W, D = b.D, top = cell.L.top;
  const box = [Infinity, Infinity, Infinity, -Infinity, -Infinity, -Infinity];
  for (const q of b.def.boxes) for (let i = 0; i < 3; i++) { box[i] = Math.min(box[i], q[i]); box[i + 3] = Math.max(box[i + 3], q[i + 3]); }
  // 1. coarse search: where do the two structures differ? (box widened for later conformal films)
  const grow = 60, hc = 4, dzc = 8;
  const cx0 = box[0] - grow, cy0 = box[1] - grow;
  const cnx = Math.ceil((box[3] - box[0] + 2 * grow) / hc), cny = Math.ceil((box[4] - box[1] + 2 * grow) / hc);
  const zTop = Math.max(solidsTop(def), solidsTop(ref)) + 1, zBot = Math.max(ref.bottom, box[2] - 40);
  const lo = [Infinity, Infinity, Infinity], hi = [-Infinity, -Infinity, -Infinity];
  let k = 0;
  for (let Z = zBot + dzc / 2; Z < zTop; Z += dzc) {
    const A = rasterAt(ref, Z, cx0, cy0, hc, cnx, cny, W, D), B = rasterAt(def, Z, cx0, cy0, hc, cnx, cny, W, D);
    const d = diffMax(A, B, cnx * cny);
    for (let j = 0; j < cny; j++) for (let i = 0; i < cnx; i++) if (d[j * cnx + i] > 0.05) {
      const x = cx0 + (i + 0.5) * hc, y = cy0 + (j + 0.5) * hc;
      lo[0] = Math.min(lo[0], x); hi[0] = Math.max(hi[0], x); lo[1] = Math.min(lo[1], y); hi[1] = Math.max(hi[1], y);
      lo[2] = Math.min(lo[2], Z); hi[2] = Math.max(hi[2], Z);
    }
    if (++k % 10 === 0) { progress?.(0.3 * (Z - zBot) / (zTop - zBot)); await tick(); }
  }
  if (!isFinite(lo[0])) {
    // nothing visible at the coarse scale: use the inserted box itself
    lo[0] = box[0]; lo[1] = box[1]; lo[2] = box[2]; hi[0] = box[3]; hi[1] = box[4]; hi[2] = box[5];
  }
  // 2. fine slices over that region (a coarse cell and a coarse slice of margin)
  const m = hc + 2, size = Math.max(hi[0] - lo[0], hi[1] - lo[1]) + 2 * m;
  const h = opts.h || Math.min(4, Math.max(0.7, size / 140));
  const x0 = lo[0] - m, y0 = lo[1] - m;
  const nx = Math.ceil((hi[0] - lo[0] + 2 * m) / h), ny = Math.ceil((hi[1] - lo[1] + 2 * m) / h);
  const dz = opts.slice || 3;
  const Z0 = Math.max(ref.bottom, lo[2] - dzc), Z1 = Math.min(zTop, hi[2] + dzc);
  const nz = Math.max(1, Math.ceil((Z1 - Z0) / dz)), dzz = (Z1 - Z0) / nz;
  const slices = [];
  const q = a => { const u = new Uint8Array(a.length); for (let i = 0; i < a.length; i++) u[i] = Math.round(Math.min(1, a[i]) * 255); return u; };
  for (let s = 0; s < nz; s++) {
    const Za = Z1 - s * dzz, Zm = Za - dzz / 2;              // from the top down
    const A = rasterAt(ref, Zm, x0, y0, h, nx, ny, W, D), B = rasterAt(def, Zm, x0, y0, h, nx, ny, W, D);
    const d = diffMax(A, B, nx * ny);
    let i0 = nx, j0 = ny, i1 = -1, j1 = -1;
    for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) if (d[j * nx + i] > 0.02) { i0 = Math.min(i0, i); i1 = Math.max(i1, i); j0 = Math.min(j0, j); j1 = Math.max(j1, j); }
    if (i1 < 0) continue;
    i0 = Math.max(0, i0 - 1); j0 = Math.max(0, j0 - 1); i1 = Math.min(nx - 1, i1 + 1); j1 = Math.min(ny - 1, j1 + 1);
    const ni = i1 - i0 + 1, nj = j1 - j0 + 1;
    const crop = cov => {
      const out = {};
      for (const [mat, a] of Object.entries(cov)) {
        const c = new Float32Array(ni * nj); let any = false;
        for (let j = 0; j < nj; j++) for (let i = 0; i < ni; i++) { const v = a[(j0 + j) * nx + i0 + i]; c[j * ni + i] = v; if (v > 0.002) any = true; }
        if (any) out[mat] = b64(q(c));
      }
      return out;
    };
    slices.push({ z0: top - Za, z1: top - Za + dzz, i0, j0, ni, nj, ref: crop(A), def: crop(B) });
    if (s % 6 === 0) { progress?.(0.3 + 0.7 * s / nz); await tick(); }
  }
  progress?.(1);
  return { h, x0: x0 - cell.O[0], y0: y0 - cell.O[1], nx, ny, slices, box: [lo, hi] };
}
