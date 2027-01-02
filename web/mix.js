// What a voxel holds when a boundary runs through it, for the elastic part of the engine (phonon/mix.py). Light and heat keep the
// voxels as the material at their centre (voxel.js ids).
//
// A cell is cut into S slices in depth and S lines along y; along x the overlap is exact. Its content is kept in 16ths. Only cells that a
// boundary runs through are listed: at (cell numbers), code (0 void, m = mats[m - 1], above that rows[code - mats.length - 1]);
// a row: 16ths of void and of each material, then in quarters how much the materials lie on top of each other (0 side by side, 4 stacked; for a partly
// empty cell 0 is a wall, 4 a floor or a top: phonon/mix.py).
const S = 8, Q = 16;

// Every cut is this much of a voxel lower than the middle it stands for. A cut exactly in the plane where one material ends and the next begins finds
// neither of them (a hole's floor: the Si is open there and the film on it has not begun), which left an empty row of voxels.
export const DOWN = 1e-4;

const same = (a, b) => a === b || (a.length === b.length && a.every((p, q) => p.length === b[q].length
  && p.every((v, r) => Math.abs(v[0] - b[q][r][0]) < 1e-5 && Math.abs(v[1] - b[q][r][1]) < 1e-5)));

const alike = (a, b) => a.length === b.length && a.every((p, q) => p.length === b[q].length);

// solids: [{ id, z0, z1 }], bottom and top; slice(i, z) -> the polygons of solid i at z
export class Mixer {
  constructor({ nx, ny, nz, hx, hy, hz, zTop, x0, y0, W, D, nm, ids, slice, solids }) {
    Object.assign(this, { nx, ny, nz, hx, hy, hz, zTop, x0, y0, W, D, nm, ids, slice, solids, low: [] });
    this.rows = []; this.keys = new Map(); this.at = []; this.code = []; this.last = null;
    // the lines along x, S to a cell, by their y in the drawn area: row of cells and y of each
    const q = Array.from({ length: ny * S }, (_, l) => { const y = y0 + (l + 0.5) / S * hy; return [y - D * Math.floor(y / D), Math.floor(l / S)]; }).sort((a, b) => a[0] - b[0]);
    this.ys = q.map(v => v[0]); this.lines = q.map(v => v[1]);
  }

  // area of each material in the cells of one slice: Float32Array(nm * nx * ny), 0..1
  cover(sl) {
    const { nx, ny, hx, x0, W, lines, ys } = this, n = nx * ny, L = lines.length, out = new Float32Array(this.nm * n);
    const first = v => { let a = 0, b = L; while (a < b) { const c = (a + b) >> 1; if (ys[c] < v) a = c + 1; else b = c; } return a; };   // first line at or above v
    for (const { id, polys } of sl) {
      const cross = Array.from({ length: L }, () => []);
      for (const pl of polys) for (let a = 0, m = pl.length; a < m; a++) {
        const [x1, y1] = pl[a], [x2, y2] = pl[(a + 1) % m], hi = Math.max(y1, y2);
        for (let l = first(Math.min(y1, y2)); l < L && ys[l] < hi; l++) cross[l].push(x1 + (ys[l] - y1) * (x2 - x1) / (y2 - y1));
      }
      for (let l = 0; l < L; l++) {
        const xs = cross[l], j = lines[l];
        xs.sort((p, q) => p - q);
        const o = (id - 1) * n + j * nx;
        for (let q = 0; q + 1 < xs.length; q += 2) for (let c = Math.floor((x0 - xs[q + 1]) / W) + 1; xs[q] + c * W < x0 + nx * hx; c++) {
          const a = Math.max(0, (xs[q] + c * W - x0) / hx), b = Math.min(nx, (xs[q + 1] + c * W - x0) / hx);
          for (let i = Math.floor(a); i < b; i++) out[o + i] += (Math.min(b, i + 1) - Math.max(a, i)) / S;
        }
      }
    }
    return out;
  }

  put(cell, q, w) {
    const { nm } = this;
    let code = q.findIndex(v => v === Q);
    if (code < 0) {
      const key = q.join() + '|' + w;
      if (!this.keys.has(key)) { this.keys.set(key, this.rows.length); this.rows.push([...q, w]); }
      code = nm + 1 + this.keys.get(key);
    }
    if (code !== this.ids[cell]) { this.at.push(cell); this.code.push(code); }
  }

  // the row of cells k: each solid cut once where it goes straight down, 4 times where it tapers, S times where it begins, ends or steps
  layer(k, fine = false) {
    const { nx, ny, nm, hz, solids, low } = this, n = nx * ny, z1 = this.zTop - k * hz, z0 = z1 - hz, e = 1e-4 * hz, here = [];
    solids.forEach((s, i) => {
      const was = low[i];
      low[i] = null;
      if (s.z1 < z0 + e || s.z0 > z1 - e) return;
      const cuts = N => Array.from({ length: N }, (_, c) => this.slice(i, z1 - ((c + 0.5) / N + DOWN) * hz));
      if (s.z1 < z1 - e || s.z0 > z0 + e || fine) { here.push({ id: s.id, p: cuts(S) }); return; }
      const top = was || this.slice(i, z1 - e);
      low[i] = this.slice(i, z0 + e);
      if (same(top, low[i])) { here.push({ id: s.id, p: [low[i] = top] }); return; }
      here.push({ id: s.id, p: cuts(alike(top, low[i]) ? 4 : S) });
    });
    // a gap or film inside the row that neither end shows: the material at the cells' middle (ids) tells
    const again = () => { this.last = null; this.layer(k, true); };
    const N = Math.max(1, ...here.map(q => q.p.length));
    if (N === 1 && this.last && this.last.here.length === here.length && here.every((q, i) => q.id === this.last.here[i].id && same(q.p[0], this.last.here[i].p[0]))) {   // straight down from the row above
      const d = (k - this.last.k) * n, end = this.at.length;
      for (let c = k * n; c < k * n + n; c++) if (this.ids[c] !== this.ids[c - d]) { again(); return; }
      for (let a = this.last.a; a < this.last.b; a++) if (this.code[a] !== this.ids[this.at[a] + d]) { this.at.push(this.at[a] + d); this.code.push(this.code[a]); }
      this.last = { here, k, a: end, b: this.at.length };
      return;
    }
    const cov = [], sl = Array.from({ length: N }, (_, s) => here.map(q => ({ id: q.id, polys: q.p[Math.floor(s * q.p.length / N)] })));
    sl.forEach((x, i) => cov.push(i && x.every((v, r) => v.polys === sl[i - 1][r].polys) ? cov[i - 1] : this.cover(x)));
    if (N === 1) for (let c = 0; c < n; c++) {
      const m = this.ids[k * n + c];
      let v = 0;
      if (m) v = cov[0][(m - 1) * n + c]; else { v = 1; for (let q = 0; q < nm; q++) v -= cov[0][q * n + c]; }
      if (v < 0.01) { again(); return; }
    }
    const a0 = this.at.length, p = new Float64Array(nm + 1), q = new Array(nm + 1);
    for (let c = 0; c < n; c++) {
      let sum = 0, max = 0;
      for (let m = 1; m <= nm; m++) {
        let v = 0;
        for (let s = 0; s < N; s++) v += cov[s][(m - 1) * n + c];
        sum += (p[m] = v / N); max = Math.max(max, p[m]);
      }
      if (sum < 1e-4 || max > 1 - 1e-4) { q.fill(0); q[sum < 1e-4 ? 0 : p.indexOf(max)] = Q; this.put(k * n + c, q, 0); continue; }
      if (sum > 1) for (let m = 1; m <= nm; m++) p[m] /= sum;
      p[0] = Math.max(0, 1 - sum);
      // in 16ths: the empty part first, so that two solids never leave a gap; what rounding leaves goes to the largest remainders
      const r = v => Math.floor(v + 1e-6);
      q[0] = r(p[0] * Q + 0.5);
      const solid = Q - q[0], tot = Math.min(1, sum), rem = [];
      let left = solid;
      for (let m = 1; m <= nm; m++) { const v = p[m] / tot * solid; q[m] = r(v); left -= q[m]; rem.push([Math.round((v - q[m]) * 1e4), m]); }
      rem.sort((a, b) => b[0] - a[0] || a[1] - b[1]);
      for (let i = 0; i < left; i++) q[rem[i][1]]++;
      let all = 0, up = 0;
      for (let m = 1; m <= nm; m++) if (p[m] > 0) {
        all += p[m] * (1 - p[m]);
        for (let s = 0; s < N; s++) up += (cov[s][(m - 1) * n + c] - p[m]) ** 2 / N;
      }
      this.put(k * n + c, q, Math.min(4, Math.round(4 * up / all - 1e-6)));
    }
    this.last = N === 1 ? { here, k, a: a0, b: this.at.length } : null;
  }

  result() { return { at: Uint32Array.from(this.at), code: Uint16Array.from(this.code), rows: this.rows }; }
}

const b64 = a => { const u = new Uint8Array(a.buffer, a.byteOffset, a.byteLength); let s = ''; for (let i = 0; i < u.length; i += 0x8000) s += String.fromCharCode.apply(null, u.subarray(i, i + 0x8000)); return btoa(s); };
export const mixFile = m => (m?.at.length ? { mix: { at: b64(m.at), code: b64(m.code), rows: m.rows } } : {});

// The defect as the cells have it: how thick it is, in cells, where it is thickest. At each changed cell the changed shares are added up along
// x, y and z as far as the change goes on; the shortest of the three is the thickness there.
// { cells, axis 'x' | 'y' | 'z', nm, empty: a void is in it, seen: cells whose middle changed (what the heat gets, and the light but for the height of flat films) } or null when nothing changed
export function defectSize(A, B) {
  const { nx, ny, nz } = A, n = nx * ny * nz, names = [...new Set([...A.mats, ...B.mats])];
  if (B.nx !== nx || B.ny !== ny || B.nz !== nz) return null;
  const codes = g => {
    const c = Uint16Array.from(g.ids), m = g.mix, to = g.mats.map(q => names.indexOf(q));
    m?.at.forEach((q, i) => { c[q] = m.code[i]; });
    const row = r => { const o = new Float32Array(names.length + 1); o[0] = r[0] / Q; to.forEach((q, i) => { o[q + 1] += r[i + 1] / Q; }); return o; };
    const pure = Array.from({ length: g.mats.length + 1 }, (_, i) => row(Array.from({ length: g.mats.length + 1 }, (_, q) => (q === i ? Q : 0))));
    return [c, [...pure, ...(m?.rows || []).map(row)]];
  };
  const [a, ra] = codes(A), [b, rb] = codes(B), d = new Float32Array(n), memo = new Map(), list = [];
  let empty = false, seen = 0;
  for (let q = 0; q < n; q++) {
    if (A.mats[A.ids[q] - 1] !== B.mats[B.ids[q] - 1]) seen++;
    const key = a[q] * 65536 + b[q];
    if (!memo.has(key)) { const x = ra[a[q]], y = rb[b[q]]; memo.set(key, [x.reduce((t, v, i) => t + Math.abs(v - y[i]) / 2, 0), Math.abs(x[0] - y[0]) > 0.1]); }
    const [v, e] = memo.get(key);
    if (v > 1e-6) { d[q] = v; list.push(q); empty ||= e; }
  }
  if (!list.length) return null;
  const thin = new Float32Array(n).fill(Infinity), axis = new Uint8Array(n);
  [[1, nx, q => q % nx], [nx, ny, q => Math.floor(q / nx) % ny], [nx * ny, nz, q => Math.floor(q / nx / ny)]].forEach(([step, len, at], ax) => {
    for (const q of list) {
      if (at(q) && d[q - step]) continue;                                                                     // not the first cell of its run
      let sum = 0, k = 0;
      for (; at(q) + k < len && d[q + k * step]; k++) sum += d[q + k * step];
      for (let i = 0; i < k; i++) if (sum < thin[q + i * step] - 1e-3) { thin[q + i * step] = sum; axis[q + i * step] = ax; }
    }
  });
  let best = list[0];
  for (const q of list) if (thin[q] > thin[best]) best = q;
  const ax = axis[best];
  return { cells: thin[best], axis: 'xyz'[ax], nm: thin[best] * [A.hx, A.hy, A.hz][ax], empty, seen };
}
