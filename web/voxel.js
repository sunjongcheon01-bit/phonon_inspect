// Voxel grid of a built Studio state for the acoustic engine (same rules as studio/studio2vox.mjs).
//
// The W x D drawn area is sliced with manifold at every grid z (cell centres, a hair lower: mix.js DOWN) and filled at pixel centres (even-odd).
// Calculation cell:
//   'area'  the whole W x D area, periodic (it must be whole periods; a Studio defect case is then one defect per
//           W x D supercell — e.g. W = D = 5 pitches for one unetched contact among 25)
//   'unit'  the smallest rectangular cell of the detected lattice, centred on the feature (fast; every hole the same)
// ids[(k * ny + j) * nx + i], k = 0 at the top, 0 = void, m = mats[m - 1].
import { slicePolys } from '/optic/web/model/cell.js';
import { tick } from '/optic/web/core/util.js';
import { Mixer, mixFile, DOWN } from './mix.js';

// Smallest lattice vectors along x and along y (for a rectangular periodic cell), or null.
export function rectCell(a1, a2) {
  const along = ax => {
    let best = null;
    for (let i = -8; i <= 8; i++) for (let j = -8; j <= 8; j++) {
      const v = [i * a1[0] + j * a2[0], i * a1[1] + j * a2[1]], L = Math.hypot(v[0], v[1]);
      if (L > 1e-9 && Math.abs(ax === 'x' ? v[1] : v[0]) < 1e-4 * L && (!best || L < best)) best = L;
    }
    return best;
  };
  const Lx = along('x'), Ly = along('y');
  return Lx && Ly ? { Lx, Ly } : null;
}

function fillPlane(polys, plane, nx, ny, hx, hy, x0, y0, W, D, id) {
  // pixel centres of the cell, wrapped into the drawn area; polygons are drawn on the area with periodic copies
  for (let j = 0; j < ny; j++) {
    let y = y0 + (j + 0.5) * hy;
    y -= D * Math.floor(y / D);
    const xs = [];
    for (const pl of polys) for (let a = 0, n = pl.length; a < n; a++) {
      const [x1, y1] = pl[a], [x2, y2] = pl[(a + 1) % n];
      if ((y1 <= y) !== (y2 <= y)) xs.push(x1 + (y - y1) * (x2 - x1) / (y2 - y1));
    }
    if (!xs.length) continue;
    xs.sort((p, q) => p - q);
    for (let i = 0; i < nx; i++) {
      let x = x0 + (i + 0.5) * hx;
      x -= W * Math.floor(x / W);
      let c = 0;
      for (const v of xs) { if (v < x) c++; else break; }
      if (c & 1) plane[j * nx + i] = id;
    }
  }
}

// state: built Studio state; region { x0, y0, Lx, Ly }; dx lateral, dz vertical (nm). win: optional depth window
// { from, to } in nm below the top surface (to 0 / null = down to the bottom): only that slab is voxelized and the grid
// gets over = from (the thickness above it, treated by the engine as a thick overlayer of the window's top material).
// Returns the grid.
export async function voxelize(state, W, D, region, dx, dz, progress, win) {
  const { x0, y0, Lx, Ly } = region;
  const nx = Math.max(1, Math.round(Lx / dx)), ny = Math.max(1, Math.round(Ly / dx));
  const hx = Lx / nx, hy = Ly / ny;
  const from = Math.max(0, +(win?.from || 0)), to = +(win?.to || 0);
  const zTop = state.top - from, zBot = to > from ? Math.max(state.bottom, state.top - to) : state.bottom;
  if (!(zTop > zBot)) throw new Error('시작 깊이가 구조의 두께보다 깊습니다. 셀 · 복셀 단계에서 시작 깊이를 줄여 주세요');
  const nz = Math.max(1, Math.round((zTop - zBot) / dz)), hz = (zTop - zBot) / nz;
  const mats = [...new Set(state.solids.map(s => s.mat))];
  const ids = new Uint8Array(nx * ny * nz);
  const mixer = new Mixer({ nx, ny, nz, hx, hy, hz, zTop, x0, y0, W, D, nm: mats.length, ids,
    solids: state.solids.map(s => { const b = s.m.boundingBox(); return { id: mats.indexOf(s.mat) + 1, z0: b.min[2], z1: b.max[2] }; }),
    slice: (i, z) => slicePolys({ solids: [state.solids[i]] }, z)[0]?.polys || [] });
  for (let k = 0; k < nz; k++) {
    const z = zTop - (k + 0.5 + DOWN) * hz, plane = ids.subarray(k * nx * ny, (k + 1) * nx * ny);
    for (const { mat, polys } of slicePolys(state, z)) fillPlane(polys, plane, nx, ny, hx, hy, x0, y0, W, D, mats.indexOf(mat) + 1);
    mixer.layer(k);
    if (k % 40 === 39) { progress?.(k / nz); await tick(); }
  }
  return { nx, ny, nz, hx, hy, hz, zTop, zBot, mats, ids, mix: mixer.result(), region, W, D, over: from, sTop: state.top };
}

// Thinnest film along z (not the bottom, and not the top row's when the grid is a depth window: it goes on above), per material.
export function thinFilms(g, minCells = 3) {
  const { nx, ny, nz, ids } = g, out = new Map();
  const step = Math.max(1, Math.floor(Math.min(nx, ny) / 8));
  for (let j = 0; j < ny; j += step) for (let i = 0; i < nx; i += step) {
    let k = 0;
    while (k < nz) {
      const id = ids[(k * ny + j) * nx + i];
      let k1 = k + 1;
      while (k1 < nz && ids[(k1 * ny + j) * nx + i] === id) k1++;
      if (id && (k > 0 || !(g.over > 0)) && k1 < nz && k1 - k < minCells) {
        const key = g.mats[id - 1];
        out.set(key, Math.min(out.get(key) ?? Infinity, (k1 - k) * g.hz));
      }
      k = k1;
    }
  }
  return out;
}

// Voxels across the narrowest pattern (a hole, a line, a wall): in each row, a material's width where it is widest, the shorter of along x and
// along y; the area repeats. Infinity: flat films only.
export function narrow(g) {
  if (!g) return Infinity;
  if (g._narrow) return g._narrow;
  const { nx, ny, nz, ids } = g, n = nx * ny, len = [new Uint16Array(n), new Uint16Array(n)];
  let out = Infinity, was = -1;
  const run = (o, step, count, res, base) => {
    let s = 0;
    while (s < count && ids[o + s * step] === ids[o + ((s + count - 1) % count) * step]) s++;
    if (s === count) { for (let i = 0; i < count; i++) res[base + i * step] = 65535; return; }
    for (let i = 0; i < count;) {
      let l = 1;
      while (i + l < count && ids[o + ((s + i + l) % count) * step] === ids[o + ((s + i) % count) * step]) l++;
      for (let q = 0; q < l; q++) res[base + ((s + i + q) % count) * step] = l;
      i += l;
    }
  };
  for (let k = 0; k < nz; k++) {
    const o = k * n;
    if (was >= 0) { let same = true; for (let q = 0; q < n && same; q++) same = ids[o + q] === ids[was + q]; if (same) continue; }
    was = o;
    for (let j = 0; j < ny; j++) run(o + j * nx, 1, nx, len[0], j * nx);
    for (let i = 0; i < nx; i++) run(o + i, nx, ny, len[1], i);
    const max = new Uint16Array(g.mats.length + 1);
    for (let q = 0; q < n; q++) max[ids[o + q]] = Math.max(max[ids[o + q]], Math.min(len[0][q], len[1][q]));
    for (const v of max) if (v && v < 65535) out = Math.min(out, v);
  }
  return (g._narrow = out);
}

// Base64 of the ids for the server (U-b) and the studio2vox file format.
export function voxFile(g, name) {
  let s = '';
  for (let i = 0; i < g.ids.length; i += 0x8000) s += String.fromCharCode.apply(null, g.ids.subarray(i, i + 0x8000));
  return { format: 'phonon_inspect.vox/1', source: 'web', name, W: g.region.Lx, D: g.region.Ly, nx: g.nx, ny: g.ny, nz: g.nz,
    hx: g.hx, hy: g.hy, hz: g.hz, zTop: g.zTop, zBot: g.zBot, over: g.over || 0, mats: g.mats, ids: btoa(s), ...mixFile(g.mix) };
}
