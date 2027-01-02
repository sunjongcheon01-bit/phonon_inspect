// Cell Stack Studio project -> voxel grid for the acoustic engine.
//
// The geometry is built with the Studio process-step engine as copied into optic_RCWA_inspect (web/geom/studio.js,
// build.js, defects.js) and its vendored manifold-3d WASM, so a project builds exactly as in Studio / the optical app.
// Those files are only imported, never modified. Each grid z-plane is sliced with manifold and the polygons are
// filled on a W x D pixel grid (pixel centres, even-odd) in plain JS (no canvas, runs in Node).
//
// Usage:
//   node studio/studio2vox.mjs --project my.json [--case <name|index|none>] [--dx 5] [--dz 5] --out out/x.vox.json
//   node studio/studio2vox.mjs --template chh [--set P=160,NX=2] --out out/chh.vox.json
// Env OPTIC_REPO overrides the optical repo path (default: this repository's vendor/optic copy).
import fs from 'node:fs';
import path from 'node:path';
import { pathToFileURL, fileURLToPath } from 'node:url';

// util.js (imported by build.js) patches Element.prototype at load; give it a stand-in.
globalThis.Element ??= class {};

const args = Object.fromEntries(process.argv.slice(2).reduce((a, x, i, all) => {
  if (x.startsWith('--')) a.push([x.slice(2), all[i + 1] && !all[i + 1].startsWith('--') ? all[i + 1] : true]);
  return a;
}, []));
// same search as phonon/paths.py: OPTIC_REPO, vendor/optic, a sibling folder (also -main / -master), C:/Github
const REPO = (() => {
  const here = path.dirname(path.dirname(fileURLToPath(import.meta.url))), parent = path.dirname(here);
  const cands = [process.env.OPTIC_REPO, path.join(here, 'vendor', 'optic'), ...['optic_RCWA_inspect', 'optic_RCWA_inspect-main', 'optic_RCWA_inspect-master'].map(n => path.join(parent, n)), 'C:/Github/optic_RCWA_inspect'];
  return cands.find(p => p && fs.existsSync(path.join(p, 'web', 'geom'))) || cands.find(Boolean);
})();
const imp = p => import(pathToFileURL(path.join(REPO, p)).href);

const { default: ManifoldModule } = await imp('vendor/manifold/manifold.js');
const studio = await imp('web/geom/studio.js');
const { buildProject } = await imp('web/geom/build.js');
const wasm = await ManifoldModule({ locateFile: f => path.join(REPO, 'vendor/manifold', f) });
wasm.setup();
studio.initManifold(wasm);

// ---------- project ----------
let P;
if (args.project) P = JSON.parse(fs.readFileSync(args.project, 'utf8'));
else if (args.template) {
  const { ARRAY_TEMPLATES } = await imp('web/geom/templates.js');
  const t = ARRAY_TEMPLATES[args.template];
  if (!t) throw new Error(`template ${args.template}? available: ${Object.keys(ARRAY_TEMPLATES).join(', ')}`);
  P = t.make();
} else throw new Error('--project <file> or --template <name>');
if (args.set) for (const kv of String(args.set).split(',')) {
  const [n, v] = kv.split('=');
  const x = P.vars.find(q => q.n === n.trim());
  if (x) x.v = v.trim(); else P.vars.push({ id: 'set_' + n, n: n.trim(), v: v.trim() });
}
P.steps.forEach((s, i) => { s.id ??= 's' + i; });

let items = [];
const cases = P.defects?.cases || [];
if (args.case && args.case !== 'none') {
  const c = cases.find(c => c.name === args.case || c.id === args.case) || cases[+args.case];
  if (!c) throw new Error(`defect case ${args.case}? available: ${cases.map((c, i) => `${i}:${c.name}`).join(', ')}`);
  items = c.items;
} else if (!args.case && P.defects?.active) {
  items = (cases.find(c => c.id === P.defects.active) || cases[0])?.items || [];
}

const t0 = Date.now();
const b = await buildProject(P, items);
const errs = Object.entries(b.errors);
if (errs.length) { console.error('build errors, nothing written:', errs); process.exit(1); }
const N = P.steps.length;
const st = b.def ? b.def.states[N - 1] : b.ref[N - 1];
console.error(`built ${N} steps${b.def ? ' + defect case' : ''} in ${((Date.now() - t0) / 1000).toFixed(1)} s; ` +
  `W=${b.W} D=${b.D} z=[${st.bottom.toFixed(1)}, ${st.top.toFixed(1)}], ${st.solids.length} solids`);

// ---------- voxelize ----------
const dx = +(args.dx || 5), dz = +(args.dz || dx);
const W = b.W, D = b.D;
const nx = Math.max(1, Math.round(W / dx)), ny = Math.max(1, Math.round(D / dx));
const hx = W / nx, hy = D / ny;
const zTop = st.top, zBot = st.bottom;
const nz = Math.max(1, Math.round((zTop - zBot) / dz));
const hz = (zTop - zBot) / nz;
const mats = [...new Set(st.solids.map(s => s.mat))];
const ids = new Uint8Array(nx * ny * nz);                 // [(k * ny + j) * nx + i], k = 0 at the top
const boxes = st.solids.map(s => s.m.boundingBox());

const polysOf = cs => cs.toPolygons().map(pl => pl.map(pt => (Array.isArray(pt) ? pt : [pt.x ?? pt[0], pt.y ?? pt[1]])));
function fill(polys, plane, id) {
  for (let j = 0; j < ny; j++) {
    const y = (j + 0.5) * hy, xs = [];
    for (const pl of polys) for (let a = 0, n = pl.length; a < n; a++) {
      const [x1, y1] = pl[a], [x2, y2] = pl[(a + 1) % n];
      if ((y1 <= y) !== (y2 <= y)) xs.push(x1 + (y - y1) * (x2 - x1) / (y2 - y1));
    }
    xs.sort((p, q) => p - q);
    for (let q = 0; q + 1 < xs.length; q += 2) {
      const i0 = Math.max(0, Math.ceil(xs[q] / hx - 0.5)), i1 = Math.min(nx - 1, Math.floor(xs[q + 1] / hx - 0.5));
      for (let i = i0; i <= i1; i++) plane[j * nx + i] = id;
    }
  }
}
const { Mixer, mixFile, DOWN } = await import(pathToFileURL(path.join(path.dirname(path.dirname(fileURLToPath(import.meta.url))), 'web', 'mix.js')).href);
for (let k = 0; k < nz; k++) {
  const z = zTop - (k + 0.5 + DOWN) * hz, plane = ids.subarray(k * nx * ny, (k + 1) * nx * ny);
  st.solids.forEach((s, q) => {
    if (z <= boxes[q].min[2] || z >= boxes[q].max[2]) return;
    const cs = s.m.slice(z), polys = polysOf(cs); cs.delete();
    if (polys.length) fill(polys, plane, mats.indexOf(s.mat) + 1);
  });
}
// boundaries through the cells (web/mix.js)
const mixer = new Mixer({ nx, ny, nz, hx, hy, hz, zTop, x0: 0, y0: 0, W, D, nm: mats.length, ids,
  solids: st.solids.map((s, i) => ({ id: mats.indexOf(s.mat) + 1, z0: boxes[i].min[2], z1: boxes[i].max[2] })),
  slice: (i, z) => { const cs = st.solids[i].m.slice(z), polys = polysOf(cs); cs.delete(); return polys; } });
const tm = Date.now();
for (let k = 0; k < nz; k++) mixer.layer(k);
console.error(`boundaries through ${mixer.at.length} voxels, ${mixer.rows.length} kinds (${((Date.now() - tm) / 1000).toFixed(1)} s)`);
const out = {
  format: 'phonon_inspect.vox/1', source: args.project || `template:${args.template}`, name: P.name,
  defectCase: items.length ? items.map(d => d.kind).join(',') : null,
  W, D, nx, ny, nz, hx, hy, hz, zTop, zBot, mats,          // ids: 0 = void, m = mats[m-1]
  ids: Buffer.from(ids).toString('base64'), ...mixFile(mixer.result()),
};
const o = args.out || 'out/studio.vox.json';
fs.mkdirSync(path.dirname(o), { recursive: true });
fs.writeFileSync(o, JSON.stringify(out));
console.error(`voxels ${nx} x ${ny} x ${nz} (h = ${hx.toFixed(2)}, ${hy.toFixed(2)}, ${hz.toFixed(2)} nm), mats ${mats.join(',')} -> ${o} ` +
  `(${((Date.now() - t0) / 1000).toFixed(1)} s)`);
process.exit(0);   // util.js keeps a MessageChannel open, which would hold Node alive
