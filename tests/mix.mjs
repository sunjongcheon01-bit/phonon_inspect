// web/mix.js on shapes with known contents: a ball, a tilted wall and flat layers. stdin { n, kind } list -> the vox parts.
import { Mixer, mixFile, defectSize } from '../web/mix.js';
const jobs = JSON.parse(await new Promise(r => { let s = ''; process.stdin.on('data', d => { s += d; }).on('end', () => r(s)); }));
const box = (x0, x1, y0, y1) => [[x0, y0], [x1, y0], [x1, y1], [x0, y1]];
const made = [];
console.log(JSON.stringify(jobs.map(({ kind, nx, ny, nz, h, hz = h, a, c, tops, x0 = 0, y0 = 0, vs, filled }) => {
  const W = nx * h, D = ny * h, zTop = nz * hz, area = box(0, W, 0, D);
  const slice = z => {
    if (kind === 'layers') return [{ id: tops.findIndex(t => zTop - z < t) + 1, polys: [area] }];          // tops: depth of each layer's lower side
    if (kind === 'wall') { const x = a + (zTop - z) * c; return [{ id: 1, polys: [box(0, x, 0, D)] }, { id: 2, polys: [box(x, W, 0, D)] }]; }
    if (kind === 'post') {                                                                                    // a post of radius a and height c on a floor, the space around it empty (nm 2) or filled
      const disc = Array.from({ length: 720 }, (_, i) => [W / 2 + a * Math.cos((i + 0.5) * Math.PI / 360), D / 2 + a * Math.sin((i + 0.5) * Math.PI / 360)]);
      return zTop - z > c ? [{ id: 2, polys: [area] }] : [{ id: 1, polys: [disc] }, ...(filled ? [{ id: 3, polys: [area, disc] }] : [])];
    }
    if (kind === 'gap') return Math.abs(zTop - z - c) < a ? [] : [{ id: 1, polys: [area] }];                 // a gap in one solid, 2 a thick, at depth c
    const r2 = a * a - (z - zTop + c) ** 2;                                                                    // ball of radius a, its middle at depth c
    return [{ id: 1, polys: r2 > 0 ? [area, Array.from({ length: 720 }, (_, i) => [W / 2 + Math.sqrt(r2) * Math.cos(i * Math.PI / 360), D / 2 + Math.sqrt(r2) * Math.sin(i * Math.PI / 360)])] : [area] }];
  };
  const nm = kind === 'layers' ? tops.length : kind === 'post' ? (filled ? 3 : 2) : kind === 'wall' ? 2 : 1, ids = new Uint8Array(nx * ny * nz);
  const inside = (pl, x, y) => { let f = false; for (let i = 0, j = pl.length - 1; i < pl.length; j = i++) if ((pl[i][1] > y) !== (pl[j][1] > y) && x < pl[i][0] + (y - pl[i][1]) * (pl[j][0] - pl[i][0]) / (pl[j][1] - pl[i][1])) f = !f; return f; };
  const m = new Mixer({ nx, ny, nz, hx: h, hy: h, hz, zTop, x0, y0, W, D, nm, ids, 
    solids: Array.from({ length: nm }, (_, i) => ({ id: i + 1, 
      z0: kind === 'layers' ? zTop - tops[i] : kind === 'post' && i !== 1 ? zTop - c : 0, z1: kind === 'layers' && i ? zTop - tops[i - 1] : kind === 'post' && i === 1 ? zTop - c : zTop })),
    slice: (i, z) => slice(z).find(q => q.id === i + 1)?.polys || [] });
  for (let k = 0; k < nz; k++) {
    for (const { id, polys } of slice(zTop - (k + 0.5) * hz)) for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) {
      const x = (x0 + (i + 0.5) * h) % W, y = (y0 + (j + 0.5) * h) % D;
      if (polys.filter(p => inside(p, x, y)).length % 2) ids[(k * ny + j) * nx + i] = id;
    }
    m.layer(k);
  }
  made.push({ nx, ny, nz, hx: h, hy: h, hz, mats: Array.from({ length: nm }, (_, i) => 'm' + i), ids, mix: m.result() });
  return { size: made.length > 1 && vs != null ? defectSize(made[vs], made[made.length - 1]) : null, nx, ny, nz, hx: h, hy: h, hz, nm, ids: Buffer.from(ids).toString('base64'), ...mixFile(m.result()) };
})));
