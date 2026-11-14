// Saving results: CSV text files (with a BOM so Excel reads Korean headers) and animated GIFs (own GIF89a encoder,
// 256-colour palette: the diverging colour map, the void grey and a grey ramp for the frame, ticks and labels).
import { h } from '/optic/web/core/util.js';
import { cmaps } from '/optic/web/ui/plot.js';
import { niceTicks } from './axes.js';
import { encodeGIF } from './gif.js';

export const fileBase = app => (app.P.name || 'phonon').replace(/[\\/:*?"<>|\s]+/g, '_');
export function download(name, data, type = 'text/csv;charset=utf-8') {
  const blob = data instanceof Blob ? data : new Blob([data], { type });
  const a = h('a', { href: URL.createObjectURL(blob), download: name });
  document.body.append(a); a.click(); a.remove();
  setTimeout(() => URL.revokeObjectURL(a.href), 4000);
}
const num = v => (v == null || !Number.isFinite(+v) ? '' : +(+v).toPrecision(7));
// columns: [[header, array], ...] (arrays may differ in length)
export function csvColumns(cols) {
  const n = Math.max(...cols.map(c => c[1].length));
  const lines = [cols.map(c => c[0]).join(',')];
  for (let i = 0; i < n; i++) lines.push(cols.map(c => num(c[1][i])).join(','));
  return '﻿' + lines.join('\r\n');
}
// matrix with a corner label, column values (first row) and row values (first column); get(r, c)
export function csvMatrix(corner, colVals, rowVals, get) {
  const lines = [[corner, ...colVals.map(num)].join(',')];
  for (let r = 0; r < rowVals.length; r++) {
    const row = [num(rowVals[r])];
    for (let c = 0; c < colVals.length; c++) row.push(num(get(r, c)));
    lines.push(row.join(','));
  }
  return '﻿' + lines.join('\r\n');
}
export const dlButton = (label, title, fn) => h('button', { class: 'ghost', style: 'padding:2px 10px', title, onclick: () => { try { fn(); } catch (e) { console.error(e); alert('저장하지 못했습니다: ' + e.message); } } }, label);

// --- GIF ----------------------------------------------------------------------------------------------------------
const NC = 200, VOID = NC, GREY0 = NC + 1, NGREY = 256 - GREY0;
function palette() {
  const p = [];
  for (let i = 0; i < NC; i++) p.push(cmaps.div(i / (NC - 1)).map(Math.round));
  p.push([70, 70, 70]);
  for (let i = 0; i < NGREY; i++) { const v = Math.round(255 * i / (NGREY - 1)); p.push([v, v, v]); }
  return p;
}
// Animated GIF of map frames with axes. opts: { nf, rows, cols, val(f, k, i) in [-1, 1] or null (void), x: { lo, hi,
// label }, y: { lo, hi, label }, title(f), legend, imgW, imgH, delayCs }
export function mapGIF(o) {
  const pal = palette(), L = 56, R = 14, T = 44, B = 40;
  const W = L + o.imgW + R, H = T + o.imgH + B;
  const cv = document.createElement('canvas'); cv.width = W; cv.height = H;
  const g = cv.getContext('2d');
  const small = document.createElement('canvas'); small.width = o.cols; small.height = o.rows;
  const sg = small.getContext('2d'), img = sg.createImageData(o.cols, o.rows);
  const cache = new Map();
  const nearest = (r, gg, bb) => {
    const key = (r << 16) | (gg << 8) | bb;
    let v = cache.get(key);
    if (v === undefined) {
      let best = 1e9;
      for (let i = 0; i < 256; i++) { const p = pal[i], d = (p[0] - r) ** 2 + (p[1] - gg) ** 2 + (p[2] - bb) ** 2; if (d < best) { best = d; v = i; } }
      cache.set(key, v);
    }
    return v;
  };
  const frames = [];
  for (let f = 0; f < o.nf; f++) {
    for (let k = 0; k < o.rows; k++) for (let i = 0; i < o.cols; i++) {
      const v = o.val(f, k, i), q = 4 * (k * o.cols + i);
      const c = v == null ? pal[VOID] : pal[Math.max(0, Math.min(NC - 1, Math.round((v + 1) / 2 * (NC - 1))))];
      img.data[q] = c[0]; img.data[q + 1] = c[1]; img.data[q + 2] = c[2]; img.data[q + 3] = 255;
    }
    sg.putImageData(img, 0, 0);
    g.fillStyle = '#fff'; g.fillRect(0, 0, W, H);
    g.imageSmoothingEnabled = false;
    g.drawImage(small, L, T, o.imgW, o.imgH);
    g.strokeStyle = '#888'; g.strokeRect(L - 0.5, T - 0.5, o.imgW + 1, o.imgH + 1);
    g.fillStyle = '#333'; g.font = '11px sans-serif';
    const X = v => L + (v - o.x.lo) / (o.x.hi - o.x.lo) * o.imgW, Y = v => T + (v - o.y.lo) / (o.y.hi - o.y.lo) * o.imgH;
    g.textAlign = 'center'; g.textBaseline = 'top';
    for (const v of niceTicks(o.x.lo, o.x.hi, Math.max(2, Math.round(o.imgW / 70)))) { g.fillRect(Math.round(X(v)), T + o.imgH, 1, 4); g.fillText(String(+v.toPrecision(4)), X(v), T + o.imgH + 6); }
    g.fillText(o.x.label, L + o.imgW / 2, H - 16);
    g.textAlign = 'right'; g.textBaseline = 'middle';
    for (const v of niceTicks(o.y.lo, o.y.hi, Math.max(2, Math.round(o.imgH / 45)))) { g.fillRect(L - 4, Math.round(Y(v)), 4, 1); g.fillText(String(+v.toPrecision(4)), L - 6, Y(v)); }
    g.save(); g.translate(12, T + o.imgH / 2); g.rotate(-Math.PI / 2); g.textAlign = 'center'; g.fillText(o.y.label, 0, 0); g.restore();
    g.textAlign = 'left'; g.textBaseline = 'top'; g.font = 'bold 12px sans-serif';
    g.fillText(o.title(f), 8, 6);
    if (o.legend) { g.font = '10px sans-serif'; g.fillStyle = '#555'; g.fillText(o.legend, 8, 24); }
    const d = g.getImageData(0, 0, W, H).data, px = new Uint8Array(W * H);
    for (let p = 0, q = 0; p < px.length; p++, q += 4) px[p] = nearest(d[q], d[q + 1], d[q + 2]);
    frames.push(px);
  }
  return new Blob([encodeGIF(frames, W, H, pal, o.delayCs || 9)], { type: 'image/gif' });
}
