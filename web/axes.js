// Axes around image canvases (ticks, labels, optional dotted overlays), a top secondary axis and overlays for
// optic's lineChart, and the f-k (direction) split of a depth x time map.
import { h } from '/optic/web/core/util.js';
import { fft1 } from '/optic/web/core/fft.js';

const NS = 'http://www.w3.org/2000/svg';
const sv = (tag, attrs = {}, text) => { const e = document.createElementNS(NS, tag); for (const [k, v] of Object.entries(attrs)) e.setAttribute(k, v); if (text != null) e.textContent = text; return e; };

export function niceTicks(lo, hi, n = 5) {
  const span = hi - lo || 1, step0 = span / n, p = Math.pow(10, Math.floor(Math.log10(step0)));
  const step = [1, 2, 2.5, 5, 10].map(k => k * p).find(s => span / s <= n) || 10 * p;
  const out = [];
  for (let v = Math.ceil(lo / step - 1e-9) * step; v <= hi + step * 1e-9; v += step) out.push(+v.toPrecision(12));
  return out;
}
const fmt = v => (Math.abs(v) >= 1e4 ? v.toExponential(0) : +v.toPrecision(4) + '');

// canvas (already drawn, any pixel size) shown at cssW x cssH with axes. x: { lo, hi, label }, y: { lo, hi, label }
// (y.lo at the top). overlay(svg, X, Y) draws extra marks in data coordinates. Returns the wrapper element.
export function framed(canvas, { cssW, cssH, x, y, overlay, ticks = 5 }) {
  const L = 48, B = 34, T = 6, R = 8;
  canvas.style.cssText += `;position:absolute;left:${L}px;top:${T}px;width:${cssW}px;height:${cssH}px;image-rendering:pixelated;border:1px solid var(--line);border-radius:3px;box-sizing:border-box`;
  const W = L + cssW + R, H = T + cssH + B;
  const svg = sv('svg', { width: W, height: H, style: 'position:absolute;left:0;top:0;pointer-events:none;overflow:visible' });
  const X = v => L + (v - x.lo) / (x.hi - x.lo || 1) * cssW, Y = v => T + (v - y.lo) / (y.hi - y.lo || 1) * cssH;
  const ink = 'var(--muted, #888)';
  for (const v of niceTicks(Math.min(x.lo, x.hi), Math.max(x.lo, x.hi), Math.max(2, Math.round(cssW / 70)))) {
    svg.append(sv('line', { x1: X(v), x2: X(v), y1: T + cssH, y2: T + cssH + 4, stroke: ink }));
    svg.append(sv('text', { x: X(v), y: T + cssH + 15, 'text-anchor': 'middle', 'font-size': 10, fill: ink }, fmt(v)));
  }
  for (const v of niceTicks(Math.min(y.lo, y.hi), Math.max(y.lo, y.hi), Math.max(2, Math.round(cssH / 45)))) {
    svg.append(sv('line', { x1: L - 4, x2: L, y1: Y(v), y2: Y(v), stroke: ink }));
    svg.append(sv('text', { x: L - 6, y: Y(v) + 3, 'text-anchor': 'end', 'font-size': 10, fill: ink }, fmt(v)));
  }
  if (x.label) svg.append(sv('text', { x: L + cssW / 2, y: H - 3, 'text-anchor': 'middle', 'font-size': 11, fill: ink }, x.label));
  if (y.label) { const t = sv('text', { x: 0, y: 0, 'text-anchor': 'middle', 'font-size': 11, fill: ink, transform: `translate(11 ${T + cssH / 2}) rotate(-90)` }, y.label); svg.append(t); }
  if (overlay) {
    const g = sv('g', { 'clip-path': 'none' });
    overlay(g, X, Y, { L, T, cssW, cssH });
    svg.append(g);
  }
  return h('div', { style: `position:relative;width:${W}px;height:${H}px;flex:none` }, canvas, svg);
}

// dotted horizontal line with a label (overlay helper)
export function hline(g, X, Y, x0, x1, yv, label, color = '#e8a33a') {
  g.append(sv('line', { x1: X(x0), x2: X(x1), y1: Y(yv), y2: Y(yv), stroke: color, 'stroke-width': 1.2, 'stroke-dasharray': '4 3' }));
  if (label) g.append(sv('text', { x: X(x1) - 3, y: Y(yv) - 3, 'text-anchor': 'end', 'font-size': 10, fill: color, style: 'paint-order:stroke;stroke:var(--surface,#fff);stroke-width:3px' }, label));
}
export function polyline(g, pts, color = '#22b07d', label) {
  if (pts.length < 2) return;
  g.append(sv('polyline', { points: pts.map(p => p.join(',')).join(' '), fill: 'none', stroke: color, 'stroke-width': 1.3, 'stroke-dasharray': '5 3' }));
  if (label) { const [lx, ly] = pts[pts.length - 1]; g.append(sv('text', { x: lx + 3, y: ly + 11, 'font-size': 10, fill: color, style: 'paint-order:stroke;stroke:var(--surface,#fff);stroke-width:3px' }, label)); }
}

// Overlay on an optic lineChart (wrap returned by lineChart): vertical dotted lines at data x and an optional top
// axis whose tick labels map data x -> another quantity. lineChart margins: l 52, r 12, t 10, b 34.
export function chartOverlay(wrap, { x0, x1, vlines = [], topAxis = null }) {
  const cv = wrap.querySelector('canvas');
  wrap.style.position = 'relative';
  const svg = sv('svg', { style: 'position:absolute;left:0;pointer-events:none;overflow:visible' });
  wrap.append(svg);
  // room for the top axis right above the plot (below the legend chips, which lineChart puts first)
  if (topAxis) cv.before(Object.assign(document.createElement('div'), { style: 'height:30px' }));
  const draw = () => {
    const w = cv.clientWidth, H = cv.clientHeight, top = cv.offsetTop;
    if (!w) return;
    svg.setAttribute('width', w); svg.setAttribute('height', H + top);
    svg.style.top = '0px';
    svg.replaceChildren();
    const X = v => 52 + (v - x0) / (x1 - x0 || 1) * (w - 64);
    for (const l of vlines) {
      if (l.x < x0 || l.x > x1) continue;
      svg.append(sv('line', { x1: X(l.x), x2: X(l.x), y1: top + 10, y2: top + H - 34, stroke: l.color || '#e8a33a', 'stroke-width': 1.2, 'stroke-dasharray': '4 3' }));
      if (l.label) svg.append(sv('text', { x: X(l.x) + 3, y: top + 20, 'font-size': 10, fill: l.color || '#e8a33a', style: 'paint-order:stroke;stroke:var(--surface,#fff);stroke-width:3px' }, l.label));
    }
    if (topAxis) {
      const ink = 'var(--muted, #888)', yb = top - 4;
      svg.append(sv('line', { x1: 52, x2: w - 12, y1: yb, y2: yb, stroke: ink }));
      for (const tk of topAxis.ticks) {
        const xv = topAxis.toX(tk);
        if (xv == null || xv < x0 || xv > x1) continue;
        svg.append(sv('line', { x1: X(xv), x2: X(xv), y1: yb - 4, y2: yb, stroke: ink }));
        svg.append(sv('text', { x: X(xv), y: yb - 7, 'text-anchor': 'middle', 'font-size': 10, fill: ink }, fmt(tk)));
      }
      svg.append(sv('text', { x: w - 12, y: yb - 18, 'text-anchor': 'end', 'font-size': 10, fill: ink }, topAxis.label));
    }
  };
  requestAnimationFrame(draw);
  new ResizeObserver(draw).observe(cv);
  return wrap;
}

// Direction split of a depth x time map a[t * nz + z] (z downwards): returns { down, up } (static part dropped).
// With a forward FFT over both axes, a wave moving down (z grows with t) lies where sign(omega) != sign(k).
export function fkSplit(a, nt, nz) {
  const p2 = n => 1 << Math.ceil(Math.log2(Math.max(2, n)));
  const Nt = p2(nt), Nz = p2(nz), re = new Float64Array(Nt * Nz), im = new Float64Array(Nt * Nz);
  for (let t = 0; t < nt; t++) for (let z = 0; z < nz; z++) re[t * Nz + z] = a[t * nz + z];
  for (let t = 0; t < Nt; t++) fft1(re, im, -1, t * Nz, 1, Nz);
  for (let z = 0; z < Nz; z++) fft1(re, im, -1, z, Nz, Nt);
  const out = {};
  for (const dir of ['down', 'up']) {
    const r2 = new Float64Array(Nt * Nz), i2 = new Float64Array(Nt * Nz);
    for (let t = 0; t < Nt; t++) {
      const w = t < Nt / 2 ? t : t - Nt;
      for (let z = 0; z < Nz; z++) {
        const k = z < Nz / 2 ? z : z - Nz, q = t * Nz + z;
        let f = 0;
        if (w !== 0) f = k === 0 ? 0.5 : ((w * k < 0) === (dir === 'down') ? 1 : 0);
        r2[q] = re[q] * f; i2[q] = im[q] * f;
      }
    }
    for (let z = 0; z < Nz; z++) fft1(r2, i2, 1, z, Nz, Nt);
    for (let t = 0; t < Nt; t++) fft1(r2, i2, 1, t * Nz, 1, Nz);
    const o = new Float32Array(nt * nz), s = 1 / (Nt * Nz);
    for (let t = 0; t < nt; t++) for (let z = 0; z < nz; z++) o[t * nz + z] = r2[t * Nz + z] * s;
    out[dir] = o;
  }
  return out;
}
