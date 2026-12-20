// Small canvas plotting helpers: line charts with hover, image/heatmap rendering with colormaps.
import { h } from '../core/util.js';

export const SERIES = ['#2a78d6', '#eb6834', '#1baf7a', '#eda100', '#e87ba4', '#008300', '#6250d6', '#e34948'];
const SEQ = ['#cde2fb', '#b7d3f6', '#9ec5f4', '#86b6ef', '#6da7ec', '#5598e7', '#3987e5', '#2a78d6', '#256abf', '#1c5cab', '#184f95', '#104281', '#0d366b'];
const css = v => getComputedStyle(document.documentElement).getPropertyValue(v).trim();
const hex = s => [1, 3, 5].map(i => parseInt(s.slice(i, i + 2), 16));
const lerp = (a, b, t) => a.map((v, i) => v + (b[i] - v) * t);
function ramp(stops, t) {
  t = (Number.isFinite(t) ? Math.min(1, Math.max(0, t)) : 0) * (stops.length - 1);   // NaN data must not break drawing
  const i = Math.min(stops.length - 2, Math.floor(t));
  return lerp(hex(stops[i]), hex(stops[i + 1]), t - i);
}
export const cmaps = {
  gray: t => { const v = 255 * Math.min(1, Math.max(0, t)); return [v, v, v]; },
  seq: t => ramp(SEQ, t),
  // diverging blue <-> gray <-> red (negative = blue)
  div: t => (t < 0.5 ? lerp(hex('#2a78d6'), hex('#d8d7d2'), Math.max(0, t) * 2) : lerp(hex('#d8d7d2'), hex('#d03b3b'), Math.min(1, (t - 0.5) * 2))),
  heat: t => ramp(['#fcfcfb', '#fde3c4', '#f7b178', '#eb6834', '#b8401a', '#6e2410'], t),
  // perceptual dark-to-bright map for field intensities (matplotlib inferno, sampled)
  inferno: t => ramp(['#000004', '#1b0c41', '#4a0c6b', '#781c6d', '#a52c60', '#cf4446', '#ed6925', '#fb9b06', '#f7d13d', '#fcffa4'], t),
};
export const cssColor = rgb => `rgb(${rgb.map(v => Math.round(v)).join(',')})`;

let tipEl = null;
export function tip(text, x, y) {
  if (!tipEl) { tipEl = h('div', { class: 'tip' }); document.body.append(tipEl); }
  if (text == null) { tipEl.hidden = true; return; }
  tipEl.hidden = false; tipEl.innerHTML = text;
  tipEl.style.left = (x + 14) + 'px'; tipEl.style.top = (y + 10) + 'px';
}

// Draws an n x n (or nx x ny) array into a canvas. range [lo, hi]; returns the canvas.
export function drawImage(canvas, data, nx, ny, cmap, range, opts = {}) {
  canvas.width = nx; canvas.height = ny;
  const g = canvas.getContext('2d'), img = g.createImageData(nx, ny);
  const [lo, hi] = range, f = cmaps[cmap] || cmaps.gray;
  for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) {
    const v = data[(opts.flipY ? ny - 1 - j : j) * nx + i];
    const c = f(hi > lo ? (v - lo) / (hi - lo) : 0.5), k = (j * nx + i) * 4;
    img.data[k] = c[0]; img.data[k + 1] = c[1]; img.data[k + 2] = c[2]; img.data[k + 3] = 255;
  }
  g.putImageData(img, 0, 0);
  if (opts.hover) {
    canvas.onmousemove = e => {
      const r = canvas.getBoundingClientRect();
      const i = Math.floor((e.clientX - r.left) / r.width * nx), j = Math.floor((e.clientY - r.top) / r.height * ny);
      if (i < 0 || j < 0 || i >= nx || j >= ny) return tip(null);
      tip(opts.hover(i, opts.flipY ? ny - 1 - j : j, data[(opts.flipY ? ny - 1 - j : j) * nx + i]), e.clientX, e.clientY);
    };
    canvas.onmouseleave = () => tip(null);
  }
  return canvas;
}

export function rangeOf(data, sym = false) {
  let lo = Infinity, hi = -Infinity;
  for (const v of data) { if (v < lo) lo = v; if (v > hi) hi = v; }
  if (sym) { const m = Math.max(Math.abs(lo), Math.abs(hi)) || 1; return [-m, m]; }
  return lo === hi ? [lo - 1, hi + 1] : [lo, hi];
}

function niceTicks(lo, hi, n = 5) {
  const span = hi - lo || 1, step0 = span / n, p = Math.pow(10, Math.floor(Math.log10(step0)));
  const step = [1, 2, 5, 10].map(k => k * p).find(s => span / s <= n) || 10 * p;
  const out = [];
  for (let v = Math.ceil(lo / step) * step; v <= hi + step * 1e-9; v += step) out.push(+v.toPrecision(12));
  return out;
}
const fmtTick = v => (Math.abs(v) >= 1e4 || (Math.abs(v) < 1e-2 && v !== 0) ? v.toExponential(0) : +v.toPrecision(4) + '');

// Line chart. series: [{ name, color, xs, ys, dash }]; opts: { width, height, xlabel, ylabel, logY, xRange, yRange, legend, vline, unitX, unitY,
// marks: [{ x, y, color, label }], xband: { x0, x1, color } (shaded x range) }
export function lineChart(series, opts = {}) {
  const W = opts.width || 520, H = opts.height || 220, dpr = devicePixelRatio || 1;
  const cv = h('canvas', { class: 'plot', style: `height:${H}px` });
  const wrap = h('div', {}, cv);
  const draw = () => {
    const w = cv.clientWidth || W;
    cv.width = w * dpr; cv.height = H * dpr;
    const g = cv.getContext('2d'); g.scale(dpr, dpr);
    const m = { l: 52, r: 12, t: 10, b: 34 };
    const tx = opts.logY ? v => Math.log10(Math.max(v, 1e-30)) : v => v;
    let xs = [], ys = [];
    const lx = opts.logX ? v => Math.log10(Math.max(v, 1e-30)) : v => v;      // logX: x axis in decades (x > 0)
    for (const s of series) { xs.push(...s.xs.filter(v => !opts.logX || v > 0).map(lx)); ys.push(...s.ys.filter(v => isFinite(v)).map(tx)); }
    const [x0, x1] = opts.xRange ? opts.xRange.map(lx) : [Math.min(...xs), Math.max(...xs)];
    let [y0, y1] = opts.yRange ? opts.yRange.map(tx) : [Math.min(...ys), Math.max(...ys)];
    if (!opts.yRange) { const pad = (y1 - y0) * 0.06 || 1; y0 -= opts.logY ? pad : (y0 > 0 && !opts.zeroFloor ? pad : 0); y1 += pad; if (opts.zeroFloor) y0 = Math.min(0, y0); }
    const X = v => m.l + (lx(v) - x0) / (x1 - x0 || 1) * (w - m.l - m.r), Y = v => m.t + (1 - (tx(v) - y0) / (y1 - y0 || 1)) * (H - m.t - m.b);
    const ink2 = css('--ink-2'), muted = css('--muted'), line = css('--line');
    g.font = '11px system-ui, sans-serif'; g.lineWidth = 1;
    const yt = opts.logY ? niceTicks(y0, y1).map(v => Math.pow(10, v)) : niceTicks(y0, y1);
    for (const v of yt) {
      if (!opts.logY || Math.abs(Math.log10(v) - Math.round(Math.log10(v))) < 1e-9) {
        g.strokeStyle = line; g.beginPath(); g.moveTo(m.l, Y(v)); g.lineTo(w - m.r, Y(v)); g.stroke();
        g.fillStyle = muted; g.textAlign = 'right'; g.textBaseline = 'middle'; g.fillText(opts.logY ? v.toExponential(0) : fmtTick(v), m.l - 6, Y(v));
      }
    }
    g.textAlign = 'center'; g.textBaseline = 'top';
    if (opts.logX) {
      for (let d = Math.ceil(x0 - 1e-9); d <= x1 + 1e-9; d++) {
        const v = Math.pow(10, d);
        g.strokeStyle = line; g.beginPath(); g.moveTo(X(v), m.t); g.lineTo(X(v), H - m.b); g.stroke();
        g.fillStyle = muted; g.fillText(fmtTick(v), X(v), H - m.b + 6);
      }
    } else for (const v of niceTicks(x0, x1, 6)) { g.fillStyle = muted; g.fillText(fmtTick(v), X(v), H - m.b + 6); }
    g.fillStyle = ink2;
    if (opts.xlabel) g.fillText(opts.xlabel, (m.l + w - m.r) / 2, H - 14);
    if (opts.ylabel) { g.save(); g.translate(12, (m.t + H - m.b) / 2); g.rotate(-Math.PI / 2); g.textBaseline = 'middle'; g.fillText(opts.ylabel, 0, 0); g.restore(); }
    if (opts.xband) { g.fillStyle = opts.xband.color || 'rgba(93,202,165,.22)'; g.fillRect(X(opts.xband.x0), m.t, X(opts.xband.x1) - X(opts.xband.x0), H - m.t - m.b); }
    if (opts.hline != null) { g.strokeStyle = css('--bad'); g.setLineDash([4, 4]); g.beginPath(); g.moveTo(m.l, Y(opts.hline)); g.lineTo(w - m.r, Y(opts.hline)); g.stroke(); g.setLineDash([]); }
    if (opts.vline != null) { g.strokeStyle = muted; g.setLineDash([3, 3]); g.beginPath(); g.moveTo(X(opts.vline), m.t); g.lineTo(X(opts.vline), H - m.b); g.stroke(); g.setLineDash([]); }
    g.save(); g.beginPath(); g.rect(m.l, m.t, w - m.l - m.r, H - m.t - m.b); g.clip();   // a fixed yRange may cut lines
    for (const s of series) {
      g.strokeStyle = s.color; g.lineWidth = 2; g.setLineDash(s.dash ? [5, 4] : []);
      g.beginPath();
      let pen = false;
      s.xs.forEach((x, i) => { const y = s.ys[i]; if (!isFinite(y) || (opts.logX && !(x > 0))) { pen = false; return; } pen ? g.lineTo(X(x), Y(y)) : g.moveTo(X(x), Y(y)); pen = true; });
      g.stroke(); g.setLineDash([]);
      if (s.markers) for (let i = 0; i < s.xs.length; i++) { g.fillStyle = s.color; g.beginPath(); g.arc(X(s.xs[i]), Y(s.ys[i]), s.r || 4, 0, 7); g.fill(); }
    }
    g.restore();
    // marked points (e.g. resonances): a triangle above the point and its label
    g.font = '10px system-ui, sans-serif'; g.textAlign = 'center'; g.textBaseline = 'bottom';
    for (const k of opts.marks || []) {
      const px = X(k.x), py = Y(k.y);
      g.fillStyle = k.color || ink2; g.beginPath(); g.moveTo(px, py - 3); g.lineTo(px - 4, py - 10); g.lineTo(px + 4, py - 10); g.fill();
      if (k.label) g.fillText(k.label, px, py - 11);
    }
    cv.onmousemove = e => {
      const r = cv.getBoundingClientRect(), px = e.clientX - r.left;
      const xl = x0 + (px - m.l) / (w - m.l - m.r) * (x1 - x0);
      if (xl < x0 || xl > x1) return tip(null);
      const xv = opts.logX ? Math.pow(10, xl) : xl;
      const rows = series.map(s => {
        let bi = 0; s.xs.forEach((x, i) => { if (Math.abs(x - xv) < Math.abs(s.xs[bi] - xv)) bi = i; });
        return `<div><span class="sw" style="background:${s.color}"></span> ${s.name}: <b>${fmtTick(s.ys[bi])}</b>${opts.unitY ? ' ' + opts.unitY : ''}</div>`;
      });
      tip(`<div>${opts.xlabel || 'x'}: ${fmtTick(xv)}</div>${rows.join('')}`, e.clientX, e.clientY);
    };
    cv.onmouseleave = () => tip(null);
  };
  if (opts.legend !== false && (series.length > 1 || opts.legend)) {
    wrap.prepend(h('div', { class: 'chips', style: 'margin-bottom:4px' }, ...series.map(s => h('span', { class: 'small', style: 'display:inline-flex;align-items:center;gap:4px;margin-right:8px' },
      h('span', { class: 'sw', style: `background:${s.color}` }), s.name))));
  }
  requestAnimationFrame(draw);
  new ResizeObserver(() => draw()).observe(cv);
  return wrap;
}

// Colorbar legend for an image.
export function colorbar(cmap, lo, hi, label) {
  const cv = h('canvas', { width: 120, height: 8, style: 'width:120px;height:8px;border-radius:2px' });
  const g = cv.getContext('2d');
  for (let i = 0; i < 120; i++) { g.fillStyle = cssColor(cmaps[cmap](i / 119)); g.fillRect(i, 0, 1, 8); }
  return h('div', { class: 'small muted', style: 'display:flex;align-items:center;gap:6px' }, h('span', {}, fmtTick(lo)), cv, h('span', {}, fmtTick(hi)), label ? h('span', {}, label) : null);
}
export { fmtTick };
