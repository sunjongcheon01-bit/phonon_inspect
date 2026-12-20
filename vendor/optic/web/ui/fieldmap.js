// Interactive field map: a data grid (row 0 at the top) drawn with axes, material boundaries and optional power-flow
// arrows. Wheel zooms at the cursor, drag pans, double-click shows everything, a click (without dragging) reports
// the point. The view (zoom) lives in a caller-owned object so it survives re-renders.
import { h } from '../core/util.js';
import { cmaps, tip, fmtTick } from './plot.js';

const css = v => getComputedStyle(document.documentElement).getPropertyValue(v).trim();

function niceTicks(a, b, n) {
  const span = Math.abs(b - a) || 1, p = 10 ** Math.floor(Math.log10(span / n)), step = [1, 2, 5, 10].map(k => k * p).find(s => span / s <= n) || 10 * p;
  const lo = Math.min(a, b), hi = Math.max(a, b), out = [];
  for (let v = Math.ceil(lo / step) * step; v <= hi + 1e-9 * step; v += step) out.push(+v.toPrecision(10));
  return out;
}

// opts: { data, nx, ny, ext: { x0, x1, y0, y1 } (data edges; y0 = top row), cmap, range [lo, hi], log, mat, mats,
//   matName(m), arrows: { u, w, step } (u along x, w along y downward), cssW, cssH, view (object, mutated),
//   xlabel, ylabel, hover(i, j, k, x, y) -> html, onClick(x, y), marker: { x, y }, hline (y of a dashed line),
//   outline: { mask (nx * ny, nonzero inside), color } (drawn as the region's boundary),
//   lines: [{ pts: [[x, y]], color, width, dash, arrow ('end' | 'start') }] in data coordinates }
// Returns the element; el.setData(data) redraws with new values (animation), el.redraw() redraws.
// Colormap as RGB bytes at LUT_N steps (built once per colormap).
const LUT_N = 1024, LUTS = {};
function colorLUT(name) {
  if (!LUTS[name]) {
    const f = cmaps[name] || cmaps.inferno, L = new Uint8ClampedArray(LUT_N * 3);
    for (let i = 0; i < LUT_N; i++) { const c = f(i / (LUT_N - 1)); L[i * 3] = c[0]; L[i * 3 + 1] = c[1]; L[i * 3 + 2] = c[2]; }
    LUTS[name] = L;
  }
  return LUTS[name];
}

export function mapView(o) {
  const M = { l: 54, r: 8, t: 6, b: 30 };
  const W = o.cssW + M.l + M.r, H = o.cssH + M.t + M.b, dpr = devicePixelRatio || 1;
  const cv = h('canvas', { style: `width:${W}px;height:${H}px;cursor:crosshair;touch-action:none;display:block` });
  cv.width = Math.round(W * dpr); cv.height = Math.round(H * dpr);
  const base = document.createElement('canvas'); base.width = o.nx; base.height = o.ny;
  const bg = base.getContext('2d'), img = bg.createImageData(o.nx, o.ny);
  const g = cv.getContext('2d');
  const E = o.ext, view = o.view || {};
  const full = () => { view.x0 = E.x0; view.x1 = E.x1; view.y0 = E.y0; view.y1 = E.y1; };
  if (!(view.x1 > view.x0) || view.x0 < Math.min(E.x0, E.x1) - 1e-9 || view.x1 > Math.max(E.x0, E.x1) + 1e-9 || view.y0 < E.y0 - 1e-9 || view.y1 > E.y1 + 1e-9) full();
  let data = o.data;
  for (let k = 3; k < img.data.length; k += 4) img.data[k] = 255;
  // colours from a lookup table: an animation recolours every pixel each frame, and evaluating the colormap per
  // pixel (string colours interpolated each call) took longer than a display frame
  const fill = () => {
    const L = colorLUT(o.cmap || 'inferno'), [lo, hi] = o.range, d = img.data, n = o.nx * o.ny;
    const sc = (LUT_N - 1) / (hi - lo || 1), log = o.log;
    for (let k = 0; k < n; k++) {
      let v = data[k]; if (log) v = Math.log10(v > 1e-30 ? v : 1e-30);
      let t = (v - lo) * sc;
      t = t > 0 ? (t < LUT_N - 1 ? t | 0 : LUT_N - 1) : 0;        // NaN -> 0
      const q = t * 3, p = k * 4;
      d[p] = L[q]; d[p + 1] = L[q + 1]; d[p + 2] = L[q + 2];
    }
    bg.putImageData(img, 0, 0);
  };
  // data index <-> coordinates (cell centers of the samples sit on a linspace from x0 to x1)
  const fx = x => (x - E.x0) / (E.x1 - E.x0) * (o.nx - 1), fy = y => (y - E.y0) / (E.y1 - E.y0) * (o.ny - 1);
  const X = x => M.l + (x - view.x0) / (view.x1 - view.x0) * o.cssW, Y = y => M.t + (y - view.y0) / (view.y1 - view.y0) * o.cssH;
  const inv = (px, py) => [view.x0 + (px - M.l) / o.cssW * (view.x1 - view.x0), view.y0 + (py - M.t) / o.cssH * (view.y1 - view.y0)];
  const draw = () => {
    g.setTransform(dpr, 0, 0, dpr, 0, 0);
    g.clearRect(0, 0, W, H);
    g.fillStyle = '#000'; g.fillRect(M.l, M.t, o.cssW, o.cssH);
    // source rectangle in data pixels (half a pixel around the sample centers)
    const sx = fx(view.x0) + 0.5, sy = fy(view.y0) + 0.5, sw = fx(view.x1) - fx(view.x0), sh = fy(view.y1) - fy(view.y0);
    g.save(); g.beginPath(); g.rect(M.l, M.t, o.cssW, o.cssH); g.clip();
    g.imageSmoothingEnabled = o.cssW / sw < 6;          // smooth until the pixels get big
    g.drawImage(base, sx, sy, sw, sh, M.l, M.t, o.cssW, o.cssH);
    const i0 = Math.max(0, Math.floor(fx(view.x0))), i1 = Math.min(o.nx - 1, Math.ceil(fx(view.x1)));
    const j0 = Math.max(0, Math.floor(fy(view.y0))), j1 = Math.min(o.ny - 1, Math.ceil(fy(view.y1)));
    const xs = i => E.x0 + i / (o.nx - 1) * (E.x1 - E.x0), ys = j => E.y0 + j / (o.ny - 1) * (E.y1 - E.y0);
    if (o.mat) {
      g.fillStyle = 'rgba(255,255,255,.75)';
      for (let j = j0; j <= j1; j++) for (let i = i0; i <= i1; i++) {
        const v = o.mat[j * o.nx + i];
        if (i < o.nx - 1 && o.mat[j * o.nx + i + 1] !== v) { const x = X((xs(i) + xs(i + 1)) / 2); g.fillRect(x - 0.5, Y(ys(j) - (ys(1) - ys(0)) / 2), 1, Math.max(1, Y(ys(1)) - Y(ys(0)))); }
        if (j < o.ny - 1 && o.mat[(j + 1) * o.nx + i] !== v) { const y = Y((ys(j) + ys(j + 1)) / 2); g.fillRect(X(xs(i) - (xs(1) - xs(0)) / 2), y - 0.5, Math.max(1, X(xs(1)) - X(xs(0))), 1); }
      }
    }
    if (o.arrows) {
      const { u, w, step = 14 } = o.arrows;
      let mx = 0; for (let j = j0; j <= j1; j++) for (let i = i0; i <= i1; i++) { const k = j * o.nx + i; mx = Math.max(mx, Math.hypot(u[k], w[k])); }
      g.strokeStyle = 'rgba(120,230,255,.95)'; g.fillStyle = 'rgba(120,230,255,.95)'; g.lineWidth = 1.2;
      // screen units per data unit (arrow direction must follow the drawn aspect)
      const kx = o.cssW / (view.x1 - view.x0), ky = o.cssH / (view.y1 - view.y0);
      for (let py = M.t + step / 2; py < M.t + o.cssH; py += step) for (let px = M.l + step / 2; px < M.l + o.cssW; px += step) {
        const [x, y] = inv(px, py), i = Math.round(fx(x)), j = Math.round(fy(y));
        if (i < 0 || j < 0 || i >= o.nx || j >= o.ny) continue;
        const k = j * o.nx + i, m = Math.hypot(u[k], w[k]);
        if (!(m > 1e-6 * mx)) continue;
        let dx = u[k] * kx, dy = w[k] * ky; const dm = Math.hypot(dx, dy); if (!dm) continue;
        const Ld = step * 0.85 * Math.sqrt(m / mx); dx = dx / dm * Ld; dy = dy / dm * Ld;
        g.beginPath(); g.moveTo(px - dx / 2, py - dy / 2); g.lineTo(px + dx / 2, py + dy / 2); g.stroke();
        const a = Math.atan2(dy, dx); g.beginPath(); g.moveTo(px + dx / 2, py + dy / 2);
        g.lineTo(px + dx / 2 - 4 * Math.cos(a - 0.5), py + dy / 2 - 4 * Math.sin(a - 0.5)); g.lineTo(px + dx / 2 - 4 * Math.cos(a + 0.5), py + dy / 2 - 4 * Math.sin(a + 0.5)); g.fill();
      }
    }
    if (o.outline) {
      const m = o.outline.mask, hx = (xs(1) - xs(0)) / 2, hy = (ys(1) - ys(0)) / 2;
      g.strokeStyle = o.outline.color || '#5DCAA5'; g.lineWidth = 2; g.beginPath();
      for (let j = j0; j <= j1; j++) for (let i = i0; i <= i1; i++) {
        if (!m[j * o.nx + i]) continue;
        const x = xs(i), y = ys(j);
        if (i === 0 || !m[j * o.nx + i - 1]) { g.moveTo(X(x - hx), Y(y - hy)); g.lineTo(X(x - hx), Y(y + hy)); }
        if (i === o.nx - 1 || !m[j * o.nx + i + 1]) { g.moveTo(X(x + hx), Y(y - hy)); g.lineTo(X(x + hx), Y(y + hy)); }
        if (j === 0 || !m[(j - 1) * o.nx + i]) { g.moveTo(X(x - hx), Y(y - hy)); g.lineTo(X(x + hx), Y(y - hy)); }
        if (j === o.ny - 1 || !m[(j + 1) * o.nx + i]) { g.moveTo(X(x - hx), Y(y + hy)); g.lineTo(X(x + hx), Y(y + hy)); }
      }
      g.stroke();
    }
    for (const L of o.lines || []) {
      if (L.pts.length < 2) continue;
      g.strokeStyle = L.color; g.fillStyle = L.color; g.lineWidth = L.width || 1; g.setLineDash(L.dash || []);
      g.beginPath(); L.pts.forEach(([x, y], i) => (i ? g.lineTo(X(x), Y(y)) : g.moveTo(X(x), Y(y)))); g.stroke(); g.setLineDash([]);
      if (L.arrow) {
        const n = L.pts.length, [a, b] = L.arrow === 'end' ? [L.pts[n - 2], L.pts[n - 1]] : [L.pts[1], L.pts[0]];
        const ang = Math.atan2(Y(b[1]) - Y(a[1]), X(b[0]) - X(a[0])), px = X(b[0]), py = Y(b[1]), s = 6;
        g.beginPath(); g.moveTo(px, py); g.lineTo(px - s * Math.cos(ang - 0.45), py - s * Math.sin(ang - 0.45)); g.lineTo(px - s * Math.cos(ang + 0.45), py - s * Math.sin(ang + 0.45)); g.fill();
      }
    }
    if (o.hline != null) {
      g.strokeStyle = 'rgba(255,255,255,.9)'; g.lineWidth = 1.5; g.setLineDash([6, 4]);
      g.beginPath(); g.moveTo(M.l, Y(o.hline)); g.lineTo(M.l + o.cssW, Y(o.hline)); g.stroke(); g.setLineDash([]);
    }
    if (o.marker) {
      g.strokeStyle = '#ffd400'; g.lineWidth = 1; g.setLineDash([4, 3]);
      g.beginPath(); g.moveTo(X(o.marker.x), M.t); g.lineTo(X(o.marker.x), M.t + o.cssH); g.moveTo(M.l, Y(o.marker.y)); g.lineTo(M.l + o.cssW, Y(o.marker.y)); g.stroke(); g.setLineDash([]);
    }
    g.restore();
    // axes
    const ink = css('--muted') || '#888';
    g.fillStyle = ink; g.strokeStyle = css('--line-2') || '#ccc'; g.font = '11px system-ui, sans-serif'; g.lineWidth = 1;
    g.textAlign = 'right'; g.textBaseline = 'middle';
    for (const v of niceTicks(view.y0, view.y1, Math.max(3, Math.round(o.cssH / 60)))) { const y = Y(v); g.fillText(fmtTick(v), M.l - 6, y); g.beginPath(); g.moveTo(M.l - 3, y); g.lineTo(M.l, y); g.stroke(); }
    g.textAlign = 'center'; g.textBaseline = 'top';
    for (const v of niceTicks(view.x0, view.x1, Math.max(3, Math.round(o.cssW / 80)))) { const x = X(v); g.fillText(fmtTick(v), x, M.t + o.cssH + 4); g.beginPath(); g.moveTo(x, M.t + o.cssH); g.lineTo(x, M.t + o.cssH + 3); g.stroke(); }
    if (o.xlabel) { g.textAlign = 'right'; g.fillText(o.xlabel, M.l + o.cssW, M.t + o.cssH + 17); }
    if (o.ylabel) { g.save(); g.translate(11, M.t + o.cssH / 2); g.rotate(-Math.PI / 2); g.textAlign = 'center'; g.textBaseline = 'middle'; g.fillText(o.ylabel, 0, 0); g.restore(); }
  };
  fill(); draw();
  // interaction
  let drag = null;
  const pos = e => { const r = cv.getBoundingClientRect(); return [e.clientX - r.left, e.clientY - r.top]; };
  const inside = (px, py) => px >= M.l && px <= M.l + o.cssW && py >= M.t && py <= M.t + o.cssH;
  const clampView = () => {
    const lx = Math.min(E.x0, E.x1), hx = Math.max(E.x0, E.x1), w = Math.min(view.x1 - view.x0, hx - lx), hgt = Math.min(view.y1 - view.y0, E.y1 - E.y0);
    view.x0 = Math.max(lx, Math.min(hx - w, view.x0)); view.x1 = view.x0 + w;
    view.y0 = Math.max(E.y0, Math.min(E.y1 - hgt, view.y0)); view.y1 = view.y0 + hgt;
  };
  cv.addEventListener('wheel', e => {
    const [px, py] = pos(e); if (!inside(px, py)) return;
    e.preventDefault();
    const [x, y] = inv(px, py), f = e.deltaY > 0 ? 1.25 : 0.8;
    const minW = Math.abs(E.x1 - E.x0) / o.nx * 4, minH = (E.y1 - E.y0) / o.ny * 4;
    const nw = Math.max(minW, (view.x1 - view.x0) * f), nh = Math.max(minH, (view.y1 - view.y0) * f);
    view.x0 = x - (x - view.x0) / (view.x1 - view.x0) * nw; view.x1 = view.x0 + nw;
    view.y0 = y - (y - view.y0) / (view.y1 - view.y0) * nh; view.y1 = view.y0 + nh;
    clampView(); draw(); o.onView?.(view);
  }, { passive: false });
  cv.addEventListener('pointerdown', e => { const [px, py] = pos(e); if (!inside(px, py)) return; drag = { px, py, v: { ...view }, moved: false }; cv.setPointerCapture(e.pointerId); });
  cv.addEventListener('pointermove', e => {
    const [px, py] = pos(e);
    if (drag) {
      const dx = (px - drag.px) / o.cssW * (drag.v.x1 - drag.v.x0), dy = (py - drag.py) / o.cssH * (drag.v.y1 - drag.v.y0);
      if (Math.abs(px - drag.px) + Math.abs(py - drag.py) > 3) drag.moved = true;
      if (drag.moved) { view.x0 = drag.v.x0 - dx; view.x1 = drag.v.x1 - dx; view.y0 = drag.v.y0 - dy; view.y1 = drag.v.y1 - dy; clampView(); draw(); }
      return;
    }
    if (!o.hover || !inside(px, py)) return tip(null);
    const [x, y] = inv(px, py), i = Math.round(fx(x)), j = Math.round(fy(y));
    if (i < 0 || j < 0 || i >= o.nx || j >= o.ny) return tip(null);
    tip(o.hover(i, j, j * o.nx + i, x, y, data), e.clientX, e.clientY);
  });
  cv.addEventListener('pointerup', e => {
    if (!drag) return;
    const was = drag; drag = null;
    if (was.moved) { o.onView?.(view); return; }
    const [px, py] = pos(e);
    if (inside(px, py) && o.onClick) { const [x, y] = inv(px, py); o.onClick(x, y); }
  });
  cv.addEventListener('pointerleave', () => tip(null));
  cv.addEventListener('dblclick', () => { full(); draw(); o.onView?.(view); });
  cv.setData = d => { data = d; fill(); draw(); };
  cv.redraw = draw;
  cv.zoomed = () => Math.abs((view.x1 - view.x0) - (E.x1 - E.x0)) > 1e-6 || Math.abs((view.y1 - view.y0) - (E.y1 - E.y0)) > 1e-6;
  return cv;
}

// Value at (x, y) on a regular grid (nearest sample).
export function sampleAt(data, nx, ny, ext, x, y) {
  const i = Math.round((x - ext.x0) / (ext.x1 - ext.x0) * (nx - 1)), j = Math.round((y - ext.y0) / (ext.y1 - ext.y0) * (ny - 1));
  return i < 0 || j < 0 || i >= nx || j >= ny ? NaN : data[j * nx + i];
}

export { niceTicks };
