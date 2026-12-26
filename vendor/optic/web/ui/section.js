// 2D cross-section (SVG) of a build state through a vertical plane (axis 'y': plane y = pos, axis 'x': x = pos) or a
// horizontal slice (axis 'z': plane z = pos, drawn as seen from above). Points are (u, v): (X or Y, Z) on a vertical
// section, (X, Y) on a slice. opts.onPick({ x, y, z }) is called on a click (without a drag).
// Hover shows the coordinates, depth below the surface and material; drag measures a distance (ends snap to
// material boundaries within a few pixels, Shift keeps the line horizontal or vertical). Wheel zooms at the
// cursor, right / middle drag pans, double-click (or resetSectionView) fits the whole section again.
import { svgEl } from '../core/util.js';

function sectionPolys(state, axis, pos) {
  const out = [];
  for (const s of state.solids) {
    const b = s.m.boundingBox(), ai = { x: 0, y: 1, z: 2 }[axis];
    if (pos < b.min[ai] || pos > b.max[ai]) continue;
    let rm = null, cs = null;
    try {
      if (axis === 'z') {
        cs = s.m.slice(pos);
        const polys = cs.toPolygons().map(pl => pl.map(pt => (Array.isArray(pt) ? pt : [pt.x ?? pt[0], pt.y ?? pt[1]])));
        if (polys.length) out.push({ mat: s.mat, polys });
        continue;
      }
      rm = axis === 'x' ? s.m.rotate([0, -90, 0]) : s.m.rotate([90, 0, 0]);
      cs = rm.slice(pos);
      const polys = cs.toPolygons().map(pl => pl.map(pt => (Array.isArray(pt) ? pt : [pt.x ?? pt[0], pt.y ?? pt[1]])));
      // slice coordinates: x-cut -> (-z, y), y-cut -> (x, -z); map both to (u, z)
      const mp = axis === 'x' ? ([a, c]) => [c, -a] : ([a, c]) => [a, -c];
      if (polys.length) out.push({ mat: s.mat, polys: polys.map(pl => pl.map(mp)) });
    } finally { cs?.delete(); rm?.delete(); }
  }
  return out;
}

// even-odd point in polygon set
function inside(polys, u, z) {
  let c = false;
  for (const pl of polys) for (let i = 0, j = pl.length - 1; i < pl.length; j = i++) {
    const [ui, zi] = pl[i], [uj, zj] = pl[j];
    if ((zi > z) !== (zj > z) && u < (uj - ui) * (z - zi) / (zj - zi) + ui) c = !c;
  }
  return c;
}

// nearest point on any polygon edge (for snapping), in section units
function nearestEdge(secs, u, z) {
  let best = null, bd = Infinity;
  for (const { polys } of secs) for (const pl of polys) for (let i = 0; i < pl.length; i++) {
    const [ax, az] = pl[i], [bx, bz] = pl[(i + 1) % pl.length];
    const dx = bx - ax, dz = bz - az, L2 = dx * dx + dz * dz;
    const t = L2 > 0 ? Math.max(0, Math.min(1, ((u - ax) * dx + (z - az) * dz) / L2)) : 0;
    const pu = ax + t * dx, pz = az + t * dz, d = Math.hypot(u - pu, z - pz);
    if (d < bd) { bd = d; best = [pu, pz]; }
  }
  return best ? { p: best, d: bd } : null;
}

const f1 = v => (Math.abs(v) >= 100 ? v.toFixed(1) : v.toFixed(2));
export const SEC_HINT = '드래그: 길이 측정 (끝점은 재료 경계에 붙음) · 휠: 확대 · 오른쪽 드래그: 이동 · 더블클릭: 맞춤';

// opts: { boxes, depthMax (nm below the top to show), above, readout (element for the hover text), overlay }
export function drawSection(svg, state, mats, W, D, axis, pos, opts = {}) {
  svg.replaceChildren();
  if (!state) { svg.__sec = null; return; }
  const byId = new Map(mats.map(m => [m.id, m]));
  const span = axis === 'x' ? D : W;
  const z1 = state.top + Math.max(10, (opts.above ?? 0)), z0 = Math.max(state.bottom, state.top - (opts.depthMax ?? Infinity));
  const pad = 6;
  const base = axis === 'z' ? [-pad, -D - pad, W + 2 * pad, D + 2 * pad] : [-pad, -z1 - pad, span + 2 * pad, z1 - z0 + 2 * pad];
  // keep the zoomed view while the same section is redrawn (slider, edits); a new geometry extent resets it
  const prevS = svg.__sec;
  const same = prevS && prevS.base.every((v, i) => Math.abs(v - base[i]) < 1e-6);
  const view = same && prevS.view ? prevS.view : base.slice();
  svg.setAttribute('viewBox', view.join(' '));
  svg.setAttribute('preserveAspectRatio', 'xMidYMid meet');
  const g = svgEl('g');
  const secs = sectionPolys(state, axis, pos).filter(({ mat }) => byId.get(mat)?.visible !== false);
  for (const { mat, polys } of secs) {
    const m = byId.get(mat);
    const d = polys.map(pl => 'M' + pl.map(([u, z]) => `${u.toFixed(2)},${(-z).toFixed(2)}`).join('L') + 'Z').join('');
    g.append(svgEl('path', { d, fill: m?.color || '#999', 'fill-rule': 'evenodd', stroke: 'rgba(0,0,0,.3)', 'stroke-width': 0.7, 'vector-effect': 'non-scaling-stroke', opacity: m?.ghost ? 0.35 : 1 }));
  }
  svg.append(g);
  for (const b of opts.boxes || []) {
    if (axis === 'z') {
      if (pos < b[2] || pos > b[5]) continue;
      svg.append(svgEl('rect', { x: b[0], y: -b[4], width: b[3] - b[0], height: b[4] - b[1], fill: 'none', stroke: '#d03b3b', 'stroke-width': 1.5, 'vector-effect': 'non-scaling-stroke', 'stroke-dasharray': '6 4' }));
      continue;
    }
    const u0 = axis === 'y' ? b[0] : b[1], u1 = axis === 'y' ? b[3] : b[4];
    const c0 = axis === 'y' ? b[1] : b[0], c1 = axis === 'y' ? b[4] : b[3];
    if (pos < c0 || pos > c1) continue;
    svg.append(svgEl('rect', { x: u0, y: -b[5], width: u1 - u0, height: b[5] - b[2], fill: 'none', stroke: '#d03b3b', 'stroke-width': 1.5, 'vector-effect': 'non-scaling-stroke', 'stroke-dasharray': '6 4' }));
  }
  const ui = svgEl('g', { 'pointer-events': 'none' });
  svg.append(ui);
  opts.overlay?.(svg, { z0, z1, span });
  const prev = svg.__sec;
  svg.__sec = { secs, byId, axis, pos, top: state.top, span, ui, base, view, readout: opts.readout, onPick: opts.onPick, hint: opts.hint || '', meas: prev && prev.axis === axis && prev.pos === pos ? prev.meas : null };
  drawMeasure(svg);
  if (!svg.__wired) wire(svg);
}

// Fit the whole section again (zoom reset).
export function resetSectionView(svg) {
  const S = svg?.__sec; if (!S) return;
  S.view = S.base.slice(); svg.setAttribute('viewBox', S.view.join(' ')); drawMeasure(svg);
}
const setView = (svg, v) => { const S = svg.__sec; S.view = v; svg.setAttribute('viewBox', v.join(' ')); drawMeasure(svg); };

const MEAS_PX = 20;   // measured-distance label size on screen (px)
function drawMeasure(svg) {
  const S = svg.__sec; if (!S) return;
  S.ui.replaceChildren();
  const m = S.meas; if (!m) return;
  // marker and label sizes are fixed in screen pixels, whatever the zoom and the shape of the section
  const ctm = svg.getScreenCTM(), px = ctm?.a > 0 ? 1 / ctm.a : (S.view ? S.view[2] : S.span) / 600;
  const w = px * 1.4, fs = px * MEAS_PX;
  const [a, b] = m;
  S.ui.append(svgEl('line', { x1: a[0], y1: -a[1], x2: b[0], y2: -b[1], stroke: '#111', 'stroke-width': 4, 'vector-effect': 'non-scaling-stroke', opacity: 0.35 }),
    svgEl('line', { x1: a[0], y1: -a[1], x2: b[0], y2: -b[1], stroke: '#ffd400', 'stroke-width': 1.8, 'vector-effect': 'non-scaling-stroke' }));
  for (const p of m) S.ui.append(svgEl('circle', { cx: p[0], cy: -p[1], r: w * 2.5, fill: '#ffd400', stroke: '#111', 'stroke-width': w * 0.6 }));
  const L = Math.hypot(b[0] - a[0], b[1] - a[1]);
  const t = svgEl('text', { x: (a[0] + b[0]) / 2, y: -(a[1] + b[1]) / 2 - fs * 0.5, 'font-size': fs, 'font-weight': 700, 'text-anchor': 'middle', fill: '#111', stroke: '#fff', 'stroke-width': fs / 5, 'paint-order': 'stroke' });
  t.textContent = `${f1(L)} nm`;
  S.ui.append(t);
  // keep the label inside the visible area
  if (ctm?.a > 0) {
    const r = svg.getBoundingClientRect(), tw = t.getBBox().width / 2 + 4 * px;
    const x0 = (r.left - ctm.e) * px + tw, x1 = (r.right - ctm.e) * px - tw, y0 = (r.top - ctm.f) * px + fs * 1.1;
    t.setAttribute('x', Math.max(x0, Math.min(x1, (a[0] + b[0]) / 2)));
    t.setAttribute('y', Math.max(y0, -(a[1] + b[1]) / 2 - fs * 0.5));
  }
}

function wire(svg) {
  svg.__wired = true;
  svg.style.cursor = 'crosshair';
  const toSec = e => {
    const ctm = svg.getScreenCTM(); if (!ctm) return null;
    const p = new DOMPoint(e.clientX, e.clientY).matrixTransform(ctm.inverse());
    return [p.x, -p.y];
  };
  const pxToSec = () => { const ctm = svg.getScreenCTM(); return ctm ? 1 / ctm.a : 1; };
  const snap = (p, e) => {
    const S = svg.__sec, ne = nearestEdge(S.secs, p[0], p[1]);
    return !e.altKey && ne && ne.d < 6 * pxToSec() ? ne.p : p;
  };
  const show = (p, drag) => {
    const S = svg.__sec; if (!S?.readout) return;
    const mat = S.secs.find(s => inside(s.polys, p[0], p[1]))?.mat;
    const plan = S.axis === 'z';
    const name = mat ? (S.byId.get(mat)?.name || mat) : ((plan ? S.pos : p[1]) > S.top ? '공기' : '빈 공간');
    const uLab = S.axis === 'x' ? 'Y' : 'X', vLab = plan ? 'Y' : 'Z', fLab = { x: 'X', y: 'Y', z: 'Z' }[S.axis];
    let txt = plan ? `X ${f1(p[0])} · Y ${f1(p[1])} nm · Z = ${f1(S.pos)} 고정 (표면에서 ${f1(S.top - S.pos)} nm 아래) · ${name}`
      : `${uLab} ${f1(p[0])} · Z ${f1(p[1])} nm (표면에서 ${f1(S.top - p[1])} nm 아래) · ${fLab} = ${f1(S.pos)} 고정 · ${name}`;
    if (drag && S.meas) {
      const [a, b] = S.meas;
      txt = `길이 ${f1(Math.hypot(b[0] - a[0], b[1] - a[1]))} nm (Δ${uLab} ${f1(b[0] - a[0])}, Δ${vLab} ${f1(b[1] - a[1])}) — 끝점은 재료 경계에 붙습니다 (Alt: 끄기, Shift: 수평/수직)`;
    } else if (S.onPick) txt = S.hint + txt;
    S.readout.textContent = txt;
  };
  let down = null, pan = null;
  svg.addEventListener('wheel', e => {
    const S = svg.__sec; if (!S) return;
    e.preventDefault();
    const p = toSec(e); if (!p) return;
    const k = Math.exp(Math.sign(e.deltaY) * Math.min(Math.abs(e.deltaY), 200) * 0.0018);
    let [x, y, w, h] = S.view;
    const nw = Math.max(1, Math.min(S.base[2] * 2, w * k)), f = nw / w;
    // keep the point under the cursor fixed (p is in (u, z); the SVG y axis is -z)
    x = p[0] - (p[0] - x) * f; y = -p[1] - (-p[1] - y) * f; w *= f; h *= f;
    setView(svg, [x, y, w, h]);
    // letterboxing (preserveAspectRatio) shifts the mapping a little: move the view so p stays under the cursor
    const q = toSec(e);
    if (q) setView(svg, [x + (p[0] - q[0]), y - (p[1] - q[1]), w, h]);
  }, { passive: false });
  svg.addEventListener('contextmenu', e => e.preventDefault());
  svg.addEventListener('dblclick', () => resetSectionView(svg));
  svg.addEventListener('pointerdown', e => {
    if (!svg.__sec) return;
    if (e.button === 1 || e.button === 2) {
      e.preventDefault();
      pan = { x: e.clientX, y: e.clientY, v: svg.__sec.view.slice(), s: pxToSec() };
      try { svg.setPointerCapture(e.pointerId); } catch {}
      svg.style.cursor = 'grabbing';
      return;
    }
    if (e.button !== 0) return;
    const p = snap(toSec(e), e);
    down = p; svg.__sec.meas = [p, p]; drawMeasure(svg);
    try { svg.setPointerCapture(e.pointerId); } catch {}
  });
  svg.addEventListener('pointermove', e => {
    if (!svg.__sec) return;
    if (pan) {
      const [x, y, w, h] = pan.v;
      setView(svg, [x - (e.clientX - pan.x) * pan.s, y - (e.clientY - pan.y) * pan.s, w, h]);
      return;
    }
    let p = toSec(e); if (!p) return;
    if (down) {
      p = snap(p, e);
      if (e.shiftKey) { if (Math.abs(p[0] - down[0]) > Math.abs(p[1] - down[1])) p = [p[0], down[1]]; else p = [down[0], p[1]]; }
      svg.__sec.meas = [down, p]; drawMeasure(svg); show(p, true);
    } else show(p, false);
  });
  svg.addEventListener('pointerup', e => {
    if (pan) { pan = null; svg.style.cursor = 'crosshair'; try { svg.releasePointerCapture(e.pointerId); } catch {} return; }
    if (!down) return;
    const S = svg.__sec, m = S?.meas;
    if (m && Math.hypot(m[1][0] - m[0][0], m[1][1] - m[0][1]) < 0.5 * pxToSec()) {   // a click clears, and places the selected defect
      S.meas = null; drawMeasure(svg);
      const [u, v] = toSec(e) || m[0];
      if (S.onPick) S.onPick(S.axis === 'z' ? { x: u, y: v, z: S.pos } : S.axis === 'y' ? { x: u, y: S.pos, z: v } : { x: S.pos, y: u, z: v });
    }
    down = null; try { svg.releasePointerCapture(e.pointerId); } catch {}
  });
  svg.addEventListener('pointerleave', () => { if (!down && svg.__sec?.readout && !svg.__sec.meas) svg.__sec.readout.textContent = (svg.__sec.onPick ? svg.__sec.hint : '') + SEC_HINT; });
}
