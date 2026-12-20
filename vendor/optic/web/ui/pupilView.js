// Inspection-mode apertures in the browser: pupil diagram, shape editor (from optics-inspect-sim), and what the
// engine needs from them: illumination sample points with weights, detection grid points, and a mask of the detector
// aperture. Pupil coordinates are direction cosines (unit circle = NA 1); X, Y are the structure axes. An
// illumination point is where the light comes from: its specular reflection leaves at the opposite point.
import { h, svgEl } from '../core/util.js';
import { illumHas, collectHas, SHAPE_KINDS, SHAPE_DEFAULTS, SYMS, ILL_PRESETS, COL_PRESETS } from '../imaging/pupil.js';

export { ILL_PRESETS, COL_PRESETS };

// Points of an aperture on a fine grid (step 0.01 NA).
function finePoints(has) {
  const out = [];
  for (let y = -0.995; y < 1; y += 0.01) for (let x = -0.995; x < 1; x += 0.01) if (x * x + y * y <= 0.99 * 0.99 && has(x, y)) out.push([x, y]);
  return out;
}

// About n illumination directions spread over the aperture (farthest-point sampling), each weighted by the
// aperture area closest to it (Koehler illumination: every direction carries light in proportion to its area).
export function illumSamples(ill, n) {
  if (ill.type === 'oblique') { const a = (ill.azimuth || 0) * Math.PI / 180; return [[ill.na * Math.cos(a), ill.na * Math.sin(a), 1]]; }
  const polar = polarSamples(ill, n);
  if (polar) return polar;
  const F = finePoints((x, y) => illumHas(ill, x, y));
  if (!F.length) return [];
  n = Math.max(1, Math.min(n, F.length));
  // start from the point nearest the aperture's center of mass
  let cx = 0, cy = 0; for (const [x, y] of F) { cx += x; cy += y; } cx /= F.length; cy /= F.length;
  const d = F.map(([x, y]) => Math.hypot(x - cx, y - cy));
  let first = d.indexOf(Math.min(...d));
  if (n > 1 && Math.hypot(cx, cy) < 1e-3 && !illumHas(ill, 0, 0)) first = 0;
  const picks = [first], dist = F.map(([x, y]) => Math.hypot(x - F[first][0], y - F[first][1]));
  while (picks.length < n) {
    let b = 0; for (let i = 1; i < F.length; i++) if (dist[i] > dist[b]) b = i;
    picks.push(b);
    for (let i = 0; i < F.length; i++) dist[i] = Math.min(dist[i], Math.hypot(F[i][0] - F[b][0], F[i][1] - F[b][1]));
  }
  const w = new Array(picks.length).fill(0);
  for (const [x, y] of F) { let bi = 0, bd = Infinity; picks.forEach((p, k) => { const dd = Math.hypot(x - F[p][0], y - F[p][1]); if (dd < bd) { bd = dd; bi = k; } }); w[bi]++; }
  return picks.map((p, k) => [+F[p][0].toFixed(4), +F[p][1].toFixed(4), w[k] / F.length]);
}

// A full disk or ring (no poles): equal-area polar sampling, every point the same weight. Rings of points evenly
// spread in azimuth keep the centre of mass on the axis and <x^2> = <y^2> for any count (farthest-point picks on a
// thin ring gave uneven weights and DF results that moved by about 20 % with the count).
function polarSamples(ill, n) {
  if (!['disk', 'ring', 'annular'].includes(ill.type) || (ill.poles && ill.poles < 360)) return null;
  const R = Math.min(0.99, +ill.naOut || 0), r0 = ill.type === 'disk' ? 0 : Math.max(0, +ill.naIn || 0);
  if (!(R > r0)) return null;
  n = Math.max(1, Math.round(n));
  const counts = [];
  if (r0 === 0) { counts.push(1); let k = 1; while (counts.reduce((a, b) => a + b, 0) < n) counts.push(6 * k++); }
  else {
    // m rings with about the same spacing along and across them; points per ring by its radius, at least 3 each
    const m = Math.max(1, Math.min(Math.floor(n / 3), Math.round(Math.sqrt(n * (R - r0) / (Math.PI * (R + r0))))));
    const rk = Array.from({ length: m }, (_, k) => r0 + (R - r0) * (k + 0.5) / m), rs = rk.reduce((a, b) => a + b, 0);
    let left = n;
    rk.forEach((r, k) => { const c = k === m - 1 ? left : Math.max(3, Math.round(n * r / rs)); counts.push(c); left -= c; });
    if (counts[m - 1] < 3 && m > 1) { counts[m - 2] += counts.pop(); }
  }
  let tot = counts.reduce((a, b) => a + b, 0);
  if (tot > n && counts.length > 1) {                  // the last ring takes the rest (at least 3, else merged)
    const last = counts[counts.length - 1] - (tot - n);
    if (last >= 3) counts[counts.length - 1] = last; else { counts.pop(); counts[counts.length - 1] += Math.max(0, last); }
    tot = counts.reduce((a, b) => a + b, 0);
  }
  const out = [], A0 = r0 * r0, A = R * R - A0;
  let cum = 0;
  counts.forEach((c, k) => {
    const rad = Math.sqrt(A0 + A * (cum + c / 2) / tot);
    const off = (k % 2) * Math.PI / c + ((ill.azimuth || 0) * Math.PI / 180);
    for (let i = 0; i < c; i++) {
      const t = off + 2 * Math.PI * i / c;
      out.push(c === 1 && r0 === 0 ? [0, 0, 1 / tot] : [+(rad * Math.cos(t)).toFixed(4), +(rad * Math.sin(t)).toFixed(4), 1 / tot]);
    }
    cum += c;
  });
  return out.filter(([x, y]) => illumHas(ill, x, y)).length === out.length ? out : null;
}

// Detection grid points (i, j) with step naMax / nr that the detector aperture passes.
export function detPoints(col, naMax, nr) {
  const out = [];
  for (let i = -nr; i <= nr; i++) for (let j = -nr; j <= nr; j++) {
    const x = i * naMax / nr, y = j * naMax / nr;
    if (x * x + y * y <= naMax * naMax + 1e-9 && collectHas(col, x, y)) out.push([i, j]);
  }
  return out;
}

// Detector aperture on an n x n grid over [-1, 1]^2 (row j = y from -1 up), base64 bytes.
export function maskB64(col, n = 201) {
  const u = new Uint8Array(n * n);
  for (let j = 0; j < n; j++) for (let i = 0; i < n; i++) {
    const x = -1 + (2 * i + 1) / n, y = -1 + (2 * j + 1) / n;
    u[j * n + i] = x * x + y * y <= 1 && collectHas(col, x, y) ? 1 : 0;
  }
  let s = ''; for (let k = 0; k < u.length; k += 0x8000) s += String.fromCharCode.apply(null, u.subarray(k, k + 0x8000));
  return { n, b64: btoa(s) };
}

// BF if the specular reflection of every illumination direction enters the detector, DF if none does.
export function modeKind(m) {
  const pts = illumSamples(m.ill, 24);
  if (!pts.length) return '조명 없음';
  const inC = pts.filter(([x, y]) => collectHas(m.col, -x, -y)).length;
  return inC === pts.length ? 'BF' : inC === 0 ? 'DF' : 'BF+DF';
}

function maskImage(has, rgba, n = 160) {
  const cv = document.createElement('canvas'); cv.width = cv.height = n;
  const g = cv.getContext('2d'), im = g.createImageData(n, n);
  for (let j = 0; j < n; j++) for (let i = 0; i < n; i++) {
    const x = -1 + (2 * i + 1) / n, y = 1 - (2 * j + 1) / n;
    if (x * x + y * y > 1 || !has(x, y)) continue;
    const k = (j * n + i) * 4; im.data[k] = rgba[0]; im.data[k + 1] = rgba[1]; im.data[k + 2] = rgba[2]; im.data[k + 3] = rgba[3];
  }
  g.putImageData(im, 0, 0);
  return svgEl('image', { x: -1, y: -1, width: 2, height: 2, href: cv.toDataURL(), preserveAspectRatio: 'none' });
}

// Edge of an aperture as an image (pixels inside with a neighbour outside).
function maskEdge(has, rgba, n = 200) {
  const cv = document.createElement('canvas'); cv.width = cv.height = n;
  const g = cv.getContext('2d'), im = g.createImageData(n, n);
  const inside = new Uint8Array(n * n);
  for (let j = 0; j < n; j++) for (let i = 0; i < n; i++) {
    const x = -1 + (2 * i + 1) / n, y = 1 - (2 * j + 1) / n;
    inside[j * n + i] = x * x + y * y <= 1 && has(x, y) ? 1 : 0;
  }
  for (let j = 1; j < n - 1; j++) for (let i = 1; i < n - 1; i++) {
    const k = j * n + i;
    if (!inside[k] || (inside[k - 1] && inside[k + 1] && inside[k - n] && inside[k + n])) continue;
    im.data[k * 4] = rgba[0]; im.data[k * 4 + 1] = rgba[1]; im.data[k * 4 + 2] = rgba[2]; im.data[k * 4 + 3] = rgba[3];
  }
  g.putImageData(im, 0, 0);
  return svgEl('image', { x: -1, y: -1, width: 2, height: 2, href: cv.toDataURL(), preserveAspectRatio: 'none' });
}

// Pupil diagram: detector aperture (blue), illumination (orange, where the light comes from), specular directions
// of the illumination samples (orange rings), optional sample points.
// opts.show: 'both' (default), 'ill' (illumination only), 'col' (detector only), 'outline' (aperture edges only, on a
// transparent background, to lay over a result picture).
export function pupilSvg(m, size = 260, opts = {}) {
  const show = opts.show || 'both', ill = show !== 'col', col = show !== 'ill', outline = show === 'outline';
  const s = svgEl('svg', { viewBox: '-1.12 -1.12 2.24 2.24', width: size, height: size, role: 'img' });
  s.append(svgEl('circle', { r: 1, fill: 'none', stroke: outline ? 'rgba(255,255,255,.5)' : 'var(--line-2)', 'stroke-width': 0.01, 'stroke-dasharray': '0.03 0.03' }));
  const blue = '#2a78d6', orange = '#eb6834';
  if (col) {
    if (outline) s.append(maskEdge((x, y) => collectHas(m.col, x, y), [79, 209, 255, 255]));
    else s.append(maskImage((x, y) => collectHas(m.col, x, y), [42, 120, 214, show === 'col' ? 110 : 60]));
    if (!outline) s.append(svgEl('circle', { r: m.col.na, fill: 'none', stroke: blue, 'stroke-width': 0.015 }));
  }
  if (!outline) {
    s.append(svgEl('path', { d: 'M-1 0H1M0 -1V1', stroke: 'var(--line)', 'stroke-width': 0.006 }));
    for (const [t, x, y] of [['X', 1.07, 0.035], ['Y', 0, -1.03]]) {
      const e = svgEl('text', { x, y, 'font-size': 0.1, 'text-anchor': 'middle', fill: 'var(--muted)' }); e.textContent = t; s.append(e);
    }
  }
  if (ill) {
    if (m.ill.type === 'oblique') {
      const a = (m.ill.azimuth || 0) * Math.PI / 180;
      s.append(svgEl('circle', { cx: m.ill.na * Math.cos(a), cy: -m.ill.na * Math.sin(a), r: 0.05, fill: orange }));
    } else if (outline) s.append(maskEdge((x, y) => illumHas(m.ill, x, y), [235, 104, 52, 255]));
    else s.append(maskImage((x, y) => illumHas(m.ill, x, y), [235, 104, 52, 130]));
    const pts = opts.points || illumSamples(m.ill, opts.n || 7);
    for (const [x, y] of pts) {
      s.append(svgEl('circle', { cx: x, cy: -y, r: 0.022, fill: outline ? orange : '#6e2410' }));
      if (show !== 'ill') s.append(svgEl('circle', { cx: -x, cy: y, r: 0.03, fill: 'none', stroke: orange, 'stroke-width': 0.01 }));
    }
  }
  if (opts.title) { const t = svgEl('title'); t.textContent = opts.title; s.prepend(t); }
  return s;
}

const sel = (val, options, on) => h('select', { onchange: e => on(e.target.value) }, ...options.map(([v, l]) => h('option', { value: v, selected: String(val) === String(v) }, l)));

// Editor for a list of pupil shapes (imaging/pupil.js). append: presets add to the list instead of replacing it.
export function shapeEditor(obj, key, presets, ch, title, hint, append = false) {
  const list = obj[key] || (obj[key] = []);
  const set = v => { obj[key] = v; ch(); };
  const num = (s, k, label, step = 0.01) => h('div', { class: 'field' }, h('label', {}, label),
    h('input', { type: 'number', step, value: s[k], onchange: e => { s[k] = +e.target.value; ch(); } }));
  const PARAMS = {
    circle: s => [h('div', { class: 'pair' }, num(s, 'cx', '중심 X'), num(s, 'cy', '중심 Y')), num(s, 'r', '반지름')],
    rect: s => [h('div', { class: 'pair' }, num(s, 'cx', '중심 X'), num(s, 'cy', '중심 Y')), h('div', { class: 'pair' }, num(s, 'w', 'X 폭'), num(s, 'h', 'Y 높이'))],
    ring: s => [h('div', { class: 'pair' }, num(s, 'cx', '중심 X'), num(s, 'cy', '중심 Y')), h('div', { class: 'pair' }, num(s, 'rIn', '안쪽 반지름'), num(s, 'rOut', '바깥 반지름'))],
    sector: s => [h('div', { class: 'pair' }, num(s, 'rIn', '안쪽 NA'), num(s, 'rOut', '바깥 NA')), h('div', { class: 'pair' }, num(s, 'az', '방향 (°, +X = 0)', 1), num(s, 'width', '폭 (°)', 1))],
  };
  return h('div', { class: 'shapes' },
    h('div', { class: 'small', style: 'font-weight:600;margin:8px 0 4px' }, title),
    h('div', { class: 'chips', style: 'margin-bottom:6px' }, ...presets.map(([name, make]) =>
      h('button', { class: 'ghost', onclick: () => set(append ? [...list, ...make()] : make()) }, name))),
    ...list.map((s, i) => h('div', { class: 'shape-card' },
      h('div', { class: 'pair' },
        sel(s.kind, Object.entries(SHAPE_KINDS), v => { list[i] = { kind: v, op: s.op, sym: s.sym, ...SHAPE_DEFAULTS[v] }; set(list); }),
        sel(s.op, [['add', '열기 (통과)'], ['cut', '막기 (차단)']], v => { s.op = v; ch(); })),
      ...PARAMS[s.kind](s),
      h('div', { style: 'display:flex;gap:6px;align-items:center' },
        h('label', { class: 'small', style: 'white-space:nowrap' }, '대칭 복사'), sel(s.sym || 'none', SYMS, v => { s.sym = v; ch(); }),
        h('button', { class: 'ghost', title: '이 도형 삭제', onclick: () => { list.splice(i, 1); set(list); } }, '삭제')))),
    h('div', { style: 'display:flex;gap:6px' },
      h('button', { class: 'ghost', onclick: () => set([...list, { kind: 'circle', op: append ? 'cut' : 'add', sym: 'none', ...SHAPE_DEFAULTS.circle }]) }, '+ 도형 추가'),
      append && list.length ? h('button', { class: 'ghost', onclick: () => set([]) }, '모두 지우기') : null),
    h('div', { class: 'small muted', style: 'margin-top:4px' }, hint + ' 좌표는 NA 단위(바깥 원 = NA 1, 수평), X·Y는 3D 그림의 축입니다.'));
}
