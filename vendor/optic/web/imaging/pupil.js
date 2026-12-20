// Pupil shapes for illumination and collection apertures. Pupil coordinates are direction cosines
// (x = sin(theta) cos(phi), y = sin(theta) sin(phi)), so a radius is an NA and the unit circle is NA 1.
// X and Y are the structure axes of the 3D view.
//
// A custom aperture is a list of shapes. Each shape is 'add' (opening) or 'cut' (stop) and may be repeated
// symmetrically. A point is open if it lies in at least one 'add' shape (or there are none) and in no 'cut'.
//   circle { cx, cy, r }            rect { cx, cy, w, h } (w along X, h along Y)
//   ring   { cx, cy, rIn, rOut }    sector { rIn, rOut, az, width } (degrees, az measured from +X toward +Y)
//   sym: 'none' | 'x' (mirror x -> -x) | 'y' (mirror y -> -y) | 'xy' (both) | 'rot4' (four 90 deg turns)

export const SHAPE_KINDS = { circle: '원', rect: '사각형 (슬릿)', ring: '고리', sector: '부채꼴' };
export const SYMS = [['none', '없음'], ['x', 'X 대칭 (±X)'], ['y', 'Y 대칭 (±Y)'], ['xy', 'X·Y 대칭 (4곳)'], ['rot4', '90° 회전 (4곳)']];
export const SHAPE_DEFAULTS = {
  circle: { cx: 0.6, cy: 0, r: 0.15 },
  rect: { cx: 0, cy: 0, w: 1.8, h: 0.2 },
  ring: { cx: 0, cy: 0, rIn: 0.6, rOut: 0.8 },
  sector: { rIn: 0.5, rOut: 0.9, az: 0, width: 40 },
};

function inBase(s, x, y) {
  switch (s.kind) {
    case 'circle': return Math.hypot(x - s.cx, y - s.cy) <= s.r + 1e-9;
    case 'rect': return Math.abs(x - s.cx) <= s.w / 2 + 1e-9 && Math.abs(y - s.cy) <= s.h / 2 + 1e-9;
    case 'ring': { const r = Math.hypot(x - s.cx, y - s.cy); return r >= s.rIn - 1e-9 && r <= s.rOut + 1e-9; }
    case 'sector': {
      const r = Math.hypot(x, y);
      if (r < s.rIn - 1e-9 || r > s.rOut + 1e-9) return false;
      if (r < 1e-12) return s.rIn <= 0;
      const d = ((Math.atan2(y, x) * 180 / Math.PI - s.az) % 360 + 540) % 360 - 180;
      return Math.abs(d) <= s.width / 2 + 1e-9;
    }
  }
  return false;
}

// The shape including its symmetric copies (a copy of a point is tested against the base shape).
export function inShape(s, x, y) {
  switch (s.sym) {
    case 'x': return inBase(s, x, y) || inBase(s, -x, y);
    case 'y': return inBase(s, x, y) || inBase(s, x, -y);
    case 'xy': return inBase(s, x, y) || inBase(s, -x, y) || inBase(s, x, -y) || inBase(s, -x, -y);
    case 'rot4': return inBase(s, x, y) || inBase(s, y, -x) || inBase(s, -x, -y) || inBase(s, -y, x);
    default: return inBase(s, x, y);
  }
}

export function inShapes(shapes, x, y) {
  let add = false, anyAdd = false;
  for (const s of shapes) {
    if (s.op === 'cut') { if (inShape(s, x, y)) return false; }
    else { anyAdd = true; if (!add && inShape(s, x, y)) add = true; }
  }
  return anyAdd ? add : true;
}

const azOK = (x, y, center, width) => Math.abs(((Math.atan2(y, x) * 180 / Math.PI - center) % 360 + 540) % 360 - 180) <= width / 2;

// Illumination: { type: 'disk'|'ring'|'custom'|'oblique', naIn, naOut, poles, azimuth, spread, shapes }
export function illumHas(ill, x, y) {
  const na = Math.hypot(x, y);
  if (ill.type === 'custom') return na <= 0.99 + 1e-9 && inShapes(ill.shapes || [], x, y) && (ill.shapes || []).length > 0;
  const lo = ill.type === 'disk' ? -1 : ill.naIn;
  if (na > ill.naOut + 1e-9 || na < lo - 1e-9) return false;
  if (ill.poles && ill.poles < 360 && na > 0) {
    let ok = false;
    for (let k = 0; k < ill.poles; k++) if (azOK(x, y, ill.azimuth + k * 360 / ill.poles, ill.spread)) ok = true;
    if (!ok) return false;
  }
  return true;
}

// Collection: lens NA, central obscuration, optional azimuth block, optional extra shapes (openings / stops).
export function collectHas(col, x, y) {
  const na = Math.hypot(x, y);
  if (na > col.na + 1e-9 || na < (col.naIn || 0) - 1e-9) return false;
  if (col.azimuthBlock && azOK(x, y, col.azimuthBlock.center, col.azimuthBlock.width)) return false;
  if (col.shapes?.length && !inShapes(col.shapes, x, y)) return false;
  return true;
}

// Largest NA used by the illumination (for grid sizes and resolution estimates).
export function illumMaxNA(ill) {
  if (ill.type === 'oblique') return ill.na;
  if (ill.type !== 'custom') return ill.naOut;
  let mx = 0;
  forGrid(81, (x, y) => { if (illumHas(ill, x, y)) mx = Math.max(mx, Math.hypot(x, y)); });
  return mx;
}

export function forGrid(n, f) {
  for (let j = 0; j < n; j++) for (let i = 0; i < n; i++) {
    const x = -1 + (2 * i + 1) / n, y = -1 + (2 * j + 1) / n;
    if (x * x + y * y <= 1) f(x, y);
  }
}

// Ready-made apertures. Illumination presets replace the shape list; collection presets are stops (cuts).
export const ILL_PRESETS = [
  ['X 다이폴', () => [{ kind: 'circle', op: 'add', sym: 'x', cx: 0.7, cy: 0, r: 0.15 }]],
  ['Y 다이폴', () => [{ kind: 'circle', op: 'add', sym: 'y', cx: 0, cy: 0.7, r: 0.15 }]],
  ['쿼드폴 +', () => [{ kind: 'circle', op: 'add', sym: 'rot4', cx: 0.7, cy: 0, r: 0.15 }]],
  ['쿼드폴 ×', () => [{ kind: 'circle', op: 'add', sym: 'xy', cx: 0.5, cy: 0.5, r: 0.15 }]],
  ['X 슬릿', () => [{ kind: 'rect', op: 'add', sym: 'none', cx: 0, cy: 0, w: 1.8, h: 0.2 }]],
  ['Y 슬릿', () => [{ kind: 'rect', op: 'add', sym: 'none', cx: 0, cy: 0, w: 0.2, h: 1.8 }]],
  ['십자', () => [{ kind: 'rect', op: 'add', sym: 'none', cx: 0, cy: 0, w: 1.8, h: 0.2 }, { kind: 'rect', op: 'add', sym: 'none', cx: 0, cy: 0, w: 0.2, h: 1.8 }]],
  ['X 방향 부채꼴', () => [{ kind: 'sector', op: 'add', sym: 'x', rIn: 0.6, rOut: 0.9, az: 0, width: 40 }]],
];
export const COL_PRESETS = [
  ['X 띠 차단', () => [{ kind: 'rect', op: 'cut', sym: 'none', cx: 0, cy: 0, w: 2, h: 0.2 }]],
  ['Y 띠 차단', () => [{ kind: 'rect', op: 'cut', sym: 'none', cx: 0, cy: 0, w: 0.2, h: 2 }]],
  ['십자 차단', () => [{ kind: 'rect', op: 'cut', sym: 'none', cx: 0, cy: 0, w: 2, h: 0.2 }, { kind: 'rect', op: 'cut', sym: 'none', cx: 0, cy: 0, w: 0.2, h: 2 }]],
  ['-X 절반 차단', () => [{ kind: 'rect', op: 'cut', sym: 'none', cx: -0.5, cy: 0, w: 1, h: 2 }]],
  ['X 쪽만 열기', () => [{ kind: 'sector', op: 'add', sym: 'x', rIn: 0, rOut: 1, az: 0, width: 60 }]],
];
