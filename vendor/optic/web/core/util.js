// Small shared helpers (DOM, scheduling, math).

export const $ = (s, r = document) => r.querySelector(s);
export const $$ = (s, r = document) => [...r.querySelectorAll(s)];

export function h(tag, props = {}, ...kids) {
  const e = document.createElement(tag);
  for (const [k, v] of Object.entries(props || {})) {
    if (k === 'class') e.className = v;
    else if (k === 'style') e.style.cssText = v;
    else if (k === 'value') e.value = v;
    else if (k === 'checked') e.checked = !!v;
    else if (k === 'html') e.innerHTML = v;
    else if (k.startsWith('on')) e.addEventListener(k.slice(2), v);
    else if (v === true) e.setAttribute(k, '');
    else if (v !== false && v != null) e.setAttribute(k, v);
  }
  for (const c of kids.flat()) if (c != null && c !== false) e.append(c.nodeType ? c : String(c));
  return e;
}

// Let replaceChildren / append skip null and false like h() does (conditional children in the UI code).
for (const k of ['replaceChildren', 'append']) {
  const orig = Element.prototype[k];
  Element.prototype[k] = function (...kids) { return orig.apply(this, kids.filter(c => c != null && c !== false)); };
}

export const svgEl = (tag, attrs = {}) => {
  const e = document.createElementNS('http://www.w3.org/2000/svg', tag);
  for (const [k, v] of Object.entries(attrs)) e.setAttribute(k, v);
  return e;
};

// Yield to the event loop without the 4 ms clamp of setTimeout.
const tickCh = new MessageChannel(); const tickQ = [];
tickCh.port1.onmessage = () => tickQ.shift()?.();
export const tick = () => new Promise(r => { tickQ.push(r); tickCh.port2.postMessage(0); });
// Like tick(), but at most every ~60 ms take a setTimeout turn so the browser can paint (progress, overlays).
let lastPaint = 0;
export const yieldPaint = () => {
  const t = performance.now();
  if (t - lastPaint < 60) return tick();
  lastPaint = t;
  return new Promise(r => setTimeout(r, 0));
};

export const clamp = (v, a, b) => Math.min(b, Math.max(a, v));
export const fmtNum = (v, d = 2) => {
  if (!isFinite(v)) return '—';
  const a = Math.abs(v);
  if (a !== 0 && (a < 1e-3 || a >= 1e5)) return v.toExponential(1);
  return (+v.toFixed(d)).toString();
};

// Stable short hash of any JSON-able value (cache keys).
export function hashOf(v) {
  const s = typeof v === 'string' ? v : JSON.stringify(v);
  let h1 = 0x811c9dc5, h2 = 0x01000193;
  for (let i = 0; i < s.length; i++) {
    const c = s.charCodeAt(i);
    h1 = Math.imul(h1 ^ c, 16777619);
    h2 = Math.imul(h2 + c, 2246822519) ^ (h2 >>> 13);
  }
  return (h1 >>> 0).toString(36) + (h2 >>> 0).toString(36);
}

// Mulberry32 seeded random generator and a standard normal sampler.
export function rng(seed = 1) {
  let a = seed >>> 0;
  const u = () => {
    a = (a + 0x6D2B79F5) >>> 0;
    let t = a;
    t = Math.imul(t ^ (t >>> 15), t | 1);
    t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
  let spare = null;
  u.normal = () => {
    if (spare !== null) { const s = spare; spare = null; return s; }
    let x, y, r;
    do { x = 2 * u() - 1; y = 2 * u() - 1; r = x * x + y * y; } while (r === 0 || r >= 1);
    const f = Math.sqrt(-2 * Math.log(r) / r);
    spare = y * f; return x * f;
  };
  return u;
}
