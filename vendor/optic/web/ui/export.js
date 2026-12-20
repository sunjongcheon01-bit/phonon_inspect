// Saving results: files (CSV with a BOM so Excel reads Korean, JSON, PNG) and short videos of animated canvases.

export function download(blob, name) {
  const a = document.createElement('a');
  a.href = URL.createObjectURL(blob); a.download = name;
  document.body.append(a); a.click(); a.remove();
  setTimeout(() => URL.revokeObjectURL(a.href), 4000);
}

export const safeName = s => String(s || 'result').replace(/[\\/:*?"<>|\s]+/g, '_');

// rows: arrays of cells (numbers are written with full precision)
export function saveCSV(rows, name) {
  const cell = v => (v == null ? '' : typeof v === 'number' ? (Number.isFinite(v) ? String(v) : '') : /[",\n]/.test(String(v)) ? `"${String(v).replace(/"/g, '""')}"` : String(v));
  download(new Blob(['﻿' + rows.map(r => r.map(cell).join(',')).join('\r\n')], { type: 'text/csv;charset=utf-8' }), name);
}

export function saveJSON(obj, name) {
  download(new Blob([JSON.stringify(obj)], { type: 'application/json' }), name);
}

export function savePNG(canvas, name) {
  canvas.toBlob(b => b && download(b, name), 'image/png');
}

// Records the given (animated) canvases side by side for `seconds` and saves a video (MP4 where the browser can
// encode it, else WebM). Resolves when the file is saved.
export async function recordCanvases(canvases, seconds, name, onProgress) {
  const gap = 12, W = canvases.reduce((s, c) => s + c.width, 0) + gap * (canvases.length - 1), H = Math.max(...canvases.map(c => c.height));
  const off = document.createElement('canvas'); off.width = W; off.height = H;
  const g = off.getContext('2d');
  const types = ['video/mp4;codecs=avc1.42E01E', 'video/mp4', 'video/webm;codecs=vp9', 'video/webm'];
  const type = types.find(t => window.MediaRecorder?.isTypeSupported?.(t));
  if (!type) throw new Error('이 브라우저는 동영상 녹화를 지원하지 않습니다 (Chrome 또는 Edge를 쓰세요)');
  const stream = off.captureStream(30);
  const rec = new MediaRecorder(stream, { mimeType: type, videoBitsPerSecond: 6e6 });
  const chunks = [];
  rec.ondataavailable = e => e.data.size && chunks.push(e.data);
  const done = new Promise(res => (rec.onstop = res));
  let run = true;
  const t0 = performance.now();
  const frame = () => {
    if (!run) return;
    g.fillStyle = '#fff'; g.fillRect(0, 0, W, H);
    let x = 0;
    for (const c of canvases) { g.drawImage(c, x, 0); x += c.width + gap; }
    onProgress?.(Math.min(1, (performance.now() - t0) / 1000 / seconds));
    requestAnimationFrame(frame);
  };
  frame();
  rec.start(200);
  await new Promise(r => setTimeout(r, seconds * 1000));
  run = false; rec.stop();
  await done;
  const ext = type.startsWith('video/mp4') ? 'mp4' : 'webm';
  download(new Blob(chunks, { type: type.split(';')[0] }), `${name}.${ext}`);
  return ext;
}

/* ---------------- GIF ---------------- */

// Palette of up to 256 colors from sample frames: the most frequent colors at 5 bits per channel, and a lookup
// table from the 15-bit color to the nearest palette entry (filled lazily).
function makePalette(frames) {
  const cnt = new Uint32Array(32768);
  for (const d of frames) for (let k = 0; k < d.length; k += 4) cnt[((d[k] >> 3) << 10) | ((d[k + 1] >> 3) << 5) | (d[k + 2] >> 3)]++;
  const keys = [];
  for (let i = 0; i < 32768; i++) if (cnt[i]) keys.push(i);
  keys.sort((a, b) => cnt[b] - cnt[a]);
  const pal = keys.slice(0, 256).map(k => [((k >> 10) & 31) * 8 + 4, ((k >> 5) & 31) * 8 + 4, (k & 31) * 8 + 4]);
  while (pal.length < 2) pal.push([0, 0, 0]);
  const lut = new Int16Array(32768).fill(-1);
  const index = (r, g, b) => {
    const key = ((r >> 3) << 10) | ((g >> 3) << 5) | (b >> 3);
    let v = lut[key];
    if (v < 0) {
      let best = 0, bd = Infinity;
      for (let i = 0; i < pal.length; i++) { const p = pal[i], d = (p[0] - r) ** 2 + (p[1] - g) ** 2 + (p[2] - b) ** 2; if (d < bd) { bd = d; best = i; } }
      v = lut[key] = best;
    }
    return v;
  };
  return { pal, index };
}

// GIF LZW compression of 8-bit indices, appended to `out` as data sub-blocks (variable code size up to 12 bits,
// a clear code when the table is full).
function lzw(ix, out) {
  const min = 8, clear = 256, eoi = 257;
  let size = min + 1, next = eoi + 1, dict = new Map(), acc = 0, nb = 0;
  const bytes = [];
  const emit = code => {
    acc |= code << nb; nb += size;
    while (nb >= 8) { bytes.push(acc & 255); acc >>>= 8; nb -= 8; }
  };
  emit(clear);
  let prefix = ix[0];
  for (let i = 1; i < ix.length; i++) {
    const k = ix[i], key = prefix * 256 + k, c = dict.get(key);
    if (c !== undefined) { prefix = c; continue; }
    emit(prefix);
    if (next < 4096) {
      if (next > (1 << size) - 1 && size < 12) size++;
      dict.set(key, next++);
    } else {
      emit(clear);
      dict = new Map(); size = min + 1; next = eoi + 1;
    }
    prefix = k;
  }
  emit(prefix);
  if (next > (1 << size) - 1 && size < 12) size++;
  emit(eoi);
  if (nb > 0) bytes.push(acc & 255);
  out.push(min);
  for (let i = 0; i < bytes.length; i += 255) { const n = Math.min(255, bytes.length - i); out.push(n); for (let j = 0; j < n; j++) out.push(bytes[i + j]); }
  out.push(0);
}

// Encodes RGBA frames (all W x H) as a GIF; delay per frame in 1/100 s; loops: 0 = forever, 1 = play once,
// n = play n times.
export function encodeGIF(frames, W, H, delay, onProgress, loops = 0) {
  const { pal, index } = makePalette(frames.filter((_, i) => i % Math.max(1, Math.floor(frames.length / 6)) === 0));
  const out = [];
  const str = s => { for (const ch of s) out.push(ch.charCodeAt(0)); };
  const u16 = v => out.push(v & 255, (v >> 8) & 255);
  str('GIF89a'); u16(W); u16(H); out.push(0xf7, 0, 0);                                 // global color table, 256 entries
  for (let i = 0; i < 256; i++) { const p = pal[i] || [0, 0, 0]; out.push(p[0], p[1], p[2]); }
  if (loops !== 1) { out.push(0x21, 0xff, 11); str('NETSCAPE2.0'); out.push(3, 1); u16(loops ? loops - 1 : 0); out.push(0); }   // repeat count
  frames.forEach((d, f) => {
    out.push(0x21, 0xf9, 4, 0x04, delay & 255, (delay >> 8) & 255, 0, 0);                 // graphic control
    out.push(0x2c); u16(0); u16(0); u16(W); u16(H); out.push(0);
    const ix = new Uint8Array(W * H);
    for (let k = 0, p = 0; k < ix.length; k++, p += 4) ix[k] = index(d[p], d[p + 1], d[p + 2]);
    lzw(ix, out);
    onProgress?.((f + 1) / frames.length);
  });
  out.push(0x3b);
  return new Uint8Array(out);
}

// Saves a GIF of animated canvases (side by side) over one animation period: renderAt(f) draws the animation at
// period fraction f (0..1) synchronously, so every frame lands on its exact phase and the loop is seamless.
// opts: { frames (per period), delay (1/100 s per frame), maxW (px, 0 = full size), loops (0 = forever) }.
// Resolves with the file size.
export async function recordGIF(canvases, renderAt, name, onProgress, { frames = 24, delay = 7, maxW = 760, loops = 0 } = {}) {
  const gap = 12, W0 = canvases.reduce((s, c) => s + c.width, 0) + gap * (canvases.length - 1), H0 = Math.max(...canvases.map(c => c.height));
  const sc = maxW ? Math.min(1, maxW / W0) : 1, W = Math.max(1, Math.round(W0 * sc)), H = Math.max(1, Math.round(H0 * sc));
  const off = document.createElement('canvas'); off.width = W; off.height = H;
  const g = off.getContext('2d', { willReadFrequently: true });
  const shots = [];
  for (let f = 0; f < frames; f++) {
    renderAt(f / frames);
    g.fillStyle = '#fff'; g.fillRect(0, 0, W, H);
    let x = 0;
    for (const c of canvases) { g.drawImage(c, x, 0, c.width * sc, c.height * sc); x += (c.width + gap) * sc; }
    shots.push(g.getImageData(0, 0, W, H).data);
    onProgress?.(0.3 * (f + 1) / frames);
    if (f % 6 === 5) await new Promise(r => setTimeout(r, 0));
  }
  const bytes = encodeGIF(shots, W, H, Math.max(2, Math.round(delay)), p => onProgress?.(0.3 + 0.7 * p), loops);
  download(new Blob([bytes], { type: 'image/gif' }), `${name}.gif`);
  return { size: bytes.length, W, H };
}
