// Minimal GIF89a encoder: 256-colour global palette, LZW (min code size 8), looping, one delay for all frames.
// frames: Uint8Array of palette indices (w * h) each; pal: [[r, g, b] x 256]; delayCs: 1/100 s.
function lzw(minCode, px) {
  const clear = 1 << minCode, eoi = clear + 1, out = [];
  let size = minCode + 1, next = eoi + 1, cur = 0, bits = 0;
  const dict = new Map();
  const write = c => { cur |= c << bits; bits += size; while (bits >= 8) { out.push(cur & 255); cur >>>= 8; bits -= 8; } };
  write(clear);
  let prefix = px[0];
  for (let i = 1; i < px.length; i++) {
    const k = px[i], key = prefix * 256 + k, v = dict.get(key);
    if (v !== undefined) { prefix = v; continue; }
    write(prefix);
    if (next < 4096) {
      if (next >= (1 << size) && size < 12) size++;
      dict.set(key, next++);
    } else { write(clear); dict.clear(); next = eoi + 1; size = minCode + 1; }
    prefix = k;
  }
  write(prefix);
  if (next >= (1 << size) && size < 12) size++;
  write(eoi);
  if (bits > 0) out.push(cur & 255);
  return out;
}

export function encodeGIF(frames, w, hgt, pal, delayCs) {
  const b = [];
  const u16 = v => b.push(v & 255, (v >> 8) & 255);
  for (const c of 'GIF89a') b.push(c.charCodeAt(0));
  u16(w); u16(hgt); b.push(0xF7, 0, 0);
  for (let i = 0; i < 256; i++) b.push(...(pal[i] || [0, 0, 0]));
  b.push(0x21, 0xFF, 0x0B); for (const c of 'NETSCAPE2.0') b.push(c.charCodeAt(0)); b.push(3, 1, 0, 0, 0);
  for (const px of frames) {
    b.push(0x21, 0xF9, 4, 0); u16(delayCs); b.push(0, 0);
    b.push(0x2C); u16(0); u16(0); u16(w); u16(hgt); b.push(0);
    b.push(8);
    const data = lzw(8, px);
    for (let i = 0; i < data.length; i += 255) { const n = Math.min(255, data.length - i); b.push(n); for (let j = 0; j < n; j++) b.push(data[i + j]); }
    b.push(0);
  }
  b.push(0x3B);
  return new Uint8Array(b);
}
