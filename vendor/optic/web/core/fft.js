// In-place radix-2 complex FFT on separate re/im Float64Arrays, and a 2D version (N x N, N power of two).
const cache = new Map();
function tables(n) {
  let t = cache.get(n);
  if (t) return t;
  const rev = new Uint32Array(n), bits = Math.log2(n);
  for (let i = 0; i < n; i++) { let r = 0; for (let b = 0; b < bits; b++) r |= ((i >> b) & 1) << (bits - 1 - b); rev[i] = r; }
  const cos = new Float64Array(n / 2), sin = new Float64Array(n / 2);
  for (let i = 0; i < n / 2; i++) { cos[i] = Math.cos(2 * Math.PI * i / n); sin[i] = Math.sin(2 * Math.PI * i / n); }
  t = { rev, cos, sin }; cache.set(n, t);
  return t;
}

// sign = -1 forward (exp(-i...)), +1 inverse (exp(+i...)); no normalization.
export function fft1(re, im, sign, off = 0, stride = 1, n = re.length) {
  const { rev, cos, sin } = tables(n);
  for (let i = 0; i < n; i++) {
    const j = rev[i];
    if (j > i) {
      const a = off + i * stride, b = off + j * stride;
      let t = re[a]; re[a] = re[b]; re[b] = t;
      t = im[a]; im[a] = im[b]; im[b] = t;
    }
  }
  for (let size = 2; size <= n; size *= 2) {
    const half = size / 2, step = n / size;
    for (let i = 0; i < n; i += size) {
      for (let k = 0; k < half; k++) {
        const wr = cos[k * step], wi = sign * sin[k * step];
        const a = off + (i + k) * stride, b = off + (i + k + half) * stride;
        const xr = re[b] * wr - im[b] * wi, xi = re[b] * wi + im[b] * wr;
        re[b] = re[a] - xr; im[b] = im[a] - xi;
        re[a] += xr; im[a] += xi;
      }
    }
  }
}

export function fft2(re, im, n, sign) {
  for (let r = 0; r < n; r++) fft1(re, im, sign, r * n, 1, n);
  for (let c = 0; c < n; c++) fft1(re, im, sign, c, n, n);
}
