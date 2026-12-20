// Complex dense linear algebra for the in-browser RCWA engine (Lite): matrices of complex numbers stored as two
// row-major Float64Arrays (re, im). Products, LU solves and inverses, and the eigen-decomposition of a general
// complex matrix (Householder reduction to Hessenberg form, single-shift QR to Schur form, eigenvectors of the
// triangular factor by back substitution, as LAPACK's zgeev does).

export class CM {
  constructor(n, m = n, re = null, im = null) {
    this.n = n; this.m = m;
    this.re = re || new Float64Array(n * m);
    this.im = im || new Float64Array(n * m);
  }
  get(i, j) { const k = i * this.m + j; return [this.re[k], this.im[k]]; }
  set(i, j, a, b = 0) { const k = i * this.m + j; this.re[k] = a; this.im[k] = b; }
  clone() { return new CM(this.n, this.m, this.re.slice(), this.im.slice()); }
}

export function eye(n) {
  const A = new CM(n);
  for (let i = 0; i < n; i++) A.re[i * n + i] = 1;
  return A;
}

// C = A B
export function mul(A, B) {
  const n = A.n, p = A.m, m = B.m;
  if (p !== B.n) throw new Error(`mul: ${A.n}x${A.m} by ${B.n}x${B.m}`);
  const C = new CM(n, m), cr = C.re, ci = C.im, ar = A.re, ai = A.im, br = B.re, bi = B.im;
  for (let i = 0; i < n; i++) {
    const io = i * m, ia = i * p;
    for (let k = 0; k < p; k++) {
      const xr = ar[ia + k], xi = ai[ia + k];
      if (xr === 0 && xi === 0) continue;
      const ko = k * m;
      for (let j = 0; j < m; j++) {
        const yr = br[ko + j], yi = bi[ko + j];
        cr[io + j] += xr * yr - xi * yi;
        ci[io + j] += xr * yi + xi * yr;
      }
    }
  }
  return C;
}

export function add(A, B, s = 1) {           // A + s B (s real)
  const C = A.clone();
  for (let k = 0; k < C.re.length; k++) { C.re[k] += s * B.re[k]; C.im[k] += s * B.im[k]; }
  return C;
}
export function scale(A, s) {
  const C = A.clone();
  for (let k = 0; k < C.re.length; k++) { C.re[k] *= s; C.im[k] *= s; }
  return C;
}

// LU factorization with partial pivoting (in place on a copy): PA = LU.
export function lu(A) {
  const n = A.n, F = A.clone(), r = F.re, im = F.im, piv = new Int32Array(n);
  for (let k = 0; k < n; k++) {
    let p = k, best = -1;
    for (let i = k; i < n; i++) { const a = Math.hypot(r[i * n + k], im[i * n + k]); if (a > best) { best = a; p = i; } }
    piv[k] = p;
    if (p !== k) {
      for (let j = 0; j < n; j++) {
        let t = r[k * n + j]; r[k * n + j] = r[p * n + j]; r[p * n + j] = t;
        t = im[k * n + j]; im[k * n + j] = im[p * n + j]; im[p * n + j] = t;
      }
    }
    let dr = r[k * n + k], di = im[k * n + k];
    if (dr * dr + di * di < 1e-290) { r[k * n + k] = dr = 1e-145; im[k * n + k] = di = 0; }   // singular: keep finite
    const d2 = dr * dr + di * di, ir = dr / d2, ii = -di / d2;
    for (let i = k + 1; i < n; i++) {
      const o = i * n;
      const lr = r[o + k] * ir - im[o + k] * ii, li = r[o + k] * ii + im[o + k] * ir;
      r[o + k] = lr; im[o + k] = li;
      if (lr === 0 && li === 0) continue;
      const ko = k * n;
      for (let j = k + 1; j < n; j++) {
        const ur = r[ko + j], ui = im[ko + j];
        r[o + j] -= lr * ur - li * ui;
        im[o + j] -= lr * ui + li * ur;
      }
    }
  }
  return { n, F, piv };
}

// Solve A X = B from lu(A).
export function luSolve(L, B) {
  const n = L.n, m = B.m, r = L.F.re, im = L.F.im, X = B.clone(), xr = X.re, xi = X.im;
  for (let k = 0; k < n; k++) {
    const p = L.piv[k];
    if (p !== k) for (let j = 0; j < m; j++) {
      let t = xr[k * m + j]; xr[k * m + j] = xr[p * m + j]; xr[p * m + j] = t;
      t = xi[k * m + j]; xi[k * m + j] = xi[p * m + j]; xi[p * m + j] = t;
    }
  }
  for (let i = 0; i < n; i++) {                   // L y = b (unit diagonal)
    const io = i * n, xo = i * m;
    for (let k = 0; k < i; k++) {
      const lr = r[io + k], li = im[io + k];
      if (lr === 0 && li === 0) continue;
      const ko = k * m;
      for (let j = 0; j < m; j++) {
        const yr = xr[ko + j], yi = xi[ko + j];
        xr[xo + j] -= lr * yr - li * yi; xi[xo + j] -= lr * yi + li * yr;
      }
    }
  }
  for (let i = n - 1; i >= 0; i--) {              // U x = y
    const io = i * n, xo = i * m;
    for (let k = i + 1; k < n; k++) {
      const ur = r[io + k], ui = im[io + k];
      if (ur === 0 && ui === 0) continue;
      const ko = k * m;
      for (let j = 0; j < m; j++) {
        const yr = xr[ko + j], yi = xi[ko + j];
        xr[xo + j] -= ur * yr - ui * yi; xi[xo + j] -= ur * yi + ui * yr;
      }
    }
    const dr = r[io + i], di = im[io + i], d2 = dr * dr + di * di;
    const ir = dr / d2, ii = -di / d2;
    for (let j = 0; j < m; j++) {
      const yr = xr[xo + j], yi = xi[xo + j];
      xr[xo + j] = yr * ir - yi * ii; xi[xo + j] = yr * ii + yi * ir;
    }
  }
  return X;
}

export function inv(A) { return luSolve(lu(A), eye(A.n)); }

// Eigen-decomposition A V = V diag(w) of a general complex matrix: { wr, wi, V } (columns of V normalized).
export function eig(A0) {
  const n = A0.n;
  const H = A0.clone(), hr = H.re, hi = H.im;
  const Z = eye(n), zr = Z.re, zi = Z.im;
  // 1. Householder reduction to upper Hessenberg form, Z accumulates the reflections
  const vr = new Float64Array(n), vi = new Float64Array(n);
  for (let k = 0; k < n - 2; k++) {
    let nrm = 0;
    for (let i = k + 1; i < n; i++) nrm += hr[i * n + k] ** 2 + hi[i * n + k] ** 2;
    nrm = Math.sqrt(nrm);
    if (nrm < 1e-300) continue;
    const x0r = hr[(k + 1) * n + k], x0i = hi[(k + 1) * n + k], ax0 = Math.hypot(x0r, x0i);
    const ur = ax0 > 0 ? x0r / ax0 : 1, ui = ax0 > 0 ? x0i / ax0 : 0;   // phase of x0
    // v = x + phase * nrm e1 (alpha = -phase * nrm)
    let vn = 0;
    for (let i = k + 1; i < n; i++) { vr[i] = hr[i * n + k]; vi[i] = hi[i * n + k]; }
    vr[k + 1] += ur * nrm; vi[k + 1] += ui * nrm;
    for (let i = k + 1; i < n; i++) vn += vr[i] * vr[i] + vi[i] * vi[i];
    if (vn < 1e-300) continue;
    const f = 2 / vn;
    // H = (I - f v v^H) H : rows k+1.., all columns from k
    for (let j = k; j < n; j++) {
      let sr = 0, si = 0;                                   // s = v^H H[:, j]
      for (let i = k + 1; i < n; i++) { const a = hr[i * n + j], b = hi[i * n + j]; sr += vr[i] * a + vi[i] * b; si += vr[i] * b - vi[i] * a; }
      sr *= f; si *= f;
      for (let i = k + 1; i < n; i++) { hr[i * n + j] -= vr[i] * sr - vi[i] * si; hi[i * n + j] -= vr[i] * si + vi[i] * sr; }
    }
    // H = H (I - f v v^H) : all rows, columns k+1..
    for (let i = 0; i < n; i++) {
      let sr = 0, si = 0;                                   // s = H[i, :] v
      const o = i * n;
      for (let j = k + 1; j < n; j++) { const a = hr[o + j], b = hi[o + j]; sr += a * vr[j] - b * vi[j]; si += a * vi[j] + b * vr[j]; }
      sr *= f; si *= f;
      for (let j = k + 1; j < n; j++) { hr[o + j] -= sr * vr[j] + si * vi[j]; hi[o + j] -= si * vr[j] - sr * vi[j]; }
    }
    for (let i = 0; i < n; i++) {                          // Z = Z (I - f v v^H)
      let sr = 0, si = 0;
      const o = i * n;
      for (let j = k + 1; j < n; j++) { const a = zr[o + j], b = zi[o + j]; sr += a * vr[j] - b * vi[j]; si += a * vi[j] + b * vr[j]; }
      sr *= f; si *= f;
      for (let j = k + 1; j < n; j++) { zr[o + j] -= sr * vr[j] + si * vi[j]; zi[o + j] -= si * vr[j] - sr * vi[j]; }
    }
    for (let i = k + 2; i < n; i++) { hr[i * n + k] = 0; hi[i * n + k] = 0; }
  }
  // 2. single-shift QR iterations to the Schur form T = Z^H A Z (upper triangular), Givens rotations
  const EPS = 2.220446049250313e-16;
  let ihi = n - 1, its = 0, total = 0;
  const abs = (i, j) => Math.abs(hr[i * n + j]) + Math.abs(hi[i * n + j]);
  while (ihi >= 1) {
    let l = ihi;
    for (; l > 0; l--) {
      const s = abs(l - 1, l - 1) + abs(l, l);
      if (abs(l, l - 1) <= EPS * (s || 1)) { hr[l * n + l - 1] = 0; hi[l * n + l - 1] = 0; break; }
    }
    if (l === ihi) { ihi--; its = 0; continue; }
    if (++total > 60 * n) throw new Error('eig: QR did not converge');
    // shift: the eigenvalue of the trailing 2 x 2 block nearer H[ihi][ihi] (exceptional shifts now and then)
    let mr, mi;
    if (its > 0 && its % 10 === 0) {
      mr = hr[ihi * n + ihi] + 0.75 * Math.abs(hr[ihi * n + ihi - 1]); mi = hi[ihi * n + ihi];
    } else {
      const ar = hr[(ihi - 1) * n + ihi - 1], ai = hi[(ihi - 1) * n + ihi - 1];
      const br = hr[(ihi - 1) * n + ihi], bi = hi[(ihi - 1) * n + ihi];
      const cr = hr[ihi * n + ihi - 1], ci = hi[ihi * n + ihi - 1];
      const dr = hr[ihi * n + ihi], di = hi[ihi * n + ihi];
      // eigenvalues of [[a, b], [c, d]]: (a + d)/2 +- sqrt(((a - d)/2)^2 + b c)
      const hr2 = (ar - dr) / 2, hi2 = (ai - di) / 2;
      const tr = hr2 * hr2 - hi2 * hi2 + (br * cr - bi * ci), ti = 2 * hr2 * hi2 + (br * ci + bi * cr);
      const md = Math.hypot(tr, ti);
      let sr = Math.sqrt(Math.max(0, (md + tr) / 2)), si = Math.sqrt(Math.max(0, (md - tr) / 2));
      if (ti < 0) si = -si;
      const pr = (ar + dr) / 2, pi = (ai + di) / 2;
      const e1r = pr + sr, e1i = pi + si, e2r = pr - sr, e2i = pi - si;
      if (Math.hypot(e1r - dr, e1i - di) <= Math.hypot(e2r - dr, e2i - di)) { mr = e1r; mi = e1i; } else { mr = e2r; mi = e2i; }
    }
    its++;
    for (let k = l; k < ihi; k++) {
      let xr, xi, yr, yi;
      if (k === l) { xr = hr[k * n + k] - mr; xi = hi[k * n + k] - mi; yr = hr[(k + 1) * n + k]; yi = hi[(k + 1) * n + k]; }
      else { xr = hr[k * n + k - 1]; xi = hi[k * n + k - 1]; yr = hr[(k + 1) * n + k - 1]; yi = hi[(k + 1) * n + k - 1]; }
      const ax = Math.hypot(xr, xi), ay = Math.hypot(yr, yi), nr = Math.hypot(ax, ay);
      if (nr === 0) continue;
      let c, sr, si;
      if (ax === 0) { c = 0; sr = 1; si = 0; }
      else { c = ax / nr; const pr = xr / ax, pi = xi / ax; sr = (pr * yr + pi * yi) / nr; si = (pi * yr - pr * yi) / nr; }  // s = (x/|x|) conj(y) / nr
      // rows k, k+1: [c, s; -conj(s), c] applied from the left, columns from max(k-1, 0)
      for (let j = Math.max(k - 1, 0); j < n; j++) {
        const a = k * n + j, b = (k + 1) * n + j;
        const ar = hr[a], ai = hi[a], br = hr[b], bi = hi[b];
        hr[a] = c * ar + sr * br - si * bi; hi[a] = c * ai + sr * bi + si * br;
        hr[b] = -(sr * ar + si * ai) + c * br; hi[b] = -(sr * ai - si * ar) + c * bi;
      }
      // columns k, k+1: multiply by the conjugate transpose from the right
      const imax = Math.min(k + 2, ihi);
      for (let i = 0; i <= imax; i++) {
        const a = i * n + k, b = a + 1;
        const ar = hr[a], ai = hi[a], br = hr[b], bi = hi[b];
        hr[a] = c * ar + sr * br + si * bi; hi[a] = c * ai + sr * bi - si * br;
        hr[b] = -(sr * ar - si * ai) + c * br; hi[b] = -(sr * ai + si * ar) + c * bi;
      }
      for (let i = 0; i < n; i++) {
        const a = i * n + k, b = a + 1;
        const ar = zr[a], ai = zi[a], br = zr[b], bi = zi[b];
        zr[a] = c * ar + sr * br + si * bi; zi[a] = c * ai + sr * bi - si * br;
        zr[b] = -(sr * ar - si * ai) + c * br; zi[b] = -(sr * ai + si * ar) + c * bi;
      }
      if (k > l) { hr[(k + 1) * n + k - 1] = 0; hi[(k + 1) * n + k - 1] = 0; }
    }
  }
  // 3. eigenvectors of the triangular T by back substitution, then V = Z Y
  const wr = new Float64Array(n), wi = new Float64Array(n);
  for (let i = 0; i < n; i++) { wr[i] = hr[i * n + i]; wi[i] = hi[i * n + i]; }
  let tnorm = 0;
  for (let k = 0; k < n * n; k++) tnorm = Math.max(tnorm, Math.abs(hr[k]) + Math.abs(hi[k]));
  const smin = Math.max(EPS * tnorm, 1e-300);
  const Y = new CM(n), yr = Y.re, yi = Y.im;
  for (let k = n - 1; k >= 0; k--) {
    yr[k * n + k] = 1;
    for (let i = k - 1; i >= 0; i--) {
      let sr = 0, si = 0;
      for (let j = i + 1; j <= k; j++) {
        const tr = hr[i * n + j], ti = hi[i * n + j], ur = yr[j * n + k], ui = yi[j * n + k];
        sr += tr * ur - ti * ui; si += tr * ui + ti * ur;
      }
      let dr = hr[i * n + i] - wr[k], di = hi[i * n + i] - wi[k];
      if (Math.hypot(dr, di) < smin) { dr = smin; di = 0; }
      const d2 = dr * dr + di * di;
      yr[i * n + k] = -(sr * dr + si * di) / d2; yi[i * n + k] = -(si * dr - sr * di) / d2;
    }
  }
  const V = mul(Z, Y);
  for (let j = 0; j < n; j++) {
    let s = 0;
    for (let i = 0; i < n; i++) s += V.re[i * n + j] ** 2 + V.im[i * n + j] ** 2;
    s = 1 / Math.sqrt(s || 1);
    for (let i = 0; i < n; i++) { V.re[i * n + j] *= s; V.im[i * n + j] *= s; }
  }
  return { wr, wi, V };
}
