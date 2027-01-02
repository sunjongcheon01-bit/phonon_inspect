// How far two runs with voxels d and d / 2 agree, and what follows for the voxel (cellCheck.js). A wave d is too coarse for comes out slightly
// slow, by (its wave number x d)^2 / 24, so the delay grows with d^2, with the frequency and with the time: the late, high part of a signal goes first.
// The largest difference of a real signal shrinks less than d^2 while it is large: a 40 nm contact, defect's part, against dx 0.625 nm: 52, 23, 5 % with
// 5, 2.5, 1.25 nm (tests/test_cells.py). Power 1.4 foretells 23 % for the second from the first two runs.
const P = 2 ** 1.4;
export const FAR = 0.1;                                          // a difference above this is worth a smaller voxel
const FREQ = [400, 300, 250, 200, 150, 120, 100, 80, 60, 50, 40, 30, 20];      // GHz

const peak = y => y.reduce((m, v) => Math.max(m, Math.abs(v)), 0);
const at = (t, y, x) => { const u = (x - t[0]) / (t[1] - t[0]), j = Math.max(0, Math.min(t.length - 2, Math.floor(u))); return y[j] + (u - j) * (y[j + 1] - y[j]); };

/** Largest difference of the curves (t, y) and (T, Y) over the largest of the second. */
export function apart(t, y, T, Y) {
  const end = Math.min(t[t.length - 1], T[T.length - 1]);
  let d = 0;
  for (let i = 0; i < T.length && T[i] <= end; i++) d = Math.max(d, Math.abs(at(t, y, T[i]) - Y[i]));
  return d / (peak(Y) || 1);
}

// what is left below about f GHz (a Gaussian: half at f); t in ps
export function below(t, y, f) {
  const dt = t[1] - t[0], s = Math.sqrt(Math.log(2) / 2) / Math.PI / (f * 1e-3) / dt, n = Math.ceil(4 * s), w = Array.from({ length: 2 * n + 1 }, (_, i) => Math.exp(-0.5 * ((i - n) / s) ** 2));
  return Float64Array.from(y, (_, i) => {
    let a = 0, b = 0;
    for (let q = Math.max(-n, -i); q <= n && i + q < y.length; q++) { a += w[q + n] * y[i + q]; b += w[q + n]; }
    return a / b;
  });
}

/** The voxel to take for `want` (null: below d / 2) in place of d: in steps of 0.5 nm, never more than was asked for; null when there is no smaller one. */
export function finer(d, want) {
  const v = want == null ? d / 2 : Math.max(0.5, Math.floor(want * 2 + 1e-6) / 2);
  return v >= 0.5 && v < d ? v : null;
}

/** off: difference of the curves; clean: the frequency (GHz) below which they agree within FAR (0: none, Infinity: all);
 *  left: the error to expect that is left with d / 2; want: the voxel for an error of FAR, null when the curves are too far apart to tell. */
export function judge(d, t, y, T, Y) {
  const off = apart(t, y, T, Y), top = peak(Y);
  const clean = off <= FAR ? Infinity : FREQ.find(f => { const Z = below(T, Y, f); return peak(Z) > 0.05 * top && apart(t, below(t, y, f), T, Z) <= FAR; }) || 0;
  return { off, clean, left: off / (P - 1), want: off > 0.7 ? null : d * (FAR / Math.max(off * P / (P - 1), 1e-9)) ** (1 / 1.4) };
}
