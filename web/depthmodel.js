// Depth <-> time model of a voxel grid for reading the results: laterally averaged (Voigt) longitudinal speed per
// row, one-way travel time from the surface tau(z), the main boundaries (where the void fraction changes, e.g. hole
// bottoms, and the top of the substrate block), expected echo paths and arrival times, and whether the structure is
// layered enough for a single time <-> depth mapping.
import { matProps } from './stageCell.js';

export function depthModel(app, g, sourceDepth = 0, extra = 300) {
  const { nx, ny, nz, hz, ids, mats } = g, n = nx * ny;
  const P = mats.map(m => matProps(app, m) || { rho: 2300, vL: 6000 });
  const v = new Float64Array(nz), voidF = new Float64Array(nz);
  let complex = false;
  for (let k = 0; k < nz; k++) {
    const cnt = new Array(mats.length + 1).fill(0);
    for (let q = 0; q < n; q++) cnt[ids[k * n + q]]++;
    let rho = 0, M = 0;
    for (let m = 1; m <= mats.length; m++) { const f = cnt[m] / n; rho += f * P[m - 1].rho; M += f * P[m - 1].rho * P[m - 1].vL ** 2; }
    voidF[k] = cnt[0] / n;
    v[k] = rho > 0 ? Math.sqrt(M / rho) : NaN;
    // laterally mixed solids of clearly different speed -> no single time <-> depth mapping
    const solids = [];
    for (let m = 1; m <= mats.length; m++) if (cnt[m] / n > 0.05) solids.push(P[m - 1].vL);
    if (solids.length > 1 && Math.max(...solids) / Math.min(...solids) > 1.15) complex = true;
  }
  // one-way travel time (ps) at row boundaries z = k hz, extended into the substrate
  const nAll = nz + Math.round(extra / hz), tau = new Float64Array(nAll + 1);
  for (let k = 0; k < nAll; k++) {
    const vk = v[Math.min(k, nz - 1)];
    tau[k + 1] = tau[k] + (Number.isFinite(vk) ? hz / (vk * 1e-3) : 0);   // vk m/s = vk * 1e-3 nm/ps
  }
  const tauAt = z => { const f = Math.max(0, Math.min(nAll, z / hz)), i = Math.floor(Math.min(f, nAll - 1e-9)); return tau[i] + (tau[Math.min(i + 1, nAll)] - tau[i]) * (f - i); };
  const zAt = t => {     // inverse of tau (t >= 0, from the surface)
    if (t <= 0) return 0;
    let i = 0; while (i < nAll && tau[i + 1] < t) i++;
    if (i >= nAll) return null;
    return (i + (t - tau[i]) / (tau[i + 1] - tau[i] || 1)) * hz;
  };
  // main boundaries
  const bounds = [];
  for (let k = 1; k < nz; k++) {
    const d = voidF[k] - voidF[k - 1];
    if (Math.abs(d) > 0.05 && voidF[k - 1] < 0.999) bounds.push({ z: k * hz, label: d < 0 ? '홀 바닥 (빈 공간 끝)' : '빈 공간 시작' });
  }
  let kb = nz - 1;
  const same = (a, b) => { for (let q = 0; q < n; q++) if (ids[a * n + q] !== ids[b * n + q]) return false; return true; };
  while (kb > 0 && same(kb - 1, nz - 1)) kb--;
  if (kb > 0) bounds.push({ z: kb * hz, label: '기판 경계' });
  const zs = sourceDepth, ts = tauAt(zs);
  // echo: source -> boundary below -> back to the surface
  const echoes = bounds.filter(b => b.z > zs + hz).map(b => ({ ...b, t: (tauAt(b.z) - ts) + tauAt(b.z) }));
  const path = b => {
    const pts = [], m = 40;
    for (let i = 0; i <= m; i++) { const z = zs + (b.z - zs) * i / m; pts.push([tauAt(z) - ts, z]); }
    const t1 = tauAt(b.z) - ts;
    for (let i = 1; i <= m; i++) { const z = b.z * (1 - i / m); pts.push([t1 + tauAt(b.z) - tauAt(z), z]); }
    return pts;
  };
  const upDirect = () => { const pts = []; for (let i = 0; i <= 40; i++) { const z = zs * (1 - i / 40); pts.push([ts - tauAt(z), z]); } return pts; };
  return {
    v, voidF, tau, tauAt, zAt, bounds, echoes, path, upDirect, zs, complex, depth: nz * hz,
    // time -> depth for the signal chart: 'round' = depth of the reflector of a first echo, 'oneway' = where the
    // pulse is (moving down from a shallow source, up from a deep one)
    timeToDepth(t, mode) {
      if (mode === 'round') {
        let lo = zs, hi = nAll * hz;
        const f = z => tauAt(z) - ts + tauAt(z) - t;
        if (f(lo) > 0 || f(hi) < 0) return null;
        for (let i = 0; i < 40; i++) { const mid = (lo + hi) / 2; if (f(mid) > 0) hi = mid; else lo = mid; }
        return (lo + hi) / 2;
      }
      return zs < 0.5 * nz * hz ? zAt(ts + t) : zAt(Math.max(0, ts - t));
    },
    depthToTime(z, mode) {
      if (mode === 'round') return z < zs ? null : tauAt(z) - ts + tauAt(z);
      return zs < 0.5 * nz * hz ? (z < zs ? null : tauAt(z) - ts) : (z > zs ? null : ts - tauAt(z));
    },
  };
}
