// Unit cell from the process steps: every patterned step repeats with its own pitch (lines: one pitch across the
// lines; hole / island / rectangle / placed arrays: X and Y pitch with an X shift of odd rows), so the structure
// repeats under the translations that every step allows. This works on the typed numbers, not on a picture, so it
// does not miss a lattice that the picture-based detection cannot see; it is the fallback when detection fails and a
// cross-check when it succeeds.
//
// A step with X pitch pX, Y pitch pY and odd-row shift s maps onto itself under (tx, ty) when ty = m pY and
// tx = 0 (mod pX) for even m, tx = s (mod pX) for odd m (an odd row shift moves even rows onto odd ones and back,
// so that needs 2 s = 0 (mod pX) too). A pitch of 0 (a single row / column) repeats only with the drawn area.
// A wafer flip about X (Y) mirrors the earlier steps: they see (tx, -ty) ((-tx, ty)).
import { ev, varEnv } from '../geom/studio.js';

const Q = 1000;                                   // lengths as integers of 1 pm
const toQ = v => Math.round(v * Q);
const gcdI = (a, b) => { a = Math.abs(a); b = Math.abs(b); while (b) [a, b] = [b, a % b]; return a; };
const lcmI = (a, b) => (a && b ? a / gcdI(a, b) * b : a || b);
const modI = (a, n) => ((a % n) + n) % n;
// x = a (mod m) and x = b (mod n) -> [x, lcm] or null
function crt(a, m, b, n) {
  const g = gcdI(m, n);
  if (modI(b - a, g)) return null;
  // extended Euclid on m/g, n/g
  let [r0, r1, s0, s1] = [m / g, n / g, 1, 0];
  while (r1) { const q = Math.floor(r0 / r1); [r0, r1] = [r1, r0 - q * r1]; [s0, s1] = [s1, s0 - q * s1]; }
  const L = m / g * n;
  const k = modI(Number((BigInt(modI((b - a) / g, n / g)) * BigInt(modI(s0, n / g))) % BigInt(n / g)), n / g);
  return [modI(a + k * m, L), L];
}

// Patterned steps as { pX, pY, s, fx, fy } in pm (pX / pY 0: no structure along that axis; fx, fy: mirrors).
function patterns(P) {
  const { env } = varEnv(P), E = v => ev(v, env);
  const W = toQ(E(P.W)), D = toQ(E(P.D));
  const on = P.steps.filter(s => s.on !== false), out = [], skipped = [];
  on.forEach((st, i) => {
    const flipsAfter = ax => on.slice(i + 1).filter(f => f.type === 'flip' && (f.axis || 'x') === ax).length % 2 === 1;
    const fy = flipsAfter('x'), fx = flipsAfter('y');
    const grid = (pX, pY, s) => out.push({ name: st.name || st.type, pX: pX > 0 ? toQ(pX) : W, pY: pY > 0 ? toQ(pY) : D, s: pY > 0 ? toQ(s || 0) : 0, fx, fy });
    try {
      if (st.type === 'etch') {
        if (st.mask === 'blanket') return;
        if (st.mask === 'lines') {
          const p = E(st.pitch);
          if (!(p > 0)) return;
          if ((st.dir || 'y') === 'y') out.push({ name: st.name || st.type, pX: toQ(p), pY: 0, s: 0, fx, fy });
          else out.push({ name: st.name || st.type, pX: 0, pY: toQ(p), s: 0, fx, fy });
          return;
        }
        grid(E(st.pX), E(st.pY), E(st.shift || 0));
      } else if (st.type === 'place') {
        grid(E(st.pX), E(st.pY), E(st.shift || 0));
      }
    } catch (e) { skipped.push(`${st.name || st.type}: ${e.message}`); }
  });
  return { list: out, skipped, W, D };
}

// Allowed x shift (pm, modulo pX) of one step for a y shift ty, or null when ty is not allowed.
function xRule(p, tx0, ty) {
  if (p.fy) ty = -ty;
  if (!p.pY) return { r: 0, m: p.pX || 1, any: !p.pX };                // lines across x: any ty
  if (modI(ty, p.pY)) return null;
  const m = Math.round(ty / p.pY);
  if (!p.pX) return { r: 0, m: 1, any: true };                       // y-lines
  if (!(m % 2) || !p.s) return { r: 0, m: p.pX };
  if (modI(2 * p.s, p.pX)) return null;                              // odd rows do not map onto even ones
  return { r: modI(p.fx ? -p.s : p.s, p.pX), m: p.pX };
}

// The lattice of the process steps: { a1, a2, oneD, info } in nm, or { error }.
export function pitchLattice(P) {
  let pats;
  try { pats = patterns(P); } catch (e) { return { error: '공정 피치를 읽지 못했습니다: ' + e.message }; }
  const { list, skipped } = pats;
  if (skipped.length) return { error: '공정 피치를 읽지 못한 단계가 있습니다 — ' + skipped.join('; ') };
  if (!list.length) return { error: '패턴을 만드는 공정 단계(패턴 식각, 형상 배치)가 없습니다' };
  // x period with ty = 0, y periods to try
  let Lx = 0, Ly = 0;
  for (const p of list) { if (p.pX) Lx = lcmI(Lx, p.pX); if (p.pY) Ly = lcmI(Ly, p.pY); }
  if (Lx > 1e13 || Ly > 1e13) return { error: '피치들의 최소공배수가 너무 큽니다 — 피치가 서로 맞지 않는 값인지 확인하세요' };
  const nm = v => v / Q;
  if (!Ly) return { a1: [nm(Lx), 0], a2: [0, nm(pats.D)], oneD: true, info: `1D · X 방향 주기 ${nm(Lx).toFixed(2)} nm`, steps: list.length };
  if (!Lx) return { a1: [0, nm(Ly)], a2: [-nm(pats.W), 0], oneD: true, info: `1D · Y 방향 주기 ${nm(Ly).toFixed(2)} nm`, steps: list.length };
  // the smallest y shift with some allowed x shift, among the multiples of the y periods' gcd; 2 Ly always works
  // (every row moves by an even number of rows), Ly too unless odd-row shifts break it
  let g = 0;
  for (const p of list) if (p.pY) g = gcdI(g, p.pY);
  for (let ty = g; ty <= 2 * Ly; ty += g) {
    let acc = [0, 1], okAll = true;
    for (const p of list) {
      const r = xRule(p, 0, ty);
      if (!r) { okAll = false; break; }
      if (r.any) continue;
      acc = crt(acc[0], acc[1], r.r, r.m);
      if (!acc) { okAll = false; break; }
    }
    if (!okAll) continue;
    let tx = modI(acc[0], Lx);
    if (tx > Lx / 2) tx -= Lx;
    return { a1: [nm(Lx), 0], a2: [nm(tx), nm(ty)], oneD: false, steps: list.length };
  }
  return { error: '공정 피치로 반복 간격을 정하지 못했습니다' };
}

// Same lattice? Each vector of one is a whole combination of the other's, and the areas match.
export function sameLattice(A, B, tol = 2e-3) {
  if (!A || !B || A.oneD !== B.oneD) return false;
  const cr = (a, b) => a[0] * b[1] - a[1] * b[0];
  if (A.oneD) return Math.abs(Math.hypot(...A.a1) - Math.hypot(...B.a1)) < tol * Math.hypot(...A.a1) && Math.abs(cr(A.a1, B.a1)) < tol * Math.hypot(...A.a1) ** 2;
  const d = cr(B.a1, B.a2);
  const inB = v => { const n1 = cr(v, B.a2) / d, n2 = cr(B.a1, v) / d; return Math.abs(n1 - Math.round(n1)) < tol && Math.abs(n2 - Math.round(n2)) < tol; };
  return inB(A.a1) && inB(A.a2) && Math.abs(Math.abs(cr(A.a1, A.a2)) - Math.abs(d)) < tol * Math.abs(d);
}
