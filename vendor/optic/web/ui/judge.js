// Judgment: the numbers that decide which method suits a structure and a defect and how far a result can be
// trusted. Shared by the stage 3 card (transmission analysis), the stage 4 method panel (before a run) and the
// stage 4 result card (after it), so every place says the same thing.
import { h } from '../core/util.js';
import { nkAt, isCustom, customOf } from '../model/materials.js';

// Memory of one RCWA solve (GB): as the engine's task_bytes (jobs.py).
export const taskGB = (nharm, nd, nl = 0) => (5 * Math.max(1, nd) + 2 * nl + 2 * Math.min(nl + 1, nd * nd) + 8) * (2 * nharm) ** 2 * 16 / 2 ** 30;

const f0 = v => (v >= 100 ? v.toFixed(0) : v >= 10 ? v.toFixed(1) : v.toFixed(2));
const eps = (opt, lam) => { const [n, k] = nkAt(opt, lam); return [n * n - k * k, 2 * n * k]; };
const optOf = (app, id) => (id === 'air' || id === '' ? 'air' : app.matMap()[id]);

// Cell numbers at wavelength lam: period, the orders R and T need (rt) and defect signals / field maps need (fd)
// (pi alpha^2 A / lam^2, alpha 1.5 and 2.5, as the stage 3 advice), distinct sections and layers.
export function cellNums(app, lam) {
  const c = app.cell; if (!c || !(lam > 0)) return null;
  const P1 = Math.hypot(...c.a1), P2 = c.oneD ? 0 : Math.hypot(...c.a2);
  const A = c.oneD ? 0 : Math.abs(c.a1[0] * c.a2[1] - c.a1[1] * c.a2[0]);
  const need = a => (c.oneD ? 2 * Math.ceil(a * P1 / lam) + 1 : Math.ceil(Math.PI * a * a * A / lam ** 2));
  const nd = Object.keys(c.L.rasters).length, nl = c.L.layers.length;
  return { P1, P2, per: Math.max(P1, P2), A, oneD: !!c.oneD, nd, nl, rt: Math.max(need(1.5), c.oneD ? 21 : 49), fd: Math.max(need(2.5), c.oneD ? 41 : 81) };
}

// Optical materials the cell uses (optical id -> Studio ids).
function cellMats(app) {
  const out = new Map();
  for (const r of Object.values(app.cell?.L?.rasters || {})) for (const m of Object.keys(r.cov)) {
    const o = optOf(app, m); if (!o) continue;
    if (!out.has(o)) out.set(o, new Set()); out.get(o).add(m);
  }
  return out;
}
const matName = (app, ids) => [...ids].map(id => app.P.materials.find(m => m.id === id)?.name || id).join(', ');

// Measured n, k tables that do not cover the wavelengths (the end value is used beyond them).
export function matNotes(app, lams) {
  const out = [];
  for (const [o, ids] of cellMats(app)) {
    if (!isCustom(o)) continue;
    const c = customOf(o); if (!c?.lam?.length) continue;
    const lo = c.lam[0], hi = c.lam[c.lam.length - 1], bad = lams.filter(l => l < lo || l > hi);
    if (bad.length) out.push(`${matName(app, ids)}: 측정 n, k가 ${lo}–${hi} nm뿐이라 ${bad.length > 3 ? `${Math.min(...bad)}–${Math.max(...bad)} nm` : bad.join(', ') + ' nm'}에서는 끝값을 그대로 씁니다`);
  }
  return out;
}

// The substrate is semi-infinite in RCWA: where it is nearly transparent the real wafer's back side adds light.
export function substrateNote(app, lam) {
  const L = app.cell?.L, r = L?.rasters?.[L.substrate]; if (!r) return null;
  let best = null, s = -1;
  for (const [m, a] of Object.entries(r.cov)) { let t = 0; for (let i = 0; i < a.length; i += 7) t += a[i]; if (t > s) { s = t; best = m; } }
  const o = optOf(app, best); if (!o || o === 'air') return null;
  const k = nkAt(o, lam)[1], depth = k > 0 ? lam / (4 * Math.PI * k) : Infinity;
  if (depth < 50000) return null;
  return `기판(${matName(app, [best])})이 λ ${lam} nm에서 거의 투명합니다 (흡수 깊이 ${isFinite(depth) ? (depth / 1000).toFixed(0) + ' µm' : '무한'}). 이 계산은 기판을 끝없이 두꺼운 것으로 봐서 실제 웨이퍼 뒷면에서 돌아오는 빛이 빠져 있습니다 (반사율이 실제보다 낮게 나올 수 있음).`;
}

// The drawn defect's numbers at lam: lateral size s (nm), depth extent, volume, the materials it adds and removes,
// the largest |delta eps| between them and the phase k0 s_eq |delta n| (above ~1 a first-order field is poor).
export function defectNums(app, D, lam) {
  if (!D?.slices?.length) return null;
  const dec = b => { const s = atob(b), u = new Uint8Array(s.length); for (let i = 0; i < s.length; i++) u[i] = s.charCodeAt(i); return u; };
  const gain = new Map(), lose = new Map();
  let V = 0;
  for (const sl of D.slices) {
    const n = sl.ni * sl.nj, mats = [...new Set([...Object.keys(sl.ref), ...Object.keys(sl.def)])];
    const R = Object.fromEntries(Object.entries(sl.ref).map(([m, b]) => [m, dec(b)])), F = Object.fromEntries(Object.entries(sl.def).map(([m, b]) => [m, dec(b)]));
    const dz = sl.z1 - sl.z0;
    for (let i = 0; i < n; i++) {
      let sr = 0, sf = 0, ch = 0;
      for (const m of mats) {
        const a = R[m] ? R[m][i] : 0, b = F[m] ? F[m][i] : 0; sr += a; sf += b;
        const d = (b - a) / 255; ch += Math.abs(d);
        if (d > 0.3) gain.set(m, (gain.get(m) || 0) + d); else if (d < -0.3) lose.set(m, (lose.get(m) || 0) - d);
      }
      const dv = ((255 - Math.min(255, sf)) - (255 - Math.min(255, sr))) / 255;   // empty space
      ch += Math.abs(dv);
      if (dv > 0.3) gain.set('air', (gain.get('air') || 0) + dv); else if (dv < -0.3) lose.set('air', (lose.get('air') || 0) - dv);
      V += ch / 2 * D.h * D.h * dz;
    }
  }
  const [lo, hi] = D.box || [[0, 0, 0], [0, 0, 0]];
  const s = Math.max(hi[0] - lo[0], hi[1] - lo[1]), depth = hi[2] - lo[2];
  let de = 0, dn = 0, pair = null;
  for (const g of gain.keys()) for (const l of lose.keys()) {
    const og = optOf(app, g), ol = optOf(app, l); if (!og || !ol) continue;
    const a = eps(og, lam), b = eps(ol, lam), d = Math.hypot(a[0] - b[0], a[1] - b[1]);
    const na = nkAt(og, lam), nb = nkAt(ol, lam), n = Math.hypot(na[0] - nb[0], na[1] - nb[1]);
    if (d > de) { de = d; pair = [g, l]; } dn = Math.max(dn, n);
  }
  const seq = Math.cbrt(6 * V / Math.PI), phase = 2 * Math.PI / lam * seq * dn;
  const nm = id => (id === 'air' ? '빈 공간' : matName(app, [id]));
  return { s, depth, V, seq, de, dn, phase, pair: pair && pair.map(nm), gain: [...gain.keys()].map(nm), lose: [...lose.keys()].map(nm) };
}

// Method for a defect run. lams, naMax: the conditions; hole: every defect stays inside a hole; D: drawn defect (or
// null: cell numbers only); area: the area-reflectance mode exists. Returns { method: 'local' | 'periodic' | 'area' |
// 'out', sc: [n1, n2] (periodic), why (one line), warn: [..], nums }.
export function decideMethod(app, { lams, naMax, hole, wide = hole, D, area = false }) {
  const lmin = Math.min(...lams), lmax = Math.max(...lams), cn = cellNums(app, lmin);
  if (!cn) return null;
  const ram = app.server?.ramGB, gb = taskGB(cn.fd, cn.nd, cn.nl), warn = [];
  const dn = D ? defectNums(app, D, lmin) : null, res = lmin / Math.max(0.05, naMax);
  const nums = { cn, gb, ram, dn, res, lmin, lmax };
  if (cn.per / lmin > 10 || (ram && gb > ram * 0.85))
    return { method: 'out', why: `주기 ${f0(cn.per)} nm가 λ ${lmin} nm의 ${f0(cn.per / lmin)}배라 필요한 차수가 약 ${cn.fd}개 (계산 하나에 ${f0(gb)} GB${ram ? `, 이 PC ${ram} GB` : ''}) — RCWA로는 무겁습니다. 평평한 영역마다 박막 반사율로 보는 근사나 광선 추적이 맞는 구조입니다.`, warn, nums };
  if (dn && area && dn.s > 3 * res && wide)
    return { method: 'area', why: `결함 영역 폭 ${f0(dn.s)} nm가 분해능 λ/NA ${f0(res)} nm의 ${f0(dn.s / res)}배 — 영역 안 셀들의 반사율 차이가 신호를 정합니다 (면적 반사율).`, warn, nums };
  if (dn && dn.s > 3 * res && !area) warn.push(`결함 폭 ${f0(dn.s)} nm가 분해능 λ/NA ${f0(res)} nm의 ${f0(dn.s / res)}배입니다 — 결함이 넓으면 영역 반사율 차이로 보는 편이 맞습니다.`);
  if (hole) {
    const sc = [1, 1];
    if (dn) {
      if (dn.s > cn.P1 - 10) sc[0] = Math.min(8, Math.ceil((dn.s + 10) / cn.P1) + (dn.s > cn.P1 ? 0 : 1));
      if (!cn.oneD && dn.s > cn.P2 - 10) sc[1] = Math.min(8, Math.ceil((dn.s + 10) / cn.P2) + (dn.s > cn.P2 ? 0 : 1));
    }
    if (cn.oneD) warn.push('1D 셀(라인 · 스페이스)에서 주기 결함 RCWA는 결함이 라인을 따라 끝없이 이어진 것으로 봅니다 — 라인 방향으로 길이가 있는 결함이면 국소장 보정과 비교하세요.');
    return { method: 'periodic', sc, why: `홀 안에서 끝나는 결함 — 결함이 홀 속의 빛 자체를 바꾸므로, 결함이 든 구조를 그대로 푸는 주기 결함 RCWA가 맞습니다${sc[0] * sc[1] > 1 ? ` (결함이 셀보다 커서 ${sc[0]} × ${sc[1]} 칸 슈퍼셀)` : ''}.`, warn, nums };
  }
  if (dn && dn.phase > 1) warn.push(`강한 결함입니다 (위상 k₀·크기·|Δn| ≈ ${dn.phase.toFixed(1)} rad, |Δε| ${dn.de.toFixed(1)}) — 국소장 보정의 오차가 커질 수 있어 결과 뒤 "확인 계산"을 권합니다.`);
  return { method: 'local', why: `홀 밖의 작은 결함(파티클 · 브리지 · 보이드 등) — 이웃 셀과 떨어진 산란체로 보고 국소장 보정을 씁니다${dn ? ` (크기 ${f0(dn.s)} nm, λ/NA ${f0(res)} nm)` : ''}.`, warn, nums };
}

export const METHOD_NAME = { local: '국소장 보정', periodic: '주기 결함 RCWA', area: '면적 반사율', out: '범위 밖', born: '순수 Born' };

// Reliability grade from the relative changes of the checks (max) and whether a detection verdict flips.
export function gradeOf(diffs, flips) {
  const m = Math.max(0, ...diffs.filter(v => isFinite(v)));
  const g = flips ? 'D' : m <= 0.1 ? 'A' : m <= 0.25 ? 'B' : m <= 0.5 ? 'C' : 'D';
  return { g, m, text: { A: '믿을 만함 (확인 계산끼리 10 % 이내)', B: '경향은 믿을 만함 (25 % 이내)', C: '대략적 (50 % 이내) — 수치는 참고만', D: '불확실 — 방법·차수에 따라 결론이 달라짐' }[g] };
}
export const gradeColor = g => ({ A: 'var(--good-soft)', B: 'var(--good-soft)', C: 'var(--warn-soft)', D: 'var(--bad-soft)' }[g]);

// A judgment card: title, rows of [state ('ok' | 'warn' | 'bad' | 'info'), text, extra node].
export function card(title, rows, extra = null) {
  const icon = { ok: '✓', warn: '⚠', bad: '✗', info: '·' };
  const col = { ok: 'var(--good-ink, #1a7f37)', warn: 'var(--warn-ink, #9a6700)', bad: 'var(--bad-ink, #cf222e)', info: 'var(--muted)' };
  return h('div', { class: 'panel', style: 'padding:10px 12px' },
    h('div', { style: 'font-weight:600;margin-bottom:6px' }, title),
    ...rows.filter(Boolean).map(([st, text, x]) => h('div', { class: 'small', style: 'display:flex;gap:6px;align-items:baseline;margin:2px 0' },
      h('span', { style: `color:${col[st]};font-weight:700;min-width:12px` }, icon[st]), h('span', { style: 'flex:1' }, text, x ? ' ' : null, x || null))),
    extra);
}
