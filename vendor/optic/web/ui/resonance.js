// Resonances in the transmission analysis: peak / dip finding (same rule as engine/aos/resonance.py), the peak table
// with refinement and "open the field at this wavelength", and the angle x wavelength dispersion map.
import { h } from '../core/util.js';
import { cmaps, cssColor, colorbar, tip, fmtTick, lineChart, SERIES } from './plot.js';

export const QTY = [['A', '흡수 A'], ['R', '반사 R'], ['T', '투과 T'], ['R0', '0차 반사']];
// with the light at the drawn defect computed (rows carry reach [s, p] and sig, the relative signal potential)
export const QTY_REACH = [['reach', '결함 위치 도달 ①'], ['sig', '신호 잠재력 (상대)']];
const QNAME = Object.fromEntries([...QTY, ...QTY_REACH]);
export const ENGINE_QTY = new Set(QTY.map(q => q[0]));       // the ones the engine can refine and classify
const polIx = pol => (pol === 'p' ? [1] : pol === 's' ? [0] : [0, 1]);
export function valueOf(row, qty, pol) {
  const ix = polIx(pol), m = a => ix.reduce((s, i) => s + a[i], 0) / ix.length;
  if (qty === 'reach') return row.reach ? m(row.reach) : NaN;
  if (qty === 'sig') return row.sig ?? NaN;
  return qty === 'A' ? 1 - m(row.R) - m(row.T) : m(row[qty]);
}

function cross(x, yy, i, jEnd, step, level) {
  for (let j = i; j !== jEnd; j += step) {
    const k = j + step;
    if (yy[k] < level) return x[j] + (yy[j] - level) / (yy[j] - yy[k]) * (x[k] - x[j]);
  }
  return null;
}

// Peaks (sign +1) or dips (-1) of y(x), most prominent first: {lam, value, prom, fwhm, Q, nIn, sign}. The width is
// the full width at half prominence; nIn < 4 samples inside it means the sweep does not resolve the line.
export function findPeaks(x, y, sign = 1, minProm = 0.01, maxN = 8) {
  const o = x.map((_, i) => i).filter(i => Number.isFinite(y[i])).sort((a, b) => x[a] - x[b]);
  x = o.map(i => x[i]); const yy = o.map(i => sign * y[i]);
  const n = x.length, out = [];
  for (let i = 1; i < n - 1; i++) {
    if (!(yy[i] > yy[i - 1] && yy[i] >= yy[i + 1])) continue;
    let j = i, lb = yy[i];
    while (j > 0 && yy[j - 1] <= yy[i]) { j--; lb = Math.min(lb, yy[j]); }
    const jl = j;
    j = i; let rb = yy[i];
    while (j < n - 1 && yy[j + 1] <= yy[i]) { j++; rb = Math.min(rb, yy[j]); }
    const jr = j, prom = yy[i] - Math.max(lb, rb);
    if (prom < minProm) continue;
    // vertex of the parabola through the three samples
    const [x0, x1, x2] = [x[i - 1] - x[i], 0, x[i + 1] - x[i]], [y0, y1, y2] = [yy[i - 1], yy[i], yy[i + 1]];
    const d = (x0 - x1) * (x0 - x2) * (x1 - x2);
    const A = (x2 * (y1 - y0) + x1 * (y0 - y2) + x0 * (y2 - y1)) / d, B = (x2 * x2 * (y0 - y1) + x1 * x1 * (y2 - y0) + x0 * x0 * (y1 - y2)) / d;
    let xp = A < 0 ? -B / (2 * A) : 0; xp = Math.min(Math.max(xp, x0), x2);
    const top = Math.max(yy[i], A * xp * xp + B * xp + y1);
    const level = yy[i] - prom / 2, a = cross(x, yy, i, jl, -1, level), b = cross(x, yy, i, jr, 1, level);
    const fwhm = a != null && b != null ? b - a : null, lam = x[i] + xp;
    out.push({ lam, value: sign * top, prom, fwhm, Q: fwhm ? lam / fwhm : null, nIn: fwhm ? x.filter(v => v >= a && v <= b).length : 0, sign });
  }
  return out.sort((p, q) => q.prom - p.prom).slice(0, maxN);
}

// Detection settings shared by the spectrum and dispersion views.
export function detectState(app) {
  const v = app.ui.reso ??= { qty: 'A', sign: 'both', minProm: 0.01, refined: {} };
  v.types ??= {};
  return v;
}
export function detect(app, xs, ys) {
  const v = detectState(app);
  const signs = v.sign === 'both' ? [1, -1] : [v.sign === 'dip' ? -1 : 1];
  return signs.flatMap(s => findPeaks(xs, ys, s, v.minProm, 12)).sort((p, q) => q.prom - p.prom).slice(0, 12).sort((p, q) => p.lam - q.lam);
}

export function detectControls(app, rerender, withReach = false) {
  const v = detectState(app);
  const qs = withReach ? [...QTY, ...QTY_REACH] : QTY;
  if (!qs.some(q => q[0] === v.qty)) v.qty = 'A';
  return h('div', { style: 'display:flex;gap:8px;align-items:center;flex-wrap:wrap' },
    h('span', { class: 'small' }, '공진 찾기:'),
    h('select', { onchange: e => { v.qty = e.target.value; rerender(); } }, ...qs.map(([k, l]) => h('option', { value: k, selected: v.qty === k }, l))),
    h('div', { class: 'seg' }, ...[['peak', '봉우리'], ['dip', '골'], ['both', '둘 다']].map(([k, l]) =>
      h('button', { class: v.sign === k ? 'on' : '', onclick: () => { v.sign = k; rerender(); } }, l))),
    h('label', { class: 'small', title: '이보다 얕은 봉우리·골은 무시합니다 (비율 단위, 0.01 = 1%p)' }, '최소 깊이 ',
      h('input', { type: 'number', step: 0.005, min: 0, value: v.minProm, style: 'width:70px', onchange: e => { v.minProm = Math.max(0, +e.target.value); rerender(); } })));
}

const refKey = (theta, p, qty, pol) => `${theta}|${qty}|${pol}|${p.sign}|${p.lam.toFixed(1)}`;

// Resonance types (engine/aos/restype.py): plain meaning and what the type means for inspection.
export const TYPES = {
  rw: ['Rayleigh–Wood 이상', '피치보다 조금 긴 파장에서 회절된 빛이 표면을 스치듯 나가기 시작하는 곳. 반사가 급하게 변합니다.', '파장·각도에 아주 민감해 장비 조건이 조금만 달라도 신호가 변합니다. 재현성에 주의.'],
  spp: ['표면 플라즈몬 (SPP)', '금속 표면의 전자 진동과 빛이 결합해 표면을 따라 흐르는 공진. 금속 경계 바로 옆에 강한 장이 생깁니다.', '금속 표면의 결함·잔류물·CD 변화에 민감합니다. 막 두께나 금속 상태가 바뀌어도 크게 움직입니다.'],
  gmr: ['도파 모드 공진 (GMR)', '굴절률이 높은 막 안에 빛이 갇혀 옆으로 흐르다가 패턴을 통해 다시 나오는 공진. 아주 날카롭습니다.', '그 막 안의 결함에 민감하지만, 두께·CD 변화에도 공진이 쉽게 밀려 시료마다 흔들림이 큽니다.'],
  fp: ['Fabry–Pérot (박막 간섭)', '막의 위·아래 경계 사이를 왕복하는 빛의 간섭. 넓고, 파장에 따라 일정한 간격으로 반복됩니다.', '깊이 방향 정상파를 만듭니다. 결함이 배에 있는지 마디에 있는지가 중요하고, 두께가 변하면 위치가 움직입니다.'],
  local: ['국소 공진 (홀·기둥·틈)', '홀·기둥·틈 안에 빛이 갇히는 공진. 입사각을 바꿔도 거의 움직이지 않습니다.', '그 홀 안의 결함(막힘, 잔류물, 바닥 불량)에 민감하고, 조명 각도 변화에 강건합니다.'],
  gap: ['gap 플라즈몬', '금속 사이 좁은 틈에 갇힌 플라즈몬. 틈 안에 아주 강한 장이 생깁니다.', '틈 안의 결함·브리지·잔류물에 매우 민감합니다.'],
  material: ['재료 흡수 (공진 아님)', '재료 자체가 그 파장을 강하게 흡수하는 것(흡수 계수 k의 봉우리)으로, 구조가 만든 공진이 아닙니다.', '그 재료가 빛을 막아 아래쪽 결함에는 불리하고, 표면·윗부분 결함 검사용입니다.'],
};
const CONF = { 높음: ['var(--good-soft)', 'var(--good-ink)'], 중간: ['var(--warn-soft)', 'var(--warn-ink)'], 낮음: ['var(--line)', 'var(--muted)'], 보류: ['var(--line)', 'var(--muted)'] };
const typeKey = (theta, p, qty, pol) => `${theta}|${qty}|${pol}|${p.sign}|${Math.round(p.lam)}`;

function typeCell(r) {
  if (!r) return h('span', { class: 'muted' }, '–');
  if (!r.types.length) return h('span', { class: 'muted', title: '근거가 부족합니다' }, '판단 보류');
  const t = r.types[0], [bg, ink] = CONF[r.confidence] || CONF.낮음;
  const NL = String.fromCharCode(10);
  const tip = r.types.map((x, i) => `${i ? '다음 후보' : '가장 가능성 높음'}: ${TYPES[x.key]?.[0] || x.name} (점수 ${x.score})` + NL
    + x.reasons.map(s => ' · ' + s).join(NL)).join(NL + NL);
  return h('span', { title: tip, style: 'cursor:help' }, TYPES[t.key]?.[0] || t.name, ' ',
    h('span', { style: `background:${bg};color:${ink};padding:1px 6px;border-radius:8px;font-size:11px` }, r.confidence),
    r.types[1] ? h('div', { class: 'small muted' }, `또는 ${TYPES[r.types[1].key]?.[0] || r.types[1].name}`) : null);
}

// Peak table for one spectrum (one angle): position, depth, width, Q, with "정밀화" (finer sweeps around the line in
// the engine) and "빛 경로 보기" (the light path tab at this wavelength and angle).
// o: { xs, rows, theta, settings, pol, onRefine(p, w, seed), onOpen(lam, theta) }
export function peakTable(app, o) {
  const v = detectState(app), dl = o.xs.length > 1 ? (o.xs[o.xs.length - 1] - o.xs[0]) / (o.xs.length - 1) : 1;
  const ys = o.rows.map(r => valueOf(r, v.qty, o.pol));
  const peaks = detect(app, o.xs, ys);
  if (!peaks.length) return { peaks, el: h('div', { class: 'small muted', style: 'margin-top:8px' }, `이 스펙트럼에서 깊이 ${v.minProm} 이상인 ${QNAME[v.qty]} ${v.sign === 'dip' ? '골' : v.sign === 'peak' ? '봉우리' : '봉우리·골'}이 없습니다. 최소 깊이를 낮추거나 파장 간격을 줄여 보세요.`) };
  const fmtQ = q => (q == null ? '—' : q >= 100 ? q.toFixed(0) : q.toFixed(1));
  const body = peaks.map((p, i) => {
    const R = v.refined[refKey(o.theta, p, v.qty, o.pol)]?.peak;
    const P = R || p;
    const coarse = !R && (p.fwhm == null || p.nIn < 4);
    const w = Math.max(p.fwhm ? 1.5 * p.fwhm : 0, 2 * dl);
    return h('tr', {},
      h('td', { class: 'mono' }, i + 1), h('td', {}, p.sign > 0 ? '봉우리' : '골'),
      h('td', { class: 'mono' }, P.lam.toFixed(R ? 2 : 1)), h('td', { class: 'mono' }, (100 * P.value).toFixed(1) + '%'),
      h('td', { class: 'mono' }, (100 * P.prom).toFixed(1) + '%p'),
      h('td', { class: 'mono' }, P.fwhm == null ? '—' : P.fwhm.toFixed(P.fwhm < 1 ? 3 : 1)), h('td', { class: 'mono' }, fmtQ(P.Q)),
      h('td', { class: 'small' }, R ? h('span', { style: 'color:var(--ok, #1baf7a)' }, `정밀 (${R.n_in}점)`) : coarse ? h('span', { style: 'color:var(--warn-ink)' }, '간격보다 좁을 수 있음') : '스펙트럼'),
      h('td', { class: 'small' }, typeCell(v.types[typeKey(o.theta, p, v.qty, o.pol)])),
      h('td', {}, h('div', { style: 'display:flex;gap:4px' },
        h('button', { class: 'ghost', disabled: !!app.busy || !ENGINE_QTY.has(v.qty), title: ENGINE_QTY.has(v.qty) ? '이 공진 주변을 점점 촘촘한 파장으로 다시 계산해 위치·반치폭·Q를 정확히 잽니다 (보통 30–100파장)' : '정밀화는 흡수·R·T·0차 반사에서만 됩니다', onclick: () => o.onRefine(p, w, { lams: o.xs, values: ys }) }, '정밀화'),
        h('button', { class: 'ghost', disabled: !!app.busy, title: `λ ${P.lam.toFixed(2)} nm, θ ${o.theta}°에서 빛이 결함까지 가는 길과 돌아나오는 길을 "빛 경로" 탭에 그립니다`, onclick: () => o.onOpen(+P.lam.toFixed(2), o.theta) }, '빛 경로 보기'))));
  });
  return {
    peaks, el: h('div', { style: 'margin-top:10px' },
      o.onClassify && ENGINE_QTY.has(v.qty) ? h('div', { style: 'display:flex;gap:8px;align-items:center;margin-bottom:6px;flex-wrap:wrap' },
        h('button', { class: 'ghost', disabled: !!app.busy, title: '공진마다 s·p 편광, 기운 입사각, 구조의 위상 정합 조건, 재료 흡수, 이웃 봉우리 간격, 장이 모이는 곳을 계산해 가장 가능성 높은 유형을 추정합니다',
          onclick: () => o.onClassify(peaks.map(p => { const Rf = v.refined[refKey(o.theta, p, v.qty, o.pol)]?.peak || p; return { lam: Rf.lam, sign: p.sign, fwhm: Rf.fwhm, Q: Rf.Q, prom: Rf.prom, key: typeKey(o.theta, p, v.qty, o.pol) }; }), { lams: o.xs, values: ys }) }, '공진 유형 판정'),
        h('span', { class: 'small muted' }, '유형은 추정입니다. 이름에 마우스를 올리면 근거가 나옵니다.')) : null,
      h('table', { class: 'tbl' }, h('thead', {}, h('tr', {}, ...['#', '종류', 'λ (nm)', '값', '깊이', '반치폭 (nm)', 'Q', '측정', '유형 (추정)', ''].map(t => h('th', {}, t)))), h('tbody', {}, ...body)),
      h('div', { class: 'small muted', style: 'margin-top:6px' }, `깊이 = 봉우리(골)와 양쪽 바닥 중 가까운 쪽의 차이. 반치폭 = 깊이의 절반 높이에서 잰 폭, Q = λ / 반치폭. 스펙트럼 간격(${fmtTick(dl)} nm)보다 좁은 공진은 놓치거나 Q를 작게 잴 수 있으니 "정밀화"를 누르세요.`),
      Object.keys(v.types).length ? glossary() : null),
  };
}

export const refinedKey = refKey;
export const resTypeKey = typeKey;

function glossary() {
  return h('details', { style: 'margin-top:8px' }, h('summary', { class: 'small', style: 'cursor:pointer;font-weight:600' }, '공진 유형 용어 설명'),
    h('table', { class: 'tbl', style: 'margin-top:6px' }, h('thead', {}, h('tr', {}, h('th', {}, '유형'), h('th', {}, '뜻'), h('th', {}, '검사에서의 의미'))),
      h('tbody', {}, ...Object.values(TYPES).map(([n, m, i]) => h('tr', {}, h('td', { style: 'white-space:nowrap' }, h('b', {}, n)), h('td', { class: 'small' }, m), h('td', { class: 'small' }, i))))),
    h('div', { class: 'small muted', style: 'margin-top:4px' }, '판정 근거: 입사각을 4° 바꿨을 때 움직이는지(표면을 따라 흐르는 공진은 움직이고, 갇힌 공진은 그대로), s·p 편광 차이, 회절 차수·플라즈몬·도파 모드의 위상 정합 파장, 재료 k 봉우리, 이웃 봉우리 간격으로 구한 광학 두께, 공진에서 늘어난 빛이 모이는 곳. 실제 구조에서는 여러 공진이 섞일 수 있어 두 번째 후보도 함께 보여 줍니다.'));
}

// Diffraction orders that start (or stop) propagating in the ambient (n = 1): the Rayleigh-Wood anomaly lines
// |sin(theta) u + lambda g| = 1 with g = m b1 + n b2 (reciprocal vectors without 2 pi), u the plane of incidence.
export function rayleighLines(cell, phi, thetas, lam0, lam1) {
  const [a1, a2] = [cell.a1, cell.a2], D = a1[0] * a2[1] - a1[1] * a2[0];
  const b1 = [a2[1] / D, -a2[0] / D], b2 = [-a1[1] / D, a1[0] / D];
  const u = [Math.cos(phi * Math.PI / 180), Math.sin(phi * Math.PI / 180)];
  const out = [], seen = new Set();
  const N = 3;
  for (let m = -N; m <= N; m++) for (let n = cell.oneD ? 0 : -N; n <= (cell.oneD ? 0 : N); n++) {
    if (!m && !n) continue;
    const g = [m * b1[0] + n * b2[0], m * b1[1] + n * b2[1]], g2 = g[0] * g[0] + g[1] * g[1], ug = u[0] * g[0] + u[1] * g[1];
    const pts = thetas.map(t => {
      const s = Math.sin(t * Math.PI / 180), disc = s * s * ug * ug - g2 * (s * s - 1);
      return disc < 0 ? null : [(-s * ug + Math.sqrt(disc)) / g2, t];
    });
    if (!pts.some(p => p && p[0] >= lam0 && p[0] <= lam1)) continue;
    const sig = pts.map(p => (p ? p[0].toFixed(2) : '-')).join(',');
    if (seen.has(sig)) continue;
    seen.add(sig);
    out.push({ label: cell.oneD ? `${m}` : `(${m},${n})`, pts });
  }
  return out;
}

// Angle x wavelength map. o: { lams, thetas, grid (thetas x lams, NaN = not yet), range, lines, marks: [[lam, theta, sign]],
// sel (selected theta), onPick(theta) }
export function dispersionMap(o) {
  const H = Math.max(220, Math.min(420, 26 * o.thetas.length + 60)), M = { l: 52, r: 12, t: 10, b: 34 }, dpr = devicePixelRatio || 1;
  const cv = h('canvas', { class: 'plot', style: `height:${H}px;cursor:crosshair` });
  const [lo, hi] = o.range, f = cmaps.inferno;
  const L0 = o.lams[0], L1 = o.lams[o.lams.length - 1], T0 = o.thetas[0], T1 = o.thetas[o.thetas.length - 1];
  const edges = v => v.map((x, i) => [i ? (v[i - 1] + x) / 2 : x - (v[1] - x || 1) / 2, i < v.length - 1 ? (x + v[i + 1]) / 2 : x + (x - v[i - 1] || 1) / 2]);
  const el = edges(o.lams), et = edges(o.thetas);
  const xr = [el[0][0], el[el.length - 1][1]], yr = [et[0][0], et[et.length - 1][1]];
  let geo = null;
  const draw = () => {
    const w = cv.clientWidth || 600;
    cv.width = w * dpr; cv.height = H * dpr;
    const g = cv.getContext('2d'); g.scale(dpr, dpr);
    const X = x => M.l + (x - xr[0]) / (xr[1] - xr[0]) * (w - M.l - M.r), Y = y => H - M.b - (y - yr[0]) / (yr[1] - yr[0]) * (H - M.t - M.b);
    geo = { X, Y, w };
    const css = v => getComputedStyle(document.documentElement).getPropertyValue(v).trim();
    g.fillStyle = css('--line') || '#ddd'; g.fillRect(M.l, M.t, w - M.l - M.r, H - M.t - M.b);
    o.grid.forEach((row, it) => row.forEach((v, il) => {
      if (!Number.isFinite(v)) return;
      g.fillStyle = cssColor(f(hi > lo ? (v - lo) / (hi - lo) : 0.5));
      const x0 = X(el[il][0]), x1 = X(el[il][1]), y0 = Y(et[it][1]), y1 = Y(et[it][0]);
      g.fillRect(Math.floor(x0), Math.floor(y0), Math.ceil(x1 - x0) + 1, Math.ceil(y1 - y0) + 1);
    }));
    g.save(); g.beginPath(); g.rect(M.l, M.t, w - M.l - M.r, H - M.t - M.b); g.clip();
    g.strokeStyle = 'rgba(120,220,255,0.9)'; g.lineWidth = 1.2; g.setLineDash([5, 4]); g.font = '10px system-ui, sans-serif'; g.fillStyle = 'rgba(120,220,255,0.95)';
    for (const ln of o.lines || []) {
      g.strokeStyle = ln.color || 'rgba(120,220,255,0.9)'; g.fillStyle = ln.color || 'rgba(120,220,255,0.95)';
      g.beginPath(); let pen = false, last = null;
      ln.pts.forEach(p => { if (!p) { pen = false; return; } const px = X(p[0]), py = Y(p[1]); pen ? g.lineTo(px, py) : g.moveTo(px, py); pen = true; if (p[0] >= L0 && p[0] <= L1) last = [px, py]; });
      g.stroke();
      if (last) g.fillText(ln.label, last[0] + 3, last[1] - 3);
    }
    g.setLineDash([]);
    for (const [lm, th, sg] of o.marks || []) {
      g.strokeStyle = sg > 0 ? '#ffffff' : '#7fe0a0'; g.lineWidth = 1.5;
      g.beginPath(); g.arc(X(lm), Y(th), 3.5, 0, 7); g.stroke();
    }
    if (o.sel != null) { g.strokeStyle = '#ffffff'; g.lineWidth = 1; g.strokeRect(M.l, Y(o.sel) - 4, w - M.l - M.r, 8); }
    g.restore();
    const muted = css('--muted'), ink2 = css('--ink-2');
    g.fillStyle = muted; g.font = '11px system-ui, sans-serif'; g.textAlign = 'center'; g.textBaseline = 'top';
    const ticks = (a, b, n) => { const s0 = (b - a) / n, p = Math.pow(10, Math.floor(Math.log10(s0 || 1))), st = [1, 2, 5, 10].map(k => k * p).find(s => (b - a) / s <= n) || p; const r = []; for (let v = Math.ceil(a / st) * st; v <= b + 1e-9; v += st) r.push(+v.toPrecision(10)); return r; };
    for (const v of ticks(xr[0], xr[1], 7)) g.fillText(fmtTick(v), X(v), H - M.b + 6);
    g.textAlign = 'right'; g.textBaseline = 'middle';
    for (const v of ticks(yr[0], yr[1], 5)) g.fillText(fmtTick(v), M.l - 6, Y(v));
    g.fillStyle = ink2; g.textAlign = 'center'; g.textBaseline = 'top'; g.fillText('파장 (nm)', (M.l + w - M.r) / 2, H - 14);
    g.save(); g.translate(12, (M.t + H - M.b) / 2); g.rotate(-Math.PI / 2); g.textBaseline = 'middle'; g.fillText('입사각 θ (°)', 0, 0); g.restore();
  };
  const at = e => {
    if (!geo) return null;
    const r = cv.getBoundingClientRect(), px = e.clientX - r.left, py = e.clientY - r.top;
    const lam = xr[0] + (px - M.l) / (geo.w - M.l - M.r) * (xr[1] - xr[0]), th = yr[0] + (H - M.b - py) / (H - M.t - M.b) * (yr[1] - yr[0]);
    const il = el.findIndex(([a, b]) => lam >= a && lam < b), it = et.findIndex(([a, b]) => th >= a && th < b);
    return il < 0 || it < 0 ? null : [il, it];
  };
  cv.onmousemove = e => { const p = at(e); if (!p) return tip(null); const v = o.grid[p[1]][p[0]]; tip(`λ ${o.lams[p[0]]} nm · θ ${o.thetas[p[1]]}°<br>${o.qname}: <b>${Number.isFinite(v) ? (100 * v).toFixed(2) + '%' : '계산 중'}</b><br><span class="muted">클릭: 이 각도의 스펙트럼·공진 표</span>`, e.clientX, e.clientY); };
  cv.onmouseleave = () => tip(null);
  cv.onclick = e => { const p = at(e); if (p) o.onPick(o.thetas[p[1]]); };
  requestAnimationFrame(draw);
  new ResizeObserver(() => draw()).observe(cv);
  return h('div', {}, cv, h('div', { style: 'display:flex;gap:14px;align-items:center;flex-wrap:wrap;margin-top:4px' }, colorbar('inferno', lo, hi, o.qname),
    // legend entries double as show / hide switches when the caller passes them (o.show, o.onShow)
    ...[['lines', [h('span', { style: 'color:#3aa7d6' }, '- - -'), ' 공기 쪽 회절 차수가 생기는 선 (Rayleigh–Wood)']],
      ['marks', ['○ 흰색 = 봉우리, 초록 = 골 (각도마다 자동 탐지)']]].map(([k, parts]) => (o.onShow
      ? h('label', { class: 'small muted', style: 'display:inline-flex;gap:4px;align-items:center;cursor:pointer', title: '지도 위에 그릴지 켜고 끕니다' },
        h('input', { type: 'checkbox', checked: o.show?.[k] !== false, onchange: e => o.onShow(k, e.target.checked) }), ...parts)
      : h('span', { class: 'small muted' }, ...parts)))));
}

// Spectrum of one angle with the detected lines marked.
export function markedChart(xs, ys, peaks, qname, extra = []) {
  return lineChart([{ name: qname, color: SERIES[0], xs, ys }, ...extra], {
    height: 240, xlabel: '파장 (nm)', ylabel: '비율', legend: true, zeroFloor: true,
    marks: peaks.map(p => ({ x: p.lam, y: p.value, color: p.sign > 0 ? SERIES[1] : SERIES[2], label: p.lam.toFixed(1) })),
  });
}
