// Comparison views of stage 3 (array defect): verdict (optical static reflectance vs acoustic echo against assumed
// noise), the defect's scattered wave (defect minus reference strain: depth x time map, 3D animation) and sweeps.
// They read the paired results: app.res3s.ref / .def (each a full structure result) and app.res3s.pair (the
// defect-minus-reference frame store and the defect description).
import { h } from '/optic/web/core/util.js';
import { lineChart, drawImage, colorbar, SERIES } from '/optic/web/ui/plot.js';
import { framed, polyline } from './axes.js';
import { depthModel } from './depthmodel.js';
import { animView, boundLines, marksBar, model } from './calcViews.js';
import { defOf, calcOf, resultKey } from './settings.js';
import { download, csvColumns, csvMatrix, dlButton, fileBase } from './export.js';

const ECHO_B = '#d03b3b';

// both structures computed (under any settings): { A, B, pair, fresh }
export function pairOf(app) {
  const R = app.res3s || {};
  if (!R.ref?.r1 || !R.def?.r1) return null;
  return { A: R.ref, B: R.def, pair: R.pair || null, fresh: R.ref.key === resultKey(app, 'ref') && R.def.key === resultKey(app, 'def') };
}

// Verdict numbers. opt: { win: [t0, t1] (ps) or null = automatic (the `auto` ps with the largest difference),
// skip: the reference peak is taken after this time (ps; 0 = whole record, incl. the surface spike), k: factor on
// the difference (N^2 for a supercell) }. ac = max |B - A| in the window * k / reference peak, in %.
// B on A's time axis. A pair job runs both on one clock (then B itself is returned); older results may not be.
export function onAxis(A, B) {
  const T = B.t, t = A.t, n = Math.min(T.length, t.length);
  if (!n || Math.abs(T[n - 1] - t[n - 1]) < 1e-3 * (t[1] - t[0])) return B.dRac;
  const m = t.findIndex(v => v > T[T.length - 1] + 1e-6), out = new Float32Array(m < 0 ? t.length : m);
  for (let i = 0, j = 0; i < out.length; i++) { while (j < T.length - 2 && T[j + 1] < t[i]) j++; const f = Math.max(0, Math.min(1, (t[i] - T[j]) / (T[j + 1] - T[j]))); out[i] = B.dRac[j] + (B.dRac[j + 1] - B.dRac[j]) * f; }
  return out;
}
export function metrics(optA, optB, A, B, opt = {}) {
  const { win = null, skip = 0, k = 1, auto = 40 } = typeof opt === 'number' ? { auto: opt } : opt;
  const out = { dR: optA && optB ? Math.abs(optB.R / optA.R - 1) * 100 : null };
  if (A && B) {
    const yB = onAxis(A, B), n = Math.min(A.dRac.length, yB.length), dt = A.t[1] - A.t[0];
    let pk = 0; for (let i = 0; i < n; i++) if (A.t[i] >= skip) pk = Math.max(pk, Math.abs(A.dRac[i]));
    const d = new Float32Array(n); for (let i = 0; i < n; i++) d[i] = (yB[i] - A.dRac[i]) * k;
    let i0, i1;
    if (win) {
      i0 = 0; while (i0 < n - 1 && A.t[i0] < win[0]) i0++;
      i1 = i0; while (i1 < n - 1 && A.t[i1 + 1] <= win[1]) i1++;
    } else {
      const w = Math.max(1, Math.round(auto / dt));
      let best = 0, bi = 0, acc = 0;
      for (let i = 0; i < n; i++) { acc += d[i] * d[i]; if (i >= w) acc -= d[i - w] * d[i - w]; if (i >= w - 1 && acc > best) { best = acc; bi = i - w + 1; } }
      i0 = bi; i1 = Math.min(n - 1, bi + w - 1);
    }
    let dmax = 0, ti = i0; for (let i = i0; i <= i1; i++) if (Math.abs(d[i]) > dmax) { dmax = Math.abs(d[i]); ti = i; }
    out.ac = pk ? dmax / pk * 100 : 0;
    out.tWin = [A.t[i0], A.t[i1]];
    out.tMax = A.t[ti];
    out.inRange = !win || (win[0] < A.t[n - 1] && win[1] > A.t[0]);
  }
  return out;
}

// Range of the acoustic verdict % over the photo-elastic coefficients' uncertainty (1D runs only: the job sends each
// detecting material's share of dRac, peParts, and the part a 90 deg phase turn adds, dRacI; dR is linear in each
// coefficient). Materials holding >= 5 % of the detection in either structure are varied: each by 1/unc, 1 and unc,
// and (spectrum-model / estimated values) turned by -30, 0, +30 deg, alone and all together (the same factor in both
// structures: same material, same coefficient). The nominal value is always inside. -> [min, max, materials] or null
const PHASE = 30 * Math.PI / 180;
export function acRange(A, B, jo) {
  if (!A?.peParts?.length || !B?.peParts?.length) return null;
  const mats = [...new Set([...A.peParts, ...B.peParts].filter(p => p.share >= 0.05).map(p => p.mat))]
    .map(m => ({ m, a: A.peParts.find(x => x.mat === m), b: B.peParts.find(x => x.mat === m) })).filter(x => x.a && x.b);
  if (!mats.length) return null;
  const apply = (R, sel, key, f, ph) => {
    const d = Float32Array.from(R.dRac), c = f * Math.cos(ph) - 1, s = f * Math.sin(ph);
    for (const x of sel) { const P = x[key]; for (let i = 0; i < Math.min(d.length, P.dRac.length); i++) d[i] += c * P.dRac[i] + (P.dRacI ? s * P.dRacI[i] : 0); }
    return { ...R, dRac: d };
  };
  const vals = [metrics(null, null, A, B, jo).ac];
  const sets = [...mats.map(x => [x]), ...(mats.length > 1 ? [mats] : [])];
  for (const sel of sets) {
    const u = Math.max(...sel.map(x => x.a.unc)), turn = sel.some(x => x.a.src !== 'lit');
    for (const f of [1 / u, 1, u]) for (const ph of turn ? [-PHASE, 0, PHASE] : [0])
      if (f !== 1 || ph !== 0) vals.push(metrics(null, null, apply(A, sel, 'a', f, ph), apply(B, sel, 'b', f, ph), jo).ac);
  }
  return [Math.min(...vals), Math.max(...vals), mats.map(x => x.a)];
}
export const rangeTxt = rg => (rg ? `${rg[0].toPrecision(2)}–${rg[1].toPrecision(2)}` : '');

// echoes offered for the 'echo' window: expected arrivals in the reference and the defect structure
export function echoChoices(app, ref, def) {
  const out = [];
  for (const [tag, r, nm] of [['ref', ref, '정상'], ['def', def, '불량']]) {
    if (!r?.grid) continue;
    model(app, r).echoes.forEach((e, i) => out.push({ key: `${tag}:${i}`, t: e.t, label: `${nm}: ${e.label.startsWith('홀 바닥') ? '홀 바닥' : e.label} 메아리 (${e.t.toFixed(0)} ps)` }));
  }
  return out;
}
// the verdict options from the settings: { win, skip, txt }
export function judgeOpts(app, ref, def) {
  const I = defOf(app.P), skip = I.norm === 'skip' ? I.normSkip : 0;
  const normTxt = skip ? `처음 ${skip} ps를 뺀 정상 신호 최대 대비` : '정상 신호 전체 최대 대비';
  if (I.winMode === 'manual') return { win: [I.winT0, I.winT1], skip, txt: `직접 정한 구간 ${I.winT0}–${I.winT1} ps`, normTxt };
  if (I.winMode === 'echo') {
    const e = echoChoices(app, ref, def).find(x => x.key === I.echoKey);
    if (e) return { win: [e.t - I.echoHalf, e.t + I.echoHalf], skip, txt: `${e.label} ± ${I.echoHalf} ps`, normTxt };
    return { win: null, skip, txt: '자동 (고른 메아리가 없어 자동 구간)', normTxt };
  }
  return { win: null, skip, txt: '자동 (차이가 가장 큰 40 ps)', normTxt };
}
// what the measurement noise has to be at most to tell the difference (signal >= 3 x noise)
const fmt3 = x => (x < 0.01 ? x.toExponential(1) : x >= 10 ? x.toFixed(0) : x.toPrecision(2));
export const needTxt = v => (v == null ? '—' : `≤ ${fmt3(v / 3)} %`);
// (kept for old callers; the pages no longer grade, 2026-12-20)
export const grade = (val, noise) => (val == null ? null : val >= 3 * noise ? ['보임', 'ok'] : val >= noise ? ['경계', 'warn'] : ['안 보임', 'bad']);
export function verdict(app, p) {
  const I = defOf(app.P), rows = [];
  const jo = judgeOpts(app, p.A, p.B);
  const m1 = metrics(p.A.optics, p.B.optics, p.A.r1, p.B.r1, jo), m3 = p.A.r3 && p.B.r3 ? metrics(p.A.optics, p.B.optics, p.A.r3, p.B.r3, jo) : null;
  const mk = (kind, name, val, noise, note, range = null) => { const g = grade(val, noise); rows.push({ kind, name, val, noise, note, g, ok: g?.[1] === 'ok', range }); };
  mk('opt', '광학: 정적 반사율 변화 |R불량/R정상 − 1|', m1.dR, I.noiseR, `측정 레이저 ${calcOf(app.P).probe} nm, RCWA`);
  mk('1d', '음향 1D 층별 평균: 차이 신호 최대 ÷ 정상 신호 최대', m1.ac, I.noiseA, m1.tWin ? `판정 구간 ${m1.tWin[0].toFixed(0)}–${m1.tWin[1].toFixed(0)} ps (최대 ${m1.tMax.toFixed(0)} ps)${m1.inRange ? '' : ' — 계산 시간 밖'}` : '', acRange(p.A.r1, p.B.r1, jo));
  const HA = app.res3heat?.ref, HB = app.res3heat?.def;
  if (HA && HB) {
    let pk = 0, dmax = 0, ti = 0;
    for (let i = 1; i < HA.dR.length; i++) { pk = Math.max(pk, Math.abs(HA.dR[i])); const d = Math.abs(HB.dR[i] - HA.dR[i]); if (d > dmax) { dmax = d; ti = i; } }
    mk('heat', `열반사 (${HA.dims.toUpperCase()}): 차이 최대 ÷ 정상 최대`, pk ? 100 * dmax / pk : 0, I.noiseA, `${(HA.tEnd / 1000).toFixed(1)} ns까지, 최대 차이 ${HA.t[ti] < 1000 ? HA.t[ti].toFixed(0) + ' ps' : (HA.t[ti] / 1000).toFixed(2) + ' ns'} · 남은 열 ${(100 * HA.left[HA.left.length - 1]).toFixed(0)}% / ${(100 * HB.left[HB.left.length - 1]).toFixed(0)}%`);
  }
  if (m3) mk('3d', '음향 3D 실제 형상: 차이 신호 최대 ÷ 정상 신호 최대', m3.ac, I.noiseA, `판정 구간 ${m3.tWin[0].toFixed(0)}–${m3.tWin[1].toFixed(0)} ps (최대 ${m3.tMax.toFixed(0)} ps)${m3.inRange ? '' : ' — 계산 시간 밖'}`);
  return { rows, m1, m3, jo };
}
export const chip = g => h('span', { style: `display:inline-block;padding:2px 8px;border-radius:10px;font-weight:600;background:${g[1] === 'ok' ? 'var(--ok-bg,#d8f3e6)' : g[1] === 'warn' ? 'var(--warn-bg,#fdf0d5)' : 'var(--bad-bg,#fbe1e1)'};color:${g[1] === 'ok' ? 'var(--ok-ink,#11734b)' : g[1] === 'warn' ? 'var(--warn-ink,#8a5a00)' : 'var(--bad-ink,#a82424)'}` }, g[0]);
const need = msg => h('div', { class: 'muted' }, msg);
const staleNote = p => (p.fresh ? null : h('div', { class: 'note', style: 'margin-bottom:8px' }, '보이는 비교는 이전 설정의 결과입니다 — 다시 계산하세요.'));

// Which materials carry the detection at the probe wavelength and how sure their photo-elastic coefficients are
// (optics.sens from jobs._sens_info): a verdict % only cancels the coefficient when one material carries the signal.
const SRC_SHORT = { model: '스펙트럼 계산 ±2배', lit: '문헌값', est: '추정 ±3배' };
const cf = v => `${v[0].toFixed(2)}${Math.abs(v[1]) >= 0.005 ? `${v[1] < 0 ? '−' : '+'}${Math.abs(v[1]).toFixed(2)}i` : ''}`.replace(/^-/, '−');
export function sensNote(app, optics) {
  const s = optics?.sens;
  if (!s?.mats?.length) return null;
  const name = id => app.P.materials.find(m => m.id === id)?.name || id;
  const unsure = s.mats.filter(r => r.share >= 0.05 && r.src !== 'lit');
  const list = s.mats.filter(r => r.share >= 0.02).map(r => `${name(r.mat)} ${(100 * r.share).toFixed(0)}% (dn/dη ${r.dndeta ? cf(r.dndeta) : '—'}, ${SRC_SHORT[r.src] || r.src})`).join(' · ');
  // the share is of the whole detection; the defect echo can be read in a different layer than the reference peak, so
  // a dominant share does not by itself make the verdict % independent of the coefficient (1D shows the actual range)
  const msg = `실제 신호 크기는 이 계수에 비례합니다${unsure.length ? ` (${unsure.map(r => name(r.mat)).join(', ')}: ${Math.max(...unsure.map(r => r.unc))}배 범위)` : ''}. 판정 %(정상 대비)가 계수에 얼마나 흔들리는지는 1D 판정 줄의 "계수 범위"에 나옵니다 — 불량 메아리를 읽는 층과 정상 신호 최대를 만드는 층이 다르면 크게 흔들립니다.`;
  return h('div', { class: 'small muted', style: 'margin-top:6px' }, `감지 재료 (프로브 ${s.lam?.toFixed?.(0) ?? ''} nm): ${list}. ${msg}`);
}

export function verdictView(app) {
  const p = pairOf(app);
  if (!p) return need('3단계에서 정상 · 불량을 계산하면 판정이 나옵니다.');
  const v = verdict(app, p), desc = p.pair?.desc || '';
  const jtxt = `판정 구간: ${v.jo.txt} · % 기준: ${v.jo.normTxt} (왼쪽 "판정 구간"에서 바꿈)`;
  return h('div', {}, staleNote(p),
    h('div', { style: 'display:flex;gap:10px;align-items:center;flex-wrap:wrap;margin-bottom:8px' },
      h('span', { class: 'small muted' }, `배열 불량 (모든 홀이 같은 불량) · ${desc} · 정상 R ${(100 * p.A.optics.R).toFixed(2)}% · 불량 R ${(100 * p.B.optics.R).toFixed(2)}%`),
      dlButton('CSV: 판정', '판정 표', () => {
        const q = x => `"${String(x).replace(/"/g, '""')}"`;
        const lines = ['검사 방식,불량 신호 (%),보려면 필요한 잡음 (%; 신호의 1/3),비고',
          ...v.rows.map(x => [q(x.name), x.val ?? '', x.val == null ? '' : x.val / 3, q(x.note)].join(','))];
        download(`${fileBase(app)}_배열불량_판정.csv`, '﻿' + [q(desc), ...lines].join('\r\n'));
      })),
    h('table', { class: 'kvt', style: 'width:100%;border-collapse:collapse' },
      h('tr', {}, ...['검사 방식', '불량 신호', '보려면 필요한 잡음', '비고'].map(t => h('th', { style: 'text-align:left;padding:6px;border-bottom:1px solid var(--line)' }, t))),
      ...v.rows.map(x => h('tr', {},
        h('td', { style: 'padding:6px' }, x.name),
        h('td', { class: 'mono', style: 'padding:6px' }, x.val == null ? '—' : x.val < 0.01 ? x.val.toExponential(1) + ' %' : x.val.toPrecision(3) + ' %',
          x.range ? h('div', { class: 'small muted', title: `감지 재료의 광탄성 계수(dn/dη)를 불확실성 범위(${x.range[2].map(r => `${r.mat} ×1/${r.unc}–×${r.unc}${r.src !== 'lit' ? ', 위상 ±30°' : ''}`).join(', ')})로, 하나씩 또 함께 바꿨을 때 이 %의 범위 (1D, 다시 계산 없이)` }, `계수 범위 ${rangeTxt(x.range)} %`) : null),
        h('td', { class: 'mono', style: 'padding:6px', title: '신호가 잡음의 3배 이상이어야 구분된다고 볼 때, 측정 잡음(정상 신호 최대 대비 %, 광학은 반사율 반복성)이 이 값 이하여야 합니다' }, needTxt(x.val),
          x.range ? h('div', { class: 'small muted' }, `계수 범위: ≤ ${fmt3(x.range[0] / 3)}–${fmt3(x.range[1] / 3)} %`) : null),
        h('td', { class: 'small muted', style: 'padding:6px' }, x.note)))),
    sensNote(app, p.A.optics),
    h('div', { class: 'small muted', style: 'margin-top:10px' },
      jtxt + '. "보려면 필요한 잡음" = 불량 신호의 1/3 (신호가 잡음의 3배 이상이어야 구분된다고 볼 때). 실제 장비의 잡음을 알면 그 값과 비교하세요 — 이 앱은 보임 / 안 보임을 정하지 않습니다. 음향 신호의 절대 크기는 재료 계수(대략값)에 따르므로 정상 신호 대비 비율로 나타냅니다. 1D는 홀 산란이 없어 3D보다 차이를 크게 보는 경향이 있습니다 — 최종 판단은 3D로 하세요. 이 표는 모든 홀이 같은 불량인 경우(상한)이고, 콘택 하나만 불량인 경우는 아래 "단일 콘택"에서 봅니다.'));
}

export function scatterEta(app, redraw) {
  const p = pairOf(app);
  if (!p) return need('정상과 불량을 함께 계산하면 불량 산란파가 나옵니다.');
  const u = (app.ui.cmp ??= {}), use3 = u.dim !== '1d' && p.A.r3 && p.B.r3, A = use3 ? p.A.r3 : p.A.r1, B = use3 ? p.B.r3 : p.B.r1;
  const { etaNt: nt, etaNz: nzp, kSurf: ks, dz } = A, nz = nzp - ks;
  const ntB = Math.min(nt, B.etaNt);
  const img = new Float32Array(nz * nt);
  for (let k = 0; k < nz; k++) for (let t = 0; t < ntB; t++) img[k * nt + t] = B.eta[t * nzp + k + ks] - A.eta[t * nzp + k + ks];
  const sorted = Float32Array.from(img, Math.abs).sort(), m = sorted[Math.floor(sorted.length * 0.997)] || 1;
  const cv = drawImage(h('canvas'), img, nt, nz, 'div', [-m, m], { hover: (t, k, v) => `시간 ${(A.etaT0 + t * A.etaDt).toFixed(0)} ps · 깊이 ${((k + 0.5) * dz).toFixed(0)} nm · 불량 − 정상 ${v.toExponential(2)}` });
  const T1 = A.etaT0 + (nt - 1) * A.etaDt, D = nz * dz, rr = { grid: p.B.grid, optics: p.B.optics }, dmB = model(app, p.B);
  const W = Math.max(420, Math.min(1100, (document.getElementById('kCenter')?.clientWidth || 900) - 100));
  const fr = framed(cv, { cssW: W, cssH: 420, x: { lo: A.etaT0, hi: T1, label: '시간 (ps)' }, y: { lo: 0, hi: D, label: '깊이 (nm)' },
    overlay: (g, X, Y) => {
      boundLines(app, rr, g, X, Y, A.etaT0, T1, 0, D);
      if (app.ui.marks?.echo === false) return;
      for (const b of dmB.bounds.filter(b => b.z > dz)) polyline(g, dmB.path(b).filter(([t]) => t <= T1).map(([t, z]) => [X(t), Y(z)]), ECHO_B);
    } });
  return h('div', {}, staleNote(p),
    h('div', { style: 'display:flex;gap:12px;align-items:center;flex-wrap:wrap;margin-bottom:6px' },
      p.A.r3 && p.B.r3 ? h('div', { class: 'seg' }, ...[['3d', '3D 계산 결과'], ['1d', '1D 계산 결과']].map(([k, l]) =>
        h('button', { class: (use3 ? '3d' : '1d') === k ? 'on' : '', onclick: () => { u.dim = k; redraw(); } }, l))) : h('span', { class: 'small muted' }, '1D 계산 결과 (3D로 계산하면 3D도 볼 수 있음)'),
      marksBar(app, true, redraw),
      dlButton('CSV: 불량 산란파', '불량 − 정상 가로 평균 변형 (행 = 깊이, 열 = 시간)', () => {
        const ts = Array.from({ length: nt }, (_, i) => A.etaT0 + i * A.etaDt), zs = Array.from({ length: nz }, (_, k) => (k + 0.5) * dz);
        download(`${fileBase(app)}_불량산란파_${use3 ? '3D' : '1D'}.csv`, csvMatrix('깊이 (nm) \\ 시간 (ps)', ts, zs, (k, t) => img[k * nt + t]));
      })),
    h('div', { class: 'small muted', style: 'margin-bottom:6px' }, '불량 구조의 변형에서 정상 구조의 변형을 뺀 것 (가로 평균). 불량이 없으면 0이고, 불량에서 새로 생긴 파동(산란파)만 남습니다. 점선 경계는 불량 구조 기준, 빨간 점선은 불량 구조의 예상 메아리 경로.'),
    fr, colorbar('div', -m, m, '불량 − 정상 변형 η_zz'));
}

export function scatterAnim(app, redraw) {
  const p = pairOf(app);
  if (!p?.pair?.store || !p.B.r3) return need('불량 산란파 애니메이션은 정상과 불량을 함께 3D로 계산하면 나옵니다.');
  const st = (app.ui.cmp ??= {}).anim ??= {};
  // one object per result: fetched slices are cached on it
  p.pair.scatter ??= { r3: { store: p.pair.store, kSurf: p.B.r3.kSurf, dz: p.B.r3.dz }, grid: p.B.grid, optics: p.B.optics };
  return h('div', {}, staleNote(p), animView(app, p.pair.scatter, {
    ui: st, fileTag: '불량산란파', redraw,
    compNames: { all: '불량 − 정상 변형 (불량 산란파)', down: '불량 − 정상, 내려가는 파', up: '불량 − 정상, 올라오는 파 (측정 쪽으로 돌아오는 불량 정보)' } }));
}

export function sweepView(app) {
  const S = app.res3sweep, I = defOf(app.P);
  if (!S?.rows.length) return need('왼쪽 "불량 스윕"에서 바꿀 항목과 값을 정하고 실행하세요. 값마다 정상 · 불량을 1D로 비교합니다 (값마다 1D 계산 시간).');
  const xs = S.rows.map(x => x.v), name = S.item === '__atten' ? '감쇠 배율' : S.item;
  const ser = [
    { name: '광학: 정적 반사율 변화 (%)', color: SERIES[3], xs, ys: S.rows.map(x => Math.max(x.dR, 1e-8)), markers: true, r: 3 },
    { name: '음향 1D: 차이 최대 ÷ 정상 최대 (%)', color: SERIES[0], xs, ys: S.rows.map(x => Math.max(x.ac, 1e-8)), markers: true, r: 3 },
  ];
  return h('div', {},
    dlButton('CSV: 스윕', '스윕 결과 표', () => download(`${fileBase(app)}_스윕_${name}.csv`, csvColumns([[name, xs], ['광학 정적 반사율 변화 (%)', S.rows.map(x => x.dR)],
      ['음향 1D 차이 최대 ÷ 정상 최대 (%)', S.rows.map(x => x.ac)], ['가장 큰 차이 시각 (ps)', S.rows.map(x => x.tMax)]]))),
    h('div', { class: 'small muted', style: 'margin-bottom:6px' }, `${name}을(를) 바꿔 가며 정상 · 불량 비교 (1D 층별 평균, 배열 불량). 1D는 3D보다 음향 차이를 크게 보는 경향이 있습니다.`),
    lineChart(ser, { height: 320, xlabel: name, ylabel: '불량 신호 (%)', logY: true }),
    lineChart([{ name: '가장 큰 차이가 나는 시각 (ps)', color: SERIES[2], xs, ys: S.rows.map(x => x.tMax), markers: true, r: 3 }], { height: 200, xlabel: name, ylabel: '시각 (ps)', legend: true }),
    h('table', { class: 'kvt small', style: 'margin-top:8px' },
      h('tr', {}, ...[name, '광학 (%)', '음향 1D (%)', '최대 차이 시각 (ps)'].map(t => h('th', { style: 'text-align:left;padding:3px 8px' }, t))),
      ...S.rows.map(x => h('tr', {}, h('td', { style: 'padding:3px 8px' }, x.v), h('td', { class: 'mono', style: 'padding:3px 8px' }, x.dR.toExponential(2)),
        h('td', { class: 'mono', style: 'padding:3px 8px' }, x.ac.toPrecision(3)), h('td', { class: 'mono', style: 'padding:3px 8px' }, x.tMax.toFixed(0))))));
}
