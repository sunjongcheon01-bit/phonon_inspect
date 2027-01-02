// Seen from the top: (a) maps of one structure - absorbed pump energy, probe sensitivity, static reflectance (each
// position as its own film stack), surface displacement u_z(t), surface temperature T(t); (b) scanned-spot images
// (C-scan): the acoustic signal a Gaussian pump/probe spot would measure at every position over the cell, for the
// normal and the defect structure and their difference (server /api/cscan from the per-column signals of 3D runs).
import { h } from '/optic/web/core/util.js';
import { drawImage, colorbar } from '/optic/web/ui/plot.js';
import { framed } from './axes.js';
import { f32 } from './jobs.js';
import { calcOf } from './settings.js';
import { download, csvMatrix, dlButton, fileBase } from './export.js';

// one image (ny, nx) with axes in nm; tile: repeat n x n (periodic cell)
function panel(title, data, ny, nx, hx, hy, cmap, range, tile = 1, mark = null, cssW = 300) {
  const NY = ny * tile, NX = nx * tile, img = new Float32Array(NY * NX);
  for (let j = 0; j < NY; j++) for (let i = 0; i < NX; i++) img[j * NX + i] = data[(j % ny) * nx + (i % nx)];
  const cv = drawImage(h('canvas'), img, NX, NY, cmap, range, { hover: (i, j, v) => `x ${((i + 0.5) * hx).toFixed(0)} nm · y ${((j + 0.5) * hy).toFixed(0)} nm · ${v.toPrecision(3)}` });
  const W = NX * hx, D = NY * hy;
  const fr = framed(cv, { cssW, cssH: cssW * D / W, x: { lo: 0, hi: W, label: 'x (nm)' }, y: { lo: 0, hi: D, label: 'y (nm)' },
    overlay: mark ? (g, X, Y) => { g.append(Object.assign(document.createElementNS('http://www.w3.org/2000/svg', 'circle'), {})); const c = g.lastChild; c.setAttribute('cx', X((mark[1] + 0.5) * hx)); c.setAttribute('cy', Y((mark[0] + 0.5) * hy)); c.setAttribute('r', 7); c.setAttribute('fill', 'none'); c.setAttribute('stroke', '#8a4fd8'); c.setAttribute('stroke-width', 2); } : null });
  return h('div', {}, h('div', { class: 'small', style: 'font-weight:600;margin-bottom:2px' }, title), fr);
}

// ---- (a) maps -------------------------------------------------------------------------------------------------------
async function getJSON(url) { const r = await fetch(url); const d = await r.json(); if (d.error) throw new Error(d.error); return d; }

// only: which maps this place shows (the optics tab: q, s, R; the heat tab: T; the top-view tab: u); key: its own
// UI state (chosen map, frame, tiling)
export function topMaps(app, src, redraw, only = ['q', 's', 'R', 'u', 'T'], key = 'top') {
  const u = (app.ui[key] ??= {}), o = src.optics, top = o?.top, H = src.heat, store = src.r3?.store?.id;
  const kinds = [['q', '빛 흡수 (깊이 방향 합)', !!top], ['s', '측정 감도 (깊이 방향 합)', !!top], ['R', '반사도', !!top?.R],
    ['u', '표면 움직임 u_z (시간)', !!store], ['T', '윗면 온도 (시간)', !!H?.surf]].filter(k => only.includes(k[0]));
  u.map ??= only[0];
  if (!kinds.find(k => k[0] === u.map && k[2])) u.map = kinds.find(k => k[2])?.[0] || only[0];
  const seg = kinds.length < 2 ? null : h('div', { class: 'seg', style: 'margin-bottom:6px;flex-wrap:wrap' }, ...kinds.map(([k, l, ok]) =>
    h('button', { class: u.map === k ? 'on' : '', disabled: !ok, title: ok ? '' : k === 'u' ? '3D 계산을 하면 나옵니다' : k === 'T' ? '3D 열 계산을 하면 나옵니다' : '3D 계산이나 "빛 흡수 · 측정 감도만"을 하면 나옵니다', onclick: () => { u.map = k; redraw(); } }, l)));
  const g = src.grid, tile = u.tile ?? 1;
  if (!kinds.some(k => k[2])) return h('div', {}, seg, h('div', { class: 'muted' }, only.includes('u') ? '3D 계산을 하면 위에서 본 표면 움직임이 나옵니다.' : only.includes('T') ? '3D 열 계산을 하면 위에서 본 윗면 온도가 나옵니다.' : '3D 계산이나 "빛 흡수 · 측정 감도만" 계산을 하면 위에서 본 분포가 나옵니다.'));
  let body;
  if (u.map === 'q' || u.map === 's' || u.map === 'R') {
    const [ny, nx] = top.shape, d = f32(top[u.map]);
    const rg = u.map === 'R' ? top.Rrange : [0, 1];
    const lab = { q: '흡수된 에너지 (최대 = 1)', s: '측정 감도 (최대 = 1)', R: '반사도' }[u.map];
    body = h('div', {}, panel(lab, d, ny, nx, g.hx, g.hy, 'heat', rg, tile), colorbar('heat', rg[0], rg[1], lab),
      dlButton('CSV: 이 그림', lab, () => download(`${fileBase(app)}_윗면_${u.map}.csv`, csvMatrix('y (nm) \\ x (nm)', Array.from({ length: nx }, (_, i) => (i + 0.5) * g.hx), Array.from({ length: ny }, (_, j) => (j + 0.5) * g.hy), (j, i) => d[j * nx + i]))));
  } else if (u.map === 'u') {
    // normal and defect side by side (and their difference), one time slider; cached on app (src is rebuilt on
    // every redraw: caching on it refetched forever)
    const cache = (app._surf ??= {}), ids = [store, src.r3B?.store?.id].filter(Boolean);
    for (const id of ids) if (!cache[id]) {
      cache[id] = { loading: true };
      getJSON(`/api/surface?store=${id}`).then(d => { cache[id] = { ...d, u: f32(d.u) }; redraw(); }).catch(e => { cache[id] = { error: e.message }; redraw(); });
    }
    const S = ids.map(id => cache[id]);
    if (S.some(x => x.loading)) body = h('div', { class: 'muted' }, '표면 움직임 불러오는 중…');
    else if (S.some(x => x.error)) body = h('div', { class: 'note err' }, '표면 움직임을 읽지 못했습니다 (보관하지 않은 이전 결과는 지워졌을 수 있음): ' + S.find(x => x.error).error);
    else {
      const [A, B] = S, sc = Math.max(...S.map(x => x.scale || 0)) || 1;
      const lay = [{ name: B ? '정상' : '', data: A.u, scale: sc, cmap: 'div' }];
      if (B) {
        lay.push({ name: src.defName || '불량', data: B.u, scale: sc, cmap: 'div' });
        if (B.u.length === A.u.length) {
          const D = new Float32Array(A.u.length); let m = 0;
          for (let i = 0; i < D.length; i++) { D[i] = B.u[i] - A.u[i]; m = Math.max(m, Math.abs(D[i])); }
          lay.push({ name: '불량 − 정상', data: D, scale: m || 1, cmap: 'div', own: true });
        }
      }
      if (u.curSeek != null && A.t?.length) {       // a time picked on the signal chart: the nearest frame
        let bi = 0; for (let f = 0; f < A.t.length; f++) if (Math.abs(A.t[f] - u.curSeek) < Math.abs(A.t[bi] - u.curSeek)) bi = f;
        u.mapF = bi; delete u.curSeek;
      }
      body = timeMaps(app, '표면 움직임 u_z (pm)', lay, A.shape, A.t, A.hx, A.hy, tile, u);
    }
  } else {
    const s = H.surf, d = f32(s.T);
    let mx = 0; for (const v of d) mx = Math.max(mx, v);
    body = timeMaps(app, '윗면 온도 상승 (K)', [{ name: '', data: d, scale: mx, cmap: 'heat', positive: true }], s.shape, s.t, g.hx, g.hy, tile, u);
  }
  return h('div', {}, seg,
    h('label', { class: 'small', style: 'display:inline-flex;gap:4px;align-items:center;margin-bottom:6px' },
      h('input', { type: 'checkbox', checked: tile > 1, onchange: e => { u.tile = e.target.checked ? 3 : 1; redraw(); } }), '셀을 3 × 3으로 반복해서 보기'),
    body);
}

// (nf, ny, nx) stacks shown side by side at one time, with a time slider and a play button. layers: [{ name, data,
// scale, cmap, positive, own }] (own: its own colour range, e.g. the difference). Each map has a colour-level slider:
// its colour range = level x the layer's full range (1 % - 100 %, log steps; values beyond saturate), so weak late
// waves can be brought up map by map.
function timeMaps(app, label, layers, shape, ts, hx, hy, tile, u) {
  const [nf, ny, nx] = shape;
  u.mapF = Math.min(u.mapF ?? 0, nf - 1);
  const lv = (u.levels ??= {}), keyOf = (L, i) => L.name || `l${i}`;
  const tl = f => (ts[f] < 1000 ? ts[f].toFixed(0) + ' ps' : (ts[f] / 1000).toFixed(2) + ' ns');
  const many = layers.length > 1, cssW = many ? 240 : 300;
  const fmt = v => (v >= 100 ? v.toFixed(0) : v >= 10 ? v.toFixed(1) : v.toPrecision(2));
  const range = (L, i) => (L.scale || 1) * (lv[keyOf(L, i)] ?? 1);
  const wraps = layers.map(() => h('div')), bars = layers.map(() => h('div')), tEl = h('span', { class: 'small mono', style: 'min-width:80px' });
  const slider = h('input', { type: 'range', min: 0, max: nf - 1, value: u.mapF, style: 'width:320px', oninput: e => { u.mapF = +e.target.value; show(u.mapF); } });
  const drawOne = (L, i, f) => {
    const fr = L.data.subarray(f * ny * nx, (f + 1) * ny * nx), m = range(L, i);
    wraps[i].replaceChildren(panel(L.name || `${label} · t = ${tl(f)}`, fr, ny, nx, hx, hy, L.cmap, L.positive ? [0, m] : [-m, m], tile, null, cssW));
  };
  const barOne = (L, i) => {
    const m = range(L, i);
    bars[i].replaceChildren(colorbar(L.cmap, L.positive ? 0 : -m, m, `${L.name ? L.name + ' — ' : ''}${label}`));
  };
  const show = f => { tEl.textContent = `t = ${tl(f)}`; layers.forEach((L, i) => drawOne(L, i, f)); if (slider.isConnected) u.onFrame?.(ts[f]); };
  // level slider: 0..100 -> 1 % .. 100 % of the full range (log)
  const levelRow = (L, i) => {
    const k = keyOf(L, i), cur = lv[k] ?? 1, out = h('span', { class: 'small mono', style: 'min-width:44px' }, `${Math.round(100 * cur)}%`);
    return h('div', { style: 'display:flex;gap:6px;align-items:center;margin:4px 0 2px' },
      h('span', { class: 'small', title: '색 범위를 전체 범위의 몇 %로 좁힐지 정합니다. 작게 하면 약한 음파가 진하게 보입니다. 범위를 넘는 값은 가장 진한 색이 됩니다' }, '색 범위'),
      h('input', { type: 'range', min: 0, max: 100, step: 1, value: Math.round(50 * (Math.log10(cur) + 2)), style: 'width:120px',
        oninput: e => { const v = 10 ** (+e.target.value / 50 - 2); lv[k] = v; out.textContent = `${v < 0.1 ? (100 * v).toFixed(1) : Math.round(100 * v)}%`; drawOne(L, i, u.mapF); barOne(L, i); } }),
      out,
      h('button', { class: 'ghost small', title: '전체 범위로', onclick: () => { delete lv[k]; out.textContent = '100%'; drawOne(L, i, u.mapF); barOne(L, i); e_reset(i); } }, '↺'));
  };
  const rows = layers.map((L, i) => levelRow(L, i));
  const e_reset = i => { const r = rows[i].querySelector('input[type=range]'); if (r) r.value = 100; };
  // play: steps through the frames (a loop); stops by itself when the view is replaced
  let timer = null;
  const play = h('button', { class: 'ghost small', style: 'min-width:70px' }, '▶ 재생');
  const stop = () => { clearInterval(timer); timer = null; play.textContent = '▶ 재생'; };
  play.onclick = () => {
    if (timer) return stop();
    play.textContent = '⏸ 멈춤';
    timer = setInterval(() => {
      if (!play.isConnected) return stop();
      u.mapF = (u.mapF + 1) % nf; slider.value = u.mapF; show(u.mapF);
    }, Math.max(60, Math.round(4000 / nf)));
  };
  show(u.mapF);
  requestAnimationFrame(() => { if (slider.isConnected) u.onFrame?.(ts[u.mapF]); });   // the frame really shown
  layers.forEach((L, i) => barOne(L, i));
  return h('div', {},
    h('div', { style: 'display:flex;gap:10px;align-items:center;margin-bottom:6px' }, play, slider, tEl),
    many ? h('div', { class: 'small', style: 'font-weight:600;margin-bottom:2px' }, label) : null,
    h('div', { style: 'display:flex;gap:16px;flex-wrap:wrap;align-items:flex-start' },
      ...layers.map((L, i) => h('div', {}, wraps[i], rows[i], bars[i]))),
    h('div', { class: 'small muted', style: 'margin-top:4px' }, `처음의 색 범위는 모든 시간의 최대값에 맞춰져 있습니다${layers.filter(L => !L.own).length > 1 ? ' (정상과 불량은 같은 범위)' : ''}${layers.some(L => L.own) ? ', 불량 − 정상은 따로 맞춤' : ''}. 그림마다 "색 범위"로 따로 조절합니다.`));
}

// ---- (b) scanned-spot images -----------------------------------------------------------------------------------------
// ctx: { a: column store of the normal structure, b: of the defect, spot (nm), gate [t0, t1], tile, label }
function cscanView(app, ctx, redraw, mode = 'scan') {
  if (!ctx.a) return h('div', { class: 'muted' }, ctx.why || '정상 · 불량을 3D로 함께 계산하면 나옵니다.');
  const spot = mode === 'tof' ? -1 : ctx.spot;
  const key = [ctx.a, ctx.b, spot, ctx.gate?.[0], ctx.gate?.[1]].join('|');
  app._cscan ??= {};
  const C = app._cscan[key];
  if (!C) {
    app._cscan[key] = { loading: true };
    const qs = new URLSearchParams({ a: ctx.a, ...(ctx.b ? { b: ctx.b } : {}), spot: spot || 0, ...(ctx.gate ? { t0: ctx.gate[0], t1: ctx.gate[1] } : {}) });
    const dec = x => (x ? f32(x) : null);
    getJSON('/api/cscan?' + qs).then(d => { app._cscan[key] = { ...d, A: dec(d.A), B: dec(d.B), D: dec(d.D), TA: dec(d.TA), TB: dec(d.TB), TD: dec(d.TD) }; redraw(); })
      .catch(e => { app._cscan[key] = { error: e.message }; redraw(); });
  }
  if (!C || C.loading) return h('div', { class: 'muted' }, '계산 중…');
  if (C.error) return h('div', { class: 'note err' }, '만들지 못했습니다 (오래된 결과는 지워졌을 수 있습니다. 3D를 다시 계산하세요): ' + C.error);
  if (mode === 'tof' && !C.TA) return h('div', { class: 'note' }, '메아리 지도를 보려면 PHONON.bat으로 서버를 다시 켜세요.');
  const [ny, nx] = C.shape, t = ctx.tile || 1, W = 240;
  let mx = 0; for (const v of C.A) mx = Math.max(mx, v); if (C.B) for (const v of C.B) mx = Math.max(mx, v);
  let dmx = 0; if (C.D) for (const v of C.D) dmx = Math.max(dmx, v);
  const strength = h('div', { style: 'display:flex;gap:16px;flex-wrap:wrap;align-items:flex-start' },
    panel('정상', C.A, ny, nx, C.hx, C.hy, 'heat', [0, mx || 1], t, null, W),
    C.B ? panel('불량', C.B, ny, nx, C.hx, C.hy, 'heat', [0, mx || 1], t, null, W) : null,
    C.D ? panel(`불량 − 정상 (최대 ${C.Dmax.toPrecision(3)} %)`, C.D, ny, nx, C.hx, C.hy, 'heat', [0, dmx || 1], t, t === 1 ? C.Dat : null, W) : null);
  const sBars = h('div', { style: 'display:flex;gap:16px;flex-wrap:wrap' }, colorbar('heat', 0, mx || 1, '세기 (%)'), C.D ? colorbar('heat', 0, dmx || 1, '불량 − 정상 (%)') : null);
  const gateTxt = `${C.gate[0].toFixed(0)}–${C.gate[1].toFixed(0)} ps`;
  const csv = C.D ? dlButton('CSV', '위치별 불량 − 정상 (%)', () => download(`${fileBase(app)}_${mode === 'tof' ? '메아리지도' : '스캔영상'}_차이.csv`,
    csvMatrix('y (nm) \\ x (nm)', Array.from({ length: nx }, (_, i) => (i + 0.5) * C.hx), Array.from({ length: ny }, (_, j) => (j + 0.5) * C.hy), (j, i) => C.D[j * nx + i]))) : null;
  if (mode !== 'tof') return h('div', {},
    h('div', { class: 'small muted', style: 'margin-bottom:6px' }, `Spot ${ctx.spot || '균일 조명'}${ctx.spot ? ' nm' : ''} · 구간 ${gateTxt} · 각 위치에 spot을 놓고 측정한 신호의 최대값 (정상 신호 대비 %)${ctx.label ? ' · ' + ctx.label : ''}`),
    strength, sBars, csv,
    h('div', { class: 'small muted', style: 'margin-top:4px', title: '3D(균일 조명) 계산에서 저장한 위치별 신호에 레이저 spot의 세기 분포를 곱해 구합니다. spot이 구조보다 넓을 때 정확합니다. 셀이 spot보다 좁으면 이웃 셀의 불량도 함께 측정됩니다. 늦은 시간 구간에서는 음파가 옆으로 퍼져 영상이 흐려집니다.' }, 'spot이 셀보다 넓으면 영상이 평평해집니다. 위치는 첫 메아리 구간에서 가장 잘 보입니다. ⓘ'));
  // echo map: each position's own signal (no spot) - when its echo peak arrives in the gate, and how strong it is
  const tr = [C.gate[0], C.gate[1]];
  return h('div', {},
    h('div', { class: 'small muted', style: 'margin-bottom:6px' }, `각 위치에서 나온 메아리 · 구간 ${gateTxt}${ctx.label ? ' · ' + ctx.label : ''}`),
    h('div', { class: 'small', style: 'font-weight:600' }, '도착 시간 (구간 안에서 가장 큰 봉우리)'),
    h('div', { style: 'display:flex;gap:16px;flex-wrap:wrap;align-items:flex-start' },
      panel('정상', C.TA, ny, nx, C.hx, C.hy, 'seq', tr, t, null, W),
      C.TB ? panel('불량', C.TB, ny, nx, C.hx, C.hy, 'seq', tr, t, null, W) : null,
      C.TD ? panel('불량 − 정상 신호가 큰 시간', C.TD, ny, nx, C.hx, C.hy, 'seq', tr, t, null, W) : null),
    colorbar('seq', tr[0], tr[1], '도착 시간 (ps)'),
    h('div', { class: 'small', style: 'font-weight:600;margin-top:10px' }, '세기 (구간 최대)'),
    strength, sBars, csv,
    h('div', { class: 'small muted', style: 'margin-top:4px' }, '불량이 있는 위치는 메아리의 도착 시간이나 세기가 다릅니다. 더 얕은 곳에서 반사되면 더 빨리 도착합니다. 시간 구간을 메아리 하나에 맞추면 잘 보입니다.'));
}

export function topView(app, src, csctx, redraw) {
  const u = (app.ui.top ??= {});
  if (!csctx) return topMaps(app, src, redraw, ['u']);          // stage 3: surface motion only
  if (u.cg0 != null || u.cg1 != null) csctx = { ...csctx, gate: [u.cg0 ?? 0, u.cg1 ?? 1e9] };
  u.part ??= 'maps';
  const gateIn = [
    h('span', { class: 'small', title: '이 시간 구간의 신호만 봅니다. 비워 두면 판정 구간을 씁니다. 메아리 하나에 맞추면 잘 보입니다' }, '시간 구간 (ps)'),
    h('input', { type: 'number', step: 10, min: 0, value: u.cg0 ?? '', placeholder: csctx.gate ? csctx.gate[0].toFixed(0) : '처음', style: 'width:70px', onchange: e => { u.cg0 = e.target.value === '' ? null : +e.target.value; redraw(); } }),
    h('span', { class: 'small' }, '–'),
    h('input', { type: 'number', step: 10, min: 0, value: u.cg1 ?? '', placeholder: csctx.gate ? csctx.gate[1].toFixed(0) : '끝', style: 'width:70px', onchange: e => { u.cg1 = e.target.value === '' ? null : +e.target.value; redraw(); } }),
    csctx.tileable ? h('label', { class: 'small', style: 'display:inline-flex;gap:4px;align-items:center' },
      h('input', { type: 'checkbox', checked: (u.ctile ?? 3) > 1, onchange: e => { u.ctile = e.target.checked ? 3 : 1; redraw(); } }), '3 × 3') : null];
  return h('div', {},
    h('div', { class: 'seg', style: 'margin-bottom:8px' }, ...[['maps', '표면 움직임'], ['tof', '메아리 지도'], ['cscan', '스캔 영상 (spot)']].map(([k, l]) =>
      h('button', { class: u.part === k ? 'on' : '', onclick: () => { u.part = k; redraw(); } }, l))),
    u.part === 'maps' ? topMaps(app, src, redraw, ['u'])
      : u.part === 'tof' ? h('div', {}, h('div', { style: 'display:flex;gap:10px;align-items:center;flex-wrap:wrap;margin-bottom:6px' }, ...gateIn), cscanView(app, csctx, redraw, 'tof'))
      : h('div', {},
        h('div', { style: 'display:flex;gap:10px;align-items:center;flex-wrap:wrap;margin-bottom:6px' },
          h('span', { class: 'small', title: '이 영상에만 적용되는 값입니다. 처음에는 왼쪽에서 정한 spot 크기를 씁니다' }, 'Spot (nm)'),
          h('input', { type: 'number', step: 100, min: 0, value: csctx.spot, style: 'width:90px', onchange: e => { u.cspot = Math.max(0, +e.target.value || 0); redraw(); } }),
          u.cspot != null ? h('button', { class: 'ghost small', onclick: () => { delete u.cspot; redraw(); } }, `${calcOf(app.P).spotD} nm로`) : null,
          ...gateIn),
        cscanView(app, csctx, redraw)));
}

// spot used for the scan image: a value tried on this tab, else the stage-4 spot 지름
export const cscanSpot = app => app.ui.top?.cspot ?? (calcOf(app.P).spotD || 2000);
