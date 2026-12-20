// P7 — inspection report: one self-contained HTML document (structure, defect, materials, inspection modes with their
// pupils, detector, conditions, SNR results, sweeps, images of the best condition, an automatic commentary and the
// assumptions). Charts are inline SVG and images are PNG data URLs, so the file opens anywhere and prints to PDF.
import { activeCase } from '../core/state.js';
import { TYPE_INFO } from '../geom/studio.js';
import { DEFECT_KINDS, DEFECT_FIELDS } from '../geom/defects.js';
import { optName, isCustom, customOf } from '../model/materials.js';
import { f32 } from '../api.js';
import { cmaps, cssColor, SERIES } from './plot.js';
import { pupilSvg, modeKind } from './pupilView.js';

const esc = s => String(s ?? '').replace(/[&<>"]/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' })[c]);
const sci = v => (v == null || !isFinite(v) ? '–' : Math.abs(v) >= 0.01 && Math.abs(v) < 1e4 ? (+v.toPrecision(3)).toString() : v.toExponential(2));
const pct = v => (v == null ? '–' : (100 * v).toFixed(Math.abs(v) < 0.01 ? 3 : 2) + '%');
const NOISE = { shot: '광자 샷 노이즈', read: '읽기 노이즈', wafer: '웨이퍼(공정) 노이즈' };

// array (row = y) -> PNG data URL with a colormap
function imgURL(data, n, cmap, range, px = 220) {
  const cv = document.createElement('canvas'); cv.width = n; cv.height = n;
  const g = cv.getContext('2d'), im = g.createImageData(n, n), f = cmaps[cmap], [lo, hi] = range;
  for (let k = 0; k < n * n; k++) { const c = f((data[k] - lo) / (hi - lo || 1)); im.data[k * 4] = c[0]; im.data[k * 4 + 1] = c[1]; im.data[k * 4 + 2] = c[2]; im.data[k * 4 + 3] = 255; }
  g.putImageData(im, 0, 0);
  const big = document.createElement('canvas'); big.width = big.height = px;
  const b = big.getContext('2d'); b.imageSmoothingEnabled = n < px / 3 ? false : true; b.drawImage(cv, 0, 0, px, px);
  return big.toDataURL('image/png');
}
const rangeOf = (arrs, sym) => {
  let lo = Infinity, hi = -Infinity; for (const a of arrs) for (const v of a) { lo = Math.min(lo, v); hi = Math.max(hi, v); }
  if (sym) { const m = Math.max(Math.abs(lo), Math.abs(hi)) || 1; return [-m, m]; }
  return hi > lo ? [lo, hi] : [lo - 1, hi + 1];
};

// Small SVG line chart: series [{ name, color, xs, ys }], optional horizontal line.
function svgChart(series, { w = 640, hgt = 240, xlabel = '', ylabel = '', hline = null } = {}) {
  const m = { l: 56, r: 12, t: 12, b: 38 };
  const xs = series.flatMap(s => s.xs), ys = series.flatMap(s => s.ys).filter(v => isFinite(v)).concat(hline != null ? [hline] : []);
  if (!xs.length || !ys.length) return '';
  let [x0, x1] = [Math.min(...xs), Math.max(...xs)], [y0, y1] = [Math.min(0, ...ys), Math.max(...ys)];
  if (x1 === x0) x1 = x0 + 1; if (y1 === y0) y1 = y0 + 1; y1 += (y1 - y0) * 0.06;
  const X = v => m.l + (v - x0) / (x1 - x0) * (w - m.l - m.r), Y = v => m.t + (1 - (v - y0) / (y1 - y0)) * (hgt - m.t - m.b);
  const ticks = (a, b, n) => { const st = 10 ** Math.floor(Math.log10((b - a) / n)), s = [1, 2, 5, 10].map(k => k * st).find(q => (b - a) / q <= n); const o = []; for (let v = Math.ceil(a / s) * s; v <= b + 1e-9 * s; v += s) o.push(+v.toPrecision(10)); return o; };
  let out = `<svg viewBox="0 0 ${w} ${hgt}" width="${w}" height="${hgt}" style="max-width:100%;font:11px sans-serif">`;
  for (const v of ticks(y0, y1, 5)) out += `<line x1="${m.l}" x2="${w - m.r}" y1="${Y(v)}" y2="${Y(v)}" stroke="#e3e7ee"/><text x="${m.l - 6}" y="${Y(v) + 4}" text-anchor="end" fill="#666">${+v.toPrecision(4)}</text>`;
  for (const v of ticks(x0, x1, 6)) out += `<text x="${X(v)}" y="${hgt - m.b + 16}" text-anchor="middle" fill="#666">${+v.toPrecision(4)}</text>`;
  if (hline != null) out += `<line x1="${m.l}" x2="${w - m.r}" y1="${Y(hline)}" y2="${Y(hline)}" stroke="#dc3b3b" stroke-dasharray="5 4"/>`;
  for (const s of series) {
    const pts = s.xs.map((x, i) => (isFinite(s.ys[i]) ? `${X(x)},${Y(s.ys[i])}` : null)).filter(Boolean);
    out += `<polyline fill="none" stroke="${s.color}" stroke-width="2" points="${pts.join(' ')}"/>` + pts.map(p => `<circle cx="${p.split(',')[0]}" cy="${p.split(',')[1]}" r="3" fill="${s.color}"/>`).join('');
  }
  out += `<text x="${(m.l + w - m.r) / 2}" y="${hgt - 6}" text-anchor="middle" fill="#333">${esc(xlabel)}</text>`;
  out += `<text transform="translate(12 ${(m.t + hgt - m.b) / 2}) rotate(-90)" text-anchor="middle" fill="#333">${esc(ylabel)}</text></svg>`;
  out += `<div class="legend">${series.map(s => `<span><i style="background:${s.color}"></i>${esc(s.name)}</span>`).join('')}</div>`;
  return out;
}

function modeText(m) {
  const il = m.ill;
  const ill = il.type === 'oblique' ? `경사 단일 방향 (입사각 ${(Math.asin(Math.min(1, il.na)) * 180 / Math.PI).toFixed(1)}°, 방위 ${il.azimuth || 0}°)`
    : il.type === 'disk' ? `원형 (NA ${il.naOut})` : il.type === 'ring' ? `링 (NA ${il.naIn}–${il.naOut})` : `사용자 도형 ${il.shapes?.length || 0}개`;
  const poles = il.poles ? ` · 폴 ${il.poles} (방위 ${il.azimuth || 0}°, 폭 ${il.spread}°)` : '';
  const col = `NA ${m.col.na}${m.col.naIn ? `, 중앙 차폐 ${m.col.naIn}` : ''}${m.col.shapes?.length ? `, 추가 도형 ${m.col.shapes.length}개` : ''}`;
  return { ill: ill + poles, col, pol: m.pol, an: m.analyzer || 'none' };
}

// Commentary: the best condition, what limits each detection, BF vs DF, focus and size findings.
function commentary(app, S, H, size) {
  const I = app.P.insp, out = [];
  const rows = S.conds.map(c => ({ c, R: H.condResult(S, c.id, size) })).filter(x => x.R);
  if (!rows.length) return out;
  const th = rows[0].R.m.snr.threshold;
  rows.sort((a, b) => b.R.m.snr.snr - a.R.m.snr.snr);
  const best = rows[0], det = rows.filter(x => x.R.m.snr.detected);
  out.push(det.length
    ? `검출 기준(SNR ≥ ${th})을 넘는 조건은 ${det.length}/${rows.length}개입니다. 가장 좋은 조건은 <b>${esc(H.condLabel(I, best.c))}</b> (SNR ${best.R.m.snr.snr.toFixed(1)})입니다.`
    : `모든 조건에서 SNR이 검출 기준(${th})보다 낮아 이 결함은 <b>검출되지 않습니다</b>. 가장 좋은 조건은 ${esc(H.condLabel(I, best.c))} (SNR ${best.R.m.snr.snr.toFixed(2)})입니다.`);
  const s = best.R.m.snr, main = Object.entries(s.share).sort((a, b) => b[1] - a[1])[0][0];
  if (main === 'wafer') out.push(`이 조건의 노이즈는 대부분 ${NOISE.wafer}(${(100 * s.share.wafer).toFixed(0)}%)입니다. 다이마다 배경이 달라지는 공정 편차가 한계라, 광량을 늘려도 SNR은 거의 오르지 않습니다. 신호 자체(대비)를 키우는 조건(파장·조리개·편광)을 고르는 것이 효과적입니다.`);
  else if (main === 'shot' && s.limit === 'saturation') out.push(`이 조건은 배경이 밝아 센서 포화가 노출을 정하고, ${NOISE.shot}(${(100 * s.share.shot).toFixed(0)}%)가 지배합니다. 같은 센서로는 광량을 늘릴 수 없으므로, 대비를 키우거나 full well이 큰 센서·여러 프레임 평균이 SNR을 올립니다.`);
  else if (main === 'shot') out.push(`이 조건은 광원 한도가 노출을 정하고 ${NOISE.shot}(${(100 * s.share.shot).toFixed(0)}%)가 지배합니다. 광량(광원·노출 시간)을 4배로 늘리면 SNR이 약 2배가 됩니다.`);
  else out.push(`이 조건은 ${NOISE.read}가 지배합니다 (신호가 매우 어두움). 광량을 늘리거나 픽셀을 크게 묶으면 좋아집니다.`);
  const bf = rows.filter(x => x.R.m.num.Iref_mean > 1e-9), df = rows.filter(x => !(x.R.m.num.Iref_mean > 1e-9));
  if (bf.length && df.length) {
    const b = bf[0], d = df[0];
    out.push(`Bright Field(배경 있음) 최고 SNR ${b.R.m.snr.snr.toFixed(1)} (${esc(H.condLabel(I, b.c))}, 대비 ${pct(b.R.m.num.contrast)}) · Dark Field(배경 0) 최고 SNR ${d.R.m.snr.snr.toFixed(1)} (${esc(H.condLabel(I, d.c))}). ${b.R.m.snr.snr >= d.R.m.snr.snr ? '이 결함은 Bright Field가 유리합니다' : '이 결함은 Dark Field가 유리합니다'}.`);
  }
  const lams = [...new Set(S.conds.map(c => +c.lam))];
  if (lams.length > 1) {
    const byLam = lams.map(l => [l, Math.max(...rows.filter(x => +x.c.lam === l).map(x => x.R.m.snr.snr))]).sort((a, b) => b[1] - a[1]);
    out.push(`파장별 최고 SNR: ${byLam.map(([l, v]) => `${l} nm ${v.toFixed(1)}`).join(', ')}.`);
  }
  const fs = rows.filter(x => x.R.m.focusSweep);
  if (fs.length) out.push('초점 스윕: ' + fs.map(x => { const F = x.R.m.focusSweep; let k = 0; F.snr.forEach((v, i) => { if (v > F.snr[k]) k = i; }); return `${esc(H.condLabel(I, x.c))} → ${F.z[k].toFixed(0)} nm에서 최대 (SNR ${F.snr[k].toFixed(1)})`; }).join('; ') + '.');
  if (S.sizes.length > 1) out.push('결함 크기: ' + S.conds.map(c => { const L = H.detectionLimit(S, c.id); return `${esc(H.condLabel(I, c))} ${!L ? '–' : L.none ? '스윕 범위에서 미검출' : L.below ? `${L.v} 이하부터 검출` : `${S.sweep.param} ≈ ${+L.v.toPrecision(3)}부터 검출`}`; }).join('; ') + '.');
  return out;
}

export async function buildReport(app, S, H) {
  const P = app.P, I = P.insp, cell = app.cell, map = app.matMap(), C = activeCase(P);
  const size = S.sizes.includes(app.ui.isize) ? app.ui.isize : S.sizes[S.sizes.length - 1];
  const r0 = (S.runs.find(x => x.size === size) || S.runs[0]).r, info = r0.info;
  const now = new Date();
  // the defect steps
  const defRows = C.items.filter(d => d.on !== false).map(d => {
    const after = P.steps.find(s => s.id === d.afterStep);
    const params = (DEFECT_FIELDS[d.kind] || []).filter(([k]) => d[k] !== undefined && d[k] !== '' && !(Array.isArray(d[k]) && !d[k].length))
      .map(([k, label]) => `${esc(label.replace(/\s*\(.*\)/, ''))} ${esc(Array.isArray(d[k]) ? d[k].map(m => P.materials.find(x => x.id === m)?.name || m).join('/') : P.materials.find(x => x.id === d[k])?.name || d[k])}`).join(', ');
    return `<tr><td>${esc(DEFECT_KINDS[d.kind]?.label || d.kind)}</td><td>${esc(after?.name || '?')} 직후</td><td>${params}</td></tr>`;
  }).join('');
  const usedMats = cell ? new Set(Object.values(cell.L.rasters).flatMap(r => Object.keys(r.cov))) : new Set(P.materials.map(m => m.id));
  for (const m of info.mats || []) usedMats.add(m);
  const matRows = P.materials.filter(m => usedMats.has(m.id)).map(m => {
    const o = map[m.id], c = isCustom(o) ? customOf(o) : null;
    return `<tr><td><i class="sw" style="background:${m.color}"></i>${esc(m.name)}</td><td>${esc(optName(o))}</td><td>${c ? `측정값 ${esc(c.src)} (${c.lam[0].toFixed(0)}–${c.lam[c.lam.length - 1].toFixed(0)} nm, ${c.lam.length}점)` : 'refractiveindex.info'}</td></tr>`;
  }).join('');
  const modesUsed = [...new Set(S.conds.map(c => c.mode))].map(id => H.modeOf(I, id)).filter(Boolean);
  const modeCards = modesUsed.map(m => { const t = modeText(m); return `<div class="mode">${pupilSvg(m, 150, { n: +I.illPts || 7 }).outerHTML}<div><b>${esc(m.name)}</b> (${modeKind(m)})<br>조명: ${esc(t.ill)}<br>검출: ${esc(t.col)}<br>조명 편광 ${esc(t.pol)} · 검출 편광 ${esc(t.an)}</div></div>`; }).join('');
  // results per size
  const resultTables = S.sizes.map(v => {
    const rows = S.conds.map(c => {
      const R = H.condResult(S, c.id, v); if (!R) return `<tr><td>${esc(H.condLabel(I, c))}</td><td colspan="6">–</td></tr>`;
      const s = R.m.snr, main = Object.entries(s.share).sort((a, b) => b[1] - a[1])[0];
      return `<tr><td>${c.lam}</td><td>${esc(c.modeName || H.modeOf(I, c.mode)?.name)}</td><td>${c.focus}</td><td>${esc(H.signalText(R.m.num))}</td>`
        + `<td class="num ${s.detected ? 'ok' : s.snr >= s.threshold / 2 ? 'mid' : 'bad'}"><b>${s.snr.toFixed(2)}</b></td><td>${s.detected ? '검출' : '미검출'}</td>`
        + `<td>${s.limit === 'saturation' ? '센서 포화' : '광원 한도'}</td><td>${esc(NOISE[main[0]])} ${(100 * main[1]).toFixed(0)}%</td><td>${sci(R.m.num.sigma_na)}</td></tr>`;
    }).join('');
    return `${S.sizes.length > 1 ? `<h3>${esc(H.sizeLabel(S, v))}</h3>` : ''}<table><tr><th>파장 (nm)</th><th>모드</th><th>초점 (nm)</th><th>신호 (대비/세기)</th><th>SNR</th><th>판정</th><th>노출 한계</th><th>주 노이즈</th><th>산란 단면적 (nm²)</th></tr>${rows}</table>`;
  }).join('');
  // sweeps
  let sweeps = '';
  const fsSeries = S.conds.map((c, i) => { const F = H.condResult(S, c.id, size)?.m.focusSweep; return F ? { name: H.condLabel(I, c), color: SERIES[i % SERIES.length], xs: F.z, ys: F.snr } : null; }).filter(Boolean);
  if (fsSeries.length) sweeps += `<h3>초점 스윕${size != null ? ` (${esc(H.sizeLabel(S, size))})` : ''}</h3>${svgChart(fsSeries, { xlabel: '초점 (nm, 표면 아래 +)', ylabel: 'SNR', hline: I.det.threshold })}`;
  if (S.sizes.length > 1) {
    const ser = S.conds.map((c, i) => { const pts = S.sizes.map(v => [v, H.condResult(S, c.id, v)?.m.snr?.snr]).filter(p => p[1] != null); return pts.length ? { name: H.condLabel(I, c), color: SERIES[i % SERIES.length], xs: pts.map(p => p[0]), ys: pts.map(p => p[1]) } : null; }).filter(Boolean);
    sweeps += `<h3>결함 크기 스윕 (${esc(DEFECT_KINDS[S.sweep.kind]?.label || '')} · ${esc(S.sweep.param)})</h3>${svgChart(ser, { xlabel: `${S.sweep.param} (결함 단계 값)`, ylabel: 'SNR', hline: I.det.threshold })}`;
  }
  // images of the best condition
  const ranked = S.conds.map(c => ({ c, R: H.condResult(S, c.id, size) })).filter(x => x.R).sort((a, b) => b.R.m.snr.snr - a.R.m.snr.snr);
  let images = '';
  if (ranked.length) {
    const { c, R } = ranked[0], M = R.m, n = M.npx, s = M.snr;
    const Iref = f32(M.Iref), Idef = f32(M.Idef), dI = f32(M.dI), Nd = f32(s.noisy);
    const rg = [0, Math.max(rangeOf([Iref, Idef])[1], 1e-12)];          // absolute: brightness = real intensity (BF background bright, DF black)
    images = `<h3>가장 좋은 조건의 영상: ${esc(H.condLabel(I, c))}${size != null ? ` · ${esc(H.sizeLabel(S, size))}` : ''}</h3><div class="imgs">`
      + [['결함 없음 (참조)', imgURL(Iref, n, 'gray', rg)], ['결함 있음', imgURL(Idef, n, 'gray', rg)], ['차이 ΔI', imgURL(dI, n, 'div', rangeOf([dI], true))],
        [`센서 차분 (노이즈 포함, 픽셀 ${s.pixel.toFixed(0)} nm)`, imgURL(Nd, s.n, 'div', rangeOf([Nd], true))]].map(([t, u]) => `<figure><img src="${u}" alt="${esc(t)}"><figcaption>${esc(t)}</figcaption></figure>`).join('')
      + `</div><p class="small">영상 범위 ±${M.win.toFixed(0)} nm (결함 중심 기준). 세기는 입사 세기 대비. SNR ${s.snr.toFixed(2)}, 최대 신호 ${sci(s.peak)} e⁻, 노이즈 ${sci(s.sigma)} e⁻, 광자/픽셀 ${sci(s.N0)}.</p>`;
  }
  const notes = [...new Set([...(info.notes || [])])].map(t => `<li>${esc(t)}</li>`).join('');
  const comment = commentary(app, S, H, size).map(t => `<li>${t}</li>`).join('');
  const D = I.det;
  const css = `:root{--line:#e3e7ee;--line-2:#c9d0da;--muted:#8a93a3;--surface:#fff}body{font:14px/1.55 "Segoe UI","Malgun Gothic",sans-serif;color:#111827;max-width:1000px;margin:24px auto;padding:0 18px}
h1{font-size:22px;margin:0 0 4px}h2{font-size:17px;border-bottom:2px solid #2563eb;padding-bottom:3px;margin:26px 0 10px}h3{font-size:14px;margin:16px 0 6px}
table{border-collapse:collapse;width:100%;font-size:12.5px;margin:4px 0 8px}th,td{border:1px solid #d5dbe3;padding:4px 6px;text-align:left;vertical-align:top}th{background:#f2f5f9}
td.num{text-align:right}.ok{background:#e6f6ec}.mid{background:#fdf3dc}.bad{background:#fde8e8}.small{font-size:12px;color:#4b5565}
.sw{display:inline-block;width:10px;height:10px;border-radius:2px;margin-right:5px}.mode{display:flex;gap:12px;align-items:center;border:1px solid #e3e7ee;border-radius:8px;padding:8px;margin:6px 0;font-size:12.5px}
.imgs{display:flex;gap:10px;flex-wrap:wrap}figure{margin:0;text-align:center;font-size:12px}figure img{width:220px;height:220px;image-rendering:pixelated;border:1px solid #ccc}
.legend{display:flex;gap:12px;flex-wrap:wrap;font-size:12px;margin:2px 0 8px}.legend i{display:inline-block;width:12px;height:3px;margin-right:4px;vertical-align:middle}
.box{background:#f5f7fa;border-left:4px solid #2563eb;padding:8px 12px;border-radius:4px}ul{margin:4px 0 4px 20px;padding:0}
@media print{body{margin:0;max-width:none}h2{break-after:avoid}table,figure,.mode,svg{break-inside:avoid}}`;
  return `<!doctype html><html lang="ko"><head><meta charset="utf-8"><title>${esc(P.name)} 결함 검사 리포트</title><style>${css}</style></head><body>
<h1>결함 검사 리포트 — ${esc(P.name)}</h1>
<div class="small">${now.toLocaleString('ko-KR')} · optic_RCWA_inspect · 결함 케이스 "${esc(S.caseName || C.name)}"${S.loaded ? ` · 불러온 결과 ${esc(S.loaded)}` : ''}</div>
<h2>1. 요약과 해설</h2><div class="box"><ul>${comment}</ul></div>
<h2>2. 구조와 결함</h2>
<p>영역 ${esc(P.W)} × ${esc(P.D)} nm, 공정 ${P.steps.filter(s => s.on !== false).length}단계: ${P.steps.filter(s => s.on !== false).map(s => esc(s.name || TYPE_INFO[s.type]?.label)).join(' → ')}</p>
${cell ? `<p>단위셀: a1 = (${cell.a1.map(v => v.toFixed(1)).join(', ')}) nm, a2 = (${cell.a2.map(v => v.toFixed(1)).join(', ')}) nm${cell.oneD ? ' (1D)' : ''} · 층 ${cell.L.layers.length}개 (서로 다른 단면 ${Object.keys(cell.L.rasters).length}개) · 두께 ${(cell.L.top - cell.L.subTop).toFixed(0)} nm. 계산은 결함 없는 구조가 끝없이 반복되는 어레이라고 보고, 결함은 그 위의 국소 변화로 다룹니다.</p>` : ''}
<h3>결함 단계</h3><table><tr><th>종류</th><th>위치 (공정)</th><th>값</th></tr>${defRows}</table>
<p class="small">결함 = 결함 구조 − 참조 구조 (결함 뒤 공정이 만든 변화 포함). 결함 깊이 ${info.z_range[0].toFixed(0)}–${info.z_range[1].toFixed(0)} nm, 등가 반지름 ${info.req ? info.req.toFixed(1) + ' nm' : '–'}, 최대 |Δε| ${sci(info.strength?.de_max)}, 결함 안의 장: ${esc(H.fieldName(info.field))}.</p>
<h3>광학 재료</h3><table><tr><th>구조 재료</th><th>n, k 데이터</th><th>출처</th></tr>${matRows}</table>
<h2>3. 검사 조건</h2>${modeCards}
<p>검출기·노이즈: 센서 픽셀 ${D.pixel} nm, 광원 한도 ${sci(D.source)} 광자/픽셀, full well ${sci(D.fullWell)} e⁻, 읽기 노이즈 ${D.read} e⁻, 웨이퍼 노이즈 ${D.wafer}, 헤이즈 ${sci(D.haze)}, 검출 기준 SNR ${D.threshold}.</p>
<p>계산: 푸리에 차수 ${r0.solves?.nharm ?? '–'}, 모드당 조명 방향 ${I.illPts}, 검출 pupil 샘플 ${I.pupil}, 결함 자르기 ${I.slice} nm.</p>
<h2>4. 결과</h2>${resultTables}
<p class="small">SNR = 차분 영상(결함 − 참조)의 최대 신호 ÷ 그 픽셀의 노이즈 (광자 샷 + 읽기 + 웨이퍼). 신호는 배경이 있으면 대비 |ΔI|/배경, 없으면(Dark Field) 결함 세기 (입사 대비). 색: 초록 = 검출, 노랑 = 기준의 절반 이상, 빨강 = 그 아래.</p>
${sweeps}${images}
<h2>5. 계산 방법과 가정</h2><ul>
<li>완전한 어레이를 2D RCWA(푸리에 모드법, 법선 벡터 인수분해)로 풀고, 결함의 산란광은 상반 정리를 쓴 왜곡파 보른 근사(DWBA)로 구했습니다: 조명 방향마다 결함 자리의 장, 검출 방향마다 그 방향에서 들어오는 평면파의 장을 RCWA로 구해 겹침 적분.</li>
<li>결함 안의 장: ${esc(H.fieldName(info.field))}. 1차 근사이므로 결함끼리·결함과 이웃 홀 사이의 다중 산란 일부가 빠집니다. 주기 결함 RCWA는 "모든 셀에 같은 결함"인 구조의 정확한 장을 씁니다.</li>
<li>영상은 사인 조건을 만족하는 무수차 대물렌즈의 상(방향별 √cosθ, 웨이퍼 좌표 = 배율 1), 부분 가간섭 조명은 조리개를 나눈 평면파들의 세기 합. 초점은 공기 기준 거리.</li>
<li>노이즈 모델은 optics-inspect-sim과 같습니다 (Barnes et al., Opt. Express 21, 26219 (2013); Rose 기준 SNR 5). 자동 노출: 가장 밝은 픽셀이 full well의 80%가 될 때까지, 광원 한도까지.</li>
${notes}</ul>
</body></html>`;
}
