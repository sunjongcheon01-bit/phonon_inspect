// Pre-calculation check ("계산 전 점검"): the things that make a result quietly wrong, gathered in one place on the
// stage-3 and stage-4 panels, each with a traffic light and, where there is an obvious fix, a button that applies it.
//   structure / cell   the area does not wrap (seam at the periodic boundary), no repeat found
//   materials          a material without acoustic properties
//   thin films         thinner than 3 depth voxels (they vanish or alias); fewer than 12 (also across a pattern): the echoes' size and shape are off, asks
//                      for the check with half the voxel (cellCheck.js) and then shows what it found
//   defect             thinner than 4 voxels: its signal is off (an empty ball 4 across: 4 %, 2 across: 57 %; tests/test_void.py)
//   optics             RCWA orders below the diffracted orders / the recommendation, cell much wider than the light
//   time               the echo of the deepest interface arrives after the calculation time
//   time step          the viscous limit shortens the time step with large attenuation / fine dz (stable, slower)
//   resolution         the probe's Brillouin frequency 2 n v / lambda needs dz <= lambda / (20 n) (10 cells per wave)
//   detection          most of the detection in materials whose photo-elastic coefficient is only estimated
//   size               a 3D run that is very large, no compiled kernels
// Extra items (stage 4: supercell vs spot) are passed in by the caller.
import { h } from '/optic/web/core/util.js';
import { missingMats, matProps } from './stageCell.js';
import { thinFilms, narrow } from './voxel.js';
import { defectSize } from './mix.js';
import { calcOf, defectDef, setCalc, resultKey, timeStep } from './settings.js';
import { rcwaAdvice, estimates } from './stageCalc.js';
import { FEW, cellsSaid, runCells } from './cellCheck.js';

const LV = { ok: ['✓', 'var(--ok-ink,#11734b)'], warn: ['!', 'var(--warn-ink,#8a5a00)'], bad: ['✕', 'var(--bad-ink,#a82424)'], info: ['·', 'var(--muted,#888)'] };
const nameOf = (app, id) => app.P.materials.find(m => m.id === id)?.name || id;
const SMALL = 4;                                                 // voxels across the defect
const WAVE = '복셀이 크면 파장이 짧은 음파가 실제보다 조금 느리게 계산됩니다. 그래서 늦게 도착하는 신호와 높은 주파수일수록 오차가 큽니다. 버튼을 누르면 이 방향의 오차가 약 10%가 되는 크기로 바뀝니다. 가로(dx)와 깊이(dz)의 오차는 따로 생기므로 둘 다 줄여야 합니다';
const half = x => Math.max(0.5, Math.floor(x * 2) / 2);

// depth (nm) of the deepest interface (a uniform substrate below it gives no echo), sampled on a few columns
function deepest(g) {
  const step = Math.max(1, Math.floor(Math.min(g.nx, g.ny) / 8));
  let kmax = -1;
  for (let j = 0; j < g.ny; j += step) for (let i = 0; i < g.nx; i += step)
    for (let k = g.nz - 2; k > kmax; k--) if (g.ids[(k * g.ny + j) * g.nx + i] !== g.ids[((k + 1) * g.ny + j) * g.nx + i]) { kmax = k; break; }
  return (kmax + 1) * g.hz;
}
// how much the viscous limit shortens the 3D time step (fdtd: dt <= sqrt(tau^2 + dtc^2) - tau): 1 = not at all
export function dtCost(app, g, dz = g.hz) {
  const ms = g.mats.map(id => matProps(app, id)).filter(Boolean), at = calcOf(app.P).atten;
  const inv = (1 / dz ** 2 + 1 / g.hx ** 2 + 1 / g.hy ** 2) * 1e18;
  return ms.length ? timeStep(ms, inv, 0) / timeStep(ms, inv, at) : 1;
}
const nAt = (m, wl) => { const n = m.n || {}, a = n['400'], b = n['800']; if (!a || !b) return 1.5; const f = Math.min(1, Math.max(0, (wl - 400) / 400)); return a[0] + f * (b[0] - a[0]); };

// mean slowness (s/m) of the solid voxels above the deepest interface (D nm), cached on the grid: its echo returns at ~2 D x slowness
function slowness(app, g, D) {
  const key = `_slow_${JSON.stringify(app.P.phonon.matKey)}_${JSON.stringify(app.P.phonon.matEdit)}`;
  if (g[key] != null) return g[key];
  const cnt = new Float64Array(g.mats.length + 1), n = Math.round(D / g.hz) * g.nx * g.ny, step = Math.max(1, Math.floor(n / 2e6));
  for (let i = 0; i < n; i += step) cnt[g.ids[i]]++;
  let s = 0, w = 0;
  g.mats.forEach((id, i) => { const v = matProps(app, id)?.vL; if (v > 0) { s += cnt[i + 1] / v; w += cnt[i + 1]; } });
  return (g[key] = w ? s / w : 1 / 6000);
}

export function checks(app, extra = []) {
  const out = [];
  if (!app.server) return [{ lv: 'bad', area: '서버', text: '계산 서버에 연결되지 않았습니다' }];
  const c = app.cell, g = c?.ref;
  if (!g) return [{ lv: 'info', area: '셀', text: '복셀을 만든 뒤 점검합니다' }];
  const C = calcOf(app.P), cellC = app.P.phonon.cell;
  // structure / cell
  const Lx = g.nx * g.hx, Ly = g.ny * g.hy;
  if (c.note) out.push({ lv: 'warn', area: '셀', text: c.note });
  else out.push({ lv: 'ok', area: '셀', text: `${c.region?.mode === 'unit' ? '반복 단위' : '영역 전체'} ${Lx.toFixed(0)} × ${Ly.toFixed(0)} nm${c.perCell > 1 ? ` (반복 단위 ${c.perCell}개)` : ''}${c.nonPeriodic ? ' (반복 구조를 찾지 못해 영역 전체를 셀로 씀)' : ''}` });
  if (c.perCell > 1 && c.def) out.push({ lv: 'info', area: '셀', text: `셀 하나에 반복 단위가 ${c.perCell}개 들어 있습니다. 불량은 그중 하나에만 있으므로, 3단계에서는 ${c.perCell}개 중 1개가 불량인 배열을 계산합니다` });
  // materials
  const miss = missingMats(app);
  out.push(miss.length ? { lv: 'bad', area: '재료', text: `음향 물성이 없는 재료: ${miss.map(id => nameOf(app, id)).join(', ')}. 셀 · 복셀 단계의 오른쪽 표에서 비슷한 재료를 고르세요` }
    : { lv: 'ok', area: '재료', text: `재료 ${g.mats.length}개 모두 음향 물성 있음` });
  // thin films
  const thin = g._thin ??= thinFilms(g);
  const dzFix = dz => (dz && dz < g.hz - 1e-6 ? [`dz ${dz} nm로 (3D 약 ${Math.max(2, Math.round((g.hz / dz) ** 2 * dtCost(app, g, dz) / dtCost(app, g)))}배 느림)`, () => { cellC.dz = dz; app.changed('cell'); }] : null);
  if (thin.size) {
    const tmin = Math.min(...thin.values()), dz = half(tmin / 3 * 2);
    const fx = dzFix(dz);
    out.push({ lv: 'warn', area: '얇은 막', text: `깊이 복셀 3개보다 얇은 막: ${[...thin].map(([m, t]) => `${nameOf(app, m)} ${t.toFixed(1)} nm`).join(', ')} (dz ${g.hz} nm)`, fix: fx });
  } else out.push({ lv: 'ok', area: '얇은 막', text: `모든 막에 깊이 복셀이 3개 이상 들어감 (dz ${g.hz} nm)` });
  const said = cellsSaid(app), few = g._few ??= thinFilms(g, FEW);
  if (said) out.push(said.far ? { lv: 'warn', area: '깊이 복셀', text: said.text, tip: WAVE, fix: dzFix(said.want) } : { lv: 'ok', area: '깊이 복셀', text: said.text });
  else if (few.size) {
    const [m, t] = [...few].sort((a, b) => a[1] - b[1])[0];
    out.push({ lv: 'warn', area: '깊이 복셀', text: `가장 얇은 막(${nameOf(app, m)} ${t.toFixed(0)} nm)에 들어가는 깊이 복셀이 ${Math.round(t / g.hz)}개뿐입니다. 메아리의 크기와 모양이 수십 % 틀릴 수 있습니다`, fix: ['작은 dz로 확인 (1D)', () => runCells(app)] });
  }
  // the width of the cells
  const wide = cellsSaid(app, true), nw = narrow(g), dxFix = dx => (dx && dx < Math.max(g.hx, g.hy) - 1e-6 ? [`dx ${dx} nm로 (3D 약 ${Math.max(2, Math.round((g.hx / dx) ** 3))}배 느림)`, () => { cellC.dx = dx; app.changed('cell'); }] : null);
  if (wide) out.push(wide.far ? { lv: 'warn', area: '가로 복셀', text: wide.text, tip: WAVE, fix: dxFix(wide.want) } : { lv: 'ok', area: '가로 복셀', text: wide.text });
  else if (nw < FEW) out.push({ lv: 'warn', area: '가로 복셀', text: `가장 좁은 패턴에 들어가는 가로 복셀이 ${nw}개(${(nw * g.hx).toFixed(0)} nm)뿐입니다. 3D 메아리의 모양이 수십 % 틀릴 수 있습니다`, fix: ['작은 dx로 확인 (3D)', () => runCells(app, true)] });
  // small lateral cells do not help while the depth voxel stays larger: against 1.25 / 1.25 nm the defect's part of a 40 nm contact is 57 % off with dx / dz
  // 1.25 / 5 nm, 37 % with 2.5 / 2.5, 21 % with 1.25 / 2.5 (2027-01-02)
  const side = Math.max(0.5, Math.ceil(Math.max(g.hx, g.hy) * 2 - 1e-6) / 2);
  if (nw < Infinity && g.hz > 1.5 * side) out.push({ lv: 'warn', area: '깊이 복셀', text: `깊이 복셀(dz ${+g.hz.toFixed(2)} nm)이 가로 복셀(dx ${+g.hx.toFixed(2)} nm)보다 훨씬 큽니다. dz 때문에 생기는 오차가 남아 있어, dx만 줄여서는 정확해지지 않습니다`, tip: WAVE, fix: dzFix(side) });
  // the defect
  if (c.def) {
    const s = c._defect ??= { of: defectSize(g, c.def) }, d = s.of;
    if (!d) out.push({ lv: 'bad', area: '불량 크기', text: '정상 구조와 불량 구조의 복셀이 똑같습니다. 불량이 셀 밖에 있거나 복셀보다 훨씬 작습니다' });
    else if (d.cells < SMALL - 0.05) {
      const z = d.axis === 'z', want = half(d.nm / SMALL);
      out.push({ lv: 'warn', area: '불량 크기', text: `불량의 두께(약 ${d.nm.toFixed(1)} nm)에 들어가는 ${z ? '깊이' : '가로'} 복셀이 ${d.cells.toFixed(1)}개뿐입니다. 불량 신호의 크기가 수십 % 틀릴 수 있습니다`
        + (d.empty && d.cells < 2 ? '. 복셀 2개보다 얇은 빈틈은 완전히 비어 있거나 완전히 채워진 것으로 계산됩니다' : '') + (d.seen ? '' : '. 넓고 평평한 불량이 아니면 빛 계산에는 반영되지 않습니다'),
        tip: `불량 두께가 복셀 ${SMALL}개 이상이면 둥근 보이드에서 되돌아오는 신호의 크기가 이론과 4% 이내로 맞습니다(파형 차이는 13%). 2개이면 신호가 이론보다 57% 크게 나옵니다`,
        fix: z ? dzFix(want) : dxFix(want) });
    } else out.push({ lv: 'ok', area: '불량 크기', text: `불량 두께에 들어가는 복셀이 ${d.cells.toFixed(1)}개 (${d.nm.toFixed(0)} nm)` });
  }
  // the viscous limit on the time step (stable, but slower)
  const dc = dtCost(app, g);
  if (dc > 1.3) out.push({ lv: 'warn', area: '시간 간격', text: `감쇠(배율 ${C.atten})가 커서 계산의 시간 간격이 ${dc.toFixed(1)}배로 짧아집니다. 결과는 맞지만 계산이 그만큼 느려집니다. 감쇠의 영향을 비교하는 경우가 아니면 1 정도를 권합니다` });
  else if (dc > 1.02) out.push({ lv: 'ok', area: '시간 간격', text: `감쇠 때문에 계산의 시간 간격이 ${Math.round(100 * (1 - 1 / dc))}% 짧아짐 (문제 없음)` });
  // optics
  const adv = rcwaAdvice(app);
  if (adv?.local) out.push(adv.wide ? { lv: 'ok', area: '광학', text: `국소 박막 근사 (셀이 파장의 ${(Math.min(adv.Lx, adv.Ly) / adv.lam).toFixed(0)}배)` }
    : { lv: 'warn', area: '광학', text: '셀이 파장에 비해 좁아, 국소 박막 근사로는 회절이 반영되지 않습니다', fix: ['RCWA로', () => setCalc(app, 'optMode', 'rcwa')] });
  else if (adv) {
    const low = C.nharm < adv.prop || C.nharm < adv.rec * 0.6;
    const conv = app.res3conv?.rows?.length;
    out.push(low ? { lv: C.nharm < adv.prop ? 'bad' : 'warn', area: '광학', text: `RCWA 차수 ${C.nharm}: ${C.nharm < adv.prop ? `실제로 생기는 회절 차수(${adv.prop}개)보다 적음` : `추천(약 ${adv.rec})보다 적음`}`, fix: [`${adv.rec} 쓰기`, () => setCalc(app, 'nharm', adv.rec)] }
      : adv.wide ? { lv: 'warn', area: '광학', text: `셀이 파장의 ${(Math.min(adv.Lx, adv.Ly) / adv.lam).toFixed(0)}배로 넓어 RCWA 계산이 느리고, 회절된 빛은 신호에 포함되지 않습니다`, fix: ['국소 박막 근사로', () => setCalc(app, 'optMode', 'local')] }
        : { lv: 'ok', area: '광학', text: `RCWA 차수 ${C.nharm} (추천 약 ${adv.rec})${conv ? ' · 수렴 확인함' : ''}` });
  }
  // time: the echo of the deepest interface
  // x 1.15: in thin repeated films a short pulse travels up to ~15 % slower than the long-wave average (OP: 677 vs 606 ps)
  const D = g._deep ??= deepest(g), tEcho = 2 * D * 1e-9 * slowness(app, g, D) * 1e12 * 1.15;
  if (D > 0 && C.tEnd < tEcho) {
    const t = Math.ceil(tEcho * 1.05 / 50) * 50;
    out.push({ lv: 'warn', area: '시간', text: `맨 아래 경계(깊이 ${D.toFixed(0)} nm)의 메아리가 약 ${tEcho.toFixed(0)} ps에 도착하는데, 계산 시간은 ${C.tEnd} ps까지입니다`, fix: [`${t} ps로`, () => setCalc(app, 'tEnd', t)] });
  } else out.push({ lv: 'ok', area: '시간', text: D > 0 ? `계산 시간 ${C.tEnd} ps 안에 맨 아래 경계의 메아리(약 ${tEcho.toFixed(0)} ps)가 도착함` : '경계 없음 (기판만)' });
  // detection coefficients (from the last optics of this structure)
  const r0 = app.res3s?.ref, sens = r0 && r0.key === resultKey(app, 'ref') ? r0.optics?.sens : null;   // only for these settings
  if (sens?.mats?.length) {
    // depth resolution of the probe's Brillouin wave in the detecting materials: dz <= lambda / (20 n)
    const need = Math.min(...sens.mats.filter(r => r.share >= 0.05).map(r => { const m = matProps(app, r.mat); return m ? C.probe / (20 * nAt(m, C.probe)) : Infinity; }));
    if (isFinite(need) && g.hz > need * 1.1) {
      const dz = half(need);
      out.push({ lv: 'warn', area: '깊이 복셀', text: `측정 레이저 ${C.probe} nm에서 생기는 브릴루앙 진동을 계산하기에 dz ${g.hz} nm는 큽니다. 신호 모양이 수십 % 틀릴 수 있습니다. dz ≤ ${need.toFixed(1)} nm를 권합니다`, fix: dzFix(dz) });
    } else if (isFinite(need)) out.push({ lv: 'ok', area: '깊이 복셀', text: `dz ${g.hz} nm, 브릴루앙 진동에 필요한 값  ${need.toFixed(1)} nm` });
    const est = sens.mats.filter(r => r.src === 'est'), share = est.reduce((a, r) => a + r.share, 0), top = sens.mats[0];
    out.push(share > 0.3 ? { lv: 'warn', area: '감지 계수', text: `측정 신호의 ${(100 * share).toFixed(0)}%가 감지 계수가 추정값인 재료(${est.map(r => nameOf(app, r.mat)).join(', ')})에서 나옵니다. 신호 크기는 참고용으로만 쓰세요. 메아리 도착 시간에는 거의 영향이 없습니다.`,
        tip: '감지 계수(광탄성 계수)는 음파가 지나갈 때 굴절률이 얼마나 변하는지 나타내는 값입니다. 이 재료들은 측정 자료를 찾지 못해 추정값을 썼고, 실제 값과 약 3배까지 다를 수 있습니다. 불량과 정상의 차이(%)도 달라질 수 있으므로, 4단계 표의 "계수 범위"를 함께 확인하세요.' }
      : { lv: 'ok', area: '감지 계수', text: `감지 ${nameOf(app, top.mat)} ${(100 * top.share).toFixed(0)}% (${top.src === 'lit' ? '문헌값' : top.src === 'model' ? '광학 상수에서 계산, 약 2배까지 다를 수 있음' : '추정값, 약 3배까지 다를 수 있음'})` });
  }
  // defect
  const d = defectDef(app);
  if (d?.error) out.push({ lv: 'bad', area: '불량', text: d.error });
  // size / engine
  const e = estimates(app);
  if (e && (e.t3 > 1800 || e.mem3 > 6e9)) out.push({ lv: 'warn', area: '3D 크기', text: `3D 계산이 너무 큽니다 (메모리 약 ${(e.mem3 / 1e9).toFixed(1)} GB). 복셀을 키우거나 1D로 계산하세요` });
  if (!app.server.caps?.includes('numba')) out.push({ lv: 'warn', area: '계산 속도', text: '빠른 계산에 필요한 numba가 없어 3D가 약 60배 느립니다' });
  return [...out, ...extra];
}

// The panel: one summary line (counts), the rows below it; opens by itself when something needs attention.
export function checkPanel(app, extra = [], { busy = false } = {}) {
  const items = checks(app, extra), n = k => items.filter(i => i.lv === k).length;
  const worst = n('bad') ? 'bad' : n('warn') ? 'warn' : 'ok';
  const det = h('details', { class: 'panel', style: 'padding:6px 8px;margin:6px 0 10px' });
  if (worst !== 'ok') det.open = true;
  det.append(
    h('summary', { style: 'cursor:pointer;font-weight:600' }, h('span', { style: `color:${LV[worst][1]}` }, worst === 'ok' ? '✓ ' : worst === 'warn' ? '! ' : '✕ '),
      '계산 전 점검', h('span', { class: 'small muted', style: 'font-weight:400' }, `  확인 ${n('ok')} · 주의 ${n('warn')} · 문제 ${n('bad')}`)),
    ...items.map(i => h('div', { class: 'small', style: 'display:flex;gap:6px;align-items:baseline;margin-top:4px' },
      h('b', { style: `color:${LV[i.lv][1]};width:10px;flex:none;text-align:center` }, LV[i.lv][0]),
      h('span', { class: 'muted', style: 'flex:none;width:52px' }, i.area),
      h('span', { style: 'flex:1', title: i.tip || '' }, i.text, i.tip ? ' ⓘ' : '', i.fix ? h('button', { class: 'ghost small', disabled: busy, style: 'margin-left:6px', onclick: i.fix[1] }, i.fix[0]) : null))));
  return det;
}
