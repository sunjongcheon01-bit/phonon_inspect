// "작은 셀로 확인": the 1D run of the structures now open with the depth voxel as it is and half of it, and how much the
// signal, the defect's part of it and its time change. Films few voxels thick give the wrong size and shape of the
// echoes long before they vanish (OP example, 30 nm films: 7.5 % with 5 nm, 9.1 with 2.5, 8.9 with 1.25; 2026-12-29).
// The same for the width of the cells (dx) in 3D: a contact 40 nm wide, dx 5 nm: the defect's part has the right size (5 %) but another
// shape (44 %; 16 % with 2.5 nm; 2026-12-29).
import { h, hashOf } from '/optic/web/core/util.js';
import { matsCfg, precheck, dur, estimates } from './stageCalc.js';
import { voxFile } from './voxel.js';
import { runJob, decodeRun, decodeOptics, checkOrphans } from './jobs.js';
import { calcOf, hasDefect, resultKey, timeStep } from './settings.js';
import { matProps } from './stageCell.js';
import { metrics, judgeOpts } from './compareViews.js';

export const FEW = 12;                                           // voxels in a film below which the check is asked for
const FAR = 0.1;                                                 // a change above this is worth a smaller voxel
export const cellsKey = app => hashOf([resultKey(app, 'ref'), hasDefect(app) ? resultKey(app, 'def') : null]);

const peak = y => y.reduce((m, v) => Math.max(m, Math.abs(v)), 0);
/** Largest difference of two runs' acoustic signals over the largest of the second, on the second's times. */
export function apart(a, b) {
  const da = a.t[1] - a.t[0], end = Math.min(a.t[a.t.length - 1], b.t[b.t.length - 1]);
  let d = 0;
  for (let i = 0; i < b.t.length && b.t[i] <= end; i++) {
    const x = (b.t[i] - a.t[0]) / da, j = Math.max(0, Math.min(a.t.length - 2, Math.floor(x)));
    d = Math.max(d, Math.abs(a.dRac[j] + (x - j) * (a.dRac[j + 1] - a.dRac[j]) - b.dRac[i]));
  }
  return d / (peak(b.dRac) || 1);
}

/** Seconds of the 3D runs at dx and dx / 2, from the estimate of the first (null: none). */
export function wideTime(app) {
  const e = estimates(app), g = app.cell?.ref;
  if (!e || !g) return null;
  const ms = g.mats.map(m => matProps(app, m)).filter(Boolean), at = calcOf(app.P).atten;
  const step = f => timeStep(ms, 1 / (g.hx * f * 1e-9) ** 2 + 1 / (g.hy * f * 1e-9) ** 2 + 1 / (g.hz * 1e-9) ** 2, at);
  return e.t3 + e.tFd * 4 * (ms.length ? step(1) / step(0.5) : 1.6) + (e.t3 - e.tFd);
}

// wide: the width of the cells, in 3D
export async function runCells(app, wide = false) {
  const pair = hasDefect(app);
  if (!await precheck(app, pair)) return;
  await checkOrphans();
  const C = calcOf(app.P), key = cellsKey(app), cell = app.P.phonon.cell, name = wide ? 'dx' : 'dz', d0 = cell[name], how = wide ? '3D' : '1D', job = app.job = { cancelled: false };
  const sec = wide && wideTime(app);
  if (sec > 1800 && !confirm(`가로 셀 ${d0} · ${d0 / 2} nm의 3D 계산이 큽니다: 약 ${dur(sec)}. 계속할까요?`)) return;
  app.busy = 'cells'; app.renderStage();
  app.tray.start(`작은 셀로 확인 (${how})`);
  const t0 = performance.now(), rows = [];
  try {
    for (const [i, d] of [d0, d0 / 2].entries()) {
      const msg = `${name} ${d} nm`;
      app.tray.progress(i / 2, msg);
      const g = i ? await app.buildVariant({}, pair, wide ? undefined : d, wide ? d : undefined) : app.cell;
      const res = await runJob({ kind: pair ? 'pair' : 'run', vox: voxFile(g.ref, 'ref'), ...(pair ? { vox2: voxFile(g.def, 'def') } : {}), mats: matsCfg(app),
        settings: { ...C, dims: wide ? '3d' : '1d', ...(wide ? { framePs: C.tEnd } : {}) }, meta: { stage: 'cells', label: `작은 셀로 확인 ${msg}` } }, { job, onProgress: (f, m) => app.tray.progress((i + f) / 2, `${msg} · ${m || ''}`) });
      if (!res || job.cancelled) break;
      const q = wide ? 'r3' : 'r1', A = decodeRun(pair ? res[q + 'A'] : res[q]), B = pair ? decodeRun(res[q + 'B']) : null, row = { d, A, pk: peak(A.dRac) };
      if (pair) {
        const optA = decodeOptics(res.optA), optB = decodeOptics(res.optB);
        Object.assign(row, metrics(res.optA, res.optB, A, B, judgeOpts(app, { grid: g.ref, optics: optA }, { grid: g.def, optics: optB })));
      }
      rows.push(row);
    }
    if (rows.length === 2) {
      const [a, b] = rows;
      app[wide ? 'res3cellsX' : 'res3cells'] = { key, name, how, off: apart(a.A, b.A), rows: rows.map(({ A, ...r }) => r) };
      app.tray.done(`작은 셀로 확인 완료 · ${dur((performance.now() - t0) / 1000)}`);
    } else app.tray.done('작은 셀로 확인 중지');
  } catch (e) { app.tray.error('작은 셀로 확인 오류: ' + e.message); console.error(e); }
  app.busy = null; app.job = null; app.renderStage(); app.renderFlow();
}

/** The last check when it is of what is open now: { far, text } or null. */
export function cellsSaid(app, wide = false) {
  const V = wide ? app.res3cellsX : app.res3cells;
  if (!V || V.key !== cellsKey(app)) return null;
  const [a, b] = V.rows, def = b.ac > 0, dd = def ? Math.abs(a.ac / b.ac - 1) : 0;
  return { far: V.off > FAR || dd > FAR,
    text: `${V.name} ${a.d} → ${b.d} nm (${V.how}): 정상 신호 파형 차이 ${(100 * V.off).toFixed(0)}%${def ? `, 불량 신호 ${a.ac.toPrecision(3)} → ${b.ac.toPrecision(3)}%, 그 시간 ${a.tMax.toFixed(1)} → ${b.tMax.toFixed(1)} ps` : b.ac === 0 ? ', 불량 신호 없음 (정상과 불량 구조의 복셀이 같음)' : ''}` };
}

export const cellsButton = (app, busy, t1) => h('button', { class: 'ghost small', disabled: busy, style: 'margin-top:4px',
  title: '지금 구조를 깊이 복셀(dz) 그대로와 절반으로 1D 계산해, 신호와 불량 신호가 얼마나 달라지는지 봅니다. 많이 달라지면 dz를 줄이세요',
  onclick: () => runCells(app) }, `작은 셀로 확인 (dz ${app.P.phonon.cell.dz} · ${app.P.phonon.cell.dz / 2} nm${t1 ? `, 약 ${dur(3 * t1)}` : ''})`);

export const wideButton = (app, busy) => {
  const t = wideTime(app), dx = app.P.phonon.cell.dx;
  return h('button', { class: 'ghost small', disabled: busy, style: 'margin-top:4px;margin-left:6px',
    title: '지금 구조를 가로 복셀(dx) 그대로와 절반으로 3D 계산해, 신호와 불량 신호가 얼마나 달라지는지 봅니다. 작은 콘택이나 홀은 가로 복셀이 크면 메아리의 모양이 달라집니다',
    onclick: () => runCells(app, true) }, `가로 셀도 확인 (3D, dx ${dx} · ${dx / 2} nm${t ? `, 약 ${dur(t)}` : ''})`);
};
