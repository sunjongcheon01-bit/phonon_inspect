// "작은 셀로 확인": the 1D run of the structures now open with the depth voxel as it is and half of it, and how much the
// signal, the defect's part of it and its time change. Films few voxels thick give the wrong size and shape of the
// echoes long before they vanish (OP example, 30 nm films: 7.5 % with 5 nm, 9.1 with 2.5, 8.9 with 1.25; 2026-12-29).
import { h, hashOf } from '/optic/web/core/util.js';
import { matsCfg, precheck, dur } from './stageCalc.js';
import { voxFile } from './voxel.js';
import { runJob, decodeRun, decodeOptics, checkOrphans } from './jobs.js';
import { calcOf, hasDefect, resultKey } from './settings.js';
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

export async function runCells(app) {
  const pair = hasDefect(app);
  if (!await precheck(app, pair)) return;
  await checkOrphans();
  const C = calcOf(app.P), key = cellsKey(app), dz0 = app.P.phonon.cell.dz, job = app.job = { cancelled: false };
  app.busy = 'cells'; app.renderStage();
  app.tray.start('작은 셀로 확인 (1D)');
  const t0 = performance.now(), rows = [];
  try {
    for (const [i, dz] of [dz0, dz0 / 2].entries()) {
      const msg = `dz ${dz} nm`;
      app.tray.progress(i / 2, msg);
      const g = i ? await app.buildVariant({}, pair, dz) : app.cell;
      const res = await runJob({ kind: pair ? 'pair' : 'run', vox: voxFile(g.ref, 'ref'), ...(pair ? { vox2: voxFile(g.def, 'def') } : {}), mats: matsCfg(app),
        settings: { ...C, dims: '1d' }, meta: { stage: 'cells', label: `작은 셀로 확인 ${msg}` } }, { job, onProgress: (f, m) => app.tray.progress((i + f) / 2, `${msg} · ${m || ''}`) });
      if (!res || job.cancelled) break;
      const A = decodeRun(pair ? res.r1A : res.r1), B = pair ? decodeRun(res.r1B) : null, row = { dz, A, pk: peak(A.dRac) };
      if (pair) {
        const optA = decodeOptics(res.optA), optB = decodeOptics(res.optB);
        Object.assign(row, metrics(res.optA, res.optB, A, B, judgeOpts(app, { grid: g.ref, optics: optA }, { grid: g.def, optics: optB })));
      }
      rows.push(row);
    }
    if (rows.length === 2) {
      const [a, b] = rows;
      app.res3cells = { key, off: apart(a.A, b.A), rows: rows.map(({ A, ...r }) => r) };
      app.tray.done(`작은 셀로 확인 완료 · ${dur((performance.now() - t0) / 1000)}`);
    } else app.tray.done('작은 셀로 확인 중지');
  } catch (e) { app.tray.error('작은 셀로 확인 오류: ' + e.message); console.error(e); }
  app.busy = null; app.job = null; app.renderStage(); app.renderFlow();
}

/** The last check when it is of what is open now: { far, text } or null. */
export function cellsSaid(app) {
  const V = app.res3cells;
  if (!V || V.key !== cellsKey(app)) return null;
  const [a, b] = V.rows, def = b.ac > 0, dd = def ? Math.abs(a.ac / b.ac - 1) : 0;
  return { far: V.off > FAR || dd > FAR,
    text: `dz ${a.dz} → ${b.dz} nm (1D): 정상 신호 파형 차이 ${(100 * V.off).toFixed(0)}%${def ? `, 불량 신호 ${a.ac.toPrecision(3)} → ${b.ac.toPrecision(3)}%, 그 시간 ${a.tMax.toFixed(1)} → ${b.tMax.toFixed(1)} ps` : b.ac === 0 ? ', 불량 신호 없음 (정상과 불량 구조의 복셀이 같음)' : ''}` };
}

export const cellsButton = (app, busy, t1) => h('button', { class: 'ghost small', disabled: busy, style: 'margin-top:4px',
  title: '지금 구조를 깊이 복셀(dz) 그대로와 절반으로 1D 계산해, 신호와 불량 신호가 얼마나 달라지는지 봅니다. 많이 달라지면 dz를 줄이세요',
  onclick: () => runCells(app) }, `작은 셀로 확인 (dz ${app.P.phonon.cell.dz} · ${app.P.phonon.cell.dz / 2} nm${t1 ? `, 약 ${dur(3 * t1)}` : ''})`);
