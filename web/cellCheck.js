// "작은 복셀로 확인": the 1D run of the structures now open with the depth voxel as it is and half of it, and how much the
// signal, the defect's part of it and its time change. Films few voxels thick give the wrong size and shape of the
// echoes long before they vanish (OP example, 30 nm films: 7.5 % with 5 nm, 9.1 with 2.5, 8.9 with 1.25; 2026-12-29).
// The same for the width of the cells (dx) in 3D: a contact 40 nm wide, dx 5 nm: the defect's part has the right size (5 %) but another
// shape (52 %; 23 % with 2.5 nm, 5 % with 1.25; dz 5 nm throughout): not enough cells for the short waves that go sideways, not the walls (tests/test_cells.py; 2026-12-30).
import { h, hashOf } from '/optic/web/core/util.js';
import { matsCfg, precheck, dur, estimates } from './stageCalc.js';
import { voxFile } from './voxel.js';
import { runJob, decodeRun, decodeOptics, checkOrphans } from './jobs.js';
import { calcOf, hasDefect, resultKey, timeStep } from './settings.js';
import { matProps } from './stageCell.js';
import { metrics, judgeOpts } from './compareViews.js';
import { judge, finer, FAR } from './cellMath.js';

export const FEW = 12;                                           // voxels in a film below which the check is asked for

export const cellsKey = app => hashOf([resultKey(app, 'ref'), hasDefect(app) ? resultKey(app, 'def') : null]);

/** Seconds of the 3D runs at dx and dx / 2, from the estimate of the first (null: none). */
export function wideTime(app) {
  const e = estimates(app), g = app.cell?.ref;
  if (!e || !g) return null;
  const ms = g.mats.map(m => matProps(app, m)).filter(Boolean), at = calcOf(app.P).atten;
  const step = f => timeStep(ms, 1 / (g.hx * f * 1e-9) ** 2 + 1 / (g.hy * f * 1e-9) ** 2 + 1 / (g.hz * 1e-9) ** 2, at);
  return e.t3 + e.tFd * 4 * (ms.length ? step(1) / step(0.5) : 1.6) + (e.t3 - e.tFd);
}

const less = r => r.B.dRac.map((v, i) => v - r.A.dRac[i]);         // the defect's part (both on one clock)

// wide: the width of the cells, in 3D
export async function runCells(app, wide = false) {
  const pair = hasDefect(app);
  if (!await precheck(app, pair)) return;
  await checkOrphans();
  const C = calcOf(app.P), key = cellsKey(app), cell = app.P.phonon.cell, name = wide ? 'dx' : 'dz', d0 = cell[name], how = wide ? '3D' : '1D', job = app.job = { cancelled: false };
  const sec = wide && wideTime(app);
  if (sec > 1800 && !confirm(`가로 복셀 ${d0} · ${d0 / 2} nm의 3D 계산이 큽니다: 약 ${dur(sec)}. 계속할까요?`)) return;
  app.busy = 'cells'; app.renderStage();
  app.tray.start(`작은 복셀로 확인 (${how})`);
  const t0 = performance.now(), rows = [];
  try {
    for (const [i, d] of [d0, d0 / 2].entries()) {
      const msg = `${name} ${d} nm`;
      app.tray.progress(i / 2, msg);
      const g = i ? await app.buildVariant({}, pair, wide ? undefined : d, wide ? d : undefined) : app.cell;
      const res = await runJob({ kind: pair ? 'pair' : 'run', vox: voxFile(g.ref, 'ref'), ...(pair ? { vox2: voxFile(g.def, 'def') } : {}), mats: matsCfg(app),
        settings: { ...C, dims: wide ? '3d' : '1d', ...(wide ? { framePs: C.tEnd } : {}) }, meta: { stage: 'cells', label: `작은 복셀로 확인 ${msg}` } }, { job, onProgress: (f, m) => app.tray.progress((i + f) / 2, `${msg} · ${m || ''}`) });
      if (!res || job.cancelled) break;
      const q = wide ? 'r3' : 'r1', A = decodeRun(pair ? res[q + 'A'] : res[q]), B = pair ? decodeRun(res[q + 'B']) : null, row = { d, A, B };
      if (pair) {
        const optA = decodeOptics(res.optA), optB = decodeOptics(res.optB);
        Object.assign(row, metrics(res.optA, res.optB, A, B, judgeOpts(app, { grid: g.ref, optics: optA }, { grid: g.def, optics: optB })));
      }
      rows.push(row);
    }
    if (rows.length === 2) {
      const [a, b] = rows;
      app[wide ? 'res3cellsX' : 'res3cells'] = { key, name, how, sig: judge(d0, a.A.t, a.A.dRac, b.A.t, b.A.dRac),
        def: pair && b.ac > 0 ? judge(d0, a.A.t, less(a), b.A.t, less(b)) : null, rows: rows.map(({ A, B, ...r }) => r) };
      app.tray.done(`작은 복셀로 확인 완료 · ${dur((performance.now() - t0) / 1000)}`);
    } else app.tray.done('작은 복셀로 확인 중지');
  } catch (e) { app.tray.error('작은 복셀로 확인 오류: ' + e.message); console.error(e); }
  app.busy = null; app.job = null; app.renderStage(); app.renderFlow();
}

/** The last check when it is of what is open now: { far, text, want: the voxel to take or null } or null. */
export function cellsSaid(app, wide = false) {
  const V = wide ? app.res3cellsX : app.res3cells;
  if (!V || V.key !== cellsKey(app)) return null;
  const [a, b] = V.rows, D = V.def, dd = D ? Math.abs(a.ac / b.ac - 1) : 0, w = D && D.off > V.sig.off ? D : V.sig, pc = v => (100 * v).toFixed(0) + '%';
  const far = w.off > FAR || dd > FAR;
  return { far, want: finer(a.d, w.off <= FAR ? null : w.want),
    text: `${V.name} ${a.d} → ${b.d} nm (${V.how}): ` + (D ? `불량 신호 최대 ${a.ac.toPrecision(3)} → ${b.ac.toPrecision(3)}%, 파형 차이 불량 ${pc(D.off)} · 정상 ${pc(V.sig.off)}`
      : `정상 신호 파형 차이 ${pc(V.sig.off)}${b.ac === 0 ? ', 불량 신호 없음 (정상과 불량의 복셀이 같음)' : ''}`)
      + (far && w.clean > 0 && w.clean < Infinity ? `. 약 ${w.clean} GHz 아래에서는 차이가 10% 이내` : '')
      + (far ? w.want == null ? `. 차이가 커서 ${V.name} ${b.d} nm로도 부족할 수 있습니다` : `. ${V.name} ${b.d} nm로 줄여도 남는 오차 약 ${pc(w.left)}` : '')
      + (wide ? `. dz ${app.cell.ref.hz.toFixed(2).replace(/\.?0+$/, '')} nm는 바꾸지 않았으므로 dz 때문에 생기는 오차는 포함되지 않음` : '') };
}

export const cellsButton = (app, busy, t1) => h('button', { class: 'ghost small', disabled: busy, style: 'margin-top:4px',
  title: '깊이 복셀(dz)을 지금 크기와 절반 크기로 각각 1D 계산해 신호를 비교합니다. 차이가 크면 dz를 줄이세요',
  onclick: () => runCells(app) }, `작은 복셀로 확인 (dz ${app.P.phonon.cell.dz} · ${app.P.phonon.cell.dz / 2} nm${t1 ? `, 약 ${dur(3 * t1)}` : ''})`);

export const wideButton = (app, busy) => {
  const t = wideTime(app), dx = app.P.phonon.cell.dx;
  return h('button', { class: 'ghost small', disabled: busy, style: 'margin-top:4px;margin-left:6px',
    title: '가로 복셀(dx)을 지금 크기와 절반 크기로 각각 3D 계산해 신호를 비교합니다. 작은 콘택이나 홀은 dx가 크면 메아리의 모양이 틀릴 수 있습니다',
    onclick: () => runCells(app, true) }, `작은 dx로 확인 (3D, dx ${dx} · ${dx / 2} nm${t ? `, 약 ${dur(t)}` : ''})`);
};
