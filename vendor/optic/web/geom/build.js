// Builds the reference structure (all process steps) and, for the active defect case, the defect structure
// (the same steps with the case's defect steps inserted). The defect build reuses the reference state up to
// the first defect, and keeps the reference top/bottom heights so a local defect does not shift later steps.
import { ev, varEnv, DEFAULTS, runStep, updateBounds, box, setReg, R, ZC } from './studio.js';
import { runDefect, openSealed } from './defects.js';
import { yieldPaint } from '../core/util.js';

function freeReg(reg) {
  for (const pat of reg.pats || []) for (const m of pat.own) { try { m.delete(); } catch {} }
  reg.pats = [];
  for (const m of reg) { try { m.delete(); } catch {} }
  reg.length = 0;
}

export function freeBuild(b) {
  if (!b) return;
  for (const reg of b.regs) freeReg(reg);
  b.regs.length = 0;
}

// Flattens this step's results so they drop their boolean history, then frees everything the step no longer needs.
function settle(ctx, reg) {
  const mine = new Set(reg), flat = m => (mine.has(m) ? R(m.asOriginal()) : m);
  ctx.solids = ctx.solids.map(x => ({ mat: x.mat, m: flat(x.m) }));
  ctx.void = flat(ctx.void);
  if (ctx.sealed) ctx.sealed = ctx.sealed.map(flat);
  for (const e of ctx.edits || []) e.hole = flat(e.hole);
  const live = new Set(ctx.solids.map(x => x.m)); live.add(ctx.void); for (const m of ctx.sealed || []) live.add(m);
  for (const e of ctx.edits || []) live.add(e.hole);
  const kept = [];
  for (const m of reg) { if (live.has(m)) kept.push(m); else { try { m.delete(); } catch {} } }
  reg.length = 0; reg.push(...new Set(kept));
}

const snapOf = ctx => ({ solids: ctx.solids.slice(), top: ctx.top, bottom: ctx.bottom, void: ctx.void, sealed: ctx.sealed?.slice(), last: ctx.last, lastC: ctx.last?.c, lastWide: ctx.last?.wide, lastFilm: ctx.last?.film, lastWalls: ctx.last?.walls });

// Returns { W, D, vEnv, regs, ref: [state per step], def: { states, defStates, boxes } | null, errors }.
// `cancelled()` is polled between steps; a cancelled build is freed and returns null.
export async function buildProject(P, caseItems, { progress, cancelled } = {}) {
  const regs = [];
  const newReg = () => { const r = []; regs.push(r); setReg(r); return r; };
  const out = { regs, errors: {}, notes: {}, ref: [], def: null };   // notes: defects that were made, but look unintended
  try {
    const base = newReg();
    const { env: vEnv } = varEnv(P);
    const W = ev(P.W, vEnv), D = ev(P.D, vEnv);
    if (!(W > 0 && D > 0)) throw new Error('영역 크기(W, D)는 0보다 커야 합니다');
    Object.assign(out, { W, D, vEnv });
    const matIds = new Set(P.materials.map(m => m.id));
    const ctx = { W, D, vEnv, solids: [], top: 0, bottom: 0, last: null, U: null, periodic: true };   // RCWA: the area repeats
    ctx.clip = box(0, 0, -1e5, W, D, 1e5); ctx.void = box(0, 0, -ZC, W, D, ZC);
    base.push(ctx.clip, ctx.void);
    const steps = P.steps, N = steps.length;
    ctx.growth = steps.reduce((g, s) => { try { return g + (s.on === false ? 0 : s.type === 'lateral' ? Math.max(0, ev(s.d, vEnv)) || 0 : s.type === 'liner' ? Math.max(0, ev(s.t, vEnv)) || 0 : 0); } catch { return g; } }, 0);
    const items = (caseItems || []).filter(d => d.on !== false);
    const at = new Map();  // step index -> defect items inserted after it
    for (const d of items) {
      let i = steps.findIndex(s => s.id === d.afterStep);
      if (i < 0) { i = N - 1; out.errors[d.id] = '기준 공정 단계를 찾을 수 없어 마지막 단계 뒤에 넣었습니다'; }
      if (!at.has(i)) at.set(i, []);
      at.get(i).push(d);
    }
    const total = N + (items.length ? N - Math.min(...at.keys()) : 0);
    let done = 0;
    const step = async (c, s) => {
      const reg = newReg();
      if (s.on !== false) {
        try { runStep(c, { ...DEFAULTS[s.type], ...s }, matIds); openSealed(c, s.type === 'place'); }
        catch (e) { out.errors[s.id] = e.message || String(e); }
        settle(c, reg);
        updateBounds(c);   // after settle: before it a solid can still reach out to pieces without volume
      }
      progress?.(++done / total);
      await yieldPaint();
      if (cancelled?.()) throw new Error('cancelled');
    };
    for (let i = 0; i < N; i++) { await step(ctx, steps[i]); out.ref.push(snapOf(ctx)); }
    if (items.length) {
      const k = Math.min(...at.keys());
      const st = out.ref[k];
      if (st.last) { st.last.c = st.lastC; st.last.wide = st.lastWide; st.last.film = st.lastFilm; st.last.walls = st.lastWalls; }
      // prev: the state just before the step a defect follows (the local step-skip defect brings it back)
      const dc = { W, D, vEnv, periodic: ctx.periodic, clip: ctx.clip, solids: st.solids.slice(), top: st.top, bottom: st.bottom, void: st.void, last: st.last, U: null, defectActive: true, sealed: [], growth: ctx.growth, prev: k > 0 ? out.ref[k - 1] : null };
      const def = { states: [], defStates: {}, boxes: [], boxOf: {} };   // boxOf: defect id -> its box
      // each kept state carries the defect boxes as they are then: turning the wafer over moves them with the structure
      const withBoxes = s => Object.assign(s, { boxes: def.boxes.map(b => b.slice()), boxOf: Object.fromEntries(Object.entries(def.boxOf).map(([k, b]) => [k, b.slice()])) });
      const applyDefects = i => {
        for (const d of at.get(i) || []) {
          const reg = newReg();
          dc.note = null;
          try { const bx = runDefect(dc, d, matIds).slice(); def.boxes.push(bx); def.boxOf[d.id] = bx; if (dc.note) out.notes[d.id] = dc.note; }
          catch (e) { out.errors[d.id] = e.message || String(e); }
          settle(dc, reg);
          updateBounds(dc); dc.top = out.ref[i].top; dc.bottom = out.ref[i].bottom;
          def.defStates[d.id] = withBoxes(snapOf(dc));
        }
      };
      applyDefects(k);
      for (let i = k + 1; i < N; i++) {
        const before = snapOf(dc);
        await step(dc, steps[i]);
        if (steps[i].type === 'flip' && steps[i].on !== false && !out.errors[steps[i].id]) {
          const zs = before.top + before.bottom, q = steps[i].axis === 'y' ? 0 : 1, L = q ? D : W;   // as the flip step turns it
          for (const b of def.boxes) { [b[q], b[q + 3]] = [L - b[q + 3], L - b[q]]; [b[2], b[5]] = [zs - b[5], zs - b[2]]; }
        }
        dc.prev = before;
        dc.top = out.ref[i].top; dc.bottom = out.ref[i].bottom;
        applyDefects(i);
        def.states[i] = withBoxes(snapOf(dc));
      }
      def.states[k] = def.defStates[at.get(k).at(-1).id];
      def.first = k;
      out.def = def;
    }
    setReg(null);
    return out;
  } catch (e) {
    setReg(null);
    freeBuild(out);
    if (e.message === 'cancelled') return null;
    throw e;
  }
}
