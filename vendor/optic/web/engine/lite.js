// Job runner of the Lite version: the engine server's jobs (engine/aos/jobs.py) computed in the browser, on a
// pool of workers (worker.js). Same results as the server for the jobs it has; the defect inspection and the
// condition search need the full program.
import { findPeaks } from '../ui/resonance.js';
import { drawnMask, modeStates } from './drawn.js';
import { modeBuffers } from './rcwa.js';

export const LITE_CAPS = ['solve', 'detail', 'spectrum', 'converge', 'dispersion', 'resonance', 'path', 'reach', 'light', 'modes', 'band'];
// The browser engine runs one task per worker without a memory plan: keep the matrices small (841 orders ~ 0.2 GB per task).
export const LITE_MAX_HARM = 841;
export const LITE_INFO = { maxHarm: LITE_MAX_HARM, version: 12, lite: true, caps: LITE_CAPS, codeChanged: false, workers: Math.max(1, Math.min(8, (navigator.hardwareConcurrency || 4) - 1)) };

// The worker script: the page sets window.AOS_WORKER_URL in the single-file build (a Blob URL of the bundled engine).
const workerURL = () => (typeof window !== 'undefined' && window.AOS_WORKER_URL) || new URL('./worker.js', import.meta.url);
const NW = Math.max(1, Math.min(8, (navigator.hardwareConcurrency || 4) - 1));

class Pool {
  constructor(n) {
    this.workers = Array.from({ length: n }, () => {
      const w = new Worker(workerURL(), { type: (typeof window !== 'undefined' && window.AOS_WORKER_URL) ? 'classic' : 'module' });
      const o = { w, busy: false, model: null, calls: new Map() };
      w.onmessage = e => { const c = o.calls.get(e.data.id); if (c) { o.calls.delete(e.data.id); e.data.ok ? c.res(e.data.result) : c.rej(Object.assign(new Error(e.data.error), { stack: e.data.stack })); } };
      w.onerror = e => { for (const c of o.calls.values()) c.rej(new Error('계산 작업자 오류: ' + (e.message || e))); o.calls.clear(); };
      return o;
    });
    this.seq = 0; this.queue = [];
  }
  call(o, msg, transfer = []) { const id = ++this.seq; return new Promise((res, rej) => { o.calls.set(id, { res, rej }); o.w.postMessage({ ...msg, id }, transfer); }); }
  async ensureModel(o, key, model) { if (o.model !== key) { await this.call(o, { type: 'model', key, model }); o.model = key; } }
  // one task on the given worker (index) or the first free one
  run(key, model, task, args, on = null, transfer = []) {
    return new Promise((res, rej) => { this.queue.push({ key, model, task, args, on, transfer, res, rej }); this.pump(); });
  }
  pump() {
    for (let qi = 0; qi < this.queue.length; qi++) {
      const t = this.queue[qi], o = t.on != null ? this.workers[t.on] : this.workers.find(w => !w.busy);
      if (!o || o.busy) continue;
      this.queue.splice(qi--, 1);
      o.busy = true;
      (async () => {
        try { await this.ensureModel(o, t.key, t.model); t.res(await this.call(o, { type: 'task', key: t.key, task: t.task, args: t.args }, t.transfer)); }
        catch (e) { t.rej(e); }
        finally { o.busy = false; this.pump(); }
      })();
    }
  }
  cancelQueued() { const q = this.queue; this.queue = []; for (const t of q) t.rej(Object.assign(new Error('cancelled'), { cancelled: true })); }
}
let pool = null;
const getPool = () => (pool ??= new Pool(NW));

function hash(s) {                       // FNV-1a over the model JSON: workers keep decoded models by it
  let h = 0x811c9dc5;
  for (let i = 0; i < s.length; i++) { h ^= s.charCodeAt(i); h = Math.imul(h, 0x01000193); }
  return (h >>> 0).toString(36) + ':' + s.length;
}

// R, T, R0 or absorption of a spectrum row (resonance.value)
function value(row, qty = 'A', pol = 'avg') {
  const ix = { s: [0], p: [1] }[pol] || [0, 1];
  const v = ix.map(i => ({ R: row.R[i], T: row.T[i], R0: row.R0[i], A: 1 - row.R[i] - row.T[i] }[qty]));
  return v.reduce((a, b) => a + b, 0) / v.length;
}
const peaks = (x, y, sign, minProm, maxN) => findPeaks(x, y, sign, minProm, maxN).map(p => ({ ...p, n_in: p.nIn }));

async function refine(evaluate, lam0, w, sign = 1, lamMin = null, lamMax = null, cancelled = () => false, seed = null, rounds = 8, n = 15) {
  const lo = lamMin ?? -Infinity, hi = lamMax ?? Infinity, pts = new Map(), rk = v => Math.round(v * 1e6) / 1e6;
  if (seed) seed[0].forEach((a, i) => pts.set(rk(+a), +seed[1][i]));
  const start = lam0, w0 = w;
  let pk = null, it = 0;
  for (it = 1; it <= rounds; it++) {
    const a = Math.max(lo, lam0 - w), b = Math.min(hi, lam0 + w);
    const grid = Array.from({ length: n }, (_, i) => a + (b - a) * i / (n - 1)).filter(v => !pts.has(rk(v)));
    const vals = await evaluate(grid);
    grid.forEach((v, i) => pts.set(rk(v), vals[i]));
    if (cancelled()) break;
    const x = [...pts.keys()].sort((p, q) => p - q), y = x.map(k => pts.get(k));
    const near = peaks(x, y, sign, 0, 1e6).filter(p => Math.abs(p.lam - lam0) <= w && Math.abs(p.lam - start) <= w0);
    if (!near.length) break;
    const prev = pk;
    pk = near.reduce((p, q) => (q.prom > p.prom ? q : p));
    if (pk.fwhm && pk.n_in >= 8 && prev?.fwhm && Math.abs(pk.fwhm / prev.fwhm - 1) < 0.01 && Math.abs(pk.prom / prev.prom - 1) < 0.01) break;
    lam0 = pk.lam;
    w = Math.min(w0, pk.fwhm ? 3 * pk.fwhm : w / 2);
  }
  const x = [...pts.keys()].sort((p, q) => p - q);
  return { peak: pk, lams: x, values: x.map(k => pts.get(k)), rounds: it };
}

// Runs every task of a job on the pool; onEach(result, i) as they finish. Stops when cancelled.
async function each(job, list, onEach) {
  const P = getPool();
  let stop = false;
  const ps = list.map((t, i) => P.run(job.key, job.model, t[0], t[1], t[2]).then(r => { if (!stop && !job.cancelled()) onEach(r, i); }));
  const watch = setInterval(() => { if (job.cancelled() && !stop) { stop = true; P.cancelQueued(); } }, 200);
  try { await Promise.all(ps.map(p => p.catch(e => { if (!e.cancelled) throw e; }))); }
  finally { clearInterval(watch); }
}

const JOBS = {
  // layer modes on all workers (like the server's pool), then the stack and the pictures on worker 0, which keeps
  // the solution for the detail requests
  async solve(job, s) {
    const P = getPool();
    if (await P.run(job.key, job.model, 'has', [s], 0)) return P.run(job.key, job.model, 'solve', [s], 0);
    const keys = [...new Set(job.model.layers.map(L => L.key).concat([job.model.substrate]))], modes = {};
    let n = 0;
    const t0 = performance.now();
    job.progress(0, `층 모드 계산 (${keys.length}개 층, 브라우저 계산)`);
    await each(job, keys.map(k => ['modes', [s, k]]), (r, i) => {
      if (r) modes[keys[i]] = r;
      job.progress(0.75 * ++n / keys.length, `층 모드 계산 ${n}/${keys.length}`);
    });
    if (job.cancelled()) return null;
    job.progress(0.8, '층 연결 · 장 분포');
    return P.run(job.key, job.model, 'solve', [s, modes, (performance.now() - t0) / 1000], 0, Object.values(modes).flatMap(modeBuffers));
  },
  async detail(job, s) { job.progress(0.2, '그림 계산'); return getPool().run(job.key, job.model, 'detail', [s], 0); },
  async spectrum(job, s) {
    const lams = s.lams.map(Number), th = +(s.theta || 0), ph = +(s.phi || 0), nh = +(s.nharm || 121), fa = s.factor || 'nv';
    if (s.reach && !job.model.defect) throw new Error('결함 위치 도달을 계산하려면 1단계에서 결함을 그려야 합니다');
    const rows = [];
    await each(job, lams.map(l => (s.reach ? ['reach', [l, th, ph, nh, fa]] : ['quick', [l, th, ph, nh, fa, true]])), r => {
      rows.push(r); rows.sort((a, b) => a.lam - b.lam);
      job.progress(rows.length / lams.length, `${rows.length}/${lams.length} 파장`, rows.slice());
    });
    return { rows };
  },
  async dispersion(job, s) {
    const lams = s.lams.map(Number), ths = s.thetas.map(Number), ph = +(s.phi || 0), nh = +(s.nharm || 121), fa = s.factor || 'nv';
    if (s.reach && !job.model.defect) throw new Error('결함 위치 도달을 계산하려면 1단계에서 결함을 그려야 합니다');
    const grid = ths.flatMap(t => lams.map(l => [t, l])), rows = [];
    await each(job, grid.map(([t, l]) => (s.reach ? ['reach', [l, t, ph, nh, fa]] : ['quick', [l, t, ph, nh, fa, true]])), (r, i) => {
      rows.push({ theta: grid[i][0], lam: r.lam, R: r.R, T: r.T, R0: r.R0, ...(r.reach ? { reach: r.reach, Sd: r.Sd } : {}) });
      job.progress(rows.length / grid.length, `${rows.length}/${grid.length} 조건`, rows.length % 8 === 0 || rows.length === grid.length ? rows.slice() : null);
    });
    return { rows };
  },
  async resonance(job, s) {
    const th = +(s.theta || 0), ph = +(s.phi || 0), nh = +(s.nharm || 121), fa = s.factor || 'nv', qty = s.qty || 'A', pol = s.pol || 'avg';
    let done = 0;
    const evaluate = async lams => {
      const out = new Array(lams.length);
      await each(job, lams.map(l => ['quick', [l, th, ph, nh, fa, true]]), (r, i) => { out[i] = value(r, qty, pol); });
      done += lams.length;
      job.progress(Math.min(0.95, done / 75), `공진 정밀화 ${done}파장`);
      return out;
    };
    const res = await refine(evaluate, +s.lam, +(s.w || 20), +(s.sign || 1), s.lamMin ?? null, s.lamMax ?? null, job.cancelled,
      s.seed ? [s.seed.lams, s.seed.values] : null);
    return { ...res, theta: th, qty, pol };
  },
  async converge(job, s) {
    const ns = s.nharms.map(Number), lam = +s.lam, fs = s.factors || [s.factor || 'nv'], list = ns.flatMap(n => fs.map(f => [n, f])), rows = [];
    await each(job, list.map(([n, f]) => ['quick', [lam, +(s.theta || 0), +(s.phi || 0), n, f, false]]), (r, i) => {
      rows.push({ ...r, factor: list[i][1], requested: list[i][0] });
      rows.sort((a, b) => (a.factor < b.factor ? -1 : a.factor > b.factor ? 1 : a.nharm - b.nharm));
      job.progress(rows.length / list.length, `${rows.length}/${list.length} 조건`, rows.slice());
    });
    return { rows };
  },
  // band = [[lam, w]]: broadband light, the wavelengths summed in intensity with weights w, on one depth grid
  async path(job, s) {
    const lam = +s.lam, nh = +(s.nharm || 121), fa = s.factor || 'nv', model = job.model, withDefect = !!model.defect;
    const raw = (s.band && s.band.length ? s.band : [[lam, 1]]).map(([l, w]) => [+l, +w]), ws = raw.reduce((t, b) => t + b[1], 0) || 1;
    const band = raw.map(([l, w]) => [l, w / ws]);
    const depth = model.layers.reduce((t, L) => t + +L.d, 0), air = 150;
    // one depth grid for every wavelength (analysis.depthGrid at the longest one)
    const cut = { dir: s.dir ?? 'a1', nx: +(s.nx || 160), nz: +(s.nz || 300), offset: +(s.offset || 0),
      z0: -air, z1: depth + Math.max(0.15 * depth, 0.5 * Math.max(...band.map(b => b[0]))) };
    const plan = (pts, pol, lw) => {
      const k0 = 2 * Math.PI / lw, kk = k0;                                 // ambient: air
      const dirs = pts.map(([a, b]) => [-kk * a, -kk * b, 1]), per = pts.map(() => []);
      for (const [g, cf, w] of modeStates({ ill: pts.map((p, i) => [i, +p[2]]), pol }, dirs, k0, 1)) per[g].push([cf, w]);
      return [dirs, per];
    };
    const retPts = s.ret || [[0, 0, 1]], nill = s.ill.length, nret = retPts.length, list = [];
    for (const [lw, wl] of band) {
      const groups = { ill: plan(s.ill, s.pol || 'unpol', lw), ret: plan(retPts, 'unpol', lw) };
      for (const [name, [dirs, per]] of Object.entries(groups)) dirs.forEach(([kx, ky], i) => list.push([name, kx, ky, per[i], lw, wl]));
    }
    const acc = { ill: null, ret: null }, perLam = new Map();
    let n = 0;
    const add = (r, i) => {
      const [name, , , , lw, wl] = list[i];
      if (name === 'ill') {
        const q = perLam.get(lw) || { lam: lw, w: wl, all: new Array(r.z.length).fill(0), reach: 0 };
        q.all = q.all.map((v, k) => v + r.profile.all[k]); q.reach += r.reach || 0;
        perLam.set(lw, q);
      }
      for (const k of Object.keys(r.maps)) { const A = r.maps[k]; for (let q = 0; q < A.length; q++) A[q] *= wl; }
      for (const k of Object.keys(r.profile)) r.profile[k] = r.profile[k].map(v => v * wl);
      if (r.reach != null) r.reach *= wl;
      if (r.budget) { for (const k of ['R', 'T', 'R_nosub']) r.budget[k] *= wl; for (const m of Object.keys(r.budget.materials)) r.budget.materials[m] *= wl; }
      const a = acc[name];
      if (!a) acc[name] = r;
      else {
        for (const k of Object.keys(r.maps)) { const A = a.maps[k], B = r.maps[k]; for (let q = 0; q < A.length; q++) A[q] += B[q]; }
        for (const k of Object.keys(r.profile)) a.profile[k] = a.profile[k].map((v, q) => v + r.profile[k][q]);
        if (r.reach != null) a.reach += r.reach;
        if (r.budget) { for (const k of ['R', 'T', 'R_nosub']) a.budget[k] += r.budget[k]; for (const [m, v] of Object.entries(r.budget.materials)) a.budget.materials[m] = (a.budget.materials[m] || 0) + v; }
      }
      n++;
      job.progress(n / list.length, `${n}/${list.length} 풀이 (조명 ${nill}, 귀환 ${nret}방향${band.length > 1 ? ` × ${band.length}파장` : ''})`);
    };
    const task = (i, modes = null) => { const [name, kx, ky, st, lw] = list[i]; return ['path', [withDefect, lw, kx, ky, nh, fa, st, cut, name === 'ill', modes]]; };
    const dirKey = i => `${list[i][4]}|${list[i][1].toFixed(9)},${list[i][2].toFixed(9)}`, dirs = [...new Set(list.map((_, i) => dirKey(i)))];
    if (dirs.length * 2 >= NW) await each(job, list.map((_, i) => task(i)), add);       // enough solves to fill the workers
    else {
      // few directions (a plane wave): the layer modes of each direction on all workers, shared by its tasks
      const keys = [...new Set(model.layers.map(L => L.key).concat([model.substrate]))], P = getPool();
      for (const dk of dirs) {
        const idx = list.map((_, i) => i).filter(i => dirKey(i) === dk), modes = {}, [, kx, ky, , lw] = list[idx[0]];
        await each(job, keys.map(k => ['modes', [{ lam: lw, kx, ky, nharm: nh, factor: fa }, k]]), (r, i) => { if (r) modes[keys[i]] = r; });
        if (job.cancelled()) return null;
        // one task takes the buffers; several (illumination and return along the same direction) get copies
        const tr = idx.length === 1 ? Object.values(modes).flatMap(modeBuffers) : [];
        await Promise.all(idx.map(i => P.run(job.key, job.model, ...task(i, modes), null, tr).then(r => add(r, i))));
      }
    }
    if (job.cancelled()) return null;
    const out = { lam, defect: withDefect };
    if (band.length > 1) out.band = band;
    for (const [name, a] of Object.entries(acc)) out[name] = { maps: a.maps, profile: a.profile, reach: a.reach ?? null, budget: a.budget ?? null, n: name === 'ill' ? nill : nret };
    if (band.length > 1) out.ill.bands = [...perLam.values()].sort((p, q) => p.lam - q.lam).map(q => ({ ...q, reach: withDefect ? q.reach : null }));
    const a = acc.ill, s1 = Array.from(a.s), z = Array.from(a.z);
    const mask = withDefect ? drawnMask(model.defect, a.d, a.c, s1, z) : new Float32Array(z.length * s1.length);
    Object.assign(out, { s: s1, z, dir: a.d, center: a.c, L: a.L, mat: Float32Array.from(a.mat), mats: a.mats, mask, zrange: a.zrange, depth });
    return out;
  },
};

// Same contract as api.runJob: resolves with the result, null when cancelled; throws on engine errors.
export async function runLiteJob(kind, model, settings, { onProgress, cancelled } = {}) {
  const fn = JOBS[kind];
  if (!fn) throw new Error(`이 기능은 Lite(브라우저) 판에 없습니다 (${kind}) — 전체 프로그램(exe)을 쓰세요`);
  const nmax = Math.max(+(settings.nharm || 0), ...(settings.nharms || []).map(Number));
  if (nmax > LITE_MAX_HARM) throw new Error(`Lite(브라우저) 판은 푸리에 차수 ${LITE_MAX_HARM}까지입니다 (요청 ${nmax}) — 더 큰 차수는 전체 프로그램(exe)을 쓰세요`);
  const json = JSON.stringify(model);
  const job = { key: hash(json), model, cancelled: () => !!cancelled?.(), progress: (f, m, partial) => onProgress?.(f, m, partial || undefined) };
  try {
    const r = await fn(job, settings);
    return job.cancelled() ? null : r;
  } catch (e) {
    if (e.cancelled || job.cancelled()) return null;
    throw e;
  }
}
