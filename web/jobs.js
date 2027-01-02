// Server job helpers: submit, poll (tolerating dropped polls), partial results, cancel, the server's job list (to
// re-attach to a job after a page reload, or to stop one nobody watches any more), and result decoding.
export const f32 = b64 => { const s = atob(b64), u = new Uint8Array(s.length); for (let i = 0; i < s.length; i++) u[i] = s.charCodeAt(i); return new Float32Array(u.buffer); };
export const decodeRun = r => r && { ...r, t: f32(r.t), dR: f32(r.dR), us: f32(r.us), dRac: f32(r.dRac), usac: f32(r.usac), ...(r.dRwallac ? { dRwallac: f32(r.dRwallac) } : {}), eta: f32(r.eta), frames: null,
  peParts: r.peParts?.map(x => (typeof x.dRac === 'string' ? { ...x, dRac: f32(x.dRac), dRacI: x.dRacI ? f32(x.dRacI) : null } : x)) };
export const decodeOptics = o => o && (o.dTsec ? { ...o, dTsec: f32(o.dTsec), dTprof: f32(o.dTprof), sensSec: f32(o.sensSec), sensProf: f32(o.sensProf) } : o);

// ids of the jobs this page started or re-attached to (anything else running on the server is an orphan)
export const myJobs = new Set();

export async function listJobs() {
  try { return (await (await fetch('/api/jobs')).json()).jobs || []; } catch { return []; }
}
export const cancelJob = id => fetch(`/api/job/${id}/cancel`, { method: 'POST' }).catch(() => {});

// Polls job `id` until it ends. opts: { job ({cancelled}), onProgress(f, msg), onPartial(result) }. Resolves to the
// result, or null when cancelled.
export async function pollJob(id, { job, onProgress, onPartial, mine = true } = {}) {
  if (mine) myJobs.add(id);
  let seq = -1, fails = 0, lastP = 0;
  for (;;) {
    await new Promise(res => setTimeout(res, 700));
    if (job?.cancelled) { await cancelJob(id); return null; }
    let st;
    try { st = await (await fetch(`/api/job/${id}?seq=${seq}`)).json(); fails = 0; }
    catch (e) {      // a dropped poll is not a failed job: the server keeps computing; give up only after ~1 min
      if (++fails > 60) throw new Error('계산 서버에 연결할 수 없습니다 (' + e.message + ')');
      onProgress?.(lastP, '서버 응답 대기 중…');
      continue;
    }
    if (st.status === 'error') throw new Error(st.error);
    if (st.status === 'cancelled' || st.status === 'missing') return null;
    lastP = st.progress ?? lastP;
    onProgress?.(lastP, st.message);
    if (st.status === 'done') return st.result;
    if (st.partial) { seq = st.seq; onPartial?.(st.partial); }
  }
}

// Submits a job (body: { kind, ..., meta }) and polls it.
export async function runJob(body, opts = {}) {
  const r = await fetch('/api/job', { method: 'POST', headers: { 'Content-Type': 'application/json' }, body: JSON.stringify(body) });
  const { id, error } = await r.json();
  if (!id) throw new Error(error || '작업을 시작하지 못했습니다');
  if (opts.job) opts.job.id = id;
  return pollJob(id, opts);
}

// Before starting: jobs still running on the server that this page does not watch (e.g. started before a reload).
// Asks whether to stop them; returns false when the user cancels the new start.
export async function checkOrphans() {
  const orphans = (await listJobs()).filter(j => j.status === 'running' && !myJobs.has(j.id));
  if (!orphans.length) return true;
  const names = orphans.map(j => `· ${j.meta?.label || j.kind} (${Math.round(j.elapsed / 60)}분째, ${Math.round(100 * (j.progress || 0))}%)`).join('\n');
  if (confirm(`다른 창이나 이전에 시작한 계산이 아직 진행 중입니다:\n${names}\n\n[확인] 그 계산을 중지하고 새 계산을 시작\n[취소] 그대로 두고 새 계산을 시작 (두 계산이 함께 진행되어 느려집니다)`)) {
    for (const j of orphans) await cancelJob(j.id);
  }
  return true;
}
