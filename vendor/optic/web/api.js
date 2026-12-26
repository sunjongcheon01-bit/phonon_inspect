// Calls to the local engine server (scripts/server.py): start a job, follow it, cancel it. Without a server (the
// single-file Lite page, or the page opened as a file) the jobs run in the browser (engine/lite.js).
import { LITE_INFO, runLiteJob } from './engine/lite.js';

let LITE = typeof window !== 'undefined' && !!window.AOS_LITE;

// Message for features the browser engine does not have.
export const LITE_MISSING = '이 기능은 Lite(브라우저 계산) 판에는 없습니다 — 전체 프로그램(OPTIC_RCWA_INSPECTION.exe 또는 OPTIC_SIMULATOR.bat)에서 쓰세요';

export async function serverInfo() {
  if (LITE) return LITE_INFO;
  try { const r = await fetch('/api/info'); if (r.ok) return await r.json(); } catch { /* no server */ }
  LITE = true;
  return LITE_INFO;
}

// kind: 'solve' | 'spectrum' | 'converge'. onProgress(progress, message, partial). Resolves with the result,
// null when cancelled; throws on engine errors.
export async function runJob(kind, model, settings, { onProgress, cancelled } = {}) {
  if (LITE) return runLiteJob(kind, model, settings, { onProgress, cancelled });
  const r = await fetch('/api/job', { method: 'POST', headers: { 'Content-Type': 'application/json' }, body: JSON.stringify({ kind, model, settings }) });
  const j = await r.json();
  if (!r.ok || !j.id) throw new Error(j.error || '계산 서버에 작업을 보낼 수 없습니다');
  let delay = 150, sent = false, fails = 0, unreadable = 0;
  for (;;) {
    await new Promise(res => setTimeout(res, delay));
    delay = Math.min(800, delay * 1.4);
    if (cancelled?.() && !sent) { sent = true; fetch(`/api/job/${j.id}/cancel`, { method: 'POST' }).catch(() => {}); }
    // a busy server (large results) or a sleeping page can drop one poll: try again before giving up
    let s, resp;
    try { resp = await fetch(`/api/job/${j.id}`); }
    catch (e) {
      if (++fails > 20) throw new Error('계산 서버와 연결이 끊겼습니다 — 검은 창(서버)이 켜져 있는지 확인하세요');
      delay = Math.min(3000, 400 * fails);
      continue;
    }
    fails = 0;
    // the server answered but the reply is not readable (a server error, or numbers JSON cannot carry): say so
    // instead of calling it a lost connection
    try { s = await resp.json(); unreadable = 0; }
    catch (e) {
      if (++unreadable > 3) throw new Error(`계산 서버의 응답을 읽을 수 없습니다 (HTTP ${resp.status}: ${e.message}) — 서버 창을 닫고 OPTIC_SIMULATOR.bat를 다시 실행한 뒤 다시 계산하세요`);
      continue;
    }
    if (s.status === 'missing') throw new Error('서버에 작업이 없습니다 (서버가 다시 시작되었을 수 있음) — 다시 계산하세요');
    onProgress?.(s.progress, s.message, s.partial);
    if (s.status === 'running') continue;
    if (s.status === 'error') throw new Error(s.message);
    if (s.status === 'cancelled' || sent) return null;
    return s.result;
  }
}

// base64 float32 -> Float32Array
export function f32(b64) {
  if (typeof b64 !== 'string') return b64;           // the browser engine sends the arrays themselves
  const s = atob(b64), u = new Uint8Array(s.length);
  for (let i = 0; i < s.length; i++) u[i] = s.charCodeAt(i);
  return new Float32Array(u.buffer);
}
