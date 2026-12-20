// Calculation results saved in one file with the project: { ...project, results: { kind, version, saved, res, current, ui } }.
// Each result is marked current or out of date when saved, and comes back the same way however the project's keys
// are computed then. The browser engine's Float32Arrays are written as the server's base64 float32 (api.f32 reads both).

const RESULTS = [['solve', '단일 조건'], ['path', '빛 경로'], ['spectrum', '스펙트럼'], ['dispersion', '각도 × 파장 지도'], ['resonance', '공진 정밀화'],
  ['converge', '수렴 확인'], ['classify', '공진 유형'], ['explore', '조건 탐색'], ['defectSet', '결함 검사'], ['defectgeo', '결함 형상']];
const KEYED = ['solve', 'path', 'spectrum', 'dispersion', 'resonance', 'converge', 'classify'];

export const emptyRes = () => ({ solve: null, solveKey: null, spectrum: null, spectrumKey: null, explore: null, path: null, dispersion: null, dispersionKey: null,
  resonance: null, converge: null, convergeKey: null, defect: null, defectKey: null, defectgeo: null });

export const resultNames = app => RESULTS.filter(([k]) => app.res[k]).map(([, l]) => l);

function b64f32(a) {
  const u = new Uint8Array(a.buffer, a.byteOffset, a.byteLength);
  let s = '';
  for (let i = 0; i < u.length; i += 0x8000) s += String.fromCharCode.apply(null, u.subarray(i, i + 0x8000));
  return btoa(s);
}
const plain = (k, v) => (v instanceof Float32Array ? b64f32(v) : ArrayBuffer.isView(v) ? Array.from(v) : v);

// Results kept in the view state instead of app.res (refined lines and their types, region indices, added cuts).
function viewResults(ui) {
  return { reso: ui.reso, reg: ui.reg?.data ? { data: ui.reg.data, side: ui.reg.side } : undefined,
    zoomRes: ui.xz?.zoomRes, customRes: ui.xz?.customRes, kmode: ui.kmode, ktab: ui.ktab, itab: ui.itab, icond: ui.icond, isize: ui.isize };
}

// checks: { inspect, explore (the current keys), result(kind) }
export function saveResults(app, checks) {
  const R = app.res, res = {}, current = {};
  for (const [k] of RESULTS) if (R[k]) res[k] = R[k];
  if (R.defect && !R.defectSet) res.defect = R.defect;
  for (const k of KEYED) if (R[k]) current[k] = R[k + 'Key'] === checks.result(k);
  if (R.defectSet) current.defectSet = R.defectSet.key === checks.inspect;
  if (R.defect) current.defect = R.defectKey === checks.inspect;
  if (R.defectgeo) current.defectgeo = R.defectgeoKey === checks.inspect;
  if (R.explore) current.explore = R.exploreKey2 === checks.explore;
  const results = { kind: 'optic_RCWA_inspect.results', version: 1, saved: new Date().toISOString(), res, current, ui: viewResults(app.ui),
    note: '장 분포·영상 배열은 base64 float32 (little-endian)' };
  // the project stays readable (indented) and the results compact, in pieces so no single string has to hold it all
  return new Blob([JSON.stringify(app.P, null, 1).replace(/\}\s*$/, ''), ',\n"results":', JSON.stringify(results, plain), '\n}'], { type: 'application/json' });
}

export function restoreResults(app, saved, checks) {
  if (!saved || saved.kind !== 'optic_RCWA_inspect.results' || !saved.res) return;
  const R = app.res, cur = saved.current || {};
  Object.assign(R, saved.res);
  for (const k of KEYED) if (R[k]) R[k + 'Key'] = cur[k] ? checks.result(k) : null;
  if (R.defectSet) { R.defectSet.key = cur.defectSet ? checks.inspect : null; R.defect ??= R.defectSet.runs[0]?.r || null; }
  if (R.defect) R.defectKey = cur.defect ?? cur.defectSet ? checks.inspect : null;
  if (R.defectgeo) R.defectgeoKey = cur.defectgeo ? checks.inspect : null;
  if (R.explore) R.exploreKey2 = cur.explore ? checks.explore : null;
  const u = saved.ui || {}, ui = app.ui;
  if (u.reso) ui.reso = u.reso;
  if (u.reg) ui.reg = { side: 10, t: null, failed: null, tool: null, ...u.reg, data: u.reg.data && { ...u.reg.data, key: R.solveKey } };
  // the added cuts belong to the saved single-condition result, whatever key it has now
  const cut = c => c && { ...c, key: R.solveKey };
  if (u.zoomRes || u.customRes) ui.xz = { src: 'a1', q: 'log', dec: 3, arrows: 'normal', aspect: 'fit', comp: 1, views: {}, custom: { dir: 'x', angle: 30, offset: 0, width: 1 }, pick: null, zoomRes: cut(u.zoomRes), customRes: cut(u.customRes) };
  for (const k of ['kmode', 'ktab', 'itab', 'icond', 'isize']) if (u[k] !== undefined) ui[k] = u[k];
}
