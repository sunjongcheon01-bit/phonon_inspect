// Optical constants (150–1700 nm tables) and the mapping from Cell Stack Studio material ids to optical materials.
import { NK } from '../data/nk.js';

export const OPT_MATS = NK.mats;
export const LAM_MIN = NK.lam0, LAM_MAX = NK.lam0 + NK.dlam * (NK.count - 1);

// Studio material id -> optical material id (Studio names decide between high-k oxides).
const DEFAULT_MAP = {
  si: 'si', ox: 'sio2', sin: 'sin', gox: 'sio2', tin: 'tin', w: 'w', poly: 'psi', mold: 'sio2', hk: 'hfo2',
  be: 'tin', te: 'tin', sige: 'sige', epi: 'sige', co: 'co', sacn: 'sin', ctn: 'sin', ild: 'sio2', cu: 'cu', ni: 'ni', asi: 'asi', c: 'c', tsn: 'tisin', cosi: 'cosi2', tisi: 'tisi2',
};

// Suggests an optical material for a Studio material; null when unknown (the user picks one).
function suggestByName(m) {
  const name = (m.name || '').toLowerCase();
  if (/zro/.test(name)) return 'zro2';
  if (/hfo/.test(name)) return 'hfo2';
  if (/al₂o₃|al2o3/.test(name)) return 'al2o3';
  if (/블로킹 ?산화|blocking ?ox/.test(name)) return 'sio2';    // 3D NAND: the CHH template's layer has the high-k id hk
  if (/tisin|\btsn\b/.test(name)) return 'tisin';
  if (/cosi(?!n)|코발트 ?실리사이드|cobalt (di)?silicide/.test(name)) return 'cosi2';
  if (/tisi(?!n)|티타늄 ?실리사이드|titanium (di)?silicide/.test(name)) return 'tisi2';
  if (/\bcu\b|구리/.test(name)) return 'cu';
  if (/\bni\b|니켈/.test(name)) return 'ni';
  return null;
}
const suggestById = m => DEFAULT_MAP[m.id] ?? (OPT_MATS[m.id] ? m.id : null);
export const suggestOptical = m => suggestByName(m) ?? suggestById(m);

// What a material's name says it is. Only for checking a link made by the material id, never for making one.
// carbon first, and a-Si skips '비정질 탄소' / 'amorphous carbon' (the carbon name also contains the a-Si word '비정질')
const NAME_HINTS = [['tisin', /tisin|\btsn\b/], ['cosi2', /cosi(?!n)|코발트 ?실리사이드|cobalt (di)?silicide/], ['tisi2', /tisi(?!n)|티타늄 ?실리사이드|titanium (di)?silicide/], ['c', /탄소|carbon|\bacl\b|\ba-c\b/], ['asi', /a-?si\b|비정질(?! ?탄소)|amorphous(?! ?carbon)/], ['psi', /poly|폴리|다결정/], ['sige', /sige|게르마늄 ?실리콘|실리콘 ?게르마늄|에피|\bepi\b/],
  ['tin', /\btin\b|질화 ?티타늄/], ['hfo2', /hfo|high-?k|하이-?k/], ['zro2', /zro/], ['al2o3', /al₂o₃|al2o3|알루미나/],
  ['sio2', /sio|산화|oxide|\bteos\b|\bild\b/], ['sin', /si₃n₄|si3n4|\bsin\b|질화|nitride/], ['w', /\bw\b|텅스텐|tungsten/],
  ['cu', /\bcu\b|구리|copper/], ['ni', /\bni\b|니켈|nickel/], ['co', /\bco\b|코발트|cobalt/], ['ti', /\bti\b|티타늄|titanium/],
  ['ta', /\bta\b|탄탈|tantalum/], ['ge', /\bge\b|게르마늄|germanium/], ['si', /\bsi\b|실리콘|silicon/]];

// How a material got its optical data. how: 'user' (chosen and saved), 'name' or 'id' (automatic), 'none'.
// doubt: linked by id only, and the name does not say the same thing ({ guess: the optical id the name suggests or null }).
export function materialSource(P, m) {
  setCustomNK(P.customNK);
  const v = P.matMap?.[m.id];
  if (v && (!isCustom(v) || customOf(v))) return { opt: v, how: 'user', doubt: null };
  const byName = suggestByName(m);
  if (byName) return { opt: byName, how: 'name', doubt: null };
  const opt = suggestById(m);
  if (!opt) return { opt: null, how: 'none', doubt: null };
  const name = (m.name || '').toLowerCase(), hint = NAME_HINTS.find(([k]) => k === opt)?.[1];
  const fits = !name || name === String(m.id).toLowerCase() || (hint ? hint.test(name) : name.includes((OPT_MATS[opt]?.name || opt).toLowerCase()));
  if (fits || P.matConfirmed?.[m.id] === opt) return { opt, how: 'id', doubt: null };
  return { opt, how: 'id', doubt: { guess: NAME_HINTS.find(([, re]) => re.test(name))?.[0] ?? null } };
}

// Measured n, k tables of the project (P.customNK: { id: { name, src, lam: [nm], n, k } }), used as optical material
// 'custom:<id>'. The registry follows the open project (set whenever the material map is read).
let CUSTOM = {};
export const setCustomNK = c => { CUSTOM = c || {}; };
export const isCustom = id => typeof id === 'string' && id.startsWith('custom:');
export const customOf = id => CUSTOM[String(id).slice(7)];
export const optName = id => (isCustom(id) ? `측정값: ${customOf(id)?.name || '(없음)'}` : OPT_MATS[id]?.name || id);

// Complete map for a project: saved choices first, then suggestions. Unknown ids (and deleted measured tables) stay null.
export function materialMap(P) {
  setCustomNK(P.customNK);
  const out = {};
  for (const m of P.materials) {
    const v = P.matMap?.[m.id];
    out[m.id] = v && (!isCustom(v) || customOf(v)) ? v : suggestOptical(m);
  }
  return out;
}

// The measured tables the engine needs ({ 'custom:<id>': { lam, n, k } }) for a material map.
export function customForEngine(P, map) {
  setCustomNK(P.customNK);
  const out = {};
  for (const v of Object.values(map)) if (isCustom(v) && customOf(v)) { const c = customOf(v); out[v] = { lam: c.lam, n: c.n, k: c.k }; }
  return out;
}

// Reads a measured n, k file: columns wavelength, n, k (k optional) separated by comma / tab / semicolon / spaces;
// header and comment lines are skipped. Wavelength in nm, or µm (all values < 50) or eV (header says eV); a header
// naming e1 / e2 (eps) means permittivity columns, converted to n, k. Returns { lam, n, k, notes } sorted by lam.
export function parseNK(text) {
  const lines = text.split(/\r?\n/);
  const head = lines.filter(l => /[a-zA-Zε]/.test(l) && !/^[\s\d.,;eE+-]+$/.test(l)).join(' ').toLowerCase();
  const rows = [];
  for (const l of lines) {
    const t = l.trim(); if (!t || t.startsWith('#')) continue;
    const v = t.split(/[,;\t ]+/).map(Number);
    if (v.length < 2 || v.slice(0, 2).some(x => !isFinite(x))) continue;
    rows.push([v[0], v[1], isFinite(v[2]) ? v[2] : 0]);
  }
  if (rows.length < 2) throw new Error('숫자 줄이 2개 이상 필요합니다 (파장, n, k)');
  const notes = [];
  let lam = rows.map(r => r[0]);
  if (/\bev\b|electron/.test(head)) { lam = lam.map(E => 1239.842 / E); notes.push('eV → nm로 바꿈'); }
  else if (Math.max(...lam) < 50) { lam = lam.map(x => x * 1000); notes.push('µm → nm로 바꿈'); }
  let n = rows.map(r => r[1]), k = rows.map(r => r[2]);
  if (/\be1\b|\beps|ε|epsilon/.test(head)) {
    const nn = [], kk = [];
    rows.forEach(([, e1, e2]) => { const m = Math.hypot(e1, e2); nn.push(Math.sqrt((m + e1) / 2)); kk.push(Math.sqrt(Math.max(0, (m - e1) / 2))); });
    n = nn; k = kk; notes.push('ε1, ε2 → n, k로 바꿈');
  }
  const o = lam.map((l, i) => [l, n[i], Math.abs(k[i])]).sort((a, b) => a[0] - b[0]);
  return { lam: o.map(r => +r[0].toFixed(4)), n: o.map(r => r[1]), k: o.map(r => r[2]), notes };
}

// Complex refractive index n + ik at wavelength lam (nm), linear interpolation on the table.
export function nkAt(optId, lam) {
  if (optId === 'air' || !optId) return [1, 0];
  if (isCustom(optId)) {
    const c = customOf(optId); if (!c) throw new Error('측정 n, k 데이터가 없습니다: ' + optId);
    const L = c.lam, x = Math.min(L[L.length - 1], Math.max(L[0], lam));
    let i = 0; while (i < L.length - 2 && L[i + 1] < x) i++;
    const t = L[i + 1] > L[i] ? (x - L[i]) / (L[i + 1] - L[i]) : 0;
    return [c.n[i] + t * (c.n[i + 1] - c.n[i]), c.k[i] + t * (c.k[i + 1] - c.k[i])];
  }
  const M = OPT_MATS[optId];
  if (!M) throw new Error('알 수 없는 광학 재료: ' + optId);
  const f = Math.min(NK.count - 1.000001, Math.max(0, (lam - NK.lam0) / NK.dlam));
  const i = Math.floor(f), t = f - i;
  return [M.n[i] + t * (M.n[i + 1] - M.n[i]), M.k[i] + t * (M.k[i + 1] - M.k[i])];
}

// 1/e intensity penetration depth (nm) in a bulk material at normal incidence.
export function penetrationDepth(optId, lam) {
  const k = nkAt(optId, lam)[1];
  return k > 0 ? lam / (4 * Math.PI * k) : Infinity;
}

// Is lam inside an extrapolated (no data) range of the material?
export function extrapolated(optId, lam) {
  if (isCustom(optId)) { const c = customOf(optId); return !!c && (lam < c.lam[0] || lam > c.lam[c.lam.length - 1]); }
  return (OPT_MATS[optId]?.extrap || []).some(([a, b]) => lam >= a && lam <= b);
}
