// Stage 2 — calculation cell and voxels: the calculation cell (the smallest rectangular cell of the lattice, on the
// drawn defect), the voxel size and what it resolves, the voxel views (top view at a depth, vertical
// section; reference / defect / difference), and the acoustic + optical properties of every material.
import { h } from '/optic/web/core/util.js';
import { thinFilms } from './voxel.js';
import { framed, hline } from './axes.js';
import { speed, calcOf, timeStep } from './settings.js';
import { estimates } from './stageCalc.js';

const PROPS = [['rho', 'ρ (kg/m³)', 1], ['vL', 'vL (m/s)', 1], ['vT', 'vT (m/s)', 1], ['alpha100', 'α₁₀₀ (1/m)', 1e4], ['gamma', '3Bβ (Pa/K)', 1e5], ['kth', 'k 열전도 (W/m·K)', 1], ['cv', 'ρc (J/m³K)', 1e5]];
const hex = s => [1, 3, 5].map(i => parseInt((s || '#999999').slice(i, i + 2), 16));

// acoustic table entry of a Studio material: the chosen key, else the id itself or an alias in the table
export function acKey(app, id) {
  const T = app.server?.materials || {}, pick = app.P.phonon.matKey[id];
  if (pick && T[pick]) return pick;
  // o_: the id a material gets when it is picked from the optical list of the process screen
  for (const q of [id, id.replace(/^o_/, '')]) { if (T[q]) return q; for (const [k, r] of Object.entries(T)) if (r.aliases.includes(q)) return k; }
  // by the structure material's name (projects from other tools may use their own ids)
  const name = (app.P.materials.find(m => m.id === id)?.name || '').toLowerCase();
  for (const [k, words] of Object.entries(NAME_HINTS)) if (T[k] && words.some(w => name.includes(w))) return k;
  return null;
}
// tisin before tisi2: its name contains 'tisi'
const NAME_HINTS = { hfo2: ['hfo2', 'hfo₂'], c: ['탄소', 'carbon', 'acl', 'a-c', 'apf'], tisin: ['tisin', 'tsn'], cosi2: ['cosi₂', 'cosi2', '코발트 실리사이드', 'cobalt silicide'], tisi2: ['tisi₂', 'tisi2', '티타늄 실리사이드', 'titanium silicide'] };
export function matProps(app, id) {
  const k = acKey(app, id); if (!k) return null;
  return { ...app.server.materials[k], ...(app.P.phonon.matEdit[id] || {}), key: k };
}
const usedMats = app => {
  const c = app.cell; if (!c) return [];
  return [...new Set([...c.ref.mats, ...(c.def?.mats || [])])];
};
export const missingMats = app => (app.server ? usedMats(app).filter(id => !acKey(app, id)) : []);

export function render(app, root) {
  if (root.dataset.stage !== 'cell') {
    root.dataset.stage = 'cell';
    root.replaceChildren(h('div', { class: 'grid3', style: 'grid-template-columns:300px minmax(0,1fr) 400px' },
      h('div', { class: 'pane left', id: 'cLeft', style: 'padding:12px' }),
      h('div', { class: 'center', id: 'cCenter' }),
      h('div', { class: 'pane right', id: 'cRight', style: 'padding:12px' })));
  }
  if (!app.cellFresh() && !app.cellBusy && !app.cellFailed()) app.ensureCell();
  renderLeft(app); renderCenter(app); renderRight(app);
}

function estimate(app) {
  const c = app.cell, g = c.ref, mats = usedMats(app).map(id => matProps(app, id)).filter(Boolean);
  if (!mats.length) return null;
  const vLmin = Math.min(...mats.map(m => m.vL)), vTmin = Math.min(...mats.map(m => m.vT)), vmax = Math.max(...mats.map(m => m.vL));
  const dx = g.hx * 1e-9, dy = g.hy * 1e-9, dz = g.hz * 1e-9;
  const at = calcOf(app.P).atten, dt3 = timeStep(mats, 1 / dx ** 2 + 1 / dy ** 2 + 1 / dz ** 2, at), dt1 = timeStep(mats, 1 / dz ** 2, at);
  const cells = g.nx * g.ny * (g.nz + Math.round(300 / g.hz) + 3);
  const t = 800e-12, steps3 = t / dt3;
  return { f1: vLmin / (10 * dz) / 1e9, f3: vTmin / (10 * Math.max(dx, dy, dz)) / 1e9, cells, steps3: Math.round(steps3),
    sec3: cells * steps3 * speed(app).cs, steps1: Math.round(t / dt1) };
}
const dur = s => (s < 90 ? `${s.toFixed(0)}초` : s < 5400 ? `${(s / 60).toFixed(0)}분` : `${(s / 3600).toFixed(1)}시간`);

// Lattice source, as in the optical app (P.cell, shared by both apps): found in the picture, from the process pitches,
// or typed. The calculation cell is always the smallest rectangular cell of that lattice.
function latEl(app) {
  const L = app.P.cell, src = L.latSrc || 'auto', c = app.cell;
  const setL = (k, v) => { L[k] = v; app.changed('cell'); };
  const numL = (k, label) => h('div', { class: 'field' }, h('label', {}, label),
    h('input', { type: 'number', step: 0.1, value: L[k], onchange: e => setL(k, +e.target.value) }));
  const vecIn = (k, label) => h('div', { class: 'field' }, h('label', {}, label),
    h('div', { class: 'pair' }, ...[0, 1].map(i => h('input', { type: 'number', step: 0.1, value: (L[k] || [0, 0])[i],
      onchange: e => { const v = (L[k] || [0, 0]).slice(); v[i] = +e.target.value; setL(k, v); } }))));
  const type = L.latType || 'hex';
  return h('div', {},
    h('div', { class: 'small muted', style: 'margin-bottom:6px' }, '반복되는 구조에서 가장 작은 직사각형 단위(셀)만 계산합니다. 이 셀이 옆으로 끝없이 반복된다고 보므로, 불량도 모든 셀에 똑같이 있는 것으로 계산됩니다. 콘택 하나만 불량인 경우는 4단계 "단일 콘택"에서 계산합니다.'),
    h('div', { class: 'field' }, h('label', { title: '광학 프로그램과 같은 설정을 씁니다. 저장한 파일을 광학 프로그램에서 열어도 같은 셀이 됩니다' }, '반복 간격'),
      h('div', { class: 'seg' }, ...[['auto', '자동'], ['pitch', '공정 피치'], ['manual', '직접']].map(([k, l]) =>
        h('button', { class: src === k ? 'on' : '', title: { auto: '그린 구조에서 반복 간격을 자동으로 찾습니다. 찾지 못하면 공정 단계의 피치를 씁니다', pitch: '패턴 식각이나 형상 배치 단계에 입력한 피치를 씁니다', manual: '반복 간격을 직접 입력합니다. 광학 프로그램에서 홀을 클릭해 정한 값도 여기에 나옵니다' }[k],
          onclick: () => { if (k === 'manual' && !L.latType) L.latType = 'hex'; setL('latSrc', k); } }, l)))),
    src === 'manual' ? h('div', {},
      h('div', { class: 'field' }, h('label', {}, '배열'), h('select', { onchange: e => setL('latType', e.target.value) },
        ...[['hex', '육각 (피치 p)'], ['square', '정사각 (피치 p)'], ['rect', '직사각 (x 피치 p, y 피치 p2)'], ['oblique', '비스듬 (|a1| p, |a2| p2, 사잇각)'], ['vec', '벡터 a1, a2'], ['line', '라인 · 스페이스 (1D)']].map(([k, l]) =>
          h('option', { value: k, selected: type === k }, l)))),
      type === 'vec' ? h('div', {}, vecIn('v1', 'a1 (x, y nm)'), vecIn('v2', 'a2 (x, y nm)')) :
      type === 'line' ? vecIn('v1', '주기 벡터 (x, y, 단위 nm. x와 y 중 큰 값을 주기로 씁니다)') :
      h('div', { class: 'pair' }, numL('p1', 'p (nm)'), ['rect', 'oblique'].includes(type) ? numL('p2', 'p2 (nm)') : null),
      type === 'oblique' ? numL('ang', '사잇각 (°)') : null) : null,
    c && app.cellFresh() ? h('div', { class: 'small', style: 'margin:4px 0 8px' }, c.info || '',
      c.region.mode === 'unit' ? ` → 계산 셀 ${c.region.Lx.toFixed(1)} × ${c.region.Ly.toFixed(1)} nm${c.perCell > 1 ? ` (반복 단위 ${c.perCell}개)` : ''}` : ' → 그린 영역 전체') : null);
}

function renderLeft(app) {
  const P = app.P, C = P.phonon.cell, c = app.cell, el = document.getElementById('cLeft');
  const set = (k, v) => { C[k] = v; app.changed('cell'); };
  const num = (k, label, step, hint) => h('div', { class: 'field' }, h('label', { title: hint }, label),
    h('input', { type: 'number', step, min: 0.5, value: C[k], onchange: e => set(k, Math.max(0.5, +e.target.value)) }));
  const fresh = app.cellFresh();
  const est = fresh ? estimate(app) : null;
  const thin = fresh ? thinFilms(c.ref) : new Map();
  el.replaceChildren(
    h('h2', {}, '계산 셀'),
    latEl(app),
    h('h3', {}, '복셀 크기'),
    h('div', { class: 'pair' }, num('dx', '가로 dx (nm)', 0.5, '가로 복셀 크기. 음파 파장의 1/10 이하를 권장합니다'), num('dz', '깊이 dz (nm)', 0.5, '깊이 복셀 크기. 가장 얇은 막에 복셀이 3개 이상 들어가게 정하세요')),
    h('h3', {}, '깊이 범위 (두꺼운 기판)'),
    h('div', { class: 'pair' },
      h('div', { class: 'field' }, h('label', { title: '윗면에서 이 깊이부터 계산합니다 (0 = 윗면부터). 0보다 크면 그 위쪽은 한 재료로 된 두꺼운 층(덮개층, 예: Si 기판)으로 처리합니다. 빛은 윗면에서 반사되고 덮개층에서 흡수된 만큼 약해져 들어오고, 위로 올라간 음파는 덮개층으로 빠져나갑니다' }, '시작 깊이 (nm)'),
        h('input', { type: 'number', step: 100, min: 0, value: C.zFrom || 0, onchange: e => set('zFrom', Math.max(0, +e.target.value || 0)) })),
      h('div', { class: 'field' }, h('label', { title: '윗면에서 이 깊이까지 계산합니다 (0 = 구조 맨 아래까지)' }, '끝 깊이 (nm, 0 = 끝까지)'),
        h('input', { type: 'number', step: 100, min: 0, value: C.zTo || 0, onchange: e => set('zTo', Math.max(0, +e.target.value || 0)) }))),
    C.zFrom > 0 ? h('div', { class: 'small muted', style: 'margin:-4px 0 8px' }, `깊이 ${C.zFrom} nm 아래만 계산합니다. 그 위쪽은 한 재료로 된 덮개층(두께 ${C.zFrom} nm)으로 처리합니다. 시작 깊이에는 재료가 한 가지만 있어야 합니다. 예를 들어 780 µm 웨이퍼 아래의 계면을 보려면 계면보다 수 µm 위를 시작 깊이로 정하세요. 덮개층 안에서 생기는 브릴루앙 신호는 계산되지 않습니다.`) : null,
    !c ? h('div', { class: 'small muted' }, app.cellBusy ? '복셀 만드는 중…' : app.cellFailed() ? '오류: ' + app.cellErr : '구조를 먼저 계산합니다…') :
      h('div', {},
        c.note ? h('div', { class: 'note', style: 'margin:6px 0' }, c.note) : null,
        h('table', { class: 'kvt small', style: 'margin:8px 0' },
          h('tr', {}, h('td', {}, '셀'), h('td', { class: 'mono' }, `${c.region.Lx.toFixed(1)} × ${c.region.Ly.toFixed(1)} nm`)),
          h('tr', {}, h('td', {}, '복셀'), h('td', { class: 'mono' }, `${c.ref.nx} × ${c.ref.ny} × ${c.ref.nz} (${(c.ref.nx * c.ref.ny * c.ref.nz / 1e6).toFixed(2)} M)`)),
          h('tr', {}, h('td', {}, '간격'), h('td', { class: 'mono' }, `${c.ref.hx.toFixed(2)}, ${c.ref.hy.toFixed(2)}, ${c.ref.hz.toFixed(2)} nm`)),
          h('tr', {}, h('td', {}, '깊이'), h('td', { class: 'mono' }, `${(c.ref.zTop - c.ref.zBot).toFixed(0)} nm (+ 기판 연장 300 nm)`)),
          h('tr', {}, h('td', {}, '반복 간격'), h('td', {}, c.info || '—')),
          h('tr', {}, h('td', {}, '불량 구조'), h('td', {}, c.def ? '있음 (1단계 결함 케이스). 3단계와 5단계에서 정상 구조와 함께 계산합니다' : '없음'))),
        est ? h('div', {},
          h('h3', {}, '정확도와 계산 시간'),
          h('table', { class: 'kvt small' },
            h('tr', {}, h('td', { title: '1D: 가장 느린 종파 속도 / (10 dz)' }, '정확하게 계산되는 최고 주파수 (1D)'), h('td', { class: 'mono' }, `≤ ${est.f1.toFixed(0)} GHz`)),
            h('tr', {}, h('td', { title: '3D: 가장 느린 횡파 속도 / (10 × 가장 큰 복셀 변)' }, '정확하게 계산되는 최고 주파수 (3D)'), h('td', { class: 'mono' }, `≤ ${est.f3.toFixed(0)} GHz`)),
            ...(() => {     // the same estimate as the stage-3 buttons (optics + FDTD, the stage-3 time and orders)
              const e = estimates(app), C = calcOf(app.P);
              return e ? [h('tr', {}, h('td', {}, `3D 계산 (${C.tEnd} ps)`), h('td', { class: 'mono' }, `${Math.round(e.steps).toLocaleString()} 스텝 · 약 ${dur(e.t3)}${e.pair ? ' (정상 + 불량)' : ''}`)),
                h('tr', {}, h('td', {}, `1D 계산 (${C.tEnd} ps)`), h('td', { class: 'mono' }, `약 ${dur(e.t1)}`)),
                e.layers ? h('tr', {}, h('td', {}, '그중 광학 (RCWA)'), h('td', { class: 'mono' }, `약 ${dur(e.tOpt)}. 모양이 다른 층 ${e.layers}개 × 차수 ${C.nharm}`)) : null] : [];
            })())) : null,
        thin.size ? h('div', { class: 'note err', style: 'margin-top:8px' }, '깊이 복셀 3개보다 얇은 막: ',
          [...thin].map(([m, t]) => `${P.materials.find(x => x.id === m)?.name || m} ${t.toFixed(1)} nm`).join(', '),
          '. 얇은 막은 메아리의 크기와 모양이 틀릴 수 있으므로 dz를 줄이세요') : null));
}

function matColor(app, m) { return app.P.materials.find(x => x.id === m)?.color || '#999999'; }

// image of a 2D id slice; diff marks voxels where the defect differs from the reference
function sliceCanvas(app, g, get, w, hgt, sx, sy, diff) {
  const cv = h('canvas', { width: w, height: hgt, style: `width:${w * sx}px;height:${hgt * sy}px;image-rendering:pixelated;border:1px solid var(--line);border-radius:4px` });
  const ctx = cv.getContext('2d'), img = ctx.createImageData(w, hgt);
  const cols = [[255, 255, 255], ...g.mats.map(m => hex(matColor(app, m)))];
  for (let y = 0; y < hgt; y++) for (let x = 0; x < w; x++) {
    const [id, d] = get(x, y), o = 4 * (y * w + x), c = cols[id] || [200, 200, 200];
    if (diff && d) { img.data[o] = 230; img.data[o + 1] = 30; img.data[o + 2] = 60; }
    else { img.data[o] = c[0]; img.data[o + 1] = c[1]; img.data[o + 2] = c[2]; }
    img.data[o + 3] = 255;
  }
  ctx.putImageData(img, 0, 0);
  return cv;
}

function renderCenter(app) {
  const el = document.getElementById('cCenter'), c = app.cell;
  if (!c || !app.cellFresh()) { el.replaceChildren(h('div', { class: 'panel' }, h('div', { class: 'muted' }, app.cellBusy ? '복셀 만드는 중…' : app.cellFailed() || '대기 중'))); return; }
  const u = app.ui, g = c.ref, which = c.def ? (u.cellWhich || 'ref') : 'ref';
  const G = which === 'def' ? c.def : g, diff = which === 'diff';
  u.cellK = Math.min(u.cellK ?? Math.round(g.nz * 0.1), g.nz - 1);
  u.cellJ = Math.min(u.cellJ ?? Math.floor(g.ny / 2), g.ny - 1);
  const k = u.cellK, j = u.cellJ, nx = g.nx, ny = g.ny, nz = g.nz;
  const at = (G2, i, jj, kk) => G2.ids[(kk * ny + jj) * nx + i];
  const pick = (i, jj, kk) => [diff ? at(c.def, i, jj, kk) : at(G, i, jj, kk), c.def ? at(c.def, i, jj, kk) !== at(g, i, jj, kk) : false];
  // top view: ~ 320 px wide; section: real aspect when it fits, else stretched sideways (noted)
  const s1 = Math.max(1, Math.floor(320 / Math.max(nx, ny)));
  const secH = Math.min(560, nz * 2), sy = secH / nz, sxReal = sy * g.hx / g.hz, sx = Math.max(sxReal, Math.min(360 / nx, 6));
  const stretch = sx / sxReal;
  const top = sliceCanvas(app, g, (x, y) => pick(x, y, k), nx, ny, s1, s1, diff || which === 'ref' && !!c.def && u.cellMark);
  const sec = sliceCanvas(app, g, (x, z) => pick(x, j, z), nx, nz, sx, sy, diff || which === 'ref' && !!c.def && u.cellMark);
  sec.style.cursor = 'crosshair'; top.style.cursor = 'crosshair';
  sec.onclick = e => { const r = sec.getBoundingClientRect(); u.cellK = Math.min(nz - 1, Math.max(0, Math.floor((e.clientY - r.top) / r.height * nz))); renderCenter(app); };
  top.onclick = e => { const r = top.getBoundingClientRect(); u.cellJ = Math.min(ny - 1, Math.max(0, Math.floor((e.clientY - r.top) / r.height * ny))); renderCenter(app); };
  const depth = kk => (kk + 0.5) * g.hz;
  const nDiff = c.def ? (() => { let n = 0; for (let q = 0; q < g.ids.length; q++) if (g.ids[q] !== c.def.ids[q]) n++; return n; })() : 0;
  const legend = h('div', { style: 'display:flex;gap:10px;flex-wrap:wrap;margin-top:6px' },
    ...[...new Set([...g.mats, ...(c.def?.mats || [])])].map(m => h('span', { class: 'small' },
      h('i', { style: `display:inline-block;width:10px;height:10px;border-radius:2px;margin-right:4px;background:${matColor(app, m)}` }), app.P.materials.find(x => x.id === m)?.name || m)),
    h('span', { class: 'small' }, h('i', { style: 'display:inline-block;width:10px;height:10px;border:1px solid var(--line);margin-right:4px;background:#fff' }), '빈 공간'),
    c.def ? h('span', { class: 'small' }, h('i', { style: 'display:inline-block;width:10px;height:10px;margin-right:4px;background:rgb(230,30,60)' }), '불량 − 정상 차이') : null);
  el.replaceChildren(h('div', { class: 'panel' },
    h('div', { class: 'panel-h' }, h('h2', {}, '복셀 단면'), h('span', { class: 'sp' }),
      c.def ? h('div', { class: 'seg' }, ...[['ref', '정상'], ['def', '불량'], ['diff', '차이']].map(([kk, l]) =>
        h('button', { class: which === kk ? 'on' : '', onclick: () => { u.cellWhich = kk; renderCenter(app); } }, l))) : null),
    c.def ? h('div', { class: 'small muted', style: 'margin-bottom:6px' }, `정상 구조와 불량 구조에서 서로 다른 복셀 ${nDiff.toLocaleString()}개 (${(nDiff * g.hx * g.hy * g.hz).toExponential(2)} nm³)`) : null,
    h('div', { style: 'display:flex;gap:18px;align-items:flex-start;flex-wrap:wrap' },
      h('div', {}, h('div', { class: 'small muted' }, `위에서 본 단면 (깊이 ${depth(k).toFixed(1)} nm). 오른쪽 그림을 클릭하면 깊이가 바뀝니다`),
        framed(top, { cssW: nx * s1, cssH: ny * s1, x: { lo: 0, hi: nx * g.hx, label: 'x (nm)' }, y: { lo: 0, hi: ny * g.hy, label: 'y (nm)' },
          overlay: (gg, X, Y) => hline(gg, X, Y, 0, nx * g.hx, (j + 0.5) * g.hy, '세로 단면 위치', '#2a78d6') }),
        h('input', { type: 'range', min: 0, max: nz - 1, value: k, style: `width:${nx * s1}px;display:block;margin-left:48px`, oninput: e => { u.cellK = +e.target.value; renderCenter(app); } })),
      h('div', {}, h('div', { class: 'small muted' }, `세로 단면 (x–z) · y = ${((j + 0.5) * g.hy).toFixed(1)} nm. 왼쪽 그림을 클릭하면 y 위치가 바뀝니다${stretch > 1.05 ? ` · 가로 ×${stretch.toFixed(1)} 확대` : ''}`),
        framed(sec, { cssW: nx * sx, cssH: secH, x: { lo: 0, hi: nx * g.hx, label: 'x (nm)' }, y: { lo: 0, hi: nz * g.hz, label: '깊이 (nm)' },
          overlay: (gg, X, Y) => hline(gg, X, Y, 0, nx * g.hx, depth(k), '위 단면 깊이', '#2a78d6') }))),
    legend));
}

// photo-elastic coefficient (detection) per wavelength: source labels (phonon/materials.py pe, PE_SRC, UNC)
export const PE_SRC = { model: '광학 상수에서 계산한 값 (약 2배까지 다를 수 있음)', lit: '문헌값 (±30%)', est: '추정값 (약 3배까지 다를 수 있음)' };
const PE_TIP = '감지 계수(광탄성 계수)는 음파가 재료를 누르거나 늘릴 때 굴절률이 얼마나 바뀌는지 나타내는 값입니다. 이 값이 측정 신호의 크기와 부호를 정합니다. Si, poly-Si, a-Si, SiGe는 광학 상수의 파장별 변화에서 계산합니다(Si는 400 nm에서 800 nm보다 약 11배 큼). 금속, SiN, high-k는 측정 자료가 없어 모든 파장에 같은 추정값을 씁니다.';
const cfmt = v => v ? `${v[0].toFixed(2)}${Math.abs(v[1]) >= 0.005 ? `${v[1] < 0 ? '−' : '+'}${Math.abs(v[1]).toFixed(2)}i` : ''}`.replace(/^-/, '−') : '—';

function renderRight(app) {
  const el = document.getElementById('cRight'), P = app.P;
  if (!app.server) { el.replaceChildren(h('h2', {}, '재료'), h('div', { class: 'note err' }, '계산 서버에 연결되지 않아 재료 물성을 읽지 못했습니다. PHONON.bat을 실행해 주세요.')); return; }
  const ids = usedMats(app);
  if (!ids.length) { el.replaceChildren(h('h2', {}, '재료'), h('div', { class: 'small muted' }, '복셀을 만들면 구조에 쓰인 재료가 여기에 나옵니다.')); return; }
  const T = app.server.materials, optMap = app.server.optMap || {};
  const rows = ids.map(id => {
    const m = P.materials.find(x => x.id === id), k = acKey(app, id), mp = matProps(app, id), ed = P.phonon.matEdit[id] || {};
    const sel = h('select', { onchange: e => { if (e.target.value) P.phonon.matKey[id] = e.target.value; else delete P.phonon.matKey[id]; app.changed('cell'); } },
      h('option', { value: '' }, k ? `자동 (${k})` : '— 고르세요 —'), ...Object.keys(T).map(t => h('option', { value: t, selected: P.phonon.matKey[id] === t }, t)));
    const opt = optMap[id] || optMap[k] || null;
    return h('div', { class: 'panel', style: 'padding:8px;margin-bottom:8px' },
      h('div', { style: 'display:flex;align-items:center;gap:6px;margin-bottom:4px' },
        h('i', { style: `display:inline-block;width:12px;height:12px;border-radius:3px;background:${m?.color || '#999'}` }),
        h('b', {}, m?.name || id), h('span', { class: 'small muted mono' }, id), h('span', { class: 'sp', style: 'flex:1' }), sel),
      !mp ? h('div', { class: 'note err' }, '음향 물성 표에 없는 재료입니다. 오른쪽 위에서 성질이 비슷한 재료를 고르세요') :
        h('div', {},
          h('div', { style: 'display:grid;grid-template-columns:repeat(5,1fr);gap:4px' }, ...PROPS.map(([p, lab, step]) =>
            h('div', { class: 'field', style: 'margin:0' }, h('label', { class: 'small', title: p === 'alpha100' ? '100 GHz 종파의 진폭 감쇠. 주파수의 제곱에 비례해 커집니다' : p === 'gamma' ? '빛을 흡수해 뜨거워질 때 생기는 응력의 크기 (상대값)' : '' }, lab),
              h('input', { type: 'number', step, value: +mp[p].toPrecision(4), style: ed[p] != null ? 'border-color:var(--warn-ink)' : '',
                onchange: e => { const v = +e.target.value; P.phonon.matEdit[id] = { ...(P.phonon.matEdit[id] || {}) }; if (v === T[k][p]) delete P.phonon.matEdit[id][p]; else P.phonon.matEdit[id][p] = v; app.changed('cell'); } })))),
          h('div', { class: 'small muted', style: 'margin-top:4px' },
            `Z = ${(mp.rho * mp.vL / 1e6).toFixed(1)} MRayl · 광학 (RCWA): ${opt || '없음 (재료 표의 n, k 사용)'} · α₁₀₀: ${ed.alpha100 != null ? '직접 입력' : mp.a100src === 'lit' ? '문헌 측정값' : '추정값 (감쇠 배율을 바꿔 영향을 확인하세요)'}${Object.keys(ed).length ? ' · 직접 바꾼 값 있음 (노란 테두리)' : ''}`),
          mp.dndetaWl ? h('div', { class: 'small muted', title: PE_TIP }, `감지 dn/dη: 400 nm ${cfmt(mp.dndetaWl['400'])} · 800 nm ${cfmt(mp.dndetaWl['800'])} · ${PE_SRC[mp.pesrc] || ''}`) : null));
  });
  el.replaceChildren(h('h2', {}, '재료 물성'),
    h('div', { class: 'small muted', style: 'margin-bottom:8px' }, '음파 계산에 쓰는 값입니다. 바꾼 값은 이 프로젝트에만 저장됩니다. 감쇠 α₁₀₀(100 GHz 기준)은 Si, a-Si, poly-Si, SiO₂만 문헌 측정값이고 나머지는 추정값입니다. 재료마다 아래에 표시했습니다. 광학 상수(n, k)는 광학 프로그램의 재료 DB를 씁니다.'),
    ...rows);
}
