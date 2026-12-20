// Stage 2 — unit cell and layers: the detected lattice drawn over the top view of any layer (click to move the
// cell center), the layer stack the engine will compute, and the optical material of every Studio material.
import { h } from '../core/util.js';
import { cellKey } from '../core/state.js';
import { slicePolys, rasterize, fractions, checkLattice } from '../model/cell.js';
import { OPT_MATS, nkAt, extrapolated, LAM_MIN, LAM_MAX, isCustom, customOf, parseNK, materialSource, optName } from '../model/materials.js';
import { uid } from '../geom/studio.js';
import { matPropsPanel } from './matProps.js';

const hex = s => [1, 3, 5].map(i => parseInt(s.slice(i, i + 2), 16));

export function render(app, root) {
  if (root.dataset.stage !== 'cell') {
    root.dataset.stage = 'cell';
    root.replaceChildren(h('div', { class: 'grid3', style: 'grid-template-columns:300px minmax(0,1fr) 340px' },
      h('div', { class: 'pane left', id: 'cLeft', style: 'padding:12px' }),
      h('div', { class: 'center', id: 'cCenter' }),
      h('div', { class: 'pane right', id: 'cRight' })));
  }
  const fresh = app.cell && app.cellKey === cellKey(app.P);
  if (!fresh && !app.cellBusy && !app.cellFailed()) app.ensureCell();
  renderLeft(app); renderCenter(app); renderRight(app);
}

function renderLeft(app) {
  const P = app.P, C = P.cell, c = app.cell, el = document.getElementById('cLeft');
  const num = (k, label, step, hint) => h('div', { class: 'field' }, h('label', { title: hint }, label),
    h('input', { type: 'number', step, value: C[k], onchange: e => { C[k] = +e.target.value; app.changed('cell'); } }));
  const a = c ? [Math.hypot(...c.a1), Math.hypot(...c.a2)] : null;
  const rep = C.mode === 'rep';
  const set = (k, v) => { C[k] = v; app.changed('cell'); };
  const src = C.latSrc || 'auto', v2s = v => (v || []).map(x => (+x).toFixed(2)).join(', ');
  const setVec = (k, i, x) => { const v = (C[k] || [0, 0]).slice(); v[i] = +x; C[k] = v; C.latType = 'vec'; app.changed('cell'); };
  const vecIn = (k, label) => h('div', { class: 'field' }, h('label', {}, label), h('div', { class: 'pair' },
    ...[0, 1].map(i => h('input', { type: 'number', step: 0.01, value: (C[k] || [])[i] ?? '', placeholder: i ? 'y' : 'x', onchange: e => setVec(k, i, e.target.value) }))));
  const pick = app.ui.pickLat;
  const modeUI = h('div', { style: 'margin-bottom:10px' },
    h('div', { class: 'seg', style: 'margin-bottom:6px' }, ...[['auto', '반복 단위 (자동)'], ['rep', '대표 홀']].map(([k, l]) =>
      h('button', { class: (C.mode || 'auto') === k ? 'on' : '', title: k === 'auto' ? '찾은 반복 격자의 가장 작은 셀을 그대로 계산' : '홀 하나를 골라, 그 홀만 이상적인 간격으로 끝없이 반복한 어레이로 계산 (셀에 걸린 다른 홀 조각은 주변 막으로 채움)',
        onclick: () => set('mode', k) }, l))),
    rep ? h('div', { class: 'small muted', style: 'margin-bottom:6px' }, '가운데 그림에서 계산할 홀을 클릭하세요. 그 홀만 남기고, 셀에 걸린 이웃 홀 조각은 주변 막으로 채운 뒤 이상적인 격자로 반복합니다.') : null,
    h('div', { class: 'field' }, h('label', {}, '반복 간격 (격자)'), h('div', { class: 'seg' }, ...[['auto', '자동'], ['pitch', '공정 피치'], ['manual', '직접 지정']].map(([k, l]) =>
      h('button', { class: src === k ? 'on' : '', title: { auto: '그림에서 찾음 (못 찾으면 공정 피치)', pitch: '공정 단계(패턴 식각·형상 배치)에 넣은 피치의 최소공배수로 계산', manual: '그림에서 홀 3개를 클릭하거나 숫자로 지정' }[k],
        onclick: () => {
          // start from the lattice in use, so the typed vectors are a small edit away
          if (k === 'manual' && !C.latType) C.latType = 'vec';
          if (k === 'manual' && c && !c.oneD && !(C.v1?.length === 2 && C.v2?.length === 2)) { C.v1 = c.a1.map(v => +v.toFixed(3)); C.v2 = c.a2.map(v => +v.toFixed(3)); }
          if (k === 'manual' && c?.oneD && !c.uniform) { C.latType = 'line'; C.v1 = c.a1.map(v => +v.toFixed(3)); }
          set('latSrc', k);
        } }, l)))),
    src === 'manual' ? h('div', {},
      C.latType === 'line'
        ? h('button', { class: pick ? 'on' : '', style: 'margin:2px 0 6px', title: '가운데 위쪽 그림에서 이웃한 라인 두 개를 차례로 클릭 (같은 높이가 아니어도 됨: 라인에 수직인 간격만 씀)',
          onclick: () => { app.ui.pickLat = pick ? null : { pts: [], n: 2 }; renderLeft(app); renderCenter(app); } },
          pick ? `클릭 중… ${['첫 라인', '이웃 라인'][pick.pts.length]}을 클릭 (다시 누르면 취소)` : '그림에서 라인 2개 클릭으로 지정')
        : h('button', { class: pick ? 'on' : '', style: 'margin:2px 0 6px', title: '가운데 위쪽 그림에서 기준 홀 A, a1 방향 이웃 홀 B, a2 방향 이웃 홀 C를 차례로 클릭 (홀 중심에 자동으로 붙음, A를 누르면 이웃 홀 후보가 파란 원으로 보임)',
          onclick: () => { app.ui.pickLat = pick ? null : { pts: [] }; if (C.latType !== 'vec') { C.latType = 'vec'; } renderLeft(app); renderCenter(app); } },
          pick ? `클릭 중… ${['기준 홀 A', 'a1 방향 이웃 B', 'a2 방향 이웃 C'][pick.pts.length]}를 클릭 (다시 누르면 취소)` : '그림에서 홀 3개 클릭으로 지정'),
      h('div', { class: 'field' }, h('label', {}, '배열'), h('select', { onchange: e => { app.ui.pickLat = null; set('latType', e.target.value); } },
        ...[['vec', '벡터 a1, a2 (홀 클릭 또는 직접)'], ['line', '라인 · 스페이스 (1D, 주기 하나)'], ['hex', '육각 (피치 p)'], ['square', '정사각 (피치 p)'], ['rect', '직사각 (x 피치 p, y 피치 p2)'], ['oblique', '비스듬 (|a1| p, |a2| p2, 사잇각)']].map(([k, l]) => h('option', { value: k, selected: C.latType === k }, l)))),
      C.latType === 'line' ? h('div', {}, vecIn('v1', '주기 벡터 (x, y nm — 큰 쪽 성분을 주기로 씀)')) :
      C.latType === 'vec' ? h('div', {}, vecIn('v1', 'a1 (x, y nm)'), vecIn('v2', 'a2 (x, y nm)')) : h('div', {},
        h('div', { class: 'pair' },
          h('div', { class: 'field' }, h('label', {}, 'p (nm)'), h('input', { type: 'number', step: 0.1, value: C.p1, onchange: e => set('p1', +e.target.value) })),
          ['rect', 'oblique'].includes(C.latType) ? h('div', { class: 'field' }, h('label', {}, 'p2 (nm)'), h('input', { type: 'number', step: 0.1, value: C.p2, onchange: e => set('p2', +e.target.value) })) : null),
        C.latType === 'oblique' ? h('div', { class: 'field' }, h('label', {}, '사잇각 (°)'), h('input', { type: 'number', step: 0.5, value: C.ang, onchange: e => set('ang', +e.target.value) })) : null)) : null,
    c ? pitchLine(app, c, src) : null);
  el.replaceChildren(
    h('h2', {}, '단위셀'),
    modeUI,
    !c ? h('div', { class: 'small muted' }, app.cellBusy ? '찾는 중…' : app.cellFailed() ? '오류: ' + app.cellErr : '구조를 먼저 계산합니다…') :
      h('div', {},
        h('div', { class: c.nonPeriodic ? 'note err' : 'note info' }, c.info),
        c.note ? h('div', { class: 'small', style: `margin-top:4px;color:${c.mode === 'rep' ? 'var(--warn-ink)' : 'var(--bad-ink)'}` }, c.note) : null,
        checkLine(app, c),
        c.mode === 'rep' && c.detected?.info && c.repSrc !== 'detected' ? h('div', { class: 'small muted', style: 'margin-top:4px' }, '참고 — 영역 전체 검출 결과: ' + c.detected.info) : null,
        c.mode !== 'rep' && !c.nonPeriodic && c.regionPeriodic === false ? h('div', { class: 'note', style: 'margin-top:6px' },
          '그린 영역(W × D)이 이 주기의 정수배가 아닙니다. 가장자리에서 잘린 패턴은 무시하고, 영역 가운데의 셀 하나를 계산합니다 (그대로 써도 됩니다).',
          c.suggest ? h('div', { style: 'margin-top:4px' }, `영역을 딱 맞추려면 W ${c.suggest.W.toFixed(2)}, D ${c.suggest.D.toFixed(2)} nm `,
            h('button', { style: 'margin-left:4px;padding:1px 8px', title: '구조 단계의 영역 W, D를 이 값으로 바꿉니다', onclick: () => { P.W = c.suggest.W.toFixed(3); P.D = c.suggest.D.toFixed(3); C.center = null; app.changed('geom'); } }, '영역 맞추기')) : null) : null,
        c.inside === false && !c.regionPeriodic ? h('div', { class: 'note err', style: 'margin-top:6px' }, '단위셀이 그린 영역 밖으로 나갑니다 — 셀 중심을 영역 안쪽으로 옮기거나 영역을 넓히세요.') : null,
        h('table', { class: 'kvt small', style: 'margin:8px 0' },
          h('tr', {}, h('td', {}, 'a1'), h('td', { class: 'mono' }, `(${c.a1.map(v => v.toFixed(2)).join(', ')}) nm`)),
          c.oneD ? h('tr', {}, h('td', {}, '종류'), h('td', {}, '1D (라인 방향은 균일)')) : h('tr', {}, h('td', {}, 'a2'), h('td', { class: 'mono' }, `(${c.a2.map(v => v.toFixed(2)).join(', ')}) nm`)),
          h('tr', {}, h('td', {}, '셀 중심'), h('td', { class: 'mono' }, `(${c.center.map(v => v.toFixed(1)).join(', ')}) nm ${c.auto ? '· 자동' : '· 직접 지정'}`)),
          h('tr', {}, h('td', {}, '층'), h('td', {}, `${c.L.layers.length}개 + 기판 · 서로 다른 단면 ${Object.keys(c.L.rasters).length}개`)),
          h('tr', {}, h('td', {}, '전체 두께'), h('td', {}, `${(c.L.top - c.L.subTop).toFixed(1)} nm (기판 위)`))),
        h('div', { class: 'small muted' }, c.mode === 'rep' ? '가운데 위쪽 그림에서 다른 홀을 클릭하면 대표 홀이 바뀝니다.' : '가운데 위쪽 그림을 클릭하면 그 점이 셀 중심이 됩니다 (단면 그림이 그 점을 지납니다).'),
        C.center ? h('button', { style: 'margin-top:6px', onclick: () => { C.center = null; app.changed('cell'); } }, c.mode === 'rep' ? '가운데 홀로 되돌리기' : '셀 중심 자동으로') : null),
    h('h3', {}, '층 나누기'),
    num('Ns', '래스터 해상도 (셀 한 변 픽셀)', 16, '단면을 몇 픽셀로 나눠 푸리에 계수를 구할지. 차수의 4배 이상 권장'),
    num('minT', '가장 얇은 층 (nm)', 0.5, '경사면을 계단으로 나눌 때 이보다 얇게 자르지 않음'),
    num('splitThr', '나누기 기준 (단면 변화율)', 0.005, '층 위·아래 단면이 이만큼 이상 다르면 반으로 나눔. 작을수록 테이퍼를 촘촘히 근사'),
    num('mergeThr', '합치기 기준', 0.001, '이웃 층의 단면 차이가 이보다 작으면 하나로 합침'),
    num('reuseThr', '같은 단면 재사용 기준', 0.001, '최근 층들 가운데 단면 차이가 이보다 작은 층이 있으면 그 단면을 그대로 씀 (예: ON 적층의 산화막 층끼리). 서로 다른 단면이 줄어 계산이 빨라지고, 같은 층이 반복되면 스펙트럼을 S-행렬 배가로 빠르게 계산. 0이면 끔'),
    h('div', { class: 'small muted' }, '맨 아래 층은 반무한 기판으로 계산합니다. 빛은 위(공기)에서 들어옵니다.'));
}

// The process-pitch lattice and whether it agrees with the one found in the picture.
function pitchLine(app, c, src) {
  const p = c.pitch;
  if (!p) return null;
  if (p.error) return h('div', { class: 'small muted', style: 'margin-top:4px' }, '공정 피치: ' + p.error);
  const desc = p.oneD ? `1D 주기 ${Math.hypot(...p.a1).toFixed(2)} nm` : `a1 (${p.a1.map(v => v.toFixed(2)).join(', ')}), a2 (${p.a2.map(v => v.toFixed(2)).join(', ')}) nm`;
  const agree = c.pitchAgree;
  return h('div', { class: 'small', style: 'margin-top:4px' }, `공정 피치 (${p.steps}개 패턴 단계): ${desc} `,
    agree === true ? h('span', { style: 'color:var(--good-ink)' }, '· 그림 검출과 일치 ✓')
      : agree === false ? h('span', { style: 'color:var(--warn-ink)' }, '· 그림 검출과 다름 — 아래 이어 붙이기 확인을 보고 고르세요 ',
        src !== 'pitch' ? h('button', { style: 'padding:1px 8px', onclick: () => { app.P.cell.latSrc = 'pitch'; app.changed('cell'); } }, '공정 피치로') : null) : null);
}

// Tiling check of the lattice in use: does the drawn structure map onto itself under a1 and a2?
function checkLine(app, c) {
  const k = c.check;
  if (!k) return null;
  const pct = e => (isFinite(e) ? (100 * e).toFixed(2) + ' %' : '확인 불가 (영역이 작음)');
  const mark = (e, i) => (k.off?.[i] ? ` ✗ (약 ${k.off[i].toFixed(2)} nm 어긋남)` : e <= k.tol ? ' ✓' : isFinite(e) ? ' ✗' : '');
  const fixes = k.fix.some(Boolean);
  return h('div', { class: k.ok ? 'small' : 'note', style: 'margin-top:6px' },
    `이어 붙이기 확인 (셀만큼 옮겨 겹친 그림의 불일치): a1 ${pct(k.e[0])}${mark(k.e[0], 0)}`, c.oneD ? '' : ` · a2 ${pct(k.e[1])}${mark(k.e[1], 1)}`,
    k.ok ? '' : h('div', { style: 'margin-top:4px' }, k.e.some(e => e > k.tol) ? '가운데 그림의 빨간 픽셀이 어긋나는 곳입니다. ' : '한 주기에 픽셀보다 작게 어긋나 그림에는 안 보이지만, 여러 주기에 걸쳐 쌓입니다. ',
      fixes ? h('span', {}, '가까운 맞는 값: ', k.fix.map((f, i) => (f ? `a${i + 1} (${f.map(v => v.toFixed(2)).join(', ')})` : null)).filter(Boolean).join(', '), ' ',
        h('button', { style: 'padding:1px 8px', title: '반복 간격을 이 벡터로 직접 지정합니다', onclick: () => {
          const C = app.P.cell; C.latSrc = 'manual'; C.latType = 'vec'; C.v1 = k.fix[0] || c.a1.map(v => +v.toFixed(3)); C.v2 = k.fix[1] || c.a2.map(v => +v.toFixed(3)); app.changed('cell');
        } }, '이 값으로')) : '격자 값을 확인하세요.'));
}

function renderCenter(app) {
  const el = document.getElementById('cCenter'), c = app.cell;
  const props = matPropsPanel(app, loadNK, () => renderCenter(app));
  if (!c) { el.replaceChildren(h('div', { class: 'panel' }, h('div', { class: 'muted' }, app.cellBusy ? '단위셀과 층을 계산하는 중…' : app.cellFailed() || '대기 중')), props); return; }
  const layers = c.L.layers;
  app.ui.cellLayer = Math.min(app.ui.cellLayer ?? 0, layers.length);
  const li = app.ui.cellLayer;
  const zSel = li < layers.length ? (layers[li].z0 + layers[li].z1) / 2 : c.L.subTop - 1;
  el.replaceChildren(
    h('div', { class: 'panel' },
      h('div', { class: 'panel-h' }, h('h2', {}, '위에서 본 층 단면과 단위셀'), h('span', { class: 'sp' }),
        h('span', { class: 'small muted' }, li < layers.length ? `층 ${li + 1} · 표면에서 ${(c.L.top - layers[li].z0).toFixed(1)}–${(c.L.top - layers[li].z1).toFixed(1)} nm` : '기판')),
      h('div', { style: 'display:flex;gap:14px;align-items:flex-start;flex-wrap:wrap' }, topView(app, c, zSel), cellRaster(app, c, li))),
    h('div', { class: 'panel' }, h('div', { class: 'panel-h' }, h('h2', {}, '층 구성 (위 → 아래)'), h('span', { class: 'sp' }),
      h('span', { class: 'small muted' }, '줄을 누르면 위 그림이 그 층으로 바뀝니다. 같은 색 칩 = 같은 단면 (한 번만 계산)')),
      layerTable(app, c)),
    props);
}

function matColor(app, m) { return app.P.materials.find(x => x.id === m)?.color || '#999'; }

function topView(app, c, z) {
  const { W, D } = c;
  const S = 380, sc = S / Math.max(W, D), nx = Math.max(32, Math.round(W * sc)), ny = Math.max(32, Math.round(D * sc));
  const cov = rasterize(slicePolys(c.state, z), [0, 0], [W, 0], [0, D], nx, ny, W, D);
  const cv = h('canvas', { width: nx, height: ny, style: `width:${nx}px;height:${ny}px;cursor:crosshair;border-radius:6px;image-rendering:pixelated` });
  const g = cv.getContext('2d'), img = g.createImageData(nx, ny);
  const bg = [235, 238, 243];
  for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) {
    let col = bg, best = 0.5;
    for (const [m, a] of Object.entries(cov)) { const v = a[j * nx + i]; if (v > best) { best = v; col = hex(matColor(app, m)); } }
    const k = ((ny - 1 - j) * nx + i) * 4;   // y up
    img.data[k] = col[0]; img.data[k + 1] = col[1]; img.data[k + 2] = col[2]; img.data[k + 3] = 255;
  }
  // tiling check on this slice: pixels (away from material boundaries) whose material differs from the pixel one
  // a1 or a2 further: red. A true lattice leaves none (sub-pixel errors are left to the numeric check).
  const id = new Int16Array(nx * ny).fill(-1), mats = Object.keys(cov);
  for (let k = 0; k < nx * ny; k++) { let b = 0.5; mats.forEach((m, mi) => { if (cov[m][k] > b) { b = cov[m][k]; id[k] = mi; } }); }
  const edge = new Uint8Array(nx * ny);
  for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) {
    const v = id[j * nx + i];
    for (let dj = -1; dj <= 1 && !edge[j * nx + i]; dj++) for (let di = -1; di <= 1; di++) {
      const ii = i + di, jj = j + dj;
      if (ii >= 0 && jj >= 0 && ii < nx && jj < ny && id[jj * nx + ii] !== v) { edge[j * nx + i] = 1; break; }
    }
  }
  let bad = 0;
  if (!c.uniform) for (const v of c.oneD ? [c.a1] : [c.a1, c.a2]) {
    const si = Math.round(v[0] * nx / W), sj = Math.round(v[1] * ny / D);
    for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) {
      const k = j * nx + i, i2 = i + si, j2 = j + sj;
      if (edge[k] || i2 < 0 || j2 < 0 || i2 >= nx || j2 >= ny) continue;
      const k2 = j2 * nx + i2;
      if (edge[k2] || id[k2] === id[k]) continue;
      bad++;
      for (const q of [k, k2]) { const ii = q % nx, jj = (q - ii) / nx, o = ((ny - 1 - jj) * nx + ii) * 4; img.data[o] = 230; img.data[o + 1] = 30; img.data[o + 2] = 30; }
    }
  }
  g.putImageData(img, 0, 0);
  // lattice cells (y up)
  const X = x => x * nx / W, Y = y => ny - y * ny / D;
  const cellPath = (o, s) => { g.beginPath(); g.moveTo(X(o[0]), Y(o[1])); g.lineTo(X(o[0] + c.a1[0]), Y(o[1] + c.a1[1])); g.lineTo(X(o[0] + c.a1[0] + c.a2[0]), Y(o[1] + c.a1[1] + c.a2[1])); g.lineTo(X(o[0] + c.a2[0]), Y(o[1] + c.a2[1])); g.closePath(); g.strokeStyle = s; g.stroke(); };
  g.lineWidth = 1;
  if (!c.oneD) for (let i = -4; i <= 4; i++) for (let j = -4; j <= 4; j++) { if (!i && !j) continue; cellPath([c.O[0] + i * c.a1[0] + j * c.a2[0], c.O[1] + i * c.a1[1] + j * c.a2[1]], 'rgba(20,30,50,.25)'); }
  g.lineWidth = 2; cellPath(c.O, '#ffd400');
  g.fillStyle = '#d03b3b'; g.beginPath(); g.arc(X(c.center[0]), Y(c.center[1]), 3.5, 0, 7); g.fill();
  const pick = app.ui.pickLat;
  if (pick) {
    // after A: the centres of the compact features like A (holes, pillars) nearest to it, as targets for B and C
    if (pick.n !== 2 && pick.pts.length && pick.pts.length < 3) {
      pick.cand ??= neighbours(pick.pts[0]);
      g.strokeStyle = '#1c7ed6'; g.lineWidth = 1.5;
      for (const q of pick.cand) { g.beginPath(); g.arc(X(q[0]), Y(q[1]), 6, 0, 7); g.stroke(); }
    }
    g.fillStyle = '#1c7ed6'; g.font = 'bold 12px sans-serif';
    pick.pts.forEach((p, i) => { g.beginPath(); g.arc(X(p[0]), Y(p[1]), 4.5, 0, 7); g.fill(); g.fillText((pick.n === 2 ? '12' : 'ABC')[i], X(p[0]) + 6, Y(p[1]) - 6); });
  }
  // compact features of A's phase: their centres, nearest first (at most 8, A itself left out)
  function neighbours(a) {
    const ia = Math.min(nx - 1, Math.max(0, Math.floor(a[0] / W * nx))), ja = Math.min(ny - 1, Math.max(0, Math.floor(a[1] / D * ny)));
    const ph = id[ja * nx + ia], seen = new Uint8Array(nx * ny), out = [];
    for (let k0 = 0; k0 < nx * ny; k0++) {
      if (seen[k0] || id[k0] !== ph) continue;
      const st = [k0]; seen[k0] = 1;
      let n = 0, sx = 0, sy = 0, edge = false, i0b = nx, i1b = 0, j0b = ny, j1b = 0;
      while (st.length) {
        const k = st.pop(), i = k % nx, j = (k - i) / nx;
        n++; sx += i + 0.5; sy += j + 0.5;
        i0b = Math.min(i0b, i); i1b = Math.max(i1b, i); j0b = Math.min(j0b, j); j1b = Math.max(j1b, j);
        if (i === 0 || j === 0 || i === nx - 1 || j === ny - 1) edge = true;
        for (const k2 of [i > 0 ? k - 1 : -1, i < nx - 1 ? k + 1 : -1, j > 0 ? k - nx : -1, j < ny - 1 ? k + nx : -1]) if (k2 >= 0 && !seen[k2] && id[k2] === ph) { seen[k2] = 1; st.push(k2); }
      }
      if (edge || i1b - i0b > 0.3 * nx || j1b - j0b > 0.3 * ny) continue;
      out.push([sx / n * W / nx, sy / n * D / ny]);
    }
    const px = Math.max(W / nx, D / ny);
    return out.filter(q => Math.hypot(q[0] - a[0], q[1] - a[1]) > 2 * px).sort((p, q) => Math.hypot(p[0] - a[0], p[1] - a[1]) - Math.hypot(q[0] - a[0], q[1] - a[1])).slice(0, 8);
  }
  // a click inside a feature (a region of one material smaller than half the slice) snaps to its centroid
  const snap = (x, y) => {
    const i0 = Math.min(nx - 1, Math.max(0, Math.floor(x / W * nx))), j0 = Math.min(ny - 1, Math.max(0, Math.floor(y / D * ny)));
    const ph = id[j0 * nx + i0], seen = new Uint8Array(nx * ny), st = [j0 * nx + i0];
    let n = 0, sx = 0, sy = 0, edgeHit = false, i0b = nx, i1b = 0, j0b = ny, j1b = 0;
    seen[st[0]] = 1;
    while (st.length) {
      const k = st.pop(), i = k % nx, j = (k - i) / nx;
      n++; sx += i + 0.5; sy += j + 0.5;
      i0b = Math.min(i0b, i); i1b = Math.max(i1b, i); j0b = Math.min(j0b, j); j1b = Math.max(j1b, j);
      if (i === 0 || j === 0 || i === nx - 1 || j === ny - 1) edgeHit = true;
      if (n > 0.5 * nx * ny) return { p: [x, y], snapped: false };
      for (const k2 of [i > 0 ? k - 1 : -1, i < nx - 1 ? k + 1 : -1, j > 0 ? k - nx : -1, j < ny - 1 ? k + nx : -1]) if (k2 >= 0 && !seen[k2] && id[k2] === ph) { seen[k2] = 1; st.push(k2); }
    }
    // only a compact feature (a hole or pillar: small, not cut by the area edge) has a meaningful center; on a line
    // or the surrounding film the raw click is kept and the vectors are refined afterwards
    if (edgeHit || i1b - i0b > 0.3 * nx || j1b - j0b > 0.3 * ny) return { p: [x, y], snapped: false };
    return { p: [sx / n * W / nx, sy / n * D / ny], snapped: true };
  };
  cv.onclick = e => {
    const r = cv.getBoundingClientRect();
    const x = (e.clientX - r.left) / r.width * W, y = (1 - (e.clientY - r.top) / r.height) * D;
    if (pick) {
      // a click on a feature already picked (one that runs on along a line at this height) keeps the raw point
      const sp = snap(x, y), px = Math.max(W / nx, D / ny);
      pick.pts.push(sp.snapped && pick.pts.some(q => Math.hypot(q[0] - sp.p[0], q[1] - sp.p[1]) < 2 * px) ? [x, y] : sp.p);
      if (pick.n === 2 && pick.pts.length === 2) {
        // lines: the spacing across them (the larger of the x and y parts), then the nearest period that tiles
        const [A, B] = pick.pts, dx = Math.abs(B[0] - A[0]), dy = Math.abs(B[1] - A[1]);
        app.ui.pickLat = null;
        if (Math.max(dx, dy) < 2 * px) { alert('두 점이 너무 가깝습니다 — 이웃한 두 라인을 고르세요.'); renderLeft(app); renderCenter(app); return; }
        const v = dx >= dy ? [dx, 0] : [0, dy], k = checkLattice(c.state, W, D, v, dx >= dy ? [0, D] : [-W, 0], true), C = app.P.cell;
        C.latSrc = 'manual'; C.latType = 'line'; C.v1 = (k.fix[0] || v).map(t => +t.toFixed(3));
        app.changed('cell');
        return;
      }
      if (pick.pts.length < 3) { renderLeft(app); renderCenter(app); return; }
      const [A, B, Cc] = pick.pts, v1 = [B[0] - A[0], B[1] - A[1]], v2 = [Cc[0] - A[0], Cc[1] - A[1]];
      app.ui.pickLat = null;
      const tiny = Math.hypot(...v1) < 2 * Math.max(W / nx, D / ny) || Math.hypot(...v2) < 2 * Math.max(W / nx, D / ny);
      if (tiny || Math.abs(v1[0] * v2[1] - v1[1] * v2[0]) < 0.05 * Math.hypot(...v1) * Math.hypot(...v2)) { alert('세 점이 한 줄 위에 있거나 너무 가깝습니다 — 서로 다른 홀 A, B, C를 a1, a2가 다른 방향이 되게 고르세요. 홀이 잘 보이는 층(아래 표)으로 바꾸면 쉽습니다.'); renderLeft(app); renderCenter(app); return; }
      // clicked centroids are good to about a pixel: take the nearest vectors that tile the structure, if any
      const k = checkLattice(c.state, W, D, v1, v2, false), C = app.P.cell;
      C.latSrc = 'manual'; C.latType = 'vec';
      C.v1 = (k.fix[0] || v1).map(v => +v.toFixed(3));
      C.v2 = (k.fix[1] || v2).map(v => +v.toFixed(3));
      app.changed('cell');
      return;
    }
    app.P.cell.center = [+x.toFixed(2), +y.toFixed(2)]; app.changed('cell');
  };
  return h('div', {}, cv, h('div', { class: 'small muted', style: 'margin-top:4px;max-width:380px' }, `영역 ${W.toFixed(0)} × ${D.toFixed(0)} nm · 노란 평행사변형 = 계산하는 단위셀 · 빨간 점 = 셀 중심`,
    bad ? h('span', { style: 'color:var(--bad-ink)' }, ` · 빨간 픽셀 ${bad}개 = 이 층에서 a1·a2만큼 옮겨 겹쳤을 때 어긋나는 곳`) : ' · 이 층은 a1·a2만큼 옮겨도 어긋나는 곳 없음',
    pick ? h('div', { style: 'color:var(--accent, #1c7ed6);font-weight:600' }, `${['기준 홀 A', 'a1 방향 이웃 홀 B', 'a2 방향 이웃 홀 C'][pick.pts.length]}를 클릭하세요 (홀 중심에 붙습니다)`) : null));
}

function cellRaster(app, c, li) {
  const key = li < c.L.layers.length ? c.L.layers[li].key : c.L.substrate;
  const r = c.L.rasters[key];
  if (!r) return null;
  const n = r.nu * r.nv;
  const src = h('canvas', { width: r.nu, height: r.nv });
  const g0 = src.getContext('2d'), img = g0.createImageData(r.nu, r.nv);
  for (let k = 0; k < n; k++) {
    let col = [235, 238, 243], best = 127;
    for (const [m, a] of Object.entries(r.cov)) if (a[k] > best) { best = a[k]; col = hex(matColor(app, m)); }
    const i = k % r.nu, j = (k - i) / r.nu, kk = ((r.nv - 1 - j) * r.nu + i) * 4;
    img.data[kk] = col[0]; img.data[kk + 1] = col[1]; img.data[kk + 2] = col[2]; img.data[kk + 3] = 255;
  }
  g0.putImageData(img, 0, 0);
  // The raster is in fractional (a1, a2) coordinates; the engine pairs it with the real a1, a2. Shown in the cell's
  // real shape: the unit square of the image mapped onto the parallelogram a1 × a2 (y up), fitted into 200 px.
  let cv;
  if (c.oneD) {
    cv = h('canvas', { width: r.nu, height: r.nv, style: 'width:240px;height:24px;image-rendering:pixelated;border-radius:6px;border:1px solid var(--line)' });
    cv.getContext('2d').drawImage(src, 0, 0);
  } else {
    const [a1, a2] = [c.a1, c.a2], xs = [0, a1[0], a2[0], a1[0] + a2[0]], ys = [0, a1[1], a2[1], a1[1] + a2[1]];
    const wx = Math.max(...xs) - Math.min(...xs), wy = Math.max(...ys) - Math.min(...ys), box = 200, pad = 2;
    const s = Math.min(box / wx, box / wy), Wc = Math.ceil(wx * s) + 2 * pad, Hc = Math.ceil(wy * s) + 2 * pad;
    const dpr = window.devicePixelRatio || 1;
    cv = h('canvas', { width: Math.round(Wc * dpr), height: Math.round(Hc * dpr), style: `width:${Wc}px;height:${Hc}px` });
    const g = cv.getContext('2d'), ox = pad - s * Math.min(...xs), oy = pad + s * Math.max(...ys);
    g.imageSmoothingEnabled = false;
    g.setTransform(dpr * s * a1[0] / r.nu, -dpr * s * a1[1] / r.nu, -dpr * s * a2[0] / r.nv, dpr * s * a2[1] / r.nv, dpr * (s * a2[0] + ox), dpr * (-s * a2[1] + oy));
    g.drawImage(src, 0, 0);
  }
  const fr = fractions(r), L1 = Math.hypot(...c.a1), L2 = Math.hypot(...c.a2);
  const ang = Math.acos((c.a1[0] * c.a2[0] + c.a1[1] * c.a2[1]) / (L1 * L2)) * 180 / Math.PI;
  return h('div', {}, h('div', { class: 'small', style: 'margin-bottom:4px' }, '엔진에 보내는 단위셀 래스터'), cv,
    h('div', { class: 'small muted', style: 'margin-top:4px;max-width:220px' }, c.oneD
      ? `${r.nu} 픽셀 (a1 방향 분수 좌표)`
      : `실제 셀 모양으로 표시 · a1 ${L1.toFixed(1)} nm, a2 ${L2.toFixed(1)} nm, 사잇각 ${ang.toFixed(1)}° · 엔진에는 a1, a2 방향 분수 좌표 ${r.nu}×${r.nv} 픽셀과 실제 a1, a2가 함께 갑니다`),
    h('div', { class: 'small', style: 'margin-top:4px' }, ...Object.entries(fr).map(([m, f]) => h('div', {}, h('span', { class: 'sw', style: `background:${matColor(app, m)}` }), ` ${app.P.materials.find(x => x.id === m)?.name || m} ${(100 * f).toFixed(1)}%`))));
}

function layerTable(app, c) {
  const keys = [...new Set([...c.L.layers.map(L => L.key), c.L.substrate])];
  const hue = k => `hsl(${(keys.indexOf(k) * 137.5) % 360} 60% 60%)`;
  const name = m => app.P.materials.find(x => x.id === m)?.name || m;
  const rows = c.L.layers.map((L, i) => {
    const fr = fractions(c.L.rasters[L.key]);
    const uni = Object.values(fr).some(f => f > 0.999);
    return h('tr', { class: app.ui.cellLayer === i ? 'sel' : '', style: 'cursor:pointer', onclick: () => { app.ui.cellLayer = i; renderCenter(app); } },
      h('td', { class: 'mono' }, i + 1), h('td', { class: 'mono' }, (c.L.top - L.z0).toFixed(1)), h('td', { class: 'mono' }, L.d.toFixed(2)),
      h('td', {}, h('span', { class: 'sw', style: `background:${hue(L.key)}`, title: L.key })),
      h('td', {}, uni ? '균일' : '패턴'),
      h('td', { class: 'small' }, fracBar(app, fr), ' ', Object.entries(fr).filter(([, f]) => f > 0.005).map(([m, f]) => `${name(m)} ${(100 * f).toFixed(0)}%`).join(' · ')));
  });
  const fr = fractions(c.L.rasters[c.L.substrate]);
  rows.push(h('tr', { class: app.ui.cellLayer === c.L.layers.length ? 'sel' : '', style: 'cursor:pointer', onclick: () => { app.ui.cellLayer = c.L.layers.length; renderCenter(app); } },
    h('td', {}, '기판'), h('td', { class: 'mono' }, (c.L.top - c.L.subTop).toFixed(1)), h('td', {}, '∞'), h('td', {}, h('span', { class: 'sw', style: `background:${hue(c.L.substrate)}` })), h('td', {}, '반무한'),
    h('td', { class: 'small' }, fracBar(app, fr), ' ', Object.entries(fr).map(([m, f]) => `${name(m)} ${(100 * f).toFixed(0)}%`).join(' · '))));
  return h('div', { style: 'max-height:340px;overflow:auto' }, h('table', { class: 'tbl' },
    h('thead', {}, h('tr', {}, h('th', {}, '#'), h('th', {}, '깊이 (nm)'), h('th', {}, '두께'), h('th', {}, '단면'), h('th', {}, ''), h('th', {}, '재료 비율'))),
    h('tbody', {}, ...rows)));
}

function fracBar(app, fr) {
  const bar = h('span', { class: 'fbar' });
  let rest = 1;
  for (const [m, f] of Object.entries(fr)) { bar.append(h('i', { style: `width:${100 * f}%;background:${matColor(app, m)}` })); rest -= f; }
  return bar;
}

// Two optical materials mixed at a volume fraction f of A (Bruggeman effective medium: sum of
// f_i (eps_i - eps) / (eps_i + 2 eps) = 0), as a table like a measured one, e.g. partly crystallized silicon
// (a-Si + poly-Si) or an alloy. eps = (b + sqrt(b^2 + 8 eA eB)) / 4 with b = (3f - 1) eA + (2 - 3f) eB, the root
// with Im(eps) >= 0.
const cx = { add: (a, b) => [a[0] + b[0], a[1] + b[1]], mul: (a, b) => [a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]], sc: (a, s) => [a[0] * s, a[1] * s],
  sqrt: a => { const r = Math.hypot(a[0], a[1]), re = Math.sqrt((r + a[0]) / 2), im = Math.sign(a[1] || 1) * Math.sqrt(Math.max(0, (r - a[0]) / 2)); return [re, im]; } };
export function mixNK(optA, optB, f, step = 2) {
  const lam = [], n = [], k = [];
  for (let l = LAM_MIN; l <= LAM_MAX + 1e-9; l += step) {
    const [na, ka] = nkAt(optA, l), [nb, kb] = nkAt(optB, l);
    const eA = cx.mul([na, ka], [na, ka]), eB = cx.mul([nb, kb], [nb, kb]);
    const b = cx.add(cx.sc(eA, 3 * f - 1), cx.sc(eB, 2 - 3 * f));
    const s = cx.sqrt(cx.add(cx.mul(b, b), cx.sc(cx.mul(eA, eB), 8)));
    let e = cx.sc(cx.add(b, s), 0.25);
    if (e[1] < -1e-9) e = cx.sc(cx.add(b, cx.sc(s, -1)), 0.25);
    const nk = cx.sqrt(e);
    lam.push(+l.toFixed(2)); n.push(nk[0]); k.push(Math.abs(nk[1]));
  }
  return { lam, n, k };
}

function mixPanel(app) {
  const P = app.P, v = app.ui.mix ??= { a: 'asi', b: 'psi', f: 50, name: '' };
  const customs = Object.entries(P.customNK || {});
  const opts = sel => [h('optgroup', { label: '문헌값' }, ...Object.entries(OPT_MATS).map(([k, o]) => h('option', { value: k, selected: sel === k }, o.name))),
    customs.length ? h('optgroup', { label: '측정값·섞은 재료' }, ...customs.map(([id, c]) => h('option', { value: 'custom:' + id, selected: sel === 'custom:' + id }, c.name))) : null];
  const label = id => (isCustom(id) ? customOf(id)?.name : OPT_MATS[id]?.name) || id;
  const make = () => {
    const f = Math.min(100, Math.max(0, +v.f)) / 100;
    if (v.a === v.b) { app.tray.error('서로 다른 두 재료를 고르세요'); return; }
    try {
      const t = mixNK(v.a, v.b, f);
      const id = uid(), name = v.name || `${label(v.a)} ${Math.round(100 * f)}% + ${label(v.b)} ${Math.round(100 * (1 - f))}%`;
      P.customNK[id] = { name, src: `섞은 재료 (Bruggeman 유효 매질): ${label(v.a)} ${Math.round(100 * f)}% + ${label(v.b)} ${Math.round(100 * (1 - f))}%`, lam: t.lam, n: t.n, k: t.k, mix: { a: v.a, b: v.b, f } };
      app.tray.done(`섞은 재료 만듦: ${name} — 위 재료 목록에서 고를 수 있습니다`);
      v.name = '';
      app.changed('calc');
    } catch (e) { app.tray.error('섞은 재료를 만들지 못했습니다: ' + e.message); }
  };
  return [h('h3', { style: 'margin-top:14px' }, '섞은 재료 만들기'),
    h('div', { class: 'small muted', style: 'margin-bottom:6px' }, '두 재료를 부피 비율로 섞은 n, k를 만듭니다 (Bruggeman 유효 매질). 예: 결정화가 일부만 된 채널 = a-Si와 poly-Si를 결정화 비율로 섞음. 만든 재료는 측정값처럼 재료 목록에 나오고 프로젝트에 저장됩니다.'),
    h('div', { class: 'pair' }, h('div', { class: 'field' }, h('label', {}, '재료 A'), h('select', { onchange: e => { v.a = e.target.value; app.renderStage(); } }, ...opts(v.a))),
      h('div', { class: 'field' }, h('label', {}, '재료 B'), h('select', { onchange: e => { v.b = e.target.value; app.renderStage(); } }, ...opts(v.b)))),
    h('div', { class: 'pair' }, h('div', { class: 'field' }, h('label', { title: '섞은 재료에서 A가 차지하는 부피 비율' }, `A의 비율 (%) — B는 ${100 - (+v.f || 0)}%`),
      h('input', { type: 'number', min: 0, max: 100, step: 5, value: v.f, onchange: e => { v.f = +e.target.value; app.renderStage(); } })),
      h('div', { class: 'field' }, h('label', {}, '이름 (선택)'), h('input', { type: 'text', value: v.name, placeholder: '비우면 자동', onchange: e => { v.name = e.target.value; } }))),
    h('button', { class: 'ghost', onclick: make }, '섞은 재료 만들기')];
}

// Reads a measured n, k file and stores it in the project; resolves with the new table id (or null).
function loadNK(app) {
  return new Promise(resolve => {
    const inp = h('input', { type: 'file', accept: '.csv,.txt,.tsv,.dat,.nk', style: 'display:none' });
    inp.onchange = async () => {
      const f = inp.files[0]; inp.remove();
      if (!f) return resolve(null);
      try {
        const t = parseNK(await f.text());
        const id = uid();
        app.P.customNK[id] = { name: f.name.replace(/\.[^.]+$/, ''), src: f.name, lam: t.lam, n: t.n, k: t.k };
        app.tray.done(`측정 n, k 불러옴: ${f.name} · ${t.lam.length}점 · ${t.lam[0].toFixed(0)}–${t.lam[t.lam.length - 1].toFixed(0)} nm${t.notes.length ? ' · ' + t.notes.join(', ') : ''}`);
        resolve(id);
      } catch (e) { app.tray.error(`n, k 파일을 읽지 못했습니다: ${e.message}`); resolve(null); }
    };
    document.body.append(inp); inp.click();
  });
}

function renderRight(app) {
  const P = app.P, el = document.getElementById('cRight'), map = app.matMap();
  const lam = P.calc.lam;
  const used = app.neededMats() || new Set(P.materials.map(m => m.id));
  const HOW = { user: '직접 선택', name: '이름으로 자동 연결', id: 'ID로 자동 연결' };
  const customs = Object.entries(P.customNK || {});
  const choose = async (m, v) => {
    if (v === '__load') { const id = await loadNK(app); if (id) P.matMap[m.id] = 'custom:' + id; }
    else P.matMap[m.id] = v || undefined;
    app.changed('calc');
  };
  el.replaceChildren(
    h('h2', {}, '광학 재료'),
    h('div', { class: 'small muted', style: 'margin-bottom:8px' }, `구조 재료마다 n, k 데이터를 고릅니다 (${LAM_MIN}–${LAM_MAX} nm, refractiveindex.info, 또는 측정값 CSV). 값은 λ = ${lam} nm.`),
    ...P.materials.filter(m => used.has(m.id)).map(m => {
      const opt = map[m.id], cus = isCustom(opt) ? customOf(opt) : null, src = materialSource(P, m);
      let info = '광학 재료를 고르세요', warn = null;
      if (opt) {
        const [n, k] = nkAt(opt, lam);
        info = `n ${n.toFixed(3)} · k ${k.toFixed(3)}${k > 1e-4 ? ` · 침투 깊이 ${(lam / (4 * Math.PI * k)).toFixed(k > 0.05 ? 1 : 0)} nm` : ' · 투명'}`;
        if (extrapolated(opt, lam)) warn = cus ? `측정 범위(${cus.lam[0].toFixed(0)}–${cus.lam[cus.lam.length - 1].toFixed(0)} nm) 밖이라 끝값으로 고정한 값입니다` : `이 파장은 데이터가 없어 외삽한 값입니다 — ${OPT_MATS[opt].note}`;
      }
      return h('div', { class: 'matrow' },
        h('div', { style: 'display:flex;gap:6px;align-items:center' }, h('span', { class: 'sw', style: `background:${m.color}` }), h('b', { style: 'flex:1' }, m.name),
          h('select', { style: 'max-width:170px', onchange: e => choose(m, e.target.value) },
            h('option', { value: '' }, '—'),
            h('optgroup', { label: '문헌값 (refractiveindex.info)' }, ...Object.entries(OPT_MATS).map(([k, v]) => h('option', { value: k, selected: opt === k }, v.name))),
            h('optgroup', { label: '측정값 (CSV)' }, ...customs.map(([id, c]) => h('option', { value: 'custom:' + id, selected: opt === 'custom:' + id }, c.name)),
              h('option', { value: '__load' }, '+ CSV 파일 불러오기…')))),
        h('div', { class: 'small ' + (opt ? 'muted' : 'err') }, info),
        opt ? h('div', { class: 'small muted' }, `연결: ${HOW[src.how]}${src.how === 'id' ? ` (재료 ID ${m.id})` : ''}`) : null,
        src.doubt ? h('div', { class: 'small', style: 'color:var(--warn-ink);display:flex;gap:6px;align-items:center;flex-wrap:wrap' },
          h('span', { style: 'flex:1;min-width:150px' }, `재료 이름 "${m.name}"만으로는 ${optName(opt)} 연결이 맞는지 확실하지 않습니다${src.doubt.guess ? ` (이름으로는 ${optName(src.doubt.guess)}에 가까움)` : ''}. 다르면 위 목록에서 고르세요.`),
          h('button', { class: 'ghost small', title: `${optName(opt)}이 맞습니다. 이 경고를 끕니다`, onclick: () => { (P.matConfirmed ??= {})[m.id] = opt; app.changed('calc'); } }, '맞음')) : null,
        warn ? h('div', { class: 'small', style: 'color:var(--warn-ink)' }, warn) : null,
        opt && !cus && OPT_MATS[opt]?.note && !warn ? h('div', { class: 'small muted' }, OPT_MATS[opt].note) : null,
        opt ? h('div', { class: 'small muted', style: 'font-size:11px' }, cus ? `측정값 · ${cus.src} · ${cus.lam.length}점 · ${cus.lam[0].toFixed(0)}–${cus.lam[cus.lam.length - 1].toFixed(0)} nm` : OPT_MATS[opt]?.src) : null);
    }),
    h('h3', { style: 'margin-top:14px' }, '측정 n, k 데이터'),
    h('div', { class: 'small muted', style: 'margin-bottom:6px' }, 'CSV/텍스트: 열 = 파장, n, k (k 없으면 0). 머리줄은 건너뜀. 파장 nm (값이 모두 50보다 작으면 µm, 머리줄에 eV가 있으면 eV로 보고 바꿈). 머리줄에 e1/eps가 있으면 ε1, ε2 열로 보고 n, k로 바꿈. 측정 범위 밖은 끝값으로 고정. 프로젝트 파일에 함께 저장됩니다.'),
    ...customs.map(([id, c]) => {
      const users = P.materials.filter(m => map[m.id] === 'custom:' + id).map(m => m.name);
      return h('div', { class: 'matrow', style: 'display:flex;gap:6px;align-items:center' },
        h('input', { type: 'text', value: c.name, style: 'flex:1', title: '이름', onchange: e => { c.name = e.target.value || c.name; app.changed('calc'); } }),
        h('span', { class: 'small muted' }, `${c.lam[0].toFixed(0)}–${c.lam[c.lam.length - 1].toFixed(0)} nm · ${users.length ? users.join(', ') : '안 씀'}`),
        h('button', { class: 'ghost small', title: '이 측정 데이터 삭제 (쓰던 재료는 문헌값으로 돌아감)', onclick: () => {
          if (!confirm(`'${c.name}' 측정 데이터를 지울까요?`)) return;
          delete P.customNK[id]; for (const [k, v] of Object.entries(P.matMap)) if (v === 'custom:' + id) delete P.matMap[k]; app.changed('calc');
        } }, '삭제'));
    }),
    h('button', { class: 'ghost', style: 'margin-top:4px', onclick: async () => { if (await loadNK(app)) app.changed('calc'); } }, '+ CSV 파일 불러오기'),
    ...mixPanel(app));
}
