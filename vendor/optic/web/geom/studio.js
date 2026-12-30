// Process-step geometry engine, copied from Cell Stack Studio (cell-stack-studio.html @ 6d9b5a8, branch ver2: expressions,
// defaults, templates, fields and the Manifold engine through updateBounds, plus CONDUCTORS; fmt as of 1cdcf9c;
// profileCS margin as of 0b2530a; liners on side-etched walls as of f775400, whose area-edge fix is growth and wrapCS here;
// booleans in height pieces, shapeLevels and realTop as of a4c3762).
// Keep the step semantics identical so Studio projects build the same structure here. Local changes are marked
// "OIS:" (optics-inspect-sim) and "AOS:" (array-optics-sim).
// To update: regenerate from the new Studio file and re-apply the OIS: changes.
// Trailing zeros are dropped only after a decimal point (400 stays 400, 2.50 becomes 2.5).
const fmt = v => (Math.abs(v) >= 100 ? v.toFixed(0) : Math.abs(v) >= 10 ? v.toFixed(1) : v.toFixed(2)).replace(/\.(\d*?)0+$/, (_, d) => d ? '.' + d : '') || '0';
const uid = () => Math.random().toString(36).slice(2, 9);
const mod = (a, n) => ((a % n) + n) % n;

const MATH = { sin: Math.sin, cos: Math.cos, tan: Math.tan, atan: Math.atan, atan2: Math.atan2, sqrt: Math.sqrt, abs: Math.abs,
  min: Math.min, max: Math.max, round: Math.round, floor: Math.floor, ceil: Math.ceil, pow: Math.pow, PI: Math.PI };
const MATH_K = Object.keys(MATH), MATH_V = Object.values(MATH);
const fnCache = new Map();
function ev(expr, env) {
  if (typeof expr === 'number') return expr;
  const s = String(expr ?? '').trim();
  if (!s) throw new Error('값이 비어 있습니다');
  if (!/^[\w\s.+\-*/()%,]*$/.test(s)) throw new Error('수식에 쓸 수 없는 문자가 있습니다');
  const names = Object.keys(env).filter(n => !(n in MATH));
  const key = names.join(',') + '|' + s;
  let fn = fnCache.get(key);
  if (!fn) {
    try { fn = new Function(...names, ...MATH_K, `"use strict";return (${s});`); }
    catch { throw new Error('수식 문법 오류: ' + s); }
    fnCache.set(key, fn);
  }
  let v;
  try { v = fn(...names.map(n => env[n]), ...MATH_V); }
  catch (e) { throw new Error(e instanceof ReferenceError ? '알 수 없는 이름: ' + e.message.split(' ')[0] : e.message); }
  if (typeof v !== 'number' || !isFinite(v)) throw new Error('결과가 숫자가 아닙니다');
  return v;
}
function varEnv(proj) {
  const env = {}, errs = {};
  for (const v of proj.vars) {
    if (!/^[A-Za-z_]\w*$/.test(v.n)) { errs[v.id] = '이름은 영문/숫자/_ 만 가능'; continue; }
    try { env[v.n] = ev(v.v, env); } catch (e) { errs[v.id] = e.message; env[v.n] = 0; }
  }
  return { env, errs };
}

/* ================= Templates ================= */
const DEFAULTS = {
  substrate: { mat: 'si', t: '300' },
  deposit: { mat: 'ox', t: '20' },
  stack: { n: '8', m1: 'ox', t1: '25', m2: 'sin', t2: '30', m3: '', t3: '10', cap: false },
  etch: { mask: 'lines', dir: 'y', pitch: '40', w: '20', off: '0', list: '0, 0, 20, 20', cr: '0', pX: '40', pY: '40', offX: '20', offY: '20', shift: '0',
    r: '10', len: '0', ang: '0', depth: '50', taper: '0', bow: '0', rb: '0', mats: [] },
  liner: { mat: 'ox', t: '5', mode: 'in' },
  lateral: { ref: 'pattern', d: '10', mats: [], side: true, fillMat: '' },
  etchback: { t: '5', mats: [] },
  fill: { mat: 'ox', to: 'top', keepOpen: false },
  cmp: { to: 'top-10' },
  coat: { mat: 'ox', t: '5', mats: [], zmin: 'bottom' },
  place: { mat: 'w', shape: 'cyl', pX: '0', pY: '0', offX: 'W/2', offY: 'D/2', shift: '0', sx: '20', sy: '20', ang: '0',
    r: '10', rin: '5', z0: 'top', h: '50', over: true },
  flip: { axis: 'x' },
};
const TYPE_INFO = {
  substrate: { label: '기판', desc: '바닥 기판 블록을 만듭니다.' },
  deposit: { label: '평탄 증착', desc: '현재 최상단 위에 평평한 막을 올립니다.' },
  stack: { label: '반복 적층', desc: '2~3종류의 막을 정한 순서대로 여러 번 반복해 평평하게 쌓습니다 (3D NAND ON 스택, SiO₂/Si, Si/SiGe 초격자 등). "맨 위에 막 1을 한 번 더"를 켜면 위·아래가 같은 막으로 끝납니다 (예: O-N-O-…-N-O).' },
  etch: { label: '패턴 식각', desc: '마스크 모양(라인·홀·아일랜드·전면)대로 깎습니다. 테이퍼·보잉·바닥 라운딩으로 곡면을 줄 수 있습니다.' },
  liner: { label: '라이너', desc: '직전 패턴 식각의 측벽·바닥을 따라 일정 두께로 막을 입힙니다. 측벽만 남기면 스페이서가 됩니다.' },
  lateral: { label: '측면 식각', desc: '선택한 재료만 등방성으로 일정 거리만큼 깎습니다. 기준 "직전 패턴 측벽": 패턴 식각 직후의 측벽에서 깎아 들어갑니다 (SiGe 측면 리세스, 질화막 풀백, 언더컷). 기준 "노출된 표면": 지금 빈 공간과 맞닿은 면에서 깎습니다 (wet 트림, 코팅막·튀어나온 막을 두께만큼 깎기, 측벽 물질 제거). 다른 재료로 덮인 부분은 깎이지 않지만, 노출된 부분과 이어져 있으면 함께 깎일 수 있습니다. 깎은 자리를 다른 재료로 바로 채울 수도 있습니다 (내부 스페이서 등).' },
  etchback: { label: '이방성 에치백', desc: '위쪽으로 드러난 면에서 아래 방향으로만 일정 두께를 걷어냅니다 (건식 에치백). 측벽은 그대로 남으므로 3D 코팅 뒤에 쓰면 스페이서가 되고, 윗면·트렌치 바닥의 막만 걷어낼 수 있습니다.' },
  fill: { label: '매립', desc: '지정 높이까지 비어 있는 공간을 모두 채웁니다. "직전 패턴 식각 자리는 비워 두기"를 켜면 슬릿·홀은 남기고 옆으로 파인 빈 곳만 채웁니다.' },
  cmp: { label: 'CMP', desc: '지정 높이 위를 모두 잘라 평탄화합니다.' },
  coat: { label: '3D 코팅', desc: '선택한 재료의 노출된 표면을 3D로 감싸는 컨포멀 막 (ALD, 에피 등). 복잡하고 큰 구조에서는 계산이 오래 걸립니다. 패턴을 따라가는 막은 라이너가 훨씬 빠릅니다.' },
  place: { label: '형상 배치', desc: '박스·원기둥·튜브를 직접 놓습니다. 피치를 주면 배열됩니다.' },
  flip: { label: '웨이퍼 뒤집기', desc: '구조 전체를 180° 뒤집습니다. 원래 바닥(기판) 쪽이 위로 오므로, 이어서 기판 연삭(CMP)·후면 식각·후면 배선 같은 후면 공정을 쌓을 수 있습니다. 직전 패턴 정보는 초기화되므로 뒤집은 뒤 라이너·측면 식각을 쓰려면 패턴 식각을 먼저 해야 합니다.' },
};
const MAT_LIB = {
  si: { name: 'Si', color: '#9ea8b6' }, ox: { name: 'SiO₂', color: '#8fd0f2' }, sin: { name: 'SiN', color: '#8fc68b' },
  gox: { name: '게이트 산화막', color: '#f2c94c' }, tin: { name: 'TiN', color: '#ec9b97', metal: true },
  w: { name: 'W', color: '#5d6878', metal: true }, poly: { name: 'Poly-Si', color: '#e8925a' },
  mold: { name: '몰드 산화막', color: '#e4ebf2' }, hk: { name: 'ZrO₂ (High-k)', color: '#9a7fd6' },
  be: { name: 'TiN 하부전극', color: '#d8645f', metal: true }, te: { name: 'TiN 상부전극', color: '#f5bdb8', metal: true },
  sige: { name: 'SiGe', color: '#c0622a' },
  epi: { name: 'S/D 에피', color: '#e7a7c5' }, co: { name: 'Co', color: '#4f86a8', metal: true },
  sacn: { name: '희생 SiN', color: '#bfe0b9' }, ctn: { name: '전하 트랩 SiN', color: '#3f9e6a' },
  ild: { name: '계단 ILD 산화막', color: '#c9e9fa' },
  // AOS: metals added for array-optics-sim
  cu: { name: 'Cu', color: '#c8753a', metal: true }, ni: { name: 'Ni', color: '#a7a08f', metal: true },
  asi: { name: 'a-Si (비정질 실리콘)', color: '#b5603a' },
  // AOS: carbon (amorphous carbon hard mask, ACL); same id and name as SEM_Simulator, so projects carry it between tools
  c: { name: 'C (비정질 탄소 · ACL)', color: '#4a4a4a' },
};
// Earlier default colors, so projects saved before the palette change pick up the new ones.
const OLD_COLORS = { ox: '#c6dcef', tin: '#9b82d3', hk: '#e05a72', be: '#7458c2', te: '#c5b5ee', sige: '#d9ae4f', ild: '#dbe7f3' };
const mats = (...ids) => ids.map(id => ({ id, ...MAT_LIB[id], visible: true, ghost: false }));
const vars = list => list.map(([n, v]) => ({ id: uid(), n, v: String(v) }));
const TEMPLATES = {
  dram: () => ({
    name: 'DRAM 6F² 셀 어레이', W: '2*F*NX', D: '3*F*NY',
    vars: vars([['F', 20], ['NX', 8], ['NY', 4], ['SUB', 330], ['STI_D', 220], ['ACT_W', '0.8*F'], ['WL_D', 150], ['WL_REC', 90],
      ['ILD', 15], ['BL_M', 30], ['BL_HM', 40], ['SP', 6], ['LP_T', 25], ['ES', 15], ['MOLD', 380], ['SUP', 15], ['CAP_R', 16], ['BE', 7], ['HK', 6]]),
    materials: mats('si', 'ox', 'sin', 'gox', 'tin', 'w', 'poly', 'mold', 'hk', 'be', 'te', 'sige').map(m => (m.id === 'te' || m.id === 'sige' ? { ...m, ghost: true } : m)),
    view: { secAxis: 'y', secPos: '1.5*F', cut: 'corner', cutF: 0.5 },
    steps: [
      { type: 'substrate', name: 'Si 기판', mat: 'si', t: 'SUB' },
      { type: 'etch', name: 'Active 패턴 · STI 트렌치', mask: 'islands', pX: '4*F', pY: '3*F', offX: 'F', offY: '0', shift: '2*F', len: '5*F', w: 'ACT_W', ang: 'atan2(3,4)*180/PI', depth: 'STI_D', taper: '0' },
      { type: 'liner', name: 'STI 측벽 산화', mat: 'ox', t: '3' },
      { type: 'liner', name: 'STI 질화막 라이너', mat: 'sin', t: '4' },
      { type: 'fill', name: 'STI 산화막 매립', mat: 'ox', to: 'top' },
      { type: 'etch', name: 'WL 트렌치 식각', mask: 'lines', dir: 'y', pitch: '2*F', w: 'F', off: '0', depth: 'WL_D', taper: '2', rb: 'F/2' },
      { type: 'liner', name: '게이트 산화막', mat: 'gox', t: '4' },
      { type: 'liner', name: 'WL TiN 배리어', mat: 'tin', t: '3' },
      { type: 'fill', name: 'WL 텅스텐 매립', mat: 'w', to: 'top-WL_REC' },
      { type: 'etch', name: 'TiN 리세스', mask: 'blanket', depth: 'WL_REC', mats: ['tin'] },
      { type: 'fill', name: 'WL 질화막 캡', mat: 'sin', to: 'top' },
      { type: 'deposit', name: '층간 산화막', mat: 'ox', t: 'ILD' },
      { type: 'etch', name: 'BL 컨택 홀', mask: 'holes', pX: '4*F', pY: '3*F', offX: 'F', offY: '0', shift: '2*F', r: 'F/2', depth: 'ILD+20', taper: '3', rb: '4' },
      { type: 'fill', name: 'BL 컨택 폴리', mat: 'poly', to: 'top' },
      { type: 'deposit', name: 'BL 배리어 TiN', mat: 'tin', t: '5' },
      { type: 'deposit', name: 'BL 텅스텐', mat: 'w', t: 'BL_M' },
      { type: 'deposit', name: 'BL 하드마스크 SiN', mat: 'sin', t: 'BL_HM' },
      { type: 'etch', name: 'BL 패턴 식각', mask: 'lines', dir: 'x', pitch: '3*F', w: '2*F', off: '1.5*F', depth: '5+BL_M+BL_HM', taper: '2' },
      { type: 'liner', name: 'BL 스페이서', mat: 'sin', t: 'SP', mode: 'sw' },
      { type: 'fill', name: 'BL 사이 산화막 매립', mat: 'ox', to: 'top' },
      { type: 'etch', name: '스토리지 노드 컨택 홀', mask: 'holes', pX: '2*F', pY: '3*F', offX: 'F', offY: '1.5*F', shift: '0', r: '0.45*F', depth: 'top+15', taper: '2', rb: '4' },
      { type: 'fill', name: 'SNC 폴리 매립', mat: 'poly', to: 'top' },
      { type: 'deposit', name: '랜딩패드 W', mat: 'w', t: 'LP_T' },
      { type: 'etch', name: '랜딩패드 분리', mask: 'islands', pX: '2*F', pY: '3*F', offX: 'F/2', offY: '1.5*F', shift: 'F', len: '0', w: '1.6*F', ang: '0', depth: 'LP_T', taper: '4' },
      { type: 'fill', name: '랜딩패드 사이 SiN', mat: 'sin', to: 'top' },
      { type: 'deposit', name: '식각 정지막 SiN', mat: 'sin', t: 'ES' },
      { type: 'deposit', name: '몰드 산화막', mat: 'mold', t: 'MOLD' },
      { type: 'deposit', name: '서포터 SiN', mat: 'sin', t: 'SUP' },
      { type: 'etch', name: '커패시터 홀 식각', mask: 'holes', pX: '2*F', pY: '3*F', offX: 'F/2', offY: '1.5*F', shift: 'F', r: 'CAP_R', depth: 'SUP+MOLD+ES+4', taper: '0.5', bow: '2', rb: '6' },
      { type: 'liner', name: '하부전극 TiN', mat: 'be', t: 'BE' },
      { type: 'etch', name: '몰드 제거 (딥아웃)', mask: 'blanket', depth: 'top-bottom', mats: ['mold'] },
      { type: 'liner', name: '유전막 ZrO₂ (양면)', mat: 'hk', t: 'HK', mode: 'both' },
      { type: 'fill', name: '상부전극 TiN', mat: 'te', to: 'top+15' },
      { type: 'deposit', name: '플레이트 SiGe', mat: 'sige', t: '30' },
    ],
  }),
  finfet: () => ({
    name: 'FinFET', W: 'GP*NG', D: 'FP*NF',
    vars: vars([['GP', 54], ['GL', 16], ['FP', 42], ['FW', 8], ['FH', 50], ['NG', 5], ['NF', 6]]),
    materials: (() => { const m = mats('si', 'ox', 'sin', 'hk', 'tin', 'poly', 'sige'); m[3].name = 'HfO₂ (High-k)'; m[6].name = 'SiGe 에피'; return m; })(),
    view: { secAxis: 'x', secPos: 'GP/2', cut: 'corner', cutF: 0.45 },
    steps: [
      { type: 'substrate', name: 'Si 기판', mat: 'si', t: '150' },
      { type: 'etch', name: 'Fin 패턴 식각', mask: 'lines', dir: 'x', pitch: 'FP', w: 'FP-FW', off: '0', depth: 'FH+50', taper: '3', rb: '6' },
      { type: 'liner', name: 'STI 라이너', mat: 'ox', t: '2' },
      { type: 'fill', name: 'STI 매립', mat: 'ox', to: 'top' },
      { type: 'etch', name: 'STI 리세스 (Fin 노출)', mask: 'blanket', depth: 'FH', mats: ['ox'] },
      { type: 'coat', name: 'HfO₂ 게이트 절연막', mat: 'hk', t: '2', mats: ['si'], zmin: '-FH-4' },
      { type: 'coat', name: 'TiN 일함수 금속', mat: 'tin', t: '3', mats: ['hk'], zmin: '-FH-4' },
      { type: 'fill', name: '게이트 폴리 매립', mat: 'poly', to: 'top+40' },
      { type: 'etch', name: '게이트 패턴 식각', mask: 'lines', dir: 'y', pitch: 'GP', w: 'GP-GL', off: '0', depth: 'top+FH', taper: '1', mats: ['poly', 'tin', 'hk'] },
      { type: 'liner', name: '게이트 스페이서', mat: 'sin', t: '6', mode: 'sw' },
      { type: 'coat', name: 'S/D SiGe 에피', mat: 'sige', t: '7', mats: ['si'], zmin: '-FH' },
      { type: 'fill', name: 'ILD 매립', mat: 'ox', to: 'top' },
    ],
  }),
  nand: () => {
    const steps = [{ type: 'substrate', name: 'Si 기판', mat: 'si', t: '150' }, { type: 'deposit', name: '하부 산화막', mat: 'ox', t: 'TOX_B' }];
    for (let k = 1; k <= 8; k++) steps.push(
      { type: 'deposit', name: `희생 SiN ${k}`, mat: 'sacn', t: 'TSN' },
      { type: 'deposit', name: `층간 산화막 ${k}`, mat: 'ox', t: 'TOX' });
    for (let k = 1; k <= 7; k++) steps.push({ type: 'etch', name: `계단 식각 ${k}`, mask: 'rects', pX: '0', pY: '0', offX: '0', offY: '0', shift: '0', cr: '0',
      list: `-10, -10, ${8 - k}*STEP, D+10`, depth: `${k}*PAIR` });
    steps.push(
      { type: 'fill', name: '계단 영역 ILD 매립', mat: 'ild', to: 'top' },
      { type: 'etch', name: '채널 홀 식각', mask: 'holes', pX: 'PX', pY: 'PY', offX: 'PX/2', offY: '0', shift: 'PX/2', r: 'R', depth: 'top+20', taper: '1', bow: '4', rb: '20' },
      { type: 'liner', name: '블로킹 산화막', mat: 'hk', t: '6' },
      { type: 'liner', name: '전하 트랩 SiN', mat: 'ctn', t: '6' },
      { type: 'liner', name: '터널 산화막', mat: 'gox', t: '5' },
      { type: 'liner', name: '채널 폴리실리콘', mat: 'poly', t: '8' },
      { type: 'fill', name: '코어 산화막', mat: 'ox', to: 'top-30' },
      { type: 'fill', name: '채널 플러그 폴리', mat: 'poly', to: 'top' },
      { type: 'etch', name: '슬릿 (블록 분리) 식각', mask: 'lines', dir: 'x', pitch: '2*D', w: 'SW', off: 'D', depth: 'top+10', taper: '0.5' },
      { type: 'etch', name: '희생 SiN 제거', mask: 'blanket', depth: 'top-bottom', mats: ['sacn'] },
      { type: 'fill', name: '워드라인 W 매립', mat: 'w', to: 'top' },
      { type: 'etch', name: '슬릿 W 제거·리세스', mask: 'lines', dir: 'x', pitch: '2*D', w: 'SW+2*REC', off: 'D', depth: 'top+10', mats: ['w'] },
      { type: 'liner', name: '슬릿 측벽 산화막', mat: 'ox', t: 'REC+5', mode: 'sw' },
      { type: 'fill', name: '공통 소스 라인 (CSL)', mat: 'w', to: 'top' });
    const m = mats('si', 'ox', 'ild', 'sacn', 'hk', 'ctn', 'gox', 'poly', 'w').map(x => (x.id === 'ild' ? { ...x, ghost: true } : x));
    m.find(x => x.id === 'hk').name = '블로킹 산화막'; m.find(x => x.id === 'gox').name = '터널 산화막'; m.find(x => x.id === 'poly').name = '채널 폴리실리콘';
    return {
      name: '3D NAND (8단 예시)', W: 'ARR_W+8*STEP', D: '3*PY+HOLE_Y0',
      vars: vars([['TOX', 25], ['TSN', 30], ['TOX_B', 30], ['PAIR', 'TOX+TSN'], ['R', 40], ['PX', 140], ['PY', 'PX*sqrt(3)/2'], ['HOLE_Y0', 80],
        ['SW', 44], ['REC', 8], ['ARR_W', 560], ['STEP', 60]]),
      materials: m, view: { secAxis: 'y', secPos: 'PY' }, steps,
    };
  },
  gaa: () => ({
    name: 'GAA 나노시트 6T SRAM', W: '2*CELL_W', D: '2*CELL_H',
    vars: vars([['CPP', 48], ['LG', 16], ['SP', 6], ['CELL_W', '2*CPP'], ['CELL_H', 120], ['TSG', 10], ['TSI', 6], ['STACK', '3*(TSG+TSI)'],
      ['STI_D', 35], ['EPI', 12], ['HK', 1.5], ['WFM', 2]]),
    materials: (() => {
      const m = mats('si', 'sige', 'ox', 'sin', 'poly', 'epi', 'hk', 'tin', 'w', 'co');
      m.find(x => x.id === 'sige').name = 'SiGe 희생층'; m.find(x => x.id === 'hk').name = 'HfO₂ (High-k)'; m.find(x => x.id === 'poly').name = '더미 폴리';
      return m;
    })(),
    view: { secAxis: 'y', secPos: '21', cut: 'corner', cutF: 0.5 },
    steps: [
      { type: 'substrate', name: 'Si 기판', mat: 'si', t: '70' },
      { type: 'deposit', name: 'SiGe 희생층 1', mat: 'sige', t: 'TSG' },
      { type: 'deposit', name: 'Si 채널 시트 1', mat: 'si', t: 'TSI' },
      { type: 'deposit', name: 'SiGe 희생층 2', mat: 'sige', t: 'TSG' },
      { type: 'deposit', name: 'Si 채널 시트 2', mat: 'si', t: 'TSI' },
      { type: 'deposit', name: 'SiGe 희생층 3', mat: 'sige', t: 'TSG' },
      { type: 'deposit', name: 'Si 채널 시트 3', mat: 'si', t: 'TSI' },
      { type: 'etch', name: 'Active 패턴 (PD·PG·PU)', mask: 'rectsKeep', pX: 'CELL_W', pY: 'CELL_H', offX: '0', offY: '0', shift: '0', cr: '3',
        list: '0, 8, CELL_W, 34\n0, 46, 0.62*CELL_W, 58\n0.38*CELL_W, 62, CELL_W, 74\n0, 86, CELL_W, 112', depth: 'STACK+STI_D' },
      { type: 'liner', name: 'STI 라이너', mat: 'ox', t: '2' },
      { type: 'fill', name: 'STI 매립', mat: 'ox', to: 'top' },
      { type: 'etch', name: 'STI 리세스', mask: 'blanket', depth: 'top+5', mats: ['ox'] },
      { type: 'fill', name: '더미 게이트 폴리', mat: 'poly', to: 'top+40' },
      { type: 'etch', name: '더미 게이트 패턴', mask: 'lines', dir: 'y', pitch: 'CPP', w: 'CPP-LG', off: '0', depth: 'top+5', taper: '1', mats: ['poly'] },
      { type: 'etch', name: 'SiGe 측면 리세스', mask: 'lines', dir: 'y', pitch: 'CPP', w: 'CPP-LG', off: '0', depth: 'top+5', mats: ['sige'] },
      { type: 'fill', name: '게이트·내부 스페이서 SiN', mat: 'sin', to: 'top' },
      { type: 'etch', name: 'S/D 리세스', mask: 'lines', dir: 'y', pitch: 'CPP', w: 'CPP-LG-2*SP', off: '0', depth: 'top+8', mats: ['si', 'sin'] },
      { type: 'coat', name: 'S/D 에피 성장', mat: 'epi', t: 'EPI', mats: ['si'], zmin: '-12' },
      { type: 'fill', name: 'ILD 매립', mat: 'ox', to: 'top' },
      { type: 'etch', name: '더미 폴리 제거', mask: 'blanket', depth: 'top-bottom', mats: ['poly'] },
      { type: 'etch', name: '채널 릴리스 (SiGe 제거)', mask: 'blanket', depth: 'top-bottom', mats: ['sige'] },
      { type: 'coat', name: 'HfO₂ 게이트 절연막', mat: 'hk', t: 'HK', mats: ['si'], zmin: '-6' },
      { type: 'coat', name: 'TiN 일함수 금속', mat: 'tin', t: 'HK+WFM', mats: ['si'], zmin: '-6' },
      { type: 'fill', name: '게이트 메탈 W', mat: 'w', to: 'top' },
      { type: 'etch', name: '게이트 컷', mask: 'rects', pX: 'CELL_W', pY: 'CELL_H', offX: '0', offY: '0', shift: '0', cr: '2',
        list: 'CPP/2-14, 36, CPP/2+14, 44\n1.5*CPP-14, 76, 1.5*CPP+14, 84', depth: 'top+6', mats: ['w', 'tin', 'hk'] },
      { type: 'fill', name: '게이트 컷 SiN 매립', mat: 'sin', to: 'top' },
      { type: 'etch', name: 'S/D 컨택 홀', mask: 'rects', pX: 'CELL_W', pY: 'CELL_H', offX: '0', offY: '0', shift: '0', cr: '3',
        list: 'CPP-8, 10, CPP+8, 32\nCPP-8, 88, CPP+8, 110\n-8, 10, 8, 32\n-8, 88, 8, 110\n-8, 46, 8, 58\nCELL_W-8, 62, CELL_W+8, 74', depth: 'top+2', mats: ['ox'] },
      { type: 'fill', name: 'S/D 컨택 Co', mat: 'co', to: 'top' },
    ],
  }),
  blank: () => ({
    name: '새 프로젝트', W: '200', D: '200', vars: vars([['F', 20]]),
    materials: mats('si', 'ox', 'sin', 'sige', 'tin', 'w', 'poly', 'hk'),
    view: { secAxis: 'y', secPos: 'D/2', cut: 'none', cutF: 0.5 },
    steps: [{ type: 'substrate', name: 'Si 기판', mat: 'si', t: '100' }],
  }),
};
function normalize(p) {
  p.vars ??= []; p.materials ??= []; p.steps ??= [];
  p.vars.forEach(v => { v.id ??= uid(); v.v = String(v.v); });
  p.steps.forEach(s => { s.id ??= uid(); if (s.on === undefined) s.on = true; });
  p.materials.forEach(m => { m.visible ??= true; m.ghost ??= false; m.cond ??= CONDUCTORS.has(m.id); if (OLD_COLORS[m.id] && m.color?.toLowerCase() === OLD_COLORS[m.id]) m.color = MAT_LIB[m.id].color; });
  p.view ??= {};
  return p;
}

/* ================= Field schema ================= */
const F = (k, label, kind = 'expr', extra = {}) => ({ k, label, kind, ...extra });
const mk = (...m) => s => m.includes(s.mask);
const FIELDS = {
  substrate: [F('mat', '재료', 'mat'), F('t', '두께 (nm)')],
  deposit: [F('mat', '재료', 'mat'), F('t', '두께 (nm)')],
  stack: [F('n', '반복 횟수'),
    F('m1', '막 1 재료 (맨 아래)', 'mat', { pair: 1 }), F('t1', '막 1 두께 (nm)', 'expr', { pair: 2 }),
    F('m2', '막 2 재료', 'mat', { pair: 1 }), F('t2', '막 2 두께 (nm)', 'expr', { pair: 2 }),
    F('m3', '막 3 재료 (선택)', 'mat', { none: '없음', pair: 1 }), F('t3', '막 3 두께 (nm)', 'expr', { pair: 2 }),
    F('cap', '맨 위에 막 1을 한 번 더 (위·아래가 같은 막)', 'bool')],
  etch: [
    F('mask', '마스크 모양', 'select', { options: [['lines', '라인 / 스페이스'], ['holes', '홀 배열'], ['islands', '아일랜드 (주변을 식각)'], ['rectsKeep', '사각형 목록 (사각형만 남기고 식각)'], ['rects', '사각형 목록 (사각형을 식각)'], ['blanket', '전면 식각 (마스크 없음)']] }),
    F('dir', '라인 방향', 'select', { options: [['x', 'X 방향으로 뻗음'], ['y', 'Y 방향으로 뻗음']], when: mk('lines') }),
    F('pitch', '피치', 'expr', { when: mk('lines'), pair: 1 }), F('w', '식각 폭 (상부)', 'expr', { when: mk('lines'), pair: 2 }),
    F('off', '첫 라인 중심 위치', 'expr', { when: mk('lines') }),
    F('pX', 'X 피치', 'expr', { when: mk('holes', 'islands', 'rects', 'rectsKeep'), pair: 1 }), F('pY', 'Y 피치', 'expr', { when: mk('holes', 'islands', 'rects', 'rectsKeep'), pair: 2 }),
    F('offX', 'X 오프셋', 'expr', { when: mk('holes', 'islands', 'rects', 'rectsKeep'), pair: 1 }), F('offY', 'Y 오프셋', 'expr', { when: mk('holes', 'islands', 'rects', 'rectsKeep'), pair: 2 }),
    F('shift', '홀수 행 X 시프트 (지그재그/허니콤)', 'expr', { when: mk('holes', 'islands', 'rects', 'rectsKeep') }),
    F('list', '사각형 목록 — 한 줄에 x0, y0, x1, y1 (피치마다 반복)', 'text', { when: mk('rects', 'rectsKeep') }),
    F('cr', '모서리 라운딩 반경', 'expr', { when: mk('rects', 'rectsKeep') }),
    F('r', '홀 반지름 (상부)', 'expr', { when: mk('holes') }),
    F('len', '아일랜드 길이 (양끝 원 중심 간)', 'expr', { when: mk('islands'), pair: 1 }), F('w', '아일랜드 폭', 'expr', { when: mk('islands'), pair: 2 }),
    F('ang', '회전각 (°)', 'expr', { when: mk('islands') }),
    F('depth', '식각 깊이 (현재 최상단 기준)'),
    F('taper', '측벽 테이퍼 (°)', 'expr', { when: mk('lines', 'holes', 'islands'), pair: 1 }),
    F('bow', '보잉 (nm)', 'expr', { when: mk('lines', 'holes'), pair: 2 }),
    F('rb', '바닥 라운딩 반경', 'expr', { when: mk('lines', 'holes') }),
    F('mats', '식각할 재료 (선택 안 하면 전부)', 'mats'),
  ],
  liner: [F('mat', '재료', 'mat'), F('t', '두께 (nm)'), F('mode', '형태', 'select', { options: [['in', '측벽 + 바닥 (일반 라이너)'], ['sw', '측벽만 (스페이서)'], ['both', '양면 감싸기 (몰드 제거 후 유전막)']] })],
  lateral: [F('ref', '깎는 기준', 'select', { options: [['pattern', '직전 패턴 측벽 (패턴 식각 직후)'], ['surface', '노출된 표면 (wet 트림·코팅막 깎기)']] }),
    F('d', '깎을 거리 (nm)'), F('mats', '깎을 재료 (선택 안 하면 전부)', 'mats'), F('side', '패턴 바닥 아래로는 깎지 않기', 'bool', { when: s => s.ref !== 'surface' }),
    F('fillMat', '깎은 자리 채우기', 'mat', { none: '채우지 않음 (빈 공간으로 둠)' })],
  fill: [F('mat', '재료', 'mat'), F('to', '채울 높이 Z'), F('keepOpen', '직전 패턴 식각 자리는 비워 두기 (옆으로 파인 빈 곳만 채움)', 'bool')],
  etchback: [F('t', '걷어낼 두께 (nm, 수직 방향)'), F('mats', '깎을 재료 (선택 안 하면 전부)', 'mats')],
  cmp: [F('to', '평탄화 높이 Z')],
  coat: [F('mat', '재료', 'mat'), F('t', '두께 (nm)'), F('mats', '감쌀 표면의 재료 (선택 안 하면 전부)', 'mats'), F('zmin', '이 높이 위에서만 코팅 (Z)')],
  place: [F('mat', '재료', 'mat'),
    F('shape', '형상', 'select', { options: [['box', '박스'], ['cyl', '원기둥'], ['tube', '튜브 (속 빈 원기둥)']] }),
    F('pX', 'X 피치 (0 = 1개)', 'expr', { pair: 1 }), F('pY', 'Y 피치 (0 = 1개)', 'expr', { pair: 2 }),
    F('offX', 'X 위치', 'expr', { pair: 1 }), F('offY', 'Y 위치', 'expr', { pair: 2 }),
    F('shift', '홀수 행 X 시프트'),
    F('sx', 'X 크기', 'expr', { when: s => s.shape === 'box', pair: 1 }), F('sy', 'Y 크기', 'expr', { when: s => s.shape === 'box', pair: 2 }),
    F('ang', '회전각 (°)', 'expr', { when: s => s.shape === 'box' }),
    F('r', '외반경', 'expr', { when: s => s.shape !== 'box', pair: 1 }), F('rin', '내반경', 'expr', { when: s => s.shape === 'tube', pair: 2 }),
    F('z0', '바닥 Z', 'expr', { pair: 1 }), F('h', '높이', 'expr', { pair: 2 }),
    F('over', '겹치는 기존 재료를 덮어쓰기', 'bool')],
  flip: [F('axis', '회전축', 'select', { options: [['x', 'X축 (Y 방향이 반대로)'], ['y', 'Y축 (X 방향이 반대로)']] })],
};

/* ================= Geometry engine (Manifold) ================= */
let Mf, CS, MfMesh, triangulate2D;
let curReg = null;
// OIS: module entry points for the manifold instance and the object registry used by R().
function initManifold(wasm) { Mf = wasm.Manifold; CS = wasm.CrossSection; MfMesh = wasm.Mesh; triangulate2D = wasm.triangulate; }
function mf() { return { Mf, CS }; }
function setReg(r) { const prev = curReg; curReg = r; return prev; }
const R = m => { if (curReg && m) curReg.push(m); return m; };
// Frees a registered object early (the registry's own delete later is a no-op).
const drop = m => { try { m.delete(); } catch {} };
const box = (x0, y0, z0, x1, y1, z1) => R(R(Mf.cube([x1 - x0, y1 - y0, z1 - z0])).translate([x0, y0, z0]));
const overlap = (a, b) => a.min[0] <= b.max[0] && a.max[0] >= b.min[0] && a.min[1] <= b.max[1] && a.max[1] >= b.min[1] && a.min[2] <= b.max[2] && a.max[2] >= b.min[2];
const unionOf = list => list.length === 0 ? null : list.length === 1 ? list[0] : R(Mf.union(list));
// Arrays of separated features skip the boolean union (much faster); overlapping ones fall back to a real union.
const joinParts = (list, disjoint) => list.length === 0 ? null : list.length === 1 ? list[0] : disjoint ? R(Mf.compose(list)) : R(Mf.union(list));
function ptsSeparated(pts, minD) {
  const d2 = minD * minD;
  for (let i = 0; i < pts.length; i++) for (let j = i + 1; j < pts.length; j++) {
    const dx = pts[i][0] - pts[j][0], dy = pts[i][1] - pts[j][1];
    if (dx * dx + dy * dy < d2) return false;
  }
  return true;
}
function footprintsSeparated(cs, pts) {
  if (pts.length < 2) return true;
  const one = cs.area();
  const all = CS.union(pts.map(([x, y]) => R(cs.translate([x, y]))));
  const ok = all.area() > one * pts.length * 0.9999;
  all.delete();
  return ok;
}

function gridPts(ctx, pX, pY, offX, offY, shift, ext) {
  const pts = [], ys = [];
  if (pY > 0) for (let j = Math.ceil((-ext - offY) / pY); offY + j * pY <= ctx.D + ext; j++) ys.push([j, offY + j * pY]);
  else ys.push([0, offY]);
  for (const [j, y] of ys) {
    const sx = offX + (pY > 0 ? mod(j, 2) * shift : 0);
    if (pX > 0) for (let i = Math.ceil((-ext - sx) / pX); sx + i * pX <= ctx.W + ext; i++) pts.push([sx + i * pX, y]);
    else pts.push([sx, y]);
    if (pts.length > 3000) throw new Error('패턴 개수가 너무 많습니다. 피치를 확인하세요');
  }
  return pts;
}
function profileCS(halfW, zTop, depth, taper, bow, rb) {
  // The profile reaches MARG above the top. Liners shrink it inward by their total thickness, which never
  // exceeds halfW + bow before the opening closes, so this margin keeps the shrunk profile above the top
  // (with a fixed 40, liners thicker than 40 in total capped the opening).
  const tz = Math.tan(taper * Math.PI / 180), N = bow ? 10 : 1, MARG = 40 + halfW + Math.max(0, bow);
  const right = [[halfW, zTop + MARG]];
  let minU = Infinity;
  for (let i = 0; i <= N; i++) {
    const s = i / N;
    const u = Math.max(0.3, halfW - s * depth * tz + (bow ? bow * Math.sin(Math.PI * Math.pow(s, 0.6)) : 0));
    minU = Math.min(minU, u);
    right.push([u, zTop - s * depth]);
  }
  const poly = [...right, ...right.slice().reverse().map(([u, z]) => [-u, z])];
  let cs = R(new CS([poly], 'EvenOdd'));
  const r = Math.min(rb, minU * 0.98, depth * 0.98);
  if (r > 0.2) cs = R(R(R(cs.offset(-r, 'Round', 2, 40)).offset(r, 'Round', 2, 40)).simplify(0.03));
  return cs;
}
function stadium(L, w) {
  if (L <= 0.01) return R(CS.circle(w / 2, 48));
  return R(R(CS.square([L, 0.01], true)).offset(w / 2, 'Round', 2, 48));
}
function parseRects(list, E) {
  const lines = String(list ?? '').split(/[;\n]+/).map(s => s.trim()).filter(Boolean);
  if (!lines.length) throw new Error('사각형 목록이 비어 있습니다');
  return lines.map((ln, i) => {
    const parts = ln.split(',').map(s => s.trim()).filter(Boolean);
    if (parts.length !== 4) throw new Error(`${i + 1}번째 줄: 숫자 4개(x0, y0, x1, y1)가 필요합니다`);
    return parts.map(E);
  });
}
// Objects a pattern keeps for later liner steps live in pat.own; everything else a step creates is freed when the step ends.
function makePattern(ctx, p, E, zTop, zb) {
  const own = [], prev = curReg; curReg = own;
  try { const pat = makePatternCore(ctx, p, E, zTop, zb); pat.own = own; (prev.pats ??= []).push(pat); return pat; }
  catch (e) { own.forEach(m => { try { m.delete(); } catch {} }); throw e; }
  finally { curReg = prev; }
}
function makePatternCore(ctx, p, E, zTop, zb) {
  const taper = E(p.taper), depth = zTop - zb;
  if (p.mask === 'lines' || p.mask === 'holes') {
    const halfW = p.mask === 'lines' ? E(p.w) / 2 : E(p.r);
    if (!(halfW > 0)) throw new Error('폭/반지름은 0보다 커야 합니다');
    const bow = E(p.bow), rb = E(p.rb);
    const prof = profileCS(halfW, zTop, depth, taper, bow, rb);
    // growth: how far later side etches and liners of this pattern reach out of it (build.js), so that a feature just
    // outside the area still reaches in
    const ext = halfW + Math.max(0, bow) + 2 + (ctx.growth || 0);
    let place, sepTest; const maxHalfOf = cs => cs.bounds().max[0];
    if (p.mask === 'lines') {
      const pitch = E(p.pitch), off = E(p.off);
      sepTest = cs => 2 * maxHalfOf(cs) < pitch - 0.01;
      if (!(pitch > 0)) throw new Error('피치는 0보다 커야 합니다');
      const across = p.dir === 'x' ? ctx.D : ctx.W, along = p.dir === 'x' ? ctx.W : ctx.D;
      const pos = [];
      for (let k = Math.ceil((-ext - off) / pitch); off + k * pitch <= across + ext; k++) { pos.push(off + k * pitch); if (pos.length > 2000) throw new Error('라인 개수가 너무 많습니다'); }
      place = cs => {
        const L = along + 40;
        let u = R(R(R(cs.extrude(L)).rotate([90, 0, 0])).translate([0, L - 20, 0]));
        if (p.dir === 'x') u = R(u.rotate([0, 0, -90]));
        return pos.map(q => R(p.dir === 'x' ? u.translate([0, q, 0]) : u.translate([q, 0, 0])));
      };
    } else {
      const pts = gridPts(ctx, E(p.pX), E(p.pY), E(p.offX), E(p.offY), E(p.shift), ext);
      sepTest = cs => ptsSeparated(pts, 2 * maxHalfOf(cs) + 0.01);
      place = cs => { const u = R(cs.revolve(36)); return pts.map(([x, y]) => R(u.translate([x, y, 0]))); };
    }
    const build = cs => {
      if (!cs || cs.isEmpty()) return null;
      const parts = place(cs);
      if (!parts.length) return null;
      const t = R(joinParts(parts, sepTest(cs)).intersect(ctx.clip));
      return t.isEmpty() ? null : t;
    };
    return {
      zTop, zb, c: 0,
      tool: c => build(c !== 0 ? R(R(prof.offset(-c, 'Round', 2, 40)).simplify(0.03)) : prof),
      inner: (c, t, sw) => {
        let cs = R(R(prof.offset(-(c + t), 'Round', 2, 40)).simplify(0.03));
        if (cs.isEmpty()) return null;
        if (sw) {
          // AOS: open below the floor only (its rounding included): moving the whole section down would thin the film of a
          // tapered wall
          const b = cs.bounds(), z0 = b.min[1], foot = R(cs.intersect(R(R(CS.square([b.max[0] - b.min[0] + 2, Math.max(0, rb - c - t) + 0.05])).translate([b.min[0] - 1, z0]))));
          cs = R(cs.add(R(CS.hull([foot, R(foot.translate([0, -(t + 1)]))]))));
        }
        return build(cs);
      },
    };
  }
  if (p.mask === 'rects' || p.mask === 'rectsKeep') {
    const rects = parseRects(p.list, E);
    const cr = Math.max(0, E(p.cr));
    let ext = 2;
    for (const r of rects) ext = Math.max(ext, ...r.map(Math.abs));
    const pts = gridPts(ctx, E(p.pX), E(p.pY), E(p.offX), E(p.offY), E(p.shift), ext + 4 + (ctx.growth || 0));
    const shapes = [];
    for (const [x, y] of pts) for (const [x0, y0, x1, y1] of rects) {
      const w = Math.abs(x1 - x0), hh = Math.abs(y1 - y0); if (w <= 0 || hh <= 0) continue;
      const r = Math.min(cr, w / 2 - 0.01, hh / 2 - 0.01);
      const sq = r > 0.05 ? R(R(CS.square([w - 2 * r, hh - 2 * r], true)).offset(r, 'Round', 2, 32)) : R(CS.square([w, hh], true));
      shapes.push(R(sq.translate([x + (x0 + x1) / 2, y + (y0 + y1) / 2])));
    }
    if (!shapes.length) throw new Error('영역 안에 사각형이 없습니다. 좌표/피치를 확인하세요');
    const base = R(CS.union(shapes));
    const foot = c => c === 0 ? base : R(base.offset(c, 'Round', 2, 32));
    const prism = (cs, z0, z1) => (cs.isEmpty() || z1 <= z0) ? null : R(R(cs.extrude(z1 - z0)).translate([0, 0, z0]));
    const W = ctx.W, D = ctx.D;
    if (p.mask === 'rects') {
      return {
        zTop, zb, c: 0,
        tool: c => { const m = prism(foot(-c), zb + c, zTop + 40); return m ? R(m.intersect(ctx.clip)) : null; },
        inner: (c, t, sw) => { const m = prism(foot(-(c + t)), sw ? zb + c - 1 : zb + c + t, zTop + 41); return m ? R(m.intersect(ctx.clip)) : null; },
      };
    }
    return {
      zTop, zb, c: 0,
      tool: c => {
        const z0 = zb + c; if (z0 >= zTop) return null;
        const b = box(0, 0, z0, W, D, zTop + 2), k = prism(foot(c), z0 - 1, zTop + 3);
        return k ? R(b.subtract(k)) : b;
      },
      inner: (c, t, sw) => {
        const z0 = sw ? zb + c - 2 : zb + c + t;
        const b = box(-1, -1, z0, W + 1, D + 1, zTop + 3), k = prism(foot(c + t), z0 - 1, zTop + 4);
        return k ? R(b.subtract(k)) : b;
      },
    };
  }
  if (p.mask === 'islands') {
    const L = Math.max(0, E(p.len)), w = E(p.w), ang = E(p.ang), tz = Math.tan(taper * Math.PI / 180);
    if (!(w > 0)) throw new Error('아일랜드 폭은 0보다 커야 합니다');
    const pts = gridPts(ctx, E(p.pX), E(p.pY), E(p.offX), E(p.offY), E(p.shift), L / 2 + w + depth * Math.abs(tz) + 4 + (ctx.growth || 0));
    if (!pts.length) throw new Error('영역 안에 아일랜드가 없습니다. 피치/오프셋을 확인하세요');
    const islands = (h0, z0, z1) => {
      const hb = Math.max(0.3, h0 + (zTop - z0) * tz), ht = Math.max(0.3, h0 + (zTop - z1) * tz);
      const foot = R(stadium(L, 2 * hb).rotate(ang));
      if (Math.abs(tz) < 1e-6) {
        // vertical walls: merge footprints in 2D (fast, handles touching islands)
        const all = R(CS.union(pts.map(([x, y]) => R(foot.translate([x, y])))));
        return R(R(all.extrude(z1 - z0)).translate([0, 0, z0]));
      }
      const cs = stadium(L, 2 * hb);
      const u = R(R(cs.extrude(z1 - z0, 0, 0, [(L + 2 * ht) / (L + 2 * hb), ht / hb])).rotate([0, 0, ang]));
      return joinParts(pts.map(([x, y]) => R(u.translate([x, y, z0]))), footprintsSeparated(foot, pts));
    };
    const W = ctx.W, D = ctx.D;
    return {
      zTop, zb, c: 0,
      tool: c => {
        const z0 = zb + c; if (z0 >= zTop || w / 2 + c <= 0.2) return null;
        const isl = islands(w / 2 + c, z0 - 1, zTop + 3);
        const b = box(0, 0, z0, W, D, zTop + 2);
        return isl ? R(b.subtract(isl)) : b;
      },
      inner: (c, t, sw) => {
        const z0 = sw ? zb + c - 2 : zb + c + t;
        const isl = islands(w / 2 + c + t, z0 - 1, zTop + 4);
        const b = box(-1, -1, z0, W + 1, D + 1, zTop + 3);
        return isl ? R(b.subtract(isl)) : b;
      },
    };
  }
  throw new Error('알 수 없는 마스크');
}
function unionAll(ctx) {
  if (!ctx.U) ctx.U = unionOf(ctx.solids.map(s => s.m));
  return ctx.U;
}
// The empty space is tracked as its own solid (ctx.void). Booleans between solids that share large
// coincident surfaces are very slow, so new material is cut from the void instead of subtracting every solid.
const ZC = 20000;
function addSolid(ctx, mat, m) {
  if (!m || m.isEmpty()) return;
  ctx.solids.push({ mat, m });
}
const noSolid = m => !m || (Array.isArray(m) ? !m.length : m.isEmpty());
function voidMinus(ctx, m) { if (!noSolid(m)) ctx.void = byHeight([ctx.void, m], ([v, x]) => [R(v.subtract(x))])[0]; }
function voidPlus(ctx, m) { if (!noSolid(m)) ctx.void = byHeight([ctx.void, m], ([v, x]) => [R(v.add(x))])[0]; }
// Remove `tool` from solids (optionally only the listed materials). Returns the removed pieces when filtered.
function subtractFrom(ctx, tool, matsF) {
  const tb = Array.isArray(tool) ? { min: [0, 0, tool[0].a], max: [ctx.W, ctx.D, tool[tool.length - 1].b] } : tool.boundingBox();
  const filtered = matsF && matsF.length;
  const removed = [];
  ctx.solids = ctx.solids.flatMap(s => {
    if (filtered && !matsF.includes(s.mat)) return [s];
    if (!overlap(s.m.boundingBox(), tb)) return [s];
    const [n, piece] = byHeight([s.m, tool], ([m, t]) => (filtered ? [R(m.subtract(t)), R(m.intersect(t))] : [R(m.subtract(t))]));
    if (filtered) { if (piece.isEmpty()) return [s]; removed.push(piece); }
    return n.isEmpty() ? [] : [{ mat: s.mat, m: n }];
  });
  return removed;
}
function dilate(A, t) {
  // Separable kernel: vertical sweep in t/3 steps (no gaps over thin sheets), then 8 lateral directions.
  // The combination also covers the diagonal corners that a plain ±x/±z kernel would miss.
  const nz = Math.min(3, Math.max(1, Math.ceil(t / 4)));
  const zs = [];
  for (let k = 1; k <= nz; k++) zs.push(t * k / nz, -t * k / nz);
  const lat = [[t, 0], [-t, 0], [0, t], [0, -t]];
  for (const a of [-1, 1]) for (const b of [-1, 1]) lat.push([a * t * Math.SQRT1_2, b * t * Math.SQRT1_2]);
  const one = m => {
    const zsw = R(Mf.union([m, ...zs.map(z => R(m.translate([0, 0, z])))]));
    return R(Mf.union([zsw, ...lat.map(([x, y]) => R(zsw.translate([x, y, 0])))]));
  };
  const comps = A.decompose();
  comps.forEach(R);
  if (comps.length <= 1 || comps.length > 600) return one(A);
  const parts = comps.map(one);
  const boxes = parts.map(p => p.boundingBox());
  let sep = true;
  for (let i = 0; i < boxes.length && sep; i++) for (let j = i + 1; j < boxes.length; j++) if (overlap(boxes[i], boxes[j])) { sep = false; break; }
  return joinParts(parts, sep);
}
// Conformal-coat dilation by z-bands. The kernel is a disk of radius t swept ±t in z, so at height z the
// dilated set is the 2D offset of every target slice within ±t of z. That set only changes at target
// levels ± t, so each band between those heights is one 2D union of offsets, extruded. The heavy work runs
// on cross-sections, and stackBands() builds the stacked mesh directly. dilate() stays as the fallback.
let coatMode = 'bands'; // 'dilate' = the older 3D-copy dilation
const COAT_MAX_LEVELS = 3000;
// Band coarseness, as fractions of the coat thickness t. BAND_TOL: sideways step
// allowed on sloped faces between levels (the surface there is off by at most ±BAND_TOL·t/2). BAND_MERGE:
// band boundaries closer than this are merged (flat tops and bottoms grow outward by at most BAND_MERGE·t).
// Fewer bands make the coat mesh lighter for every later step.
const BAND_TOL = 0.5, BAND_MERGE = 0.5;
// Collects vertex heights in (lo, hi), plus extra heights on sloped faces so that a slice moves at most
// `tol` sideways between neighbouring levels (each interval is represented by its middle slice).
function zEvents(m, lo, hi, tol, levels) {
  const mesh = m.getMesh(), np = mesh.numProp, vp = mesh.vertProperties, tv = mesh.triVerts;
  for (let i = 2; i < vp.length; i += np) if (vp[i] > lo && vp[i] < hi) levels.push(vp[i]);
  for (let k = 0; k < tv.length; k += 3) {
    const a = tv[k] * np, b = tv[k + 1] * np, c = tv[k + 2] * np;
    const z0 = Math.min(vp[a + 2], vp[b + 2], vp[c + 2]), z1 = Math.max(vp[a + 2], vp[b + 2], vp[c + 2]);
    if (z1 - z0 < 1e-6 || z1 <= lo || z0 >= hi) continue;
    const ux = vp[b] - vp[a], uy = vp[b + 1] - vp[a + 1], uz = vp[b + 2] - vp[a + 2];
    const vx = vp[c] - vp[a], vy = vp[c + 1] - vp[a + 1], vz = vp[c + 2] - vp[a + 2];
    const nx = uy * vz - uz * vy, ny = uz * vx - ux * vz, nz = ux * vy - uy * vx;
    const nh = Math.hypot(nx, ny);
    if (Math.abs(nz) <= 1e-3 * Math.hypot(nh, nz)) continue;
    const s0 = Math.max(z0, lo), s1 = Math.min(z1, hi);
    // sideways shift per unit height is |nz|/nh; snap samples to a 0.05 nm grid so neighbouring faces share them
    const n = Math.min(64, Math.ceil((s1 - s0) * Math.abs(nz) / (Math.max(nh, 1e-9) * tol)));
    for (let i = 1; i < n; i++) levels.push(Math.round((s0 + (s1 - s0) * i / n) * 20) / 20);
  }
}
// The same for large solids, whose walls are made of many pieces: points in the middle of a flat face or a straight edge
// (left by cuts, or where the side of the area crosses a triangle) are no features and get no level. They would
// multiply from step to step. Between the features each interval is divided by its most tilted face, to a third of tol.
function shapeLevels(list, lo, hi, tol) {
  const F = [lo, hi], tilt = [];
  for (const m of list) {
    const mesh = m.getMesh(), np = mesh.numProp, v = mesh.vertProperties, tv = mesh.triVerts, nt = tv.length / 3, nv = v.length / np;
    const same = new Uint32Array(nv).map((_, i) => i), from = mesh.mergeFromVert ?? [], to = mesh.mergeToVert ?? [];
    from.forEach((a, i) => { same[a] = to[i]; });
    const N = new Float64Array(3 * nt), len = new Float64Array(nt), head = new Int32Array(nv).fill(-1), next = new Int32Array(3 * nt);
    for (let k = 0; k < nt; k++) {
      const a = tv[3 * k] * np, b = tv[3 * k + 1] * np, c = tv[3 * k + 2] * np;
      const ux = v[b] - v[a], uy = v[b + 1] - v[a + 1], uz = v[b + 2] - v[a + 2], wx = v[c] - v[a], wy = v[c + 1] - v[a + 1], wz = v[c + 2] - v[a + 2];
      const x = uy * wz - uz * wy, y = uz * wx - ux * wz, z = ux * wy - uy * wx, l = len[k] = Math.hypot(x, y, z);
      if (l > 0) { N[3 * k] = x / l; N[3 * k + 1] = y / l; N[3 * k + 2] = z / l; }
      for (let j = 0; j < 3; j++) { const p = same[tv[3 * k + j]]; next[3 * k + j] = head[p]; head[p] = 3 * k + j; }
      const z0 = Math.max(lo, Math.min(v[a + 2], v[b + 2], v[c + 2])), z1 = Math.min(hi, Math.max(v[a + 2], v[b + 2], v[c + 2])), nh = Math.hypot(N[3 * k], N[3 * k + 1]);
      if (z1 - z0 > 1e-6 && Math.abs(N[3 * k + 2]) > 1e-3) tilt.push([z0, z1, Math.abs(N[3 * k + 2]) / Math.max(nh, 1e-9)]);
    }
    // Is triangle k in the plane of triangle p (to 0.001 nm), facing the same way?
    const inPlane = (k, p, o) => {
      if (len[k] > 1e-6 && N[3 * k] * N[3 * p] + N[3 * k + 1] * N[3 * p + 1] + N[3 * k + 2] * N[3 * p + 2] < 0.9) return false;
      for (let j = 0; j < 3; j++) { const q = tv[3 * k + j] * np; if (Math.abs((v[q] - v[o]) * N[3 * p] + (v[q + 1] - v[o + 1]) * N[3 * p + 1] + (v[q + 2] - v[o + 2]) * N[3 * p + 2]) > 1e-3) return false; }
      return true;
    };
    const plain = i => {
      const widest = skip => { let p = -1; for (let h = head[i]; h >= 0; h = next[h]) { const k = (h / 3) | 0; if ((p < 0 || len[k] > len[p]) && !(skip >= 0 && inPlane(k, skip, i * np))) p = k; } return p; };
      const p = widest(-1); if (p < 0) return true;
      const q = widest(p); if (q < 0) return Math.abs(N[3 * p + 2]) < 0.999;
      for (let h = head[i]; h >= 0; h = next[h]) { const k = (h / 3) | 0; if (!inPlane(k, p, i * np) && !inPlane(k, q, i * np)) return false; }
      const x = N[3 * p + 1] * N[3 * q + 2] - N[3 * p + 2] * N[3 * q + 1], y = N[3 * p + 2] * N[3 * q] - N[3 * p] * N[3 * q + 2], z = N[3 * p] * N[3 * q + 1] - N[3 * p + 1] * N[3 * q];
      return Math.abs(z) > 0.05 * Math.hypot(x, y, z);   // a level edge is a feature
    };
    const seen = new Set();
    for (let i = 0; i < nv; i++) { const z = v[i * np + 2]; if (same[i] === i && z > lo && z < hi && !seen.has(z) && !plain(i)) { seen.add(z); F.push(z); } }
  }
  const L = uniqSorted(F, 0.02), n = L.length - 1, most = new Float64Array(n);
  for (const [z0, z1, s] of tilt) {
    let a = 0, b = n; while (b - a > 1) { const h = (a + b) >> 1; if (L[h] <= z0) a = h; else b = h; }
    // (slivers left by rounding say nothing about the face they lie in)
    for (let k = a; k < n && L[k] < z1; k++) if (s > most[k] && Math.min(z1, L[k + 1]) - Math.max(z0, L[k]) > 0.01 * (L[k + 1] - L[k])) most[k] = s;
  }
  const out = [];
  for (let k = 0; k < n; k++) { const d = Math.min(64, Math.max(1, Math.ceil(3 * (L[k + 1] - L[k]) * most[k] / tol))); for (let i = 0; i < d; i++) out.push(L[k] + (L[k + 1] - L[k]) * i / d); }
  return [...out, hi];
}
const uniqSorted = (a, eps = 1e-4) => { a.sort((x, y) => x - y); return a.filter((z, i) => i === 0 || z - a[i - 1] > eps); };
// Sorted levels at least eps apart, always keeping the lowest and the highest, and the last one before a wider gap: without
// it a band would start at the level below and take what lies there (a thin film on a hole's floor) up the whole gap.
function mergeLevels(a, eps) {
  a.sort((x, y) => x - y);
  const out = [a[0]], hi = a[a.length - 1];
  a.forEach((z, i) => { const last = out[out.length - 1]; if (z - last > eps || (z > last && i + 1 < a.length && a[i + 1] - z > eps)) out.push(z); });
  if (out[out.length - 1] !== hi) { if (out.length > 1 && hi - out[out.length - 1] <= eps) out[out.length - 1] = hi; else out.push(hi); }
  return out;
}
// Periodic area (ctx.periodic): what lies just across a side of the area is the other side's edge, so a
// cross-section takes in the copies of itself shifted by the area size, cut to within t of the area. Without
// this a coat or a wet etch stops at the border: a wall on the border gets no film.
function wrapCS(ctx, cs, t) {
  if (!ctx.periodic || !cs || cs.isEmpty()) return cs;
  const { W, D } = ctx, parts = [cs];
  for (const dx of [-W, 0, W]) for (const dy of [-D, 0, D]) if (dx || dy) parts.push(R(cs.translate([dx, dy])));
  return R(R(CS.union(parts)).intersect(R(R(CS.square([W + 2 * t, D + 2 * t])).translate([-t, -t]))));
}
// AOS: a cross-section without its spikes (an outline running out and back along one line, as where a cut follows a side of
// the area): they have no area, but widened they would become a strip. Null when nothing is left.
function noSpikes(cs) {
  let found = false;
  const rings = cs.toPolygons().map(ring => {
    const p = ring.map(q => [q[0], q[1]]);
    for (let i = 0, left = p.length; p.length > 2 && left > 0;) {
      const n = p.length, a = p[(i + n - 1) % n], b = p[i % n], c = p[(i + 1) % n];
      const ux = b[0] - a[0], uy = b[1] - a[1], vx = c[0] - b[0], vy = c[1] - b[1], L = Math.max(Math.hypot(ux, uy), Math.hypot(vx, vy));
      if (L < 1e-9 || (ux * vx + uy * vy < 0 && Math.abs(ux * vy - uy * vx) / L < 1e-4)) { p.splice(i % n, 1); found = true; i = (i % n + p.length - 1) % p.length; left = p.length; }
      else { i = (i + 1) % n; left--; }
    }
    return p;
  });
  if (!found) return cs;
  const keep = rings.filter(p => p.length > 2);
  return keep.length ? R(new CS(keep, 'NonZero')) : null;
}
// The same for solids (the 3D fallback of the coat): copies shifted by the area size, cut to within t of it.
function wrapSolids(ctx, ms, t) {
  if (!ctx.periodic) return ms;
  const { W, D } = ctx, near = box(-t, -t, -ZC, W + t, D + t, ZC), out = [...ms];
  for (const m of ms) for (const dx of [-W, 0, W]) for (const dy of [-D, 0, D]) {
    if (!dx && !dy) continue;
    const c = R(R(m.translate([dx, dy, 0])).intersect(near));
    if (!c.isEmpty()) out.push(c);
  }
  return out;
}
// opt.tolK / opt.merge: band coarseness as fractions of t (defaults BAND_TOL / BAND_MERGE); etches that
// must remove an exact thickness pass merge 0. opt.kernel: list of [sideways, up and down] reaches whose union
// is the kernel (default [[t, t]]; [[t, 0]] = sideways only).
function dilateBands(ctx, tg, t, opt = {}) {
  let lo = Infinity, hi = -Infinity;
  for (const m of tg) { const b = m.boundingBox(); lo = Math.min(lo, b.min[2]); hi = Math.max(hi, b.max[2]); }
  let base = [lo, hi]; const tol = Math.max((opt.tolK ?? BAND_TOL) * t, 0.2);
  const merge = opt.merge ?? BAND_MERGE, kernel = opt.kernel ?? [[t, t]];
  if (tg.reduce((a, m) => a + m.numTri(), 0) >= CUT_BANDS) base = shapeLevels(tg, lo, hi, tol);
  else for (const m of tg) zEvents(m, lo, hi, tol, base);
  const TL = uniqSorted(base, 0.02);
  // Bands only start and end at the merged levels ML. Each band still takes in every target interval it
  // reaches, so merging never loses a thin layer; flat tops and bottoms only grow outward a little.
  const ML = merge > 0 ? mergeLevels(TL.slice(), Math.max(0.02, merge * t)) : TL;
  if (TL.length > COAT_MAX_LEVELS) throw new Error('코팅 높이 구간이 너무 많습니다');
  const sliceAt = z => { const parts = tg.filter(m => { const b = m.boundingBox(); return z > b.min[2] && z < b.max[2]; }).map(m => R(m.slice(z))); return parts.length ? R(CS.union(parts)) : null; };
  // Offset middle slice of each target interval (off by at most tol/2 from the real surface).
  // Slices carry a collinear point wherever a triangle edge crosses a flat wall; dropping those first
  // makes the round offset many times faster.
  // same[k]: the first of the neighbouring intervals with the same slice, so that each slice is offset and joined once.
  const off = kernel.map(() => []), simp = Math.min(0.05, 0.02 * t), same = [];
  let was = null;
  for (let k = 0; k + 1 < TL.length; k++) {
    const cs = wrapCS(ctx, sliceAt((TL[k] + TL[k + 1]) / 2), t), flat = cs && !cs.isEmpty() ? noSpikes(R(cs.simplify(simp))) : null;
    const now = flat ? JSON.stringify(flat.toPolygons()) : '';
    same.push(k && now === was ? same[k - 1] : k); was = now;
    if (same[k] !== k) { for (const o of off) o.push(o[k - 1]); continue; }
    kernel.forEach(([r], q) => off[q].push(!flat ? null : r > 0 ? R(flat.offset(r, 'Round', 2, 32)) : flat));
  }
  // The dilated cross-section only changes at target levels ± a vertical reach.
  const OL = uniqSorted(ML.flatMap(z => kernel.flatMap(([, h]) => [z - h, z + h])));
  const rect = R(CS.square([ctx.W, ctx.D]));
  const bands = [];
  // A slice reached by several parts of the kernel counts once, with the widest of them (it holds the others).
  const n = TL.length - 1, k0 = kernel.map(() => 0), order = kernel.map((_, q) => q).sort((a, b) => kernel[b][0] - kernel[a][0]);
  const e = 2e-4;   // levels meet up to rounding ((z + h) - h) and OL's own merging
  let key = null, cs = null;
  for (let j = 0; j + 1 < OL.length; j++) {
    const a = OL[j], b = OL[j + 1], pick = new Map();
    for (const q of order) {
      const h = kernel[q][1];
      while (k0[q] < n && TL[k0[q] + 1] <= a - h + e) k0[q]++;
      for (let k = k0[q]; k < n && TL[k] < b + h - e; k++) if (off[q][k] && !pick.has(same[k])) pick.set(same[k], q);
    }
    if (!pick.size) continue;
    const id = [...pick].map(([k, q]) => k + ':' + q).sort().join();
    if (id !== key) { const list = [...pick].map(([k, q]) => off[q][k]); cs = R((list.length === 1 ? list[0] : R(CS.union(list))).intersect(rect)); key = id; }
    pushBand(bands, a, b, cs);
  }
  return opt.raw ? (bands.length ? bands : null) : buildBands(bands);
}
// Directional (top-down) etch region: the part of each column within t below the first solid seen from
// above. At height z a point is reached when its column is empty from z + t all the way up, so with the
// empty space `front` (reaching above the structure top) the cross-section at z is the open sky at z + t:
// the intersection of every empty slice above it, built top-down. Undercuts and side cavities are not
// reached, because a solid above them blocks the column.
function directionalBands(ctx, front, t) {
  const fb = front.boundingBox(), lo = fb.min[2], hi = fb.max[2];
  let base = [lo, hi];
  if (front.numTri() >= CUT_BANDS) base = shapeLevels([front], lo, hi, Math.max(0.25 * t, 0.2));
  else zEvents(front, lo, hi, Math.max(0.25 * t, 0.2), base);
  const TL = uniqSorted(base, 0.02);
  if (TL.length > COAT_MAX_LEVELS) throw new Error('에치백 높이 구간이 너무 많습니다');
  const rect = R(CS.square([ctx.W, ctx.D]));
  const sky = new Array(TL.length - 1);
  let acc = rect;
  for (let k = TL.length - 2; k >= 0; k--) { acc = R(acc.intersect(R(front.slice((TL[k] + TL[k + 1]) / 2)))); sky[k] = acc; }
  const skyAt = z => { if (z >= hi) return rect; let k = 0; while (k + 1 < TL.length - 1 && TL[k + 1] <= z) k++; return sky[k]; };
  const OL = uniqSorted(TL.flatMap(z => [z - t, z]).filter(z => z >= lo - t));
  const bands = [];
  for (let j = 0; j + 1 < OL.length; j++) {
    const a = OL[j], b = OL[j + 1];
    if (b > hi) break;
    pushBand(bands, a, b, skyAt((a + b) / 2 + t));
  }
  return buildBands(bands);
}
// Appends a band, extending the previous one instead when the cross-section is the same.
export function pushBand(bands, a, b, cs) {
  if (!cs || cs.isEmpty()) return;
  const prev = bands[bands.length - 1];
  if (prev && Math.abs(prev.b - a) < 1e-9 && prev.cs.numVert() === cs.numVert() && Math.abs(prev.cs.area() - cs.area()) < 1e-9
    && JSON.stringify(prev.cs.toPolygons()) === JSON.stringify(cs.toPolygons())) { prev.b = b; return; }
  bands.push({ a, b, cs });
}
export function buildBands(bands) {
  if (!bands.length) return null;
  try { return stackBands(bands); }
  catch (e) { console.warn('구간 메시 직접 생성 실패, 합집합으로 계산합니다', e); }
  const prisms = bands.map(x => R(R(x.cs.extrude(x.b - x.a)).translate([0, 0, x.a])));
  // Union neighbouring bands a few at a time: one batch union of hundreds of complex prisms can run
  // the WASM module out of memory, which leaves the whole engine unusable until a reload.
  let list = prisms;
  while (list.length > 1) {
    const next = [];
    for (let i = 0; i < list.length; i += 8) {
      const g = list.slice(i, i + 8), u = g.length === 1 ? g[0] : R(Mf.union(g));
      u.numTri(); // evaluate now so each group's boolean runs on its own
      next.push(u);
    }
    list = next;
  }
  return list[0];
}
// Builds the stacked bands as one mesh directly. Unioning the touching prisms is very slow: their caps
// coincide over large, complex polygons. Here each band adds its side walls, and each level between two
// bands only the caps where the cross-sections differ (lower − upper faces up, upper − lower faces down).
// Every edge at a level is split at all of that level's vertices lying on it, so walls, caps and the next
// band's walls share vertices exactly and the mesh is closed. Throws if the result does not check out.
const SNAP = 1e-6, CELL = 1;
function stackBands(bands) {
  let pos = new Float64Array(3 << 15), next = new Int32Array(1 << 15), nv = 0;
  const tri = [];
  const newVert = (x, y, z) => {
    if (nv === next.length) {
      const p = new Float64Array(pos.length * 2); p.set(pos); pos = p;
      const n = new Int32Array(next.length * 2); n.set(next); next = n;
    }
    pos[3 * nv] = x; pos[3 * nv + 1] = y; pos[3 * nv + 2] = z;
    return nv++;
  };
  // The vertices of one level sit in a hashed grid of CELL squares (open addressing, a linked list per cell).
  const mkPool = (z, n) => {
    let size = 64; while (size < 2 * n) size *= 2;
    return { z, mask: size - 1, head: new Int32Array(size).fill(-1), kx: new Int32Array(size), ky: new Int32Array(size) };
  };
  const slot = (P, ci, cj) => {
    let h = (Math.imul(ci, 73856093) ^ Math.imul(cj, 19349663)) & P.mask;
    while (P.head[h] !== -1 && (P.kx[h] !== ci || P.ky[h] !== cj)) h = (h + 1) & P.mask;
    return h;
  };
  const near = (P, ci, cj, x, y) => {
    for (let v = P.head[slot(P, ci, cj)]; v !== -1; v = next[v]) if (Math.abs(pos[3 * v] - x) < SNAP && Math.abs(pos[3 * v + 1] - y) < SNAP) return v;
    return -1;
  };
  // Points closer than SNAP become one vertex.
  const add = (P, x, y) => {
    const fx = x / CELL, fy = y / CELL, ci = Math.floor(fx), cj = Math.floor(fy);
    let v = near(P, ci, cj, x, y); if (v >= 0) return v;
    const e = SNAP / CELL, ex = fx - ci < e ? -1 : fx - ci > 1 - e ? 1 : 0, ey = fy - cj < e ? -1 : fy - cj > 1 - e ? 1 : 0;
    if (ex && (v = near(P, ci + ex, cj, x, y)) >= 0) return v;
    if (ey && (v = near(P, ci, cj + ey, x, y)) >= 0) return v;
    if (ex && ey && (v = near(P, ci + ex, cj + ey, x, y)) >= 0) return v;
    v = newVert(x, y, P.z);
    const s = slot(P, ci, cj);
    if (P.head[s] === -1) { P.kx[s] = ci; P.ky[s] = cj; }
    next[v] = P.head[s]; P.head[s] = v;
    return v;
  };
  const addRings = (P, polys) => polys.map(poly => { const r = new Int32Array(poly.length); for (let m = 0; m < poly.length; m++) r[m] = add(P, poly[m][0], poly[m][1]); return r; });
  // Vertices of the level strictly inside edge a→b, as [t, v] sorted along the edge; null if none (the usual case).
  const inner = (P, a, b) => {
    const ax = pos[3 * a], ay = pos[3 * a + 1], dx = pos[3 * b] - ax, dy = pos[3 * b + 1] - ay;
    const L2 = dx * dx + dy * dy, tol = SNAP * Math.sqrt(L2);
    const x0 = Math.min(ax, ax + dx), x1 = Math.max(ax, ax + dx);
    let hits = null;
    // Column by column, only the cells the edge (widened by SNAP) passes through.
    for (let ci = Math.floor((x0 - SNAP) / CELL), i1 = Math.floor((x1 + SNAP) / CELL); ci <= i1; ci++) {
      const xa = Math.max(x0, ci * CELL - SNAP), xb = Math.min(x1, (ci + 1) * CELL + SNAP);
      let ya, yb;
      if (Math.abs(dx) < 1e-12) { ya = Math.min(ay, ay + dy); yb = Math.max(ay, ay + dy); }
      else { const u = ay + (xa - ax) * dy / dx, w = ay + (xb - ax) * dy / dx; ya = Math.min(u, w); yb = Math.max(u, w); }
      for (let cj = Math.floor((ya - SNAP) / CELL), j1 = Math.floor((yb + SNAP) / CELL); cj <= j1; cj++) {
        for (let v = P.head[slot(P, ci, cj)]; v !== -1; v = next[v]) {
          if (v === a || v === b) continue;
          const rx = pos[3 * v] - ax, ry = pos[3 * v + 1] - ay, t = (rx * dx + ry * dy) / L2;
          if (t > 0 && t < 1 && Math.abs(rx * dy - ry * dx) < tol) (hits ??= []).push([t, v]);
        }
      }
    }
    if (hits && hits.length > 1) hits.sort((u, w) => u[0] - w[0]);
    return hits;
  };
  const edgeChain = (P, a, b) => {
    if (a === b) return [[a], [0]];
    const H = inner(P, a, b);
    return H ? [[a, ...H.map(h => h[1]), b], [0, ...H.map(h => h[0]), 1]] : [[a, b], [0, 1]];
  };
  const cap = (P, rings, up) => {
    const loops = [];
    for (const r of rings) {
      const ids = [];
      for (let m = 0; m < r.length; m++) {
        const a = r[m], b = r[(m + 1) % r.length];
        if (ids[ids.length - 1] !== a) ids.push(a);
        if (a !== b) { const H = inner(P, a, b); if (H) for (const h of H) ids.push(h[1]); }
      }
      while (ids.length > 1 && ids[0] === ids[ids.length - 1]) ids.pop();
      if (ids.length >= 3) loops.push(ids);
    }
    if (!loops.length) return;
    const flat = loops.flat();
    for (const [a, b, c] of triangulate2D(loops.map(ids => ids.map(v => [pos[3 * v], pos[3 * v + 1]]))))
      up ? tri.push(flat[a], flat[b], flat[c]) : tri.push(flat[a], flat[c], flat[b]);
  };
  // Side walls of one band: each ring edge (solid on its left) is a vertical strip between the two levels,
  // its bottom and top edges split where the levels have vertices on them.
  const walls = (lo, botR, hi, topR) => {
    for (let k = 0; k < botR.length; k++) {
      const br = botR[k], tr = topR[k], n = br.length;
      for (let m = 0; m < n; m++) {
        const b0 = br[m], b1 = br[(m + 1) % n], t0 = tr[m], t1 = tr[(m + 1) % n];
        const B = b0 === b1 ? null : inner(lo, b0, b1), T = t0 === t1 ? null : inner(hi, t0, t1);
        if (!B && !T && b0 !== b1 && t0 !== t1) { tri.push(b0, b1, t1, b0, t1, t0); continue; }
        const [bi, bt] = edgeChain(lo, b0, b1), [ti, tt] = edgeChain(hi, t0, t1);
        let i = 0, j = 0;
        while (i + 1 < bi.length || j + 1 < ti.length) {
          if (j + 1 === ti.length || (i + 1 < bi.length && bt[i + 1] <= tt[j + 1])) { tri.push(bi[i], bi[i + 1], ti[j]); i++; }
          else { tri.push(bi[i], ti[j + 1], ti[j]); j++; }
        }
      }
    }
  };
  const count = polys => { let n = 0; for (const p of polys) n += p.length; return n; };
  let expect = 0;
  const runs = [[bands[0]]];
  for (let j = 1; j < bands.length; j++) Math.abs(bands[j].a - bands[j - 1].b) < 1e-9 ? runs[runs.length - 1].push(bands[j]) : runs.push([bands[j]]);
  for (const run of runs) {
    let lo = null, loPolys = null, loRings = null;
    for (let i = 0; i <= run.length; i++) {
      const below = i > 0 ? run[i - 1].cs : null, above = i < run.length ? run[i].cs : null;
      const polys = above ? above.toPolygons() : null;
      const upP = below ? (above ? R(below.subtract(above)).toPolygons() : loPolys) : [];
      const downP = above ? (below ? R(above.subtract(below)).toPolygons() : polys) : [];
      const P = mkPool(i > 0 ? run[i - 1].b : run[0].a, (loPolys ? count(loPolys) : 0) + (polys ? count(polys) : 0) + count(upP) + count(downP));
      const topRings = loPolys ? addRings(P, loPolys) : null, rings = polys ? addRings(P, polys) : null;
      const upR = addRings(P, upP), downR = addRings(P, downP);
      cap(P, upR, true); cap(P, downR, false);
      if (loPolys) walls(lo, loRings, P, topRings);
      if (above) expect += above.area() * (run[i].b - run[i].a);
      lo = P; loPolys = polys; loRings = rings;
    }
  }
  return meshSolid(pos, nv, tri, expect);
}
// Solid from exact vertex positions and triangles; expect = the volume it must have. Throws if it does not check out.
function meshSolid(pos, nv, tri, expect) {
  const f32 = new Float32Array(pos.subarray(0, 3 * nv));
  const m0 = R(new Mf(new MfMesh({ numProp: 3, vertProperties: f32, triVerts: new Uint32Array(tri) })));
  // Mesh input is single precision; put the exact positions back (the rounding alone moves volumes visibly).
  // Vertices are found again by their float bits; the rare ones that round together keep the float position.
  const bits = new Uint32Array(f32.buffer);
  let size = 64; while (size < 2 * nv) size *= 2;
  const tab = new Int32Array(size).fill(-1), mask = size - 1, amb = new Uint8Array(nv);
  const find = (x, y, z) => {
    let h = ((Math.imul(x, 0x9E3779B1) ^ Math.imul(y, 0x85EBCA77) ^ Math.imul(z, 0xC2B2AE3D)) >>> 0) & mask;
    for (let u; (u = tab[h]) !== -1; h = (h + 1) & mask) if (bits[3 * u] === x && bits[3 * u + 1] === y && bits[3 * u + 2] === z) return h;
    return h;
  };
  for (let v = 0; v < nv; v++) {
    const h = find(bits[3 * v], bits[3 * v + 1], bits[3 * v + 2]), u = tab[h];
    if (u === -1) tab[h] = v;
    else if (pos[3 * u] !== pos[3 * v] || pos[3 * u + 1] !== pos[3 * v + 1] || pos[3 * u + 2] !== pos[3 * v + 2]) amb[u] = 1;
  }
  const sf = new Float32Array(3), sb = new Uint32Array(sf.buffer);
  const m = R(m0.warp(p => {
    sf[0] = p[0]; sf[1] = p[1]; sf[2] = p[2];
    const u = tab[find(sb[0], sb[1], sb[2])];
    if (u !== -1 && !amb[u]) { p[0] = pos[3 * u]; p[1] = pos[3 * u + 1]; p[2] = pos[3 * u + 2]; }
  }));
  m.numTri(); drop(m0);
  const vol = m.volume();
  if (!(Math.abs(vol - expect) <= 1e-5 * expect + 1e-3)) throw new Error(`mesh volume ${vol} != ${expect}`);
  return m;
}
/* ---- Booleans of tall structures ---- */
// A boolean compares the triangles of its two solids, and a flat wall is made of slivers as tall as the wall itself. In a
// stack of n layers nearly every wall triangle meets every layer, so memory grows with n² and reaches the 4 GB
// limit of WebAssembly at a few hundred layers. Cut into pieces of a few layers it grows with n only.
// byHeight(srcs, make): make(srcs) gives a list of solids. Large sources are cut at common heights, make runs on one
// piece at a time, and its results are sewn together again. Cuts run where no source has a vertex, so both sides of a
// cut show the same cross-section. A source is a solid or a list of bands (dilateBands with raw), which is then never
// built as a whole.
// Cut from this many triangles on (below it one go is faster and needs well under 1 GB); less for a film around a whole
// structure (bands), whose surface runs along that of the structure everywhere. CUT_TRI: triangles per piece.
const CUT_MIN = 130000, CUT_BANDS = 60000, CUT_TRI = 12000;
const isDead = e => e instanceof WebAssembly.RuntimeError;   // out of memory: the engine is unusable from then on
const emptySolid = () => R(new Mf(new MfMesh({ numProp: 3, vertProperties: new Float32Array(0), triVerts: new Uint32Array(0) })));
const triCount = m => (Array.isArray(m) ? m.reduce((q, x) => q + 4 * x.cs.numVert(), 0) : m.numTri());
const bandsIn = (bands, z0, z1) => bands.filter(x => x.b > z0 && x.a < z1).map(x => ({ a: Math.max(x.a, z0), b: Math.min(x.b, z1), cs: x.cs }));
function byHeight(srcs, make) {
  const isB = Array.isArray, plain = () => make(srcs.map(m => (isB(m) ? buildBands(m) ?? emptySolid() : m)));
  const n = srcs.reduce((a, m) => a + triCount(m), 0);
  if (n < (srcs.some(isB) ? CUT_BANDS : CUT_MIN)) return plain();
  const outer = curReg, tmp = new Set();
  try {
    const ends = srcs.map(m => { if (isB(m)) return [m[0].a, m[m.length - 1].b]; const b = m.boundingBox(); return [b.min[2], b.max[2]]; });
    let cuts = cutLevels(srcs, Math.max(...ends.map(e => e[0])), Math.min(...ends.map(e => e[1])), Math.ceil(n / CUT_TRI));
    if (!cuts.length) return plain();
    const keep = m => { tmp.add(m); m.numTri(); return m; }, free = m => { if (tmp.delete(m)) m.delete(); };
    const split = (m, cs) => {
      if (!cs.length) return [m];
      if (m.isEmpty()) return [m, ...cs.map(() => m)];   // cutting an empty solid would be an error
      const h = cs.length >> 1, [up, dn] = m.splitByPlane([0, 0, 1], cs[h]).map(keep), out = [...split(dn, cs.slice(0, h)), ...split(up, cs.slice(h + 1))];
      for (const x of [up, dn]) if (!out.includes(x)) free(x);
      return out;
    };
    // Results of one piece: [{ pos, tri, vol }, …].
    const work = (pcs, z0, z1) => {
      const reg = curReg = [];
      try {
        return make(pcs.map((m, q) => m ?? buildBands(bandsIn(srcs[q], z0, z1)) ?? emptySolid())).map(m => {
          const st = m.status(); if (st.value ?? st) throw new Error('boolean status ' + (st.value ?? st));
          return { ...exactMesh(m), vol: m.volume() };
        });
      } finally { reg.forEach(drop); curReg = outer; }
    };
    const pieces = srcs.map(m => (isB(m) ? null : split(m, cuts))), end = k => (k < 0 ? -Infinity : k < cuts.length ? cuts[k] : Infinity);
    let parts = [];
    for (let k = 0; k <= cuts.length; k++) {
      parts.push(work(pieces.map(p => p && p[k]), end(k - 1), end(k)));
      pieces.forEach(p => { if (p && !p.includes(p[k], k + 1)) free(p[k]); });
    }
    // Where the two sides of a cut do not meet (rounding, in rare cases) the pieces around it are worked out again as one.
    for (;;) {
      const sewn = parts[0].map((_, q) => sewPieces(parts.map(p => p[q]), cuts)), bad = new Set(sewn.flatMap(x => x.bad));
      if (!bad.size) { const vol = parts[0].map((_, q) => parts.reduce((a, p) => a + p[q].vol, 0)); parts = null; return sewn.map((x, q) => { sewn[q] = null; return x.n ? meshSolid(x.pos, x.n, x.tri, vol[q]) : emptySolid(); }); }
      if (bad.size > 0.3 * cuts.length + 2) throw new Error('pieces do not meet at ' + bad.size + ' cuts');
      const next = [], left = [];
      for (let k = 0; k <= cuts.length; k++) {
        let e = k; while (bad.has(e)) e++;
        if (e === k) next.push(parts[k]);
        else {
          const z0 = end(k - 1), z1 = end(e), cs = [z0, z1].filter(isFinite);
          const pcs = srcs.map(m => (isB(m) ? null : split(m, cs)[isFinite(z0) ? 1 : 0]));
          next.push(work(pcs, z0, z1)); for (const m of [...tmp]) free(m);
        }
        if (e < cuts.length) left.push(cuts[e]);
        k = e;
      }
      parts = next; cuts = left;
    }
  } catch (e) { if (isDead(e)) throw e; console.warn('높이 구간별 계산 실패, 한 번에 계산합니다', e); return plain(); }
  finally { curReg = outer; tmp.forEach(drop); }
}
// About n − 1 heights between lo and hi that leave pieces with similar numbers of vertices, each in the middle of a wide
// gap without vertices.
function cutLevels(srcs, lo, hi, n) {
  const zs = [], add = z => { if (z > lo && z < hi) zs.push(z); };
  for (const m of srcs) {
    if (Array.isArray(m)) { for (const x of m) for (let i = x.cs.numVert(); i > 0; i--) { add(x.a); add(x.b); } continue; }
    const g = m.getMesh(), np = g.numProp, v = g.vertProperties; for (let i = 2; i < v.length; i += np) add(v[i]);
  }
  const z = Float64Array.from(zs).sort(), step = z.length / n, cuts = [], GAP = 0.05;
  for (let k = 1; k < n; k++) {
    let best = 0, at = 0;
    for (let i = Math.max(1, Math.round((k - 0.4) * step)), e = Math.min(z.length - 1, (k + 0.4) * step); i <= e; i++) if (z[i] - z[i - 1] > best) { best = z[i] - z[i - 1]; at = (z[i] + z[i - 1]) / 2; }
    if (best > GAP) cuts.push(at);
  }
  return cuts;
}
// Vertices (double precision, which getMesh does not give; warp visits them in the same order) and triangles.
function exactMesh(m) {
  if (m.isEmpty()) return { pos: new Float64Array(0), tri: new Uint32Array(0) };
  const g = m.getMesh(), nv = g.vertProperties.length / g.numProp, pos = new Float64Array(3 * nv);
  let k = 0;
  const w = m.warp(p => { if (k < pos.length) { pos[k] = p[0]; pos[k + 1] = p[1]; pos[k + 2] = p[2]; } k += 3; }); w.numTri(); w.delete();
  if (k !== pos.length) throw new Error('vertex order');
  for (let i = 0; i < nv; i++) if (Math.fround(pos[3 * i + 2]) !== g.vertProperties[i * g.numProp + 2]) throw new Error('vertex order');
  return { pos, tri: dropSheets(pos, g.triVerts) };
}
// Triangles without the closed sheets of no thickness that booleans leave where faces of both solids coincide (along the
// sides of the area). They hold no volume, and a piece can have one where its neighbour has none.
function dropSheets(pos, T) {
  const up = new Int32Array(pos.length / 3).map((_, i) => i), root = i => { while (up[i] !== i) i = up[i] = up[up[i]]; return i; };
  for (let t = 0; t < T.length; t += 3) { const a = root(T[t]); up[root(T[t + 1])] = a; up[root(T[t + 2])] = a; }
  const vol = new Float64Array(up.length), area = new Float64Array(up.length);   // six and two times, by part; the part's root is the origin
  for (let t = 0; t < T.length; t += 3) {
    const o = root(T[t]), [a, b, c] = [T[t], T[t + 1], T[t + 2]].map(i => [pos[3 * i] - pos[3 * o], pos[3 * i + 1] - pos[3 * o + 1], pos[3 * i + 2] - pos[3 * o + 2]]);
    const ux = b[0] - a[0], uy = b[1] - a[1], uz = b[2] - a[2], vx = c[0] - a[0], vy = c[1] - a[1], vz = c[2] - a[2];
    const nx = uy * vz - uz * vy, ny = uz * vx - ux * vz, nz = ux * vy - uy * vx;
    vol[o] += a[0] * nx + a[1] * ny + a[2] * nz; area[o] += Math.hypot(nx, ny, nz);
  }
  const flat = o => Math.abs(vol[o]) <= 1e-5 * area[o];   // volume / area below some 1e-6 nm
  let any = false; for (let i = 0; i < up.length && !any; i++) any = up[i] === i && flat(i);
  return any ? T.filter((_, k) => !flat(root(T[k - k % 3]))) : T;
}
// Joins pieces stacked at the heights cuts: the faces on a cut are dropped and the outlines left there sewn together. A
// straight outline can have more points on one side than on the other: its triangles are then split at those points. Where
// the two sides still do not meet, points further apart (up to 1e-3 nm) count as the same.
// Returns { pos, tri, n } (n points), or bad = the cuts where the sides do not meet.
function sewPieces(parts, cuts, tols = cuts.map(() => 1e-5)) {
  const start = [0]; let nv = 0;
  for (const p of parts) start.push(nv += p.pos.length / 3);
  const pos = new Float64Array(3 * nv), same = new Int32Array(nv).map((_, i) => i), at = new Int8Array(nv);   // at: on the cut below (1) or above (2) its piece
  parts.forEach((p, k) => {
    pos.set(p.pos, 3 * start[k]);
    for (let i = start[k]; i < start[k + 1]; i++) {
      const z = pos[3 * i + 2];
      if (k > 0 && Math.abs(z - cuts[k - 1]) < tols[k - 1]) { at[i] = 1; pos[3 * i + 2] = cuts[k - 1]; }
      else if (k < cuts.length && Math.abs(z - cuts[k]) < tols[k]) { at[i] = 2; pos[3 * i + 2] = cuts[k]; }
    }
  });
  // Points of each cut in a grid of 1 nm squares, equal ones made one.
  const grids = cuts.map((_, c) => {
    const TOL = tols[c], G = new Map(), key = (i, j) => i * 67108864 + j;
    const find = (x, y) => { for (const i of new Set([Math.floor(x - TOL), Math.floor(x + TOL)])) for (const j of new Set([Math.floor(y - TOL), Math.floor(y + TOL)])) for (const v of G.get(key(i, j)) ?? []) if (Math.abs(pos[3 * v] - x) < TOL && Math.abs(pos[3 * v + 1] - y) < TOL) return v; return -1; };
    for (const [k, side] of [[c, 2], [c + 1, 1]]) for (let i = start[k]; i < start[k + 1]; i++) {
      if (at[i] !== side) continue;
      const x = pos[3 * i], y = pos[3 * i + 1], v = find(x, y);
      if (v >= 0) same[i] = v; else { const q = key(Math.floor(x), Math.floor(y)); (G.get(q) ?? G.set(q, []).get(q)).push(i); }
    }
    // points strictly inside edge a→b, in order
    return (a, b) => {
      const ax = pos[3 * a], ay = pos[3 * a + 1], dx = pos[3 * b] - ax, dy = pos[3 * b + 1] - ay, L = Math.hypot(dx, dy), hit = new Map();
      const n = Math.max(1, Math.ceil(L));   // walk along the edge in steps of at most 1 nm, looking at the squares around
      for (let s = 0; s <= n; s++) {
        const i0 = Math.floor(ax + dx * s / n), j0 = Math.floor(ay + dy * s / n);
        for (let i = i0 - 1; i <= i0 + 1; i++) for (let j = j0 - 1; j <= j0 + 1; j++) for (const v of G.get(key(i, j)) ?? []) {
          if (v === a || v === b || hit.has(v)) continue;
          const rx = pos[3 * v] - ax, ry = pos[3 * v + 1] - ay, t = (rx * dx + ry * dy) / (L * L);
          if (t > 0 && t < 1 && Math.abs(rx * dy - ry * dx) < TOL * L) hit.set(v, t);
        }
      }
      return [...hit].sort((p, q) => p[1] - q[1]).map(h => h[0]);
    };
  });
  const tri = [], open = cuts.map(() => new Map());   // open: edges on each cut, both directions counted against each other
  parts.forEach((p, k) => {
    const o = start[k], T = p.tri;
    for (let q = 0; q < T.length; q += 3) {
      const v = [T[q] + o, T[q + 1] + o, T[q + 2] + o], s = v.map(i => at[i]);
      if (s[0] && s[0] === s[1] && s[1] === s[2]) continue;
      const u = v.map(i => same[i]);
      if (u[0] === u[1] || u[1] === u[2] || u[2] === u[0]) continue;
      const e = s[0] && s[0] === s[1] ? 0 : s[1] && s[1] === s[2] ? 1 : s[2] && s[2] === s[0] ? 2 : -1;
      if (e < 0) { tri.push(u[0], u[1], u[2]); continue; }
      const cut = s[e] === 1 ? k - 1 : k, a = u[e], b = u[(e + 1) % 3], c = u[(e + 2) % 3], run = [a, ...grids[cut](a, b), b];
      for (let i = 0; i + 1 < run.length; i++) {
        const p = run[i], q = run[i + 1], id = Math.min(p, q) * nv + Math.max(p, q), n = (open[cut].get(id) ?? 0) + (p < q ? 1 : -1);
        tri.push(p, q, c); if (n) open[cut].set(id, n); else open[cut].delete(id);
      }
    }
  });
  if (open.some(m => m.size)) {
    const bad = cuts.map((_, c) => c).filter(c => open[c].size && tols[c] > 5e-4);
    return bad.length ? { bad } : sewPieces(parts, cuts, tols.map((t, c) => (open[c].size ? 10 * t : t)));
  }
  // leave out the points no triangle uses any more
  const id = new Int32Array(nv).fill(-1); let n = 0;
  for (let i = 0; i < tri.length; i++) { const v = tri[i]; if (id[v] < 0) id[v] = n++; tri[i] = id[v]; }
  const out = new Float64Array(3 * n);
  for (let v = 0; v < nv; v++) if (id[v] >= 0) for (let c = 0; c < 3; c++) out[3 * id[v] + c] = pos[3 * v + c];
  return { pos: out, tri, n, bad: [] };
}
// For side etches, and liners after one (linerOnWalls): the columns of a changed hole (ctx.edits), widened by more (how far
// side etches take the hole out of its defect box), and the same t + 1 wider, for what reaches in from outside.
function editColumns(ctx, e, t, more) {
  const b = e.box, at = m => {
    const cols = [];
    for (const dx of [-ctx.W, 0, ctx.W]) for (const dy of [-ctx.D, 0, ctx.D]) {
      const [x0, y0, x1, y1] = [b[0] + dx - m, b[1] + dy - m, b[3] + dx + m, b[4] + dy + m];
      if (x1 > 0 && x0 < ctx.W && y1 > 0 && y0 < ctx.D) cols.push(box(x0, y0, -ZC, x1, y1, ZC));
    }
    return R(R(joinParts(cols, false)).intersect(ctx.clip));
  };
  return { region: at(more), near: at(more + t + 1) };
}
// tool: a pattern's opening widened by d, with its changed holes in place of the pattern's own: sideways from the hole as
// the defect left it (its wall lay under the films of that time, e.c), and down from its floor unless floor is set. A hole changed
// inside films it already had keeps the pattern's wall behind them, so there both count.
function sideInHoles(ctx, pat, tool, d, floor) {
  for (const e of ctx.edits || []) {
    if (e.pat !== pat) continue;
    const r = Math.max(0, d + e.c - e.wide), { region, near } = editColumns(ctx, e, r, d), parts = !tool ? [] : e.c > 0 ? [tool] : [R(tool.subtract(region))];
    for (const m of R(e.hole.intersect(near)).decompose().map(R)) {
      if (!(m.volume() > 1e-3)) continue;
      const side = r > 0 ? dilateBands(ctx, [m], r, { ...EXACT, kernel: [[r, 0]] }) : m; if (side) parts.push(R(side.intersect(region)));
      if (floor || !(r > 0)) continue;
      const z0 = m.boundingBox().min[2], foot = R(m.intersect(box(-1, -1, z0 - 1, ctx.W + 1, ctx.D + 1, z0 + 0.5)));
      const down = foot.isEmpty() ? null : dilateBands(ctx, [foot], r, { ...EXACT, kernel: ballKernel(r) });
      if (down) parts.push(R(R(down.intersect(box(-1, -1, -ZC, ctx.W + 1, ctx.D + 1, z0))).intersect(region)));
    }
    const list = parts.filter(m => !m.isEmpty()); tool = list.length ? R(joinParts(list, false)) : null;
  }
  return tool;
}
// AOS: tool of a side etch without what only closed cavities (ctx.sealed: the hole under a plugged mouth) border on: there
// the etchant does not reach. Around each cavity only what lies within d (and the films on the walls, c) of the open space below the pattern's top stays.
function openSideOnly(ctx, tool, d, c, zTop) {
  if (!ctx.sealed?.length) return tool;
  const cols = [], parted = tool.decompose().map(R);
  for (const m of ctx.sealed) {
    if (!(R(m.intersect(tool)).volume() > 1e-3)) continue;
    const b = m.boundingBox(), e = d + 0.5;
    // a tapered hole is wider at its mouth than the cavity: take in all of the tool around this hole
    for (const q of parted) if (R(q.intersect(m)).volume() > 1e-3) { const t = q.boundingBox(); for (const i of [0, 1]) { b.min[i] = Math.min(b.min[i], t.min[i]); b.max[i] = Math.max(b.max[i], t.max[i]); } }
    for (const dx of [-ctx.W, 0, ctx.W]) for (const dy of [-ctx.D, 0, ctx.D]) {
      if (b.max[0] + dx + e <= 0 || b.min[0] + dx - e >= ctx.W || b.max[1] + dy + e <= 0 || b.min[1] + dy - e >= ctx.D) continue;
      cols.push(box(b.min[0] + dx - e, b.min[1] + dy - e, -ZC, b.max[0] + dx + e, b.max[1] + dy + e, ZC));
    }
  }
  if (!cols.length) return tool;
  const col = R(joinParts(cols, false)), open = R(ctx.void.intersect(box(-1, -1, ctx.bottom, ctx.W + 1, ctx.D + 1, zTop)));
  const near = open.isEmpty() ? null : dilateBands(ctx, [open], d + c, EXACT);
  const parts = [R(tool.subtract(col)), ...(near ? [R(R(tool.intersect(col)).intersect(near))] : [])].filter(m => !m.isEmpty());
  return parts.length ? R(joinParts(parts, false)) : null;
}
// Holes of pattern pat that a defect changed afterwards (other CD, moved, not etched through; ctx.edits, noted by
// defects.js runDefect): the columns they stand in (region) and the empty space of each hole in them as it is now, up
// to zMax. Null when there are none, as always in the reference structure.
function changedHoles(ctx, pat, zMax, t) {
  const eds = (ctx.edits || []).filter(e => e.pat === pat); if (!eds.length) return null;
  const cols = [], wide = [];
  for (const { box: b } of eds) for (const dx of [-ctx.W, 0, ctx.W]) for (const dy of [-ctx.D, 0, ctx.D]) {
    if (b[3] + dx < -t || b[0] + dx > ctx.W + t || b[4] + dy < -t || b[1] + dy > ctx.D + t) continue;
    cols.push(box(b[0] + dx, b[1] + dy, -ZC, b[3] + dx, b[4] + dy, ZC)); wide.push(box(b[0] + dx - t - 1, b[1] + dy - t - 1, -ZC, b[3] + dx + t + 1, b[4] + dy + t + 1, ZC));
  }
  const region = R(R(joinParts(cols, false)).intersect(ctx.clip)), near = R(joinParts(wide, false).intersect(ctx.clip));
  const empty = R(R(ctx.void.intersect(region)).intersect(box(-1, -1, ctx.bottom, ctx.W + 1, ctx.D + 1, zMax)));
  return { region, near, holes: empty.isEmpty() ? [] : empty.decompose().map(R).filter(m => m.volume() > 1e-3) };
}
// The film of a liner in those holes, t thick on the walls (and on the floor unless mode is 'sw'); 'both' coats the
// film of the liner before it on every side, as the pattern does.
function linerInHoles(ctx, H, pat, t, mode) {
  const out = [];
  const grow = (list, clipTo) => { const tg = list.map(m => R(m.intersect(H.near))).filter(m => !m.isEmpty()); const g = tg.length ? dilateBands(ctx, tg, t, EXACT) : null; if (g) { const s = R(g.intersect(clipTo)); if (!s.isEmpty()) out.push(s); } };
  if (mode === 'both') { for (const hole of H.holes) grow(ctx.solids.filter(s => s.mat === pat.film).map(s => s.m), hole); return out; }
  for (const hole of H.holes) {
    const z0 = hole.boundingBox().min[2], walls = box(-1, -1, mode === 'sw' ? z0 : z0 - 2 * t, ctx.W + 1, ctx.D + 1, pat.zTop + 2 * t);
    grow(ctx.solids.map(s => R(s.m.intersect(walls))), hole);
  }
  return out;
}
// Band settings for etches that must remove an exact thickness: no band merging, finer sloped faces.
const EXACT = { merge: 0, tolK: 0.25 };
// The empty space around the selected materials (all when none), reach above and below them. The space
// under the structure is left out: the bottom of the substrate is not an exposed surface.
function exposedVoid(ctx, mats, reach) {
  const tg = ctx.solids.filter(s => !mats?.length || mats.includes(s.mat));
  if (!tg.length) return null;
  let z0 = Infinity, z1 = -Infinity;
  for (const s of tg) { const b = s.m.boundingBox(); z0 = Math.min(z0, b.min[2]); z1 = Math.max(z1, b.max[2]); }
  const front = R(ctx.void.intersect(box(-1, -1, Math.max(ctx.bottom, z0 - reach - 1), ctx.W + 1, ctx.D + 1, z1 + reach + 1)));
  return front.isEmpty() ? null : front;
}
// Cylinders inscribed in a ball of radius t. Unlike one t × t cylinder their union does not thicken a film on
// sloped walls, and it still wraps around edges.
const ballKernel = (t, n = 4) => Array.from({ length: n + 1 }, (_, i) => { const f = i * Math.PI / 2 / n; return [i === n ? 0 : t * Math.cos(f), i === n ? t : t * Math.sin(f)]; });
// Film of thickness t on the real walls of a pattern that a side etch has widened (pat.wide): its walls no
// longer follow the mask shape and can differ from layer to layer, so the film is the empty space of the opening
// within t of the solids. mode as in the liner step: 'in' walls and floor, 'sw' walls only (reach sideways only),
// 'both' also the outside, up to t above the top.
// Films that follow each other directly are all measured from the bare walls (pat.walls), by their total thickness:
// measured from the film before, the small steps around every edge would multiply with each film. Any other step, and
// a defect (defects.js runDefect), clears pat.walls.
function linerOnWalls(ctx, pat, t, mode, zHi) {
  const both = mode === 'both', zTop = both ? zHi - t : zHi, d = (pat.wide || 0) + (both ? t : 0);
  let open = sideInHoles(ctx, pat, pat.tool(-d), d); if (!open) return null;
  if (both && ctx.edits?.length) { const top = R(open.slice(zTop - 0.1)); if (!top.isEmpty()) open = R(open.add(R(R(top.extrude(t + 0.1)).translate([0, 0, zTop - 0.1])))); }   // e.hole ends at zTop
  open = R(open.intersect(box(0, 0, ctx.bottom, ctx.W, ctx.D, zHi)));
  if (open.isEmpty()) return null;
  let w = pat.walls?.mode === mode && !both ? pat.walls : null;
  if (!w) {
    const lim = box(-1, -1, open.boundingBox().min[2] - t - 1, ctx.W + 1, ctx.D + 1, zHi);
    const solids = ctx.solids.map(q => q.m.intersect(lim)).filter(m => { if (m.isEmpty()) { m.delete(); return false; } return true; });
    if (!solids.length) return null;
    pat.own.push(...solids);   // kept with the pattern for the films that follow
    w = { mode, solids, t: 0 };
  }
  const T = w.t + t;
  // the edge steps must stay finer than the film: at least 0.6 t is left where they cut in deepest
  const n = Math.max(8, Math.ceil(Math.PI / 2 / Math.asin(1 - ((w.t + 0.6 * t) / T) ** 2)));
  const near = dilateBands(ctx, w.solids, T, { raw: true, merge: 0, tolK: EXACT.tolK * t / T, kernel: mode === 'sw' ? [[T, 0]] : ballKernel(T, n) });
  pat.walls = both ? null : { ...w, t: T };
  if (!near) return null;
  // What of it lies inside the solids stays in when it is cut from the empty space: the film alone shares its faces
  // with them, which is slower.
  const [film, rest] = byHeight([near, open, ctx.void], ([n, o, v]) => { const m = R(n.intersect(o)); return [R(m.intersect(v)), R(v.subtract(m))]; });
  return { film, rest };
}
// Removes the selected materials (all when none) inside tool, optionally replacing them with fillMat. With
// a selection, a material that is not etched shields what lies behind it: of the selected material in the
// tool, only the pieces that touch the empty space themselves go (material under a coat of another
// material stays, unless it is connected to an exposed piece).
function etchExposed(ctx, tool, front, mats, fillMat, reach) {
  const bands = Array.isArray(tool);   // bands from dilateBands lie within the area already
  if (!bands) tool = R(tool.intersect(ctx.clip));
  if (!mats?.length) {
    const solidPart = fillMat ? byHeight([tool, ctx.void], ([t, v]) => [R(t.subtract(v))])[0] : null;
    subtractFrom(ctx, tool, null);
    if (fillMat) addSolid(ctx, fillMat, solidPart); else voidPlus(ctx, tool);
    return;
  }
  const eps = Math.min(0.5, reach / 4), near = dilateBands(ctx, [front], eps, { ...EXACT, raw: true });
  const tb = bands ? { min: [0, 0, tool[0].a], max: [ctx.W, ctx.D, tool[tool.length - 1].b] } : tool.boundingBox(), gone = [];
  // Whether the empty space, widened by eps, reaches into piece c. A contact of no real volume is rounding, not an opening.
  const built = new Map();
  const isOpen = c => {
    if (!near) return false;
    const b = c.boundingBox(), key = b.min[2] + ' ' + b.max[2], at = bandsIn(near, b.min[2], b.max[2]);
    if (!at.length) return false;
    if (triCount(at) + c.numTri() < CUT_BANDS) { if (!built.has(key)) built.set(key, buildBands(at)); return R(c.intersect(built.get(key))).volume() > 1e-3; }
    let v = 0; byHeight([c, at], ([x, n]) => { v += R(x.intersect(n)).volume(); return []; });
    return v > 1e-3;
  };
  ctx.solids = ctx.solids.flatMap(s => {
    if (!mats.includes(s.mat) || !overlap(s.m.boundingBox(), tb)) return [s];
    const [piece, rest] = byHeight([s.m, tool], ([m, t]) => [R(m.intersect(t)), R(m.subtract(t))]); if (piece.isEmpty()) return [s];
    const comps = piece.decompose(); comps.forEach(R);
    const open = [], closed = []; for (const c of comps) (isOpen(c) ? open : closed).push(c);
    if (!open.length) return [s];
    gone.push(closed.length ? joinParts(open, true) : piece);
    // Cut with the whole tool, then put the shielded pieces back. Subtracting only the open pieces would
    // be slow: they share their faces with the solid exactly.
    if (!closed.length) return rest.isEmpty() ? [] : [{ mat: s.mat, m: rest }];
    const back = joinParts(closed, true);
    return [{ mat: s.mat, m: rest.isEmpty() ? back : byHeight([rest, back], ([a, b]) => [R(a.add(b))])[0] }];
  });
  for (const g of gone) fillMat ? addSolid(ctx, fillMat, g) : voidPlus(ctx, g);
}
function runStep(ctx, p, matIds) {
  const env = { ...ctx.vEnv, top: ctx.top, bottom: ctx.bottom, W: ctx.W, D: ctx.D };
  const E = x => ev(x, env);
  const { W, D } = ctx;
  if (p.type !== 'liner' && ctx.last) ctx.last.walls = null;   // see linerOnWalls
  if ('mat' in FIELDS_KEYS[p.type] && !matIds.has(p.mat)) throw new Error('재료를 찾을 수 없습니다 — 재료 탭에서 지정하세요');
  switch (p.type) {
    case 'substrate': {
      const t = E(p.t); if (!(t > 0)) throw new Error('두께는 0보다 커야 합니다');
      const z1 = ctx.solids.length ? ctx.bottom : 0;
      const m = box(0, 0, z1 - t, W, D, z1);
      addSolid(ctx, p.mat, m); voidMinus(ctx, m);
      break;
    }
    case 'deposit': {
      const t = E(p.t); if (!(t > 0)) throw new Error('두께는 0보다 커야 합니다');
      const z0 = ctx.solids.length ? ctx.top : 0;
      let m = box(0, 0, z0, W, D, z0 + t);
      // OIS: after a defect is inserted, a flat film only fills empty space (it covers a particle instead of overlapping it).
      if (ctx.defectActive) m = R(m.intersect(ctx.void));
      addSolid(ctx, p.mat, m); voidMinus(ctx, m);
      break;
    }
    case 'stack': {
      const n = Math.round(E(p.n)); if (!(n >= 1 && n <= 1000)) throw new Error('반복 횟수는 1~1000 사이여야 합니다');
      if (!p.m1 || !p.m2) throw new Error('막 1과 막 2의 재료를 지정하세요');
      const layers = [[p.m1, p.t1], [p.m2, p.t2], [p.m3, p.t3]].map(([m, t], i) => {
        if (!m) return null;
        if (!matIds.has(m)) throw new Error(`막 ${i + 1} 재료를 찾을 수 없습니다 — 재료 탭에서 지정하세요`);
        const v = E(t); if (!(v > 0)) throw new Error(`막 ${i + 1} 두께는 0보다 커야 합니다`);
        return [m, v];
      }).filter(Boolean);
      const seq = [];
      for (let k = 0; k < n; k++) seq.push(...layers);
      if (p.cap) seq.push(layers[0]);
      // Neighbouring layers of the same material become one layer, so layers of one material never touch
      // and each material is a single composed solid (far fewer solids for every later step).
      const z0 = ctx.solids.length ? ctx.top : 0, byMat = new Map();
      let z = z0, run = null;
      for (const [m, t] of seq) {
        if (run && run.m === m) run.z1 += t;
        else { run = { m, z0: z, z1: z + t }; (byMat.get(m) ?? byMat.set(m, []).get(m)).push(run); }
        z += t;
      }
      // OIS: after a defect is inserted, the films only fill empty space, like a flat deposit.
      for (const [m, runs] of byMat) {
        let sol = joinParts(runs.map(r => box(0, 0, r.z0, W, D, r.z1)), true);
        if (ctx.defectActive) sol = R(sol.intersect(ctx.void));
        addSolid(ctx, m, sol);
      }
      voidMinus(ctx, box(0, 0, z0, W, D, z));
      break;
    }
    case 'etch': {
      if (!ctx.solids.length) throw new Error('식각할 구조가 없습니다');
      const depth = E(p.depth); if (!(depth > 0)) throw new Error('식각 깊이는 0보다 커야 합니다');
      const zTop = ctx.top, zb = zTop - depth;
      let tool;
      if (p.mask === 'blanket') tool = box(0, 0, zb, W, D, zTop + 10);
      else { const pat = makePattern(ctx, p, E, zTop, zb); ctx.last = pat; tool = pat.tool(0); }
      if (!tool) break;
      const removed = subtractFrom(ctx, tool, p.mats);
      if (p.mats && p.mats.length) removed.forEach(r => voidPlus(ctx, r));
      else voidPlus(ctx, R(tool.intersect(ctx.clip)));
      break;
    }
    case 'liner': {
      const pat = ctx.last; if (!pat) throw new Error('앞쪽에 패턴 식각 단계가 있어야 합니다');
      const t = E(p.t); if (!(t > 0)) throw new Error('두께는 0보다 커야 합니다');
      const mode = p.mode || (p.sw ? 'sw' : 'in');
      const both = mode === 'both';
      const zHi = Math.min(pat.zTop, ctx.top) + (both ? t : 0);   // the surface may be lower than at the etch (CMP)
      if (pat.wide) {
        const film = linerOnWalls(ctx, pat, t, mode, zHi); if (!film) break;
        pat.film = p.mat; addSolid(ctx, p.mat, film.film); ctx.void = film.rest; pat.c += t;
        break;
      }
      let sh;
      {
        const outer = pat.tool(both ? -t : pat.c); if (!outer) break;
        const inn = pat.inner(pat.c, t, mode === 'sw');
        sh = inn ? R(outer.subtract(inn)) : outer;
        sh = R(sh.intersect(box(-1, -1, -ZC, W + 1, D + 1, zHi)));
      }
      const H = changedHoles(ctx, pat, zHi, t);
      if (H && (!both || pat.film)) {
        const parts = [R(sh.subtract(H.region)), ...linerInHoles(ctx, H, pat, t, mode)].filter(m => !m.isEmpty());
        if (!parts.length) break;
        sh = R(joinParts(parts, false));
      }
      if (!sh) break;
      pat.film = p.mat;
      addSolid(ctx, p.mat, R(sh.intersect(ctx.void)));
      voidMinus(ctx, sh);
      pat.c += t;
      break;
    }
    case 'lateral': {
      const d = E(p.d); if (!(d > 0)) throw new Error('깎을 거리는 0보다 커야 합니다');
      if (p.fillMat && !matIds.has(p.fillMat)) throw new Error('채울 재료를 찾을 수 없습니다 — 재료 탭에서 지정하세요');
      if (p.ref === 'surface') {
        // Wet etch from the surfaces exposed now: the selected material within d of the empty space.
        const front = exposedVoid(ctx, p.mats, d); if (!front) break;
        const tool = dilateBands(ctx, [front], d, { ...EXACT, raw: true }); if (!tool) break;
        etchExposed(ctx, tool, front, p.mats, p.fillMat, d);
        if (ctx.last && !p.fillMat) ctx.last.wide = (ctx.last.wide || 0) + d;
        break;
      }
      const pat = ctx.last; if (!pat) throw new Error('앞쪽에 패턴 식각 단계가 있어야 합니다 (그 측벽에서 옆으로 깎습니다). 지금 표면에서 깎으려면 기준을 "노출된 표면"으로 바꾸세요');
      let tool = pat.tool(-d); if (!tool) break;
      tool = sideInHoles(ctx, pat, tool, d, p.side);
      tool = R(tool.intersect(box(-1, -1, p.side ? pat.zb : -ZC, W + 1, D + 1, pat.zTop)));
      tool = openSideOnly(ctx, tool, d, pat.c, pat.zTop); if (!tool) break;
      const filtered = p.mats && p.mats.length;
      // With a fill material the etched material is replaced in place; the empty space stays as it was.
      const solidPart = p.fillMat && !filtered ? R(R(tool.intersect(ctx.clip)).subtract(ctx.void)) : null;
      const removed = subtractFrom(ctx, tool, filtered ? p.mats : null);
      if (p.fillMat) addSolid(ctx, p.fillMat, filtered ? unionOf(removed) : solidPart);
      else if (filtered && ctx.solids.length > 20) {
        // Adding the pieces one by one leaves slivers where they meet the opening, and every later film of a stack of many
        // layers takes them over: take the empty space as what the materials leave instead.
        ctx.void = R(box(0, 0, -ZC, W, D, ZC).subtract(joinParts([...ctx.solids.map(q => q.m), ...(ctx.sealed || [])], false)));
      } else if (filtered) removed.forEach(r => voidPlus(ctx, r));
      else voidPlus(ctx, R(tool.intersect(ctx.clip)));
      if (!p.fillMat) pat.wide = Math.max(pat.wide || 0, d);
      break;
    }
    case 'etchback': {
      const t = E(p.t); if (!(t > 0)) throw new Error('두께는 0보다 커야 합니다');
      // Directional (dry) etch straight down: the selected material within t below the first surface seen
      // from above. Walls and anything under an overhang are not touched, so a 3D coat followed by this
      // leaves spacers on the sidewalls and keeps the film inside side cavities.
      const near = exposedVoid(ctx, p.mats, t); if (!near) break;
      const front = R(ctx.void.intersect(box(-1, -1, near.boundingBox().min[2], W + 1, D + 1, ctx.top + t + 1)));
      const tool = directionalBands(ctx, front, t); if (!tool) break;
      etchExposed(ctx, tool, near, p.mats, null, t);
      break;
    }
    case 'fill': {
      const to = E(p.to);
      const z0 = ctx.solids.length ? ctx.bottom : to - 1;
      if (to <= z0) break;
      if (p.keepOpen) {
        // Fill only the empty space outside the last pattern etch (side cavities); the etched opening stays.
        const pat = ctx.last; if (!pat) throw new Error('앞쪽에 패턴 식각 단계가 있어야 합니다 (그 자리는 비워 둡니다)');
        let m = R(R(ctx.void.trimByPlane([0, 0, -1], -to)).trimByPlane([0, 0, 1], z0));
        const open = pat.tool(0); if (open) m = R(m.subtract(open));
        addSolid(ctx, p.mat, m); voidMinus(ctx, m);
        break;
      }
      const below = R(ctx.void.trimByPlane([0, 0, -1], -to));
      const m = R(below.trimByPlane([0, 0, 1], z0));
      addSolid(ctx, p.mat, m);
      const above = R(ctx.void.trimByPlane([0, 0, 1], to));
      const under = R(ctx.void.trimByPlane([0, 0, -1], -z0));
      ctx.void = joinParts([above, under].filter(x => !x.isEmpty()), true) || R(Mf.cube([0.001, 0.001, 0.001]).translate([-ZC, -ZC, -ZC]));
      break;
    }
    case 'cmp': {
      const z = E(p.to);
      ctx.solids = ctx.solids.flatMap(s => {
        if (s.m.boundingBox().max[2] <= z) return [s];
        const n = R(s.m.trimByPlane([0, 0, -1], -z));
        return n.isEmpty() ? [] : [{ mat: s.mat, m: n }];
      });
      voidPlus(ctx, box(0, 0, z, W, D, ZC));
      break;
    }
    case 'coat': {
      const t = E(p.t), zmin = E(p.zmin); if (!(t > 0)) throw new Error('두께는 0보다 커야 합니다');
      const lim = box(-1, -1, zmin - t, W + 1, D + 1, ZC);
      const tg = ctx.solids.filter(s => (!p.mats?.length || p.mats.includes(s.mat)) && s.m.boundingBox().max[2] > zmin - t)
        .map(s => R(s.m.intersect(lim))).filter(m => !m.isEmpty());
      if (!tg.length) break;
      let dil;
      if (coatMode === 'bands') {
        try { dil = dilateBands(ctx, tg, t, { raw: true }); if (!dil) break; }
        catch (e) { console.warn('3D 코팅: 높이 구간 방식 실패, 기존 방식으로 계산합니다', e); }
      }
      dil ??= R(joinParts(wrapSolids(ctx, tg, t).map(m => dilate(m, t)), false).intersect(ctx.clip));
      // the bottom of the substrate is not an exposed surface (as in exposedVoid): no film under the structure,
      // which would otherwise become the semi-infinite substrate material
      if (Array.isArray(dil)) { dil = bandsIn(dil, ctx.bottom, Infinity); if (!dil.length) break; }
      else dil = R(dil.intersect(box(-ZC, -ZC, ctx.bottom, ctx.W + ZC, ctx.D + ZC, ZC)));
      const [film, rest] = byHeight([dil, ctx.void], ([d, v]) => [R(d.intersect(v)), R(v.subtract(d))]);
      addSolid(ctx, p.mat, film); ctx.void = rest;
      break;
    }
    case 'place': {
      const z0 = E(p.z0), hh = E(p.h); if (!(hh > 0)) throw new Error('높이는 0보다 커야 합니다');
      let unit, ext;
      if (p.shape === 'box') {
        const sx = E(p.sx), sy = E(p.sy); if (!(sx > 0 && sy > 0)) throw new Error('크기는 0보다 커야 합니다');
        unit = R(R(R(Mf.cube([sx, sy, hh], true)).rotate([0, 0, E(p.ang)])).translate([0, 0, hh / 2])); ext = Math.hypot(sx, sy) / 2 + 1;
      } else {
        const r = E(p.r); if (!(r > 0)) throw new Error('반경은 0보다 커야 합니다');
        unit = R(Mf.cylinder(hh, r, r, 48)); ext = r + 1;
        if (p.shape === 'tube') { const ri = E(p.rin); if (ri > 0 && ri < r) unit = R(unit.subtract(R(R(Mf.cylinder(hh + 2, ri, ri, 48)).translate([0, 0, -1])))); }
      }
      const pts = gridPts(ctx, E(p.pX), E(p.pY), E(p.offX), E(p.offY), E(p.shift), ext);
      const shape = unionOf(pts.map(([x, y]) => R(unit.translate([x, y, z0]))));
      if (!shape) break;
      const cl = R(shape.intersect(ctx.clip));
      if (p.over) { subtractFrom(ctx, cl, []); addSolid(ctx, p.mat, cl); }
      else addSolid(ctx, p.mat, R(cl.intersect(ctx.void)));
      voidMinus(ctx, cl);
      break;
    }
    case 'flip': {
      if (!ctx.solids.length) throw new Error('뒤집을 구조가 없습니다');
      // A rotation, not a mirror, so the structure keeps its handedness. [bottom, top] maps onto itself.
      // Transforms are lazy in manifold, so this costs almost nothing until the meshes are needed.
      const zs = ctx.top + ctx.bottom, alongY = p.axis === 'y';
      const f = m => R(R(m.rotate(alongY ? [0, 180, 0] : [180, 0, 0])).translate(alongY ? [W, 0, zs] : [0, D, zs]));
      ctx.solids = ctx.solids.map(s => ({ mat: s.mat, m: f(s.m) }));
      ctx.void = f(ctx.void);
      if (ctx.sealed) ctx.sealed = ctx.sealed.map(f);   // closed cavities (defects.js openSealed)
      ctx.last = null;
      break;
    }
    default: throw new Error(`알 수 없는 공정 종류입니다: ${p.type}`);
  }
}
const FIELDS_KEYS = Object.fromEntries(Object.entries(FIELDS).map(([t, fs]) => [t, Object.fromEntries(fs.map(f => [f.k, 1]))]));
// The height where a solid really ends. An etch can leave a sheet of no thickness standing (two faces on one another), which
// has no volume but would count as the top of the structure for the next fill or etch.
function realTop(m) {
  const z1 = m.boundingBox().max[2], AREA = 0.01;
  if (R(m.slice(z1 - 1e-3)).area() > AREA) return z1;
  const g = m.getMesh(), z = new Set();
  for (let i = 2; i < g.vertProperties.length; i += g.numProp) z.add(g.vertProperties[i]);
  const h = [...z].sort((a, b) => b - a);
  for (let k = 0; k + 1 < h.length && k < 300; k++) if (h[k] - h[k + 1] > 2e-3 && R(m.slice((h[k] + h[k + 1]) / 2)).area() > AREA) return k ? h[k] : z1;
  return z1;
}
function updateBounds(ctx) {
  for (let n = 0; n < 50 && ctx.solids.length; n++) {
    const s = ctx.solids.reduce((a, b) => (b.m.boundingBox().max[2] > a.m.boundingBox().max[2] ? b : a));
    const z = realTop(s.m); if (z >= s.m.boundingBox().max[2] - 1e-3) break;
    const m = R(s.m.trimByPlane([0, 0, -1], -z)); ctx.solids = ctx.solids.map(x => (x === s ? { ...x, m } : x));
  }
  let top = -Infinity, bot = Infinity;
  for (const s of ctx.solids) { const b = s.m.boundingBox(); top = Math.max(top, b.max[2]); bot = Math.min(bot, b.min[2]); }
  if (!isFinite(top)) { top = 0; bot = 0; }
  ctx.top = top; ctx.bottom = bot; ctx.U = null;
}

const CONDUCTORS = new Set(['si', 'poly', 'tin', 'w', 'be', 'te', 'sige', 'epi', 'co']);

export {
  uid, mod, fmt, ev, varEnv, DEFAULTS, TYPE_INFO, MAT_LIB, TEMPLATES, normalize, FIELDS, FIELDS_KEYS, CONDUCTORS,
  initManifold, mf, setReg, R, box, addSolid, voidMinus, voidPlus, subtractFrom, runStep, updateBounds, realTop, isDead, gridPts, ZC,
};
