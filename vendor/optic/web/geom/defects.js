// Defect steps: local changes inserted between process steps. Each kind edits the build context with the same
// helpers the Studio engine uses, so later process steps (fill, etch, CMP, coat, ...) act on the defect too.
import { ev, mf, R, box, addSolid, voidMinus, voidPlus, subtractFrom, pushBand, buildBands, realTop, ZC } from './studio.js';

export const DEFECT_KINDS = {
  particle: { label: '파티클', desc: '표면 위(또는 지정 높이)에 놓인 구/박스. 이후 막이 덮으면 매립 파티클이 됩니다.' },
  bridge:   { label: '브릿지 (BRG)', desc: '패턴 사이를 잇는 재료 덩어리 (단락). "대신할 재료"를 고르면 그 재료 자리만 채웁니다 (예: 홀 사이 막만 → 홀 속은 그대로). 아래 "홀 사이에 맞추기"로 이웃한 두 홀 사이에 바로 놓을 수 있습니다.' },
  open:     { label: '단선', desc: '선택한 재료를 국소적으로 끊습니다. 빈 공간 또는 다른 재료로 채움.' },
  void:     { label: '보이드', desc: '재료 내부의 빈 공간. 구 · 정육면체는 지름 하나로, 타원체 · 직육면체 · 세운 원기둥은 X · Y · Z 크기를 따로 정합니다 (넓적한 박리형, 위아래로 긴 기둥형 등). 회전각은 Z축 둘레로 돌립니다.' },
  residue:  { label: '잔류물', desc: '표면 위 얇은 막 조각.' },
  plug:     { label: '홀 메움 · 막힘 (Not open)', desc: '홀(또는 트렌치) 안쪽을 지정 재료로 메웁니다. 빈 홀을 바닥부터/입구부터 일정 높이만큼 막거나(덜 열린 홀 = Not open), 홀 속 재료(예: 컨택 폴리)를 다른 재료로 바꿔 "막힌 컨택"을 만듭니다. 입구를 막으면 그 아래는 이후 매립되지 않고 빈 공간으로 남습니다. 홀 밖은 건드리지 않습니다.' },
  holecd:   { label: '홀 CD 변화', desc: '홀 하나의 지름을 깊이 범위에서 바꿉니다 (+ 커짐: 벽이 깎임, − 작아짐: 주변 막으로 채움). 홀 식각 직후에 넣으면 이후 라이너·매립이 바뀐 홀을 그대로 따라갑니다. 이미 채워진 홀이면 "홀 속 재료"를 고르세요.' },
  swap:     { label: '재료 치환 (결정성·조성 변화)', desc: '홀(기둥) 하나 안의 지정 재료를 다른 재료로 바꿉니다. 모양은 그대로이고 n, k만 바뀝니다 (예: 채널 poly → a-Si, 결정화 덜 된 부분). 깊이 범위로 기둥 전체·위쪽·아래쪽·중간 일부를, 방위각 범위로 한쪽 벽만 지정할 수 있습니다. 바꿀 재료는 2단계에서 아무 광학 재료(문헌값, 측정값, 섞은 재료)로 지정합니다.' },
  unetch:   { label: '홀 미식각 (Unetch)', desc: '홀 하나가 덜 식각되어 바닥 쪽에 원래 막이 남은 불량입니다. 남은 구간은 그 높이의 원래 막으로 채웁니다 (ON 적층이면 SiO₂·SiN이 원래 두께대로 교대로 남음). "남길 재료"를 고르면 그 재료 하나로 채웁니다. 높이는 홀 바닥부터의 남은 높이, 홀 맨 위부터의 실제 식각 깊이, 또는 남은 막 윗면 Z(단면 클릭)로 정합니다. 홀 식각 직후에 넣으면 이후 라이너·매립이 얕아진 홀을 따라갑니다.' },
  skip:     { label: '국소 공정 누락 (이 자리만 직전 공정 안 됨)', desc: '이 결함을 넣은 공정 단계가 지정한 영역에서만 일어나지 않은 불량입니다. 영역 안은 그 단계 직전의 구조로 되돌아갑니다. 측면 식각 단계 뒤에 넣으면 그 자리만 옆으로 파이지 않고, 라인·홀 식각 단계 뒤에 넣으면 그 자리만 식각되지 않습니다 (위·아래 Z로 높이를 제한하면 덜 식각됨). 라이너·에치백·매립 뒤에도 같습니다. 이후 공정은 바뀐 구조를 그대로 따라갑니다.' },
  holeshift: { label: '홀 위치 이탈 · 기울어짐', desc: '홀 하나를 옆으로 옮기고(맨 위 기준 X·Y) 깊이에 따라 기울입니다 (이탈량 = tan(기울기) × 홀 위에서의 깊이). 비워진 자리는 주변 막으로 채웁니다. 홀 식각 직후에 넣으면 이후 공정이 옮겨진 홀을 따라갑니다.' },
};

export const DEFECT_DEFAULTS = {
  particle: { mat: 'w', shape: 'sphere', x: 'W/2', y: 'D/2', d: '30', z0: 'top' },
  bridge:   { mat: 'w', x: 'W/2', y: 'D/2', len: '30', w: '12', h: '20', ang: '0', z0: 'top-20', mats: [] },
  open:     { x: 'W/2', y: 'D/2', len: '20', w: '30', depth: '20', z1: '', ang: '0', mats: [], fill: '' },
  void:     { shape: 'sphere', x: 'W/2', y: 'D/2', z: 'top-30', d: '20', sx: '60', sy: '60', sz: '20', ang: '0' },
  residue:  { mat: 'ox', x: 'W/2', y: 'D/2', sx: '60', sy: '40', t: '5', z0: 'top' },
  plug:     { mat: 'ox', target: [], from: 'bottom', h: '30', r: '15', snap: true, x: 'W/2', y: 'D/2' },
  holecd:   { delta: '3', d0: '0', d1: '100000', mat: '', target: [], r: '60', snap: true, x: 'W/2', y: 'D/2', dz: '5' },
  swap:     { target: [], mat: '', ref: 'top', d0: '0', d1: '100000', a0: '0', a1: '360', r: '60', snap: true, x: 'W/2', y: 'D/2' },
  holeshift: { dx: '10', dy: '0', tilt: '0', az: '0', d0: '0', d1: '100000', mat: '', target: [], r: '60', snap: true, x: 'W/2', y: 'D/2', dz: '5' },
  unetch:   { ref: 'bottom', h: '200', mat: '', r: '60', snap: true, x: 'W/2', y: 'D/2', dz: '5' },
  skip:     { shape: 'box', len: '40', w: '40', ang: '0', r: '30', z0: '', z1: '', keep: '', snap: true, x: 'W/2', y: 'D/2' },
};

export const DEFECT_FIELDS = {
  particle: [['mat', '재료', 'mat'], ['shape', '모양', 'select', [['sphere', '구'], ['box', '정육면체']]], ['d', '지름 (nm)'],
    ['x', 'X 위치'], ['y', 'Y 위치'], ['z0', '바닥 Z (top = 그 시점 표면)']],
  bridge: [['mat', '재료', 'mat'], ['mats', '대신할 재료 (선택 안 하면 전부)', 'mats'], ['len', '길이 (nm)'], ['w', '폭 (nm)'], ['h', '높이 (nm)'], ['ang', '회전각 (°)'],
    ['x', 'X 위치'], ['y', 'Y 위치'], ['z0', '바닥 Z']],
  open: [['mats', '끊을 재료 (선택 안 하면 전부)', 'mats'], ['fill', '채울 재료 (비우면 빈 공간)', 'mat?'], ['len', 'X 길이 (회전 0°일 때, nm)'],
    ['w', 'Y 폭 (회전 0°일 때, nm)'], ['depth', '두께 (윗면부터 아래로, nm)'], ['z1', '윗면 Z (비우면 그 시점 표면; 묻힌 선은 단면 클릭이나 "높이에 맞추기")', 'expr?'],
    ['ang', '회전각 (°)'], ['x', 'X 위치'], ['y', 'Y 위치']],
  void: [['shape', '모양', 'select', [['sphere', '구'], ['box', '정육면체'], ['ellipsoid', '타원체 (X · Y · Z 크기)'], ['cuboid', '직육면체 (X · Y · Z 크기)'], ['cyl', '세운 원기둥 (지름 = X 크기, 높이 = Z 크기)']]],
    ['d', '지름 (nm, 구 · 정육면체)'], ['sx', 'X 크기 (nm, 타원체 · 직육면체 · 원기둥 지름)'], ['sy', 'Y 크기 (nm, 타원체 · 직육면체)'], ['sz', 'Z 크기 · 높이 (nm, 타원체 · 직육면체 · 원기둥)'],
    ['ang', '회전각 (°, Z축 둘레; 타원체 · 직육면체)'], ['x', 'X 위치'], ['y', 'Y 위치'], ['z', '중심 Z']],
  residue: [['mat', '재료', 'mat'], ['sx', 'X 크기'], ['sy', 'Y 크기'], ['t', '두께 (nm)'], ['x', 'X 위치'], ['y', 'Y 위치'], ['z0', '바닥 Z']],
  plug: [['mat', '메울 재료', 'mat'], ['target', '메울 대상 (선택 안 하면 홀 속 빈 공간)', 'mats'],
    ['from', '메우는 방향', 'select', [['bottom', '바닥부터 (덜 열린 홀, 바닥 잔류물)'], ['top', '입구부터 (입구 막힘)'], ['full', '전체 (완전히 막힌 홀)']]],
    ['h', '메울 높이 (nm, 전체면 무시)'], ['r', '찾을 반지름 (nm, 홀보다 약간 크게)'], ['snap', '홀 중심에 자동으로 맞춤', 'bool'], ['x', 'X 위치'], ['y', 'Y 위치']],
  holecd: [['delta', 'CD 변화 (nm, 반지름; + 커짐, − 작아짐)'], ['d0', '시작 깊이 (홀 맨 위에서 nm)'], ['d1', '끝 깊이 (홀 맨 위에서 nm, 홀보다 크면 바닥까지)'],
    ['mat', '비워진 자리를 채울 재료 (비우면 그 깊이의 주변 막)', 'mat?'], ['target', '홀 속 재료 (선택 안 하면 빈 홀)', 'mats'],
    ['r', '찾을 반지름 (nm, 홀보다 약간 크게)'], ['snap', '홀 중심에 자동으로 맞춤', 'bool'], ['x', 'X 위치'], ['y', 'Y 위치'], ['dz', '깊이 띠 두께 (nm, 경사진 홀 근사)']],
  swap: [['target', '바뀌는 재료 (예: 채널 poly)', 'mats'], ['mat', '바뀐 재료 (예: a-Si; 2단계에서 광학 재료 지정)', 'mat'],
    ['ref', '깊이 기준', 'select', [['top', '바뀌는 재료의 맨 위부터'], ['bottom', '바뀌는 재료의 맨 아래부터 (높이)']]],
    ['d0', '시작 (nm)'], ['d1', '끝 (nm, 재료보다 크면 끝까지)'], ['a0', '방위각 시작 (°, +X = 0)'], ['a1', '방위각 끝 (°, 0–360이면 둘레 전체)'],
    ['r', '찾을 반지름 (nm, 홀보다 약간 크게)'], ['snap', '홀 중심에 자동으로 맞춤', 'bool'], ['x', 'X 위치'], ['y', 'Y 위치']],
  unetch: [['ref', '높이 기준', 'select', [['bottom', '남은 높이 (홀 바닥부터)'], ['depth', '실제 식각 깊이 (홀 맨 위부터)'], ['z', '남은 막 윗면 Z (단면 클릭)']]],
    ['h', '값 (nm; 기준에 따라 남은 높이 · 식각 깊이 · Z)'], ['mat', '남길 재료 (비우면 그 높이의 원래 막)', 'mat?'],
    ['r', '찾을 반지름 (nm, 홀보다 약간 크게)'], ['snap', '홀 중심에 자동으로 맞춤', 'bool'], ['x', 'X 위치'], ['y', 'Y 위치'], ['dz', '경사진 홀 근사 띠 두께 (nm)']],
  skip: [['shape', '영역 모양', 'select', [['box', '사각형 (라인·트렌치 한 토막, 측면 식각 한 곳)'], ['cyl', '원기둥 (홀 하나)']]],
    ['len', 'X 길이 (사각형, 회전 0°일 때, nm)'], ['w', 'Y 폭 (사각형, 회전 0°일 때, nm)'], ['ang', '회전각 (사각형, °)'], ['r', '반지름 (원기둥, nm)'],
    ['z0', '아래 Z (비우면 맨 아래까지)', 'expr?'], ['z1', '위 Z (비우면 맨 위까지)', 'expr?'],
    ['keep', '바닥에서 남은 두께 (nm — 덜 식각·덜 파임; 넣으면 아래·위 Z 대신 직전 공정이 바꾼 곳의 바닥부터 이 두께만 되돌림)', 'expr?'],
    ['snap', '직전 공정이 바꾼 곳의 가운데로 맞춤 (라인 폭 방향·홀 중심)', 'bool'], ['x', 'X 위치'], ['y', 'Y 위치']],
  holeshift: [['dx', '이탈 X (nm, 홀 맨 위)'], ['dy', '이탈 Y (nm, 홀 맨 위)'], ['tilt', '기울기 (°)'], ['az', '기울기 방향 (°, +X = 0)'], ['d0', '시작 깊이 (홀 맨 위에서 nm)'], ['d1', '끝 깊이 (홀 맨 위에서 nm, 홀보다 크면 바닥까지)'],
    ['mat', '비워진 자리를 채울 재료 (비우면 그 깊이의 주변 막)', 'mat?'], ['target', '홀 속 재료 (선택 안 하면 빈 홀)', 'mats'],
    ['r', '찾을 반지름 (nm, 홀보다 약간 크게)'], ['snap', '홀 중심에 자동으로 맞춤', 'bool'], ['x', 'X 위치'], ['y', 'Y 위치'], ['dz', '깊이 띠 두께 (nm, 경사진 홀 근사)']],
};

function solidShape(shape, d) {
  const { Mf } = mf();
  return shape === 'box' ? R(Mf.cube([d, d, d], true)) : R(Mf.sphere(d / 2, 48));
}
function rotBox(sx, sy, sz, ang) {
  const { Mf } = mf();
  return R(R(Mf.cube([sx, sy, sz], true)).rotate([0, 0, ang]));
}

// Local step skip: inside a region the step this defect follows did not happen. ctx.prev is the state just before
// that step (build.js); inside the region its solids and empty space replace the current ones, outside nothing
// changes. With snap the region is centred on what the step changed near (x, y) (the line across its width, a hole
// on its axis), so the region does not need to be placed exactly.
function skipStep(ctx, p, E) {
  const prev = ctx.prev;
  if (!prev) throw new Error('되돌릴 직전 공정이 없습니다 — 첫 공정 단계(기판) 뒤에는 넣을 수 없습니다');
  const { Mf } = mf();
  const blank = v => v === '' || v == null;
  // keep: only the bottom `keep` nm of what the step changed goes back (a shallower etch); found after the region
  // has settled at full height, so z0 / z1 are not used then
  const keep = blank(p.keep) ? null : E(p.keep);
  if (keep != null && !(keep > 0)) throw new Error('남은 두께는 0보다 커야 합니다');
  let za = keep != null || blank(p.z0) ? -ZC : E(p.z0), zb = keep != null || blank(p.z1) ? ZC : E(p.z1);
  if (!(zb > za)) throw new Error('높이 범위가 비어 있습니다 (아래 Z < 위 Z)');
  const cyl = p.shape === 'cyl', L = E(p.len), w = E(p.w), ang = E(p.ang || '0'), r = E(p.r);
  if (cyl ? !(r > 0) : !(L > 0 && w > 0)) throw new Error('영역 크기는 0보다 커야 합니다');
  const region = (cx, cy) => R((cyl ? R(R(Mf.cylinder(zb - za, r, r, 64)).translate([cx, cy, za])) : R(rotBox(L, w, zb - za, ang).translate([cx, cy, (za + zb) / 2]))).intersect(ctx.clip));
  // where the step changed the structure inside a region: the empty space it opened or filled, and material swaps
  const changed = G => {
    const parts = [R(R(ctx.void.intersect(G)).subtract(prev.void)), R(R(prev.void.intersect(G)).subtract(ctx.void))];
    const mats = new Set([...ctx.solids, ...prev.solids].map(s => s.mat));
    for (const m of mats) {
      const cur = ctx.solids.filter(s => s.mat === m).map(s => R(s.m.intersect(G))).filter(x => !x.isEmpty());
      const old = prev.solids.filter(s => s.mat === m).map(s => R(s.m.intersect(G))).filter(x => !x.isEmpty());
      const c = cur.length ? R(Mf.union(cur)) : null, o = old.length ? R(Mf.union(old)) : null;
      if (c && o) parts.push(R(c.subtract(o)), R(o.subtract(c))); else if (c || o) parts.push(c || o);
    }
    const nz = parts.filter(x => x.volume() > 1e-3);
    return nz.length ? R(Mf.union(nz)) : null;
  };
  let cx = E(p.x), cy = E(p.y), G = region(cx, cy), C = changed(G);
  if (!C) throw new Error('이 영역에서 직전 공정이 바꾼 것이 없습니다 — 위치·크기를 확인하거나, 되돌릴 공정 단계 바로 뒤에 넣으세요');
  if (p.snap) {
    for (let it = 0; it < 6; it++) {            // until the centre settles (a first pass may see part of the change)
      const b = C.boundingBox(), nx = (b.min[0] + b.max[0]) / 2, ny = (b.min[1] + b.max[1]) / 2;
      const moved = Math.hypot(nx - cx, ny - cy);
      cx = nx; cy = ny; G = region(cx, cy); C = changed(G);
      if (!C) throw new Error('가운데 맞춤 후 직전 공정이 바꾼 곳을 찾지 못했습니다 — 영역을 키우거나 맞춤을 끄세요');
      if (moved < 0.05) break;
    }
  }
  if (keep != null) {
    const z = C.boundingBox().min[2];
    za = z - 0.01; zb = z + keep;
    G = region(cx, cy); C = changed(G);
    if (!C) throw new Error('바닥에서 남은 두께 안에서 직전 공정이 바꾼 것을 찾지 못했습니다');
  }
  subtractFrom(ctx, G, []);
  for (const s of prev.solids) addSolid(ctx, s.mat, R(s.m.intersect(G)));
  ctx.void = R(R(ctx.void.subtract(G)).add(R(prev.void.intersect(G))));
  ctx.sealed = [...(ctx.sealed || []).map(m => R(m.subtract(G))), ...(prev.sealed || []).map(m => R(m.intersect(G)))].filter(m => !m.isEmpty());
  const b = C.boundingBox();
  return [b.min[0], b.min[1], b.min[2], b.max[0], b.max[1], b.max[2]];
}

// One hole out of the solids found around (x, y): the piece nearest to that point, and the pieces that lie in the same
// hole (films inside one another), so that neighbours within the search radius stay as they are.
function nearestHole(list, x, y) {
  const bs = list.map(m => { const { min: a, max: b } = m.boundingBox(); return { m, a, b, d: Math.hypot(Math.max(a[0] - x, 0, x - b[0]), Math.max(a[1] - y, 0, y - b[1])), c: Math.hypot((a[0] + b[0]) / 2 - x, (a[1] + b[1]) / 2 - y) }; });
  const p = bs.reduce((q, s) => (s.d < q.d - 1e-3 || (s.d < q.d + 1e-3 && s.c < q.c) ? s : q)), area = s => (s.b[0] - s.a[0]) * (s.b[1] - s.a[1]);
  const over = (s, t) => Math.max(0, Math.min(s.b[0], t.b[0]) - Math.max(s.a[0], t.a[0])) * Math.max(0, Math.min(s.b[1], t.b[1]) - Math.max(s.a[1], t.a[1]));
  return bs.filter(s => s === p || over(s, p) > 0.5 * Math.min(area(s), area(p))).map(s => s.m);
}
// The parts of the empty space v that reach highest: open to the surface. A mouth closed by a film can have a sheet of no
// thickness left up to the surface; it does not count.
function openParts(v) {
  const comps = v.decompose().map(R).filter(m => m.volume() > 1e-3).map(m => { const z = realTop(m); return z < m.boundingBox().max[2] - 1e-3 ? R(m.trimByPlane([0, 0, -1], -z)) : m; });
  const top = m => m.boundingBox().max[2], zt = Math.max(...comps.map(top));
  return comps.filter(m => top(m) > zt - 0.01);
}
const MERGED = '찾을 반지름 안에서 이웃 홀까지 이어져 있어 여러 홀이 함께 바뀝니다 — 반지름을 홀보다 약간 크게 줄이세요';
// Whether what was found fills the search cylinder both ways: then it goes on into the neighbours.
const fillsSearch = (lo, hi, r) => hi[0] - lo[0] > 2 * r - 0.5 && hi[1] - lo[1] > 2 * r - 0.5;

// The hole near (x, y): the open empty space (or the listed materials) inside a search cylinder of radius r,
// optionally re-centered on what was found. Returns { V (the hole, one solid), cx, cy, lo, hi }.
function findHole(ctx, p, E, matIds) {
  const { Mf } = mf();
  const r = E(p.r); if (!(r > 0)) throw new Error('찾을 반지름은 0보다 커야 합니다');
  const target = (p.target || []).filter(m => matIds.has(m));
  const z0 = ctx.bottom + 0.01, z1 = ctx.top;
  const cyl = (cx, cy) => R(R(R(Mf.cylinder(z1 - z0, r, r, 64)).translate([cx, cy, z0])).intersect(ctx.clip));
  const inside = (c, x, y) => {
    if (!target.length) {
      const v = R(c.intersect(ctx.void)), open = v.isEmpty() ? [] : openParts(v);
      return open.length ? nearestHole(open, x, y)[0] : null;
    }
    const parts = ctx.solids.filter(s => target.includes(s.mat)).map(s => R(s.m.intersect(c))).filter(m => !m.isEmpty());
    if (!parts.length) return null;
    const near = nearestHole(R(Mf.union(parts)).decompose().map(R), x, y);
    return near.length === 1 ? near[0] : R(Mf.compose(near));
  };
  let cx = E(p.x), cy = E(p.y), V = inside(cyl(cx, cy), cx, cy);
  if (!V) throw new Error(`이 위치(반지름 ${r} nm 원기둥 안)에 ${target.length ? '지정한 재료' : '빈 공간(홀)'}가 없습니다 — X·Y 위치·반지름을 확인하거나, 홀 식각 직후에 넣으세요`);
  if (p.snap) {
    for (let it = 0; it < 6; it++) {            // until the center settles (a first pass may see part of the hole)
      const b = V.boundingBox(), nx = (b.min[0] + b.max[0]) / 2, ny = (b.min[1] + b.max[1]) / 2;
      const moved = Math.hypot(nx - cx, ny - cy);
      cx = nx; cy = ny;
      V = inside(cyl(cx, cy), cx, cy);
      if (!V) throw new Error('홀 중심 맞춤 후 홀을 찾지 못했습니다 — 반지름을 늘려 보세요');
      if (moved < 0.05) break;
    }
  }
  const b = V.boundingBox();
  if (fillsSearch(b.min, b.max, r)) ctx.note = MERGED;
  return { V, cx, cy, lo: b.min, hi: b.max, target };
}

// Material around a hole cross-section cs at height z (largest area in a thin ring outside it), and the hole's own
// material there (largest area of the target materials inside it; null = empty).
function ringMaterial(ctx, cs, z, exclude) {
  const ring = R(R(cs.offset(3, 'Round', 2, 32)).subtract(cs));
  let best = null, area = 0;
  for (const s of ctx.solids) {
    if (exclude.includes(s.mat)) continue;
    const b = s.m.boundingBox();
    if (z <= b.min[2] || z >= b.max[2]) continue;
    const sl = R(s.m.slice(z));
    const a = R(sl.intersect(ring)).area();
    if (a > area) { area = a; best = s.mat; }
  }
  return best;
}
function holeMaterial(ctx, cs, z, target) {
  if (!target.length) return null;
  let best = null, area = 0;
  for (const s of ctx.solids) {
    if (!target.includes(s.mat)) continue;
    const b = s.m.boundingBox();
    if (z <= b.min[2] || z >= b.max[2]) continue;
    const a = R(R(s.m.slice(z)).intersect(cs)).area();
    if (a > area) { area = a; best = s.mat; }
  }
  return best;
}

// Closed cavities (a buried void, a cut under later films, the hole below a plugged mouth) are kept in ctx.sealed, apart
// from the empty space films, fills and wet etches reach (ctx.void). As soon as a step opens one (a hole etched into it,
// a CMP down to it) it joins that space. trim: solids may have been put into the cavities (particles, placed shapes).
const T_OPEN = 0.05;                                            // nm: closer than this counts as open to each other
function touchesVoid(ctx, m) {
  const b = m.boundingBox(), e = 2 * T_OPEN;
  for (const i of [0, -1, 1]) for (const j of [0, -1, 1]) {     // across the sides too: the area repeats
    if ((i || j) && !ctx.periodic) continue;
    const sx = i * ctx.W, sy = j * ctx.D;
    if (b.max[0] + sx < -e || b.min[0] + sx > ctx.W + e || b.max[1] + sy < -e || b.min[1] + sy > ctx.D + e) continue;
    const near = R(ctx.void.intersect(box(b.min[0] + sx - e, b.min[1] + sy - e, b.min[2] - e, b.max[0] + sx + e, b.max[1] + sy + e, b.max[2] + e)));
    if (near.isEmpty()) continue;
    for (const [dx, dy, dz] of [[0, 0, 0], [1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1]])
      if (R(near.intersect(R(m.translate([sx + dx * T_OPEN, sy + dy * T_OPEN, dz * T_OPEN])))).volume() > 1e-3) return true;
  }
  return false;
}
export function openSealed(ctx, trim) {
  if (!ctx.sealed?.length) return;
  let list = ctx.sealed;
  if (trim) list = list.map(m => { for (const s of ctx.solids) { const c = R(s.m.intersect(m)); if (c.volume() > 1e-3) m = R(m.subtract(c)); } return m; });
  list = list.filter(m => m.volume() > 1e-3);
  for (let go = true; go && list.length;) {                      // one that opens may open the next
    go = false;
    list = list.filter(m => { if (!touchesVoid(ctx, m)) return true; voidPlus(ctx, m); go = true; return false; });
  }
  ctx.sealed = list;
}
// Newly emptied space: part of the open space when it touches it, else a closed cavity.
function emptied(ctx, pieces) { (ctx.sealed ??= []).push(...pieces.filter(m => !m.isEmpty())); openSealed(ctx); }

// Hole CD change / displacement, band by band: the hole's cross-section at each band is offset (CD) or moved
// (shift); where the hole grows the old material goes (empty, or the hole's material), where it leaves the
// surrounding film (or the chosen material) comes back.
// Height ranges, joined where they follow each other, and the part of the hole H within them.
function addRange(list, a, b) { const p = list[list.length - 1]; if (p && Math.abs(p[1] - a) < 1e-6) p[1] = b; else list.push([a, b]); }
function rangesOf(H, list) {
  const parts = list.map(([a, b]) => R(H.V.intersect(box(H.lo[0] - 1, H.lo[1] - 1, a, H.hi[0] + 1, H.hi[1] + 1, b)))).filter(m => !m.isEmpty());
  return parts.length === 1 ? parts[0] : R(mf().Mf.union(parts));
}
function holeEdit(ctx, p, E, matIds, kind) {
  const H = findHole(ctx, p, E, matIds);
  const top = H.hi[2], bottom = H.lo[2];
  const za = Math.max(bottom, top - (p.d1 === '' || p.d1 == null ? top - bottom : E(p.d1)));
  const zb = Math.min(top, top - E(p.d0 || '0'));
  if (!(zb > za)) throw new Error('깊이 범위가 비어 있습니다 (시작 < 끝)');
  const dz = Math.max(0.5, E(p.dz || '5'));
  const n = Math.max(1, Math.ceil((zb - za) / dz)), h = (zb - za) / n;
  if (p.mat) { if (!matIds.has(p.mat)) throw new Error(`재료 '${p.mat}'가 프로젝트에 없습니다`); }
  const delta = kind === 'holecd' ? E(p.delta) : 0;
  const dx = kind === 'holeshift' ? E(p.dx) : 0, dy = kind === 'holeshift' ? E(p.dy) : 0;
  if (kind === 'holeshift' && !(Math.abs(E(p.tilt)) <= 80)) throw new Error('기울기는 -80°에서 80° 사이여야 합니다');
  const tl = kind === 'holeshift' ? Math.tan(E(p.tilt) * Math.PI / 180) : 0, az = kind === 'holeshift' ? E(p.az) * Math.PI / 180 : 0;
  const grow = new Map(), fill = new Map(), all = [];    // material ('' = empty) -> bands of the new hole, height ranges
  const of = (map, k) => { if (!map.has(k)) map.set(k, []); return map.get(k); };
  for (let k = 0; k < n; k++) {
    const z0 = za + k * h, zm = z0 + h / 2;
    const cs = R(H.V.slice(zm));
    if (cs.isEmpty()) continue;
    let ncs;
    if (kind === 'holecd') ncs = R(R(cs.offset(delta, 'Round', 2, 48)).simplify(0.03));   // as the pattern's own offsets: without it every corner became four
    else { const s = (top - zm) * tl; ncs = R(cs.translate([dx + s * Math.cos(az), dy + s * Math.sin(az)])); }
    // the new hole is stepped (dz), the old one can be sloped: both are compared as solids below. Comparing their
    // middle slices left hair-thin rings of the wall standing in the hole, and a later film grew on them.
    if (!R(ncs.subtract(cs)).isEmpty()) pushBand(of(grow, holeMaterial(ctx, cs, zm, H.target) || ''), z0, z0 + h, ncs);
    if (!R(cs.subtract(ncs)).isEmpty()) { const m = p.mat || ringMaterial(ctx, cs, zm, H.target); if (m) { addRange(of(fill, m), z0, z0 + h); pushBand(all, z0, z0 + h, ncs); } }
  }
  // the hole grows: whatever was there goes, the hole's content (or empty space) takes its place
  for (const [mat, list] of grow) {
    if (!mat) {
      // an empty hole: cut out in short lengths, so that each film only meets the part of the hole beside it (a tall
      // stack has many films)
      for (let q = 0; q < list.length; q += 12) subtractFrom(ctx, R(buildBands(list.slice(q, q + 12)).intersect(ctx.clip)), []);
      voidPlus(ctx, R(buildBands(list).intersect(ctx.clip)));
      continue;
    }
    const g = R(R(buildBands(list).subtract(H.V)).intersect(ctx.clip));
    if (g.isEmpty()) continue;
    subtractFrom(ctx, g, []); addSolid(ctx, mat, g); voidMinus(ctx, g);
  }
  // the hole leaves: the film comes back
  const now = buildBands(all);
  for (const [mat, list] of fill) {
    let f = R(rangesOf(H, list).intersect(ctx.clip));
    if (now) f = R(f.subtract(now));
    if (f.isEmpty()) continue;
    if (H.target.length) subtractFrom(ctx, f, []);             // an empty hole holds nothing to take out
    addSolid(ctx, mat, f); voidMinus(ctx, f);
  }
  const m = Math.abs(delta) + Math.hypot(dx, dy) + Math.abs(tl) * (top - za) + 2;
  return [H.lo[0] - m, H.lo[1] - m, za, H.hi[0] + m, H.hi[1] + m, zb];
}

// Unetch: the hole stopped short. From its bottom up to the new bottom the hole is filled again, band by band,
// with the film around it at that height (or one chosen material). Bands follow the films' horizontal faces, so an
// oxide/nitride stack comes back layer by layer at its own thicknesses; within a film they are at most dz thick so
// a tapered hole is followed.
function unetch(ctx, p, E, matIds) {
  const H = findHole(ctx, p, E, matIds);
  const top = H.hi[2], bottom = H.lo[2], v = E(p.h);
  const zb = p.ref === 'z' ? v : p.ref === 'depth' ? top - v : bottom + v;
  if (!(zb > bottom + 1e-3)) throw new Error('남는 구간이 없습니다 — 남은 높이·식각 깊이·Z를 확인하세요');
  if (!(zb < top - 1e-3)) throw new Error('홀이 전부 막힙니다 — 완전히 막힌 홀은 "홀 메움 · 막힘 (전체)"을 쓰세요');
  if (p.mat && !matIds.has(p.mat)) throw new Error(`재료 '${p.mat}'가 프로젝트에 없습니다`);
  // band edges: horizontal faces of the films beside the hole, plus a grid of at most dz
  const lv = new Set([bottom, zb]);
  for (const s of ctx.solids) {
    const b = s.m.boundingBox();
    if (b.max[2] <= bottom || b.min[2] >= zb) continue;
    const { vertProperties: vp, triVerts: t, numProp: np } = s.m.getMesh();
    for (let i = 0; i < t.length; i += 3) {
      const z = vp[t[i] * np + 2];
      if (z > bottom && z < zb && Math.abs(vp[t[i + 1] * np + 2] - z) < 1e-4 && Math.abs(vp[t[i + 2] * np + 2] - z) < 1e-4) lv.add(Math.round(z * 1000) / 1000);
    }
  }
  const dz = Math.max(0.5, E(p.dz || '5')), edges = [...lv].sort((a, b) => a - b), bands = [];
  for (let i = 0; i + 1 < edges.length; i++) {
    const n = Math.max(1, Math.ceil((edges[i + 1] - edges[i]) / dz)), h = (edges[i + 1] - edges[i]) / n;
    for (let k = 0; k < n; k++) bands.push([edges[i] + k * h, edges[i] + (k + 1) * h]);
  }
  const fill = new Map();
  for (const [z0, z1] of bands) {
    if (z1 - z0 < 1e-4) continue;
    const zm = (z0 + z1) / 2, cs = R(H.V.slice(zm));
    if (cs.isEmpty()) continue;
    const m = p.mat || ringMaterial(ctx, cs, zm, []);
    if (!m) continue;
    if (!fill.has(m)) fill.set(m, []);
    addRange(fill.get(m), z0, z1);   // cut to the hole itself below, so nothing of it stays open
  }
  if (!fill.size) throw new Error('채울 막을 찾지 못했습니다 — 홀 식각 직후에 넣었는지 확인하세요');
  for (const [mat, list] of fill) {
    const f = R(rangesOf(H, list).intersect(ctx.clip));
    subtractFrom(ctx, f, []); addSolid(ctx, mat, f); voidMinus(ctx, f);
  }
  return [H.lo[0] - 2, H.lo[1] - 2, bottom, H.hi[0] + 2, H.hi[1] + 2, zb];
}

// Material swap inside one hole (pillar): the target materials within a search cylinder become another material
// over a depth range (from the target's top or bottom) and an azimuth sector. Shape stays, only n, k change.
function swapMaterial(ctx, p, E, matIds) {
  const { Mf, CS } = mf();
  const target = (p.target || []).filter(m => matIds.has(m));
  if (!target.length) throw new Error('바뀌는 재료를 하나 이상 고르세요 (예: 채널 poly)');
  if (!p.mat || !matIds.has(p.mat)) throw new Error('바뀐 재료를 고르세요 (프로젝트 재료 목록에 먼저 추가)');
  if (target.includes(p.mat)) throw new Error('바뀐 재료가 바뀌는 재료와 같습니다');
  const r = E(p.r); if (!(r > 0)) throw new Error('찾을 반지름은 0보다 커야 합니다');
  const z0 = ctx.bottom + 0.01, z1 = ctx.top;
  const cyl = (cx, cy) => R(R(R(Mf.cylinder(z1 - z0, r, r, 64)).translate([cx, cy, z0])).intersect(ctx.clip));
  let others = false;   // whether the cylinder holds more than this hole
  const parts = (c, x, y) => {
    const all = ctx.solids.filter(s => target.includes(s.mat)).map(s => R(s.m.intersect(c))).filter(m => !m.isEmpty()); if (!all.length) return all;
    const comps = R(Mf.union(all)).decompose().map(R), near = nearestHole(comps, x, y);
    others = near.length < comps.length; return near;
  };
  const bb = ps => { const lo = [Infinity, Infinity, Infinity], hi = [-Infinity, -Infinity, -Infinity];
    for (const m of ps) { const b = m.boundingBox(); for (let i = 0; i < 3; i++) { lo[i] = Math.min(lo[i], b.min[i]); hi[i] = Math.max(hi[i], b.max[i]); } } return [lo, hi]; };
  let cx = E(p.x), cy = E(p.y), ps = parts(cyl(cx, cy), cx, cy);
  if (!ps.length) throw new Error(`이 위치(반지름 ${r} nm 원기둥 안)에 바뀌는 재료가 없습니다 — X·Y 위치·반지름을 확인하고, 그 재료가 만들어진 공정 단계 뒤에 넣으세요`);
  if (p.snap) {
    // re-center until the hole's center settles: from a point off the hole the first pass sees only part of it
    for (let it = 0; it < 6; it++) {
      const [lo, hi] = bb(ps), nx = (lo[0] + hi[0]) / 2, ny = (lo[1] + hi[1]) / 2;
      const moved = Math.hypot(nx - cx, ny - cy);
      cx = nx; cy = ny;
      ps = parts(cyl(cx, cy), cx, cy);
      if (!ps.length) throw new Error('홀 중심 맞춤 후 바뀌는 재료를 찾지 못했습니다 — 반지름을 늘려 보세요');
      if (moved < 0.05) break;
    }
  }
  const [lo, hi] = bb(ps);
  const d0 = E(p.d0 || '0'), d1 = p.d1 === '' || p.d1 == null ? Infinity : E(p.d1);
  if (!(d1 > d0)) throw new Error('깊이 범위가 비어 있습니다 (시작 < 끝)');
  const za = p.ref === 'bottom' ? lo[2] + d0 : Math.max(lo[2], hi[2] - d1);
  const zb = p.ref === 'bottom' ? Math.min(hi[2], lo[2] + d1) : hi[2] - d0;
  if (!(zb > za + 1e-3)) throw new Error('깊이 범위가 바뀌는 재료 밖입니다');
  let tool = R(box(cx - r - 1, cy - r - 1, za, cx + r + 1, cy + r + 1, zb).intersect(cyl(cx, cy)));
  if (others) {
    const side = R(R(CS.union(ps.map(m => R(m.project())))).offset(0.2, 'Round', 2, 16));
    tool = R(tool.intersect(R(R(side.extrude(zb - za + 2)).translate([0, 0, za - 1]))));
  }
  if (fillsSearch(lo, hi, r)) ctx.note = MERGED;
  const a0 = E(p.a0 || '0'), a1 = E(p.a1 || '360');
  if (a1 - a0 < 359.999) {
    if (!(a1 > a0)) throw new Error('방위각 범위가 비어 있습니다 (시작 < 끝)');
    const R2 = 2 * r + 2, n = Math.max(2, Math.ceil((a1 - a0) / 5)), pts = [[cx, cy]];
    for (let i = 0; i <= n; i++) { const t = (a0 + (a1 - a0) * i / n) * Math.PI / 180; pts.push([cx + R2 * Math.cos(t), cy + R2 * Math.sin(t)]); }
    const wedge = R(R(R(new CS([pts], 'EvenOdd')).extrude(zb - za + 2)).translate([0, 0, za - 1]));
    tool = R(tool.intersect(wedge));
  }
  const pieces = subtractFrom(ctx, tool, target);
  if (!pieces.length) throw new Error('지정한 범위에 바뀌는 재료가 없습니다');
  for (const piece of pieces) addSolid(ctx, p.mat, piece);
  return [cx - r, cy - r, za, cx + r, cy + r, zb];
}

// Periodic area (the RCWA cell repeats): a defect near a side goes on across it on the other side. Such a defect is
// made with the whole structure shifted (periodically) so that it sits in the middle, then shifted back; the search
// and centring of every kind then see the whole hole or line, and nothing is cut at the side.
function foldIn(ctx, m) {
  const { Mf } = mf();
  const b = m.boundingBox(), W = ctx.W, D = ctx.D, parts = [];
  for (const i of [-1, 0, 1]) for (const j of [-1, 0, 1]) {
    const sx = i * W, sy = j * D;
    if (b.max[0] + sx <= 0 || b.min[0] + sx >= W || b.max[1] + sy <= 0 || b.min[1] + sy >= D) continue;
    const q = R(R(m.translate([sx, sy, 0])).intersect(ctx.clip));
    if (!q.isEmpty()) parts.push(q);
  }
  return parts.length === 1 ? parts[0] : parts.length ? R(Mf.union(parts)) : R(m.intersect(ctx.clip));
}
function shifted(ctx, st, dx, dy) {
  const mv = m => foldIn(ctx, R(m.translate([dx, dy, 0])));
  return { ...st, solids: st.solids.map(q => ({ mat: q.mat, m: mv(q.m) })).filter(q => !q.m.isEmpty()), void: mv(st.void), sealed: (st.sealed || []).map(mv) };
}
// How far from (x, y) a defect can reach (sizes, search radius and the centring it allows, shifts), nm.
function reachOf(p, E) {
  const v = k => { try { const t = p[k]; return t === '' || t == null ? 0 : Math.abs(+E(t)) || 0; } catch { return 0; } };
  const a = Math.max(v('len'), v('sx'), v('d')), b = Math.max(v('w'), v('sy'), v('d'));
  return Math.hypot(a, b) / 2 + 2 * v('r') + v('dx') + v('dy') + v('delta') + 5;
}

// Applies one defect item to ctx. Returns the axis-aligned box that contains the change (for the defect-region search;
// it may stick out of the area for a defect across a side: the rasters repeat the area).
export function runDefect(ctx, item, matIds) {
  if (ctx.last) ctx.last.walls = null;   // the defect changes the walls: the next film is measured from them as they are then
  const bx = placeDefect(ctx, item, matIds), pat = ctx.last;
  // a hole changed after its pattern etch: later liners and side etches of that pattern follow the hole as it is now
  // (studio.js changedHoles, sideInHoles, linerOnWalls), not the pattern. hole: the empty space right after the change, which side
  // etches are measured from; c, wide: the films and side etches the pattern had by then.
  if (pat && ['holecd', 'holeshift', 'unetch'].includes(item.kind))
    (ctx.edits ??= []).push({ pat, box: bx, c: pat.c, wide: pat.wide || 0, hole: R(ctx.void.intersect(box(-1, -1, ctx.bottom, ctx.W + 1, ctx.D + 1, pat.zTop))) });
  return bx;
}
function placeDefect(ctx, item, matIds) {
  const p = { ...DEFECT_DEFAULTS[item.kind], ...item };
  const env = { ...ctx.vEnv, top: ctx.top, bottom: ctx.bottom, W: ctx.W, D: ctx.D };
  const E = x => ev(x, env), W = ctx.W, D = ctx.D;
  let x = E(p.x), y = E(p.y);
  if (ctx.periodic) {
    // More than half an area outside (e.g. after the number of repeats was reduced): use the same place inside the
    // area, which repeats. foldIn only folds back shifts of up to one area; a larger one would lose the structure.
    const home = (v, L) => (v < -L / 2 || v > 1.5 * L ? v - L * Math.floor(v / L) : v);
    const hx = home(x, W), hy = home(y, D);
    if (hx !== x || hy !== y) { x = hx; y = hy; p.x = String(x); p.y = String(y); }
  }
  const e = reachOf(p, E);
  if (!ctx.periodic || !ctx.clip || (x - e >= 0 && x + e <= W && y - e >= 0 && y + e <= D)) return applyDefect(ctx, p, E, matIds);
  const dx = W / 2 - x, dy = D / 2 - y, prev = ctx.prev;
  let cur = shifted(ctx, ctx, dx, dy);
  ctx.solids = cur.solids; ctx.void = cur.void; ctx.sealed = cur.sealed;
  if (prev) ctx.prev = shifted(ctx, prev, dx, dy);
  try {
    const bx = applyDefect(ctx, { ...p, x: String(W / 2), y: String(D / 2) }, E, matIds);
    return [bx[0] - dx, bx[1] - dy, bx[2], bx[3] - dx, bx[4] - dy, bx[5]];
  } finally {
    cur = shifted(ctx, ctx, -dx, -dy);
    ctx.solids = cur.solids; ctx.void = cur.void; ctx.sealed = cur.sealed; ctx.prev = prev;
  }
}

function applyDefect(ctx, p, E, matIds) {
  const bx = makeDefect(ctx, p, E, matIds);
  openSealed(ctx, true);
  return bx;
}
function makeDefect(ctx, p, E, matIds) {
  const needMat = m => { if (!matIds.has(m)) throw new Error(`재료 '${m}'가 프로젝트에 없습니다`); };
  const x = E(p.x), y = E(p.y);
  switch (p.kind) {
    case 'holecd':
    case 'holeshift':
      return holeEdit(ctx, p, E, matIds, p.kind);
    case 'swap':
      return swapMaterial(ctx, p, E, matIds);
    case 'unetch':
      return unetch(ctx, p, E, matIds);
    case 'skip':
      return skipStep(ctx, p, E);
    case 'particle': {
      needMat(p.mat);
      const d = E(p.d); if (!(d > 0)) throw new Error('지름은 0보다 커야 합니다');
      const z0 = E(p.z0);
      const m = R(R(solidShape(p.shape, d).translate([x, y, z0 + d / 2])).intersect(ctx.clip));
      if (z0 > ctx.bottom && !ctx.solids.some(s => { const b = s.m.boundingBox(); return b.max[2] > z0 - 0.5 && b.min[2] < z0 + d && !R(s.m.intersect(R(m.translate([0, 0, -0.5])))).isEmpty(); }))
        ctx.note = '파티클이 어디에도 닿지 않고 떠 있습니다 — 바닥 Z와 X·Y 위치를 확인하세요';
      subtractFrom(ctx, m, []); addSolid(ctx, p.mat, m); voidMinus(ctx, m);
      return [x - d / 2, y - d / 2, z0, x + d / 2, y + d / 2, z0 + d];
    }
    case 'bridge': {
      needMat(p.mat);
      const L = E(p.len), w = E(p.w), hh = E(p.h), z0 = E(p.z0), ang = E(p.ang);
      if (!(L > 0 && w > 0 && hh > 0)) throw new Error('크기는 0보다 커야 합니다');
      const m = R(R(rotBox(L, w, hh, ang).translate([x, y, z0 + hh / 2])).intersect(ctx.clip));
      if (p.mats && p.mats.length) {
        // only where the listed materials were (e.g. the film between two holes): the holes stay as they are
        const got = subtractFrom(ctx, m, p.mats); if (!got.length) throw new Error('이 자리에 대신할 재료가 없습니다 — 위치·높이와 재료를 확인하세요');
        for (const piece of got) addSolid(ctx, p.mat, piece);
      } else { subtractFrom(ctx, m, []); addSolid(ctx, p.mat, m); voidMinus(ctx, m); }
      const r = Math.hypot(L, w) / 2;
      return [x - r, y - r, z0, x + r, y + r, z0 + hh];
    }
    case 'open': {
      const L = E(p.len), w = E(p.w), dep = E(p.depth), ang = E(p.ang);
      if (!(L > 0 && w > 0 && dep > 0)) throw new Error('크기는 0보다 커야 합니다');
      const z1 = String(p.z1 ?? '').trim() ? E(p.z1) : ctx.top, z0 = z1 - dep;
      const tool = R(R(rotBox(L, w, dep, ang).translate([x, y, z0 + dep / 2])).intersect(ctx.clip));
      const filtered = p.mats && p.mats.length;
      if (!ctx.solids.some(s => (!filtered || p.mats.includes(s.mat)) && R(s.m.intersect(tool)).volume() > 1e-3)) throw new Error('이 자리에 끊을 재료가 없습니다 — X·Y 위치와 윗면 Z, 두께를 확인하세요');
      const removed = subtractFrom(ctx, tool, filtered ? p.mats : null);
      const hole = filtered ? removed : [tool];
      if (p.fill) {
        needMat(p.fill);
        for (const piece of hole) addSolid(ctx, p.fill, piece);
      } else emptied(ctx, hole);                                // under later films it is a closed cavity, as a void is
      const r = Math.hypot(L, w) / 2;
      return [x - r, y - r, z0, x + r, y + r, z1];
    }
    case 'void': {
      const zc = E(p.z);
      let shp, hx, hy, hz;
      if (p.shape === 'ellipsoid' || p.shape === 'cuboid' || p.shape === 'cyl') {
        const { Mf } = mf();
        const sx = E(p.sx ?? p.d), sy = p.shape === 'cyl' ? sx : E(p.sy ?? p.d), sz = E(p.sz ?? p.d), ang = p.shape === 'cyl' ? 0 : E(p.ang || '0');
        if (!(sx > 0 && sy > 0 && sz > 0)) throw new Error('X · Y · Z 크기는 0보다 커야 합니다');
        shp = p.shape === 'cuboid' ? rotBox(sx, sy, sz, ang)
          : p.shape === 'cyl' ? R(Mf.cylinder(sz, sx / 2, sx / 2, 64, true))
          : R(R(R(Mf.sphere(1, 64)).scale([sx / 2, sy / 2, sz / 2])).rotate([0, 0, ang]));
        hx = hy = ang ? Math.hypot(sx, sy) / 2 : null; hx ??= sx / 2; hy ??= sy / 2; hz = sz / 2;
      } else {
        const d = E(p.d); if (!(d > 0)) throw new Error('지름은 0보다 커야 합니다');
        shp = solidShape(p.shape, d); hx = hy = hz = d / 2;
      }
      const m = R(R(shp.translate([x, y, zc])).intersect(ctx.clip));
      // a void that touches open space (a hole, the air above) joins it; a buried one is sealed: it stays out of the
      // fillable space, so later coatings, fills and wet etches cannot reach it (as a plugged hole's cavity)
      if (!ctx.solids.some(s => R(s.m.intersect(m)).volume() > 1e-3)) throw new Error('이 자리에는 비울 재료가 없습니다 (이미 빈 공간) — 위치와 중심 Z를 확인하세요');
      subtractFrom(ctx, m, []);
      emptied(ctx, [m]);
      return [x - hx, y - hy, zc - hz, x + hx, y + hy, zc + hz];
    }
    case 'plug': {
      needMat(p.mat);
      const r = E(p.r); if (!(r > 0)) throw new Error('반지름은 0보다 커야 합니다');
      const target = (p.target || []).filter(m => matIds.has(m));
      const { Mf } = mf();
      const z0 = ctx.bottom + 0.01, z1 = ctx.top;  // inside the structure only (no air above, nothing below)
      const cyl = (cx, cy) => R(R(R(Mf.cylinder(z1 - z0, r, r, 48)).translate([cx, cy, z0])).intersect(ctx.clip));
      // what may be filled inside the cylinder: the empty space, or the listed materials
      const inside = c => {
        if (!target.length) {
          // the hole = the connected empty part that reaches highest (open to the surface); buried voids are skipped
          const v = R(c.intersect(ctx.void));
          if (v.isEmpty()) return [];
          const open = openParts(v); if (!open.length) return [];
          return [open.reduce((a, m) => (m.volume() > a.volume() ? m : a))];   // not the edge of a neighbour
        }
        const cb = c.boundingBox();
        return ctx.solids.filter(s => target.includes(s.mat)).map(s => {
          const b = s.m.boundingBox();
          if (b.max[0] < cb.min[0] || b.min[0] > cb.max[0] || b.max[1] < cb.min[1] || b.min[1] > cb.max[1]) return null;
          return R(s.m.intersect(c));
        }).filter(m => m && !m.isEmpty());
      };
      const bboxOf = parts => {
        const lo = [Infinity, Infinity, Infinity], hi = [-Infinity, -Infinity, -Infinity];
        for (const m of parts) { const b = m.boundingBox(); for (let i = 0; i < 3; i++) { lo[i] = Math.min(lo[i], b.min[i]); hi[i] = Math.max(hi[i], b.max[i]); } }
        return [lo, hi];
      };
      let cx = x, cy = y, tool = cyl(cx, cy), parts = inside(tool);
      if (!parts.length) throw new Error(`이 위치(반지름 ${r} nm 원기둥 안)에 ${target.length ? '지정한 재료' : '빈 공간(홀)'}가 없습니다 — X·Y 위치와 반지름을 확인하세요`);
      if (p.snap) {
        // center on what was found (one hole inside the search radius), until the center settles
        for (let it = 0; it < 6; it++) {
          const [lo, hi] = bboxOf(parts), nx = (lo[0] + hi[0]) / 2, ny = (lo[1] + hi[1]) / 2;
          const moved = Math.hypot(nx - cx, ny - cy);
          cx = nx; cy = ny;
          tool = cyl(cx, cy); parts = inside(tool);
          if (!parts.length) throw new Error('홀 중심 맞춤 후 메울 공간이 없습니다 — 반지름을 늘려 보세요');
          if (moved < 0.05) break;
        }
      }
      const [lo, hi] = bboxOf(parts);
      let za = lo[2], zb = hi[2];
      if (p.from !== 'full') {
        const hh = E(p.h); if (!(hh > 0)) throw new Error('메울 높이는 0보다 커야 합니다');
        if (p.from === 'top') za = Math.max(lo[2], hi[2] - hh); else zb = Math.min(hi[2], lo[2] + hh);
      }
      const slab = R(box(cx - r - 1, cy - r - 1, za, cx + r + 1, cy + r + 1, zb).intersect(tool));
      if (!target.length) {
        const m = R(slab.intersect(parts[0]));
        if (m.isEmpty()) throw new Error('메울 공간이 없습니다');
        // The whole cylinder leaves the empty space, not only the piece just filled: rounding would keep a skin of no
        // thickness along a sloped wall, which joins the mouth to the hole below. Other holes it cuts stay empty.
        const rest = R(slab.intersect(ctx.void)).decompose().map(R).filter(q => q.volume() > 1e-3 && R(q.intersect(m)).volume() < 1e-3);
        addSolid(ctx, p.mat, m); voidMinus(ctx, rest.reduce((a, q) => R(a.subtract(q)), slab));
        // a sealed mouth leaves the hole below empty: take it out of the fillable space so later fills,
        // liners and coatings cannot reach it (it stays a void in the optical model)
        if (p.from === 'top' && za > lo[2] + 1e-3) {
          const below = R(box(cx - r - 1, cy - r - 1, lo[2] - 1, cx + r + 1, cy + r + 1, za).intersect(parts[0]));
          // all of the space now cut off from the surface (the hole can go on beyond the cylinder), unless it is open
          // some other way
          const shut = ctx.void.decompose().map(R).filter(c => { const b = c.boundingBox(); return b.max[2] < ZC - 1 && b.min[2] > 1 - ZC && R(c.intersect(below)).volume() > 1e-3; });
          for (const c of shut) voidMinus(ctx, c);
          ctx.sealed = [...(ctx.sealed || []), ...shut];
        }
      } else {
        for (const piece of subtractFrom(ctx, slab, target)) addSolid(ctx, p.mat, piece);
      }
      // the change region includes the sealed cavity under a plugged mouth
      return [cx - r, cy - r, p.from === 'top' && !target.length ? lo[2] : za, cx + r, cy + r, zb];
    }
    case 'residue': {
      needMat(p.mat);
      const sx = E(p.sx), sy = E(p.sy), t = E(p.t), z0 = E(p.z0);
      if (!(sx > 0 && sy > 0 && t > 0)) throw new Error('크기는 0보다 커야 합니다');
      const m = R(box(x - sx / 2, y - sy / 2, z0, x + sx / 2, y + sy / 2, z0 + t).intersect(ctx.clip));
      subtractFrom(ctx, m, []); addSolid(ctx, p.mat, m); voidMinus(ctx, m);
      return [x - sx / 2, y - sy / 2, z0, x + sx / 2, y + sy / 2, z0 + t];
    }
  }
  throw new Error('알 수 없는 결함 종류');
}
