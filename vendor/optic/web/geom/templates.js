// Array structure templates (Cell Stack Studio project format). W and D are whole numbers of periods so the
// built area repeats exactly; the unit-cell stage then finds the smallest repeat. Optional process steps are
// included switched off (turn them on in the step list).
import { MAT_LIB, TEMPLATES as STUDIO, uid } from './studio.js';

const mats = (...ids) => ids.map(id => ({ id, ...MAT_LIB[id], visible: true, ghost: false }));
const vars = list => list.map(([n, v]) => ({ id: uid(), n, v: String(v) }));
const off = s => ({ ...s, on: false });

// Empty page: a Si substrate only, with a pitch variable ready for the first pattern step.
export const BLANK = () => ({
  name: '새 구조', W: 'P*NX', D: 'P*NY',
  vars: vars([['P', 200], ['NX', 2], ['NY', 2]]),
  materials: mats('si', 'ox'),
  view: { secAxis: 'y', secPos: 'P/2' },
  steps: [{ type: 'substrate', name: 'Si 기판', mat: 'si', t: '200' }],
});

export const ARRAY_TEMPLATES = {
  blank: { label: '빈 구조 (기판만)', make: BLANK },
  chh: {
    label: '3D NAND 채널 홀 (CHH) 어레이',
    make: () => {
      const NP = 32;
      const steps = [{ type: 'substrate', name: 'Si 기판', mat: 'si', t: '150' }, { type: 'deposit', name: '하부 산화막', mat: 'ox', t: 'TOX_B' }];
      for (let k = 1; k <= NP; k++) steps.push(
        { type: 'deposit', name: `희생 SiN ${k}`, mat: 'sacn', t: 'TSN' },
        { type: 'deposit', name: `층간 산화막 ${k}`, mat: 'ox', t: 'TOX' });
      steps.push(
        { type: 'etch', name: '채널 홀 식각', mask: 'holes', pX: 'P', pY: 'PY', offX: 'P/2', offY: 'PY/2', shift: 'P/2', r: 'R', depth: 'top+20', taper: 'TAPER', bow: 'BOW', rb: '15' },
        off({ type: 'liner', name: '블로킹 산화막', mat: 'hk', t: '6' }),
        off({ type: 'liner', name: '전하 트랩 SiN', mat: 'ctn', t: '6' }),
        off({ type: 'liner', name: '터널 산화막', mat: 'gox', t: '5' }),
        off({ type: 'liner', name: '채널 폴리실리콘', mat: 'poly', t: '8' }),
        off({ type: 'fill', name: '코어 산화막', mat: 'ox', to: 'top-30' }),
        off({ type: 'fill', name: '채널 플러그 폴리', mat: 'poly', to: 'top' }));
      const m = mats('si', 'ox', 'sacn', 'hk', 'ctn', 'gox', 'poly');
      m.find(x => x.id === 'hk').name = '블로킹 산화막'; m.find(x => x.id === 'gox').name = '터널 산화막'; m.find(x => x.id === 'poly').name = '채널 폴리실리콘';
      return {
        name: `3D NAND CHH 어레이 (${NP}쌍)`, W: 'P*NX', D: '2*PY*NY',
        vars: vars([['P', 150], ['PY', 'P*sqrt(3)/2'], ['R', 50], ['TOX', 25], ['TSN', 30], ['TOX_B', 30], ['TAPER', 0.25], ['BOW', 3], ['NX', 2], ['NY', 1]]),
        materials: m, view: { secAxis: 'y', secPos: 'PY/2' }, steps,
      };
    },
  },
  dramcap: {
    label: 'DRAM 커패시터 홀 어레이',
    make: () => ({
      name: 'DRAM 커패시터 홀 어레이', W: 'P*NX', D: '2*PY*NY',
      vars: vars([['P', 80], ['PY', 'P*sqrt(3)/2'], ['R', 26], ['MOLD', 900], ['SUP', 20], ['ES', 20], ['BE', 6], ['HK', 5], ['NX', 2], ['NY', 1]]),
      materials: mats('si', 'ox', 'sin', 'mold', 'be', 'hk', 'te'),
      view: { secAxis: 'y', secPos: 'PY/2' },
      steps: [
        { type: 'substrate', name: 'Si 기판', mat: 'si', t: '100' },
        { type: 'deposit', name: '하부 층간 산화막', mat: 'ox', t: '40' },
        { type: 'deposit', name: '식각 정지막 SiN', mat: 'sin', t: 'ES' },
        { type: 'deposit', name: '몰드 산화막', mat: 'mold', t: 'MOLD' },
        { type: 'deposit', name: '서포터 SiN', mat: 'sin', t: 'SUP' },
        { type: 'etch', name: '커패시터 홀 식각', mask: 'holes', pX: 'P', pY: 'PY', offX: 'P/2', offY: 'PY/2', shift: 'P/2', r: 'R', depth: 'SUP+MOLD+ES+5', taper: '0.4', bow: '3', rb: '8' },
        { type: 'liner', name: '하부전극 TiN', mat: 'be', t: 'BE' },
        off({ type: 'etch', name: '몰드 제거 (딥아웃)', mask: 'blanket', depth: 'top-bottom', mats: ['mold'] }),
        off({ type: 'liner', name: '유전막 (양면)', mat: 'hk', t: 'HK', mode: 'both' }),
        off({ type: 'fill', name: '상부전극 TiN', mat: 'te', to: 'top+15' }),
      ],
    }),
  },
  holes: {
    label: '홀 어레이 (산화막, 학습용)',
    make: () => ({
      name: '홀 어레이 (SiO₂ / Si)', W: 'P*NX', D: '2*PY*NY',
      vars: vars([['P', 200], ['PY', 'P*sqrt(3)/2'], ['R', 60], ['T', 300], ['NX', 2], ['NY', 1]]),
      materials: mats('si', 'ox'),
      view: { secAxis: 'y', secPos: 'PY/2' },
      steps: [
        { type: 'substrate', name: 'Si 기판', mat: 'si', t: '100' },
        { type: 'deposit', name: '산화막', mat: 'ox', t: 'T' },
        { type: 'etch', name: '홀 식각', mask: 'holes', pX: 'P', pY: 'PY', offX: 'P/2', offY: 'PY/2', shift: 'P/2', r: 'R', depth: 'T', taper: '0', bow: '0', rb: '0' },
      ],
    }),
  },
  ls: {
    label: '라인/스페이스 (Si 트렌치, 1D)',
    make: () => ({
      name: '라인/스페이스 (Si)', W: 'P*NX', D: 'P*NX',
      vars: vars([['P', 100], ['S', 50], ['H', 150], ['NX', 4]]),
      materials: mats('si', 'ox'),
      view: { secAxis: 'y', secPos: 'P' },
      steps: [
        { type: 'substrate', name: 'Si 기판', mat: 'si', t: '300' },
        { type: 'etch', name: '트렌치 식각', mask: 'lines', dir: 'y', pitch: 'P', w: 'S', off: 'P/2', depth: 'H', taper: '1', rb: '5' },
        off({ type: 'fill', name: '산화막 매립', mat: 'ox', to: 'top' }),
      ],
    }),
  },
  studio_dram: { label: 'Studio: DRAM 6F² 셀 (전체 공정)', make: () => STUDIO.dram() },
  studio_finfet: { label: 'Studio: FinFET', make: () => STUDIO.finfet() },
  studio_gaa: { label: 'Studio: GAA 6T SRAM', make: () => STUDIO.gaa() },
};
