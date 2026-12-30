"""The copied process engine (vendor/optic/web/geom) against volumes known from the geometry. Needs node.
python tests/test_engine.py [name ...]"""
import json
import math
import os
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
JS = """
globalThis.Element ??= class {};
const V = './vendor/optic/', S = await import(V + 'web/geom/studio.js'), { buildProject } = await import(V + 'web/geom/build.js'), { DEFECT_DEFAULTS } = await import(V + 'web/geom/defects.js');
const wasm = await (await import(V + 'vendor/manifold/manifold.js')).default(); wasm.setup(); S.initManifold(wasm);
const { W, D, steps, items, dies } = JSON.parse(process.argv[1]);
const P = { W: String(W), D: String(D || W), vars: [], steps: steps.map((s, i) => ({ id: 's' + i, on: true, ...s })), materials: ['si', 'ox', 'sin', 'w', 'tin', 'hk', 'be'].map(m => ({ id: m, name: m })) }, list = items.map((d, i) => ({ id: 'd' + i, on: true, ...DEFECT_DEFAULTS[d.kind], ...d }));
if (dies) {   // the engine gives up after so many results, as when its memory is full; then a build up to that step
  let q = S.mf().Mf.prototype; while (!Object.hasOwn(q, 'asOriginal')) q = Object.getPrototypeOf(q);
  const real = q.asOriginal; let n = 0, at = null, said = '';
  q.asOriginal = function () { if (++n > dies) throw new WebAssembly.RuntimeError('memory access out of bounds'); return real.call(this); };
  try { await buildProject(P, list); } catch (e) { at = e.outOfMemory; said = e.message; }
  q.asOriginal = real;
  const b = at && await buildProject(P, list, { stop: { ...at } });
  process.stdout.write(JSON.stringify({ at, said, stop: b?.stop, errors: b?.errors, n: b?.ref.length }), () => process.exit(0));
  await new Promise(() => {});
}
const b = await buildProject(P, list);
if (Object.keys(b.errors).length) throw new Error(JSON.stringify(b.errors));
const vol = s => { const o = {}; for (const q of s.solids) o[q.mat] = (o[q.mat] || 0) + q.m.volume(); return o; };
process.stdout.write(JSON.stringify({ good: b.ref.map(vol), bad: b.def ? vol(b.def.states.at(-1)) : null, tops: b.ref.map(q => q.top) }), () => process.exit(0));   // it would wait for ever
"""


def build(W, *steps, items=(), D=None, dies=0):
    """Volume of every material [nm3] after each step, and at the end with the defects."""
    q = json.dumps({'W': W, 'steps': [{'type': 'substrate', 'mat': 'si', 't': '60'}, *steps], 'items': list(items), 'D': D, 'dies': dies})
    r = subprocess.run(['node', '--input-type=module', '-e', JS, q], cwd=ROOT, capture_output=True, text=True, encoding='utf-8', timeout=60)
    assert r.returncode == 0, r.stderr
    return json.loads(r.stdout)


def film(mat, t):
    return {'type': 'deposit', 'mat': mat, 't': str(t)}


def hole(pitch=100, at=50, r=25, depth=100, taper=0, bow=0):
    return {'id': 'e', 'type': 'etch', 'mask': 'holes', 'pX': str(pitch), 'pY': str(pitch), 'offX': str(at), 'offY': str(at), 'r': str(r),
            'depth': str(depth), 'taper': str(taper), 'bow': str(bow), 'rb': '0', 'mats': []}


def test_plugged():
    """A hole with a plugged mouth stays empty when the films beside it are etched back, coated and filled."""
    plug = {'kind': 'plug', 'mat': 'ox', 'afterStep': 'e', 'x': '50', 'y': '50', 'r': '30', 'snap': True, 'h': '12', 'from': 'top'}
    for ref in ('pattern', 'surface'):
        b = build(100, film('ox', 25), film('sin', 25), film('ox', 25), film('sin', 25), hole(), {'type': 'lateral', 'd': '6', 'mats': ['sin'], 'ref': ref},
                  {'type': 'liner', 'mat': 'hk', 't': '3', 'mode': 'in'}, {'type': 'fill', 'mat': 'w'}, {'type': 'cmp', 'to': '100'}, items=[plug])
        print(f"side etch from the {ref}: W {b['bad'].get('w', 0):.0f} nm3 in the plugged hole, {b['good'][-1]['w']:.0f} in the open one")
        assert b['good'][-1]['w'] > 1e5 and b['bad'].get('w', 0) < 1 and b['bad'].get('hk', 0) < 1


def test_plugged_sloped():
    """The same with leaning and bowed walls, and with a plug that reaches the neighbours: only the plugged hole is lost."""
    films = [film('ox', 25), film('sin', 25)] * 2
    after = [{'type': 'liner', 'mat': 'hk', 't': '3', 'mode': 'in'}, {'type': 'fill', 'mat': 'w'}, {'type': 'cmp', 'to': '100'}]
    plug = {'kind': 'plug', 'mat': 'ox', 'afterStep': 'e', 'x': '50', 'y': '50', 'r': '30', 'snap': True, 'h': '12', 'from': 'top'}
    for taper, bow, side in ((1, 0, 0), (0, 4, 0), (1, 4, 1), (4, 0, 1)):
        b = build(100, *films, hole(taper=taper, bow=bow), *[{'type': 'lateral', 'd': '6', 'mats': ['sin'], 'ref': 'pattern'}] * side, *after, items=[plug])
        w, k = b['bad'].get('w', 0), b['bad'].get('hk', 0)
        print(f"walls leaning {taper} degrees, bowed {bow} nm{', side etch' * side}: W {w:.0f}, liner {k:.0f} nm3 in the plugged hole, W {b['good'][-1]['w']:.0f} in the open one")
        assert b['good'][-1]['w'] > 1e5 and w < 1 and k < 1
    for r in (25, 45):
        b = build(180, *films, hole(60, 30, 20, taper=1), *after, items=[{**plug, 'x': '90', 'y': '90', 'r': str(r), 'snap': False}])
        print(f"plug of radius {r} nm on one of nine holes: {9 * b['bad'].get('w', 0) / b['good'][-1]['w']:.3f} holes filled")
        assert abs(b['bad'].get('w', 0) / b['good'][-1]['w'] - 8 / 9) < 1e-3


def test_wall_liner():
    """A film on the walls only has its thickness on a leaning wall too."""
    for taper in (0, 2, 4):
        v, a = build(200, film('ox', 70), hole(200, 50, 20, 70, taper), {'type': 'liner', 'mat': 'be', 't': '5', 'mode': 'sw'})['good'][-1]['be'], math.radians(taper)
        R = [20 - math.tan(a) * (i + 0.5) / 10 for i in range(700)]
        want = sum(math.pi * (q * q - (q - 5 / math.cos(a)) ** 2) / 10 for q in R)
        print(f'5 nm film on a wall leaning {taper} degrees: volume {100 * (v / want - 1):+.1f} %')
        assert abs(v / want - 1) < 0.015


def test_covered():
    """A wet etch leaves oxide alone that a film covers, also when the holes lie on the edge of the area."""
    for at in (0, 50):
        g = build(200, film('ox', 60), hole(100, at, 21.4, 36), {'type': 'coat', 'mat': 'tin', 't': '2', 'zmin': '-1000'}, {'type': 'cmp', 'to': 'top-1'},
                  {'type': 'lateral', 'd': '3.7', 'ref': 'surface', 'mats': ['ox']})['good']
        print(f"holes at {at}: {g[-2]['ox'] - g[-1]['ox']:.0f} of {g[-2]['ox']:.0f} nm3 oxide lost")
        assert abs(g[-1]['ox'] / g[-2]['ox'] - 1) < 1e-6


def test_top():
    """A sheet without thickness that an etch leaves is not the top of the structure: the next fill ends where the oxide does."""
    lines = {**hole(120, 60, 28.2, 148.3, 1.5), 'mask': 'lines', 'pY': '90.3', 'offY': '45.15'}
    t = build(120, film('ox', 48.2), lines, {'type': 'lateral', 'ref': 'surface', 'mats': [], 'd': '3.3'}, {'type': 'fill', 'mat': 'w'}, D=90.3)['tops']
    print(f'top after an etch of 3.3 nm {t[-2]:.3f}, after the fill {t[-1]:.3f} nm (44.9)')
    assert abs(t[-2] - 44.9) < 1e-3 and abs(t[-1] - 44.9) < 1e-3


def test_tall():
    """A tall stack, worked out in pieces of its height, grows by the same volumes per pair as a small one."""
    def at(n):
        return build(150, *[film('ox', 25), film('sin', 30)] * n, hole(150, 75, 50, 55 * n), {'type': 'lateral', 'd': '8', 'mats': ['sin']}, {'type': 'liner', 'mat': 'hk', 't': '5', 'mode': 'in'})['good'][-1]
    a, b, v = at(4), at(5), at(110)
    off = {m: v[m] / (a[m] + 106 * (b[m] - a[m])) - 1 for m in ('ox', 'sin', 'hk')}
    print('110 pairs against 4 and 5: ' + ', '.join(f'{m} {q:+.1e}' for m, q in off.items()))
    assert max(map(abs, off.values())) < 1e-5


def test_one_hole():
    """A hole defect changes the hole at its place only, although its search radius (60 nm) takes in the neighbours."""
    for d in ({'kind': 'holecd'}, {'kind': 'unetch', 'h': '30'}):
        v = [build(120, film('ox', 100), hole(40, 20, 12, 80), items=[{**d, 'x': '61', 'y': '20', 'afterStep': 'e', 'r': r}]) for r in ('60', '16')]
        a, b = (q['bad']['ox'] - q['good'][-1]['ox'] for q in v)
        print(f"{d['kind']}: oxide {a:+.0f} nm3 with the wide search, {b:+.0f} with one that reaches this hole only")
        assert abs(b) > 100 and abs(a / b - 1) < 1e-3


def test_memory():
    """Out of memory the build says where, and can then be made up to there (the page loads the engine afresh in between)."""
    b = build(100, film('ox', 100), hole(), {'type': 'coat', 'mat': 'hk', 't': '5'}, dies=5)
    print(f"stopped at step {b['at']['i'] + 1} of {b['n']}: {b['said'][:40]}...")
    assert b['at']['i'] > 0 and b['stop'] == b['at'] and '메모리' in b['said'] and b['said'] in b['errors'].values()


if __name__ == '__main__':
    for n, t in list(globals().items()):
        if n.startswith('test_') and (len(sys.argv) < 2 or n[5:] in sys.argv[1:]):
            t()
