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
const { W, steps, items } = JSON.parse(process.argv[1]);
const b = await buildProject({ W: String(W), D: String(W), vars: [], steps: steps.map((s, i) => ({ id: 's' + i, on: true, ...s })), materials: ['si', 'ox', 'sin', 'w', 'tin', 'hk', 'be'].map(m => ({ id: m, name: m })) },
  items.map((d, i) => ({ id: 'd' + i, on: true, ...DEFECT_DEFAULTS[d.kind], ...d })));
if (Object.keys(b.errors).length) throw new Error(JSON.stringify(b.errors));
const vol = s => { const o = {}; for (const q of s.solids) o[q.mat] = (o[q.mat] || 0) + q.m.volume(); return o; };
process.stdout.write(JSON.stringify({ good: b.ref.map(vol), bad: b.def ? vol(b.def.states.at(-1)) : null }), () => process.exit(0));   // it would wait for ever
"""


def build(W, *steps, items=()):
    """Volume of every material [nm3] after each step, and at the end with the defects."""
    q = json.dumps({'W': W, 'steps': [{'type': 'substrate', 'mat': 'si', 't': '60'}, *steps], 'items': list(items)})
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


if __name__ == '__main__':
    for n, t in list(globals().items()):
        if n.startswith('test_') and (len(sys.argv) < 2 or n[5:] in sys.argv[1:]):
            t()
