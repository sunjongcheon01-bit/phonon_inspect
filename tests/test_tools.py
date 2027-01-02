"""Command-line tools and small rules of the page: a failed process step stops the voxel file, run_pair.py with two lists of materials, the voxel a button
proposes, a thin film on top.

  python tests/test_tools.py
"""
import json
import os
import subprocess
import sys
import tempfile

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..'))
run = lambda *a, **k: subprocess.run(a, cwd=ROOT, capture_output=True, text=True, encoding='utf-8', stdin=subprocess.DEVNULL, env={**os.environ, 'PYTHONUTF8': '1'}, **k)


def node(js):
    r = run('node', '--input-type=module', '-e', js + '; process.exit(0)')
    assert r.returncode == 0, r.stderr[-800:]
    return json.loads(r.stdout)


def failed_step(d):
    P = json.load(open(os.path.join(ROOT, 'studio', 'projects', 'stairfree_OP.json'), encoding='utf-8'))
    good, bad = os.path.join(d, 'a.vox.json'), os.path.join(d, 'b.vox.json')
    s = next(s for s in P['steps'] if s['type'] not in ('flip',) and any(isinstance(v, str) and k in ('t', 'depth', 'd') for k, v in s.items()))
    s[next(k for k in ('t', 'depth', 'd') if isinstance(s.get(k), str))] = 'no_such_variable'
    p = os.path.join(d, 'p.json')
    json.dump(P, open(p, 'w', encoding='utf-8'))
    r = run('node', 'studio/studio2vox.mjs', '--project', p, '--out', bad)
    print('a step that fails:', r.returncode, (r.stderr or '').strip().splitlines()[-1][:120])
    assert r.returncode == 1 and not os.path.exists(bad)
    assert run('node', 'studio/studio2vox.mjs', '--project', 'studio/projects/stairfree_OP.json', '--set', 'K=3', '--dx', '20', '--dz', '5', '--out', good).returncode == 0
    return good


def pair(d, a):
    v = json.load(open(a, encoding='utf-8'))
    v['mats'] = [{'poly': 'sin'}.get(m, m) for m in v['mats']]
    b = os.path.join(d, 'c.vox.json')
    json.dump(v, open(b, 'w', encoding='utf-8'))
    r = run(sys.executable, 'scripts/run_pair.py', a, b, '--tag', 'test_pair', '--t', '5', '--nharm', '9')
    for e in ('npz', 'png'):
        q = os.path.join(ROOT, 'out', 'test_pair.' + e)
        if os.path.exists(q):
            os.remove(q)
    assert r.returncode == 0, r.stderr[-1500:]
    print('run_pair.py with poly-Si against SiN: done')


def page():
    q = node("import { finer } from './web/cellMath.js'; console.log(JSON.stringify([[5, 1.7], [5, null], [1, 0.3], [0.5, 0.1], [0.5, null], [0.75, null], [0.75, 0.6], [5, 4.99], [5, 9], [2.5, null]].map(a => finer(...a))))")
    assert q == [1.5, 2.5, 0.5, None, None, None, 0.5, 4.5, None, 1.25], q
    src = open(os.path.join(ROOT, 'web', 'voxel.js'), encoding='utf-8').read()
    f = src[src.index('export function thinFilms'):src.index('// Voxels across the narrowest pattern')].replace('export ', '')
    g = "{ nx: 1, ny: 1, nz: 30, hz: 5, mats: ['w', 'ox', 'si'], ids: Uint8Array.from({ length: 30 }, (_, k) => (k < 2 ? 1 : k < 12 ? 2 : 3)), over: %d }"
    a, b = node(f + f'console.log(JSON.stringify([{g % 0}, {g % 500}].map(g => [...thinFilms(g)])))')
    print('film of 2 voxels on top:', a, 'the same in a depth window:', b)
    assert a == [['w', 10]] and b == []


if __name__ == '__main__':
    with tempfile.TemporaryDirectory() as d:
        pair(d, failed_step(d))
    page()
