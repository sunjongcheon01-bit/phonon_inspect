"""No empty voxels where the structure has none: a contact in Si (SiO2 spacer, TiN, W) whose floor or films end exactly at the height a voxel is read at.
The page (web/voxel.js) and the command-line tool (studio/studio2vox.mjs) must give the same voxels. Needs node.

  python tests/test_faces.py
"""
import json
import os
import subprocess
import sys
import tempfile

import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..'))
sys.path.insert(0, ROOT)
from phonon.structure import load_vox  # noqa: E402

PAGE = """
import { registerHooks } from 'node:module'; import { pathToFileURL } from 'node:url'; import fs from 'node:fs';
globalThis.Element ??= class {};
const R = pathToFileURL(process.cwd()).href; registerHooks({ resolve: (s, c, next) => next(s.startsWith('/optic/') ? R + '/vendor' + s : s, c) });
const V = R + '/vendor/optic/', S = await import(V + 'web/geom/studio.js'), { buildProject } = await import(V + 'web/geom/build.js'), { voxelize, voxFile } = await import(R + '/web/voxel.js');
const M = await (await import(V + 'vendor/manifold/manifold.js')).default({ locateFile: f => 'vendor/optic/vendor/manifold/' + f }); M.setup(); S.initManifold(M);
for (const [p, dx, dz, out] of JSON.parse(process.argv[1])) {
  const b = await buildProject(JSON.parse(fs.readFileSync(p)), []);
  fs.writeFileSync(out, JSON.stringify(voxFile(await voxelize(b.ref.at(-1), b.W, b.D, { x0: 0, y0: 0, Lx: b.W, Ly: b.D }, dx, dz), 'contact')));
}
process.exit(0);
"""
STEP = {'sw': [('liner', dict(mat='ox', t='10', mode='sw')), ('liner', dict(mat='tin', t='5'))],
        'in': [('liner', dict(mat='ox', t='10', mode='in')), ('liner', dict(mat='tin', t='5'))],
        'back': [('coat', dict(mat='ox', t='10')), ('etchback', dict(t='10', mats=['ox'])), ('coat', dict(mat='tin', t='5'))]}


def project(depth, films):
    st = [('substrate', dict(mat='si', t='400')), ('etch', dict(mask='holes', pX='200', pY='200', offX='100', offY='100', r='50', depth=str(depth))),
          *STEP[films], ('fill', dict(mat='w', to='top')), ('cmp', dict(to='0'))]
    return dict(name='contact', W='200', D='200', vars=[], materials=[dict(id=m) for m in ('si', 'ox', 'tin', 'w')], steps=[dict(id=f's{i}', on=True, type=t, **p) for i, (t, p) in enumerate(st)])


def empty(g):
    """Empty voxels: by the material at the middle (light, heat) and by the shares (sound)."""
    return int((g.ids == 0).sum()), 0.0 if g.mix is None else float((1 - np.asarray(g.parts, float)[:, :len(g.mats)].sum(1))[g.mix].sum())


def main():
    # depth, films, dx, dz. 8 nm and a depth on a half nm: the floor is at one of the 8 cuts inside a voxel
    cases = [(205, 'sw', 10, 10), (205, 'in', 10, 10), (205, 'back', 10, 10), (195, 'sw', 5, 2), (202, 'sw', 5, 4), (200.5, 'sw', 10, 8), (200, 'sw', 5, 5)]
    with tempfile.TemporaryDirectory() as d:
        jobs = []
        for i, (depth, films, dx, dz) in enumerate(cases):
            p = os.path.join(d, f'{i}.json')
            json.dump(project(depth, films), open(p, 'w', encoding='utf-8'))
            jobs.append([p, dx, dz, os.path.join(d, f'{i}.page.json')])
        tools = [subprocess.Popen(['node', 'studio/studio2vox.mjs', '--project', p, '--dx', str(dx), '--dz', str(dz), '--out', o.replace('page', 'tool')], cwd=ROOT,
                                  stdin=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True, encoding='utf-8') for p, dx, dz, o in jobs]
        r = subprocess.run(['node', '--input-type=module', '-e', PAGE, json.dumps(jobs)], cwd=ROOT, capture_output=True, text=True, encoding='utf-8', stdin=subprocess.DEVNULL)
        assert r.returncode == 0, r.stderr[-1500:]
        for t in tools:
            err = t.communicate()[1]
            assert t.returncode == 0, err[-1500:]
        bad = []
        for c, (_, _, _, o) in zip(cases, jobs):
            a, b = load_vox(o), load_vox(o.replace('page', 'tool'))
            e = empty(a)
            print('depth %g nm, films %s, dx %g, dz %g: empty voxels %d, in shares %.3f' % (*c, *e))
            if e[0] or e[1] > 1e-6 or not np.array_equal(a.ids, b.ids) or (a.mix is not None and not np.array_equal(a.mix, b.mix)):
                bad.append(c)
        assert not bad, bad


if __name__ == '__main__':
    main()
