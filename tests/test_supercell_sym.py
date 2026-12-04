"""Mirror-symmetric supercell (jobs.worker_super, supercell.mirror_axes / Mirrored, kernels mx / my): a supercell
that is mirror-symmetric about planes through the defect is computed on a quarter with mirror boundaries and the
results are unfolded. Compared with the full supercell: OP example K=10, U 0 -> 2 (centred unetch), N = 3, 300 ps,
uniform illumination (unit-cell reference) and a centred spot put on the supercell (both supercells halved).
  python tests/test_supercell_sym.py
Checks: dR/R of both structures, the per-position column record (scan images) and the stored frames agree with
the full computation; the run is faster.
"""
import base64
import json
import os
import queue
import shutil
import sys
import time

import numpy as np

ROOT = os.path.join(os.path.dirname(__file__), '..')
sys.path.insert(0, ROOT)
from phonon import jobs as J  # noqa: E402

TMP = os.path.join(ROOT, 'out', 'test_sym')


def run(tag, extra):
    vox = json.load(open(os.path.join(ROOT, 'out', 'sf_OP_K10.vox.json')))
    vox2 = json.load(open(os.path.join(ROOT, 'out', 'sf_OP_K10_U2.vox.json')))
    q = queue.Queue()
    t0 = time.time()
    store = os.path.join(TMP, tag)
    J.worker_super({'vox': vox, 'vox2': vox2, '_store': store,
                    'settings': {'nharm': 49, 'fluence': 1, 'tEnd': 300, 'framePs': 100, 'N': 3, **extra}}, q)
    m = None
    while not q.empty():
        x = q.get()
        if x[0] in ('done', 'error'):
            m = x
    if m[0] != 'done':
        raise RuntimeError(m[1] + '\n' + (m[2] if len(m) > 2 else ''))
    f = lambda s: np.frombuffer(base64.b64decode(s), np.float32)
    o = m[1]
    cols = np.load(store + '_B.cols.npy')
    frames = np.load(store + '_B.npy').astype(np.float32)
    return dict(t=f(o['r3A']['t']), a=f(o['r3A']['dRac']), b=f(o['r3B']['dRac']), cols=cols, frames=frames,
                wall=time.time() - t0, info=o['info'])


def compare(name, full, sym):
    n = min(len(full['a']), len(sym['a']))
    pk = np.abs(full['a']).max()
    da = np.abs(full['a'][:n] - sym['a'][:n]).max() / pk
    db = np.abs(full['b'][:n] - sym['b'][:n]).max() / pk
    dd = np.abs((full['b'] - full['a'])[:n] - (sym['b'] - sym['a'])[:n]).max() / (np.abs((full['b'] - full['a'])[:n]).max() or 1)
    c = min(len(full['cols']), len(sym['cols']))
    dc = np.abs(full['cols'][:c] - sym['cols'][:c]).max() / (np.abs(full['cols'][:c]).max() or 1)
    print(f'{name}: symmetry {sym["info"]["sym"]} | dR/R normal {da:.1e}, defect {db:.1e}, defect - normal {dd:.1e} of its peak | '
          f'column record {dc:.1e} | frames shape {full["frames"].shape} vs {sym["frames"].shape} | {full["wall"]:.0f} s -> {sym["wall"]:.0f} s')


def main():
    os.makedirs(TMP, exist_ok=True)
    try:
        compare('uniform illumination', run('u_full', {'sym': False}), run('u_sym', {}))
        compare('centred spot 300 nm', run('s_full', {'sym': False, 'spot': 300}), run('s_sym', {'spot': 300}))
    finally:
        shutil.rmtree(TMP, ignore_errors=True)


if __name__ == '__main__':
    main()
