"""Faster supercell (jobs.worker_super): the reference computed as the unit cell (tiled) instead of the full reference
supercell, and the depth cut below the defect. OP example K=10, U 0 -> 2, N = 3, 300 ps.
  python tests/test_supercell_fast.py
Expected (2026-11-27): unit-cell reference identical to the full reference supercell (dR/R and defect - reference to
~1e-6, 4x faster); the automatic depth cut (margin = fastest sound speed x time / 2 below the defect) leaves the
defect - reference signal unchanged within the computed time. (A fixed 300 nm margin changed it by 38 %: in a layered
stack the waves passing the defect keep reflecting from the layers below.)
"""
import base64
import json
import os
import queue
import sys
import time

import numpy as np

ROOT = os.path.join(os.path.dirname(__file__), '..')
sys.path.insert(0, ROOT)
from phonon import jobs as J  # noqa: E402


def run(extra):
    vox = json.load(open(os.path.join(ROOT, 'out', 'sf_OP_K10.vox.json')))
    vox2 = json.load(open(os.path.join(ROOT, 'out', 'sf_OP_K10_U2.vox.json')))
    q = queue.Queue()
    t0 = time.time()
    J.worker_super({'vox': vox, 'vox2': vox2, 'settings': {'nharm': 49, 'fluence': 1, 'tEnd': 300, 'framePs': 100, 'N': 3, **extra}}, q)
    m = None
    while not q.empty():
        x = q.get()
        if x[0] in ('done', 'error'):
            m = x
    if m[0] != 'done':
        raise RuntimeError(m[1])
    f = lambda s: np.frombuffer(base64.b64decode(s), np.float32)
    o = m[1]
    return f(o['r3A']['t']), f(o['r3A']['dRac']), f(o['r3B']['dRac']), time.time() - t0, o['info']


def main():
    tF, aF, bF, wF, _ = run({'refFull': True})
    tU, aU, bU, wU, iU = run({})
    n = min(len(aF), len(aU))
    pk = np.abs(aF).max()
    print(f'unit-cell reference vs full reference supercell: dR/R max diff {np.abs(aU[:n] - aF[:n]).max() / pk:.1e}, '
          f'defect - ref max diff {np.abs((bU - aU)[:n] - (bF - aF)[:n]).max() / pk:.1e} of the ref peak | {wF:.0f} s -> {wU:.0f} s')
    tC, aC, bC, wC, iC = run({'cut': True})
    t = tU[tU <= tC[-1]]
    I = lambda tt, y: np.interp(t, tt, y)
    d0, d1 = I(tU, bU - aU), I(tC, bC - aC)
    print(f'auto depth cut at {iC["cut"]} nm: ref dR/R diff {np.abs(I(tC, aC) - I(tU, aU)).max() / pk:.1e}, '
          f'defect - ref diff {np.abs(d1 - d0).max() / np.abs(d0).max():.1e} of its peak | {wU:.0f} s -> {wC:.0f} s')


if __name__ == '__main__':
    main()
