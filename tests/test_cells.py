"""How wide the cells may be: waves going down a W post against the exact answer (Pochhammer and Chree: a free round rod), standing waves of an array of
contacts, and what the page foretells from two runs (web/cellMath.js).

  python tests/test_cells.py
With whole cells the walls made the error fall only with dx; with shared cells (phonon/mix.py) it falls with dx^2, as for a grid without walls. So what is left
is the number of cells for a wave: standing waves between contacts near 80 GHz are 1.3 % slow with dx 5 nm, which adds up over the echoes.
"""
import json
import os
import subprocess
import sys

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sl
from scipy.optimize import brentq
from scipy.special import jv

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..'))
sys.path.insert(0, ROOT)
from phonon import fdtd as F  # noqa: E402
from phonon import materials as M  # noqa: E402
from phonon.structure import Grid  # noqa: E402

W = M.get('w')


def disc(dx, n, r, x0, s=16):
    """Share (in 16ths) of the cells inside a circle, and whether their middle is."""
    x, c = (np.arange(n * s) + 0.5) * dx / s - x0, (np.arange(n) + 0.5) * dx - x0
    return np.round((x[:, None] ** 2 + x ** 2 < r * r).reshape(n, s, n, s).mean((1, 3)) * 16).astype(int), c[:, None] ** 2 + c ** 2 < r * r


def shares(two):
    """Table: empty, the materials, then w in 16ths with the second material (two) or with nothing; materials w, ox, si."""
    return np.vstack([np.eye(5)[:4, 1:], [[v / 16, (1 - v / 16) * two, 0, 0] for v in range(1, 16)]])


def row(dx, r, pitch, share, filled):
    """The engine's coefficients in one row of cells through a post."""
    n = round(pitch / dx)
    q, inside = disc(dx, n, r, pitch / 2)
    rest = 2 if filled else 0
    ids = np.broadcast_to(np.where(inside, 1, rest), (6, n, n)).astype(np.uint8)
    mix = np.broadcast_to(np.where(q == 16, 1, np.where(q == 0, rest, q + 3)), ids.shape).astype(np.uint16)
    g = Grid(ids, ['w', 'ox', 'si'], dx, dx, 5.0, **(dict(mix=mix, parts=shares(filled)) if share else {}))
    s = F.Sim(g, optics='simple', atten=0, sub_extra=0, sponge=0)
    return {a: getattr(s, a)[s.k_surf + 2].astype(float) for a in ('bx', 'by', 'bz', 'l2m', 'lam', 'mxy', 'mxz', 'myz')}, inside


def modes(dx, r, pitch, share, filled, k, f0, nev=12):
    """[(share of the post's vertical motion, frequency)] of the waves exp(i k z) near f0 in that row: the engine's own differences sideways, exact in depth and time."""
    d, inside = row(dx, r, pitch, share, filled)
    n = len(inside)
    N, h, eye = n * n, dx * 1e-9, sp.identity(n)
    step = sp.csr_matrix(np.roll(np.eye(n), 1, axis=1)) - eye
    px, py, one, no = sp.kron(eye, step) / h, sp.kron(step, eye) / h, k * sp.identity(N), sp.csr_matrix((N, N))
    exx, eyy, ezz = sp.hstack([-px.T, no, no]), sp.hstack([no, -py.T, no]), sp.hstack([no, no, one])       # of (ux, uy, i uz)
    D = lambda a: sp.diags(d[a].ravel())
    lam, tr = D('lam'), exx + eyy + ezz
    S = sum(e.T @ (lam @ tr + (D('l2m') - lam) @ e) for e in (exx, eyy, ezz))
    for c, e in (('mxy', sp.hstack([py, px, no])), ('mxz', sp.hstack([-one, no, px])), ('myz', sp.hstack([no, -one, py]))):
        S = S + e.T @ D(c) @ e
    b = np.sqrt(np.concatenate([d[a].ravel() for a in ('bx', 'by', 'bz')]))
    on = np.flatnonzero(b > 0)
    A = (sp.diags(b) @ S @ sp.diags(b)).tocsr()[on][:, on]
    val, vec = sl.eigsh(A.tocsc() / 1e24, k=nev, sigma=(2 * np.pi * f0) ** 2 / 1e24)
    m = np.zeros(3 * N)
    m[on] = 1 / b[on]                                                       # root of the mass
    out = []
    for v, e in zip(val, vec.T):
        y = np.zeros(3 * N)
        y[on] = e
        z = m[2 * N:] * inside.ravel()
        out.append((float((y[2 * N:] @ z) ** 2 / (z @ z)), float(np.sqrt(abs(v) * 1e24) / 2 / np.pi)))
    return sorted(out, reverse=True)


def rod_speed(ks, r):
    """Speed of the slowest-varying lengthwise wave of a free W rod, exact."""
    def f(c, k):
        w = c * k
        a, b = np.sqrt(complex((w / W.vL) ** 2 - k * k)), np.sqrt(complex((w / W.vT) ** 2 - k * k))
        v = (2 * a / r * (b * b + k * k) * jv(1, a * r) * jv(1, b * r) - (b * b - k * k) ** 2 * jv(0, a * r) * jv(1, b * r) - 4 * k * k * a * b * jv(1, a * r) * jv(0, b * r)) / b
        return v.real if abs(v.real) >= abs(v.imag) else v.imag
    c, out, all_k = np.sqrt(W.mu * (3 * W.lam + 2 * W.mu) / (W.lam + W.mu) / W.rho), [], np.linspace(ks[0] / 20, ks[-1], 400)
    for k in all_k:
        g = np.linspace(c * 1.004, c * 0.98, 60)
        v = [f(x, k) for x in g]
        i = next(i for i in range(59) if v[i] * v[i + 1] < 0)
        c = brentq(f, g[i], g[i + 1], args=(k,))
        out.append(c)
    return np.interp(ks, all_k, out)


def rod():
    ks = np.array([0.02, 0.04, 0.06, 0.08]) * 1e9
    ex = rod_speed(ks, 20e-9)
    for share in (False, True):
        for dx in (5, 2.5, 1.25):
            e = [100 * (modes(dx, 20, 60, share, False, k, c * k / 2 / np.pi)[0][1] * 2 * np.pi / k / c - 1) for k, c in zip(ks, ex)]
            print(f'free W rod 40 nm wide, dx {dx} nm, {"shares" if share else "whole cells"}: speed ' + ', '.join(f'{v:+.2f}' for v in e) + ' % at ' + ', '.join(f'{c * k / 2e9 / np.pi:.0f}' for k, c in zip(ks, ex)) + ' GHz')
        assert abs(e[1]) < 0.05 and abs(e[3]) < (0.12 if share else 0.25)


def array():
    f = {(s, dx): next(q for q in modes(dx, 20, 80, s, True, 0.02e9, 82e9, 16) if 70e9 < q[1] < 95e9)[1] / 1e9 for s in (False, True) for dx in (5, 2.5, 1.25)}
    for s in (False, True):
        a, b, c = (f[s, dx] for dx in (5, 2.5, 1.25))
        print(f'standing wave between W contacts in oxide, {"shares" if s else "whole cells"}: {a:.2f}, {b:.2f}, {c:.2f} GHz with dx 5, 2.5, 1.25 nm: the change shrinks {(b - a) / (c - b):.1f} x')
    assert (f[True, 2.5] - f[True, 5]) / (f[True, 1.25] - f[True, 2.5]) > 2.7


def contact(dx, left):
    """A quarter of a W contact, 40 nm wide and 300 nm deep every 80 nm in oxide on Si, under 30 nm of W; left: nm of oxide left at its foot. Surface motion."""
    n = round(40 / dx)
    q, inside = disc(dx, n, 20, 0)
    ids = np.full((86, n, n), 2, np.uint8)
    ids[:6], ids[66:] = 1, 3
    mix, foot = ids.astype(np.uint16), 66 - round(left / 5)
    ids[6:foot, inside] = 1
    mix[6:foot] = np.where(q == 16, 1, np.where(q == 0, 2, q + 3))
    s = F.Sim(Grid(ids, ['w', 'ox', 'si'], dx, dx, 5.0, mix=mix, parts=shares(True)), optics='simple', fluence=1.0)
    s.mirror = (True, True)
    r = s.run(300, rec_ps=0.25, progress=False)
    return np.interp(np.arange(0, 299, 0.25), r['t'], r['us'])


def foretold():
    y = {dx: contact(dx, 20) - contact(dx, 0) for dx in (5, 2.5, 1.25)}
    js = ("import { judge, apart, below } from './web/cellMath.js'; let s = ''; for await (const d of process.stdin) s += d; const Y = JSON.parse(s), t = Y[0].map((_, i) => i * 0.25), j = judge(5, t, Y[0], t, Y[1]);"
          "console.log(JSON.stringify({ ...j, real: apart(t, Y[1], t, Y[2]), low: apart(t, below(t, Y[0], j.clean), t, below(t, Y[2], j.clean)) }));")
    r = subprocess.run(['node', '--input-type=module', '-e', js], input=json.dumps([list(y[d]) for d in (5, 2.5, 1.25)]), capture_output=True, text=True, cwd=ROOT, check=True)
    j = json.loads(r.stdout)
    print(f'contact, dx 5 and 2.5 nm: the defect part differs by {100 * j["off"]:.0f} %; foretold for 2.5 nm {100 * j["left"]:.0f} %, against 1.25 nm it is {100 * j["real"]:.0f} %; '
          f'below {j["clean"]:.0f} GHz dx 5 nm is {100 * j["low"]:.0f} % off; dx for 10 %: {j["want"]:.1f} nm')
    assert 0.8 < j['left'] / j['real'] < 1.7 and j['low'] < 0.15 and 1.2 < j['want'] < 2


def slept():
    """The PC's measured speed after a run through which it slept, and after a normal one that follows a bad value."""
    from unittest import mock
    from phonon import cache as C
    import tempfile
    with tempfile.TemporaryDirectory() as d, mock.patch.object(C, 'out_dir', lambda: d):
        C.record_speed(fdtd=1e-8)
        C.record_speed(fdtd=1e-5)
        assert C.speed()['fdtd'] <= 1.5e-8 * 1.001
        C.record_speed(rcwa=1.0)
        C.record_speed(rcwa=0.01)
        assert C.speed()['rcwa'] == 0.01


if __name__ == '__main__':
    for f in (rod, array, foretold, slept):
        f()
