"""Exact answer: a plane longitudinal wave going down (+z) meets an empty ball in an endless solid (Ying and Truell 1956).
Displacement u = grad phi + curl curl (r psi), time e^{-iwt}; both potentials are sums over n of A h_n(kr) P_n and B h_n(Kr) P_n and the
surface of the ball carries no force. Everything in units of the ball: lengths in m, speeds in m/s."""
import numpy as np
from scipy.special import eval_legendre, spherical_jn, spherical_yn


def _f(n, k, r, out):
    """Radial function and its first two derivatives by r; out: h_n (outgoing), else j_n."""
    x = k * r
    f, d = spherical_jn(n, x), spherical_jn(n, x, True)
    if out:
        f, d = f + 1j * spherical_yn(n, x), d + 1j * spherical_yn(n, x, True)
    d = d * k
    return f, d, -2 / r * d - (k * k - n * (n + 1) / r ** 2) * f


def coefficients(w, a, vL, vT):
    """A, B (order, frequency) for unit displacement of the wave coming in."""
    k, K, q = w / vL, w / vT, (vL / vT) ** 2 - 2                 # q = lambda / mu
    top = int(np.max(K) * a) + 8
    A, B = np.zeros((2, top + 1, len(w)), complex)
    for n in range(top + 1):
        m = n * (n + 1)
        push = lambda f, d, s: (-q * k * k * f + 2 * s, 2 * (d / a - f / a ** 2))         # rr and rt stress of phi, over mu
        turn = lambda g, d, s: (2 * m * (d / a - g / a ** 2), s + (m - 2) * g / a ** 2)    # of psi
        c = 1j ** n * (2 * n + 1) / (1j * k)
        i1, i2 = push(*_f(n, k, a, False))
        p1, p2 = push(*_f(n, k, a, True))
        if n == 0:
            A[0] = -c * i1 / p1
            continue
        s1, s2 = turn(*_f(n, K, a, True))
        D = p1 * s2 - p2 * s1
        A[n], B[n] = c * (-i1 * s2 + i2 * s1) / D, c * (-p1 * i2 + p2 * i1) / D
    return A, B


def scattered(w, a, vL, vT, x, z):
    """(ux, uz) of the scattered wave at the point (x, 0, z) from the middle of the ball, z down."""
    A, B = coefficients(w, a, vL, vT)
    r, c = np.hypot(x, z), z / np.hypot(x, z)
    s = np.sqrt(1 - c * c)
    ur = ut = 0
    for n in range(len(A)):
        f, d, _ = _f(n, w / vL, r, True)
        g, e, _ = _f(n, w / vT, r, True)
        P = eval_legendre(n, c)
        dP = 0 if s < 1e-9 or n == 0 else -n * (eval_legendre(n - 1, c) - c * P) / s       # by the angle
        ur = ur + (A[n] * d + n * (n + 1) * B[n] * g / r) * P
        ut = ut + (A[n] * f / r + B[n] * (g / r + e)) * dP
    return ur * s + ut * c, ur * c - ut * s


def signal(v, dt, a, vL, vT, x, z):
    """(vx, vz) at the point for the wave whose velocity at the middle of the ball would be v(t), v sampled every dt."""
    n = len(v)
    F, w = np.fft.rfft(v), 2 * np.pi * np.fft.rfftfreq(n, dt)
    use = np.abs(F) > 1e-7 * np.abs(F).max()
    use[0] = False
    out = np.zeros((2, len(F)), complex)
    out[:, use] = scattered(w[use], a, vL, vT, x, z)
    return [np.fft.irfft(F * np.conj(q), n) for q in out]
