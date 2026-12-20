"""Lattice geometry: reciprocal vectors and the set of Fourier harmonics (diffraction orders) kept.

Real-space lattice a1, a2 (nm, in-plane Cartesian). Reciprocal b_i . a_j = 2 pi delta_ij. Harmonic (m, n) has the
in-plane vector G = m b1 + n b2. A 1D lattice (structure invariant along a2) keeps n = 0 only.
"""
import numpy as np


def reciprocal(a1, a2):
    A = np.array([[a1[0], a2[0]], [a1[1], a2[1]]], float)
    B = 2 * np.pi * np.linalg.inv(A).T
    return B[:, 0], B[:, 1]


def harmonics(a1, a2, nharm, one_d=False):
    """Integer pairs (m, n) of the nharm shortest reciprocal vectors, completed to whole shells of equal |G| so
    the truncation keeps the lattice symmetry. Returns an (N, 2) int array, (0, 0) first."""
    b1, b2 = reciprocal(a1, a2)
    if one_d:
        M = max(0, (int(nharm) - 1) // 2)
        m = np.concatenate([[0], np.ravel(np.column_stack([np.arange(1, M + 1), -np.arange(1, M + 1)]))]).astype(int)
        return np.column_stack([m, np.zeros_like(m)])
    R = int(np.ceil(np.sqrt(nharm))) + 4
    # reach far enough along the shorter reciprocal vector for very elongated cells
    ratio = max(np.linalg.norm(b1), np.linalg.norm(b2)) / max(1e-30, min(np.linalg.norm(b1), np.linalg.norm(b2)))
    R = int(R * max(1.0, np.sqrt(ratio))) + 1
    m, n = np.meshgrid(np.arange(-R, R + 1), np.arange(-R, R + 1), indexing='ij')
    m, n = m.ravel(), n.ravel()
    G = np.hypot(m * b1[0] + n * b2[0], m * b1[1] + n * b2[1])
    order = np.lexsort((n, m, G))
    m, n, G = m[order], n[order], G[order]
    k = min(int(nharm), len(G))
    gmax = G[k - 1] * (1 + 1e-9) + 1e-12
    keep = G <= gmax
    return np.column_stack([m[keep], n[keep]]).astype(int)


def kvectors(a1, a2, mn, kx, ky, k0):
    """Normalized in-plane wavevectors (Kx, Ky) = (k_inc + G) / k0 of every harmonic."""
    b1, b2 = reciprocal(a1, a2)
    Gx = mn[:, 0] * b1[0] + mn[:, 1] * b2[0]
    Gy = mn[:, 0] * b1[1] + mn[:, 1] * b2[1]
    return (kx + Gx) / k0, (ky + Gy) / k0
