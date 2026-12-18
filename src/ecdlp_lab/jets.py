"""Weierstrass jets, the slope cocycle and the Teichmuller r-torsion lift.

All arithmetic is taken verbatim from the research log: the canonical
vectorial splitting ``zeta_tilde``, the degree-4 normalized Weierstrass jet
``jet_d4``, its truncated product ``jet_mul_d4`` and the epsilon-rescaling
``jet_scale_eps``, all modulo ``MOD = p^3`` (p = 1051, r = 1093).
"""

from __future__ import annotations

import math

import numpy as np

from .curve import (
    P,
    R,
    B_CURVE,
    MOD,
    inv_mod,
    aff_add,
    proj_add,
    proj_neg,
    proj_mul,
    proj_to_aff,
)

__all__ = [
    "slope_cocycle",
    "zeta_tilde",
    "teichmuller_lift",
    "jet_d4",
    "jet_mul_d4",
    "jet_scale_eps",
    "primitive_cube_root_mod_p3",
    "lll_reduce",
    "lll_jet_scaling_audit",
]


def slope_cocycle(n, P_aff, m=MOD):
    """Double-and-add slope cocycle S(n) and the point n*P.

    Returns ``(S, current_point)`` where successive slopes are accumulated as
    ``S = 2*S + lam`` on doubling and ``S = S + lam`` on addition.
    """
    bits = bin(n)[2:]
    cur_P, cur_S = P_aff, 0
    for bit in bits[1:]:
        cur_P, lam = aff_add(cur_P, cur_P, m)
        cur_S = (2 * cur_S + lam) % m
        if bit == "1":
            cur_P, lam = aff_add(cur_P, P_aff, m)
            cur_S = (cur_S + lam) % m
    return cur_S, cur_P


def zeta_tilde(P_aff, m=MOD):
    """Canonical vectorial splitting zeta_tilde = -(1/r) * S(r+1)."""
    S_rp1, _ = slope_cocycle(R + 1, P_aff, m)
    return (-inv_mod(R, m) * S_rp1) % m


def teichmuller_lift(x_fp, y_fp, m=MOD, p=P):
    """Exact Teichmuller r-torsion lift of an affine point to E(Z/p^3 Z)[r].

    Starting from ``(x_fp, y_fp) in E(F_p)`` (whose order divides r), lift y to
    Z/p^3 Z by Hensel on ``y^2 = x^3 + b``, then iteratively correct the point
    so that ``r * P_cur`` is (numerically) the identity, using three Newton
    correction steps at the r-torsion.
    """
    y_l = y_fp % p
    cur = p
    while cur < m:
        nxt = min(cur * cur, m)
        y_l = (
            y_l - (y_l * y_l - (x_fp ** 3 + B_CURVE)) * inv_mod(2 * y_l, nxt)
        ) % nxt
        cur = nxt
    P_cur = (x_fp % m, y_l, 1)
    inv_r = inv_mod(R, m)
    for _ in range(3):
        Rt = proj_mul(R, P_cur, m)
        t_R = (-Rt[0] * inv_mod(Rt[1], m)) % m
        if t_R == 0:
            break
        t_T = (t_R * inv_r) % m
        t3 = pow(t_T, 3, m)
        s_T = t3
        for _ in range(3):
            s_T = (t3 + B_CURVE * pow(s_T, 3, m)) % m
        T = ((-t_T) % m, 1, (-s_T) % m)
        P_cur = proj_add(P_cur, proj_neg(T, m), m)
        xc, yc = proj_to_aff(P_cur, m)
        P_cur = (xc, yc, 1)
    return proj_to_aff(P_cur, m)


def jet_d4(Pt_aff, m=MOD):
    """Degree-4 normalized jet J = (1, z, (z^2-x)/2, (z^3-3zx-2y)/6)."""
    x, y = Pt_aff
    z = zeta_tilde(Pt_aff, m)
    inv2, inv6 = inv_mod(2, m), inv_mod(6, m)
    return (
        1,
        z,
        ((z * z - x) * inv2) % m,
        ((pow(z, 3, m) - 3 * z * x - 2 * y) * inv6) % m,
    )


def jet_mul_d4(A, B, m=MOD):
    """Product of two degree-4 jets, truncated mod eps^4."""
    return (
        (A[0] * B[0]) % m,
        (A[0] * B[1] + A[1] * B[0]) % m,
        (A[0] * B[2] + A[1] * B[1] + A[2] * B[0]) % m,
        (A[0] * B[3] + A[1] * B[2] + A[2] * B[1] + A[3] * B[0]) % m,
    )


def jet_scale_eps(J, alpha, m=MOD):
    """Evaluate ``J(alpha * eps)`` mod (eps^4, m)."""
    return tuple((J[k] * pow(alpha, k, m)) % m for k in range(4))


def primitive_cube_root_mod_p3():
    """Primitive cube root of unity zeta_3 modulo MOD = p^3 (p = 1051)."""
    z3 = next(g for g in range(2, P) if (g * g + g + 1) % P == 0)
    cur = P
    while cur < MOD:
        nxt = min(cur * cur, MOD)
        z3 = (z3 - (z3 * z3 + z3 + 1) * inv_mod(2 * z3 + 1, nxt)) % nxt
        cur = nxt
    return z3


def lll_reduce(B, delta=0.99):
    """Simple pure-Python/numpy LLL reduction for small integer matrices."""
    B = [np.array(row, dtype=np.float64) for row in B]
    n = len(B)

    def gs(basis):
        ortho = [v.copy() for v in basis]
        mu = np.zeros((n, n))
        for i in range(n):
            for j in range(i):
                denom = np.dot(ortho[j], ortho[j])
                mu[i, j] = np.dot(basis[i], ortho[j]) / denom if denom > 0 else 0
                ortho[i] -= mu[i, j] * ortho[j]
        return ortho, mu

    ortho, mu = gs(B)
    k = 1
    while k < n:
        for j in range(k - 1, -1, -1):
            if abs(mu[k, j]) > 0.5:
                B[k] -= round(mu[k, j]) * B[j]
                ortho, mu = gs(B)
        if np.dot(ortho[k], ortho[k]) >= (delta - mu[k, k - 1] ** 2) * np.dot(
            ortho[k - 1], ortho[k - 1]
        ):
            k += 1
        else:
            B[k], B[k - 1] = B[k - 1], B[k]
            ortho, mu = gs(B)
            k = max(k - 1, 1)
    return [np.round(v).astype(np.int64) for v in B]


def _lll_row(label, mod_p, jet_fp):
    L_mat = [
        [jet_fp[0], jet_fp[1], jet_fp[2], jet_fp[3]],
        [0, mod_p, 0, 0],
        [0, 0, mod_p, 0],
        [0, 0, 0, mod_p],
    ]
    red = lll_reduce(L_mat)
    best_inf = min(int(np.max(np.abs(v))) for v in red if np.any(v != 0))
    bits_p = math.log2(mod_p)
    bits_best = math.log2(best_inf)
    return {
        "label": label,
        "bits_p": bits_p,
        "bits_best": bits_best,
        "ratio": bits_best / bits_p,
    }


def lll_jet_scaling_audit():
    """4D LLL projective jet-scaling audit for p = 1051 and a 31-bit prime."""
    Z_hat = teichmuller_lift(3, 666)
    J_Z = jet_d4(Z_hat, MOD)
    return [
        _lll_row("p = 1051 (10-bit)", P, tuple(c % P for c in J_Z)),
        _lll_row(
            "p = 2^31 - 1 (31-bit)",
            2147483647,
            (1, 1234567891, 987654321, 1928374651),
        ),
    ]
