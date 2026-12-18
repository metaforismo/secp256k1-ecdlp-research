"""j = 0 Jacobi theta_1 jet (Theorem I) and 4D spherical truncation.

For secp256k1 (j = 0) the period ratio is tau = e^{2 pi i / 3} = -1/2 + i sqrt3/2,
so the Jacobi nome is q = exp(i pi tau) = -i exp(-pi sqrt3 / 2).

theta_1(u; q) = 2 sum_{n>=0} (-1)^n q^{(n+1/2)^2} sin((2n+1) u).

The degree-4 jet of theta_1(u + eps) at eps = 0 is (f, f', f''/2, f'''/6).
``c2 = -theta_1'''(0) / (6 theta_1'(0)) = 1 / (pi sqrt3)``.
"""

from __future__ import annotations

import math

import numpy as np

Q_ABS = math.exp(-math.pi * math.sqrt(3) / 2.0)
Q_NOME = -1j * Q_ABS
C2_EXACT = 1.0 / (math.pi * math.sqrt(3))

THETA_U0 = 0.37 + 0.19j
THETA_U1 = -0.52 + 0.41j
THETA_U2 = 0.81 - 0.23j

__all__ = [
    "Q_ABS",
    "Q_NOME",
    "C2_EXACT",
    "truncation_error_bits",
    "truncation_table",
    "theta1_jet_d4",
    "poly_mul_d4",
    "c2_numeric",
    "theorem_i_corrected",
    "count_odd_4d_sphere",
    "eval_spherical_jet_d4",
    "spherical_evaluation",
]


def truncation_error_bits(n_max):
    """Truncation error bound 2 * |q|^{(n_max+1/2)^2}, expressed in bits."""
    return -math.log2(2.0 * (Q_ABS ** ((n_max + 0.5) ** 2)))


def truncation_table(n_maxs=(4, 6, 7, 8, 9)):
    """Return ``[(n_max, err_bits), ...]`` for the truncation-error table."""
    return [(n, truncation_error_bits(n)) for n in n_maxs]


def theta1_jet_d4(u, n_max=8):
    """(f, f', f''/2, f'''/6) for f(eps) = theta_1(u + eps; q) at eps = 0."""
    c0 = c1 = c2 = c3 = 0j
    for n in range(n_max + 1):
        m = 2 * n + 1
        coeff = 2.0 * ((-1) ** n) * (Q_NOME ** ((n + 0.5) ** 2))
        s = np.sin(m * u)
        c = np.cos(m * u)
        c0 += coeff * s
        c1 += coeff * m * c
        c2 += coeff * (-(m ** 2) * s) / 2.0
        c3 += coeff * (-(m ** 3) * c) / 6.0
    return (c0, c1, c2, c3)


def poly_mul_d4(A, B):
    """Product of two degree-4 complex jets, truncated mod eps^4."""
    return (
        A[0] * B[0],
        A[0] * B[1] + A[1] * B[0],
        A[0] * B[2] + A[1] * B[1] + A[2] * B[0],
        A[0] * B[3] + A[1] * B[2] + A[2] * B[1] + A[3] * B[0],
    )


def c2_numeric(n_max=8):
    """Numerical c2 = -theta_1'''(0) / (6 theta_1'(0)) from the series."""
    _, th1_p0, _, th1_ppp0_div6 = theta1_jet_d4(0.0, n_max=n_max)
    return (-th1_ppp0_div6 / th1_p0).real


def theorem_i_corrected(n_max=8):
    """Corrected Theorem I: return (val_zero, val_bad) for d = 4.

    val_zero = [eps^3] prod theta_1(u_j+eps) + 4 c2 [eps^1] prod theta_1(u_j+eps)
    with sum u_j = 0 (expected ~1e-16) and with sum u_j = 0.1 (expected ~0.109).
    """
    c2 = c2_numeric(n_max)
    u0, u1, u2 = THETA_U0, THETA_U1, THETA_U2
    u3 = -(u0 + u1 + u2)

    J_prod = (1 + 0j, 0j, 0j, 0j)
    for u in [u0, u1, u2, u3]:
        J_prod = poly_mul_d4(J_prod, theta1_jet_d4(u, n_max=n_max))

    J_bad = (1 + 0j, 0j, 0j, 0j)
    for u in [u0, u1, u2, u3 + 0.1]:
        J_bad = poly_mul_d4(J_bad, theta1_jet_d4(u, n_max=n_max))

    val_zero = J_prod[3] + 4.0 * c2 * J_prod[1]
    val_bad = J_bad[3] + 4.0 * c2 * J_bad[1]
    return val_zero, val_bad


def count_odd_4d_sphere(R2):
    """Exact number of (2Z+1)^4 lattice points with squared norm <= R2."""
    m_max = int(math.isqrt(R2))
    odds = [m for m in range(-m_max, m_max + 1) if m % 2 != 0]
    cnt = 0
    for m0 in odds:
        r1 = R2 - m0 * m0
        for m1 in odds:
            r2 = r1 - m1 * m1
            if r2 < 0:
                continue
            for m2 in odds:
                r3 = r2 - m2 * m2
                if r3 < 0:
                    continue
                for m3 in odds:
                    if m3 * m3 <= r3:
                        cnt += 1
    return cnt


def _a_coeff(m):
    """Fourier coefficient of e^{i m u} in theta_1(u; q) for odd m."""
    if m > 0:
        n = (m - 1) // 2
        return ((-1) ** n) * (Q_NOME ** ((n + 0.5) ** 2)) / 1j
    n = (-m - 1) // 2
    return -((-1) ** n) * (Q_NOME ** ((n + 0.5) ** 2)) / 1j


def eval_spherical_jet_d4(us, R2=64):
    """Spherically truncated 4D Fourier sum of Theorem I over (2Z+1)^4."""
    m_max = int(math.isqrt(R2))
    odds = [m for m in range(-m_max, m_max + 1) if m % 2 != 0]
    a_tab = {m: _a_coeff(m) for m in odds}
    e_tab = [{m: np.exp(1j * m * u) for m in odds} for u in us]
    total = 0j
    for m0 in odds:
        r1 = R2 - m0 * m0
        t0 = a_tab[m0] * e_tab[0][m0]
        for m1 in odds:
            r2 = r1 - m1 * m1
            if r2 < 0:
                continue
            t1 = t0 * a_tab[m1] * e_tab[1][m1]
            for m2 in odds:
                r3 = r2 - m2 * m2
                if r3 < 0:
                    continue
                t2 = t1 * a_tab[m2] * e_tab[2][m2]
                for m3 in odds:
                    if m3 * m3 <= r3:
                        M = m0 + m1 + m2 + m3
                        w = ((1j * M) ** 3) / 6.0 + 4.0 * C2_EXACT * (1j * M)
                        total += t2 * a_tab[m3] * e_tab[3][m3] * w
    return total


def spherical_evaluation(R2=64):
    """Return (v_zero, v_bad) for the spherically truncated Theorem I."""
    u0, u1, u2 = THETA_U0, THETA_U1, THETA_U2
    u3 = -(u0 + u1 + u2)
    v_zero = eval_spherical_jet_d4([u0, u1, u2, u3], R2=R2)
    v_bad = eval_spherical_jet_d4([u0, u1, u2, u3 + 0.1], R2=R2)
    return v_zero, v_bad
