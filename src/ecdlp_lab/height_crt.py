"""Phi_Z height bound and exact auxiliary-prime (CRT) audit for Theorem F.

For d = 4 digits and algebraic degree 3, the exact integer height of the
indicator Phi_Z(v) = [eps^3] prod_j J_j(v_j; eps) is bounded by
``(1/2) p^3 + 3 p^2 + 2 p < 2^{3b - 1}`` where ``b = log2(p)``.  Detecting
``p | Phi_Z(v)`` by CRT needs auxiliary primes ``l_1..l_s`` whose product
exceeds ``2^{3b}``; ``tau_alg = log2(prod l_i) / 8`` measures the per-dimension
cost across the D = 8 real GLV dimensions.
"""

from __future__ import annotations

import math

import numpy as np

__all__ = ["primes_up_to", "aux_prime_count", "height_audit", "SECP256K1_P"]

SECP256K1_P = (1 << 256) - (1 << 32) - 977


def primes_up_to(limit):
    """All primes <= limit via the sieve of Eratosthenes."""
    sieve = [True] * (limit + 1)
    sieve[0] = sieve[1] = False
    for i in range(2, int(limit ** 0.5) + 1):
        if sieve[i]:
            for j in range(i * i, limit + 1, i):
                sieve[j] = False
    return [i for i, ok in enumerate(sieve) if ok]


def aux_prime_count(target_bits):
    """Number of smallest primes whose product exceeds 2^target_bits.

    Returns ``(count, largest_prime, log2_product)``.
    """
    ps = primes_up_to(5000)
    acc = 0.0
    for idx, ell in enumerate(ps, 1):
        acc += math.log2(ell)
        if acc > target_bits:
            return idx, ell, acc
    return None


def _mc_max_phi(p_val, samples=5000, rng=None):
    """Monte-Carlo max of |Phi_Z(v)| over ``samples`` centered random jets."""
    max_phi = 0
    for _ in range(samples):
        c = rng.integers(
            -(p_val // 2), p_val // 2, size=(4, 3), dtype=np.int64
        ).tolist()
        t111 = (
            c[0][0] * c[1][0] * c[2][0]
            + c[0][0] * c[1][0] * c[3][0]
            + c[0][0] * c[2][0] * c[3][0]
            + c[1][0] * c[2][0] * c[3][0]
        )
        t21 = sum(c[i][1] * c[j][0] for i in range(4) for j in range(4) if i != j)
        t3 = sum(c[i][2] for i in range(4))
        val = abs(int(t111 + t21 + t3))
        if val > max_phi:
            max_phi = val
    return max_phi


def height_audit(seed=2026, samples=5000):
    """Run the height/CRT audit for p = 1051, 2^31 - 1 and 256-bit secp256k1."""
    rng = np.random.default_rng(seed)
    rows = []
    for label, p_val in [
        ("10-bit (p=1051)", 1051),
        ("31-bit (p=2^31-1)", 2147483647),
        ("256-bit (secp256k1)", SECP256K1_P),
    ]:
        b = math.log2(p_val)
        bound_bits = 3 * b - 1.0
        s_cnt, max_ell, log2_M = aux_prime_count(bound_bits + 1.0)
        tau_alg = log2_M / 8.0
        if p_val < (1 << 60):
            max_phi = _mc_max_phi(p_val, samples=samples, rng=rng)
            emp_bits = math.log2(max_phi)
        else:
            emp_bits = None
        rows.append(
            {
                "label": label,
                "p": p_val,
                "b": b,
                "bound_bits": bound_bits,
                "emp_bits": emp_bits,
                "s_cnt": s_cnt,
                "max_ell": max_ell,
                "log2_M": log2_M,
                "tau_alg": tau_alg,
            }
        )
    return rows
