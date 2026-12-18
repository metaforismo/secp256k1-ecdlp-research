"""Theorem K: exact vanishing of Theta_{E8}(q_0) at the secp256k1 nome.

At secp256k1's nome q_0 = -i exp(-pi sqrt3 / 2) we have q_0^2 = -exp(-pi sqrt3),
and the alternating E8 theta series

    Theta_{E8}(q_0) = 1 + 240 sum_{m>=1} (-1)^m sigma_3(m) exp(-pi sqrt3 m)

vanishes to machine precision in eight shells, giving a natively zero-DC E8
Poisson kernel.
"""

from __future__ import annotations

import math

from .e8 import sigma3

Q2_ABS = math.exp(-math.pi * math.sqrt(3))

__all__ = ["Q2_ABS", "theorem_k_partials"]


def theorem_k_partials(m_max=9):
    """Return ``[(m, term, partial), ...]`` for the alternating E8 series.

    ``term_m = 240 (-1)^m sigma_3(m) |q_0|^(2m)`` and ``partial`` is the running
    partial sum starting from m = 0.
    """
    partial = 1.0
    out = [(0, None, partial)]
    for m in range(1, m_max + 1):
        term = 240.0 * ((-1) ** m) * sigma3(m) * (Q2_ABS ** m)
        partial += term
        out.append((m, term, partial))
    return out
