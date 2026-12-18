"""Structural test: exact Teichmuller r-torsion lift (Theorems A-C, partial).

For random points of the toy curve E(F_1051), the Teichmuller lift returns a
point P~ in E(Z/1051^3 Z) with r*P~ = O and P~ == P (mod 1051).
"""

import numpy as np

from ecdlp_lab import jets
from ecdlp_lab.curve import P, R, MOD, proj_mul


def _random_curve_points(n=6, seed=2026):
    rng = np.random.default_rng(seed)
    pts = []
    while len(pts) < n:
        x = int(rng.integers(0, P))
        rhs = (pow(x, 3, P) + 7) % P
        if rhs == 0:
            continue
        if pow(rhs, (P - 1) // 2, P) == 1:
            y = pow(rhs, (P + 1) // 4, P)  # P == 3 mod 4
            pts.append((x, y))
    return pts


def test_teichmuller_lift_torsion_and_reduction():
    for x, y in _random_curve_points():
        xr, yr = jets.teichmuller_lift(x, y)
        # Reduces to the original point mod p.
        assert xr % P == x % P
        assert yr % P == y % P
        # Exact r-torsion in E(Z/1051^3 Z): r*P~ = O (projective Z-coordinate 0).
        lifted = proj_mul(R, (xr, yr, 1), MOD)
        assert lifted[2] % MOD == 0
