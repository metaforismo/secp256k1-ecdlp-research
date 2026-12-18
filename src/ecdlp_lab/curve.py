"""Affine and projective elliptic-curve arithmetic.

Curve: E: y^2 = x^3 + b over the prime field F_p (default p = 1051) and over
the ring Z/p^K Z (default K = 3, MOD = p^3).  The projective ``proj_add``
formula is the exact Jacobian-free chord/tangent map used in the research log.
"""

from __future__ import annotations

P = 1051
R = 1093
B_CURVE = 7
MOD = P ** 3


def inv_mod(a, m=MOD):
    """Modular inverse of ``a`` modulo ``m`` (``m`` need not be prime)."""
    return pow(a % m, -1, m)


def aff_add(P1, P2, m=MOD, b=B_CURVE, reduce_mod=P):
    """Affine chord/tangent addition on y^2 = x^3 + b.

    Returns ``((x3, y3), lam)`` where ``lam`` is the chord/tangent slope.
    The doubling branch is selected when the two x-coordinates coincide
    modulo ``reduce_mod`` (the log uses ``mod p`` even for the p^K lift).
    """
    x1, y1 = P1
    x2, y2 = P2
    if (x1 - x2) % reduce_mod == 0:
        lam = (3 * x1 * x1 * inv_mod(2 * y1, m)) % m
    else:
        lam = ((y2 - y1) * inv_mod(x2 - x1, m)) % m
    x3 = (lam * lam - x1 - x2) % m
    y3 = (lam * (x1 - x3) - y1) % m
    return (x3, y3), lam


def proj_add(P1, P2, m=MOD, b=B_CURVE):
    """Projective (X : Y : Z) addition formula exactly as in the log."""
    X1, Y1, Z1 = P1
    X2, Y2, Z2 = P2
    b3 = (3 * b) % m
    t0 = (X1 * X2) % m
    t1 = (Y1 * Y2) % m
    t2 = (Z1 * Z2) % m
    t3 = (X1 * Y2 + Y1 * X2) % m
    t4 = (Y1 * Z2 + Z1 * Y2) % m
    t5 = (X1 * Z2 + Z1 * X2) % m
    yp = (t1 + b3 * t2) % m
    ym = (t1 - b3 * t2) % m
    return (
        (t3 * ym - b3 * t4 * t5) % m,
        (yp * ym + 9 * b * t0 * t5) % m,
        (t4 * yp + 3 * t0 * t3) % m,
    )


def proj_neg(Pt, m=MOD):
    """Projective negation (X : Y : Z) -> (X : -Y : Z)."""
    return (Pt[0] % m, (-Pt[1]) % m, Pt[2] % m)


def proj_mul(k, Pt, m=MOD):
    """Scalar multiplication on the projective representation."""
    if k < 0:
        return proj_mul(-k, proj_neg(Pt, m), m)
    res, add = (0, 1, 0), Pt
    while k > 0:
        if k & 1:
            res = proj_add(res, add, m)
        add = proj_add(add, add, m)
        k >>= 1
    return res


def proj_to_aff(Pt, m=MOD):
    """Convert projective to affine by inverting Z."""
    invZ = inv_mod(Pt[2], m)
    return ((Pt[0] * invZ) % m, (Pt[1] * invZ) % m)


def ec_mul(k, Pt, m=P, b=B_CURVE):
    """Plain affine scalar multiplication (used by the doors experiment)."""
    res, add = None, Pt
    while k > 0:
        if k & 1:
            res = add if res is None else aff_add(res, add, m, b)[0]
        add = aff_add(add, add, m, b)[0]
        k >>= 1
    return res
