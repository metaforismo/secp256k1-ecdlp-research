"""Door 1 (genus-2 bielliptic cover) and Door 2 (split Hecke orbits).

Door 1: the degree-2 bielliptic cover C: Y^2 = X^6 + b over F_p with its two
commuting involutions mapping onto E: y^2 = x^3 + b and E': y^2 = x^3 + b^2.

Door 2: the split Hecke endomorphisms alpha_ell = a + b*phi (norm ell) acting on
E(F_p) as scalar multiplication by an eigenvalue lambda_ell in (Z/rZ)^*, whose
multiplicative order gives the size of the smallest invariant subset.
"""

from __future__ import annotations

from .curve import P as _P, R as _R, B_CURVE, inv_mod, ec_mul

P = _P
R = _R


def genus2_cover(p=P, b=B_CURVE):
    """Return the bielliptic cover point counts for phi_1 and phi_2."""
    c_pts = []
    for X in range(1, p):
        rhs = (pow(X, 6, p) + b) % p
        if pow(rhs, (p - 1) // 2, p) == 1:
            Y = pow(rhs, (p + 1) // 4, p)  # p = 1051 == 3 mod 4
            c_pts.append((X, Y))
            c_pts.append((X, p - Y))

    ok_E, ok_Ep = 0, 0
    for X, Y in c_pts:
        x1, y1 = (X * X) % p, Y
        if (y1 * y1 - (pow(x1, 3, p) + b)) % p == 0:
            ok_E += 1
        invX = inv_mod(X, p)
        x2 = (b * invX * invX) % p
        y2 = (b * Y * pow(invX, 3, p)) % p
        if (y2 * y2 - (pow(x2, 3, p) + b * b)) % p == 0:
            ok_Ep += 1

    return {
        "n_points": len(c_pts),
        "ok_E": ok_E,
        "ok_Ep": ok_Ep,
        "E_label": "y^2 = x^3 + 7",
        "Ep_label": "y^2 = x^3 + 49",
    }


def mult_order(a, mod):
    """Exact multiplicative order of ``a`` modulo the prime ``mod``."""
    n = mod - 1
    facs, tmp = [], n
    d = 2
    while d * d <= tmp:
        if tmp % d == 0:
            facs.append(d)
            while tmp % d == 0:
                tmp //= d
        d += 1
    if tmp > 1:
        facs.append(tmp)
    ord_a = n
    for f in facs:
        while ord_a % f == 0 and pow(a, ord_a // f, mod) == 1:
            ord_a //= f
    return ord_a


def hecke_orbits(p=P, r=R, a_list=((7, 3, 1), (13, 4, 1), (19, 5, 2))):
    """Split Hecke eigenvalues and orbit sizes on E(F_p)."""
    Pt = (3, 666)
    z3 = next(g for g in range(2, p) if (g * g + g + 1) % p == 0)
    phi_P = ((z3 * Pt[0]) % p, Pt[1])
    lam_glv = next(k for k in range(1, r) if ec_mul(k, Pt, p) == phi_P)

    rows = []
    for ell, a_c, b_c in a_list:
        assert a_c * a_c - a_c * b_c + b_c * b_c == ell
        lam_ell = (a_c + b_c * lam_glv) % r
        ord_ell = mult_order(lam_ell, r)
        rows.append(
            {
                "ell": ell,
                "a": a_c,
                "b": b_c,
                "eigenvalue": lam_ell,
                "orbit": ord_ell,
                "orbit_total": r - 1,
            }
        )
    return {"lam_glv": lam_glv, "rows": rows}
