"""Nodal cubic collapse (Theorem H) and first-order Tate deformation.

Two independent checks live here:

* ``theorem_h_parity``  -- the exact parity identity on the nodal cubic
  E_0: y^2 = x^3 + x^2, namely prod(1+t_j) - (-1)^d prod(1-t_j) == 0 (mod p).
* ``ks_defect``         -- the first-order Kodaira-Spencer defect of the
  deformation E_S: y^2 = x^3 + x^2 + S mod S^2 with x held fixed.
* ``tate_modq2``        -- the zero-defect Tate homomorphism on
  E_q: Y^2 + X*Y = X^3 - 5qX - q mod q^2.
"""

from __future__ import annotations

import numpy as np

P = 1051


def _inv(a, m=P):
    return pow(a % m, -1, m)


def nodal_point(u, p=P):
    """Map u in F_p^* \\ {1} to (x, y) on E_0: y^2 = x^3 + x^2."""
    d = (1 - u) % p
    inv_d = _inv(d, p)
    x = (4 * u * inv_d * inv_d) % p
    y = (4 * u * (1 + u) * pow(inv_d, 3, p)) % p
    assert (y * y - (pow(x, 3, p) + x * x)) % p == 0
    return (x, y)


def nodal_t(u, p=P):
    """t(u) = (u + 1) / (u - 1) mod p."""
    return ((u + 1) * _inv(u - 1, p)) % p


def theorem_h_parity(p=P, seed=42, dims=(3, 4, 5, 6)):
    """Randomized parity identity on the nodal cubic for d = 3, 4, 5, 6.

    Returns a list of ``(d, value, ok)`` with ``value`` the residue
    ``prod(1+t_j) - (-1)^d prod(1-t_j) mod p`` (expected 0).
    """
    rng = np.random.default_rng(seed)
    out = []
    for d in dims:
        us = [int(x) for x in rng.integers(2, p, size=d - 1)]
        prod_u = 1
        for u in us:
            prod_u = (prod_u * u) % p
        us.append(_inv(prod_u, p))
        ts = [nodal_t(u, p) for u in us]
        p_plus, p_minus = 1, 1
        for t in ts:
            p_plus = (p_plus * (1 + t)) % p
            p_minus = (p_minus * (1 - t)) % p
        sgn = 1 if (d % 2 == 0) else -1
        val = (p_plus - sgn * p_minus) % p
        out.append((d, val, val == 0))
    return out


# ---------------------------------------------------------------------------
# First-order Kodaira-Spencer defect (pairs a0 + a1 * S mod S^2, entries mod p)
# ---------------------------------------------------------------------------
def _s_add(a, b):
    return ((a[0] + b[0]) % P, (a[1] + b[1]) % P)


def _s_sub(a, b):
    return ((a[0] - b[0]) % P, (a[1] - b[1]) % P)


def _s_mul(a, b):
    return ((a[0] * b[0]) % P, (a[0] * b[1] + a[1] * b[0]) % P)


def _s_inv(a):
    i0 = _inv(a[0], P)
    return (i0, (-a[1] * i0 * i0) % P)


def _lift_nodal_to_ES(u):
    """Lift (x0, y0) on E_0 to E_S mod S^2 keeping x = x0 fixed."""
    x0, y0 = nodal_point(u)
    y1 = _inv(2 * y0, P)
    return ((x0, 0), (y0, y1))


def _es_add(P1, P2):
    """Exact chord addition on E_S: y^2 = x^3 + x^2 + S mod S^2."""
    x1, y1 = P1
    x2, y2 = P2
    lam = _s_mul(_s_sub(y2, y1), _s_inv(_s_sub(x2, x1)))
    x3 = _s_sub(_s_sub(_s_sub(_s_mul(lam, lam), (1, 0)), x1), x2)
    y3 = _s_sub(_s_mul(lam, _s_sub(x1, x3)), y1)
    return (x3, y3)


def _recover_u_mod_S2(Pt):
    """Invert x = 4u/(1-u)^2, y = 4u(1+u)/(1-u)^3 via u = (t-1)/(t+1)."""
    x, y = Pt
    t = _s_mul(y, _s_inv(x))
    return _s_mul(_s_sub(t, (1, 0)), _s_inv(_s_add(t, (1, 0))))


def ks_defect(u1=17, u2=43):
    """Return the first-order Tate deformation data (u3 = (u3_0, u3_1))."""
    P1 = _lift_nodal_to_ES(u1)
    P2 = _lift_nodal_to_ES(u2)
    P3 = _es_add(P1, P2)
    u3 = _recover_u_mod_S2(P3)
    return {
        "u1": u1,
        "u2": u2,
        "u1_u2_mod_p": (u1 * u2) % P,
        "u3": u3,
        "zeroth_order_match": u3[0] == (u1 * u2) % P,
    }


# ---------------------------------------------------------------------------
# Tate uniformization mod q^2 (pairs a0 + a1 * q)
# ---------------------------------------------------------------------------
def _q_add(a, b):
    return ((a[0] + b[0]) % P, (a[1] + b[1]) % P)


def _q_sub(a, b):
    return ((a[0] - b[0]) % P, (a[1] - b[1]) % P)


def _q_mul(a, b):
    return ((a[0] * b[0]) % P, (a[0] * b[1] + a[1] * b[0]) % P)


def _q_inv(a):
    i0 = _inv(a[0], P)
    return (i0, (-a[1] * i0 * i0) % P)


def tate_point_mod_q2(u):
    """Exact Tate uniformization (X(u), Y(u)) mod q^2.

    X(u) = X0(u) + q / X0(u),  Y(u) = Y0(u) + q(1 - u^{-1}),
    with X0(u) = u/(1-u)^2 and Y0(u) = u^2/(1-u)^3.
    """
    d = (1 - u) % P
    inv_d = _inv(d, P)
    X0 = (u * inv_d * inv_d) % P
    Y0 = (u * u * pow(inv_d, 3, P)) % P
    X1 = _inv(X0)
    Y1 = (1 - _inv(u, P)) % P
    X = (X0, X1)
    Y = (Y0, Y1)
    lhs = _q_add(_q_mul(Y, Y), _q_mul(X, Y))
    rhs = _q_sub(
        _q_sub(_q_mul(_q_mul(X, X), X), _q_mul((0, 5), X)), (0, 1)
    )
    assert lhs == rhs, f"Curve eq failed: {lhs} != {rhs}"
    return (X, Y)


def tate_add_mod_q2(P1, P2):
    """Chord addition on Y^2 + X*Y = X^3 + a4*X + a6 mod q^2."""
    X1, Y1 = P1
    X2, Y2 = P2
    lam = _q_mul(_q_sub(Y2, Y1), _q_inv(_q_sub(X2, X1)))
    X3 = _q_sub(_q_sub(_q_add(_q_mul(lam, lam), lam), X1), X2)
    Y3 = _q_sub(_q_sub(_q_mul(lam, _q_sub(X1, X3)), Y1), X3)
    return (X3, Y3)


def tate_modq2(u1=17, u2=43):
    """Return the zero-defect Tate homomorphism data."""
    u3 = (u1 * u2) % P
    P1 = tate_point_mod_q2(u1)
    P2 = tate_point_mod_q2(u2)
    P_sum = tate_add_mod_q2(P1, P2)
    P_u3 = tate_point_mod_q2(u3)
    return {
        "u1": u1,
        "u2": u2,
        "u3": u3,
        "X_match": P_sum[0] == P_u3[0],
        "Y_match": P_sum[1] == P_u3[1],
        "X": P_sum[0],
        "Y": P_sum[1],
    }
