"""1D / 2D Fourier spectrometry of algebraic observables on E(F_p).

The observables are evaluated on the cyclic subgroup spanned by P = (3, 666)
of prime order r = 1093 inside E(F_1051): y^2 = x^3 + 7.

Observables (O(identity) := 0):
  O1(R) = e_p(x(R)),  O2(R) = e_p(y(R)),  O3(R) = e_p(zeta_tilde(R)),
  O4(R) = Legendre(x(R)/p), plus a random-phase unit-modulus baseline.
"""

from __future__ import annotations

import math

import numpy as np

from .curve import P as _P, R as _R, B_CURVE, inv_mod, aff_add
from .jets import zeta_tilde

P = _P
R = _R


def _subgroup_points():
    """All multiples u*P for u = 1 .. r-1 (index 0 unused)."""
    pts = [None] * R
    cur = (3, 666)
    for u in range(1, R):
        pts[u] = cur
        if u < R - 1:
            cur, _ = aff_add(cur, (3, 666), P, B_CURVE)
    return pts


def _observables():
    pts = _subgroup_points()
    obs_x = np.zeros(R, dtype=np.complex128)
    obs_y = np.zeros(R, dtype=np.complex128)
    obs_z = np.zeros(R, dtype=np.complex128)
    obs_leg = np.zeros(R, dtype=np.complex128)
    for u in range(1, R):
        x, y = pts[u]
        z = zeta_tilde(pts[u], P)
        obs_x[u] = np.exp(2j * np.pi * x / P)
        obs_y[u] = np.exp(2j * np.pi * y / P)
        obs_z[u] = np.exp(2j * np.pi * z / P)
        obs_leg[u] = 1.0 if pow(x, (P - 1) // 2, P) == 1 else -1.0
    return obs_x, obs_y, obs_z, obs_leg


def spectrometry(seed=2026):
    """Return the 1D spectrometry table and the 2D secret-line check.

    The returned dict holds, for each observable, the maximum non-DC spectral
    magnitude, that maximum divided by sqrt(r), and the sorted top-5 ratios.
    """
    obs_x, obs_y, obs_z, obs_leg = _observables()

    rng = np.random.default_rng(seed)
    obs_rnd = np.exp(2j * np.pi * rng.uniform(0, 1, size=R))
    obs_rnd[0] = 0.0

    sqrt_r = math.sqrt(R)
    rows = []
    for name, vec in [
        ("e_p(x(uP))", obs_x),
        ("e_p(y(uP))", obs_y),
        ("e_p(zeta_tilde(uP))", obs_z),
        ("Legendre(x(uP)/p)", obs_leg),
        ("Random phase baseline", obs_rnd),
    ]:
        spec = np.abs(np.fft.fft(vec))[1:]  # exclude DC (w = 0)
        s_sorted = np.sort(spec)[::-1] / sqrt_r
        rows.append(
            {
                "name": name,
                "max": float(np.max(spec)),
                "max_over_sqrt_r": float(s_sorted[0]),
                "top5_over_sqrt_r": [float(v) for v in s_sorted[:5]],
            }
        )

    on_line, off_line = secret_line_check(obs_x)
    return {
        "p": P,
        "r": R,
        "sqrt_r": sqrt_r,
        "sqrt_ln_r": math.sqrt(math.log(R)),
        "rows": rows,
        "x_secret": 742,
        "on_line": on_line,
        "off_line": off_line,
        "on_line_expected": R * abs(np.fft.fft(obs_x)[1]),
    }


def secret_line_check(obs_x, x_secret=742):
    """2D DFT of F(a,b) = O(a + b*x_secret) at (1, x_secret) and (1, x_secret+1)."""
    a_grid = np.arange(R)[:, None]
    b_grid = np.arange(R)[None, :]
    F_mat = obs_x[(a_grid + b_grid * x_secret) % R]

    def eval_2d_dft(w1_val, w2_val):
        ph_a = np.exp(-2j * np.pi * w1_val * np.arange(R) / R)
        ph_b = np.exp(-2j * np.pi * w2_val * np.arange(R) / R)
        return ph_a @ F_mat @ ph_b

    on_line = abs(eval_2d_dft(1, x_secret))
    off_line = abs(eval_2d_dft(1, (x_secret + 1) % R))
    return float(on_line), float(off_line)
