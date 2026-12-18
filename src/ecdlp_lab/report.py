"""Reproducible report for the secp256k1 ECDLP verification suite.

Importable ``main()`` and ``python -m ecdlp_lab.report``.  Runs every
experiment, prints a readable report mirroring the labels used in the research
log, and writes the same text to ``results/report.txt``.
"""

from __future__ import annotations

import io
import math
from pathlib import Path

import numpy as np

from . import curve as _curve
from .curve import P, R, MOD
from .e8 import e8_shell_counts, poisson_summation, theorem_j_cost_table
from .height_crt import height_audit
from . import jets
from . import fourier
from . import nodal_tate
from . import theta
from . import crossover
from . import doors
from . import theorem_k


def _results_path():
    root = Path(__file__).resolve().parents[2]
    out_dir = root / "results"
    out_dir.mkdir(parents=True, exist_ok=True)
    return out_dir / "report.txt"


def _theorem_g(out):
    z3 = jets.primitive_cube_root_mod_p3()
    z3_sq = (z3 * z3) % MOD
    Z_hat = jets.teichmuller_lift(3, 666)
    phi_Z = ((z3 * Z_hat[0]) % MOD, Z_hat[1])
    phi2_Z = ((z3_sq * Z_hat[0]) % MOD, Z_hat[1])
    neg_Z = (Z_hat[0], (-Z_hat[1]) % MOD)

    J_Z = jets.jet_d4(Z_hat, MOD)
    J_phiZ = jets.jet_d4(phi_Z, MOD)
    J_phi2Z = jets.jet_d4(phi2_Z, MOD)
    J_negZ = jets.jet_d4(neg_Z, MOD)

    t1a = J_phiZ == jets.jet_scale_eps(J_Z, z3_sq, MOD)
    t1b = J_negZ == jets.jet_scale_eps(J_Z, MOD - 1, MOD)

    norm_mu3 = jets.jet_mul_d4(jets.jet_mul_d4(J_Z, J_phiZ, MOD), J_phi2Z, MOD)
    expected = (1, 0, 0, (-Z_hat[1]) % MOD)
    t2 = norm_mu3 == expected

    out.append(f"--- TEST 1: Theorem G (mu_6-Equivariance of Weierstrass Jet mod {P}^3) ---")
    out.append(f"J(phi(Z); eps) == J(Z; zeta_3^2 * eps) : {t1a}")
    out.append(f"J(-Z; eps)     == J(Z; -eps)           : {t1b}")
    out.append("")
    out.append(f"--- TEST 2: mu_3-Trace Cancellation mod {P}^3 ---")
    out.append(f"J(Z)*J(phi Z)*J(phi^2 Z) == (1, 0, 0, -y(Z)) : {t2}")
    out.append("")
    return {"test1a": t1a, "test1b": t1b, "test2": t2}


def _lll(out):
    out.append("--- TEST 3: 4D LLL Projective Jet-Scaling Audit ---")
    rows = jets.lll_jet_scaling_audit()
    for row in rows:
        out.append(
            f"{row['label']:<22} | log2(p)={row['bits_p']:5.2f} | "
            f"log2(||J_short||_inf)={row['bits_best']:5.2f} | ratio={row['ratio']:.3f} "
            f"(theory: 0.750)"
        )
    out.append("")
    return rows


def _fourier(out):
    spec = fourier.spectrometry()
    out.append(
        f"--- 1D Fourier Spectrometry on E(F_{P}) (order r = {R}, "
        f"sqrt(r) = {spec['sqrt_r']:.2f}, sqrt(ln r) = {spec['sqrt_ln_r']:.2f}) ---"
    )
    out.append(
        f"{'Observable':<22} | {'max |O_hat(w)|':<15} | {'max / sqrt(r)':<14} | Top-5 / sqrt(r)"
    )
    out.append("-" * 82)
    for row in spec["rows"]:
        top5 = np.round(row["top5_over_sqrt_r"], 2)
        out.append(
            f"{row['name']:<22} | {row['max']:<15.2f} | "
            f"{row['max_over_sqrt_r']:<14.3f} | {top5}"
        )
    out.append("")
    x_secret = spec["x_secret"]
    out.append(f"--- 2D Fourier Secret-Line Check (x_secret = {x_secret}) ---")
    out.append(
        f"|F_hat(1, x_secret)|     = {spec['on_line']:.4f} "
        f"(expected r * |O_hat(1)| = {spec['on_line_expected']:.4f})"
    )
    out.append(f"|F_hat(1, x_secret + 1)| = {spec['off_line']:.3e} (expected 0)")
    out.append("")
    return spec


def _theorem_h(out):
    out.append("--- TEST 1: Fixed Theorem H (Nodal Cubic Group Law, all d) ---")
    rows = nodal_tate.theorem_h_parity()
    for d, val, ok in rows:
        out.append(
            f" d = {d}: prod(1+t_j) - (-1)^d prod(1-t_j) mod {P} = {val} (expected 0)"
        )
    out.append("")
    ks = nodal_tate.ks_defect()
    out.append(f"--- TEST 2: First-Order Tate Deformation E_S: y^2 = x^3 + x^2 + S (mod S^2) ---")
    out.append(f"u1 = {ks['u1']}, u2 = {ks['u2']}, u1*u2 mod p = {ks['u1_u2_mod_p']}")
    out.append(
        f"u(P1 + P2) mod S^2 = {ks['u3'][0]} + {ks['u3'][1]} * S "
        f"(zeroth order match: {ks['zeroth_order_match']})"
    )
    out.append(f"First-order Kodaira-Spencer defect u_1 = {ks['u3'][1]}")
    out.append("")
    tate = nodal_tate.tate_modq2()
    out.append("--- TEST 2: Exact Zero-Defect Tate Homomorphism mod q^2 ---")
    out.append(f"u1 = {tate['u1']}, u2 = {tate['u2']}, u1*u2 = {tate['u3']}")
    out.append(f"X(P1 + P2) == X(u1*u2) mod q^2 : {tate['X_match']} ({tate['X']})")
    out.append(f"Y(P1 + P2) == Y(u1*u2) mod q^2 : {tate['Y_match']} ({tate['Y']})")
    out.append("")
    return rows, ks, tate


def _height(out):
    out.append("=== TEST 1: Exact Height & CRT Covolume Verification for Theorem F (d=4, deg=3) ===")
    rows = height_audit()
    for row in rows:
        emp = "(exact bound)" if row["emp_bits"] is None else f"{row['emp_bits']:6.2f} bits"
        out.append(
            f"{row['label']:<20} | 3b-1 = {row['bound_bits']:6.2f} | emp max = {emp:<13} | "
            f"aux primes s = {row['s_cnt']:3d} (max l= {row['max_ell']:3d}) | "
            f"tau_alg = {row['tau_alg']:5.2f} b/dim"
        )
    out.append("")
    return rows


def _theta(out):
    out.append("=== TEST 2: j = 0 (secp256k1) Jacobi theta_1 Truncation Precision ===")
    for n_max, err in theta.truncation_table():
        out.append(
            f" n_max = {n_max} (trig deg = {2 * n_max + 1:2d}): truncation error < 2^-{err:.1f}"
        )
    out.append("")

    c2_num = theta.c2_numeric()
    out.append("--- TEST 1: Exact Closed Form c_2 = 1/(pi*sqrt(3)) ---")
    out.append(f"c2_exact = {theta.C2_EXACT:.16f}")
    out.append(f"c2_num   = {c2_num:.16f}")
    out.append(f"Abs diff = {abs(theta.C2_EXACT - c2_num):.3e}")
    out.append("")

    val_zero, val_bad = theta.theorem_i_corrected()
    out.append("--- Exact [eps^3] Vanishing of Theta-1 Jet Product (d=4, n_max=8) ---")
    out.append(f"|[eps^3] + 4*c2*[eps^1]| for sum u_j = 0   : {abs(val_zero):.3e}")
    out.append(f"|[eps^3] + 4*c2*[eps^1]| for sum u_j = 0.1 : {abs(val_bad):.3e}")
    out.append("")

    cnt_64 = theta.count_odd_4d_sphere(64)
    cnt_261 = theta.count_odd_4d_sphere(261)
    out.append("--- TEST 2: Exact 4D Spherical Truncation Counts ---")
    out.append(
        f"R^2 = 64 (~63-bit prec) : {cnt_64:6d} terms (2^{math.log2(cnt_64):.2f})"
    )
    out.append(
        f"R^2 = 261 (~256-bit prec) : {cnt_261:6d} terms "
        f"(2^{math.log2(cnt_261):.2f}, vs 18^4 = 104976)"
    )
    out.append("")

    v_zero, v_bad = theta.spherical_evaluation(R2=64)
    out.append(f"--- TEST 3: Spherically Truncated Theorem I (R^2 = 64, {cnt_64} terms) ---")
    out.append(f"|Phi_theta(sum u_j = 0)|   = {abs(v_zero):.3e} (expected ~1e-15)")
    out.append(f"|Phi_theta(sum u_j = 0.1)| = {abs(v_bad):.3e}")
    out.append("")
    return {
        "c2_num": c2_num,
        "val_zero": val_zero,
        "val_bad": val_bad,
        "cnt_64": cnt_64,
        "cnt_261": cnt_261,
        "v_zero": v_zero,
        "v_bad": v_bad,
    }


def _theorem_j(out):
    counts = e8_shell_counts()
    out.append("--- TEST 1: Theorem J (E_8 via A_2^4 + Ternary Tetracode C_4) ---")
    out.append(f"Norm 0 (origin) : {counts[0]:4d} (exact E_8:     1)")
    out.append(f"Norm 2 (roots)  : {counts[2]:4d} (exact E_8: 240)")
    out.append(f"Norm 4 (shell 2): {counts[4]:4d} (exact E_8: 2160)")
    out.append("")

    ps = poisson_summation()
    out.append("--- TEST 2: Exact 8D E_8 Poisson Summation ---")
    out.append(f"LHS (t = {ps['t']}) : {ps['lhs']:.15f}")
    out.append(f"RHS (t^4 * dual): {ps['rhs']:.15f}")
    out.append(f"Relative error : {abs(ps['lhs'] - ps['rhs']) / ps['lhs']:.3e}")
    out.append("")

    out.append("--- TEST 3: Concrete secp256k1 (256-bit) Cost for A_2^4 c E_8 + Theorem I ---")
    out.append(f"{'Proxy Tax tau_alg':<20} | {'Total Cost':<26} | vs Pollard rho (2^126.5)")
    out.append("-" * 74)
    for row in theorem_j_cost_table():
        if row["diff"] > 0:
            status = f"BEATS RHO by {row['diff']:+.1f} bits!"
        else:
            status = f"above rho by {-row['diff']:.1f} bits"
        out.append(f"{row['tau']:6.2f} bits/dim      | 2^{row['total']:<23.2f} | {status}")
    out.append("")
    return counts, ps


def _crossover(out):
    D_256, tax_sanso, cost_256, xover = crossover.calibrate()
    out.append(
        f"Calibrated to Sanso L[1/2, 2]: D(256) = {D_256:.2f}, "
        f"tax_per_dim = {tax_sanso:.2f} bits/dim"
    )
    out.append(f"Model check -> 256-bit cost: 2^{cost_256:.1f} | crossover: {xover} bits")
    out.append(
        f"{'Architecture':<42} | {'c':<6} | {'tax/dim':<8} | {'256-bit Cost':<14} | Crossover vs Rho"
    )
    out.append("-" * 96)
    rows = crossover.scenario_table()
    for row in rows:
        flag = " <-- BEATS RHO!" if row["beats_rho"] else ""
        out.append(
            f"{row['name']:<42} | {row['c']:<6.3f} | {row['tax']:<8.2f} | "
            f"2^{row['cost_256']:<11.1f} | {row['crossover']} bits{flag}"
        )
    out.append("")
    return {"D_256": D_256, "tax_sanso": tax_sanso, "cost_256": cost_256, "xover": xover, "rows": rows}


def _doors(out):
    cov = doors.genus2_cover()
    out.append(f"--- TEST 1 (Door 1): Genus-2 Cover C: Y^2 = X^6 + 7 over F_{P} ---")
    out.append(f"Affine points on C(F_{P}) with X != 0 : {cov['n_points']}")
    out.append(f"phi_1(C) lands on E : {cov['E_label']} : {cov['ok_E']}/{cov['n_points']}")
    out.append(f"phi_2(C) lands on E': {cov['Ep_label']} : {cov['ok_Ep']}/{cov['n_points']}")
    out.append("")

    hecke = doors.hecke_orbits()
    out.append(
        f"--- TEST 2 (Door 2): Split Hecke Endomorphisms on E(F_{P}) "
        f"(r = {R}, GLV lam = {hecke['lam_glv']}) ---"
    )
    for row in hecke["rows"]:
        pct = 100.0 * row["orbit"] / row["orbit_total"]
        out.append(
            f" ell = {row['ell']:2d} (alpha = {row['a']} + {row['b']}*phi): "
            f"eigenvalue = {row['eigenvalue']:4d} mod {R} | orbit size = "
            f"{row['orbit']} / {row['orbit_total']} ({pct:.1f}%)"
        )
    out.append("")
    return cov, hecke


def _theorem_k(out):
    out.append("--- Theorem K: Exact Vanishing of Theta_{E_8}(q_0) at secp256k1 Nome ---")
    partial = 1.0
    out.append(f"m = 0: partial sum = {partial:+.16e}")
    for m, term, part in theorem_k.theorem_k_partials():
        if m == 0:
            continue
        out.append(f"m = {m}: term = {term:+.4e} | partial sum = {part:+.16e}")
    out.append("")
    return theorem_k.theorem_k_partials()


def _not_reproducible(out):
    out.append("--- Items not reproducible from this export (earlier-session context) ---")
    out.append(
        "Session-opening Theorem F line (d=4, Y=6, secret x=742: 1296 tuples, "
        "zeros [742] mod p and p^2): not reproducible from this export."
    )
    out.append(
        "Theorem D-E '0/1092 & 0/50 errors': not reproducible from this export."
    )
    out.append("")


def main():
    out = [
        "secp256k1-ecdlp-research :: reproducible verification report",
        "=" * 72,
        "",
    ]
    _theorem_g(out)
    _lll(out)
    _fourier(out)
    _theorem_h(out)
    _height(out)
    _theta(out)
    _theorem_j(out)
    _crossover(out)
    _doors(out)
    _theorem_k(out)
    _not_reproducible(out)

    text = "\n".join(out)
    print(text)
    path = _results_path()
    path.write_text(text + "\n", encoding="utf-8")
    print(f"\n[saved to {path}]")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
