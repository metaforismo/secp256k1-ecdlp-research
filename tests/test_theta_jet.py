"""Theorem I: j = 0 theta_1 jet, c2 closed form, and 4D spherical truncation."""

import math

from ecdlp_lab import theta


def test_truncation_error_table():
    recorded = {4: 78.5, 6: 164.8, 7: 219.8, 8: 282.6, 9: 353.2}
    for n_max, err in theta.truncation_table():
        assert round(err, 1) == recorded[n_max]


def test_c2_closed_form():
    c2_exact = 1.0 / (math.pi * math.sqrt(3))
    c2_num = theta.c2_numeric()
    assert f"{c2_exact:.16f}" == "0.1837762984739307"
    assert f"{c2_num:.16f}" == "0.1837762984739306"
    assert abs(c2_exact - c2_num) < 1e-16


def test_corrected_theorem_i():
    val_zero, val_bad = theta.theorem_i_corrected()
    assert abs(val_zero) < 1e-13
    assert f"{abs(val_bad):.3e}" == "1.089e-01"


def test_odd_lattice_sphere_counts():
    assert theta.count_odd_4d_sphere(64) == 1312
    assert theta.count_odd_4d_sphere(261) == 21696
    assert round(math.log2(1312), 2) == 10.36
    assert round(math.log2(21696), 2) == 14.41
    assert 18 ** 4 == 104976


def test_spherical_truncated_evaluation():
    v_zero, v_bad = theta.spherical_evaluation(R2=64)
    assert abs(v_zero) < 1e-13
    assert f"{abs(v_bad):.3e}" == "1.089e-01"
