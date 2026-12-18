"""Phi_Z height bound and exact auxiliary-prime (CRT) audit for Theorem F."""

from ecdlp_lab import height_crt


def test_height_audit_rows():
    rows = height_crt.height_audit()
    assert len(rows) == 3

    p1051, p31, p256 = rows

    assert round(p1051["bound_bits"], 2) == 29.11
    assert round(p1051["emp_bits"], 2) == 28.54
    assert p1051["s_cnt"] == 10
    assert p1051["max_ell"] == 29
    assert round(p1051["tau_alg"], 2) == 4.07

    assert round(p31["bound_bits"], 2) == 92.00
    assert round(p31["emp_bits"], 2) == 91.48
    assert p31["s_cnt"] == 21
    assert p31["max_ell"] == 73
    assert round(p31["tau_alg"], 2) == 11.88

    assert round(p256["bound_bits"], 2) == 767.00
    assert p256["emp_bits"] is None
    assert p256["s_cnt"] == 105
    assert p256["max_ell"] == 571
    assert round(p256["tau_alg"], 2) == 96.93


def test_aux_prime_count_is_exact():
    # smallest primes whose product exceeds 2^30 include 2,3,5,...,29 (10 primes)
    count, max_ell, log2_M = height_crt.aux_prime_count(30.0)
    assert count == 10
    assert max_ell == 29
    assert log2_M > 30.0
