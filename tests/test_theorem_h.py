"""Theorem H: nodal parity identity, first-order KS defect, Tate mod q^2."""

from ecdlp_lab import nodal_tate


def test_theorem_h_parity_all_dims():
    rows = nodal_tate.theorem_h_parity()
    assert [d for d, _, _ in rows] == [3, 4, 5, 6]
    for d, val, ok in rows:
        assert val == 0
        assert ok is True


def test_ks_defect_fixed_x_lift():
    ks = nodal_tate.ks_defect()
    assert ks["u1"] == 17
    assert ks["u2"] == 43
    assert ks["u1_u2_mod_p"] == 731
    assert ks["zeroth_order_match"] is True
    assert ks["u3"] == (731, 519)


def test_tate_zero_defect_mod_q2():
    tate = nodal_tate.tate_modq2()
    assert tate["u3"] == 731
    assert tate["X_match"] is True
    assert tate["Y_match"] is True
    assert tate["X"] == (17, 371)
    assert tate["Y"] == (281, 359)
