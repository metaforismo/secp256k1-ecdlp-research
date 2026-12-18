"""Theorem J: ternary-tetracode E8 shell counts and E8 Poisson summation."""

from ecdlp_lab import e8


def test_tetracode_size():
    assert len(e8.tetracode_C4()) == 9


def test_e8_shell_counts():
    assert e8.e8_shell_counts() == {0: 1, 2: 240, 4: 2160}


def test_e8_poisson_summation():
    ps = e8.poisson_summation(t_val=2.35)
    assert round(ps["lhs"], 12) == round(30.500837090103133, 12)
    assert round(ps["rhs"], 12) == round(30.500837090103133, 12)
    assert abs(ps["lhs"] - ps["rhs"]) / ps["lhs"] < 1e-15


def test_theorem_j_cost_table():
    recorded = {
        20.0: (195.87, -69.4),
        15.0: (155.87, -29.4),
        11.33: (126.51, -0.0),
        8.0: (99.87, 26.6),
        5.0: (75.87, 50.6),
        3.5: (63.87, 62.6),
    }
    for row in e8.theorem_j_cost_table():
        total, diff = recorded[row["tau"]]
        assert round(row["total"], 2) == total
        assert round(row["diff"], 1) == diff
