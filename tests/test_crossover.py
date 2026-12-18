"""Calibrated non-asymptotic L[1/2] crossover simulator."""

import math

from ecdlp_lab import crossover


def test_calibration():
    D_256, tax_sanso, cost_256, xover = crossover.calibrate()
    assert round(D_256, 2) == 11.71
    assert round(tax_sanso, 2) == 25.97
    assert round(cost_256, 1) == 391.5
    assert xover == 2030


def test_scenario_table():
    rows = crossover.scenario_table()
    assert len(rows) == 7

    expected = [
        (2.0, 25.97, 391.5, 2030, False),
        (math.sqrt(2), 25.97, 365.8, 1725, False),
        (math.sqrt(2), 12.98, 213.8, 670, False),
        (math.sqrt(2), 8.66, 163.2, 409, False),
        (math.sqrt(2), 6.49, 137.8, 297, False),
        (1.0, 6.49, 119.7, 226, True),
        (1.0, 4.33, 94.4, 142, True),
    ]
    for row, (c, tax, cost, xover, beats) in zip(rows, expected):
        assert round(row["c"], 3) == round(c, 3)
        assert round(row["tax"], 2) == tax
        assert round(row["cost_256"], 1) == cost
        assert row["crossover"] == xover
        assert row["beats_rho"] is beats


def test_find_crossover_endpoints():
    _, tax_sanso, _, _ = crossover.calibrate()
    assert crossover.find_crossover(2.0, 2, tax_sanso) == 2030
    assert crossover.find_crossover(1.0, 2, tax_sanso / 6) == 142
