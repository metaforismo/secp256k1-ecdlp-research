"""Calibrated non-asymptotic L[1/2] crossover simulator.

Model (from the research log):
    log2(Cost(b)) = c * sqrt(b ln2 * ln(b ln2)) / ln2
                    + tax_per_dim * D(b),
where the active lattice dimension is
    D(b) = m * sqrt(b ln2 / ln(b ln2)).

The per-dimension bridge tax is calibrated against Sanso's published 256-bit
point ``2^(304 + 87) = 2^391`` (m = 2, c = 2), giving ``tax_sanso``.
"""

from __future__ import annotations

import math

__all__ = [
    "leading_bits",
    "active_dim",
    "total_log2_cost",
    "find_crossover",
    "calibrate",
    "scenario_table",
]


def leading_bits(b, c):
    lnq = b * math.log(2)
    return c * math.sqrt(lnq * math.log(lnq)) / math.log(2)


def active_dim(b, m):
    lnq = b * math.log(2)
    return m * math.sqrt(lnq / math.log(lnq))


def total_log2_cost(b, c, m, tax_per_dim):
    return leading_bits(b, c) + tax_per_dim * active_dim(b, m)


def find_crossover(c, m, tax_per_dim, rho_slope=0.5):
    """Smallest bit-length b where total_log2_cost(b) < rho_slope * b."""
    for b in range(64, 20000):
        if total_log2_cost(b, c, m, tax_per_dim) < rho_slope * b:
            return b
    return None


def calibrate():
    """Return the calibration against Sanso's 256-bit data point."""
    D_256 = active_dim(256, m=2)
    tax_sanso = 304.0 / D_256
    cost_256 = total_log2_cost(256, 2.0, 2, tax_sanso)
    xover = find_crossover(2.0, 2, tax_sanso)
    return D_256, tax_sanso, cost_256, xover


def scenario_table():
    """Return the full scenario table as a list of dicts."""
    _, tax_sanso, _, _ = calibrate()
    scenarios = [
        ("Sanso Baseline (general curve)", 2.0, 2, tax_sanso),
        ("+ GLV on secp256k1 (same tax)", math.sqrt(2), 2, tax_sanso),
        ("+ GLV + 2x tax cut (Jet / E_8)", math.sqrt(2), 2, tax_sanso / 2),
        ("+ GLV + 3x tax cut (Jet / E_8)", math.sqrt(2), 2, tax_sanso / 3),
        ("+ GLV + 4x tax cut (Jet / E_8)", math.sqrt(2), 2, tax_sanso / 4),
        ("+ GLV + Isotropic E_8 (c=1) + 4x cut", 1.0, 2, tax_sanso / 4),
        ("+ GLV + Isotropic E_8 (c=1) + 6x cut", 1.0, 2, tax_sanso / 6),
    ]
    rows = []
    for name, c, m, tax in scenarios:
        c256 = total_log2_cost(256, c, m, tax)
        xover = find_crossover(c, m, tax)
        rows.append(
            {
                "name": name,
                "c": c,
                "m": m,
                "tax": tax,
                "cost_256": c256,
                "crossover": xover,
                "beats_rho": c256 < 126.5,
            }
        )
    return rows
