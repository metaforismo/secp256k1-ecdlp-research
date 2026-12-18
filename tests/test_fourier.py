"""1D/2D Fourier spectrometry of the algebraic observables on E(F_1051)."""

import numpy as np
import pytest

from ecdlp_lab import fourier

# (name, max |O_hat|, max/sqrt(r), top-5/sqrt(r)) exactly as recorded.
RECORDED = [
    ("e_p(x(uP))", 83.55, 2.527, [2.53, 2.53, 2.33, 2.33, 2.32]),
    ("e_p(y(uP))", 102.91, 3.113, [3.11, 3.11, 3.11, 3.04, 3.04]),
    ("e_p(zeta_tilde(uP))", 64.06, 1.938, [1.94, 1.94, 1.93, 1.93, 1.93]),
    ("Legendre(x(uP)/p)", 65.50, 1.981, [1.98, 1.98, 1.98, 1.98, 1.98]),
    ("Random phase baseline", 99.91, 3.022, [3.02, 2.36, 2.30, 2.24, 2.19]),
]


def test_spectrometry_table():
    spec = fourier.spectrometry()
    assert round(spec["sqrt_r"], 2) == 33.06
    assert round(spec["sqrt_ln_r"], 2) == 2.65
    assert len(spec["rows"]) == len(RECORDED)
    for row, (name, mx, ratio, top5) in zip(spec["rows"], RECORDED):
        assert row["name"] == name
        assert round(row["max"], 2) == mx
        assert round(row["max_over_sqrt_r"], 3) == ratio
        assert np.allclose(np.round(row["top5_over_sqrt_r"], 2), top5, atol=1e-9)


def test_2d_secret_line():
    spec = fourier.spectrometry()
    assert spec["x_secret"] == 742
    assert round(spec["on_line"], 4) == 22224.9836
    assert spec["on_line"] == pytest.approx(spec["on_line_expected"], rel=1e-9)
    # Off the secret line the energy is numerically zero.
    assert spec["off_line"] < 1e-8
