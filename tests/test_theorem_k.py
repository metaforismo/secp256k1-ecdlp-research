"""Theorem K: exact vanishing of Theta_{E8}(q_0) at the secp256k1 nome."""

import pytest

from ecdlp_lab import theorem_k

RECORDED_PARTIALS = {
    1: -4.0020922395951564e-02,
    2: 5.4070956734815490e-04,
    3: -6.1323237972017806e-06,
    4: 4.5811855545696705e-08,
    5: -3.9814347670488573e-10,
    6: 2.3512383550652625e-12,
    7: -1.7873280882915459e-14,
    8: -4.1450524951531101e-16,
    9: -5.1240568681717469e-16,
}


def test_theorem_k_partial_sums():
    partials = theorem_k.theorem_k_partials()
    assert partials[0][2] == 1.0
    for m, term, part in partials:
        if m == 0:
            continue
        assert part == pytest.approx(RECORDED_PARTIALS[m], rel=1e-10, abs=1e-18)


def test_theorem_k_vanishes():
    partials = theorem_k.theorem_k_partials()
    assert abs(partials[-1][2]) < 1e-14
