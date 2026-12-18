"""4D LLL projective jet-scaling audit (Minkowski floor p^{3/4})."""

from ecdlp_lab import jets


def test_lll_jet_scaling_rows():
    rows = jets.lll_jet_scaling_audit()
    assert len(rows) == 2

    p1051, p31 = rows

    assert round(p1051["bits_p"], 2) == 10.04
    assert round(p1051["bits_best"], 2) == 6.13
    assert round(p1051["ratio"], 3) == 0.611

    assert round(p31["bits_p"], 2) == 31.00
    assert round(p31["bits_best"], 2) == 21.33
    assert round(p31["ratio"], 3) == 0.688
