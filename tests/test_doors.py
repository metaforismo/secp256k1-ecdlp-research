"""Door 1 (genus-2 bielliptic cover) and Door 2 (split Hecke orbits)."""

from ecdlp_lab import doors


def test_genus2_cover():
    cov = doors.genus2_cover()
    assert cov["n_points"] == 1068
    assert cov["ok_E"] == 1068
    assert cov["ok_Ep"] == 1068


def test_hecke_eigenvalues_and_orbits():
    hecke = doors.hecke_orbits()
    assert hecke["lam_glv"] == 941

    rows = {row["ell"]: row for row in hecke["rows"]}

    assert rows[7]["eigenvalue"] == 944
    assert rows[7]["orbit"] == 364
    assert rows[7]["orbit_total"] == 1092

    assert rows[13]["eigenvalue"] == 945
    assert rows[13]["orbit"] == 364

    assert rows[19]["eigenvalue"] == 794
    assert rows[19]["orbit"] == 546


def test_mult_order():
    assert doors.mult_order(944, 1093) == 364
    assert doors.mult_order(945, 1093) == 364
    assert doors.mult_order(794, 1093) == 546
