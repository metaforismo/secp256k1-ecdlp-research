"""Theorem G: mu_6-equivariance and mu_3-trace cancellation (mod 1051^3)."""

from ecdlp_lab import jets
from ecdlp_lab.curve import MOD


def _setup():
    z3 = jets.primitive_cube_root_mod_p3()
    z3_sq = (z3 * z3) % MOD
    Z_hat = jets.teichmuller_lift(3, 666)
    phi_Z = ((z3 * Z_hat[0]) % MOD, Z_hat[1])
    phi2_Z = ((z3_sq * Z_hat[0]) % MOD, Z_hat[1])
    neg_Z = (Z_hat[0], (-Z_hat[1]) % MOD)
    return z3_sq, Z_hat, phi_Z, phi2_Z, neg_Z


def test_mu6_equivariance_phi():
    z3_sq, Z_hat, phi_Z, _, _ = _setup()
    J_Z = jets.jet_d4(Z_hat, MOD)
    J_phiZ = jets.jet_d4(phi_Z, MOD)
    assert J_phiZ == jets.jet_scale_eps(J_Z, z3_sq, MOD)


def test_mu6_equivariance_negation():
    _, Z_hat, _, _, neg_Z = _setup()
    J_Z = jets.jet_d4(Z_hat, MOD)
    J_negZ = jets.jet_d4(neg_Z, MOD)
    assert J_negZ == jets.jet_scale_eps(J_Z, MOD - 1, MOD)


def test_mu3_trace_cancellation():
    _, Z_hat, phi_Z, phi2_Z, _ = _setup()
    J_Z = jets.jet_d4(Z_hat, MOD)
    J_phiZ = jets.jet_d4(phi_Z, MOD)
    J_phi2Z = jets.jet_d4(phi2_Z, MOD)
    norm_mu3 = jets.jet_mul_d4(jets.jet_mul_d4(J_Z, J_phiZ, MOD), J_phi2Z, MOD)
    assert norm_mu3 == (1, 0, 0, (-Z_hat[1]) % MOD)
