"""ecdlp_lab: verification suite for the secp256k1 ECDLP research log.

The package re-verifies, bit for bit, the identities and numeric outputs
recorded in ``docs/source/Attacco-ECDLP-Subesponenziale.pdf`` for the toy
curve E: y^2 = x^3 + 7 over F_1051 (order r = 1093, generator P = (3, 666)).

Modules
-------
curve          affine/projective EC arithmetic over F_p and Z/p^K.
jets           Weierstrass jet, slope cocycle, Teichmuller lift (mod p^3).
fourier        1D/2D Fourier spectrometry of algebraic observables.
nodal_tate     nodal cubic collapse and first-order Tate deformation.
theta          j = 0 Jacobi theta_1 jet, spherical truncation.
e8             ternary-tetracode construction of E8 and Poisson summation.
height_crt     Phi_Z height bound and auxiliary-prime audit.
crossover      calibrated non-asymptotic L[1/2] crossover simulator.
doors          genus-2 bielliptic cover and split Hecke endomorphisms.
theorem_k      alternating E8 theta series at the secp256k1 nome.
report         importable ``main`` and ``python -m ecdlp_lab.report``.
"""

from .curve import P, R, B_CURVE, MOD, inv_mod  # noqa: F401

__all__ = ["P", "R", "B_CURVE", "MOD", "inv_mod"]
