# Changelog

All notable changes to this repository are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [1.0.0] - 2026-12-18

### Added

- Initial consolidation of the December 2026 research log into a public repository.
- `paper/`: LaTeX research note ("Bit-Verified Identities on secp256k1: Theorems A-K,
  an Eight-Avenue Falsification Ledger, and the 11.33 bits/dim Proxy-Tax Threshold").
- `src/ecdlp_lab/` + `tests/`: reproducible verification suite for the recorded
  numerical results (Theorems F, G, H, I, J, K; Fourier spectrometry; height/CRT
  audit; crossover simulator; Doors 1-2; structural Teichmuller-lift checks).
- `formal/`: Mathlib-free Lean 4 package (no `sorry`, no `axiom`) proving the
  cross-multiplied algebraic core of Theorem H and the E8 shell counts
  (`240`, `2160`) by exhaustive enumeration.
- `docs/source/`: archived provenance (the original research log PDF).
- `docs/verification-matrix.md`: claim-by-claim mapping from the log to tests.
- CI: Python tests, paper build (tectonic), Lean build.
