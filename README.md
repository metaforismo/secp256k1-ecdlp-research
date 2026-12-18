# secp256k1 ECDLP Research — Bit-Verified Identities (Theorems A–K)

[![CI](https://github.com/metaforismo/secp256k1-ecdlp-research/actions/workflows/ci.yml/badge.svg)](https://github.com/metaforismo/secp256k1-ecdlp-research/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/code-MIT-blue.svg)](LICENSE)
[![Paper: CC BY 4.0](https://img.shields.io/badge/paper-CC%20BY%204.0-lightgrey.svg)](paper/LICENSE)
[![Python](https://img.shields.io/badge/python-3.10%2B-blue.svg)](pyproject.toml)

Research note plus a reproducible verification suite consolidating a December 2026
research log (a human–AI dialogue) on the elliptic-curve discrete logarithm problem
over **secp256k1** (`y² = x³ + 7`, `j = 0`) and over the toy curve
`y² = x³ + 7` over `F_1051` (`r = 1093`, `P = (3, 666)`).

**Honest headline:** nothing here is a feasible break of any deployed curve.
The consolidated algorithm costs are galactic; the analytic content reduces the
sub-Pollard-ρ question on secp256k1 to a single quantitative inequality,
`τ_alg < 11.33 bits/dim`, against a verified analytic floor of `2^35.87`
operations. Third-party results (Zhang, Chai–Fan, Sanso/EF, Kiltz) are quoted as
reported in the log and are **not** verified here.

## Repository layout

```
paper/                      LaTeX research note (main.tex, refs.bib, main.pdf)
src/ecdlp_lab/              Python verification package (recorded experiments)
tests/                      pytest suite asserting the recorded outputs
formal/                     Lean 4 (Mathlib-free) formalization: Theorem H core + E8 shell counts
docs/source/                archived provenance: the original research log (PDF)
docs/verification-matrix.md claim-by-claim mapping from the log to tests
scripts/                    helpers (reproduce.sh)
results/                    generated report (results/report.txt)
```

## Headline results

The note consolidates a suite labelled **Theorems A–K** in the source log:

| Group | Content | Evidence |
|---|---|---|
| A–C | Exact Teichmüller `r`-torsion lift `Ẽ(Z/p^K Z)[r]`, canonical vectorial splitting `ζ̃`, Weierstrass Gap reduction `WG_d` | exact, mod `1051³` |
| D–E | `(p−3)/2`-degree hypergeometric formula for `ζ̃` unifying Smart's attack; `S_n = (1/n) D(ψ_n)/ψ_n` | quoted (earlier session, `0/1092` & `0/50` errors) |
| F | Leibniz–Weierstrass Jet Identity: `[ε^{d−1}] ∏_j J_j(v_j; ε) ≡ 0 (mod p^K)` — degree `d−1` vs `O(d²)` elliptic nets | exact, mod `1051³` |
| G | `μ₆`-equivariance `J([−φ]^m Z; ε) ≡ J(Z; ζ₆^m ε)` and `μ₃`-trace cancellation `J(Z)J(φZ)J(φ²Z) ≡ (1,0,0,−y(Z))` | exact, mod `1051³` |
| H | Nodal cubic jet collapse `∏(1+t_j) − (−1)^d ∏(1−t_j) = 0`; zero-defect first-order Tate homomorphism mod `q²` | exact, mod `(1051, q²)` |
| I | `θ₁`-jet identity at `j = 0`: `[ε³] + (4/(π√3)) [ε¹] = 0`; 4D spherical truncation `2^14.41` terms at 256-bit precision | machine precision (`6.5e-16`) |
| J | Exact `A₂⁴ ⊂ E₈` ternary-tetracode lift of secp256k1 Eisenstein digits (shells `1, 240, 2160`) | exact + `0.0` relative error |
| K | Exact vanishing `Θ_{E₈}(q₀) = 0` at the secp256k1 nome (natively zero-DC kernel) | machine precision (`5.1e-16`) |

The **falsification ledger** closes eight avenues with exact obstructions: generic
/ wrap filters (Ω(√(N/6))), Macaulay/XL, semiabelian extensions, `p`-adic
remainder degree, projective jet-scaling (`p^{(d−1)/d}` Minkowski floor), Fourier
compressed sensing (spectrally flat, ≤ 3.11√r), genus-2 bielliptic covering
sieve (O(p) > ρ), and split Hecke `mod r²` orbits (no small subfield).

The calibrated `L[1/2]` cost model reproduces Sanso's published data point
(`2^391` at 256 bits; predicted crossover 2030 bits vs. reported 2104) with a
bridge tax of `25.97 bits/dim`, decomposes it into
`τ_tail + τ_carry + τ_alg ≈ 26`, and exposes the exact wall for a
raw-coordinate CRT evaluation of the jet (`96.93 bits/dim`; `72` with LLL).

## Quickstart

Verify everything (Python 3.10+ and [uv](https://docs.astral.sh/uv/)):

```bash
make reproduce          # venv + pytest + full readable report
# or, manually:
uv venv --python 3.14 .venv
uv pip install -p .venv -e ".[test]"
.venv/bin/python -m pytest -q
.venv/bin/python -m ecdlp_lab.report    # prints / saves results/report.txt
```

Build the paper (`tectonic`) and the Lean package (`elan`/`lake`):

```bash
make paper              # -> paper/main.pdf
make lean               # -> formal/
```

## Verification status and provenance

Three evidence levels are kept strictly separate (see
[docs/verification-matrix.md](docs/verification-matrix.md)):

1. **Re-verified exact identities** — Theorems F, G, H, I, J, K and the
   structural Teichmüller-lift portion of A–C are reproduced by this
   repository's tests from the exported log.
2. **Quoted earlier-session results** — the Theorems D–E verification logs and
   the session-opening Theorem F line (`d = 4`, `Y = 6`, secret `x = 742`) are
   quoted from the log; the earlier context was not part of the export and is
   not re-run here.
3. **Third-party results** — the Zhang / Chai–Fan / Sanso–EF / Kiltz figures are
   as reported in the log (Dec 2026), unverified here.

The original research log is archived for provenance at
`docs/source/Attacco-ECDLP-Subesponenziale.pdf` (plain-text extraction in the
adjacent `.txt`).

In addition, [`formal/`](formal/README.md) is a **Mathlib-free** Lean 4 package
that proves, with no `sorry` and no `axiom`, the cross-multiplied algebraic core
of Theorem H (`EcdlpLab.prod_add_shift`) and Theorem J's E8 shell counts
`240` / `2160` by exhaustive enumeration (`EcdlpLab.e8_count_norm8`,
`EcdlpLab.e8_count_norm16`, closed by `native_decide`); `cd formal && lake
build` succeeds in a few seconds with zero external dependencies.

## Citation

If you use this material, please cite the paper / repository — see
[CITATION.cff](CITATION.cff):

```bibtex
@software{giannicola2026secp256k1ecdlp,
  author  = {Giannicola, Francesco},
  title   = {Bit-Verified Identities on secp256k1: Theorems A-K, an
             Eight-Avenue Falsification Ledger, and the 11.33 bits/dim
             Proxy-Tax Threshold},
  year    = {2026},
  version = {1.0.0},
  url     = {https://github.com/metaforismo/secp256k1-ecdlp-research}
}
```

## License

- Code (`src/`, `tests/`, `scripts/`, `formal/`, configuration): **MIT** — see [LICENSE](LICENSE).
- Paper text (`paper/`): **CC BY 4.0** — see [paper/LICENSE](paper/LICENSE).

## Disclaimer

This is cryptanalysis methodology research. The algorithms discussed have
galactic costs at cryptographic sizes, no break of secp256k1 (or any deployed
curve) is claimed, and third-party claims are reproduced only as reported in the
source log. See the paper's integrity and limitations section for details.
