# Verification matrix

Claim-by-claim mapping from the archived research log
(`docs/source/Attacco-ECDLP-Subesponenziale.pdf`) to this repository.

Evidence levels used throughout:

- **re-verified** — the recorded output is asserted by a test in `tests/` and
  reproduced by `.venv/bin/python -m ecdlp_lab.report`.
- **quoted** — stated in the log, but it belongs to the earlier part of the
  session that was not included in the export (no script to re-run), or it is a
  third-party figure reproduced only as reported.
- **formal** — additionally formalized in `formal/` (Lean 4).

> Status column legend: `OK` = test added and passing (see Implementation);
> `—` = n/a (quoted); `TBD` = pending final review.
>
> Note on floating-point rows: a few machine-precision values differ in the
> last digits from the log's original Colab run (e.g. `1.241e-16` vs `3.666e-16`,
> `3.512e-10` vs `3.523e-10`, `6.343e-16` vs `6.483e-16`) because of
> BLAS/association-order differences; the tests assert the documented tolerance
> (all `< 1e-8` or `< 1e-13` as appropriate, see test files). All integer and
> exact-ring identities match the log exactly.

## 1. Exact identities re-verified by the test suite

| # | Claim (log location) | Recorded output | Implementation | Status |
|---|---|---|---|---|
| 1 | Theorem G: `J(φZ; ε) == J(Z; ζ₃² ε)` and `J(−Z; ε) == J(Z; −ε)` mod `(ε⁴, 1051³)` | `True` / `True` | `tests/test_theorem_g.py` | OK |
| 2 | Theorem G corollary: `J(Z)J(φZ)J(φ²Z) == (1, 0, 0, −y(Z))` mod `1051³` | `True` | `tests/test_theorem_g.py` | OK |
| 3 | Projective jet-scaling falsified: 4D LLL audit, Minkowski floor `p^{3/4}` | ratios `0.611` (10-bit), `0.688` (31-bit); theory `0.750` | `tests/test_lll_jet_scaling.py` | OK |
| 4 | Theorem H parity identity: `∏(1+t_j) − (−1)^d ∏(1−t_j) ≡ 0 (mod 1051)`, `d = 3..6` | `0` for all `d` | `tests/test_theorem_h.py` | OK |
| 5 | Theorem H: first-order Kodaira–Spencer defect with fixed-`x` lift (`u₁=17, u₂=43`) | `u(P₁+P₂) = 731 + 519·S`; zeroth order match `True` | `tests/test_theorem_h.py` | OK |
| 6 | Theorem H: zero-defect first-order Tate homomorphism mod `q²` | `X` match `True` `((17, 371))`; `Y` match `True` `((281, 359))` | `tests/test_theorem_h.py` | OK |
| 7 | Theorem H tier of the scorecard: nodal collapse + Tate check "exact mod (1051, q²)" | see 4–6 | `tests/test_theorem_h.py` | OK |
| 8 | Theorem I: `θ₁`-jet identity `[ε³] + 4c₂[ε¹] = 0` at `j = 0` (`n_max = 8`) | `3.666e-16` (sum `0`, re-run `1.241e-16`); `1.089e-01` (sum `0.1`) | `tests/test_theta_jet.py` | OK |
| 9 | Theorem I: closed form `c₂ = 1/(π√3)` | `c2_exact = 0.1837762984739307`; diff `5.551e-17` | `tests/test_theta_jet.py` | OK |
| 10 | Theorem I: `θ₁` truncation-error table (trig. degree 9…19) | `2^-78.5`, `2^-164.8`, `2^-219.8`, `2^-282.6`, `2^-353.2` | `tests/test_theta_jet.py` | OK |
| 11 | Theorem I: exact 4D odd-lattice sphere counts at `R² = 64` and `R² = 261` | `1312` (`2^10.36`); `21696` (`2^14.41`; box `18⁴ = 104976`) | `tests/test_theta_jet.py` | OK |
| 12 | Theorem I: spherically truncated evaluation (`R² = 64`, 1312 terms) | `6.483e-16` (sum `0`, re-run `6.343e-16`); `1.089e-01` (sum `0.1`) | `tests/test_theta_jet.py` | OK |
| 13 | Theorem J: ternary-tetracode `A₂⁴ ⊂ E₈` shell counts | `{0: 1, 2: 240, 4: 2160}` exact match | `tests/test_theorem_j.py` | OK |
| 14 | Theorem J: 8D E₈ Poisson summation at `t = 2.35` | LHS = RHS = `30.500837090103133`; rel. error `0.000e+00` | `tests/test_theorem_j.py` | OK |
| 15 | Theorem J: concrete cost table (`base_floor = 21.46 + 14.41`) | τ = 20 → `2^195.87`; 15 → `2^155.87`; 11.33 → `2^126.51`; 8 → `2^99.87`; 5 → `2^75.87`; 3.5 → `2^63.87` | `tests/test_theorem_j.py` | OK |
| 16 | Theorem K: alternating `Θ_{E₈}(q₀)` partial sums | m=9: `−5.1240568681717469e-16` (term `−9.7900e-17`) | `tests/test_theorem_k.py` | OK |
| 17 | 1D Fourier spectrometry (4 observables + random baseline) | ratios `2.527 / 3.113 / 1.938 / 1.981 / 3.022`; top-5 multiplicities 2/3/6-fold | `tests/test_fourier.py` | OK |
| 18 | 2D Fourier secret-line check (`x_secret = 742`) | on-line `22224.9836 = r·|Ô(1)|` (exact); off-line `3.523e-10` (re-run `3.512e-10`; asserted `< 1e-8`, spectral leakage ≈ 0) | `tests/test_fourier.py` | OK |
| 19 | Height/CRT audit, `d = 4`, degree 3 (bound `3b − 1`) | `p=1051`: `29.11 / 28.54 / s=10 (ℓ=29) / 4.07`; `p=2³¹−1`: `92.00 / 91.48 / s=21 (ℓ=73) / 11.88`; 256-bit: `767.00 / — / s=105 (ℓ=571) / 96.93` | `tests/test_height_crt.py` | OK |
| 20 | Calibrated crossover simulator | `D(256) = 11.71`, `tax = 25.97`, `2^391.5`, crossover `2030`; full scenario table reproduced | `tests/test_crossover.py` | OK |
| 21 | Door 1: genus-2 bielliptic cover checks | `1068` affine points; `φ₁` `1068/1068`; `φ₂` `1068/1068` (`E′: y² = x³ + 49`) | `tests/test_doors.py` | OK |
| 22 | Door 2: split Hecke eigenvalues and orbit sizes | `λ = 941`; `λ₇ = 944` (364/1092); `λ₁₃ = 945` (364/1092); `λ₁₉ = 794` (546/1092) | `tests/test_doors.py` | OK |
| 23 | Structural: exact `r`-torsion Teichmüller lift (Theorems A–C, structural portion) | `r·P̃ = O mod 1051³`, `P̃ ≡ P mod 1051` (extension test; the log reports exactness mod `1051³`) | `tests/test_teichmuller.py` | OK |

## 2. Quoted from the log, not re-run (earlier-session context)

| # | Claim (log location) | Recorded output | Reason not re-run |
|---|---|---|---|
| Q1 | Session-opening Theorem F line: `d = 4`, `Y = 6`, secret `x = 742` | 1296 4-tuples checked; zeros mod `p`: `[742]`; mod `p²`: `[742]` | Earlier-session context not included in the export |
| Q2 | Theorems A–C scorecard: exactness mod `1051³` | "Exact mod 1051³" | Only structural portion reproducible (see #23) |
| Q3 | Theorems D–E: hypergeometric `ζ̃` formula, degree `(p−3)/2`, unifying Smart's attack; `S_n = (1/n) D(ψ_n)/ψ_n` | `0/1092` & `0/50` errors | Earlier-session scripts not in the export |
| Q4 | Falsification ledger entries: Macaulay/XL (trivial Koszul syzygies); semiabelian extensions (`gcd(r, p(p−1)) = 1`); `δ(x)` saturates `545/545 mod p` | qualitative + `545/545` | Earlier-session analyses, no script in the export |
| Q5 | OQ-06 benchmark (Pure-y μ₆ 60° GLV Fundamental-Wedge BSGS) | `0.723 ops/√S`, `0.410√S` table, `0.046` inversions/`√S`, `0.0101 ms/√S`, 6.38M keys in 25.6 ms; wrap filters `11.62 µs` / `22.98 µs` dominated by `y_can` hashing `0.15 µs`, Semaev `S₃(x)` `1.71 µs`, direct checks `11.67 µs` | The benchmark lives in the author's earlier (non-exported) work |

## 3. Third-party results, quoted as reported (unverified here)

| # | Claim | Reported figures |
|---|---|---|
| T1 | Zhang preprint (arXiv:2612.02490v1, Dec 16 2026) | `L[1/2, √12]`, concrete `~2^7971` |
| T2 | Improvement for low-discriminant curves; Chai–Fan lock (Dec 16 2026) | `L[1/2, √6]`, `~2^1490`, memory `~2^203`, "locked" above `2^570.7` |
| T3 | Sanso / Ethereum Foundation disclosure (Dec 17 2026) | `L[1/2, 2]`, `2^{304+87} = 2^391`, memory `2^53`, crossover `2104` bits |
| T4 | Kiltz / Astra (arXiv:2612.03048v1) | same asymptotic bound, substantially larger hidden factor; Lean 4 statement to follow |
| T5 | Zhang (arXiv:2612.02475v1), characteristic 2 | `mod L²` incidence system, polynomial time in `F_{2^n}` |
| T6 | EF / Justin Drake BN254 warning (Dec 16 2026) | BN254 (embedding degree 12) in immediate danger; general-curve attack unreleased |

## 4. Formalization (Lean 4, `formal/`)

Mathlib-free Lean 4 package (toolchain `leanprover/lean4:v4.37.0-rc2`, no
`sorry`, no `axiom`); see `formal/README.md` for statements and build
instructions. `lake build` verified locally (11 jobs).

| # | Statement | Status |
|---|---|---|
| F1 | Theorem H, cross-multiplied algebraic core: `∏ ((u−1)+(u+1)) = 2ⁿ · ∏ u` over a commutative ring (the reduction identity behind the parity identity), with `(u−1)+(u+1) = 2u` pointwise | OK — `EcdlpLab.add_shift`, `EcdlpLab.prod_add_shift` (proved by induction) |
| F2 | Theorem J: E₈ shell counts in the scaled integral model `2·E₈ = {x ∈ ℤ⁸ : same-parity coords, Σ ≡ 0 mod 4}`: squared norm `8` → `240` roots; squared norm `16` → `2160` | OK — `EcdlpLab.e8_count_norm8`, `EcdlpLab.e8_count_norm16` (`native_decide`, exhaustive enumeration) |

## 5. Environment notes

- Python 3.14.7, numpy 2.5.5, pytest 9.x; the full suite runs in `< 1 s`.
- `tests/conftest.py` puts `src/` on `sys.path` so a bare checkout runs tests
  without installation; `pyproject.toml` provides the editable install for CI.
