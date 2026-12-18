# `formal/` — Lean 4 formalization

A self-contained, **Mathlib-free** Lean 4 + Lake package that formalizes the
clean algebraic / combinatorial fragments of *"Theorems A–K"* from the
secp256k1 / ECDLP research log.  The numeric and computational content of the
suite stays in the repository's Python tests (see the last section).

Everything here is proved: **no `sorry`, no `axiom`** (the only proof
principles used are Lean's built-in ones — see *Trust base* below).

## Build

```bash
cd formal
lake build
```

Expected output (clean build):

```
✔ [3/11] Built EcdlpLab.Basic (1.9s)
✔ [5/11] Built EcdlpLab.TheoremH (325ms)
✔ [7/11] Built EcdlpLab.E8Roots (401ms)
✔ [9/11] Built EcdlpLab (306ms)
Build completed successfully (11 jobs).
```

The package has **no external dependencies**; the only requirement is the
pinned toolchain.

## Versions

| Component | Version |
|-----------|---------|
| `lean-toolchain` | `leanprover/lean4:v4.37.0-rc2` |
| Lean | `4.37.0-rc2` (commit `97c12b4b3a30da846df0acb6ea9bedffa21428ea`) |
| Lake | `5.0.0-src+97c12b4` |
| Mathlib | **not used** (see *Why no Mathlib*) |

## Layout

```
formal/
  lean-toolchain
  lakefile.toml
  EcdlpLab.lean            -- library root (imports the three modules below)
  EcdlpLab/Basic.lean      -- shared CommRing interface + Int instance
  EcdlpLab/TheoremH.lean   -- Theorem H algebraic core
  EcdlpLab/E8Roots.lean    -- Theorem J shell counts
  README.md
```

## What is proven

### Theorem H — algebraic core (`EcdlpLab.TheoremH`)

Theorem H (*Exact Collapse of the Jet Product on the Nodal Cubic*): with
`u = e^z` and `t = (u+1)/(u-1)`, the group law `∏ u_i = 1` is equivalent to
the multilinear parity identity `∏ (1 + t_i) − (−1)^n ∏ (1 − t_i) = 0`.
The cross-multiplied facts behind it are `(1 + t_i)(u_i − 1) = 2 u_i` and
`(1 − t_i)(u_i − 1) = −2`.  This file formalizes the reduction identity these
multiply out to:

* `EcdlpLab.add_shift`
  ```lean
  (u - 1) + (u + 1) = ((1 : R) + 1) * u
  ```
* `EcdlpLab.prod_add_shift` — the cross-multiplied core, proved **by
  induction** on the list:
  ```lean
  (us.map (fun u => (u - 1) + (u + 1))).prod
      = npowRec us.length ((1 : R) + 1) * us.prod
  ```
  (`npowRec n (1+1)` is `2 ^ n` in the ring; see the model conventions.)

  Plus compile-checked `example`s for the expanded `d = 2` and `d = 3` cases
  and one concrete computation over `Int`.

### Theorem J — E8 shell counts (`EcdlpLab.E8Roots`)

Theorem J (*Ternary-Tetracode Construction of E8*), TEST 1 shell counts:

* `EcdlpLab.e8_count_norm8`
  ```lean
  EcdlpLab.e8ShellCount 4 8 = 240
  ```
* `EcdlpLab.e8_count_norm16`
  ```lean
  EcdlpLab.e8ShellCount 4 16 = 2160
  ```

  Supporting definitions: `EcdlpLab.box`, `EcdlpLab.sqNorm`,
  `EcdlpLab.coordSum`, `EcdlpLab.sameParity`, `EcdlpLab.isE8ShellVec`,
  `EcdlpLab.e8ShellCount`.  Both counts are closed by `native_decide`
  (compiled exhaustive enumeration); sanity `example`s check that the count is
  even, that `(2,2,0,…,0)` and `(1,…,1)` are recognised as roots, that mixed
  parity is rejected, and that the search box has 9 elements.

## Model / conventions

**Theorem H.**  This package is Mathlib-free.  Lean 4 core / `Std` provides
only the *unbundled* operation classes (`Add`, `Mul`, `Neg`, `Sub`, `One`,
`Zero`); the bundled hierarchy (`Monoid`, `Ring`, `CommRing`, `Field`, …) lives
in Mathlib.  The laws the proof needs are therefore recorded once as a local
`class EcdlpLab.CommRing` in `EcdlpLab/Basic.lean` (a definition, never an
`axiom`), and `EcdlpLab.instCommRingInt` makes `Int` an instance so the
statements are non-vacuous.  In the statements `((1 : R) + 1)` is `2` and
`npowRec n ((1 : R) + 1)` is `2 ^ n`.

**E8.**  The standard *half-integer* model of `E8` is
`E8 = D8 ∪ (D8 + (1/2,…,1/2))` with `D8 = { x ∈ ℤ^8 : Σ x_i even }`.
Scaling every vector by `2` yields the integral lattice
```
2·E8 = { x ∈ ℤ^8 : all coordinates of x have the same parity,
                    and Σ x_i ≡ 0 (mod 4) }.
```
Indeed `2·D8 = { all coords even, Σ ≡ 0 (mod 4) }` and
`2·(D8 + ½) = { all coords odd, Σ ≡ 0 (mod 4) }`.  Scaling does not change the
number of vectors in a shell, so in `2·E8` the squared norms `8` and `16` are
exactly the `E8` shells of squared norm `2` (the 240 roots) and `4`, matching
`Θ_{E8}(q) = E4(q)`.

## Trust base

* No `sorry`, no `axiom` is introduced anywhere in `formal/`.
* `EcdlpLab.add_shift` and `EcdlpLab.prod_add_shift` depend only on Lean's
  built-in `propext` and `Classical.choice` (as every Lean proof does).
* `EcdlpLab.e8_count_norm8` / `e8_count_norm16` are closed with
  `native_decide`; as is standard for that tactic they also depend on the
  auto-generated native-evaluation axiom and `Quot.sound`, i.e. they trust the
  Lean compiler's evaluation of the enumeration — mirroring the log's
  "bit-exact" Colab checks.  This is expected and documented here.

## Why no Mathlib (Route A vs Route B)

Route A (preferred) was attempted first: toolchain `v4.19.0` with the matching
`mathlib4` release (`v4.19.0`).  `lake update` cloned Mathlib and its
dependencies (~11 min), but the Mathlib `cache` helper binary **aborts on this
host** (macOS 26.x, arm64) with
`dyld: __DATA_CONST segment missing SG_READ_ONLY flag`, so the prebuilt oleans
could not be fetched, and compiling Mathlib from source is far outside the time
box.  The pre-existing `~/.cache/mathlib` `.ltar` files belong to a *different*
toolchain (`v4.37.0-rc2`) and Mathlib commit, so they are not reusable here.
Route B (Mathlib-free) was therefore chosen; it builds cleanly in a few seconds
with zero dependencies.  `lake` resolves the pinned toolchain and rebuilds from
scratch successfully.

## Roadmap (Theorems A–K)

| # | Content in the source log | Formalization status |
|---|---------------------------|----------------------|
| A | Not a standalone statement in the provided source excerpt (referenced only in the wider log) | Needs the precise statement before formalizing |
| B | GLV endomorphism `φ(x,y) = (ζ₃ x, y)` action on the vectorial splitting | Future — elliptic curves over `F_p`, algebraic number theory |
| C | Not a standalone statement in the provided source excerpt | Needs the precise statement before formalizing |
| D | Exact hypergeometric formula for the division-polynomial ratio `ζ(x,y) mod p` | Numerical / p-adic — belongs to the Python suite |
| E | Differential identity `Sₙ = D(ψₙ)/ψₙ`, p-adic remainder `δ` | Numerical / p-adic — Python suite |
| F | Leibniz–Weierstrass Jet Identity (`d = 4`, `Y = 6`) | Analytic / p-adic over `F_{p^K}` — Python suite |
| G | `μ₆`-equivariance and trace cancellation of the Weierstrass jet | Algebraic but uses formal-group / jet datas — Python suite + future Lean |
| H | Nodal-cubic jet product collapse; parity identity | **Reduction identity formalized here**; the full field-level parity identity `∏(1+t_i) = (−1)^n ∏(1−t_i)` is future work (needs a `Field`/division interface) |
| I | `θ₁` Weierstrass jet / ultra-fast theta compression on `j = 0` | Analytic (theta functions) — Python suite |
| J | `E8` from `A₂⁴` via the `[4,2,3]₃` ternary tetracode; shell counts | **Shell counts (240, 2160) formalized here**; the index-9 lattice equality `E8 = ⋃_{c∈C₄}(A₂⁴ + c/θ)` and unimodularity/self-duality are future Lean work |
| K | Vanishing of the `E8` theta series at the secp256k1 nome | Analytic (theta / modular) — Python suite |

Within the provided source, only B, D, E, F, G, H, I, J, K appear as named
statements; A and C are absent from that excerpt.

## Relation to the Python suite

Most of the suite is numeric/computational (modular arithmetic over `F_1051`,
`F_{p^K}` p-adic jets, theta/Gaussian sums, shell counts on live secp256k1) and
is verified by the repository's **Python tests**, which check the concrete
integer/modular values (e.g. Theorem H's `mod 1051` vanishing for `d = 3…6`, and
Theorem J's Colab TEST 1 shell counts).  This Lean folder complements those
tests by proving, in a proof assistant, the clean algebraic and combinatorial
facts underlying Theorems H and J; it does not replace the numerical checks.
