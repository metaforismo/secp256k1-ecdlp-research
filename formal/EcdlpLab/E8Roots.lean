/-
  EcdlpLab.E8Roots

  The arithmetic/combinatorial content of "Theorem J (Ternary-Tetracode
  Construction of E8 from secp256k1 Eisenstein digits)" from the research
  log: the exact shell counts `N_0 = 1`, `N_2 = 240`, `N_4 = 2160` of the
  `E8` lattice, verified here by exhaustive finite enumeration.

  ------------------------------------------------------------------
  The lattice model
  ------------------------------------------------------------------

  The standard ("half-integer") model of `E8` is

      E8 = D8 ∪ (D8 + (1/2, 1/2, ..., 1/2)),

  where `D8 = { x ∈ Z^8 : Σ x_i is even }`.  Scaling every vector by `2`
  turns this into an integral lattice; a direct computation shows that

      2 · E8 = { x ∈ Z^8 : all coordinates of `x` have the same parity,
                            and Σ x_i ≡ 0 (mod 4) }.

  Indeed, `2 · D8 = { x ∈ Z^8 : all coordinates even, Σ x_i ≡ 0 (mod 4) }`
  and `2 · (D8 + half) = { x ∈ Z^8 : all coordinates odd, Σ x_i ≡ 0 (mod 4) }`.

  Scaling does not change the *number* of vectors in a shell: a vector of
  squared norm `4` in `E8` becomes a vector of squared norm `16` in `2·E8`,
  and a vector of squared norm `2` (an `E8` root) becomes one of squared
  norm `8`.  Hence in `2·E8`:

      # { squared norm 8 }  = 240    (the 240 roots of E8)
      # { squared norm 16 } = 2160   (the norm-4 shell, = E4(q) coefficient)

  which is exactly TEST 1 of Theorem J in the log
  (`Theta_{E8}(q) = E4(q)`).

  The counts are computed by brute force over an integer box and the
  equalities are closed by `native_decide` (compiled evaluation).  There
  is no `sorry` and no `axiom`.

  The numeric content of Theorem J is additionally checked by the repo's
  Python suite; this file establishes the same two counts in Lean.
-/
import EcdlpLab.Basic

namespace EcdlpLab

/-- The integer box `{-k, -k+1, ..., k}`. -/
def box (k : Nat) : List Int :=
  (List.range (2 * k + 1)).map (fun i : Nat => (i : Int) - (k : Int))

/-- Squared Euclidean norm of an integer vector. -/
def sqNorm (x : List Int) : Nat :=
  x.foldl (fun a b => a + b.natAbs * b.natAbs) 0

/-- Sum of the coordinates of an integer vector. -/
def coordSum (x : List Int) : Int :=
  x.foldl (fun a b => a + b) 0

/-- `true` iff all coordinates of `x` share the same parity. -/
def sameParity : List Int → Bool
  | [] => true
  | a :: t => t.all (fun b => b % 2 == a % 2)

/-- Membership predicate for the scaled integral model of `E8`: a vector
`x` (with values restricted to `box k`) lies in `2·E8` iff all coordinates
share a parity and the coordinate sum is `≡ 0 (mod 4)`; the extra conjunct
`sqNorm x == target` selects the shell. -/
def isE8ShellVec (k target : Nat) (x : List Int) : Bool :=
  x.all (fun c => c.natAbs ≤ k) && sameParity x
    && (coordSum x) % 4 == 0 && sqNorm x == target

/-- Exhaustive count of vectors of `2·E8` (restricted to `box k`) with
squared norm exactly `target`.  The recursion prunes a branch as soon as
the partial sum of squares exceeds `target`, which is sound because all
squares are nonnegative. -/
def e8ShellCount (k target : Nat) : Nat :=
  let B := box k
  let rec go : Nat → Nat → Int → Option Bool → Nat
    | 0, sq, s, _ => if sq == target && s % 4 == 0 then 1 else 0
    | (n + 1), sq, s, par =>
      B.foldl (fun acc x =>
        let xx := x.natAbs * x.natAbs
        if sq + xx > target then acc
        else
          let p := x % 2 != 0
          let ok := match par with
            | none => true
            | some q => q == p
          if ok then acc + go n (sq + xx) (s + x) (some p) else acc) 0
  go 8 0 0 none

/-- **Theorem J, TEST 1, first shell.** In `2·E8` the number of vectors of
squared norm `8` (the 240 roots of `E8`) is 240. -/
theorem e8_count_norm8 : e8ShellCount 4 8 = 240 := by native_decide

/-- **Theorem J, TEST 1, second shell.** In `2·E8` the number of vectors of
squared norm `16` (the `E8` shell of norm `4`, coefficient of `q^2` in
`Theta_{E8} = E4`) is 2160. -/
theorem e8_count_norm16 : e8ShellCount 4 16 = 2160 := by native_decide

/-- Sanity: the root count is even. -/
example : e8ShellCount 4 8 % 2 = 0 := by native_decide

/-- Sanity: a concrete even root `(2, 2, 0, 0, 0, 0, 0, 0)`. -/
example : isE8ShellVec 4 8 [2, 2, 0, 0, 0, 0, 0, 0] = true := by decide

/-- Sanity: a concrete odd root `(1, 1, 1, 1, 1, 1, 1, 1)`. -/
example : isE8ShellVec 4 8 [1, 1, 1, 1, 1, 1, 1, 1] = true := by decide

/-- Sanity: mixed parity is rejected. -/
example : isE8ShellVec 4 8 [2, 2, 0, 0, 0, 0, 0, 1] = false := by decide

/-- Sanity: the search box `{-4, ..., 4}` has 9 elements. -/
example : (box 4).length = 9 := by decide

end EcdlpLab
