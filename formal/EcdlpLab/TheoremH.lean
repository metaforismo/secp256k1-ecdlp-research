/-
  EcdlpLab.TheoremH

  The algebraic core of "Theorem H (Exact Collapse of the Jet Product on
  the Nodal Cubic)" from the research log.

  Setting `u = e^z` and `t = (u + 1)/(u - 1)` one has `u = (t + 1)/(t - 1)`,
  and the group law `∏ u_i = 1` is equivalent to the multilinear parity
  identity `∏ (1 + t_i) - (-1)^n ∏ (1 - t_i) = 0`.  The two cross-multiplied
  facts behind it are

      (1 + t_i) * (u_i - 1) = 2 * u_i,        (1 - t_i) * (u_i - 1) = -2.

  This file formalizes the *reduction identity* that these multiply out to
  (the "cross-multiplied core" of Theorem H):

      (us.map (fun u => (u - 1) + (u + 1))).prod = 2 ^ us.length * us.prod,

  valid for any list of elements of a commutative ring.  The pointwise
  input is `(u - 1) + (u + 1) = 2 * u`.

  All statements are over the local `EcdlpLab.CommRing` interface
  (see `EcdlpLab.Basic`); `npowRec n (1 + 1)` denotes `2 ^ n` in that ring.
-/
import EcdlpLab.Basic

universe u

namespace EcdlpLab

variable {R : Type u} [CommRing R]

/-- Pointwise core identity: `(u - 1) + (u + 1) = 2 * u`, where `2 = 1 + 1`. -/
theorem add_shift (u : R) : (u - 1) + (u + 1) = ((1 : R) + 1) * u := by
  rw [CommRing.sub_eq_add_neg u 1, CommRing.add_mul, CommRing.one_mul]
  have h : (u + -1) + (u + 1) = (u + u) + (-1 + 1) := by ac_rfl
  rw [h, CommRing.add_left_neg, CommRing.add_zero]

/-- The cross-multiplied reduction identity behind Theorem H:

    `∏ (2 * u_i) = 2 ^ n * ∏ u_i`.

The left-hand side is `(us.map (fun u => (u - 1) + (u + 1))).prod` because
of `add_shift`.  Proved by induction on the list. -/
theorem prod_add_shift (us : List R) :
    (us.map (fun u => (u - 1) + (u + 1))).prod
      = npowRec us.length ((1 : R) + 1) * us.prod := by
  induction us with
  | nil =>
    rw [List.map_nil, List.prod_nil, List.length_nil]
    show (1 : R) = npowRec 0 ((1 : R) + 1) * 1
    rw [show npowRec 0 ((1 : R) + 1) = 1 from rfl, CommRing.one_mul]
  | cons u us ih =>
    rw [List.map_cons, List.prod_cons, List.prod_cons, List.length_cons, ih,
      add_shift u]
    show (((1 : R) + 1) * u) * (npowRec us.length ((1 : R) + 1) * us.prod)
       = (npowRec us.length ((1 : R) + 1) * ((1 : R) + 1)) * (u * us.prod)
    ac_rfl

/-- Sanity instance: the `d = 2` case, expanded. -/
example (a b : R) :
    ((a - 1) + (a + 1)) * ((b - 1) + (b + 1))
      = ((1 : R) + 1) * ((1 : R) + 1) * (a * b) := by
  rw [add_shift a, add_shift b]
  ac_rfl

/-- Sanity instance: the `d = 3` case, expanded. -/
example (a b c : R) :
    ((a - 1) + (a + 1)) * ((b - 1) + (b + 1)) * ((c - 1) + (c + 1))
      = ((1 : R) + 1) * ((1 : R) + 1) * ((1 : R) + 1) * (a * b * c) := by
  rw [add_shift a, add_shift b, add_shift c]
  ac_rfl

/-- Concrete numeric check over `Int` (uses `instCommRingInt`):
`6 * 10 * 14 = 840 = 2 ^ 3 * 105`. -/
example : (([3, 5, 7] : List Int).map (fun u => (u - 1) + (u + 1))).prod = 840 := by
  decide

end EcdlpLab
