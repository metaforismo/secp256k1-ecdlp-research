/-
  EcdlpLab.Basic

  Shared interface used by the formalization of the algebraic and
  combinatorial fragments of "Theorems A-K" of the secp256k1 / ECDLP
  research log.

  Why a local `CommRing` class?

  This package is deliberately Mathlib-free (see `formal/README.md`).
  Lean 4 core / `Std` only provides the *unbundled* operation classes
  (`Add`, `Mul`, `Neg`, `Sub`, `One`, `Zero`); the bundled algebraic
  hierarchy (`Monoid`, `CommMonoid`, `Ring`, `CommRing`, `Field`, ...)
  lives in Mathlib.  To state the field-level identities of Theorem H in
  a ring, we therefore record here exactly the laws the proofs consume.
  This is a definition (a `class`), never an `axiom`.
-/
universe u

namespace EcdlpLab

/-- A minimal commutative-ring interface: the operations together with
the laws used by `EcdlpLab.TheoremH`.  Instances exist for `Int`
(see `instCommRingInt`) so the statements are not vacuous. -/
class CommRing (R : Type u) extends Add R, Mul R, Neg R, Sub R, One R, Zero R where
  add_assoc : ∀ a b c : R, a + b + c = a + (b + c)
  add_comm : ∀ a b : R, a + b = b + a
  add_zero : ∀ a : R, a + 0 = a
  add_left_neg : ∀ a : R, -a + a = 0
  sub_eq_add_neg : ∀ a b : R, a - b = a + -b
  mul_assoc : ∀ a b c : R, a * b * c = a * (b * c)
  mul_comm : ∀ a b : R, a * b = b * a
  mul_one : ∀ a : R, a * 1 = a
  one_mul : ∀ a : R, 1 * a = a
  add_mul : ∀ a b c : R, (a + b) * c = a * c + b * c

/-- Register the associativity / commutativity of the two operations with
`Std` so that the `ac_rfl` tactic can dispatch commutative-monoid
rearrangements automatically. -/
instance instAssociativeMul [CommRing R] : Std.Associative (α := R) (· * ·) :=
  ⟨CommRing.mul_assoc⟩

instance instCommutativeMul [CommRing R] : Std.Commutative (α := R) (· * ·) :=
  ⟨CommRing.mul_comm⟩

instance instAssociativeAdd [CommRing R] : Std.Associative (α := R) (· + ·) :=
  ⟨CommRing.add_assoc⟩

instance instCommutativeAdd [CommRing R] : Std.Commutative (α := R) (· + ·) :=
  ⟨CommRing.add_comm⟩

/-- The integers are a commutative ring in this interface.  This makes the
statements of Theorem H non-vacuous and is used by the sanity examples. -/
instance instCommRingInt : CommRing Int where
  add_assoc := Int.add_assoc
  add_comm := Int.add_comm
  add_zero := Int.add_zero
  add_left_neg := Int.add_left_neg
  sub_eq_add_neg := fun _ _ => Int.sub_eq_add_neg
  mul_assoc := Int.mul_assoc
  mul_comm := Int.mul_comm
  mul_one := Int.mul_one
  one_mul := Int.one_mul
  add_mul := Int.add_mul

end EcdlpLab
