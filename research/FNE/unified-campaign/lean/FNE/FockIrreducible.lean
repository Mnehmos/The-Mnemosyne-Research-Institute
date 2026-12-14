import FNE.CARNorm
/-!
# Fock space from scratch: uniqueness of the vacuum and irreducibility (S083)

On the Hilbert Fock space `H E` (S079), for any complex inner-product space `E`:

* `emb`, `emb_induction` : the algebraic Fock space `⋀E` sits densely in `H E`, and every vector of it
  is reached from multiples of `Ω` by sums and creators.
* `eq_zero_of_orth` : a vector orthogonal to `⋀E` is zero.
* `vacuum_unique` : a vector killed by every annihilator `a(f)` is a multiple of `Ω`.
* `commutant_scalar` : a bounded operator commuting with every `a†(f)` and `a(f)` is the scalar
  `⟪Ω, TΩ⟫`, so the Fock representation of the CAR is irreducible.

Not here: uniqueness of the abstract CAR C*-algebra (any two CAR fields generate isomorphic
C*-algebras); that needs the simplicity of the CAR algebra.
-/


open scoped InnerProductSpace ComplexConjugate

noncomputable section

namespace FNE.FockHilbert

open FNE.FockInfinite FNE.FockDefinite FNE.ContinuumCAR FNE.CAR UniformSpace

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℂ E]

/-- The embedding of the algebraic Fock space `⋀E` into the Hilbert Fock space. -/
def emb (x : V E) : H E := (toPre x : H E)

lemma emb_add (x y : V E) : emb (x + y) = emb x + emb y := Completion.coe_add (toPre x) (toPre y)

lemma emb_algebraMap (r : ℂ) : emb (algebraMap ℂ (V E) r) = r • (Ω : H E) := by
  rw [Algebra.algebraMap_eq_smul_one]
  exact Completion.coe_smul r (toPre (1 : V E))

lemma emb_ι_mul (m : E) (x : V E) :
    emb (CliffordAlgebra.ι (0 : QuadraticForm ℂ E) m * x) = creH m (emb x) :=
  (creH_coe m (toPre x)).symm

/-- Induction over the algebraic Fock space by left multiplication with creators. -/
lemma emb_induction {P : H E → Prop} (h0 : ∀ r : ℂ, P (r • (Ω : H E)))
    (hadd : ∀ x y, P x → P y → P (x + y)) (hcre : ∀ m x, P x → P (creH m x)) (x : V E) :
    P (emb x) := by
  induction x using CliffordAlgebra.left_induction with
  | algebraMap r => rw [emb_algebraMap]; exact h0 r
  | add x y hx hy => rw [emb_add]; exact hadd _ _ hx hy
  | ι_mul x m hx => rw [emb_ι_mul]; exact hcre m _ hx

/-- A vector orthogonal to the algebraic Fock space is zero. -/
lemma eq_zero_of_orth {w : H E} (h : ∀ x : V E, ⟪emb x, w⟫_ℂ = 0) : w = 0 := by
  have hall : ∀ z : H E, ⟪z, w⟫_ℂ = 0 := fun z => by
    induction z using Completion.induction_on with
    | hp => exact isClosed_eq (by fun_prop) (by fun_prop)
    | ih a => exact h a
  exact inner_self_eq_zero.mp (hall w)

lemma inner_creH_left (m : E) (z x : H E) : ⟪creH m z, x⟫_ℂ = ⟪z, annH m x⟫_ℂ := by
  rw [annH_eq_adjoint, ContinuousLinearMap.adjoint_inner_right]

/-- **Uniqueness of the vacuum**: a vector killed by every annihilator is a multiple of `Ω`. -/
theorem vacuum_unique {x : H E} (hx : ∀ f, annH f x = 0) : x = ⟪(Ω : H E), x⟫_ℂ • (Ω : H E) := by
  rw [← sub_eq_zero]
  apply eq_zero_of_orth
  intro y
  refine emb_induction (P := fun z => ⟪z, x - ⟪(Ω : H E), x⟫_ℂ • (Ω : H E)⟫_ℂ = 0) ?_ ?_ ?_ y
  · intro r
    rw [inner_smul_left, inner_sub_right, inner_smul_right, inner_Ω, mul_one, sub_self, mul_zero]
  · intro a b ha hb
    rw [inner_add_left, ha, hb, add_zero]
  · intro m z _
    rw [inner_creH_left, map_sub, map_smul, hx, annH_Ω, smul_zero, sub_zero, inner_zero_right]

/-- **Irreducibility of the Fock representation**: a bounded operator commuting with every
creator and annihilator is a scalar. -/
theorem commutant_scalar (T : H E →L[ℂ] H E) (hc : ∀ f, T * creH f = creH f * T)
    (ha : ∀ f, T * annH f = annH f * T) :
    T = ⟪(Ω : H E), T Ω⟫_ℂ • (1 : H E →L[ℂ] H E) := by
  set c := ⟪(Ω : H E), T Ω⟫_ℂ
  have hΩ : T Ω = c • (Ω : H E) := by
    apply vacuum_unique
    intro f
    have := congrArg (fun S : H E →L[ℂ] H E => S Ω) (ha f)
    simp only [mul_apply_eq_comp] at this
    rw [← this, annH_Ω, map_zero]
  apply ext_H
  intro x
  show T (emb x) = (c • (1 : H E →L[ℂ] H E)) (emb x)
  refine emb_induction (P := fun z => T z = (c • (1 : H E →L[ℂ] H E)) z) ?_ ?_ ?_ x
  · intro r
    rw [map_smul, hΩ, smul_apply, one_apply_eq_self, smul_comm]
  · intro a b ha' hb'
    rw [map_add, map_add, ha', hb']
  · intro m z hz
    have := congrArg (fun S : H E →L[ℂ] H E => S z) (hc m)
    simp only [mul_apply_eq_comp] at this
    rw [this, hz, smul_apply, smul_apply, one_apply_eq_self, one_apply_eq_self, map_smul]

end FNE.FockHilbert
