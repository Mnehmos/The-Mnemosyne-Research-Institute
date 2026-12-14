/-
# The fermionic Fock space, built from scratch (Jordan–Wigner)

For every n we construct n fermionic modes on a finite-dimensional complex Hilbert space
(the 2ⁿ-dimensional Fock space) as matrices: c₀ = σ ⊗ 1 and c_{k+1} = Z ⊗ c_k, where σ = |0⟩⟨1|
and Z = diag(1, -1) is the Jordan–Wigner string. We prove the CAR, build the Fock vacuum as a
state, and show that every annihilator kills it. Reindexing gives a Fock space for any finite set
of modes. This shows the abstract `CARSystem`/`IsVacuum` hypotheses of `FNE.CAR` are satisfiable.
-/
import FNE.CAR
import Mathlib.LinearAlgebra.Matrix.Kronecker

open scoped Kronecker Matrix ComplexOrder BigOperators

noncomputable section

namespace FNE.Fock

open Matrix FNE.CAR

/-- σ = |0⟩⟨1| (annihilates the occupied state |1⟩). -/
def σm : Matrix (Fin 2) (Fin 2) ℂ := !![0, 1; 0, 0]
/-- Jordan–Wigner string Z = diag(1, -1). -/
def Zm : Matrix (Fin 2) (Fin 2) ℂ := !![1, 0; 0, -1]

lemma σσ : σm * σmᴴ + σmᴴ * σm = 1 := by
  ext i j
  simp only [Matrix.add_apply, Matrix.mul_apply, Fin.sum_univ_two, Matrix.conjTranspose_apply,
    Matrix.zero_apply]
  fin_cases i <;> fin_cases j <;> simp [σm, Matrix.one_apply]
lemma σσ0 : σm * σm = 0 := by
  ext i j
  simp only [Matrix.add_apply, Matrix.mul_apply, Fin.sum_univ_two, Matrix.conjTranspose_apply,
    Matrix.zero_apply]
  fin_cases i <;> fin_cases j <;> simp [σm, Matrix.one_apply]
lemma σZ : σm * Zm + Zm * σm = 0 := by
  ext i j
  simp only [Matrix.add_apply, Matrix.mul_apply, Fin.sum_univ_two, Matrix.conjTranspose_apply,
    Matrix.zero_apply]
  fin_cases i <;> fin_cases j <;> simp [σm, Zm, Matrix.one_apply]
lemma Zσd : Zm * σmᴴ + σmᴴ * Zm = 0 := by
  ext i j
  simp only [Matrix.add_apply, Matrix.mul_apply, Fin.sum_univ_two, Matrix.conjTranspose_apply,
    Matrix.zero_apply]
  fin_cases i <;> fin_cases j <;> simp [σm, Zm, Matrix.one_apply]
lemma ZZ : Zm * Zm = 1 := by
  ext i j
  simp only [Matrix.add_apply, Matrix.mul_apply, Fin.sum_univ_two, Matrix.conjTranspose_apply,
    Matrix.zero_apply]
  fin_cases i <;> fin_cases j <;> simp [Zm, Matrix.one_apply]
lemma Zh : Zmᴴ = Zm := by
  ext i j; fin_cases i <;> fin_cases j <;> simp [Zm]
lemma σcol (u : Fin 2) : σm u 0 = 0 := by fin_cases u <;> simp [σm]

variable {X : Type} [Fintype X] [DecidableEq X]

/-- Add one mode in front: c'₀ = σ ⊗ 1, c'_{k+1} = Z ⊗ c_k. -/
def extend {n : ℕ} (c : Fin n → Matrix X X ℂ) : Fin (n + 1) → Matrix (Fin 2 × X) (Fin 2 × X) ℂ :=
  Fin.cons (σm ⊗ₖ (1 : Matrix X X ℂ)) (fun k => Zm ⊗ₖ c k)

lemma star_kron (A : Matrix (Fin 2) (Fin 2) ℂ) (B : Matrix X X ℂ) :
    star (A ⊗ₖ B) = Aᴴ ⊗ₖ Bᴴ := by
  rw [star_eq_conjTranspose, conjTranspose_kronecker]

/-- The extension preserves the CAR. -/
def extendCAR {n : ℕ} (S : CARSystem (Fin n) (Matrix X X ℂ)) :
    CARSystem (Fin (n + 1)) (Matrix (Fin 2 × X) (Fin 2 × X) ℂ) where
  c := extend S.c
  car_mixed i j := by
    refine Fin.cases ?_ (fun i => ?_) i <;> refine Fin.cases ?_ (fun j => ?_) j
    · simp only [extend, Fin.cons_zero, star_kron, ← mul_kronecker_mul, conjTranspose_one,
        Matrix.mul_one, ← add_kronecker, σσ, one_kronecker_one, ite_true]
    · simp only [extend, Fin.cons_zero, Fin.cons_succ, star_kron, ← mul_kronecker_mul,
        Matrix.one_mul, Matrix.mul_one, Zh, ← add_kronecker, σZ, zero_kronecker,
        (Fin.succ_ne_zero j).symm, ite_false]
    · simp only [extend, Fin.cons_zero, Fin.cons_succ, star_kron, ← mul_kronecker_mul,
        Matrix.one_mul, Matrix.mul_one, conjTranspose_one, ← add_kronecker, Zσd, zero_kronecker,
        Fin.succ_ne_zero, ite_false]
    · simp only [extend, Fin.cons_succ, star_kron, Zh, ← mul_kronecker_mul, ZZ]
      rw [← kronecker_add, ← star_eq_conjTranspose, S.car_mixed]
      by_cases h : i = j <;> simp [h, one_kronecker_one]
  car_aa i j := by
    refine Fin.cases ?_ (fun i => ?_) i <;> refine Fin.cases ?_ (fun j => ?_) j
    · simp only [extend, Fin.cons_zero, ← mul_kronecker_mul, σσ0, Matrix.mul_one, zero_kronecker,
        add_zero]
    · simp only [extend, Fin.cons_zero, Fin.cons_succ, ← mul_kronecker_mul, Matrix.one_mul,
        Matrix.mul_one, ← add_kronecker, σZ, zero_kronecker]
    · simp only [extend, Fin.cons_zero, Fin.cons_succ, ← mul_kronecker_mul, Matrix.one_mul,
        Matrix.mul_one, ← add_kronecker, add_comm (Zm * σm), σZ, zero_kronecker]
    · simp only [extend, Fin.cons_succ, ← mul_kronecker_mul, ZZ, ← kronecker_add, S.car_aa,
        kronecker_zero]

/-- The empty system (no modes) on ℂ¹. -/
def emptyCAR : CARSystem (Fin 0) (Matrix Unit Unit ℂ) where
  c := Fin.elim0
  car_mixed i := Fin.elim0 i
  car_aa i := Fin.elim0 i

/-- The vector state X ↦ X x₀ x₀ of a basis vector. -/
def basisState (x₀ : X) : State (Matrix X X ℂ) where
  ω := { toFun := fun A => A x₀ x₀, map_add' := fun _ _ => rfl, map_smul' := fun _ _ => rfl }
  map_one := by change (1 : Matrix X X ℂ) x₀ x₀ = 1; simp
  map_star A := by change (star A) x₀ x₀ = star (A x₀ x₀); simp [star_eq_conjTranspose]
  pos A := by
    change 0 ≤ (star A * A) x₀ x₀
    simp only [star_eq_conjTranspose, Matrix.mul_apply, conjTranspose_apply]
    exact Finset.sum_nonneg fun U _ => star_mul_self_nonneg _

lemma basisState_vacuum {ι : Type*} [Fintype ι] [DecidableEq ι]
    (S : CARSystem ι (Matrix X X ℂ)) (x₀ : X) (h : ∀ i U, S.c i U x₀ = 0) :
    S.IsVacuum (basisState x₀) := by
  intro A g
  change (A * S.a g) x₀ x₀ = 0
  simp only [CARSystem.a, Matrix.mul_apply,
    Matrix.sum_apply, Matrix.smul_apply, h, smul_zero, Finset.sum_const_zero, mul_zero]

/-- **Fock space for n modes**: a finite-dimensional matrix algebra carrying n CAR modes and a
vacuum vector annihilated by every cᵢ. -/
theorem fock (n : ℕ) : ∃ (X : Type) (_ : Fintype X) (_ : DecidableEq X)
    (S : CARSystem (Fin n) (Matrix X X ℂ)) (x₀ : X), ∀ i U, S.c i U x₀ = 0 := by
  induction n with
  | zero => exact ⟨Unit, inferInstance, inferInstance, emptyCAR, (), fun i => Fin.elim0 i⟩
  | succ n ih =>
    obtain ⟨X, _, _, S, x₀, h⟩ := ih
    refine ⟨Fin 2 × X, inferInstance, inferInstance, extendCAR S, (0, x₀), fun i U => ?_⟩
    refine Fin.cases ?_ (fun k => ?_) i
    · simp [extendCAR, extend, kronecker_apply, σcol]
    · simp [extendCAR, extend, kronecker_apply, h]

/-- Relabel modes along an equivalence. -/
def _root_.FNE.CAR.CARSystem.reindex {ι κ : Type*} [DecidableEq ι] [DecidableEq κ] {𝒜 : Type*} [Ring 𝒜]
    [StarRing 𝒜] [Algebra ℂ 𝒜] (S : CARSystem κ 𝒜) (e : ι ≃ κ) : CARSystem ι 𝒜 where
  c i := S.c (e i)
  car_mixed i j := by rw [S.car_mixed]; simp [e.injective.eq_iff]
  car_aa i j := S.car_aa _ _

/-- **Fock space for any finite set of modes**, with its vacuum state. In particular the
hypotheses of the Slater rule and of the CAR bounds are satisfiable. -/
theorem fock_exists (ι : Type*) [Fintype ι] [DecidableEq ι] :
    ∃ (X : Type) (_ : Fintype X) (_ : DecidableEq X) (S : CARSystem ι (Matrix X X ℂ))
      (ρ₀ : State (Matrix X X ℂ)), S.IsVacuum ρ₀ := by
  obtain ⟨X, _, _, S, x₀, h⟩ := fock (Fintype.card ι)
  exact ⟨X, inferInstance, inferInstance, S.reindex (Fintype.equivFin ι), basisState x₀,
    basisState_vacuum _ x₀ fun i U => h _ U⟩

end FNE.Fock
