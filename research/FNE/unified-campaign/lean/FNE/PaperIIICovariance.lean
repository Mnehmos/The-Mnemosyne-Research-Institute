/-
# Paper III (draft 2.5), §8: every finite covariance 0 ≤ D ≤ I is realized

The lower problem of Theorem 4 optimizes over covariance matrices D_ij = ⟨C_j† C_i⟩ with
C = (b, d†), and its recovery step needs every finite 0 ≤ D ≤ I to come from a state. Here:
* `restrict` : a CAR system restricted to a subset of modes.
* `eig_le_one` : (1 - D) ≥ 0 bounds every eigenvalue of D by 1.
* `mixU`, `mixU_unitary`, `mix_block` : rotating each mode into a filled partner by sin² = λ.
* `diag_realized` : every profile 0 ≤ λₖ ≤ 1 is a diagonal two-point matrix of a vector state.
* `covariance_realized` : every Hermitian 0 ≤ D ≤ I is S.gamma ρ for a state of a finite Fock space.
* `covariance_iff` : two-point matrices of states are exactly the D with 0 ≤ D ≤ I.
* `ph_covariance_realized` : the same for C = (b, d†) with electrons b and positrons d.
The construction is a pure state on a doubled mode set (a purification), so no mixture is needed.
-/
import FNE.PaperIIAttain

open scoped MatrixOrder ComplexOrder Matrix BigOperators

noncomputable section

set_option linter.unusedSectionVars false

namespace FNE.CAR.CARSystem

open Matrix

variable {𝒜 : Type*} [Ring 𝒜] [StarRing 𝒜] [Algebra ℂ 𝒜] [StarModule ℂ 𝒜]

/-- Restriction of a CAR system to the modes picked out by an injection. -/
def restrict {ι κ : Type*} [DecidableEq ι] [DecidableEq κ] (T : CARSystem κ 𝒜) (e : ι → κ)
    (he : Function.Injective e) : CARSystem ι 𝒜 where
  c i := T.c (e i)
  car_mixed i j := by rw [T.car_mixed]; simp [he.eq_iff]
  car_aa i j := T.car_aa _ _

lemma gamma_restrict {ι κ : Type*} [Fintype ι] [DecidableEq ι] [Fintype κ] [DecidableEq κ]
    (T : CARSystem κ 𝒜) (e : ι → κ) (he : Function.Injective e) (ρ : State 𝒜) :
    (T.restrict e he).gamma ρ = (T.gamma ρ).submatrix e e := rfl

section eig
variable {n : Type*} [Fintype n] [DecidableEq n]

lemma eig_le_one {D : Matrix n n ℂ} (hD : D.IsHermitian) (h1 : (1 - D).PosSemidef) (i : n) :
    hD.eigenvalues i ≤ 1 := by
  set v : n → ℂ := ⇑(hD.eigenvectorBasis i) with hvdef
  have hv : star v ⬝ᵥ v = 1 := by
    have h := hD.eigenvectorBasis.orthonormal.1 i
    rw [dotProduct_comm, hvdef, ← EuclideanSpace.inner_eq_star_dotProduct, inner_self_eq_norm_sq_to_K, h]
    simp
  have hDv : D *ᵥ v = (hD.eigenvalues i : ℂ) • v := by
    rw [hD.mulVec_eigenvectorBasis i]; rfl
  have h := h1.dotProduct_mulVec_nonneg v
  rw [sub_mulVec, one_mulVec, dotProduct_sub, hDv, dotProduct_smul, hv, smul_eq_mul, mul_one,
    sub_nonneg] at h
  exact_mod_cast h

end eig

section mixing
variable {ι : Type*} [Fintype ι] [DecidableEq ι]

/-- Mode-by-mode rotation of each mode into an auxiliary partner by angle with sin² = λ. -/
def mixU (l : ι → ℝ) : Matrix (ι ⊕ ι) (ι ⊕ ι) ℂ :=
  fromBlocks (diagonal fun k => ((√(1 - l k) : ℝ) : ℂ)) (diagonal fun k => ((√(l k) : ℝ) : ℂ))
    (diagonal fun k => -((√(l k) : ℝ) : ℂ)) (diagonal fun k => ((√(1 - l k) : ℝ) : ℂ))

lemma mixU_unitary (l : ι → ℝ) (h0 : ∀ k, 0 ≤ l k) (h1 : ∀ k, l k ≤ 1) :
    mixU l * (mixU l)ᴴ = 1 := by
  have e1 : ∀ k, ((√(1 - l k) : ℝ) : ℂ) * ((√(1 - l k) : ℝ) : ℂ) + ((√(l k) : ℝ) : ℂ) * ((√(l k) : ℝ) : ℂ) = 1 := by
    intro k
    rw [← Complex.ofReal_mul, ← Complex.ofReal_mul, Real.mul_self_sqrt (sub_nonneg.2 (h1 k)),
      Real.mul_self_sqrt (h0 k)]
    push_cast; ring
  rw [mixU, fromBlocks_conjTranspose, fromBlocks_multiply, ← fromBlocks_one]
  simp only [diagonal_conjTranspose, diagonal_mul_diagonal, diagonal_add, Pi.star_def,
    Complex.star_def, Complex.conj_ofReal, star_neg]
  congr 1
  · congr 1; funext k; exact e1 k
  · rw [← diagonal_zero]; congr 1; funext k; ring
  · rw [← diagonal_zero]; congr 1; funext k; ring
  · congr 1; funext k; rw [← e1 k]; ring

lemma mix_block (l : ι → ℝ) :
    (mixU l * diagonal (Sum.elim (fun _ : ι => (0 : ℂ)) fun _ => 1) * (mixU l)ᴴ).submatrix Sum.inl Sum.inl
      = diagonal fun k => ((√(l k) : ℝ) : ℂ) * ((√(l k) : ℝ) : ℂ) := by
  rw [← fromBlocks_diagonal, mixU, fromBlocks_conjTranspose, fromBlocks_multiply, fromBlocks_multiply]
  simp only [diagonal_conjTranspose, diagonal_mul_diagonal, Pi.star_def, Complex.star_def,
    Complex.conj_ofReal, star_neg, diagonal_zero, Matrix.mul_zero, Matrix.zero_mul, add_zero, zero_add,
    Matrix.mul_one]
  ext i j
  simp [fromBlocks, diagonal_apply]

end mixing

section realize
variable {ι : Type*} [Fintype ι] [DecidableEq ι]

/-- **Diagonal covariances.** Every occupation profile 0 ≤ λₖ ≤ 1 is the two-point matrix of a vector
state: fill a partner mode for each k, then rotate each mode into its partner by sin² = λₖ. -/
theorem diag_realized (l : ι → ℝ) (h0 : ∀ k, 0 ≤ l k) (h1 : ∀ k, l k ≤ 1) :
    ∃ (X : Type) (_ : Fintype X) (_ : DecidableEq X) (S : CARSystem ι (Matrix X X ℂ))
      (ρ : State (Matrix X X ℂ)), S.gamma ρ = diagonal fun k => (l k : ℂ) := by
  obtain ⟨X, _, _, R, ρ₀, hvac⟩ := FNE.Fock.fock_exists (ι ⊕ ι)
  let T := (R.flip fun k : ι ⊕ ι => k.isRight = true).rotate (mixU l) (mixU_unitary l h0 h1)
  refine ⟨X, inferInstance, inferInstance, T.restrict Sum.inl Sum.inl_injective, ρ₀, ?_⟩
  rw [gamma_restrict, gamma_rotate, gamma_flip_vac _ hvac]
  have e : (diagonal fun k : ι ⊕ ι => if k.isRight = true then (1:ℂ) else 0)
      = diagonal (Sum.elim (fun _ : ι => (0 : ℂ)) fun _ => 1) := by
    congr 1; funext k; cases k <;> simp
  rw [e, mix_block]
  congr 1; funext k
  rw [← Complex.ofReal_mul, Real.mul_self_sqrt (h0 k)]

/-- **Paper III §8, the finite filling argument.** Every Hermitian 0 ≤ D ≤ I on finitely many
modes is the two-point matrix ⟨c_j† c_i⟩ of a state of a CAR system (here a vector state on a
finite Fock space). -/
theorem covariance_realized (D : Matrix ι ι ℂ) (h0 : D.PosSemidef) (h1 : (1 - D).PosSemidef) :
    ∃ (X : Type) (_ : Fintype X) (_ : DecidableEq X) (S : CARSystem ι (Matrix X X ℂ))
      (ρ : State (Matrix X X ℂ)), S.gamma ρ = D := by
  have hD : D.IsHermitian := h0.1
  obtain ⟨X, i1, i2, S, ρ, hS⟩ :=
    diag_realized hD.eigenvalues (fun k => h0.eigenvalues_nonneg k) (eig_le_one hD h1)
  set U := (hD.eigenvectorUnitary : Matrix ι ι ℂ) with hUdef
  have hU : U * Uᴴ = 1 := by
    rw [← Matrix.star_eq_conjTranspose]
    exact Matrix.mem_unitaryGroup_iff.1 hD.eigenvectorUnitary.2
  refine ⟨X, i1, i2, S.rotate U hU, ρ, ?_⟩
  rw [gamma_rotate, hS]
  conv_rhs => rw [hD.spectral_theorem]
  simp [Unitary.conjStarAlgAut_apply, U, Matrix.star_eq_conjTranspose]
  rfl

/-- **Exact characterization.** A matrix is the two-point matrix of some state of some finite CAR
system if and only if 0 ≤ D ≤ I. -/
theorem covariance_iff (D : Matrix ι ι ℂ) :
    (∃ (X : Type) (_ : Fintype X) (_ : DecidableEq X) (S : CARSystem ι (Matrix X X ℂ))
      (ρ : State (Matrix X X ℂ)), S.gamma ρ = D) ↔ D.PosSemidef ∧ (1 - D).PosSemidef := by
  constructor
  · rintro ⟨X, _, _, S, ρ, rfl⟩
    exact ⟨S.gamma_posSemidef ρ, S.one_sub_gamma_posSemidef ρ⟩
  · rintro ⟨h0, h1⟩
    exact covariance_realized D h0 h1

/-- **Paper III §8 in the electron/positron variables.** For C = (b, d†), every 0 ≤ D ≤ I on the
two species is D_ij = ⟨C_j† C_i⟩ for some state of some physical system of electrons b and
positrons d. -/
theorem ph_covariance_realized {ιe ιd : Type*} [Fintype ιe] [DecidableEq ιe] [Fintype ιd]
    [DecidableEq ιd] (D : Matrix (ιe ⊕ ιd) (ιe ⊕ ιd) ℂ) (h0 : D.PosSemidef)
    (h1 : (1 - D).PosSemidef) :
    ∃ (X : Type) (_ : Fintype X) (_ : DecidableEq X) (S : CARSystem (ιe ⊕ ιd) (Matrix X X ℂ))
      (ρ : State (Matrix X X ℂ)), S.ph.gamma ρ = D := by
  obtain ⟨X, i1, i2, T, ρ, h⟩ := covariance_realized D h0 h1
  exact ⟨X, i1, i2, T.ph, ρ, by rw [gamma_ph_ph, h]⟩

end realize

end FNE.CAR.CARSystem
