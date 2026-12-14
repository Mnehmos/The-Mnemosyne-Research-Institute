/-
# Paper II, §5: the lower bound is attained

`ground_lower` gives ⟨T⟩ ≥ tr Aᵈ - tr S₋ in every state. Here the bound is reached: from a Fock
vacuum, flip particle and hole on the modes where S has negative eigenvalues (`flip`), rotate by the
eigenvector unitary (`rotate`), and read the electron/positron operators off the particle-hole
system. Then γ = P₋, the projector onto the negative eigenspace, and ⟨T⟩ = tr Aᵈ - tr S₋ exactly.
-/
import FNE.PaperIIGround
import FNE.Fock
import Mathlib.Analysis.Matrix.HermitianFunctionalCalculus

open scoped MatrixOrder ComplexOrder Matrix BigOperators

noncomputable section

set_option linter.unusedSectionVars false

namespace FNE.CAR.CARSystem

open Matrix

variable {𝒜 : Type*} [Ring 𝒜] [StarRing 𝒜] [Algebra ℂ 𝒜] [StarModule ℂ 𝒜]
variable {ι : Type*} [Fintype ι] [DecidableEq ι]

/-- Particle-hole flip on the modes where p holds. -/
def flip (T : CARSystem ι 𝒜) (p : ι → Prop) [DecidablePred p] : CARSystem ι 𝒜 where
  c k := if p k then star (T.c k) else T.c k
  car_mixed i j := by
    by_cases hi : p i <;> by_cases hj : p j <;> simp only [hi, hj, ite_true, ite_false, star_star]
    · rw [add_comm, T.car_mixed j i]
      by_cases h : i = j
      · subst h; simp
      · simp [h, Ne.symm h]
    · have h : i ≠ j := fun h => hj (h ▸ hi)
      rw [if_neg h, ← star_mul, ← star_mul, ← star_add, add_comm, T.car_aa, star_zero]
    · have h : i ≠ j := fun h => hi (h ▸ hj)
      rw [if_neg h, T.car_aa]
    · exact T.car_mixed i j
  car_aa i j := by
    by_cases hi : p i <;> by_cases hj : p j <;> simp only [hi, hj, ite_true, ite_false]
    · rw [← star_mul, ← star_mul, ← star_add, add_comm, T.car_aa, star_zero]
    · have h : j ≠ i := fun h => hj (h ▸ hi)
      rw [add_comm, T.car_mixed j i, if_neg h]
    · have h : i ≠ j := fun h => hi (h ▸ hj)
      rw [T.car_mixed i j, if_neg h]
    · exact T.car_aa i j

/-- Unitary rotation of the modes: c'ᵢ = Σₖ Uᵢₖ cₖ. -/
def rotate (T : CARSystem ι 𝒜) (U : Matrix ι ι ℂ) (hU : U * Uᴴ = 1) : CARSystem ι 𝒜 where
  c i := ∑ k, U i k • T.c k
  car_mixed i j := by
    simp only [star_sum, star_smul, Finset.sum_mul, Finset.mul_sum, smul_mul_smul_comm]
    conv_lhs => arg 2; rw [Finset.sum_comm]
    rw [← Finset.sum_add_distrib]
    simp_rw [← Finset.sum_add_distrib]
    have e : ∀ x y, (U i y * star (U j x)) • (T.c y * star (T.c x))
        + (star (U j x) * U i y) • (star (T.c x) * T.c y)
        = (if y = x then U i y * star (U j x) else 0) • (1 : 𝒜) := by
      intro x y
      rw [mul_comm (star (U j x)), ← smul_add, T.car_mixed]
      split_ifs <;> simp
    simp_rw [e, ite_smul, zero_smul, Finset.sum_ite_eq', Finset.mem_univ, ite_true]
    rw [← Finset.sum_smul]
    have := congrFun (congrFun hU i) j
    simp only [Matrix.mul_apply, conjTranspose_apply, Matrix.one_apply] at this
    rw [this]
    split_ifs <;> simp
  car_aa i j := by
    simp only [Finset.sum_mul, Finset.mul_sum, smul_mul_smul_comm]
    conv_lhs => arg 2; rw [Finset.sum_comm]
    rw [← Finset.sum_add_distrib]
    refine Finset.sum_eq_zero fun x _ => ?_
    rw [← Finset.sum_add_distrib]
    refine Finset.sum_eq_zero fun y _ => ?_
    rw [mul_comm (U j x), ← smul_add, T.car_aa, smul_zero]

variable (ρ : State 𝒜)

lemma gamma_rotate (T : CARSystem ι 𝒜) (U : Matrix ι ι ℂ) (hU : U * Uᴴ = 1) :
    (T.rotate U hU).gamma ρ = U * T.gamma ρ * Uᴴ := by
  ext i j
  simp only [gamma, rotate, star_sum, star_smul, Finset.sum_mul, Finset.mul_sum, smul_mul_smul_comm,
    map_sum, map_smul, smul_eq_mul, Matrix.mul_apply, conjTranspose_apply]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun k _ => Finset.sum_congr rfl fun l _ => ?_
  ring

lemma gamma_flip_vac (T : CARSystem ι 𝒜) {ρ₀ : State 𝒜} (hvac : T.IsVacuum ρ₀)
    (p : ι → Prop) [DecidablePred p] :
    (T.flip p).gamma ρ₀ = diagonal fun k => if p k then 1 else 0 := by
  ext k l
  simp only [gamma, flip, diagonal_apply]
  by_cases hk : p k <;> by_cases hl : p l <;> simp only [hk, hl, ite_true, ite_false, star_star]
  · have e : T.c l * star (T.c k) = (if l = k then 1 else 0) - star (T.c k) * T.c l := by
      rw [eq_sub_iff_add_eq, T.car_mixed]
    rw [e, map_sub, vac_c hvac, sub_zero]
    by_cases h : k = l
    · subst h; simp [ρ₀.map_one]
    · simp [h, Ne.symm h]
  · have h : k ≠ l := fun h => hl (h ▸ hk)
    rw [if_neg h, ← star_mul, ρ₀.map_star, vac_c hvac, star_zero]
  · have h : k ≠ l := fun h => hk (h ▸ hl)
    rw [if_neg h, vac_c hvac]
  · have h := vac_c hvac (star (T.c l)) k
    rw [h]; split_ifs <;> rfl

/-! ## The negative-eigenspace projector -/

section spectral

variable {n : Type*} [Fintype n] [DecidableEq n]

lemma trace_conj_unitary {U : Matrix n n ℂ} (hUU : Uᴴ * U = 1) (X : Matrix n n ℂ) :
    (U * X * Uᴴ).trace = X.trace := by
  rw [trace_mul_comm, ← mul_assoc, hUU, one_mul]

lemma conj_mul_conj {U : Matrix n n ℂ} (hUU : Uᴴ * U = 1) (X Y : Matrix n n ℂ) :
    U * X * Uᴴ * (U * Y * Uᴴ) = U * (X * Y) * Uᴴ := by
  simp only [mul_assoc]
  rw [← mul_assoc Uᴴ U, hUU, one_mul]

/-- tr(M P₋) = -tr M₋ for P₋ the projector onto the negative eigenspace. -/
lemma trace_negProj {M : Matrix n n ℂ} (hM : M.IsHermitian) :
    (M * ((hM.eigenvectorUnitary : Matrix n n ℂ)
        * diagonal (fun k => if hM.eigenvalues k < 0 then (1 : ℂ) else 0)
        * (hM.eigenvectorUnitary : Matrix n n ℂ)ᴴ)).trace = -(M⁻).trace := by
  set U := (hM.eigenvectorUnitary : Matrix n n ℂ) with hUdef
  have hUU : Uᴴ * U = 1 := by
    rw [← Matrix.star_eq_conjTranspose]
    exact Matrix.mem_unitaryGroup_iff'.1 hM.eigenvectorUnitary.2
  have hN : M⁻ = U * diagonal (RCLike.ofReal ∘ (fun x : ℝ => x⁻) ∘ hM.eigenvalues) * Uᴴ := by
    rw [CFC.negPart_def, cfcₙ_eq_cfc, hM.cfc_eq]
    simp [Matrix.IsHermitian.cfc, Unitary.conjStarAlgAut_apply, U, Matrix.star_eq_conjTranspose]
  have hM' : M = U * diagonal (RCLike.ofReal ∘ hM.eigenvalues) * Uᴴ := by
    conv_lhs => rw [hM.spectral_theorem]
    simp [Unitary.conjStarAlgAut_apply, U, Matrix.star_eq_conjTranspose]
  set D := diagonal (fun k => if hM.eigenvalues k < 0 then (1 : ℂ) else 0) with hD
  set ev := hM.eigenvalues with hev
  clear_value U D ev
  rw [hN, hM', conj_mul_conj hUU, trace_conj_unitary hUU, trace_conj_unitary hUU, hD, diagonal_mul_diagonal, trace_diagonal,
    trace_diagonal, ← Finset.sum_neg_distrib]
  refine Finset.sum_congr rfl fun k _ => ?_
  simp only [Function.comp_apply]
  split_ifs with h
  · rw [negPart_eq_neg.2 h.le]; push_cast; ring
  · rw [negPart_eq_zero.2 (not_lt.1 h)]; simp

end spectral

section attain

variable {ιe ιd : Type*} [Fintype ιe] [DecidableEq ιe] [Fintype ιd] [DecidableEq ιd]

lemma gamma_ph_ph (C : CARSystem (ιe ⊕ ιd) 𝒜) : (C.ph).ph.gamma ρ = C.gamma ρ := by
  ext (i | j) (i' | j') <;> simp [gamma, ph]

/-- **Paper II §5, attainment**: some state of some CAR system reaches ⟨T⟩ = tr Aᵈ - tr S₋. -/
theorem ground_attained (Ae : Matrix ιe ιe ℂ) (Ad : Matrix ιd ιd ℂ) (B : Matrix ιe ιd ℂ)
    (hAe : Ae.IsHermitian) (hAd : Ad.IsHermitian) :
    ∃ (X : Type) (_ : Fintype X) (_ : DecidableEq X) (S : CARSystem (ιe ⊕ ιd) (Matrix X X ℂ))
      (ρ : State (Matrix X X ℂ)),
      ρ.ω (S.stress Ae Ad B) = Ad.trace - ((Sblock Ae Ad B)⁻).trace := by
  obtain ⟨X, _, _, R, ρ₀, hvac⟩ := FNE.Fock.fock_exists (ιe ⊕ ιd)
  have hM := Sblock_isHermitian Ae Ad B hAe hAd
  set U := (hM.eigenvectorUnitary : Matrix (ιe ⊕ ιd) (ιe ⊕ ιd) ℂ) with hUdef
  have hU : U * Uᴴ = 1 := by
    rw [← Matrix.star_eq_conjTranspose]
    exact Matrix.mem_unitaryGroup_iff.1 hM.eigenvectorUnitary.2
  let C := (R.flip fun k => hM.eigenvalues k < 0).rotate U hU
  refine ⟨X, inferInstance, inferInstance, C.ph, ρ₀, ?_⟩
  rw [stress_ph, map_add, oneBody_trace, map_smul, ρ₀.map_one, smul_eq_mul, mul_one,
    gamma_ph_ph, gamma_rotate, gamma_flip_vac _ hvac, trace_negProj hM]
  ring

/-- **Paper II §5**: the ground-state value. tr Aᵈ - tr S₋ is the exact minimum of ⟨T⟩ over all
states of all CAR systems: a lower bound for every state (`ground_lower`) that some state attains. -/
theorem ground_value (Ae : Matrix ιe ιe ℂ) (Ad : Matrix ιd ιd ℂ) (B : Matrix ιe ιd ℂ)
    (hAe : Ae.IsHermitian) (hAd : Ad.IsHermitian) :
    (∀ {𝒜 : Type*} [Ring 𝒜] [StarRing 𝒜] [Algebra ℂ 𝒜] [StarModule ℂ 𝒜]
        (S : CARSystem (ιe ⊕ ιd) 𝒜) (ρ : State 𝒜),
        Ad.trace.re - ((Sblock Ae Ad B)⁻).trace.re ≤ (ρ.ω (S.stress Ae Ad B)).re) ∧
    ∃ (X : Type) (_ : Fintype X) (_ : DecidableEq X) (S : CARSystem (ιe ⊕ ιd) (Matrix X X ℂ))
      (ρ : State (Matrix X X ℂ)),
      (ρ.ω (S.stress Ae Ad B)).re = Ad.trace.re - ((Sblock Ae Ad B)⁻).trace.re := by
  refine ⟨fun S ρ => S.ground_lower ρ Ae Ad B hAe hAd, ?_⟩
  obtain ⟨X, h1, h2, S, ρ, h⟩ := ground_attained Ae Ad B hAe hAd
  exact ⟨X, h1, h2, S, ρ, by rw [h, Complex.sub_re]⟩

end attain

end FNE.CAR.CARSystem
