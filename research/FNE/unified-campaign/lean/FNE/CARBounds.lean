/-
# CAR bounds in matrix form (Paper IV, Theorem 2 inputs)

For any state of any CAR system (no quasi-free or Gaussian assumption):
* `gamma_posSemidef`     : 0 ≤ γ, with γᵢⱼ = ⟨cⱼ† cᵢ⟩.
* `one_sub_gamma_posSemidef` : γ ≤ I.
* `pair_posSemidef`      : R(a) = α αᴴ ≤ γ, where electron modes are `Sum.inl`, positron modes
  `Sum.inr`, and αᵢⱼ = ⟨d_j c_i⟩ is the pair amplitude.
-/
import FNE.CAR

open scoped ComplexOrder BigOperators Matrix

noncomputable section

namespace FNE.CAR

variable {𝒜 : Type*} [Ring 𝒜] [StarRing 𝒜] [Algebra ℂ 𝒜] [StarModule ℂ 𝒜]

namespace CARSystem

section General
variable {ι : Type*} [Fintype ι] [DecidableEq ι] (S : CARSystem ι 𝒜) (ρ : State 𝒜)

/-- One-body density matrix γᵢⱼ = ⟨cⱼ† cᵢ⟩. -/
def gamma : Matrix ι ι ℂ := fun i j => ρ.ω (star (S.c j) * S.c i)

lemma gamma_form (x : ι → ℂ) : star x ⬝ᵥ (S.gamma ρ *ᵥ x) = ρ.ω (S.ad x * S.a x) := by
  rw [S.ad_eq]; unfold a
  simp only [dotProduct, Matrix.mulVec, gamma, Finset.sum_mul, Finset.mul_sum,
    smul_mul_smul_comm, map_sum, map_smul, smul_eq_mul, Pi.star_apply]
  refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
  ring

lemma gamma_isHermitian : (S.gamma ρ).IsHermitian := by
  ext i j
  simp only [Matrix.conjTranspose_apply, gamma]
  rw [← ρ.map_star, star_mul, star_star]

/-- 0 ≤ γ. -/
theorem gamma_posSemidef : (S.gamma ρ).PosSemidef := by
  refine Matrix.PosSemidef.of_dotProduct_mulVec_nonneg (S.gamma_isHermitian ρ) fun x => ?_
  rw [S.gamma_form]
  have := ρ.pos (S.a x); simpa [ad] using this

/-- γ ≤ I. -/
theorem one_sub_gamma_posSemidef : (1 - S.gamma ρ).PosSemidef := by
  refine Matrix.PosSemidef.of_dotProduct_mulVec_nonneg
    (Matrix.isHermitian_one.sub (S.gamma_isHermitian ρ)) fun x => ?_
  rw [Matrix.sub_mulVec, dotProduct_sub, Matrix.one_mulVec, S.gamma_form]
  have h1 : star x ⬝ᵥ x = ip x x := rfl
  have h2 : ρ.ω (S.a x * S.ad x) = ip x x - ρ.ω (S.ad x * S.a x) := by
    rw [S.a_ad_eq, map_sub, map_smul, ρ.map_one, smul_eq_mul, mul_one]
  rw [h1, ← h2]
  have := ρ.pos (S.ad x); rwa [S.star_ad] at this

end General

section Pair
variable {ιe ιd : Type*} [Fintype ιe] [DecidableEq ιe] [Fintype ιd] [DecidableEq ιd]
variable (S : CARSystem (ιe ⊕ ιd) 𝒜) (ρ : State 𝒜)

/-- Electron block of γ. -/
def gammaE : Matrix ιe ιe ℂ := fun i j => ρ.ω (star (S.c (.inl j)) * S.c (.inl i))

/-- Pair amplitude αᵢⱼ = ⟨d_j c_i⟩. -/
def alpha : Matrix ιe ιd ℂ := fun i j => ρ.ω (S.c (.inr j) * S.c (.inl i))

lemma gammaE_eq : S.gammaE ρ = (S.gamma ρ).submatrix Sum.inl Sum.inl := rfl

lemma a_elim_inl (x : ιe → ℂ) :
    S.a (Sum.elim x 0) = ∑ i, star (x i) • S.c (.inl i) := by
  simp [a, Fintype.sum_sum_type]

lemma a_elim_inr (y : ιd → ℂ) :
    S.a (Sum.elim 0 (star y)) = ∑ j, y j • S.c (.inr j) := by
  simp [a, Fintype.sum_sum_type]

lemma gammaE_form (x : ιe → ℂ) :
    star x ⬝ᵥ (S.gammaE ρ *ᵥ x) = ρ.ω (S.ad (Sum.elim x 0) * S.a (Sum.elim x 0)) := by
  rw [← S.gamma_form]
  simp [gammaE, gamma, dotProduct, Matrix.mulVec, Fintype.sum_sum_type]

lemma alpha_form (x : ιe → ℂ) :
    ρ.ω (S.a (Sum.elim 0 (star ((S.alpha ρ)ᴴ *ᵥ x))) * S.a (Sum.elim x 0))
      = star ((S.alpha ρ)ᴴ *ᵥ x) ⬝ᵥ ((S.alpha ρ)ᴴ *ᵥ x) := by
  rw [S.a_elim_inr, S.a_elim_inl]
  simp only [Finset.sum_mul, Finset.mul_sum, smul_mul_smul_comm, map_sum, map_smul,
    smul_eq_mul, dotProduct, Matrix.mulVec, Matrix.conjTranspose_apply, alpha, Pi.star_apply,
    star_sum, star_mul', star_star]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun j _ => ?_
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun k _ => ?_
  ring

lemma nsq_elim (y : ιd → ℂ) : nsq (ι := ιe ⊕ ιd) (Sum.elim (0 : ιe → ℂ) (star y)) = (star y ⬝ᵥ y).re := by
  simp [nsq, ip, dotProduct, Fintype.sum_sum_type, mul_comm]

/-- **R(a) ≤ γ** (pair bound) in the Loewner order, any state. -/
theorem pair_posSemidef : (S.gammaE ρ - S.alpha ρ * (S.alpha ρ)ᴴ).PosSemidef := by
  have hH : (S.gammaE ρ).IsHermitian := by
    rw [gammaE_eq]; exact (S.gamma_isHermitian ρ).submatrix _
  refine Matrix.PosSemidef.of_dotProduct_mulVec_nonneg
    (hH.sub (Matrix.isHermitian_mul_conjTranspose_self _)) fun x => ?_
  set y := (S.alpha ρ)ᴴ *ᵥ x
  set F : ιe ⊕ ιd → ℂ := Sum.elim x 0
  set G : ιe ⊕ ιd → ℂ := Sum.elim 0 (star y)
  have hq : star x ⬝ᵥ ((S.alpha ρ * (S.alpha ρ)ᴴ) *ᵥ x) = star y ⬝ᵥ y := by
    rw [← Matrix.mulVec_mulVec, Matrix.dotProduct_mulVec]
    simp only [y, Matrix.star_mulVec, Matrix.conjTranspose_conjTranspose]
  rw [Matrix.sub_mulVec, dotProduct_sub, hq, S.gammaE_form]
  -- n := ‖y‖², o := ⟨a†(F) a(F)⟩
  have hn : star y ⬝ᵥ y = ((star y ⬝ᵥ y).re : ℂ) := by
    apply Complex.ext <;> simp [dotProduct, Complex.mul_im, mul_comm]
  have ho : ρ.ω (S.ad F * S.a F) = (S.occ ρ F : ℂ) := by
    have h0 := ρ.pos (S.a F)
    change 0 ≤ ρ.ω (S.ad F * S.a F) at h0
    apply Complex.ext
    · simp [occ]
    · simp only [Complex.ofReal_im]; exact ((Complex.le_def.1 h0).2).symm
  have hp := S.pair_le ρ F G
  rw [S.alpha_form, nsq_elim, hn, Complex.norm_real, Real.norm_eq_abs, sq_abs] at hp
  set n := (star y ⬝ᵥ y).re
  simp only [Complex.ofReal_re] at hp
  have hn0 : 0 ≤ n := by
    simp only [n, dotProduct, Complex.re_sum]
    exact Finset.sum_nonneg fun j _ => by simp [Complex.mul_re]; nlinarith [sq_nonneg (y j).re, sq_nonneg (y j).im]
  have hnle : n ≤ S.occ ρ F := by
    rcases hn0.lt_or_eq with h | h
    · nlinarith
    · rw [← h]; exact S.occ_nonneg ρ F
  rw [hn, ho, ← Complex.ofReal_sub, Complex.zero_le_real]; linarith

end Pair

end CARSystem

end FNE.CAR
