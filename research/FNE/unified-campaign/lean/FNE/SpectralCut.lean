import Mathlib.Analysis.Matrix.Spectrum

/-!
# Spectral cuts of a Hermitian matrix (S046)

Groundwork for the Paper IV Theorem 3 Slater one-row claim. For a Hermitian H
on a finite index type we define eigen-coefficients `co`, the spectral cut
`cut S ψ` (keep eigencomponents with eigenvalue in S), and prove:

* `parseval`, `nsq_eq`, `nsq_split`, `nsq_cut_le`: norm bookkeeping;
* `markov`: for H ≥ 0, t ‖1_{H>t} ψ‖² ≤ ⟨ψ, Hψ⟩;
* `selection`, `co_Y_cut`: if H Y = Y H - sY then Y shifts energy by -s;
* `cut_Y_cut`: Y cannot carry H > b into H ≤ a when a + s ≤ b;
* `Y_cut_eq_zero`: if Yψ = 0 then Y kills every spectral cut of ψ.
-/

open scoped BigOperators ComplexOrder
open Matrix

namespace FNE.Spectral

variable {X : Type*} [Fintype X] [DecidableEq X] {H : Matrix X X ℂ} (hH : H.IsHermitian)

/-- Eigenvectors of H as plain vectors. -/
noncomputable def ev (i : X) : X → ℂ := ⇑(hH.eigenvectorBasis i)

/-- Coefficient of ψ along the i-th eigenvector. -/
noncomputable def co (ψ : X → ℂ) (i : X) : ℂ := star (ev hH i) ⬝ᵥ ψ

lemma ev_on (i j : X) : star (ev hH i) ⬝ᵥ ev hH j = if i = j then 1 else 0 := by
  have h := (orthonormal_iff_ite.1 hH.eigenvectorBasis.orthonormal) i j
  rw [EuclideanSpace.inner_eq_star_dotProduct] at h
  rw [← h, dotProduct_comm]; rfl

lemma expand (ψ : X → ℂ) : ψ = ∑ i, co hH ψ i • ev hH i := by
  have h := hH.eigenvectorBasis.sum_repr' (WithLp.toLp 2 ψ)
  have h2 := congrArg (fun z : EuclideanSpace ℂ X => (z : X → ℂ)) h
  simp only at h2
  conv_lhs => rw [← h2]
  ext x
  rw [WithLp.ofLp_sum]
  simp only [Finset.sum_apply, WithLp.ofLp_smul, Pi.smul_apply, smul_eq_mul, co, ev]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [EuclideanSpace.inner_eq_star_dotProduct, dotProduct_comm]

lemma co_ext {φ ψ : X → ℂ} (h : ∀ i, co hH φ i = co hH ψ i) : φ = ψ := by
  rw [expand hH φ, expand hH ψ]; simp only [h]

lemma co_add (φ ψ : X → ℂ) (i : X) : co hH (φ + ψ) i = co hH φ i + co hH ψ i := by
  simp [co, dotProduct_add]
lemma co_smul (c : ℂ) (ψ : X → ℂ) (i : X) : co hH (c • ψ) i = c * co hH ψ i := by
  simp [co, dotProduct_smul]
lemma co_sum {ι : Type*} (s : Finset ι) (f : ι → X → ℂ) (i : X) :
    co hH (∑ k ∈ s, f k) i = ∑ k ∈ s, co hH (f k) i := by
  simp [co, dotProduct_sum]
lemma co_ev (i j : X) : co hH (ev hH j) i = if i = j then 1 else 0 := ev_on hH i j
lemma co_zero (i : X) : co hH 0 i = 0 := by simp [co]

lemma co_expand (c : X → ℂ) (j : X) : co hH (∑ i, c i • ev hH i) j = c j := by
  rw [co_sum]; simp only [co_smul, co_ev, mul_ite, mul_one, mul_zero]
  rw [Finset.sum_ite_eq]; simp

/-- Parseval. -/
lemma parseval (ψ : X → ℂ) : star ψ ⬝ᵥ ψ = ∑ i, star (co hH ψ i) * co hH ψ i := by
  nth_rewrite 1 [expand hH ψ]
  rw [star_sum, sum_dotProduct]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [star_smul, smul_dotProduct, smul_eq_mul]
  rfl

lemma H_ev (i : X) : H *ᵥ ev hH i = (hH.eigenvalues i : ℂ) • ev hH i := by
  simp only [ev]; rw [hH.mulVec_eigenvectorBasis]; ext x; simp [Complex.real_smul]

lemma ev_vecMul (i : X) : star (ev hH i) ᵥ* H = (hH.eigenvalues i : ℂ) • star (ev hH i) := by
  have h : star (H *ᵥ ev hH i) = star (ev hH i) ᵥ* Hᴴ := star_mulVec _ _
  rw [hH.eq, H_ev, star_smul, Complex.star_def, Complex.conj_ofReal] at h
  exact h.symm

lemma co_H (ψ : X → ℂ) (i : X) : co hH (H *ᵥ ψ) i = (hH.eigenvalues i : ℂ) * co hH ψ i := by
  simp only [co]; rw [dotProduct_mulVec, ev_vecMul, smul_dotProduct, smul_eq_mul]

/-- Mean energy in the eigenbasis. -/
lemma energy (ψ : X → ℂ) :
    star ψ ⬝ᵥ (H *ᵥ ψ) = ∑ i, (hH.eigenvalues i : ℂ) * (star (co hH ψ i) * co hH ψ i) := by
  nth_rewrite 1 [expand hH ψ]
  rw [star_sum, sum_dotProduct]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [star_smul, smul_dotProduct, smul_eq_mul]
  change star (co hH ψ i) * co hH (H *ᵥ ψ) i = _
  rw [co_H]; ring


section cut

open Classical

/-- Spectral cut: keep the eigencomponents with eigenvalue in S. -/
noncomputable def cut (S : Set ℝ) (ψ : X → ℂ) : X → ℂ :=
  ∑ i, (if hH.eigenvalues i ∈ S then co hH ψ i else 0) • ev hH i

lemma co_cut (S : Set ℝ) (ψ : X → ℂ) (j : X) :
    co hH (cut hH S ψ) j = if hH.eigenvalues j ∈ S then co hH ψ j else 0 := by
  rw [cut, co_expand]

lemma cut_add (S : Set ℝ) (φ ψ : X → ℂ) : cut hH S (φ + ψ) = cut hH S φ + cut hH S ψ :=
  co_ext hH fun j => by rw [co_add, co_cut, co_cut, co_cut, co_add]; split_ifs <;> simp

lemma cut_smul (S : Set ℝ) (c : ℂ) (ψ : X → ℂ) : cut hH S (c • ψ) = c • cut hH S ψ :=
  co_ext hH fun j => by rw [co_smul, co_cut, co_cut, co_smul]; split_ifs <;> simp

lemma cut_sum {ι : Type*} (t : Finset ι) (S : Set ℝ) (f : ι → X → ℂ) :
    cut hH S (∑ k ∈ t, f k) = ∑ k ∈ t, cut hH S (f k) :=
  co_ext hH fun j => by
    rw [co_sum, co_cut, co_sum]; simp only [co_cut]
    split_ifs <;> simp

lemma cut_zero (S : Set ℝ) : cut hH S 0 = 0 :=
  co_ext hH fun j => by rw [co_cut, co_zero]; split_ifs <;> rfl

lemma cut_compl (S : Set ℝ) (ψ : X → ℂ) : cut hH S ψ + cut hH Sᶜ ψ = ψ :=
  co_ext hH fun j => by
    rw [co_add, co_cut, co_cut]; by_cases h : hH.eigenvalues j ∈ S <;> simp [h]

/-- Squared norm. -/
noncomputable def nsq (ψ : X → ℂ) : ℝ := (star ψ ⬝ᵥ ψ).re

lemma nsq_eq (ψ : X → ℂ) : nsq ψ = ∑ i, Complex.normSq (co hH ψ i) := by
  rw [nsq, parseval hH, Complex.re_sum]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [mul_comm, Complex.star_def, Complex.mul_conj, Complex.ofReal_re]

lemma nsq_cut (S : Set ℝ) (ψ : X → ℂ) :
    nsq (cut hH S ψ) = ∑ i, if hH.eigenvalues i ∈ S then Complex.normSq (co hH ψ i) else 0 := by
  rw [nsq_eq hH]; refine Finset.sum_congr rfl fun i _ => ?_
  rw [co_cut]; split_ifs <;> simp

lemma nsq_cut_le (S : Set ℝ) (ψ : X → ℂ) : nsq (cut hH S ψ) ≤ nsq ψ := by
  rw [nsq_cut, nsq_eq hH]
  refine Finset.sum_le_sum fun i _ => ?_
  split_ifs <;> simp [Complex.normSq_nonneg]

lemma nsq_split (S : Set ℝ) (ψ : X → ℂ) : nsq ψ = nsq (cut hH S ψ) + nsq (cut hH Sᶜ ψ) := by
  rw [nsq_cut, nsq_cut, nsq_eq hH, ← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun i _ => ?_
  by_cases h : hH.eigenvalues i ∈ S <;> simp [h]

include hH in
lemma nsq_nonneg (ψ : X → ℂ) : 0 ≤ nsq ψ := by
  rw [nsq_eq hH]; exact Finset.sum_nonneg fun i _ => Complex.normSq_nonneg _

/-- **Markov on the spectral cut.** With H ≥ 0, t ‖1_{H>t} ψ‖² ≤ ⟨ψ, Hψ⟩. -/
theorem markov (hpos : ∀ i, 0 ≤ hH.eigenvalues i) (t : ℝ) (ψ : X → ℂ) :
    t * nsq (cut hH (Set.Ioi t) ψ) ≤ (star ψ ⬝ᵥ (H *ᵥ ψ)).re := by
  rw [nsq_cut, energy hH, Complex.re_sum, Finset.mul_sum]
  refine Finset.sum_le_sum fun i _ => ?_
  have e : ((hH.eigenvalues i : ℂ) * (star (co hH ψ i) * co hH ψ i)).re
      = hH.eigenvalues i * Complex.normSq (co hH ψ i) := by
    rw [Complex.re_ofReal_mul, mul_comm (star _), Complex.star_def, Complex.mul_conj,
      Complex.ofReal_re]
  rw [e]
  have hn := Complex.normSq_nonneg (co hH ψ i)
  split_ifs with h
  · exact mul_le_mul_of_nonneg_right (le_of_lt (Set.mem_Ioi.1 h)) hn
  · simpa using mul_nonneg (hpos i) hn

/-- **Selection rule.** If H Y = Y H - sY, then ⟨eⱼ, Y eᵢ⟩ ≠ 0 forces λⱼ = λᵢ - s. -/
lemma selection {Y : Matrix X X ℂ} {s : ℝ} (hY : H * Y = Y * H - (s : ℂ) • Y) (i j : X) :
    ((hH.eigenvalues j : ℂ) - (hH.eigenvalues i - s)) * co hH (Y *ᵥ ev hH i) j = 0 := by
  have h1 : co hH ((H * Y) *ᵥ ev hH i) j = hH.eigenvalues j * co hH (Y *ᵥ ev hH i) j := by
    rw [← mulVec_mulVec, co_H]
  have h2 : co hH ((Y * H - (s : ℂ) • Y) *ᵥ ev hH i) j
      = (hH.eigenvalues i - s) * co hH (Y *ᵥ ev hH i) j := by
    rw [sub_mulVec, ← mulVec_mulVec, H_ev, mulVec_smul, Matrix.smul_mulVec]
    simp only [co, dotProduct_sub, dotProduct_smul, smul_eq_mul]
    push_cast; ring
  rw [hY] at h1
  rw [h1] at h2
  linear_combination h2

/-- The coefficient of Y(1_S ψ) at j is that of Yψ when λⱼ + s ∈ S, and zero otherwise. -/
theorem co_Y_cut {Y : Matrix X X ℂ} {s : ℝ} (hY : H * Y = Y * H - (s : ℂ) • Y) (S : Set ℝ)
    (ψ : X → ℂ) (j : X) :
    co hH (Y *ᵥ cut hH S ψ) j = if hH.eigenvalues j + s ∈ S then co hH (Y *ᵥ ψ) j else 0 := by
  have hexp : ∀ φ : X → ℂ, co hH (Y *ᵥ φ) j = ∑ i, co hH φ i * co hH (Y *ᵥ ev hH i) j := by
    intro φ
    conv_lhs => rw [expand hH φ]
    rw [mulVec_sum, co_sum]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [mulVec_smul, co_smul]
  rw [hexp, hexp]
  simp only [co_cut]
  by_cases hS : hH.eigenvalues j + s ∈ S
  · rw [if_pos hS]
    refine Finset.sum_congr rfl fun i _ => ?_
    by_cases h0 : co hH (Y *ᵥ ev hH i) j = 0
    · simp [h0]
    · have := selection hH hY i j
      have hl : hH.eigenvalues i = hH.eigenvalues j + s := by
        have h' := (mul_eq_zero.1 this).resolve_right h0
        have : ((hH.eigenvalues j - (hH.eigenvalues i - s) : ℝ) : ℂ) = 0 := by push_cast; exact h'
        have := Complex.ofReal_eq_zero.1 this
        linarith
      rw [if_pos (by rw [hl]; exact hS)]
  · rw [if_neg hS]
    refine Finset.sum_eq_zero fun i _ => ?_
    by_cases h0 : co hH (Y *ᵥ ev hH i) j = 0
    · simp [h0]
    · have := selection hH hY i j
      have hl : hH.eigenvalues i = hH.eigenvalues j + s := by
        have h' := (mul_eq_zero.1 this).resolve_right h0
        have : ((hH.eigenvalues j - (hH.eigenvalues i - s) : ℝ) : ℂ) = 0 := by push_cast; exact h'
        have := Complex.ofReal_eq_zero.1 this
        linarith
      rw [if_neg (by rw [hl]; exact hS)]; simp

/-- An energy-lowering step by s ≤ b - a cannot carry H > b into H ≤ a. -/
theorem cut_Y_cut {Y : Matrix X X ℂ} {s : ℝ} (hY : H * Y = Y * H - (s : ℂ) • Y) (a b : ℝ)
    (hab : a + s ≤ b) (ψ : X → ℂ) :
    cut hH (Set.Iic a) (Y *ᵥ cut hH (Set.Ioi b) ψ) = 0 :=
  co_ext hH fun j => by
    rw [co_cut, co_Y_cut hH hY, co_zero]
    by_cases h1 : hH.eigenvalues j ∈ Set.Iic a
    · rw [if_pos h1, if_neg]
      simp only [Set.mem_Ioi, not_lt]; simp only [Set.mem_Iic] at h1; linarith
    · rw [if_neg h1]

/-- If Yψ = 0 then Y kills every spectral cut of ψ. -/
theorem Y_cut_eq_zero {Y : Matrix X X ℂ} {s : ℝ} (hY : H * Y = Y * H - (s : ℂ) • Y) {ψ : X → ℂ}
    (hψ : Y *ᵥ ψ = 0) (S : Set ℝ) : Y *ᵥ cut hH S ψ = 0 :=
  co_ext hH fun j => by
    rw [co_Y_cut hH hY, hψ]; simp [co_zero]

end cut

end FNE.Spectral
