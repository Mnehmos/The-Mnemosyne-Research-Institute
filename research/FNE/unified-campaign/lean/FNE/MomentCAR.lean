/-
# Paper III, Eq. (4) and the pair-mean estimate, proved from the CAR for any state

Modes are split into electrons `ιe` and positrons `ιd`, with one-particle energies `e i > 0`,
`f j > 0`. For any state ρ of any CAR system:

* `row_sum_le`, `col_sum_le` : Σⱼ |αᵢⱼ|² ≤ γᴱᵢᵢ and Σᵢ |αᵢⱼ|² ≤ γᴰⱼⱼ (the "test each row with a unit
  packet" step of §2), from `pair_posSemidef`.
* `dGamma_eq` : ⟨dΓ(w)⟩ = Σₖ wₖ γₖₖ for the diagonal one-body operator.
* `moment_ineq` : **Eq. (4)**, Σᵢⱼ (eᵢ + fⱼ)^s |αᵢⱼ|² ≤ 2^{s-1} ⟨dΓ(E^s)⟩ for s ≥ 1.
* `pair_mean_le` : |Σ Bᵢⱼ αᵢⱼ|² ≤ J_s · 2^{s-1} ⟨dΓ(E^s)⟩ with J_s = Σ |Bᵢⱼ|²/(eᵢ+fⱼ)^s,
  the finite-mode form of "the absolute pair mean is at most 2 √J_s ‖ω^{s/2} a‖".
-/
import FNE.PaperIVBridge
import Mathlib.Analysis.MeanInequalitiesPow

open scoped ComplexOrder BigOperators Matrix

noncomputable section

set_option linter.unusedSectionVars false

namespace FNE.CAR.CARSystem

variable {𝒜 : Type*} [Ring 𝒜] [StarRing 𝒜] [Algebra ℂ 𝒜] [StarModule ℂ 𝒜]
variable {ιe ιd : Type*} [Fintype ιe] [DecidableEq ιe] [Fintype ιd] [DecidableEq ιd]
variable (S : CARSystem (ιe ⊕ ιd) 𝒜) (ρ : State 𝒜)

/-- Row sums of |α|² are bounded by the electron occupations. -/
theorem row_sum_le (i : ιe) :
    ∑ j, Complex.normSq (S.alpha ρ i j) ≤ (S.gammaE ρ i i).re := by
  have h := (S.pair_posSemidef ρ).diag_nonneg (i := i)
  have h2 := (Complex.le_def.1 h).1
  simp only [Matrix.sub_apply, Matrix.mul_apply, Matrix.conjTranspose_apply, Complex.sub_re,
    Complex.zero_re, Complex.re_sum] at h2
  have e : ∀ j, (S.alpha ρ i j * star (S.alpha ρ i j)).re = Complex.normSq (S.alpha ρ i j) := by
    intro j; rw [Complex.star_def, Complex.mul_conj, Complex.ofReal_re]
  simp only [e] at h2
  linarith

/-- Column sums of |α|² are bounded by the positron occupations (species exchanged). -/
theorem col_sum_le (j : ιd) :
    ∑ i, Complex.normSq (S.alpha ρ i j) ≤ (S.gammaD ρ j j).re := by
  have h := (S.swap).row_sum_le ρ j
  rw [swap_alpha, swap_gammaE] at h
  simpa [Matrix.neg_apply, Matrix.transpose_apply, Complex.normSq_neg] using h

/-- Diagonal of γ in the two species. -/
lemma gamma_inl (i : ιe) : S.gamma ρ (.inl i) (.inl i) = S.gammaE ρ i i := rfl
lemma gamma_inr (j : ιd) : S.gamma ρ (.inr j) (.inr j) = S.gammaD ρ j j := rfl

/-- ⟨dΓ(w)⟩ = Σₖ wₖ γₖₖ for the diagonal one-body operator Σ wₖ cₖ†cₖ. -/
theorem dGamma_eq {ι : Type*} [Fintype ι] [DecidableEq ι] (T : CARSystem ι 𝒜) (w : ι → ℝ) :
    ρ.ω (T.oneBody (Matrix.diagonal fun k => (w k : ℂ))) = ∑ k, (w k : ℂ) * T.gamma ρ k k := by
  unfold oneBody
  simp only [Matrix.diagonal_apply, ite_smul, zero_smul, Finset.sum_ite_eq, Finset.mem_univ,
    ite_true, map_sum, map_smul, smul_eq_mul]
  rfl

/-- The energy-moment one-body operator dΓ(E^s) on both species. -/
def dGammaPow (e : ιe → ℝ) (f : ιd → ℝ) (s : ℝ) : 𝒜 :=
  S.oneBody (Matrix.diagonal fun k => ((Sum.elim (fun i => e i ^ s) (fun j => f j ^ s) k : ℝ) : ℂ))

lemma dGammaPow_re (e : ιe → ℝ) (f : ιd → ℝ) (s : ℝ) :
    (ρ.ω (S.dGammaPow e f s)).re
      = ∑ i, e i ^ s * (S.gammaE ρ i i).re + ∑ j, f j ^ s * (S.gammaD ρ j j).re := by
  rw [dGammaPow, dGamma_eq, Fintype.sum_sum_type, Complex.add_re, Complex.re_sum, Complex.re_sum]
  simp only [Sum.elim_inl, Sum.elim_inr, Complex.re_ofReal_mul, gamma_inl, gamma_inr]

/-- **Eq. (4)** (finite modes, any state): Σᵢⱼ (eᵢ+fⱼ)^s |αᵢⱼ|² ≤ 2^{s-1} ⟨dΓ(E^s)⟩, s ≥ 1. -/
theorem moment_ineq (e : ιe → ℝ) (f : ιd → ℝ) (he : ∀ i, 0 ≤ e i) (hf : ∀ j, 0 ≤ f j)
    {s : ℝ} (hs : 1 ≤ s) :
    ∑ i, ∑ j, (e i + f j) ^ s * Complex.normSq (S.alpha ρ i j)
      ≤ 2 ^ (s - 1) * (ρ.ω (S.dGammaPow e f s)).re := by
  rw [dGammaPow_re]
  have conv : ∀ i j, (e i + f j) ^ s ≤ 2 ^ (s - 1) * (e i ^ s + f j ^ s) := by
    intro i j
    have h := NNReal.rpow_add_le_mul_rpow_add_rpow ⟨e i, he i⟩ ⟨f j, hf j⟩ hs
    have h' := (NNReal.coe_le_coe.2 h)
    simp only [NNReal.coe_rpow, NNReal.coe_add, NNReal.coe_mul, NNReal.coe_ofNat] at h'
    exact h'
  have hn : ∀ i j, 0 ≤ Complex.normSq (S.alpha ρ i j) := fun i j => Complex.normSq_nonneg _
  calc ∑ i, ∑ j, (e i + f j) ^ s * Complex.normSq (S.alpha ρ i j)
      ≤ ∑ i, ∑ j, 2 ^ (s - 1) * (e i ^ s + f j ^ s) * Complex.normSq (S.alpha ρ i j) :=
        Finset.sum_le_sum fun i _ => Finset.sum_le_sum fun j _ =>
          mul_le_mul_of_nonneg_right (conv i j) (hn i j)
    _ = 2 ^ (s - 1) * (∑ i, e i ^ s * ∑ j, Complex.normSq (S.alpha ρ i j)
          + ∑ j, f j ^ s * ∑ i, Complex.normSq (S.alpha ρ i j)) := by
        simp only [Finset.mul_sum, mul_add, add_mul, Finset.sum_add_distrib]
        congr 1
        · refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_; ring
        · rw [Finset.sum_comm]
          refine Finset.sum_congr rfl fun j _ => Finset.sum_congr rfl fun i _ => ?_; ring
    _ ≤ 2 ^ (s - 1) * (∑ i, e i ^ s * (S.gammaE ρ i i).re + ∑ j, f j ^ s * (S.gammaD ρ j j).re) := by
        gcongr with i _ j _
        · exact Real.rpow_nonneg (he i) s
        · exact S.row_sum_le ρ i
        · exact Real.rpow_nonneg (hf j) s
        · exact S.col_sum_le ρ j

/-- **Pair-mean estimate** (any state): |Σ Bᵢⱼ αᵢⱼ|² ≤ J_s · 2^{s-1} ⟨dΓ(E^s)⟩,
J_s = Σ |Bᵢⱼ|²/(eᵢ+fⱼ)^s, for positive energies and s ≥ 1. -/
theorem pair_mean_le (e : ιe → ℝ) (f : ιd → ℝ) (he : ∀ i, 0 < e i) (hf : ∀ j, 0 < f j)
    {s : ℝ} (hs : 1 ≤ s) (B : Matrix ιe ιd ℂ) :
    ‖∑ i, ∑ j, B i j * S.alpha ρ i j‖ ^ 2
      ≤ (∑ i, ∑ j, Complex.normSq (B i j) / (e i + f j) ^ s)
        * (2 ^ (s - 1) * (ρ.ω (S.dGammaPow e f s)).re) := by
  set w : ιe → ιd → ℝ := fun i j => (e i + f j) ^ s with hw
  have wpos : ∀ i j, 0 < w i j := fun i j => Real.rpow_pos_of_pos (add_pos (he i) (hf j)) s
  -- Cauchy–Schwarz on the product index
  have cs : (∑ p : ιe × ιd, ‖B p.1 p.2‖ * ‖S.alpha ρ p.1 p.2‖) ^ 2
      ≤ (∑ p : ιe × ιd, (‖B p.1 p.2‖ / Real.sqrt (w p.1 p.2)) ^ 2)
        * ∑ p : ιe × ιd, (Real.sqrt (w p.1 p.2) * ‖S.alpha ρ p.1 p.2‖) ^ 2 := by
    have := Finset.sum_mul_sq_le_sq_mul_sq (Finset.univ : Finset (ιe × ιd))
      (fun p => ‖B p.1 p.2‖ / Real.sqrt (w p.1 p.2)) (fun p => Real.sqrt (w p.1 p.2) * ‖S.alpha ρ p.1 p.2‖)
    convert this using 3 with p _
    have : Real.sqrt (w p.1 p.2) ≠ 0 := (Real.sqrt_pos.2 (wpos _ _)).ne'
    field_simp
  have t1 : ∀ p : ιe × ιd, (‖B p.1 p.2‖ / Real.sqrt (w p.1 p.2)) ^ 2
      = Complex.normSq (B p.1 p.2) / w p.1 p.2 := by
    intro p
    rw [div_pow, Real.sq_sqrt (wpos _ _).le, Complex.sq_norm]
  have t2 : ∀ p : ιe × ιd, (Real.sqrt (w p.1 p.2) * ‖S.alpha ρ p.1 p.2‖) ^ 2
      = w p.1 p.2 * Complex.normSq (S.alpha ρ p.1 p.2) := by
    intro p
    rw [mul_pow, Real.sq_sqrt (wpos _ _).le, Complex.sq_norm]
  simp only [t1, t2] at cs
  rw [← Finset.univ_product_univ, Finset.sum_product, Finset.sum_product,
    Finset.sum_product] at cs
  have tri : ‖∑ i, ∑ j, B i j * S.alpha ρ i j‖ ≤ ∑ i, ∑ j, ‖B i j‖ * ‖S.alpha ρ i j‖ := by
    refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun i _ => ?_)
    refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun j _ => ?_)
    rw [norm_mul]
  have h0 : 0 ≤ ‖∑ i, ∑ j, B i j * S.alpha ρ i j‖ := norm_nonneg _
  calc ‖∑ i, ∑ j, B i j * S.alpha ρ i j‖ ^ 2
      ≤ (∑ i, ∑ j, ‖B i j‖ * ‖S.alpha ρ i j‖) ^ 2 := pow_le_pow_left₀ h0 tri 2
    _ ≤ _ := cs
    _ ≤ _ := by
        gcongr
        · exact Finset.sum_nonneg fun i _ => Finset.sum_nonneg fun j _ =>
            div_nonneg (Complex.normSq_nonneg _) (wpos i j).le
        · exact S.moment_ineq ρ e f (fun i => (he i).le) (fun j => (hf j).le) hs

end FNE.CAR.CARSystem
