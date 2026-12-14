import Mathlib.Analysis.Distribution.TemperateGrowth
import Mathlib.Analysis.Distribution.SchwartzSpace.Deriv
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.Calculus.ContDiff.Bounds

/-!
# The Gaussian as a Schwartz function (S038)

Mathlib has no Gaussian Schwartz map. `gaussS ha` is `x ↦ exp(-a‖x‖²)` on any real inner
product space, with decay from the Faa di Bruno bound (`norm_iteratedFDeriv_comp_le`): every
derivative is at most `n! exp(-a‖x‖²)` times a polynomial, and `poly_exp_bound` absorbs the
polynomial. The first and second line derivatives are computed in closed form (`d1`, `d2`).
-/

open Real MeasureTheory SchwartzMap Nat
open scoped ContDiff RealInnerProductSpace LineDeriv
noncomputable section

namespace FNE.Gauss

variable {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℝ H]

lemma norm_iteratedFDeriv_rexp (i : ℕ) (y : ℝ) :
    ‖iteratedFDeriv ℝ i Real.exp y‖ = Real.exp y := by
  rw [norm_iteratedFDeriv_eq_norm_iteratedDeriv, iteratedDeriv_eq_iterate, Real.iter_deriv_exp,
    Real.norm_eq_abs, abs_of_pos (Real.exp_pos y)]

lemma poly_exp_bound {a : ℝ} (ha : 0 < a) (j : ℕ) {t : ℝ} (ht : 0 ≤ t) :
    (1 + t) ^ (2 * j) * Real.exp (-a * t ^ 2) ≤ 2 ^ j * (j ! / a ^ j * Real.exp a) := by
  have h1 : (1 + t) ^ (2 * j) ≤ 2 ^ j * (1 + t ^ 2) ^ j := by
    rw [pow_mul, ← mul_pow]
    exact pow_le_pow_left₀ (by positivity) (by nlinarith [sq_nonneg (t - 1)]) j
  have h2 : (a * (1 + t ^ 2)) ^ j / j ! ≤ Real.exp (a * (1 + t ^ 2)) :=
    Real.pow_div_factorial_le_exp _ (by positivity) j
  have e1 : Real.exp (a * (1 + t ^ 2)) = Real.exp a * Real.exp (a * t ^ 2) := by
    rw [← Real.exp_add]; ring_nf
  have e2 : Real.exp (-a * t ^ 2) * Real.exp (a * t ^ 2) = 1 := by
    rw [← Real.exp_add]; simp
  rw [e1, mul_pow, div_le_iff₀ (by positivity)] at h2
  have h3 : (1 + t ^ 2) ^ j * Real.exp (-a * t ^ 2) ≤ j ! / a ^ j * Real.exp a := by
    rw [div_mul_eq_mul_div, le_div_iff₀ (by positivity)]
    calc (1 + t ^ 2) ^ j * Real.exp (-a * t ^ 2) * a ^ j
        = (a ^ j * (1 + t ^ 2) ^ j) * Real.exp (-a * t ^ 2) := by ring
      _ ≤ Real.exp a * Real.exp (a * t ^ 2) * j ! * Real.exp (-a * t ^ 2) := by gcongr
      _ = j ! * Real.exp a * (Real.exp (-a * t ^ 2) * Real.exp (a * t ^ 2)) := by ring
      _ = j ! * Real.exp a := by rw [e2, mul_one]
  calc (1 + t) ^ (2 * j) * Real.exp (-a * t ^ 2)
      ≤ 2 ^ j * (1 + t ^ 2) ^ j * Real.exp (-a * t ^ 2) := by gcongr
    _ = 2 ^ j * ((1 + t ^ 2) ^ j * Real.exp (-a * t ^ 2)) := by ring
    _ ≤ _ := by gcongr

/-- The Gaussian profile `x ↦ exp(-a‖x‖²)`, complex valued. -/
def gfun (a : ℝ) (x : H) : ℂ := ((Real.exp (-a * ‖x‖ ^ 2) : ℝ) : ℂ)

lemma gfun_eq (a : ℝ) :
    gfun (H := H) a = Complex.ofRealLI ∘ (Real.exp ∘ fun x : H => -a * ‖x‖ ^ 2) := rfl

lemma contDiff_inner_part (a : ℝ) : ContDiff ℝ ∞ (fun x : H => -a * ‖x‖ ^ 2) :=
  contDiff_const.mul (contDiff_norm_sq ℝ)

lemma contDiff_gfun (a : ℝ) : ContDiff ℝ ∞ (gfun (H := H) a) := by
  rw [gfun_eq]
  exact Complex.ofRealLI.contDiff.comp (Real.contDiff_exp.comp (contDiff_inner_part a))

lemma temperate_inner_part (a : ℝ) : (fun x : H => -a * ‖x‖ ^ 2).HasTemperateGrowth :=
  (Function.HasTemperateGrowth.const (-a)).mul (Function.hasTemperateGrowth_norm_sq H)

lemma decay_gfun {a : ℝ} (ha : 0 < a) (k n : ℕ) :
    ∃ C, ∀ x : H, ‖x‖ ^ k * ‖iteratedFDeriv ℝ n (gfun a) x‖ ≤ C := by
  obtain ⟨k1, C1, hC1, h1⟩ := (temperate_inner_part (H := H) a).norm_iteratedFDeriv_le_uniform n
  set j := k + k1 * n
  refine ⟨n ! * (1 + C1) ^ n * (2 ^ j * (j ! / a ^ j * Real.exp a)), fun x => ?_⟩
  have hx0 : 0 ≤ ‖x‖ := norm_nonneg x
  have hD1 : 1 ≤ (1 + C1) * (1 + ‖x‖) ^ k1 := by
    have : 1 ≤ (1 + ‖x‖) ^ k1 := one_le_pow₀ (by linarith)
    nlinarith
  have hcomp := norm_iteratedFDeriv_comp_le (n := n) (N := ∞) Real.contDiff_exp
    (contDiff_inner_part (H := H) a) (by exact_mod_cast le_top) x
    (C := Real.exp (-a * ‖x‖ ^ 2)) (D := (1 + C1) * (1 + ‖x‖) ^ k1)
    (fun i _ => (norm_iteratedFDeriv_rexp i _).le)
    (fun i hi1 hin => by
      calc ‖iteratedFDeriv ℝ i (fun x : H => -a * ‖x‖ ^ 2) x‖ ≤ C1 * (1 + ‖x‖) ^ k1 := h1 i hin x
        _ ≤ (1 + C1) * (1 + ‖x‖) ^ k1 := by gcongr; linarith
        _ = ((1 + C1) * (1 + ‖x‖) ^ k1) ^ 1 := (pow_one _).symm
        _ ≤ ((1 + C1) * (1 + ‖x‖) ^ k1) ^ i := pow_le_pow_right₀ hD1 hi1)
  rw [gfun_eq, Complex.ofRealLI.norm_iteratedFDeriv_comp_left
    ((Real.contDiff_exp.comp (contDiff_inner_part a)).contDiffAt) (by exact_mod_cast le_top)]
  have hk : ‖x‖ ^ k ≤ (1 + ‖x‖) ^ k := pow_le_pow_left₀ hx0 (by linarith) k
  have hj : (1 + ‖x‖) ^ j ≤ (1 + ‖x‖) ^ (2 * j) := pow_le_pow_right₀ (by linarith) (by omega)
  have hpe := poly_exp_bound ha j hx0
  have hexp := Real.exp_pos (-a * ‖x‖ ^ 2)
  calc ‖x‖ ^ k * ‖iteratedFDeriv ℝ n (Real.exp ∘ fun x : H => -a * ‖x‖ ^ 2) x‖
      ≤ (1 + ‖x‖) ^ k * (n ! * Real.exp (-a * ‖x‖ ^ 2) * ((1 + C1) * (1 + ‖x‖) ^ k1) ^ n) := by
        gcongr
    _ = n ! * (1 + C1) ^ n * ((1 + ‖x‖) ^ j * Real.exp (-a * ‖x‖ ^ 2)) := by
        rw [mul_pow, ← pow_mul]; simp only [j, pow_add]; ring
    _ ≤ n ! * (1 + C1) ^ n * ((1 + ‖x‖) ^ (2 * j) * Real.exp (-a * ‖x‖ ^ 2)) := by gcongr
    _ ≤ _ := by gcongr

/-- **The Gaussian as a Schwartz function.** -/
def gaussS {a : ℝ} (ha : 0 < a) : 𝓢(H, ℂ) where
  toFun := gfun a
  smooth' := contDiff_gfun a
  decay' := decay_gfun ha

lemma gaussS_apply {a : ℝ} (ha : 0 < a) (x : H) :
    gaussS ha x = ((Real.exp (-a * ‖x‖ ^ 2) : ℝ) : ℂ) := rfl

lemma norm_line (x v : H) (t : ℝ) :
    ‖x + t • v‖ ^ 2 = ‖x‖ ^ 2 + 2 * t * ⟪x, v⟫ + t ^ 2 * ‖v‖ ^ 2 := by
  rw [norm_add_sq_real, inner_smul_right, norm_smul, mul_pow, Real.norm_eq_abs, sq_abs]; ring

lemma hasDerivAt_line (α : ℝ) (x v : H) :
    HasDerivAt (fun t : ℝ => gfun α (x + t • v)) (((-2 * α * ⟪x, v⟫ : ℝ) : ℂ) * gfun α x) 0 := by
  have hq : HasDerivAt (fun t : ℝ => -α * (‖x‖ ^ 2 + 2 * t * ⟪x, v⟫ + t ^ 2 * ‖v‖ ^ 2))
      (-2 * α * ⟪x, v⟫) 0 := by
    have h1 := ((hasDerivAt_id (0:ℝ)).const_mul (2 * ⟪x, v⟫))
    have h2 := ((hasDerivAt_pow 2 (0:ℝ)).mul_const (‖v‖ ^ 2))
    have := ((h1.const_add (‖x‖ ^ 2)).add h2).const_mul (-α)
    convert this using 1
    · ext t; simp only [Pi.add_apply, id]; ring
    · simp; ring
  have he := (hq.exp).ofReal_comp
  convert he using 1
  · ext t; simp only [gfun, norm_line]
  · simp only [gfun, zero_smul, add_zero, mul_zero, zero_mul, zero_add, ne_eq,
      OfNat.ofNat_ne_zero, not_false_eq_true, zero_pow]
    push_cast; ring_nf

lemma d1 {α : ℝ} (hα : 0 < α) (v x : H) :
    ∂_{v} (gaussS (H := H) hα) x = ((-2 * α * ⟪x, v⟫ : ℝ) : ℂ) * gaussS hα x := by
  rw [lineDerivOp_apply]
  exact (show HasLineDerivAt ℝ (gfun α) _ x v from hasDerivAt_line α x v).lineDeriv

lemma d2 {α : ℝ} (hα : 0 < α) (u v x : H) :
    ∂_{u} (∂_{v} (gaussS (H := H) hα)) x
      = (((-2 * α * ⟪u, v⟫) + (-2 * α * ⟪x, v⟫) * (-2 * α * ⟪x, u⟫) : ℝ) : ℂ) * gaussS hα x := by
  rw [lineDerivOp_apply]
  have hfun : (⇑(∂_{v} (gaussS (H := H) hα) : 𝓢(H, ℂ)) : H → ℂ)
      = fun y => ((-2 * α * ⟪y, v⟫ : ℝ) : ℂ) * gfun α y := by
    ext y; rw [d1]; rfl
  rw [hfun]
  have ha : HasDerivAt (fun t : ℝ => ((-2 * α * ⟪x + t • u, v⟫ : ℝ) : ℂ))
      (((-2 * α * ⟪u, v⟫ : ℝ)) : ℂ) 0 := by
    have : HasDerivAt (fun t : ℝ => -2 * α * ⟪x + t • u, v⟫) (-2 * α * ⟪u, v⟫) 0 := by
      have h0 := ((hasDerivAt_id (0:ℝ)).mul_const (⟪u, v⟫)).const_add (⟪x, v⟫)
      have := h0.const_mul (-2 * α)
      convert this using 1
      · ext t; simp [inner_add_left, inner_smul_left]
      · simp
    exact this.ofReal_comp
  have hp := ha.mul (hasDerivAt_line α x u)
  refine (show HasLineDerivAt ℝ _ _ x u from ?_).lineDeriv
  unfold HasLineDerivAt
  simp only [zero_smul, add_zero] at hp
  convert hp using 1
  rw [gaussS_apply]; simp only [gfun]; push_cast; ring

end FNE.Gauss
