import FNE.GaussSchwartz
import FNE.PaperIIRatesBoost
import Mathlib.Analysis.SpecialFunctions.Gaussian.FourierTransform

/-!
# Paper II: the Gaussian window (S038)

`g0 = exp(-(π/2)‖X‖²)` is a Schwartz window with unit-mass square. It satisfies the coefficient
bounds and moments of Theorem 1 with the explicit weight `κ0 = 2π²‖X‖² + 2π` (`g0_hAB`,
`g0_hmom`), and the window measure of its width-`r` dilation is a centred Gaussian in the light-cone
frame: `Fhat (Fw n t1 t2 (gr r g0)) D = exp(-2π r² ‖Pt D‖²)` (`Fhat_Fw_g0`).
-/

open MeasureTheory Real ComplexConjugate SchwartzMap
open scoped RealInnerProductSpace LineDeriv FourierTransform
noncomputable section

namespace FNE.Gauss

open FNE.PaperIIKernel FNE.PaperIIThm1Link FNE.PaperIIThm1Fourier

/-- The standard window `g₀(X) = exp(-(π/2)‖X‖²)`; its square has unit integral in four
dimensions. -/
def g0 : SchwartzMap V4 ℂ := gaussS (H := V4) (a := π / 2) (by positivity)

/-- The moment weight for `g₀`. -/
def κ0 (X : V4) : ℝ := 2 * π ^ 2 * ‖X‖ ^ 2 + 2 * π

lemma g0_apply (X : V4) : g0 X = ((Real.exp (-(π / 2) * ‖X‖ ^ 2) : ℝ) : ℂ) := rfl

lemma g0_conj (X : V4) : conj (g0 X) = g0 X := by rw [g0_apply, Complex.conj_ofReal]

/-- The density `g₀²`. -/
def G2 (X : V4) : ℝ := Real.exp (-π * ‖X‖ ^ 2)

lemma G2_pos (X : V4) : 0 < G2 X := Real.exp_pos _

lemma g0_sq (X : V4) : g0 X * g0 X = ((G2 X : ℝ) : ℂ) := by
  rw [g0_apply, ← Complex.ofReal_mul, ← Real.exp_add, G2]; congr 2; ring

lemma g0_sq_re (X : V4) : (g0 X * g0 X).re = G2 X := by rw [g0_sq, Complex.ofReal_re]

lemma wD_g0 (u v X : V4) :
    wD g0 u v X = ((-2 * (2 * π ^ 2 * ⟪X, u⟫ * ⟪X, v⟫ - π * ⟪u, v⟫) * G2 X : ℝ) : ℂ) := by
  unfold wD
  rw [show g0 = gaussS (H := V4) (a := π / 2) (by positivity) from rfl, d1, d1, d2]
  rw [show (gaussS (H := V4) (a := π / 2) (by positivity)) = g0 from rfl]
  have h := g0_sq X
  push_cast
  linear_combination (-2 * (2 * (π : ℂ) ^ 2 * (⟪X, u⟫ : ℂ) * ⟪X, v⟫ - π * ⟪u, v⟫)) * h

lemma wV_g0 (u v X : V4) :
    wV g0 u v X = ((π / 2 * ⟪u, v⟫ * G2 X : ℝ) : ℂ) := by
  unfold wV
  rw [show g0 = gaussS (H := V4) (a := π / 2) (by positivity) from rfl, d1, d1, d2]
  rw [show (gaussS (H := V4) (a := π / 2) (by positivity)) = g0 from rfl]
  have h := g0_sq X
  push_cast
  linear_combination ((π : ℂ) / 2 * ⟪u, v⟫) * h

lemma inner_bd {u X : V4} (hu : ‖u‖ ≤ 1) : |⟪X, u⟫| ≤ ‖X‖ :=
  (abs_real_inner_le_norm X u).trans (by nlinarith [norm_nonneg X])

lemma wD_g0_le {u v : V4} (hu : ‖u‖ ≤ 1) (hv : ‖v‖ ≤ 1) (X : V4) :
    ‖wD g0 u v X‖ ≤ (4 * π ^ 2 * ‖X‖ ^ 2 + 2 * π) * G2 X := by
  rw [wD_g0, Complex.norm_real, Real.norm_eq_abs]
  have h1 := inner_bd (X := X) hu; have h2 := inner_bd (X := X) hv
  have h3 : |⟪u, v⟫| ≤ 1 := (abs_real_inner_le_norm u v).trans
    (by nlinarith [norm_nonneg u, norm_nonneg v])
  have hG := (G2_pos X).le
  rw [abs_mul, abs_of_pos (G2_pos X)]
  gcongr
  have hxy : |⟪X, u⟫ * ⟪X, v⟫| ≤ ‖X‖ ^ 2 := by
    rw [abs_mul, sq]; exact mul_le_mul h1 h2 (abs_nonneg _) (norm_nonneg _)
  rw [abs_mul, abs_of_neg (by norm_num : (-2 : ℝ) < 0)]
  calc 2 * |2 * π ^ 2 * ⟪X, u⟫ * ⟪X, v⟫ - π * ⟪u, v⟫|
      ≤ 2 * (2 * π ^ 2 * |⟪X, u⟫ * ⟪X, v⟫| + π * |⟪u, v⟫|) := by
        gcongr
        calc |2 * π ^ 2 * ⟪X, u⟫ * ⟪X, v⟫ - π * ⟪u, v⟫|
            ≤ |2 * π ^ 2 * ⟪X, u⟫ * ⟪X, v⟫| + |π * ⟪u, v⟫| := abs_sub _ _
          _ = _ := by
            rw [mul_assoc]; simp only [abs_mul, abs_two, abs_pow, abs_of_pos pi_pos]
    _ ≤ 2 * (2 * π ^ 2 * ‖X‖ ^ 2 + π * 1) := by gcongr
    _ = _ := by ring

lemma wV_g0_le {u v : V4} (hu : ‖u‖ ≤ 1) (hv : ‖v‖ ≤ 1) (X : V4) :
    ‖wV g0 u v X‖ ≤ π / 2 * G2 X := by
  rw [wV_g0, Complex.norm_real, Real.norm_eq_abs]
  have h3 : |⟪u, v⟫| ≤ 1 := (abs_real_inner_le_norm u v).trans
    (by nlinarith [norm_nonneg u, norm_nonneg v])
  rw [abs_mul, abs_mul, abs_of_pos (G2_pos X), abs_of_pos (by positivity : (0:ℝ) < π / 2)]
  have := (G2_pos X).le
  calc π / 2 * |⟪u, v⟫| * G2 X ≤ π / 2 * 1 * G2 X := by gcongr
    _ = _ := by ring

lemma norm_be : ‖be‖ ≤ 1 := by simp [be]

lemma norm_bs (i : Fin 3) : ‖bs i‖ ≤ 1 := by
  fin_cases i <;> simp [bs]

lemma fourpi2 : (1 : ℝ) ≤ 4 * π ^ 2 := by nlinarith [Real.two_le_pi]

/-- **The Gaussian window satisfies the coefficient bounds of Theorem 1.** -/
theorem g0_hAB : ∀ᵐ X, ∀ i, ‖Acoef g0 i X‖ ≤ (g0 X * g0 X).re * κ0 X ∧
    ‖Bcoef g0 i X‖ ≤ (g0 X * g0 X).re * κ0 X := by
  refine Filter.Eventually.of_forall fun X i => ?_
  rw [g0_sq_re]
  have hG := (G2_pos X).le
  have hD1 := wD_g0_le (norm_bs i) (norm_bs i) X
  have hV1 := wV_g0_le (norm_bs i) (norm_bs i) X
  have hD2 := wD_g0_le norm_be (norm_bs i) X
  have hV2 := wV_g0_le norm_be (norm_bs i) X
  have h4 : ‖(4 * π ^ 2 : ℂ)‖ = 4 * π ^ 2 := by
    rw [show (4 * π ^ 2 : ℂ) = ((4 * π ^ 2 : ℝ) : ℂ) by push_cast; ring, Complex.norm_real,
      Real.norm_eq_abs, abs_of_pos (by positivity)]
  have hp := fourpi2
  have hx := sq_nonneg ‖X‖
  constructor
  · unfold Acoef
    rw [norm_div, h4, div_le_iff₀ (by positivity)]
    calc ‖wD g0 (bs i) (bs i) X / 4 - wV g0 (bs i) (bs i) X‖
        ≤ ‖wD g0 (bs i) (bs i) X‖ / 4 + ‖wV g0 (bs i) (bs i) X‖ := by
          refine (norm_sub_le _ _).trans ?_; rw [norm_div]; norm_num
      _ ≤ (4 * π ^ 2 * ‖X‖ ^ 2 + 2 * π) * G2 X / 4 + π / 2 * G2 X := by gcongr
      _ ≤ G2 X * κ0 X * 1 := by
          unfold κ0; nlinarith [mul_nonneg hG (by positivity : 0 ≤ π ^ 2 * ‖X‖ ^ 2 + π)]
      _ ≤ G2 X * κ0 X * (4 * π ^ 2) := by
          have : 0 ≤ G2 X * κ0 X := mul_nonneg hG (by unfold κ0; positivity)
          gcongr
  · unfold Bcoef
    rw [norm_div, h4, div_le_iff₀ (by positivity)]
    calc ‖wD g0 be (bs i) X / 2 + 2 * wV g0 be (bs i) X‖
        ≤ ‖wD g0 be (bs i) X‖ / 2 + 2 * ‖wV g0 be (bs i) X‖ := by
          refine (norm_add_le _ _).trans ?_; rw [norm_div, norm_mul]; norm_num
      _ ≤ (4 * π ^ 2 * ‖X‖ ^ 2 + 2 * π) * G2 X / 2 + 2 * (π / 2 * G2 X) := by gcongr
      _ ≤ G2 X * κ0 X * 1 := by
          unfold κ0; nlinarith [mul_nonneg hG (by positivity : 0 ≤ π ^ 2 * ‖X‖ ^ 2 + π)]
      _ ≤ G2 X * κ0 X * (4 * π ^ 2) := by
          have : 0 ≤ G2 X * κ0 X := mul_nonneg hG (by unfold κ0; positivity)
          gcongr

lemma pow10_le (y : ℝ) (hy : 0 ≤ y) : (1 + y) ^ 10 ≤ 2 ^ 10 * (1 + y ^ 10) := by
  rcases le_total y 1 with h | h
  · calc (1 + y) ^ 10 ≤ 2 ^ 10 := by gcongr; linarith
      _ ≤ 2 ^ 10 * (1 + y ^ 10) := by nlinarith [pow_nonneg hy 10]
  · calc (1 + y) ^ 10 ≤ (2 * y) ^ 10 := by gcongr; linarith
      _ = 2 ^ 10 * y ^ 10 := by ring
      _ ≤ 2 ^ 10 * (1 + y ^ 10) := by nlinarith

/-- **The Gaussian window has all the moments Theorem 1 asks for.** -/
theorem g0_hmom : Integrable (fun X => (g0 X * g0 X).re * (1 + κ0 X) ^ 10) := by
  set Gs : SchwartzMap V4 ℂ := gaussS (H := V4) (a := π) pi_pos
  have hGs : ∀ X, ‖Gs X‖ = G2 X := fun X => by
    simp only [Gs, gaussS_apply, Complex.norm_real, Real.norm_eq_abs, G2, neg_mul]
    exact abs_of_pos (Real.exp_pos _)
  set A : ℝ := 1 + 2 * π + 2 * π ^ 2
  have hint : Integrable (fun X : V4 => A ^ 10 * 2 ^ 10 * (‖Gs X‖ + ‖X‖ ^ 20 * ‖Gs X‖)) :=
    ((Gs.integrable.norm).add (Gs.integrable_pow_mul volume 20)).const_mul _
  refine hint.mono' ?_ (Filter.Eventually.of_forall fun X => ?_)
  · exact (by
      have : Continuous (fun X : V4 => (g0 X * g0 X).re * (1 + κ0 X) ^ 10) := by
        have := g0.continuous; unfold κ0; fun_prop
      exact this.aestronglyMeasurable)
  · rw [g0_sq_re, hGs, Real.norm_eq_abs, abs_of_nonneg (by unfold κ0 G2; positivity)]
    have hG := (G2_pos X).le
    have hs := sq_nonneg ‖X‖
    have h1 : 1 + κ0 X ≤ A * (1 + ‖X‖ ^ 2) := by unfold κ0 A; nlinarith [pi_pos]
    have h2 : (1 + κ0 X) ^ 10 ≤ A ^ 10 * (2 ^ 10 * (1 + ‖X‖ ^ 20)) := by
      calc (1 + κ0 X) ^ 10 ≤ (A * (1 + ‖X‖ ^ 2)) ^ 10 :=
            pow_le_pow_left₀ (by unfold κ0; positivity) h1 10
        _ = A ^ 10 * (1 + ‖X‖ ^ 2) ^ 10 := by ring
        _ ≤ A ^ 10 * (2 ^ 10 * (1 + (‖X‖ ^ 2) ^ 10)) := by gcongr; exact pow10_le _ hs
        _ = _ := by ring
    calc G2 X * (1 + κ0 X) ^ 10 ≤ G2 X * (A ^ 10 * (2 ^ 10 * (1 + ‖X‖ ^ 20))) := by gcongr
      _ = _ := by ring


section Dilated

variable {r : ℝ} (hr : 0 < r)

lemma gr_g0_apply (x : V4) :
    gr r hr g0 x = ((((r ^ 2)⁻¹ * Real.exp (-(π / 2) * ‖r⁻¹ • x‖ ^ 2)) : ℝ) : ℂ) := by
  rw [gr_apply, g0_apply]; push_cast; ring

lemma gr_g0_conj (x : V4) : conj (gr r hr g0 x) = gr r hr g0 x := by
  rw [gr_g0_apply, Complex.conj_ofReal]

lemma gr_g0_sq (x : V4) :
    gr r hr g0 x * gr r hr g0 x
      = ((r ^ 4)⁻¹ : ℂ) * Complex.exp (-((π / r ^ 2 : ℝ) : ℂ) * ‖x‖ ^ 2) := by
  rw [gr_g0_apply, ← Complex.ofReal_mul]
  have hn : ‖r⁻¹ • x‖ ^ 2 = (r ^ 2)⁻¹ * ‖x‖ ^ 2 := by
    rw [norm_smul, mul_pow, Real.norm_eq_abs, sq_abs, inv_pow]
  have : (r ^ 2)⁻¹ * Real.exp (-(π / 2) * ‖r⁻¹ • x‖ ^ 2) *
      ((r ^ 2)⁻¹ * Real.exp (-(π / 2) * ‖r⁻¹ • x‖ ^ 2))
      = (r ^ 4)⁻¹ * Real.exp (-(π / r ^ 2) * ‖x‖ ^ 2) := by
    rw [show (r ^ 2)⁻¹ * Real.exp (-(π / 2) * ‖r⁻¹ • x‖ ^ 2) *
      ((r ^ 2)⁻¹ * Real.exp (-(π / 2) * ‖r⁻¹ • x‖ ^ 2))
      = ((r ^ 2)⁻¹ * (r ^ 2)⁻¹) * (Real.exp (-(π / 2) * ‖r⁻¹ • x‖ ^ 2) *
        Real.exp (-(π / 2) * ‖r⁻¹ • x‖ ^ 2)) by ring, ← Real.exp_add, hn]
    congr 1
    · rw [← mul_inv, ← pow_add]
    · congr 1; field_simp; ring
  rw [this]; push_cast; rfl

/-- **Fourier side of the dilated Gaussian overlap.** -/
lemma overlap_gr_g0 (w : V4) :
    ∫ x, gr r hr g0 x * gr r hr g0 x * (𝐞 ⟪x, w⟫ : ℂ)
      = ((Real.exp (-(π * r ^ 2) * ‖w‖ ^ 2) : ℝ) : ℂ) := by
  have hb : 0 < ((π / r ^ 2 : ℝ) : ℂ).re := by
    rw [Complex.ofReal_re]; positivity
  have key := GaussianFourier.integral_cexp_neg_mul_sq_norm_add (V := V4) hb (2 * π * Complex.I) w
  have hint : ∀ x : V4, gr r hr g0 x * gr r hr g0 x * (𝐞 ⟪x, w⟫ : ℂ)
      = ((r ^ 4)⁻¹ : ℂ) * Complex.exp (-((π / r ^ 2 : ℝ) : ℂ) * ‖x‖ ^ 2
        + 2 * π * Complex.I * ⟪w, x⟫) := by
    intro x
    rw [gr_g0_sq, Real.fourierChar_apply, mul_assoc, ← Complex.exp_add, real_inner_comm]
    congr 2; push_cast; ring
  simp_rw [hint]
  rw [integral_const_mul, key, finrank_euclideanSpace_fin]
  have h2 : ((4 : ℕ) / 2 : ℂ) = ((2 : ℕ) : ℂ) := by push_cast; norm_num
  rw [h2, Complex.cpow_natCast]
  have hr2 : ((π / r ^ 2 : ℝ) : ℂ) ≠ 0 := by
    rw [Complex.ofReal_ne_zero]; positivity
  have hpi : (π : ℂ) ≠ 0 := Complex.ofReal_ne_zero.mpr pi_pos.ne'
  have hrc : (r : ℂ) ≠ 0 := Complex.ofReal_ne_zero.mpr hr.ne'
  push_cast
  rw [show (π : ℂ) / (π / r ^ 2) = r ^ 2 by field_simp]
  rw [show (2 * π * Complex.I) ^ 2 * (‖w‖ : ℂ) ^ 2 / (4 * (π / r ^ 2))
      = -(π * r ^ 2 * ‖w‖ ^ 2) by
    field_simp; rw [Complex.I_sq]; ring]
  field_simp

/-- **The window measure of the dilated Gaussian is Gaussian in the light-cone frame.** -/
theorem Fhat_Fw_g0 (n t1 t2 : V3) (D : ℝ × V3) :
    Fhat (Fw n t1 t2 (gr r hr g0)) D
      = ((Real.exp (-(2 * π * r ^ 2) * ‖Pt n t1 t2 D‖ ^ 2) : ℝ) : ℂ) := by
  rw [Fhat_Fw n t1 t2 _ (gr_g0_conj hr) D, overlap_gr_g0 hr, ← Complex.ofReal_pow, ← Real.exp_natCast_mul]
  congr 2; push_cast; ring

end Dilated

end FNE.Gauss
