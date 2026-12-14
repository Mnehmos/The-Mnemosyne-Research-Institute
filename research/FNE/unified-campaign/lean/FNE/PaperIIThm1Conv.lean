/-
Paper II (FNE-II 2.5), Theorem 1: reduction of the convergence step.

Measurability of the windows and of the windowed multiplier; the Fubini and dominated bounds that
turn the overlap majorant ∫ |w S| (∫ |ψ| |V_θ|)² dθ into every integrability condition of
`thm1_window` (prod_integrable, theta_integrable, maj_of_diag, Bessel for the constant term);
square-integrability of the electron and positron windows from Schwartz decay of the window
transform and |p| ≤ |Pt(P4 p)| (memLp_Ve, memLp_Vd). Result: `thm1_conv`, Theorem 1 with only two
estimates left, the per-orbital overlap bound and the finiteness of C.
-/
import FNE.PaperIIThm1Window

open MeasureTheory Real ComplexConjugate
open scoped FourierTransform RealInnerProductSpace

noncomputable section
set_option linter.unusedSectionVars false

namespace FNE.PaperIIThm1Link
open FNE.PaperIIKernel FNE.PaperIIThm1Fourier LineDeriv

section Measurability
variable (g : SchwartzMap V4 ℂ) (m : ℝ) (n t1 t2 : V3)

lemma Pt_cont : Continuous (Pt n t1 t2) := by
  unfold Pt; fun_prop

lemma P4_cont : Continuous (P4 m) := by
  unfold P4 En; fun_prop

lemma mf_meas : Measurable (mf m n) := by
  unfold mf lam En; fun_prop

lemma e_cont : Continuous (fun t : ℝ => (𝐞 t : ℂ)) :=
  continuous_subtypeVal.comp Real.continuous_fourierChar

lemma Ve_meas : Measurable (fun x : (V4 × V4) × V3 => Ve g m n t1 t2 x.1 x.2) := by
  unfold Ve
  rw [← SchwartzMap.fourier_coe]
  have h1 := (𝓕 g).continuous
  have h2 := Pt_cont n t1 t2
  have h3 := P4_cont m
  have h5 := e_cont
  have hc := Complex.continuous_conj
  have hA : Measurable (fun x : (V4 × V4) × V3 => (mf m n x.2 : ℂ)) :=
    Complex.measurable_ofReal.comp ((mf_meas m n).comp measurable_snd)
  have hB : Continuous (fun x : (V4 × V4) × V3 =>
      conj ((𝓕 g) (Pt n t1 t2 (P4 m x.2) - x.1.2))) := by fun_prop
  have hE : Continuous (fun x : (V4 × V4) × V3 => (𝐞 ⟪x.1.1, Pt n t1 t2 (P4 m x.2)⟫ : ℂ)) :=
    h5.comp (by fun_prop)
  exact (hA.mul hB.measurable).mul hE.measurable

lemma Vd_meas : Measurable (fun x : (V4 × V4) × V3 => Vd g m n t1 t2 x.1 x.2) := by
  unfold Vd
  rw [← SchwartzMap.fourier_coe]
  have h1 := (𝓕 g).continuous
  have h2 := Pt_cont n t1 t2
  have h3 := P4_cont m
  have h5 := e_cont
  have hA : Measurable (fun x : (V4 × V4) × V3 => -(mf m n x.2 : ℂ)) :=
    (Complex.measurable_ofReal.comp ((mf_meas m n).comp measurable_snd)).neg
  have hB : Continuous (fun x : (V4 × V4) × V3 =>
      (𝓕 g) (-Pt n t1 t2 (P4 m x.2) - x.1.2)) := by fun_prop
  have hE : Continuous (fun x : (V4 × V4) × V3 => (𝐞 ⟪x.1.1, Pt n t1 t2 (P4 m x.2)⟫ : ℂ)) :=
    h5.comp (by fun_prop)
  exact (hA.mul hB.measurable).mul hE.measurable

lemma sw_cont : Continuous (sw g m) := by
  unfold sw wS wD wV
  have h0 := g.continuous
  have hd : ∀ a : V4, Continuous (∂_{a} g : SchwartzMap V4 ℂ) := fun a => (∂_{a} g).continuous
  have hdd : ∀ a b : V4, Continuous (∂_{a} (∂_{b} g) : SchwartzMap V4 ℂ) :=
    fun a b => (∂_{a} (∂_{b} g)).continuous
  fun_prop
end Measurability

section Generic

variable {Θ : Type*} [MeasurableSpace Θ] (μ : Measure Θ) [SFinite μ]

/-- Overlap majorant ∫ |a| |W θ|. -/
def ovl (a : V3 → ℂ) (W : Θ → V3 → ℂ) (θ : Θ) : ℝ := ∫ p, ‖a p‖ * ‖W θ p‖

lemma ovl_nonneg (a : V3 → ℂ) (W : Θ → V3 → ℂ) (θ : Θ) : 0 ≤ ovl a W θ :=
  integral_nonneg fun _ => mul_nonneg (norm_nonneg _) (norm_nonneg _)

lemma ovl_meas {a : V3 → ℂ} {W : Θ → V3 → ℂ} (ha : AEStronglyMeasurable a)
    (hW : AEStronglyMeasurable (Function.uncurry W) (μ.prod volume)) :
    AEStronglyMeasurable (ovl a W) μ := by
  have : AEStronglyMeasurable (fun x : Θ × V3 => ‖a x.2‖ * ‖W x.1 x.2‖) (μ.prod volume) :=
    (ha.norm.comp_snd).mul hW.norm
  exact this.integral_prod_right'

lemma int_meas {a : V3 → ℂ} {W : Θ → V3 → ℂ} (ha : AEStronglyMeasurable a)
    (hW : AEStronglyMeasurable (Function.uncurry W) (μ.prod volume)) :
    AEStronglyMeasurable (fun θ => ∫ p, a p * W θ p) μ := by
  have : AEStronglyMeasurable (fun x : Θ × V3 => a x.2 * W x.1 x.2) (μ.prod volume) :=
    (ha.comp_snd).mul hW
  exact this.integral_prod_right'

lemma norm_int_le_ovl (a : V3 → ℂ) (W : Θ → V3 → ℂ) (θ : Θ) :
    ‖∫ p, a p * W θ p‖ ≤ ovl a W θ := by
  refine (norm_integral_le_integral_norm _).trans (le_of_eq ?_)
  simp only [ovl, norm_mul]

lemma lift1 {f : Θ × V3 → ℂ} (hf : AEStronglyMeasurable f (μ.prod volume)) :
    AEStronglyMeasurable (fun w : Θ × (V3 × V3) => f (w.1, w.2.1)) (μ.prod μ2) := by
  have h1 : AEStronglyMeasurable (fun x : (Θ × V3) × V3 => f x.1) ((μ.prod volume).prod volume) :=
    hf.comp_fst
  exact h1.comp_measurePreserving (measurePreserving_prodAssoc μ volume volume).symm

lemma lift2 {f : Θ × V3 → ℂ} (hf : AEStronglyMeasurable f (μ.prod volume)) :
    AEStronglyMeasurable (fun w : Θ × (V3 × V3) => f (w.1, w.2.2)) (μ.prod μ2) := by
  have h1 := lift1 μ hf
  have hsw : MeasurePreserving (fun w : Θ × (V3 × V3) => (w.1, w.2.swap)) (μ.prod μ2) (μ.prod μ2) :=
    (MeasurePreserving.id μ).prod (Measure.measurePreserving_swap (μ := (volume : Measure V3))
      (ν := (volume : Measure V3)))
  exact h1.comp_measurePreserving hsw

/-- Product integrability on θ × (p, q) from the overlap majorant. -/
theorem prod_integrable (s : Θ → ℝ) (hs : AEStronglyMeasurable s μ) (a b : V3 → ℂ)
    (W U : Θ → V3 → ℂ) (ha : AEStronglyMeasurable a) (hb : AEStronglyMeasurable b)
    (hW : AEStronglyMeasurable (Function.uncurry W) (μ.prod volume))
    (hU : AEStronglyMeasurable (Function.uncurry U) (μ.prod volume))
    (haW : ∀ θ, Integrable (fun p => a p * W θ p)) (hbU : ∀ θ, Integrable (fun q => b q * U θ q))
    (hM : Integrable (fun θ => |s θ| * (ovl a W θ * ovl b U θ)) μ) :
    Integrable (fun w : Θ × (V3 × V3) => (s w.1 : ℂ) * (W w.1 w.2.1 * U w.1 w.2.2)
      * (a w.2.1 * b w.2.2)) (μ.prod μ2) := by
  have hmeas : AEStronglyMeasurable (fun w : Θ × (V3 × V3) => (s w.1 : ℂ)
      * (W w.1 w.2.1 * U w.1 w.2.2) * (a w.2.1 * b w.2.2)) (μ.prod μ2) := by
    have hs' : AEStronglyMeasurable (fun w : Θ × (V3 × V3) => (s w.1 : ℂ)) (μ.prod μ2) :=
      (Complex.continuous_ofReal.comp_aestronglyMeasurable hs).comp_fst
    have ha' : AEStronglyMeasurable (fun w : Θ × (V3 × V3) => a w.2.1) (μ.prod μ2) :=
      (ha.comp_fst (ν := (volume : Measure V3))).comp_snd
    have hb' : AEStronglyMeasurable (fun w : Θ × (V3 × V3) => b w.2.2) (μ.prod μ2) :=
      (hb.comp_snd (μ := (volume : Measure V3))).comp_snd
    exact (hs'.mul ((lift1 μ hW).mul (lift2 μ hU))).mul (ha'.mul hb')
  rw [integrable_prod_iff hmeas]
  constructor
  · refine Filter.Eventually.of_forall fun θ => ?_
    have := ((haW θ).mul_prod (hbU θ)).const_mul (s θ : ℂ)
    refine this.congr (Filter.Eventually.of_forall fun z => ?_)
    simp only; ring
  · refine hM.congr (Filter.Eventually.of_forall fun θ => ?_)
    simp only
    have : (fun z : V3 × V3 => ‖(s θ : ℂ) * (W θ z.1 * U θ z.2) * (a z.1 * b z.2)‖)
        = fun z => |s θ| * ((‖a z.1‖ * ‖W θ z.1‖) * (‖b z.2‖ * ‖U θ z.2‖)) := by
      funext z; simp only [norm_mul, Complex.norm_real, Real.norm_eq_abs]; ring
    rw [this, integral_const_mul, integral_prod_mul (fun p => ‖a p‖ * ‖W θ p‖)
      (fun q => ‖b q‖ * ‖U θ q‖)]
    rfl

/-- θ-integrability of a weighted product of overlaps from the overlap majorant. -/
theorem theta_integrable (s : Θ → ℝ) (hs : AEStronglyMeasurable s μ) (a b : V3 → ℂ)
    (W U : Θ → V3 → ℂ) (ha : AEStronglyMeasurable a) (hb : AEStronglyMeasurable b)
    (hW : AEStronglyMeasurable (Function.uncurry W) (μ.prod volume))
    (hU : AEStronglyMeasurable (Function.uncurry U) (μ.prod volume))
    (hM : Integrable (fun θ => |s θ| * (ovl a W θ * ovl b U θ)) μ) :
    Integrable (fun θ => (s θ : ℂ) * ((∫ p, a p * W θ p) * (∫ q, b q * U θ q))) μ := by
  refine hM.mono' ((Complex.continuous_ofReal.comp_aestronglyMeasurable hs).mul
    ((int_meas μ ha hW).mul (int_meas μ hb hU))) (Filter.Eventually.of_forall fun θ => ?_)
  rw [norm_mul, norm_mul, Complex.norm_real, Real.norm_eq_abs]
  exact mul_le_mul_of_nonneg_left (mul_le_mul (norm_int_le_ovl a W θ) (norm_int_le_ovl b U θ)
    (norm_nonneg _) (ovl_nonneg a W θ)) (abs_nonneg _)

/-- The mixed majorant from the two diagonal ones. -/
theorem maj_of_diag (s : Θ → ℝ) (hs : AEStronglyMeasurable s μ) (a b : V3 → ℂ)
    (W U : Θ → V3 → ℂ) (ha : AEStronglyMeasurable a) (hb : AEStronglyMeasurable b)
    (hW : AEStronglyMeasurable (Function.uncurry W) (μ.prod volume))
    (hU : AEStronglyMeasurable (Function.uncurry U) (μ.prod volume))
    (h1 : Integrable (fun θ => |s θ| * ovl a W θ ^ 2) μ)
    (h2 : Integrable (fun θ => |s θ| * ovl b U θ ^ 2) μ) :
    Integrable (fun θ => |s θ| * (ovl a W θ * ovl b U θ)) μ := by
  refine (h1.add h2).mono' (hs.norm.mul ((ovl_meas μ ha hW).mul (ovl_meas μ hb hU)))
    (Filter.Eventually.of_forall fun θ => ?_)
  have x0 := ovl_nonneg a W θ
  have y0 := ovl_nonneg b U θ
  rw [Real.norm_eq_abs, abs_of_nonneg (mul_nonneg (abs_nonneg _) (mul_nonneg x0 y0))]
  simp only [Pi.add_apply]
  rw [← mul_add]
  exact mul_le_mul_of_nonneg_left (by nlinarith [sq_nonneg (ovl a W θ - ovl b U θ)]) (abs_nonneg _)

end Generic


section WindowsL2
variable (g : SchwartzMap V4 ℂ) (m : ℝ) (n t1 t2 : V3)

lemma norm_le_En (p : V3) : ‖p‖ ≤ En m p :=
  Real.le_sqrt_of_sq_le (by nlinarith [sq_nonneg m])

lemma m_le_En (hm : 0 < m) (p : V3) : m ≤ En m p :=
  Real.le_sqrt_of_sq_le (by nlinarith [sq_nonneg ‖p‖])

lemma lam_le (hn : ‖n‖ = 1) (p : V3) : lam m n p ≤ 2 * En m p := by
  unfold lam
  have h1 : -⟪n, p⟫ ≤ ‖p‖ := by
    have := abs_real_inner_le_norm n p; rw [hn, one_mul] at this; linarith [neg_abs_le ⟪n, p⟫]
  linarith [norm_le_En m p]

lemma mf_sq_le (hm : 0 < m) (hn : ‖n‖ = 1) (p : V3) :
    mf m n p ^ 2 ≤ 4 / m ^ 2 / (2 * π) ^ 3 := by
  have hE := En_pos m hm p
  have hl := lam_nonneg m n hn p
  have hπ := Real.pi_pos
  unfold mf
  rw [Real.sq_sqrt (by positivity)]
  have hmE := m_le_En m hm p
  have hlE := lam_le m n hn p
  have h1 : 2 * lam m n p / En m p ^ 3 ≤ 4 / m ^ 2 := by
    rw [div_le_div_iff₀ (by positivity) (by positivity)]
    have : m ^ 2 ≤ En m p ^ 2 := by nlinarith
    nlinarith [mul_le_mul_of_nonneg_left hlE (sq_nonneg m), sq_nonneg (En m p)]
  exact div_le_div_of_nonneg_right h1 (by positivity)

lemma norm_le_Pt (p : V3) : ‖p‖ ≤ ‖Pt n t1 t2 (P4 m p)‖ := by
  have h := PiLp.norm_apply_le (Pt n t1 t2 (P4 m p)) 0
  have h0 : Pt n t1 t2 (P4 m p) 0 = En m p := by simp [Pt, P4]
  rw [h0, Real.norm_eq_abs] at h
  exact (norm_le_En m p).trans ((le_abs_self _).trans h)

/-- Schwartz decay in the form used below. -/
lemma schwartz_decay (f : SchwartzMap V4 ℂ) (k : ℕ) :
    ∃ C, 0 ≤ C ∧ ∀ x, (1 + ‖x‖) ^ k * ‖f x‖ ≤ C := by
  refine ⟨2 ^ k * (Finset.Iic (k, 0)).sup (fun m => SchwartzMap.seminorm ℂ m.1 m.2) f,
    by positivity, fun x => ?_⟩
  have := SchwartzMap.one_add_le_sup_seminorm_apply (𝕜 := ℂ) (m := (k, 0)) le_rfl le_rfl f x
  simpa [norm_iteratedFDeriv_zero] using this

lemma decay_shift (f : SchwartzMap V4 ℂ) (k : ℕ) :
    ∃ C, 0 ≤ C ∧ ∀ (p : V3) (y ξ : V4), ‖p‖ ≤ ‖y‖ →
      (1 + ‖p‖) ^ k * ‖f (y - ξ)‖ ≤ C * (1 + ‖ξ‖) ^ k := by
  obtain ⟨C, hC, h⟩ := schwartz_decay f k
  refine ⟨C, hC, fun p y ξ hp => ?_⟩
  have h1 : 1 + ‖p‖ ≤ (1 + ‖y - ξ‖) * (1 + ‖ξ‖) := by
    have := norm_sub_norm_le y ξ
    nlinarith [norm_nonneg (y - ξ), norm_nonneg ξ, mul_nonneg (norm_nonneg (y - ξ)) (norm_nonneg ξ)]
  have h2 : (1 + ‖p‖) ^ k ≤ (1 + ‖y - ξ‖) ^ k * (1 + ‖ξ‖) ^ k := by
    rw [← mul_pow]; exact pow_le_pow_left₀ (by positivity) h1 k
  calc (1 + ‖p‖) ^ k * ‖f (y - ξ)‖ ≤ (1 + ‖y - ξ‖) ^ k * (1 + ‖ξ‖) ^ k * ‖f (y - ξ)‖ :=
        mul_le_mul_of_nonneg_right h2 (norm_nonneg _)
    _ = ((1 + ‖y - ξ‖) ^ k * ‖f (y - ξ)‖) * (1 + ‖ξ‖) ^ k := by ring
    _ ≤ C * (1 + ‖ξ‖) ^ k := mul_le_mul_of_nonneg_right (h _) (by positivity)

/-- A window of the form a(p) f(y(p) − ξ) with a bounded and ‖p‖ ≤ ‖y(p)‖ is square integrable. -/
lemma memLp_window (f : SchwartzMap V4 ℂ) (A : ℝ) (y : V3 → V4) (ξ : V4) (v : V3 → ℂ)
    (hv : AEStronglyMeasurable v) (hy : ∀ p, ‖p‖ ≤ ‖y p‖)
    (hb : ∀ p, ‖v p‖ ^ 2 ≤ A * ‖f (y p - ξ)‖ ^ 2) : MemLp v 2 := by
  obtain ⟨C, hC, h⟩ := decay_shift f 2
  rw [memLp_two_iff_integrable_sq_norm hv]
  have hI : Integrable (fun p : V3 => (1 + ‖p‖) ^ (-(4 : ℝ))) :=
    integrable_one_add_norm (by simp; norm_num)
  refine (hI.const_mul (|A| * (C * (1 + ‖ξ‖) ^ 2) ^ 2)).mono' (hv.norm.pow 2)
    (Filter.Eventually.of_forall fun p => ?_)
  have hp0 : 0 < 1 + ‖p‖ := by positivity
  have e4 : (1 + ‖p‖) ^ (-(4 : ℝ)) = 1 / ((1 + ‖p‖) ^ 2) ^ 2 := by
    rw [Real.rpow_neg hp0.le, ← pow_mul, show (2 * 2 : ℕ) = 4 by rfl, ← Real.rpow_natCast]
    simp
  rw [Real.norm_eq_abs, abs_of_nonneg (by positivity), e4]
  have hq := h p (y p) ξ (hy p)
  have hsq : ‖f (y p - ξ)‖ ^ 2 ≤ (C * (1 + ‖ξ‖) ^ 2) ^ 2 / ((1 + ‖p‖) ^ 2) ^ 2 := by
    rw [le_div_iff₀ (by positivity)]
    have := pow_le_pow_left₀ (by positivity) hq 2
    nlinarith [this]
  calc ‖v p‖ ^ 2 ≤ A * ‖f (y p - ξ)‖ ^ 2 := hb p
    _ ≤ |A| * ‖f (y p - ξ)‖ ^ 2 := mul_le_mul_of_nonneg_right (le_abs_self A) (by positivity)
    _ ≤ |A| * ((C * (1 + ‖ξ‖) ^ 2) ^ 2 / ((1 + ‖p‖) ^ 2) ^ 2) :=
        mul_le_mul_of_nonneg_left hsq (abs_nonneg A)
    _ = |A| * (C * (1 + ‖ξ‖) ^ 2) ^ 2 * (1 / ((1 + ‖p‖) ^ 2) ^ 2) := by ring

/-- The electron windows are square integrable. -/
theorem memLp_Ve (hm : 0 < m) (hn : ‖n‖ = 1) (θ : V4 × V4) : MemLp (Ve g m n t1 t2 θ) 2 := by
  refine memLp_window (𝓕 g) (4 / m ^ 2 / (2 * π) ^ 3) (fun p => Pt n t1 t2 (P4 m p)) θ.2 _
    ((Ve_meas g m n t1 t2).comp (measurable_const.prodMk measurable_id)).aestronglyMeasurable
    (norm_le_Pt m n t1 t2) (fun p => ?_)
  simp only [Ve, norm_mul, Circle.norm_coe, mul_one, Complex.norm_real, RCLike.norm_conj,
    Real.norm_eq_abs, mul_pow, sq_abs, SchwartzMap.fourier_coe]
  have := mf_sq_le m n hm hn p
  rw [mul_pow] at this
  exact mul_le_mul_of_nonneg_right this (by positivity)

/-- The positron windows are square integrable. -/
theorem memLp_Vd (hm : 0 < m) (hn : ‖n‖ = 1) (θ : V4 × V4) : MemLp (Vd g m n t1 t2 θ) 2 := by
  refine memLp_window (𝓕 g) (4 / m ^ 2 / (2 * π) ^ 3) (fun p => -Pt n t1 t2 (P4 m p)) θ.2 _
    ((Vd_meas g m n t1 t2).comp (measurable_const.prodMk measurable_id)).aestronglyMeasurable
    (fun p => by rw [norm_neg]; exact norm_le_Pt m n t1 t2 p) (fun p => ?_)
  simp only [Vd, norm_mul, norm_neg, Circle.norm_coe, mul_one, Complex.norm_real,
    Real.norm_eq_abs, mul_pow, sq_abs, SchwartzMap.fourier_coe]
  have := mf_sq_le m n hm hn p
  rw [mul_pow] at this
  exact mul_le_mul_of_nonneg_right this (by positivity)

end WindowsL2

section Concrete
variable (g : SchwartzMap V4 ℂ) (m : ℝ) (n t1 t2 : V3)

lemma memLp_conj {f : V3 → ℂ} (hf : MemLp f 2) : MemLp (fun p => conj (f p)) 2 := hf.star

lemma ovl_conj_a (a : V3 → ℂ) {Θ : Type*} (W : Θ → V3 → ℂ) (θ : Θ) :
    ovl (fun p => conj (a p)) W θ = ovl a W θ := by simp [ovl]

lemma ovl_conj_W (a : V3 → ℂ) {Θ : Type*} (W : Θ → V3 → ℂ) (θ : Θ) :
    ovl a (fun θ q => conj (W θ q)) θ = ovl a W θ := by simp [ovl]

open FNE.CAR FNE.CAR.CARSystem in
/-- **Paper II (2.5) Theorem 1, reduced to two estimates.** For the paper's window measure, every
integrability condition of `thm1_window` follows from (i) for each orbital ψ the weighted overlap bound
∫ |w S| (∫ |ψ| |V_θ|)² dθ < ∞ and (ii) the finiteness of the constant C itself (iCV). The windows
are square integrable (`memLp_Ve`, `memLp_Vd`). -/
theorem thm1_conv {𝒜 : Type*} [Ring 𝒜] [StarRing 𝒜] [Algebra ℂ 𝒜] [StarModule ℂ 𝒜]
    {ιe ιd : Type*} [Fintype ιe] [DecidableEq ιe] [Fintype ιd] [DecidableEq ιd]
    (S : CARSystem (ιe ⊕ ιd) 𝒜) (ρ : State 𝒜)
    (hg : ∀ x, conj (g x) = g x) (hm : 0 < m) (hn : ‖n‖ = 1)
    (hframe : ∀ p : V3, ‖p‖ ^ 2 = ⟪n, p⟫ ^ 2 + ⟪t1, p⟫ ^ 2 + ⟪t2, p⟫ ^ 2)
    (ψe : ιe → V3 → ℂ) (ψd : ιd → V3 → ℂ)
    (hψe : ∀ i, MemLp (ψe i) 2) (hψd : ∀ j, MemLp (ψd j) 2)
    (hone : ∀ i i', ∫ p, conj (ψe i p) * ψe i' p = if i = i' then 1 else 0)
    (hond : ∀ j j', ∫ p, conj (ψd j p) * ψd j' p = if j = j' then 1 else 0)
    (hKe : ∀ i, Integrable (fun θ => |sw g m θ| * ovl (ψe i) (Ve g m n t1 t2) θ ^ 2)
      (volume.prod volume))
    (hKd : ∀ j, Integrable (fun θ => |sw g m θ| * ovl (ψd j) (Vd g m n t1 t2) θ ^ 2)
      (volume.prod volume))
    (iCV : Integrable (fun θ => max (sw g m θ) 0 * (∫ p, ‖Vd g m n t1 t2 θ p‖ ^ 2)
      + max (-sw g m θ) 0 * (∫ p, ‖Ve g m n t1 t2 θ p‖ ^ 2)) (volume.prod volume)) :
    -∫ θ, (max (sw g m θ) 0 * (∫ p, ‖Vd g m n t1 t2 θ p‖ ^ 2)
        + max (-sw g m θ) 0 * (∫ p, ‖Ve g m n t1 t2 θ p‖ ^ 2)) ∂(volume.prod volume)
      ≤ (ρ.ω (S.stress (Amat (Fw n t1 t2 g) m n ψe) (Amat (Fw n t1 t2 g) m n ψd)
          (Bmat (Fw n t1 t2 g) m n ψe ψd))).re := by
  have hVe : ∀ θ, MemLp (Ve g m n t1 t2 θ) 2 := memLp_Ve g m n t1 t2 hm hn
  have hVd : ∀ θ, MemLp (Vd g m n t1 t2 θ) 2 := memLp_Vd g m n t1 t2 hm hn
  set μθ : Measure (V4 × V4) := volume.prod volume
  have hs : AEStronglyMeasurable (sw g m) μθ := (sw_cont g m).aestronglyMeasurable
  have hWe : AEStronglyMeasurable (Function.uncurry (Ve g m n t1 t2)) (μθ.prod volume) :=
    (Ve_meas g m n t1 t2).aestronglyMeasurable
  have hWd : AEStronglyMeasurable (Function.uncurry (Vd g m n t1 t2)) (μθ.prod volume) :=
    (Vd_meas g m n t1 t2).aestronglyMeasurable
  have hWec : AEStronglyMeasurable (Function.uncurry fun θ q => conj (Ve g m n t1 t2 θ q))
      (μθ.prod volume) :=
    (Complex.continuous_conj.measurable.comp (Ve_meas g m n t1 t2)).aestronglyMeasurable
  have hWdc : AEStronglyMeasurable (Function.uncurry fun θ q => conj (Vd g m n t1 t2 θ q))
      (μθ.prod volume) :=
    (Complex.continuous_conj.measurable.comp (Vd_meas g m n t1 t2)).aestronglyMeasurable
  have cm : ∀ {f : V3 → ℂ}, MemLp f 2 → AEStronglyMeasurable (fun p => conj (f p)) := fun hf =>
    (memLp_conj hf).aestronglyMeasurable
  have ste : ∀ j θ, star (∫ p, conj (ψe j p) * Ve g m n t1 t2 θ p)
      = ∫ q, ψe j q * conj (Ve g m n t1 t2 θ q) := fun j θ => by
    rw [Complex.star_def, ← integral_conj]; simp only [map_mul, Complex.conj_conj]
  have std : ∀ j θ, star (∫ p, conj (ψd j p) * Vd g m n t1 t2 θ p)
      = ∫ q, ψd j q * conj (Vd g m n t1 t2 θ q) := fun j θ => by
    rw [Complex.star_def, ← integral_conj]; simp only [map_mul, Complex.conj_conj]
  have mE : ∀ i j, Integrable (fun θ => |sw g m θ| * (ovl (fun p => conj (ψe i p))
      (Ve g m n t1 t2) θ * ovl (ψe j) (fun θ q => conj (Ve g m n t1 t2 θ q)) θ)) μθ := by
    intro i j; simp only [ovl_conj_a, ovl_conj_W]
    exact maj_of_diag μθ (sw g m) hs (ψe i) (ψe j) (Ve g m n t1 t2) (Ve g m n t1 t2) (hψe i).aestronglyMeasurable (hψe j).aestronglyMeasurable hWe hWe (hKe i) (hKe j)
  have mD : ∀ i j, Integrable (fun θ => |sw g m θ| * (ovl (fun p => conj (ψd i p))
      (Vd g m n t1 t2) θ * ovl (ψd j) (fun θ q => conj (Vd g m n t1 t2 θ q)) θ)) μθ := by
    intro i j; simp only [ovl_conj_a, ovl_conj_W]
    exact maj_of_diag μθ (sw g m) hs (ψd i) (ψd j) (Vd g m n t1 t2) (Vd g m n t1 t2) (hψd i).aestronglyMeasurable (hψd j).aestronglyMeasurable hWd hWd (hKd i) (hKd j)
  have mB : ∀ i j, Integrable (fun θ => |sw g m θ| * (ovl (fun p => conj (ψe i p))
      (Ve g m n t1 t2) θ * ovl (fun q => conj (ψd j q)) (Vd g m n t1 t2) θ)) μθ := by
    intro i j; simp only [ovl_conj_a]
    exact maj_of_diag μθ (sw g m) hs (ψe i) (ψd j) (Ve g m n t1 t2) (Vd g m n t1 t2) (hψe i).aestronglyMeasurable (hψd j).aestronglyMeasurable hWe hWd (hKe i) (hKd j)
  refine thm1_window g m n t1 t2 S ρ hg hm hn hframe ψe ψd hψe hψd hone hond hVe hVd
    (fun i j => ?_) (fun i j => ?_) (fun i j => ?_) (fun i j => ?_) (fun i j => ?_)
    (fun i j => ?_) ?_ iCV
  · exact prod_integrable μθ (sw g m) hs (fun p => conj (ψe i p)) (ψe j) (Ve g m n t1 t2) (fun θ q => conj (Ve g m n t1 t2 θ q)) (cm (hψe i)) (hψe j).aestronglyMeasurable hWe hWec
      (fun θ => (memLp_conj (hψe i)).integrable_mul (hVe θ))
      (fun θ => (hψe j).integrable_mul (memLp_conj (hVe θ))) (mE i j)
  · exact prod_integrable μθ (sw g m) hs (fun p => conj (ψd i p)) (ψd j) (Vd g m n t1 t2) (fun θ q => conj (Vd g m n t1 t2 θ q)) (cm (hψd i)) (hψd j).aestronglyMeasurable hWd hWdc
      (fun θ => (memLp_conj (hψd i)).integrable_mul (hVd θ))
      (fun θ => (hψd j).integrable_mul (memLp_conj (hVd θ))) (mD i j)
  · exact prod_integrable μθ (sw g m) hs (fun p => conj (ψe i p)) (fun p => conj (ψd j p)) (Ve g m n t1 t2) (Vd g m n t1 t2) (cm (hψe i)) (cm (hψd j)) hWe hWd
      (fun θ => (memLp_conj (hψe i)).integrable_mul (hVe θ))
      (fun θ => (memLp_conj (hψd j)).integrable_mul (hVd θ)) (mB i j)
  · refine (theta_integrable μθ (sw g m) hs (fun p => conj (ψe i p)) (ψe j) (Ve g m n t1 t2) (fun θ q => conj (Ve g m n t1 t2 θ q)) (cm (hψe i)) (hψe j).aestronglyMeasurable hWe hWec (mE i j)).congr
      (Filter.Eventually.of_forall fun θ => ?_)
    simp only [rk1E, ste]
  · refine (theta_integrable μθ (sw g m) hs (fun p => conj (ψd i p)) (ψd j) (Vd g m n t1 t2) (fun θ q => conj (Vd g m n t1 t2 θ q)) (cm (hψd i)) (hψd j).aestronglyMeasurable hWd hWdc (mD i j)).neg.congr
      (Filter.Eventually.of_forall fun θ => ?_)
    simp only [rk1D, std, Pi.neg_apply, mul_neg]
  · exact theta_integrable μθ (sw g m) hs (fun p => conj (ψe i p)) (fun p => conj (ψd j p)) (Ve g m n t1 t2) (Vd g m n t1 t2) (cm (hψe i)) (cm (hψd j)) hWe hWd (mB i j)
  · have hsp : Continuous fun θ => max (sw g m θ) 0 := (sw_cont g m).max continuous_const
    have hsn : Continuous fun θ => max (-sw g m θ) 0 := (sw_cont g m).neg.max continuous_const
    have vmd : AEStronglyMeasurable
        (fun θ => vn (fun j => ∫ p, conj (ψd j p) * Vd g m n t1 t2 θ p)) μθ := by
      simp only [vn]
      exact Finset.aestronglyMeasurable_fun_sum _ fun k _ =>
        ((int_meas μθ (cm (hψd k)) hWd).norm.pow 2)
    have vme : AEStronglyMeasurable
        (fun θ => vn (fun i => ∫ p, conj (ψe i p) * Ve g m n t1 t2 θ p)) μθ := by
      simp only [vn]
      exact Finset.aestronglyMeasurable_fun_sum _ fun k _ =>
        ((int_meas μθ (cm (hψe k)) hWe).norm.pow 2)
    have m1 : AEStronglyMeasurable (fun θ => max (sw g m θ) 0
        * vn (fun j => ∫ p, conj (ψd j p) * Vd g m n t1 t2 θ p)) μθ :=
      AEStronglyMeasurable.mul (hsp.aestronglyMeasurable (μ := μθ)) vmd
    have m2 : AEStronglyMeasurable (fun θ => max (-sw g m θ) 0
        * vn (fun i => ∫ p, conj (ψe i p) * Ve g m n t1 t2 θ p)) μθ :=
      AEStronglyMeasurable.mul (hsn.aestronglyMeasurable (μ := μθ)) vme
    refine iCV.mono' (m1.add m2) (Filter.Eventually.of_forall fun θ => ?_)
    have h1 := FNE.PaperIIThm1.bessel_fun ψe hψe hone (Ve g m n t1 t2 θ) (hVe θ)
    have h2 := FNE.PaperIIThm1.bessel_fun ψd hψd hond (Vd g m n t1 t2 θ) (hVd θ)
    have hs1 : 0 ≤ max (sw g m θ) 0 := le_max_right _ _
    have hs2 : 0 ≤ max (-sw g m θ) 0 := le_max_right _ _
    have v1 : 0 ≤ vn (fun j => ∫ p, conj (ψd j p) * Vd g m n t1 t2 θ p) :=
      Finset.sum_nonneg fun _ _ => sq_nonneg _
    have v2 : 0 ≤ vn (fun i => ∫ p, conj (ψe i p) * Ve g m n t1 t2 θ p) :=
      Finset.sum_nonneg fun _ _ => sq_nonneg _
    rw [Real.norm_eq_abs, abs_of_nonneg (add_nonneg (mul_nonneg hs1 v1) (mul_nonneg hs2 v2))]
    exact add_le_add (mul_le_mul_of_nonneg_left h2 hs1) (mul_le_mul_of_nonneg_left h1 hs2)

end Concrete

end FNE.PaperIIThm1Link
