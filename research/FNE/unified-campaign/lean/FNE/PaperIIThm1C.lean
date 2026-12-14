import FNE.PaperIIThm1Orbital
import FNE.CCore

/-!
# Paper II, Theorem 1: the constant C is finite

The windowed multiplier `sw` is written in light-cone coordinates as `sform`, its negative
part on the mass shell is bounded by `core`, and a change of variables turns the
C-integrand into a product of an X-moment, a Schwartz moment and a frame-integrable factor.
-/

open MeasureTheory Real ComplexConjugate
open scoped FourierTransform RealInnerProductSpace

namespace FNE.PaperIIThm1Link
open FNE.PaperIIKernel FNE.PaperIIThm1Fourier LineDeriv FNE.PaperIIThm1C

section Coeffs
variable (g : SchwartzMap V4 ℂ)

/-- Diagonal kernel coefficient `A_i(X)` (Mathlib Fourier normalisation). -/
noncomputable def Acoef (i : Fin 3) (X : V4) : ℂ :=
  (wD g (bs i) (bs i) X / 4 - wV g (bs i) (bs i) X) / (4 * π ^ 2 : ℂ)

/-- Mixed kernel coefficient `B_i(X)`. -/
noncomputable def Bcoef (i : Fin 3) (X : V4) : ℂ :=
  (wD g be (bs i) X / 2 + 2 * wV g be (bs i) X) / (4 * π ^ 2 : ℂ)

/-- The windowed multiplier in coordinates. -/
lemma sw_eq (m : ℝ) (X ξ : V4) :
    sw g m (X, ξ) = sform m (g X * g X).re
      ((Acoef g 0 X).re + (Acoef g 1 X).re / 4 + (Acoef g 2 X).re / 4)
      (Bcoef g 0 X).re (Bcoef g 1 X).re (Bcoef g 2 X).re (ξ 0) (ξ 1) (ξ 2) (ξ 3) := by
  unfold sw wS sform Acoef Bcoef
  simp only [Fin.sum_univ_three, be, bs, cs, inner_single, Matrix.cons_val_zero,
    Matrix.cons_val_one, Matrix.cons_val_two, Matrix.vecHead, Matrix.vecTail,
    Function.comp_apply, Fin.succ_zero_eq_one, Fin.succ_one_eq_two]
  simp only [Complex.add_re, Complex.sub_re, Complex.mul_re, Complex.ofReal_re,
    Complex.ofReal_im, Complex.mul_im, Complex.div_ofNat_re, Complex.re_ofNat,
    Complex.im_ofNat, zero_mul, mul_zero, sub_zero, add_zero]
  ring

lemma sw_odd (m : ℝ) (X ξ : V4) : sw g m (X, -ξ) = -sw g m (X, ξ) := by
  rw [sw_eq, sw_eq]
  simp only [PiLp.neg_apply, sform]
  ring

end Coeffs

section Frame
variable (n t1 t2 : V3)

/-- Coordinates of a momentum in the frame (n, t1, t2). -/
noncomputable def frameL : V3 →ₗ[ℝ] V3 where
  toFun p := !₂[⟪n, p⟫, ⟪t1, p⟫, ⟪t2, p⟫]
  map_add' p q := by ext i; fin_cases i <;> simp [inner_add_right]
  map_smul' c p := by ext i; fin_cases i <;> simp [inner_smul_right]

lemma frameL_norm (hframe : ∀ p : V3, ‖p‖ ^ 2 = ⟪n, p⟫ ^ 2 + ⟪t1, p⟫ ^ 2 + ⟪t2, p⟫ ^ 2)
    (p : V3) : ‖frameL n t1 t2 p‖ = ‖p‖ := by
  rw [EuclideanSpace.norm_eq, Fin.sum_univ_three]
  simp only [frameL, LinearMap.coe_mk, AddHom.coe_mk, Real.norm_eq_abs, sq_abs]
  simp only [PiLp.toLp_apply, Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two,
    Matrix.vecHead, Matrix.vecTail, Function.comp_apply, Fin.succ_zero_eq_one]
  rw [← hframe p, Real.sqrt_sq (norm_nonneg _)]

/-- The frame map as a linear isometry equivalence. -/
noncomputable def frameE (hframe : ∀ p : V3, ‖p‖ ^ 2 = ⟪n, p⟫ ^ 2 + ⟪t1, p⟫ ^ 2 + ⟪t2, p⟫ ^ 2) :
    V3 ≃ₗᵢ[ℝ] V3 :=
  LinearIsometry.toLinearIsometryEquiv ⟨frameL n t1 t2, frameL_norm n t1 t2 hframe⟩ rfl

/-- The product decay weight in light-cone frame coordinates. -/
noncomputable def hw (p : V3) : ℝ :=
  (1 + |⟪n, p⟫|) ^ (-2 : ℝ) * (1 + |⟪t1, p⟫|) ^ (-2 : ℝ) * (1 + |⟪t2, p⟫|) ^ (-2 : ℝ)

lemma kint : Integrable (fun y : V3 => ∏ i, (1 + |y i|) ^ (-2 : ℝ)) := by
  rw [← (PiLp.volume_preserving_toLp (Fin 3)).integrable_comp_emb
    (MeasurableEquiv.toLp 2 _).measurableEmbedding]
  have h1 : Integrable (fun x : ℝ => (1 + |x|) ^ (-2 : ℝ)) := by
    have := integrable_one_add_norm (E := ℝ) (μ := volume) (r := 2) (by simp)
    simpa [Real.norm_eq_abs] using this
  have := Integrable.fintype_prod (ι := Fin 3) (f := fun _ x => (1 + |x|) ^ (-2 : ℝ))
    (μ := fun _ => volume) (fun _ => h1)
  simpa [Function.comp_def, volume_pi] using this

lemma hw_integrable (hframe : ∀ p : V3, ‖p‖ ^ 2 = ⟪n, p⟫ ^ 2 + ⟪t1, p⟫ ^ 2 + ⟪t2, p⟫ ^ 2) :
    Integrable (hw n t1 t2) := by
  have hmp := (frameE n t1 t2 hframe).measurePreserving
  have := (hmp.integrable_comp_emb (frameE n t1 t2 hframe).toHomeomorph.measurableEmbedding).2 kint
  convert this using 1
  funext p
  simp [hw, Fin.prod_univ_three, frameE, frameL]
  ring

lemma hw_pos (p : V3) : 0 < hw n t1 t2 p := by unfold hw; positivity

end Frame

section Shear
variable (y : V3 → V4)

/-- The momentum shear ((X, Z), p) ↦ ((X, y p - Z), p). -/
def shear (q : (V4 × V4) × V3) : (V4 × V4) × V3 := ((q.1.1, y q.2 - q.1.2), q.2)

lemma shear_mp (hy : Continuous y) :
    MeasurePreserving (shear y) (volume : Measure ((V4 × V4) × V3)) volume := by
  have hS : MeasurePreserving (fun q : V3 × (V4 × V4) => (id q.1, (q.2.1, y q.1 - q.2.2)))
      ((volume : Measure V3).prod (volume : Measure (V4 × V4))) (volume.prod volume) := by
    refine (MeasurePreserving.id (volume : Measure V3)).skew_product
      (g := fun p (r : V4 × V4) => (r.1, y p - r.2)) ?_ (ae_of_all _ fun p => ?_)
    · exact (measurable_snd.fst.prodMk ((hy.measurable.comp measurable_fst).sub
        measurable_snd.snd))
    · exact ((MeasurePreserving.id (volume : Measure V4)).prod
        ((volume : Measure V4).measurePreserving_sub_left (y p))).map_eq
  have hsw1 := (Measure.measurePreserving_swap (μ := (volume : Measure (V4 × V4)))
    (ν := (volume : Measure V3)))
  have hsw2 := (Measure.measurePreserving_swap (μ := (volume : Measure V3))
    (ν := (volume : Measure (V4 × V4))))
  have := hsw2.comp (hS.comp hsw1)
  convert this using 1
  funext q; rfl

lemma shear_shear (q : (V4 × V4) × V3) : shear y (shear y q) = q := by
  simp [shear]

end Shear

section Pointwise
variable (g : SchwartzMap V4 ℂ) (m : ℝ) (n t1 t2 : V3)

lemma w_nonneg (hg : ∀ x, conj (g x) = g x) (X : V4) : 0 ≤ (g X * g X).re := by
  have him : (g X).im = 0 := Complex.conj_eq_iff_im.mp (hg X)
  rw [Complex.mul_re, him]; nlinarith [sq_nonneg (g X).re]

lemma abs_coord_le (Z : V4) (i : Fin 4) : |Z i| ≤ ‖Z‖ := by
  simpa [Real.norm_eq_abs] using PiLp.norm_apply_le Z i

lemma inv_sq_w (x : ℝ) : (1 + |x|) ^ (-2 : ℝ) * (1 + |x|) ^ 2 = 1 := by
  have hx : 0 < 1 + |x| := by positivity
  rw [show (-2 : ℝ) = -((2 : ℕ) : ℝ) by norm_num, rpow_neg_eq _ hx 2]
  field_simp

/-- **Pointwise majorant** for the negative multiplier on the electron shell. -/
lemma pw_bound (hg : ∀ x, conj (g x) = g x) (hm : 0 < m) (hn : ‖n‖ = 1)
    (hframe : ∀ p : V3, ‖p‖ ^ 2 = ⟪n, p⟫ ^ 2 + ⟪t1, p⟫ ^ 2 + ⟪t2, p⟫ ^ 2)
    {ρ : ℝ} (X : V4) (hρ : 0 ≤ ρ)
    (hA : ∀ i, ‖Acoef g i X‖ ≤ (g X * g X).re * ρ) (hB : ∀ i, ‖Bcoef g i X‖ ≤ (g X * g X).re * ρ)
    (Z : V4) (p : V3) :
    max (-sw g m (X, Pt n t1 t2 (P4 m p) - Z)) 0 * mf m n p ^ 2
      ≤ ((g X * g X).re * (1 + ρ) ^ 10) * (Kc m / (2 * π) ^ 3) * (1 + ‖Z‖) ^ 10
        * hw n t1 t2 p := by
  set w := (g X * g X).re with hwdef
  have hw0 : 0 ≤ w := w_nonneg g hg X
  set E := En m p with hEdef
  set a := lam m n p / 2 with hadef
  set u := ⟪t1, p⟫ with hudef
  set v := ⟪t2, p⟫ with hvdef
  have y0 : Pt n t1 t2 (P4 m p) 0 = E := Pt0 m n t1 t2 p
  have y1 : Pt n t1 t2 (P4 m p) 1 = a := Pt1 m n t1 t2 p
  have y2 : Pt n t1 t2 (P4 m p) 2 = u := by simp [Pt, P4, hudef]
  have y3 : Pt n t1 t2 (P4 m p) 3 = v := by simp [Pt, P4, hvdef]
  have hE : m ≤ E := m_le_En m hm p
  have hE0 : 0 < E := hm.trans_le hE
  have hl0 := lam_nonneg m n hn p
  have hl := lam_le m n hn p
  have ha : 0 ≤ a := by rw [hadef]; positivity
  have haE : a ≤ E := by rw [hadef]; linarith
  have hsh : 4 * a * (E - a) = m ^ 2 + u ^ 2 + v ^ 2 := by
    have := shell1 m n t1 t2 hframe p
    rw [y0, y1, y2, y3] at this
    linarith
  have hEa : E - 2 * a = ⟪n, p⟫ := by rw [hadef, hEdef]; unfold lam; ring
  have hre : ∀ z : ℂ, |z.re| ≤ ‖z‖ := Complex.abs_re_le_norm
  have ha0 : |(Acoef g 0 X).re + (Acoef g 1 X).re / 4 + (Acoef g 2 X).re / 4| ≤ 3 / 2 * (w * ρ) := by
    have c0 := (hre _).trans (hA 0)
    have c1 := (hre _).trans (hA 1)
    have c2 := (hre _).trans (hA 2)
    have t1' := abs_add_le ((Acoef g 0 X).re + (Acoef g 1 X).re / 4) ((Acoef g 2 X).re / 4)
    have t2' := abs_add_le (Acoef g 0 X).re ((Acoef g 1 X).re / 4)
    rw [abs_div, abs_of_pos (by norm_num : (0:ℝ) < 4)] at t1' t2'
    linarith
  have hb : ∀ i, |(Bcoef g i X).re| ≤ w * ρ := fun i => (hre _).trans (hB i)
  have key := core (m := m) (w := w) (ρ := ρ) (ζ := ‖Z‖) (E := E) (a := a) (u := u) (v := v)
    (z0 := Z 0) (z1 := Z 1) (z2 := Z 2) (z3 := Z 3)
    (x0 := (Pt n t1 t2 (P4 m p) - Z) 0) (x1 := (Pt n t1 t2 (P4 m p) - Z) 1)
    (x2 := (Pt n t1 t2 (P4 m p) - Z) 2) (x3 := (Pt n t1 t2 (P4 m p) - Z) 3)
    hm hw0 hρ hE ha haE hsh (abs_coord_le Z 0) (abs_coord_le Z 1) (abs_coord_le Z 2)
    (abs_coord_le Z 3) ha0 (hb 0) (hb 1) (hb 2)
    (by rw [PiLp.sub_apply, y0]) (by rw [PiLp.sub_apply, y1]) (by rw [PiLp.sub_apply, y2])
    (by rw [PiLp.sub_apply, y3])
  rw [← sw_eq, hEa] at key
  set M := max (-sw g m (X, Pt n t1 t2 (P4 m p) - Z)) 0 with hMdef
  have hM0 : 0 ≤ M := le_max_right _ _
  set H := (1 + |⟪n, p⟫|) ^ 2 * (1 + |u|) ^ 2 * (1 + |v|) ^ 2 with hHdef
  have hHw : H * hw n t1 t2 p = 1 := by
    have e1 := inv_sq_w ⟪n, p⟫
    have e2 := inv_sq_w u
    have e3 := inv_sq_w v
    unfold hw
    rw [hHdef, ← hudef, ← hvdef]
    calc _ = ((1 + |⟪n, p⟫|) ^ (-2 : ℝ) * (1 + |⟪n, p⟫|) ^ 2)
          * ((1 + |u|) ^ (-2 : ℝ) * (1 + |u|) ^ 2) * ((1 + |v|) ^ (-2 : ℝ) * (1 + |v|) ^ 2) := by
          ring
      _ = 1 := by rw [e1, e2, e3]; ring
  have hmf : mf m n p ^ 2 = 4 * a / E ^ 3 / (2 * π) ^ 3 := by
    unfold mf
    rw [Real.sq_sqrt (by positivity), hadef, hEdef]
    ring
  have hhw0 : 0 ≤ hw n t1 t2 p := (hw_pos n t1 t2 p).le
  have step : 4 * a / E ^ 3 * M = 4 * a / E ^ 3 * M * H * hw n t1 t2 p := by
    rw [mul_assoc (4 * a / E ^ 3 * M), hHw, mul_one]
  have hk := mul_le_mul_of_nonneg_right key hhw0
  rw [← step] at hk
  have hπ : 0 < (2 * π) ^ 3 := by positivity
  rw [hmf]
  have e : M * (4 * a / E ^ 3 / (2 * π) ^ 3) = 4 * a / E ^ 3 * M / (2 * π) ^ 3 := by ring
  rw [e, div_le_iff₀ hπ]
  have e2 : w * (1 + ρ) ^ 10 * (Kc m / (2 * π) ^ 3) * (1 + ‖Z‖) ^ 10 * hw n t1 t2 p
      * (2 * π) ^ 3 = w * Kc m * ((1 + ρ) * (1 + ‖Z‖)) ^ 10 * hw n t1 t2 p := by
    field_simp
  rw [e2]; exact hk

end Pointwise

section Final
variable (g : SchwartzMap V4 ℂ) (m : ℝ) (n t1 t2 : V3)

/-- The Schwartz moment `(1 + |Z|)^10 |f(Z)|²` is integrable. -/
lemma fourier_moment_int (f : SchwartzMap V4 ℂ) :
    Integrable (fun Z : V4 => (1 + ‖Z‖) ^ 10 * ‖f Z‖ ^ 2) := by
  obtain ⟨C, hC, h⟩ := schwartz_decay f 15
  obtain ⟨C0, hC0, h0⟩ := schwartz_decay f 0
  have hI : Integrable (fun z : V4 => (1 + ‖z‖) ^ (-((5 : ℕ) : ℝ))) :=
    integrable_one_add_norm (by simp; norm_num)
  have hfc := f.continuous
  refine (hI.const_mul (C * C0)).mono' (by fun_prop) (ae_of_all _ fun Z => ?_)
  have hZ : 0 < 1 + ‖Z‖ := by positivity
  rw [rpow_neg_eq _ hZ 5, Real.norm_of_nonneg (by positivity)]
  have a1 := h Z
  have a0 := h0 Z
  simp only [pow_zero, one_mul] at a0
  have e : (1 + ‖Z‖) ^ 10 * ‖f Z‖ ^ 2 * (1 + ‖Z‖) ^ 5 = ((1 + ‖Z‖) ^ 15 * ‖f Z‖) * ‖f Z‖ := by
    ring
  rw [mul_one_div, le_div_iff₀ (by positivity), e]
  exact mul_le_mul a1 a0 (norm_nonneg _) hC

/-- **C is finite**: the paper's moment hypothesis (degree 10) gives the integrability
needed in `thm1_conv`. -/
theorem iCV_of_moments (hg : ∀ x, conj (g x) = g x) (hm : 0 < m) (hn : ‖n‖ = 1)
    (hframe : ∀ p : V3, ‖p‖ ^ 2 = ⟪n, p⟫ ^ 2 + ⟪t1, p⟫ ^ 2 + ⟪t2, p⟫ ^ 2)
    (ρ : V4 → ℝ) (hρ0 : ∀ X, 0 ≤ ρ X)
    (hAB : ∀ᵐ X, ∀ i, ‖Acoef g i X‖ ≤ (g X * g X).re * ρ X ∧
      ‖Bcoef g i X‖ ≤ (g X * g X).re * ρ X)
    (hmom : Integrable (fun X => (g X * g X).re * (1 + ρ X) ^ 10)) :
    Integrable (fun θ => max (sw g m θ) 0 * (∫ p, ‖Vd g m n t1 t2 θ p‖ ^ 2)
      + max (-sw g m θ) 0 * (∫ p, ‖Ve g m n t1 t2 θ p‖ ^ 2)) (volume.prod volume) := by
  set K := Kc m / (2 * π) ^ 3 with hK
  have hf1 : Integrable (fun X => (g X * g X).re * (1 + ρ X) ^ 10 * K) := hmom.mul_const K
  have hf2 := fourier_moment_int (𝓕 g)
  have hF : Integrable (fun q : (V4 × V4) × V3 =>
      ((g q.1.1 * g q.1.1).re * (1 + ρ q.1.1) ^ 10 * K * ((1 + ‖q.1.2‖) ^ 10 * ‖(𝓕 g) q.1.2‖ ^ 2))
        * hw n t1 t2 q.2) ((volume.prod volume).prod volume) :=
    (hf1.mul_prod hf2).mul_prod (hw_integrable n t1 t2 hframe)
  have hAB' : ∀ᵐ q ∂((volume : Measure (V4 × V4)).prod (volume : Measure V3)),
      ∀ i, ‖Acoef g i q.1.1‖ ≤ (g q.1.1 * g q.1.1).re * ρ q.1.1 ∧
        ‖Bcoef g i q.1.1‖ ≤ (g q.1.1 * g q.1.1).re * ρ q.1.1 :=
    QuasiMeasurePreserving.ae Measure.quasiMeasurePreserving_fst
      (QuasiMeasurePreserving.ae Measure.quasiMeasurePreserving_fst hAB)
  have hsc := sw_cont g m
  have hy : Continuous (fun p => Pt n t1 t2 (P4 m p)) := (Pt_cont n t1 t2).comp (P4_cont m)
  -- electron term
  set Ge : (V4 × V4) × V3 → ℝ := fun q => max (-sw g m q.1) 0 * ‖Ve g m n t1 t2 q.1 q.2‖ ^ 2
    with hGe
  have hGem : AEStronglyMeasurable Ge ((volume.prod volume).prod volume) :=
    (((hsc.comp continuous_fst).neg.max continuous_const).measurable.mul
      ((Ve_meas g m n t1 t2).norm.pow_const 2)).aestronglyMeasurable
  have hGe_int : Integrable Ge ((volume.prod volume).prod volume) := by
    have hmp : MeasurePreserving (shear fun p => Pt n t1 t2 (P4 m p))
        ((volume.prod volume).prod volume) ((volume.prod volume).prod volume) := shear_mp _ hy
    refine (hmp.integrable_comp hGem).1 (hF.mono' (hGem.comp_measurePreserving hmp) ?_)
    filter_upwards [hAB'] with q hq
    obtain ⟨⟨X, Z⟩, p⟩ := q
    have hA : ∀ i, ‖Acoef g i X‖ ≤ (g X * g X).re * ρ X := fun i => (hq i).1
    have hB : ∀ i, ‖Bcoef g i X‖ ≤ (g X * g X).re * ρ X := fun i => (hq i).2
    have hb := pw_bound g m n t1 t2 hg hm hn hframe X (hρ0 X) hA hB Z p
    have hval : (Ge ∘ shear fun p => Pt n t1 t2 (P4 m p)) ((X, Z), p)
        = max (-sw g m (X, Pt n t1 t2 (P4 m p) - Z)) 0 * mf m n p ^ 2 * ‖(𝓕 g) Z‖ ^ 2 := by
      simp only [Function.comp_apply, shear, hGe, Ve, sub_sub_cancel, norm_mul, Circle.norm_coe,
        mul_one, Complex.norm_real, RCLike.norm_conj, Real.norm_eq_abs, mul_pow, sq_abs,
        SchwartzMap.fourier_coe]
      ring
    rw [hval, Real.norm_of_nonneg (by positivity)]
    have := mul_le_mul_of_nonneg_right hb (sq_nonneg ‖(𝓕 g) Z‖)
    calc _ ≤ _ := this
      _ = _ := by ring
  -- positron term
  set Gd : (V4 × V4) × V3 → ℝ := fun q => max (sw g m q.1) 0 * ‖Vd g m n t1 t2 q.1 q.2‖ ^ 2
    with hGd
  have hGdm : AEStronglyMeasurable Gd ((volume.prod volume).prod volume) :=
    (((hsc.comp continuous_fst).max continuous_const).measurable.mul
      ((Vd_meas g m n t1 t2).norm.pow_const 2)).aestronglyMeasurable
  have hGd_int : Integrable Gd ((volume.prod volume).prod volume) := by
    have hmp : MeasurePreserving (shear fun p => -Pt n t1 t2 (P4 m p))
        ((volume.prod volume).prod volume) ((volume.prod volume).prod volume) :=
      shear_mp _ hy.neg
    refine (hmp.integrable_comp hGdm).1 (hF.mono' (hGdm.comp_measurePreserving hmp) ?_)
    filter_upwards [hAB'] with q hq
    obtain ⟨⟨X, Z⟩, p⟩ := q
    have hA : ∀ i, ‖Acoef g i X‖ ≤ (g X * g X).re * ρ X := fun i => (hq i).1
    have hB : ∀ i, ‖Bcoef g i X‖ ≤ (g X * g X).re * ρ X := fun i => (hq i).2
    have hb := pw_bound g m n t1 t2 hg hm hn hframe X (hρ0 X) hA hB (-Z) p
    rw [norm_neg] at hb
    have hodd : sw g m (X, -Pt n t1 t2 (P4 m p) - Z) = -sw g m (X, Pt n t1 t2 (P4 m p) - -Z) := by
      rw [← sw_odd]; congr 2; abel
    have hval : (Gd ∘ shear fun p => -Pt n t1 t2 (P4 m p)) ((X, Z), p)
        = max (-sw g m (X, Pt n t1 t2 (P4 m p) - -Z)) 0 * mf m n p ^ 2 * ‖(𝓕 g) Z‖ ^ 2 := by
      simp only [Function.comp_apply, shear, hGd]
      rw [hodd]
      simp only [Vd, sub_sub_cancel, norm_mul, norm_neg, Circle.norm_coe,
        mul_one, Complex.norm_real, Real.norm_eq_abs, mul_pow, sq_abs, SchwartzMap.fourier_coe]
      ring
    rw [hval, Real.norm_of_nonneg (by positivity)]
    have := mul_le_mul_of_nonneg_right hb (sq_nonneg ‖(𝓕 g) Z‖)
    calc _ ≤ _ := this
      _ = _ := by ring
  refine (hGd_int.integral_prod_left.add hGe_int.integral_prod_left).congr
    (ae_of_all _ fun θ => ?_)
  simp only [hGd, hGe, integral_const_mul, Pi.add_apply]


open FNE.CAR FNE.CAR.CARSystem in
/-- **Paper II (2.5), Theorem 1, full form.** For a real Schwartz window g whose kernel
coefficients are controlled by a weight κ with a finite degree-10 moment under w = g², and
orthonormal orbitals with a finite third energy moment, the null-stress expectation is bounded
below by minus a finite constant C (the integral on the left). No hypothesis on C remains. -/
theorem thm1_full {𝒜 : Type*} [Ring 𝒜] [StarRing 𝒜] [Algebra ℂ 𝒜] [StarModule ℂ 𝒜]
    {ιe ιd : Type*} [Fintype ιe] [DecidableEq ιe] [Fintype ιd] [DecidableEq ιd]
    (S : CARSystem (ιe ⊕ ιd) 𝒜) (ρ : State 𝒜)
    (hg : ∀ x, conj (g x) = g x) (hm : 0 < m) (hn : ‖n‖ = 1)
    (hframe : ∀ p : V3, ‖p‖ ^ 2 = ⟪n, p⟫ ^ 2 + ⟪t1, p⟫ ^ 2 + ⟪t2, p⟫ ^ 2)
    (κ : V4 → ℝ) (hκ0 : ∀ X, 0 ≤ κ X)
    (hAB : ∀ᵐ X, ∀ i, ‖Acoef g i X‖ ≤ (g X * g X).re * κ X ∧
      ‖Bcoef g i X‖ ≤ (g X * g X).re * κ X)
    (hmom : Integrable (fun X => (g X * g X).re * (1 + κ X) ^ 10))
    (ψe : ιe → V3 → ℂ) (ψd : ιd → V3 → ℂ)
    (hψe : ∀ i, MemLp (ψe i) 2) (hψd : ∀ j, MemLp (ψd j) 2)
    (hone : ∀ i i', ∫ p, conj (ψe i p) * ψe i' p = if i = i' then 1 else 0)
    (hond : ∀ j j', ∫ p, conj (ψd j p) * ψd j' p = if j = j' then 1 else 0)
    (hme : ∀ i, Integrable (fun p => ‖ψe i p‖ ^ 2 * (1 + ‖p‖) ^ 3))
    (hmd : ∀ j, Integrable (fun p => ‖ψd j p‖ ^ 2 * (1 + ‖p‖) ^ 3)) :
    -∫ θ, (max (sw g m θ) 0 * (∫ p, ‖Vd g m n t1 t2 θ p‖ ^ 2)
        + max (-sw g m θ) 0 * (∫ p, ‖Ve g m n t1 t2 θ p‖ ^ 2)) ∂(volume.prod volume)
      ≤ (ρ.ω (S.stress (Amat (Fw n t1 t2 g) m n ψe) (Amat (Fw n t1 t2 g) m n ψd)
          (Bmat (Fw n t1 t2 g) m n ψe ψd))).re :=
  thm1_moment g m n t1 t2 S ρ hg hm hn hframe ψe ψd hψe hψd hone hond hme hmd
    (iCV_of_moments g m n t1 t2 hg hm hn hframe κ hκ0 hAB hmom)

end Final

end FNE.PaperIIThm1Link
