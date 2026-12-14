import FNE.PaperIIThm1C
import FNE.CCoreU
import Mathlib.Analysis.SpecialFunctions.Pow.Integral

/-!
# Paper II, Theorem 1: a bound on C that is uniform in the mass

For masses `0 < m ≤ 1` the constant `C` of Theorem 1 is bounded by an explicit product of
three integrals that do not depend on `m`: an X-moment of the window, a Schwartz moment of its
Fourier transform, and a momentum weight `hu = hw + sing` whose singular part
`sing p = ‖p‖⁻² (1 + ‖p‖)⁻²` is integrable in three dimensions. This is the uniformity the
paper's dilation argument uses ("using uniformity for masses rm").
-/

open MeasureTheory Real ComplexConjugate
open scoped FourierTransform RealInnerProductSpace

namespace FNE.PaperIIThm1Link
open FNE.PaperIIKernel FNE.PaperIIThm1Fourier LineDeriv FNE.PaperIIThm1C

section Sing

/-- The singular momentum weight `‖p‖⁻² (1 + ‖p‖)⁻²` (equal to 0 at `p = 0`). -/
noncomputable def sing (p : V3) : ℝ := (‖p‖ ^ 2)⁻¹ * ((1 + ‖p‖) ^ 2)⁻¹

lemma sing_nonneg (p : V3) : 0 ≤ sing p := by unfold sing; positivity

lemma rpow_neg_two' (x : ℝ) (hx : 0 ≤ x) : x ^ (-2 : ℝ) = (x ^ 2)⁻¹ := by
  rw [Real.rpow_neg hx, Real.rpow_two]

lemma sing_meas : Measurable sing := by unfold sing; fun_prop

lemma sing_tail (x : ℝ) (hx : 1 ≤ x) :
    (x ^ 2)⁻¹ * ((1 + x) ^ 2)⁻¹ ≤ 4 * ((1 + x) ^ 4)⁻¹ := by
  have hx0 : 0 < x := by linarith
  have e1 : (x ^ 2)⁻¹ * ((1 + x) ^ 2)⁻¹ = 1 / (x ^ 2 * (1 + x) ^ 2) := by
    rw [one_div, mul_inv]
  have e2 : 4 * ((1 + x) ^ 4)⁻¹ = 4 / (1 + x) ^ 4 := by rw [div_eq_mul_inv]
  rw [e1, e2, div_le_div_iff₀ (by positivity) (by positivity)]
  have h : (1 + x) ^ 2 ≤ (2 * x) ^ 2 := pow_le_pow_left₀ (by positivity) (by linarith) 2
  have h2 := mul_le_mul_of_nonneg_right h (by positivity : (0:ℝ) ≤ (1 + x) ^ 2)
  calc 1 * (1 + x) ^ 4 = (1 + x) ^ 2 * (1 + x) ^ 2 := by ring
    _ ≤ (2 * x) ^ 2 * (1 + x) ^ 2 := h2
    _ = 4 * (x ^ 2 * (1 + x) ^ 2) := by ring

/-- `‖p‖⁻² (1 + ‖p‖)⁻²` is integrable on three-dimensional momentum space. -/
lemma sing_integrable : Integrable sing := by
  have hd : 1 ≤ Module.finrank ℝ V3 := by simp
  have h1 : IntegrableOn sing (Metric.ball 0 1) := by
    refine integrableOn_ball_of_norm_le_rpow (μ := volume) (C := 1) (α := 2) hd
      (by simp; norm_num) (ae_of_all _ fun p => ?_) sing_meas.aestronglyMeasurable
    rw [Real.norm_of_nonneg (sing_nonneg p), rpow_neg_two' _ (norm_nonneg _), one_mul]
    unfold sing
    have : ((1 + ‖p‖) ^ 2)⁻¹ ≤ 1 := inv_le_one_of_one_le₀ (by nlinarith [norm_nonneg p])
    exact mul_le_of_le_one_right (by positivity) this
  have h2 : IntegrableOn sing (Metric.ball (0 : V3) 1)ᶜ := by
    have hI : Integrable (fun p : V3 => (1 + ‖p‖) ^ (-((4 : ℕ) : ℝ))) :=
      integrable_one_add_norm (by simp; norm_num)
    refine (hI.const_mul 4).integrableOn.mono' sing_meas.aestronglyMeasurable.restrict ?_
    refine (ae_restrict_iff' measurableSet_ball.compl).2 (ae_of_all _ fun p hp => ?_)
    have hp1 : 1 ≤ ‖p‖ := by simpa [Metric.mem_ball, dist_zero_right] using hp
    have hq : 0 < 1 + ‖p‖ := by positivity
    rw [Real.norm_of_nonneg (sing_nonneg p), Real.rpow_neg hq.le, Real.rpow_natCast]
    exact sing_tail ‖p‖ hp1
  have := h1.union h2
  rwa [Set.union_compl_self, integrableOn_univ] at this

end Sing

section Frame
variable (n t1 t2 : V3)

lemma prod_ge_alg {x a b c : ℝ} (hx : 0 ≤ x) (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c)
    (hn2 : x ^ 2 = a ^ 2 + b ^ 2 + c ^ 2) : 1 + x ≤ (1 + a) * (1 + b) * (1 + c) := by
  have hle : x ≤ a + b + c := by
    rw [← pow_le_pow_iff_left₀ hx (by positivity) two_ne_zero, hn2]
    nlinarith [mul_nonneg ha hb, mul_nonneg hb hc, mul_nonneg ha hc]
  have e : (1 + a) * (1 + b) * (1 + c) = 1 + (a + b + c) + (a * b + b * c + a * c) + a * b * c := by
    ring
  have h3 : 0 ≤ a * b + b * c + a * c := by positivity
  have h4 : 0 ≤ a * b * c := by positivity
  rw [e]; linarith

lemma inv_prod_alg {a b c : ℝ} (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c) :
    (1 + a) ^ (-2 : ℝ) * (1 + b) ^ (-2 : ℝ) * (1 + c) ^ (-2 : ℝ)
      = (((1 + a) * (1 + b) * (1 + c)) ^ 2)⁻¹ := by
  rw [rpow_neg_two' _ (by positivity), rpow_neg_two' _ (by positivity),
    rpow_neg_two' _ (by positivity), mul_pow, mul_pow, mul_inv, mul_inv]

lemma hw_le (hframe : ∀ p : V3, ‖p‖ ^ 2 = ⟪n, p⟫ ^ 2 + ⟪t1, p⟫ ^ 2 + ⟪t2, p⟫ ^ 2) (p : V3) :
    hw n t1 t2 p ≤ ((1 + ‖p‖) ^ 2)⁻¹ := by
  have hn2 : ‖p‖ ^ 2 = |⟪n, p⟫| ^ 2 + |⟪t1, p⟫| ^ 2 + |⟪t2, p⟫| ^ 2 := by
    rw [hframe p, sq_abs, sq_abs, sq_abs]
  have hprod := prod_ge_alg (norm_nonneg p) (abs_nonneg _) (abs_nonneg _) (abs_nonneg _) hn2
  unfold hw
  rw [inv_prod_alg (abs_nonneg _) (abs_nonneg _) (abs_nonneg _)]
  exact inv_anti₀ (by positivity) (pow_le_pow_left₀ (by positivity) hprod 2)

/-- The mass-independent momentum weight. -/
noncomputable def hu (p : V3) : ℝ := hw n t1 t2 p + sing p

lemma hu_integrable (hframe : ∀ p : V3, ‖p‖ ^ 2 = ⟪n, p⟫ ^ 2 + ⟪t1, p⟫ ^ 2 + ⟪t2, p⟫ ^ 2) :
    Integrable (hu n t1 t2) :=
  (hw_integrable n t1 t2 hframe).add sing_integrable

lemma hu_nonneg (p : V3) : 0 ≤ hu n t1 t2 p :=
  add_nonneg (hw_pos n t1 t2 p).le (sing_nonneg p)

end Frame

/-- The mass-independent shell constant. -/
def Ku : ℝ := 2557294092

section Pointwise
variable (g : SchwartzMap V4 ℂ) (m : ℝ) (n t1 t2 : V3)

/-- Mass-uniform pointwise majorant on the shifted shell, for `0 < m ≤ 1` and `p ≠ 0`. -/
lemma pw_bound_u (hg : ∀ x, conj (g x) = g x) (hm : 0 < m) (hm1 : m ≤ 1) (hn : ‖n‖ = 1)
    (hframe : ∀ p : V3, ‖p‖ ^ 2 = ⟪n, p⟫ ^ 2 + ⟪t1, p⟫ ^ 2 + ⟪t2, p⟫ ^ 2)
    {ρ : ℝ} (X : V4) (hρ : 0 ≤ ρ)
    (hA : ∀ i, ‖Acoef g i X‖ ≤ (g X * g X).re * ρ) (hB : ∀ i, ‖Bcoef g i X‖ ≤ (g X * g X).re * ρ)
    (Z : V4) (p : V3) (hp : p ≠ 0) :
    max (-sw g m (X, Pt n t1 t2 (P4 m p) - Z)) 0 * mf m n p ^ 2
      ≤ ((g X * g X).re * (1 + ρ) ^ 10) * (Ku / (2 * π) ^ 3) * (1 + ‖Z‖) ^ 10
        * hu n t1 t2 p := by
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
  have hpE : ‖p‖ ≤ E := norm_le_En m p
  have hp0 : 0 < ‖p‖ := norm_pos_iff.2 hp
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
  have key := core_u (m := m) (w := w) (ρ := ρ) (ζ := ‖Z‖) (E := E) (a := a) (u := u) (v := v)
    (z0 := Z 0) (z1 := Z 1) (z2 := Z 2) (z3 := Z 3)
    (x0 := (Pt n t1 t2 (P4 m p) - Z) 0) (x1 := (Pt n t1 t2 (P4 m p) - Z) 1)
    (x2 := (Pt n t1 t2 (P4 m p) - Z) 2) (x3 := (Pt n t1 t2 (P4 m p) - Z) 3)
    hm.le hm1 hw0 hρ hE0 ha haE hsh (abs_coord_le Z 0) (abs_coord_le Z 1) (abs_coord_le Z 2)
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
  -- the factor (1 + 1/E²) hw is at most hu
  have hEinv : 1 / E ^ 2 ≤ (‖p‖ ^ 2)⁻¹ := by
    rw [one_div]; exact inv_anti₀ (by positivity) (pow_le_pow_left₀ hp0.le hpE 2)
  have hfac : (1 + 1 / E ^ 2) * hw n t1 t2 p ≤ hu n t1 t2 p := by
    unfold hu sing
    have h1 := hw_le n t1 t2 hframe p
    have h2 : 1 / E ^ 2 * hw n t1 t2 p ≤ (‖p‖ ^ 2)⁻¹ * ((1 + ‖p‖) ^ 2)⁻¹ :=
      mul_le_mul hEinv h1 hhw0 (by positivity)
    have e : (1 + 1 / E ^ 2) * hw n t1 t2 p = hw n t1 t2 p + 1 / E ^ 2 * hw n t1 t2 p := by ring
    rw [e]; linarith
  have hR : 0 ≤ w * Ku * ((1 + ρ) * (1 + ‖Z‖)) ^ 10 := by unfold Ku; positivity
  have hk2 : 4 * a / E ^ 3 * M ≤ w * Ku * ((1 + ρ) * (1 + ‖Z‖)) ^ 10 * hu n t1 t2 p := by
    calc 4 * a / E ^ 3 * M ≤ _ := hk
      _ = w * Ku * ((1 + ρ) * (1 + ‖Z‖)) ^ 10 * ((1 + 1 / E ^ 2) * hw n t1 t2 p) := by
          unfold Ku; ring
      _ ≤ _ := mul_le_mul_of_nonneg_left hfac hR
  have hπ : 0 < (2 * π) ^ 3 := by positivity
  rw [hmf]
  have e : M * (4 * a / E ^ 3 / (2 * π) ^ 3) = 4 * a / E ^ 3 * M / (2 * π) ^ 3 := by ring
  rw [e, div_le_iff₀ hπ]
  have e2 : w * (1 + ρ) ^ 10 * (Ku / (2 * π) ^ 3) * (1 + ‖Z‖) ^ 10 * hu n t1 t2 p
      * (2 * π) ^ 3 = w * Ku * ((1 + ρ) * (1 + ‖Z‖)) ^ 10 * hu n t1 t2 p := by
    field_simp
  rw [e2]; exact hk2

end Pointwise

section Final
variable (g : SchwartzMap V4 ℂ) (m : ℝ) (n t1 t2 : V3)

/-- Comparing an integral through the measure-preserving shear. -/
lemma int_le_shear {y : V3 → V4} (hy : Continuous y) {G F : (V4 × V4) × V3 → ℝ}
    (hGm : AEStronglyMeasurable G ((volume.prod volume).prod volume))
    (hF : Integrable F ((volume.prod volume).prod volume))
    (hb : ∀ᵐ q ∂((volume : Measure (V4 × V4)).prod (volume : Measure V3)),
      ‖G (shear y q)‖ ≤ F q) :
    Integrable G ((volume.prod volume).prod volume) ∧
      ∫ q, G q ∂((volume.prod volume).prod volume) ≤ ∫ q, F q ∂((volume.prod volume).prod volume) := by
  have hmp : MeasurePreserving (shear y) ((volume.prod volume).prod volume)
      ((volume.prod volume).prod volume) := shear_mp y hy
  have hGs : Integrable (G ∘ shear y) ((volume.prod volume).prod volume) :=
    hF.mono' (hGm.comp_measurePreserving hmp) hb
  refine ⟨(hmp.integrable_comp hGm).1 hGs, ?_⟩
  have e : ∫ q, G (shear y q) ∂((volume.prod volume).prod volume)
      = ∫ q, G q ∂((volume.prod volume).prod volume) := by
    have := integral_map hmp.aemeasurable (f := G) (by rw [hmp.map_eq]; exact hGm)
    rw [hmp.map_eq] at this; exact this.symm
  rw [← e]
  refine integral_mono_ae hGs hF ?_
  filter_upwards [hb] with q hq
  rw [Real.norm_eq_abs] at hq
  exact (le_abs_self _).trans hq

/-- **C is bounded uniformly in the mass.** For `0 < m ≤ 1` the Theorem 1 constant is at most
twice the product of three `m`-independent integrals. -/
theorem C_le_uniform (hg : ∀ x, conj (g x) = g x) (hm : 0 < m) (hm1 : m ≤ 1) (hn : ‖n‖ = 1)
    (hframe : ∀ p : V3, ‖p‖ ^ 2 = ⟪n, p⟫ ^ 2 + ⟪t1, p⟫ ^ 2 + ⟪t2, p⟫ ^ 2)
    (ρ : V4 → ℝ) (hρ0 : ∀ X, 0 ≤ ρ X)
    (hAB : ∀ᵐ X, ∀ i, ‖Acoef g i X‖ ≤ (g X * g X).re * ρ X ∧
      ‖Bcoef g i X‖ ≤ (g X * g X).re * ρ X)
    (hmom : Integrable (fun X => (g X * g X).re * (1 + ρ X) ^ 10)) :
    ∫ θ, (max (sw g m θ) 0 * (∫ p, ‖Vd g m n t1 t2 θ p‖ ^ 2)
      + max (-sw g m θ) 0 * (∫ p, ‖Ve g m n t1 t2 θ p‖ ^ 2)) ∂(volume.prod volume)
      ≤ 2 * (((∫ X, (g X * g X).re * (1 + ρ X) ^ 10) * (Ku / (2 * π) ^ 3))
          * (∫ Z, (1 + ‖Z‖) ^ 10 * ‖(𝓕 g) Z‖ ^ 2)) * ∫ p, hu n t1 t2 p := by
  set K := Ku / (2 * π) ^ 3 with hK
  set f1 : V4 → ℝ := fun X => (g X * g X).re * (1 + ρ X) ^ 10 * K with hf1def
  set f2 : V4 → ℝ := fun Z => (1 + ‖Z‖) ^ 10 * ‖(𝓕 g) Z‖ ^ 2 with hf2def
  have hf1 : Integrable f1 := hmom.mul_const K
  have hf2 : Integrable f2 := fourier_moment_int (𝓕 g)
  set F : (V4 × V4) × V3 → ℝ := fun q => (f1 q.1.1 * f2 q.1.2) * hu n t1 t2 q.2 with hFdef
  have hF : Integrable F ((volume.prod volume).prod volume) :=
    (hf1.mul_prod hf2).mul_prod (hu_integrable n t1 t2 hframe)
  have hFint : ∫ q, F q ∂((volume.prod volume).prod volume)
      = ((∫ X, (g X * g X).re * (1 + ρ X) ^ 10) * K) * (∫ Z, f2 Z) * ∫ p, hu n t1 t2 p := by
    rw [hFdef, integral_prod_mul (fun z : V4 × V4 => f1 z.1 * f2 z.2) (hu n t1 t2),
      integral_prod_mul f1 f2, hf1def, integral_mul_const]
  have hAB' : ∀ᵐ q ∂((volume : Measure (V4 × V4)).prod (volume : Measure V3)),
      ∀ i, ‖Acoef g i q.1.1‖ ≤ (g q.1.1 * g q.1.1).re * ρ q.1.1 ∧
        ‖Bcoef g i q.1.1‖ ≤ (g q.1.1 * g q.1.1).re * ρ q.1.1 :=
    QuasiMeasurePreserving.ae Measure.quasiMeasurePreserving_fst
      (QuasiMeasurePreserving.ae Measure.quasiMeasurePreserving_fst hAB)
  have hne : ∀ᵐ q ∂((volume : Measure (V4 × V4)).prod (volume : Measure V3)), q.2 ≠ 0 :=
    QuasiMeasurePreserving.ae Measure.quasiMeasurePreserving_snd (Measure.ae_ne volume 0)
  have hsc := sw_cont g m
  have hy : Continuous (fun p => Pt n t1 t2 (P4 m p)) := (Pt_cont n t1 t2).comp (P4_cont m)
  -- electron term
  set Ge : (V4 × V4) × V3 → ℝ := fun q => max (-sw g m q.1) 0 * ‖Ve g m n t1 t2 q.1 q.2‖ ^ 2
    with hGe
  have hGem : AEStronglyMeasurable Ge ((volume.prod volume).prod volume) :=
    (((hsc.comp continuous_fst).neg.max continuous_const).measurable.mul
      ((Ve_meas g m n t1 t2).norm.pow_const 2)).aestronglyMeasurable
  have hGe_b := int_le_shear hy hGem hF (by
    filter_upwards [hAB', hne] with q hq hq0
    obtain ⟨⟨X, Z⟩, p⟩ := q
    have hA : ∀ i, ‖Acoef g i X‖ ≤ (g X * g X).re * ρ X := fun i => (hq i).1
    have hB : ∀ i, ‖Bcoef g i X‖ ≤ (g X * g X).re * ρ X := fun i => (hq i).2
    have hb := pw_bound_u g m n t1 t2 hg hm hm1 hn hframe X (hρ0 X) hA hB Z p hq0
    have hval : Ge (shear (fun p => Pt n t1 t2 (P4 m p)) ((X, Z), p))
        = max (-sw g m (X, Pt n t1 t2 (P4 m p) - Z)) 0 * mf m n p ^ 2 * ‖(𝓕 g) Z‖ ^ 2 := by
      simp only [shear, hGe, Ve, sub_sub_cancel, norm_mul, Circle.norm_coe,
        mul_one, Complex.norm_real, RCLike.norm_conj, Real.norm_eq_abs, mul_pow, sq_abs,
        SchwartzMap.fourier_coe]
      ring
    rw [hval, Real.norm_of_nonneg (by positivity)]
    have := mul_le_mul_of_nonneg_right hb (sq_nonneg ‖(𝓕 g) Z‖)
    calc _ ≤ _ := this
      _ = _ := by simp only [hFdef, hf1def, hf2def]; ring)
  -- positron term
  set Gd : (V4 × V4) × V3 → ℝ := fun q => max (sw g m q.1) 0 * ‖Vd g m n t1 t2 q.1 q.2‖ ^ 2
    with hGd
  have hGdm : AEStronglyMeasurable Gd ((volume.prod volume).prod volume) :=
    (((hsc.comp continuous_fst).max continuous_const).measurable.mul
      ((Vd_meas g m n t1 t2).norm.pow_const 2)).aestronglyMeasurable
  have hGd_b := int_le_shear (y := fun p => -Pt n t1 t2 (P4 m p)) hy.neg hGdm hF (by
    filter_upwards [hAB', hne] with q hq hq0
    obtain ⟨⟨X, Z⟩, p⟩ := q
    have hA : ∀ i, ‖Acoef g i X‖ ≤ (g X * g X).re * ρ X := fun i => (hq i).1
    have hB : ∀ i, ‖Bcoef g i X‖ ≤ (g X * g X).re * ρ X := fun i => (hq i).2
    have hb := pw_bound_u g m n t1 t2 hg hm hm1 hn hframe X (hρ0 X) hA hB (-Z) p hq0
    rw [norm_neg] at hb
    have hodd : sw g m (X, -Pt n t1 t2 (P4 m p) - Z) = -sw g m (X, Pt n t1 t2 (P4 m p) - -Z) := by
      rw [← sw_odd]; congr 2; abel
    have hval : Gd (shear (fun p => -Pt n t1 t2 (P4 m p)) ((X, Z), p))
        = max (-sw g m (X, Pt n t1 t2 (P4 m p) - -Z)) 0 * mf m n p ^ 2 * ‖(𝓕 g) Z‖ ^ 2 := by
      simp only [shear, hGd]
      rw [hodd]
      simp only [Vd, sub_sub_cancel, norm_mul, norm_neg, Circle.norm_coe,
        mul_one, Complex.norm_real, Real.norm_eq_abs, mul_pow, sq_abs, SchwartzMap.fourier_coe]
      ring
    rw [hval, Real.norm_of_nonneg (by positivity)]
    have := mul_le_mul_of_nonneg_right hb (sq_nonneg ‖(𝓕 g) Z‖)
    calc _ ≤ _ := this
      _ = _ := by simp only [hFdef, hf1def, hf2def]; ring)
  have hsplit : ∫ θ, (max (sw g m θ) 0 * (∫ p, ‖Vd g m n t1 t2 θ p‖ ^ 2)
      + max (-sw g m θ) 0 * (∫ p, ‖Ve g m n t1 t2 θ p‖ ^ 2)) ∂(volume.prod volume)
      = ∫ q, Gd q ∂((volume.prod volume).prod volume)
        + ∫ q, Ge q ∂((volume.prod volume).prod volume) := by
    rw [integral_prod Gd hGd_b.1, integral_prod Ge hGe_b.1,
      ← integral_add hGd_b.1.integral_prod_left hGe_b.1.integral_prod_left]
    refine integral_congr_ae (ae_of_all _ fun θ => ?_)
    simp only [hGd, hGe, integral_const_mul]
  rw [hsplit]
  have h2 := add_le_add hGd_b.2 hGe_b.2
  rw [hFint] at h2
  calc _ ≤ _ := h2
    _ = _ := by simp only [hf2def]; ring

end Final

end FNE.PaperIIThm1Link
