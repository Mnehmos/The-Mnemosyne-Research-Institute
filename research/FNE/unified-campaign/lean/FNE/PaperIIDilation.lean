import FNE.PaperIIThm1U

/-!
# Paper II: dilation of the window

For the normalised dilation `g_r(X) = r⁻² g(X / r)` of a Schwartz window, the multiplier, the
mode packets and the constant of Theorem 1 transform exactly:

* `sw_gr`: `s[g_r, m](X, ξ) = r⁻⁷ s[g, r m](X / r, r ξ)`;
* `fourier_gr`: `𝓕 g_r (k) = r² 𝓕 g (r k)`;
* `Ve_scale`, `Vd_scale`: packets at momentum `q / r` are `r³` times the mass `r m` packets;
* `C_dilate`: `C_m(g_r) = r⁻⁴ C_{r m}(g)`.

This is the paper's "dilation of (1)-(2) (mass becomes rm)".
-/

open MeasureTheory Real ComplexConjugate SchwartzMap LineDeriv
open scoped FourierTransform RealInnerProductSpace

namespace FNE.PaperIIThm1Link
open FNE.PaperIIKernel FNE.PaperIIThm1Fourier FNE.PaperIIThm1C

section Dilate
variable (r : ℝ) (hr : 0 < r) (g : SchwartzMap V4 ℂ)

noncomputable def sc (c : ℝ) (hc : c ≠ 0) : V4 ≃L[ℝ] V4 :=
  (LinearEquiv.smulOfNeZero ℝ V4 c hc).toContinuousLinearEquiv

lemma sc_apply (c : ℝ) (hc : c ≠ 0) (x : V4) : sc c hc x = c • x := rfl

/-- The normalised dilated window `g_r(X) = r⁻² g(X / r)`. -/
noncomputable def gr : SchwartzMap V4 ℂ :=
  ((r ^ 2)⁻¹ : ℂ) • compCLMOfContinuousLinearEquiv ℝ (sc r⁻¹ (inv_ne_zero hr.ne')) g

lemma gr_apply (x : V4) : gr r hr g x = ((r ^ 2)⁻¹ : ℂ) * g (r⁻¹ • x) := by
  simp [gr, sc_apply]

lemma gr_deriv (a : V4) : ∂_{a} (gr r hr g) = gr r hr (r⁻¹ • ∂_{a} g) := by
  simp only [gr]
  rw [lineDerivOp_smul, lineDerivOp_compCLMOfContinuousLinearEquiv, sc_apply,
    lineDerivOp_left_smul]

lemma gr_d1 (a x : V4) :
    (∂_{a} (gr r hr g)) x = ((r ^ 2)⁻¹ : ℂ) * ((r⁻¹ : ℂ) * (∂_{a} g) (r⁻¹ • x)) := by
  rw [gr_deriv, gr_apply, SchwartzMap.smul_apply, Complex.real_smul]; push_cast; ring

lemma gr_d2 (a b x : V4) :
    (∂_{a} (∂_{b} (gr r hr g))) x
      = ((r ^ 2)⁻¹ : ℂ) * ((r⁻¹ : ℂ) * ((r⁻¹ : ℂ) * (∂_{a} (∂_{b} g)) (r⁻¹ • x))) := by
  rw [gr_deriv, gr_deriv, lineDerivOp_smul, gr_apply, SchwartzMap.smul_apply,
    SchwartzMap.smul_apply, Complex.real_smul, Complex.real_smul]
  push_cast; ring

lemma wD_gr (a b x : V4) :
    wD (gr r hr g) a b x = (((r ^ 6)⁻¹ : ℝ) : ℂ) * wD g a b (r⁻¹ • x) := by
  unfold wD
  rw [gr_d1, gr_d1, gr_d2, gr_apply]
  push_cast; ring

lemma wV_gr (a b x : V4) :
    wV (gr r hr g) a b x = (((r ^ 6)⁻¹ : ℝ) : ℂ) * wV g a b (r⁻¹ • x) := by
  unfold wV
  rw [gr_d1, gr_d1, gr_d2, gr_apply]
  push_cast; ring

lemma Acoef_gr (i : Fin 3) (X : V4) :
    Acoef (gr r hr g) i X = (((r ^ 6)⁻¹ : ℝ) : ℂ) * Acoef g i (r⁻¹ • X) := by
  unfold Acoef; rw [wD_gr, wV_gr]; ring

lemma Bcoef_gr (i : Fin 3) (X : V4) :
    Bcoef (gr r hr g) i X = (((r ^ 6)⁻¹ : ℝ) : ℂ) * Bcoef g i (r⁻¹ • X) := by
  unfold Bcoef; rw [wD_gr, wV_gr]; ring

lemma w_gr (X : V4) :
    (gr r hr g X * gr r hr g X).re = (r ^ 4)⁻¹ * (g (r⁻¹ • X) * g (r⁻¹ • X)).re := by
  rw [gr_apply]
  have : ((r ^ 2)⁻¹ : ℂ) * g (r⁻¹ • X) * (((r ^ 2)⁻¹ : ℂ) * g (r⁻¹ • X))
      = (((r ^ 4)⁻¹ : ℝ) : ℂ) * (g (r⁻¹ • X) * g (r⁻¹ • X)) := by push_cast; ring
  rw [this, Complex.re_ofReal_mul]

lemma sform_scale {r : ℝ} (hr0 : r ≠ 0) (m w a0 b1 b2 b3 x0 x1 x2 x3 : ℝ) :
    sform m ((r ^ 4)⁻¹ * w) ((r ^ 6)⁻¹ * a0) ((r ^ 6)⁻¹ * b1) ((r ^ 6)⁻¹ * b2) ((r ^ 6)⁻¹ * b3)
      x0 x1 x2 x3
      = (r ^ 7)⁻¹ * sform (r * m) w a0 b1 b2 b3 (r * x0) (r * x1) (r * x2) (r * x3) := by
  unfold sform; field_simp

/-- **Dilation of the multiplier**: `s[g_r, m](X, ξ) = r⁻⁷ s[g, r m](X / r, r ξ)`. -/
lemma sw_gr (m : ℝ) (X ξ : V4) :
    sw (gr r hr g) m (X, ξ) = (r ^ 7)⁻¹ * sw g (r * m) (r⁻¹ • X, r • ξ) := by
  rw [sw_eq, sw_eq, w_gr, Acoef_gr, Acoef_gr, Acoef_gr, Bcoef_gr, Bcoef_gr, Bcoef_gr]
  simp only [Complex.re_ofReal_mul, PiLp.smul_apply, smul_eq_mul]
  have e : ∀ A0 A1 A2 : ℝ, (r ^ 6)⁻¹ * A0 + (r ^ 6)⁻¹ * A1 / 4 + (r ^ 6)⁻¹ * A2 / 4
      = (r ^ 6)⁻¹ * (A0 + A1 / 4 + A2 / 4) := fun _ _ _ => by ring
  rw [e, sform_scale hr.ne']

lemma fourier_gr (k : V4) :
    𝓕 ((gr r hr g : V4 → ℂ)) k = (((r ^ 2 : ℝ)) : ℂ) * 𝓕 (g : V4 → ℂ) (r • k) := by
  rw [Real.fourier_eq, Real.fourier_eq]
  set f : V4 → ℂ := fun y => 𝐞 (-⟪r • y, k⟫) • (((r ^ 2)⁻¹ : ℂ) * g y) with hf
  have hpt : ∀ v : V4, 𝐞 (-⟪v, k⟫) • gr r hr g v = f (r⁻¹ • v) := by
    intro v; simp only [hf, gr_apply, smul_inv_smul₀ hr.ne']
  simp_rw [hpt]
  rw [Measure.integral_comp_inv_smul_of_nonneg volume f hr.le]
  have hf2 : ∀ y : V4, f y = ((r ^ 2)⁻¹ : ℂ) * (𝐞 (-⟪y, r • k⟫) • g y) := by
    intro y
    simp only [hf, Circle.smul_def, real_inner_smul_left, real_inner_smul_right]
    ring
  simp_rw [hf2]
  rw [integral_const_mul, finrank_euclideanSpace, Fintype.card_fin, Complex.real_smul]
  have hr0 : (r : ℂ) ≠ 0 := by exact_mod_cast hr.ne'
  push_cast
  field_simp

lemma En_scale (hr : 0 < r) (m : ℝ) (q : V3) : En m (r⁻¹ • q) = r⁻¹ * En (r * m) q := by
  unfold En
  rw [norm_smul, Real.norm_eq_abs, abs_inv, abs_of_pos hr]
  have e : m ^ 2 + (r⁻¹ * ‖q‖) ^ 2 = (r⁻¹) ^ 2 * ((r * m) ^ 2 + ‖q‖ ^ 2) := by
    field_simp
  rw [e, Real.sqrt_mul (sq_nonneg _), Real.sqrt_sq (inv_nonneg.2 hr.le)]

lemma lam_scale (hr : 0 < r) (m : ℝ) (n q : V3) : lam m n (r⁻¹ • q) = r⁻¹ * lam (r * m) n q := by
  unfold lam; rw [En_scale r hr, inner_smul_right]; ring

lemma Pt_scale (hr : 0 < r) (m : ℝ) (n t1 t2 q : V3) :
    Pt n t1 t2 (P4 m (r⁻¹ • q)) = r⁻¹ • Pt n t1 t2 (P4 (r * m) q) := by
  ext i
  fin_cases i <;>
    simp [Pt, P4, En_scale r hr, inner_smul_right] <;> ring

lemma mf_scale (hr : 0 < r) (m : ℝ) (n q : V3) : mf m n (r⁻¹ • q) = r * mf (r * m) n q := by
  unfold mf
  rw [lam_scale r hr, En_scale r hr]
  have e : 2 * (r⁻¹ * lam (r * m) n q) / (r⁻¹ * En (r * m) q) ^ 3 / (2 * π) ^ 3
      = r ^ 2 * (2 * lam (r * m) n q / En (r * m) q ^ 3 / (2 * π) ^ 3) := by
    simp only [div_eq_mul_inv, mul_pow, mul_inv, inv_pow, inv_inv]
    have hr0 : r ≠ 0 := hr.ne'
    field_simp
  rw [e, Real.sqrt_mul (sq_nonneg r), Real.sqrt_sq hr.le]

lemma Ve_scale (m : ℝ) (n t1 t2 : V3) (X Z : V4) (q : V3) :
    Ve (gr r hr g) m n t1 t2 (X, Z) (r⁻¹ • q)
      = (((r ^ 3 : ℝ)) : ℂ) * Ve g (r * m) n t1 t2 (r⁻¹ • X, r • Z) q := by
  unfold Ve
  dsimp only
  rw [mf_scale r hr, Pt_scale r hr, fourier_gr r hr g, smul_sub, smul_inv_smul₀ hr.ne',
    inner_smul_right, ← real_inner_smul_left]
  simp only [map_mul, Complex.conj_ofReal]
  push_cast; ring

lemma Vd_scale (m : ℝ) (n t1 t2 : V3) (X Z : V4) (q : V3) :
    Vd (gr r hr g) m n t1 t2 (X, Z) (r⁻¹ • q)
      = (((r ^ 3 : ℝ)) : ℂ) * Vd g (r * m) n t1 t2 (r⁻¹ • X, r • Z) q := by
  unfold Vd
  dsimp only
  rw [mf_scale r hr, Pt_scale r hr, fourier_gr r hr g, smul_sub, smul_neg,
    smul_inv_smul₀ hr.ne', inner_smul_right, ← real_inner_smul_left]
  push_cast; ring

lemma intVe_scale (m : ℝ) (n t1 t2 : V3) (X Z : V4) :
    ∫ p, ‖Ve (gr r hr g) m n t1 t2 (X, Z) p‖ ^ 2
      = r ^ 3 * ∫ q, ‖Ve g (r * m) n t1 t2 (r⁻¹ • X, r • Z) q‖ ^ 2 := by
  have h := Measure.integral_comp_inv_smul_of_nonneg volume
    (fun p => ‖Ve (gr r hr g) m n t1 t2 (X, Z) p‖ ^ 2) hr.le
  simp only [Ve_scale r hr g, norm_mul, Complex.norm_real, Real.norm_eq_abs, mul_pow, sq_abs,
    integral_const_mul, finrank_euclideanSpace, Fintype.card_fin, smul_eq_mul] at h
  have hr3 : 0 < r ^ 3 := by positivity
  have e : (r ^ 3) ^ 2 = r ^ 3 * r ^ 3 := by ring
  rw [e, mul_assoc] at h
  exact (mul_left_cancel₀ hr3.ne' h).symm

lemma intVd_scale (m : ℝ) (n t1 t2 : V3) (X Z : V4) :
    ∫ p, ‖Vd (gr r hr g) m n t1 t2 (X, Z) p‖ ^ 2
      = r ^ 3 * ∫ q, ‖Vd g (r * m) n t1 t2 (r⁻¹ • X, r • Z) q‖ ^ 2 := by
  have h := Measure.integral_comp_inv_smul_of_nonneg volume
    (fun p => ‖Vd (gr r hr g) m n t1 t2 (X, Z) p‖ ^ 2) hr.le
  simp only [Vd_scale r hr g, norm_mul, Complex.norm_real, Real.norm_eq_abs, mul_pow, sq_abs,
    integral_const_mul, finrank_euclideanSpace, Fintype.card_fin, smul_eq_mul] at h
  have hr3 : 0 < r ^ 3 := by positivity
  have e : (r ^ 3) ^ 2 = r ^ 3 * r ^ 3 := by ring
  rw [e, mul_assoc] at h
  exact (mul_left_cancel₀ hr3.ne' h).symm

/-- The integrand of the constant C. -/
noncomputable def Cfun (g : SchwartzMap V4 ℂ) (m : ℝ) (n t1 t2 : V3) (θ : V4 × V4) : ℝ :=
  max (sw g m θ) 0 * (∫ p, ‖Vd g m n t1 t2 θ p‖ ^ 2)
    + max (-sw g m θ) 0 * (∫ p, ‖Ve g m n t1 t2 θ p‖ ^ 2)

/-- The constant C of Theorem 1. -/
noncomputable def Cint (g : SchwartzMap V4 ℂ) (m : ℝ) (n t1 t2 : V3) : ℝ :=
  ∫ θ, Cfun g m n t1 t2 θ ∂(volume.prod volume)

lemma Cfun_scale (m : ℝ) (n t1 t2 : V3) (θ : V4 × V4) :
    Cfun (gr r hr g) m n t1 t2 θ = (r ^ 4)⁻¹ * Cfun g (r * m) n t1 t2 (r⁻¹ • θ.1, r • θ.2) := by
  obtain ⟨X, Z⟩ := θ
  unfold Cfun
  rw [sw_gr r hr g, intVe_scale r hr g, intVd_scale r hr g, ← mul_neg]
  have h7 : 0 ≤ (r ^ 7)⁻¹ := by positivity
  rw [← mul_zero (r ^ 7)⁻¹, ← mul_max_of_nonneg _ _ h7, ← mul_max_of_nonneg _ _ h7]
  have hr0 : r ≠ 0 := hr.ne'
  field_simp
  ring

/-- The scaling map `(X, Z) ↦ (X / r, r Z)` preserves Lebesgue measure on `V4 × V4`. -/
lemma T_mp (hr : 0 < r) : MeasurePreserving (Prod.map (fun X : V4 => r⁻¹ • X) (fun Z : V4 => r • Z))
    (volume.prod volume) (volume.prod volume) := by
  have hf : Measurable (fun X : V4 => r⁻¹ • X) := measurable_const_smul _
  have hg : Measurable (fun Z : V4 => r • Z) := measurable_const_smul _
  refine ⟨hf.prodMap hg, ?_⟩
  have h1 : Measure.map (fun X : V4 => r⁻¹ • X) volume = ENNReal.ofReal (r ^ 4) • volume := by
    rw [Measure.map_addHaar_smul volume (inv_ne_zero hr.ne'), finrank_euclideanSpace,
      Fintype.card_fin, inv_pow, inv_inv, abs_of_pos (by positivity)]
  have h2 : Measure.map (fun Z : V4 => r • Z) volume = ENNReal.ofReal ((r ^ 4)⁻¹) • volume := by
    rw [Measure.map_addHaar_smul volume hr.ne', finrank_euclideanSpace,
      Fintype.card_fin, abs_of_pos (by positivity)]
  rw [← Measure.map_prod_map volume volume hf hg, h1, h2, Measure.prod_smul_left,
    Measure.prod_smul_right, smul_smul, ← ENNReal.ofReal_mul (by positivity),
    mul_inv_cancel₀ (pow_ne_zero 4 hr.ne'), ENNReal.ofReal_one, one_smul]

/-- **Dilation identity**: `C_m(g_r) = r⁻⁴ C_{r m}(g)`. -/
theorem C_dilate (m : ℝ) (n t1 t2 : V3) :
    Cint (gr r hr g) m n t1 t2 = (r ^ 4)⁻¹ * Cint g (r * m) n t1 t2 := by
  obtain ⟨F, hF⟩ : ∃ F, F = Cfun g (r * m) n t1 t2 := ⟨_, rfl⟩
  obtain ⟨T, hT⟩ : ∃ T, T = Prod.map (fun X : V4 => r⁻¹ • X) (fun Z : V4 => r • Z) := ⟨_, rfl⟩
  have hfun : Cfun (gr r hr g) m n t1 t2 = fun θ => (r ^ 4)⁻¹ * F (T θ) := by
    funext θ; rw [Cfun_scale r hr g, hF, hT]; rfl
  have hemb : MeasurableEmbedding T := by
    rw [hT]
    exact ((Homeomorph.smulOfNeZero r⁻¹ (inv_ne_zero hr.ne')).prodCongr
      (Homeomorph.smulOfNeZero r hr.ne')).measurableEmbedding
  have hmp : MeasurePreserving T (volume.prod volume) (volume.prod volume) := by
    rw [hT]; exact T_mp r hr
  unfold Cint
  rw [hfun, integral_const_mul, hmp.integral_comp hemb F, hF]

end Dilate

end FNE.PaperIIThm1Link
