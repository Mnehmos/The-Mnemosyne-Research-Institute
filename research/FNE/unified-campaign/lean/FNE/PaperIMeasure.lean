/-
# Paper I, Eq. (3) → Eq. (4): the light-cone change of variables on ℝ³

Coordinates p = ((p_x, p_y), p_z) ∈ (ℝ × ℝ) × ℝ. For m ≥ 0 let
D = {(a, b) : a > 0, b > 0, 4ab > m²} and r(a, b) = √(4ab - m²).
Then (a, b, θ) ↦ ((r cos θ, r sin θ), b - a) has Jacobian 2(a + b) = 2E, i.e. d³p = 2E da db dθ:

* `lightcone_integral` : ∫ G = ∫_{(a,b) ∈ D} 2(a + b) • ∫_{θ ∈ (-π, π)} G((r cos θ, r sin θ), b - a)
  for every integrable G on ℝ³.
* `energy_on_shell`    : E = √(|p|² + m²) = a + b and (E - p_z)/2 = a, (E + p_z)/2 = b at these points.
* `eq4`                : Eq. (4) (scalar part, the spinor factor w taken out by `AU_eq`).
* `psiA_eq_ph`         : for h vanishing off D this is `PaperIKernel.ph`, the input of `kernel_reduction`.
-/
import Mathlib.Analysis.SpecialFunctions.PolarCoord
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.MeasureTheory.Integral.Prod
import FNE.PaperIKernel

open MeasureTheory Real Set

noncomputable section

namespace FNE.PaperIMeasure

variable (m : ℝ)

/-- The light-cone region D_m. -/
def D : Set (ℝ × ℝ) := {q | 0 < q.1 ∧ 0 < q.2 ∧ m ^ 2 < 4 * q.1 * q.2}

/-- Φ(a, b) = (r, p_z) = (√(4ab - m²), b - a). -/
def Φ (q : ℝ × ℝ) : ℝ × ℝ := (√(4 * q.1 * q.2 - m ^ 2), q.2 - q.1)

lemma measurableSet_D : MeasurableSet (D m) := by
  have hc : Measurable (fun q : ℝ × ℝ => 4 * q.1 * q.2) :=
    (measurable_fst.const_mul 4).mul measurable_snd
  have e : D m = {q | 0 < q.1} ∩ ({q | 0 < q.2} ∩ {q | m ^ 2 < 4 * q.1 * q.2}) := by
    ext q; simp [D]
  rw [e]
  exact (measurableSet_lt measurable_const measurable_fst).inter
    ((measurableSet_lt measurable_const measurable_snd).inter
      (measurableSet_lt measurable_const hc))

/-- The derivative of Φ. -/
def dΦ (q : ℝ × ℝ) : ℝ × ℝ →L[ℝ] ℝ × ℝ :=
  (Matrix.toLin (.finTwoProd ℝ) (.finTwoProd ℝ)
    !![2 * q.2 / (Φ m q).1, 2 * q.1 / (Φ m q).1; -1, 1]).toContinuousLinearMap

lemma hasFDerivAt_Φ (q : ℝ × ℝ) (hq : q ∈ D m) : HasFDerivAt (Φ m) (dΦ m q) q := by
  obtain ⟨_, _, hm⟩ := hq
  have hpos : 0 < 4 * q.1 * q.2 - m ^ 2 := by linarith
  have hr : 0 < √(4 * q.1 * q.2 - m ^ 2) := Real.sqrt_pos.2 hpos
  unfold dΦ
  rw [Matrix.toLin_finTwoProd_toContinuousLinearMap]
  have hin : HasFDerivAt (fun q : ℝ × ℝ => 4 * q.1 * q.2 - m ^ 2)
      ((4 * q.1) • ContinuousLinearMap.snd ℝ ℝ ℝ + q.2 • ((4 : ℝ) • ContinuousLinearMap.fst ℝ ℝ ℝ)) q := by
    have h1 : HasFDerivAt (fun q : ℝ × ℝ => 4 * q.1) ((4 : ℝ) • ContinuousLinearMap.fst ℝ ℝ ℝ) q :=
      (hasFDerivAt_fst (p := q)).const_mul (4 : ℝ)
    have h2 : HasFDerivAt (Prod.snd : ℝ × ℝ → ℝ) (ContinuousLinearMap.snd ℝ ℝ ℝ) q := hasFDerivAt_snd
    exact (h1.mul h2).sub_const (m ^ 2)
  have hs := (Real.hasDerivAt_sqrt hpos.ne').comp_hasFDerivAt q hin
  have H := hs.prodMk ((hasFDerivAt_snd (p := q)).sub (hasFDerivAt_fst (p := q)))
  have hfun : Φ m = fun q : ℝ × ℝ => (((fun x => √x) ∘ fun q : ℝ × ℝ => 4 * q.1 * q.2 - m ^ 2) q,
      q.2 - q.1) := by funext q; rfl
  rw [hfun]
  refine H.congr_fderiv ?_
  refine ContinuousLinearMap.ext fun v => ?_
  ext
  · simp [Function.comp]
    field_simp
    ring
  · simp
    ring

lemma det_dΦ (q : ℝ × ℝ) : (dΦ m q).det = 2 * (q.1 + q.2) / (Φ m q).1 := by
  unfold dΦ
  simp only [LinearMap.det_toContinuousLinearMap, LinearMap.det_toLin, Matrix.det_fin_two_of]
  ring

lemma Φ_injOn : InjOn (Φ m) (D m) := by
  rintro ⟨a, b⟩ ⟨ha, hb, hm⟩ ⟨a', b'⟩ ⟨ha', hb', hm'⟩ h
  simp only [Φ, Prod.mk.injEq] at h ha hb hm ha' hb' hm'
  obtain ⟨h1, h2⟩ := h
  have e1 : 4 * a * b - m ^ 2 = 4 * a' * b' - m ^ 2 :=
    (Real.sqrt_inj (by linarith) (by linarith)).1 h1
  have e2 : (a + b) ^ 2 = (a' + b') ^ 2 := by nlinarith
  have e3 : a + b = a' + b' := by
    have := (sq_eq_sq₀ (by linarith) (by linarith)).1 e2
    exact this
  ext <;> simp <;> linarith

lemma image_Φ : Φ m '' D m = Ioi 0 ×ˢ univ := by
  ext ⟨r, z⟩
  constructor
  · rintro ⟨⟨a, b⟩, ⟨ha, hb, hm⟩, h⟩
    simp only [Φ, Prod.mk.injEq] at h hm
    simp only [mem_prod, mem_Ioi, mem_univ, and_true]
    rw [← h.1]; exact Real.sqrt_pos.2 (by linarith)
  · rintro ⟨hr, -⟩
    simp only [mem_Ioi] at hr
    set E := √(r ^ 2 + z ^ 2 + m ^ 2) with hE
    have hE2 : E ^ 2 = r ^ 2 + z ^ 2 + m ^ 2 := Real.sq_sqrt (by positivity)
    have hE0 : 0 ≤ E := Real.sqrt_nonneg _
    have hEz : z < E := by nlinarith [sq_nonneg (E - z), sq_nonneg z]
    have hEz' : -z < E := by nlinarith [sq_nonneg (E + z), sq_nonneg z]
    refine ⟨((E - z) / 2, (E + z) / 2), ⟨by simp; linarith, by simp; linarith, ?_⟩, ?_⟩
    · simp only; nlinarith
    · simp only [Φ, Prod.mk.injEq]
      constructor
      · have : 4 * ((E - z) / 2) * ((E + z) / 2) - m ^ 2 = r ^ 2 := by nlinarith
        rw [this, Real.sqrt_sq hr.le]
      · ring

/-- **2D light-cone change**: ∫_{r > 0} r • g(r, z) = ∫_D 2(a + b) • g(Φ(a, b)). -/
theorem integral_Φ {F : Type*} [NormedAddCommGroup F] [NormedSpace ℝ F] (g : ℝ × ℝ → F) :
    ∫ p in Ioi (0 : ℝ) ×ˢ univ, p.1 • g p = ∫ q in D m, (2 * (q.1 + q.2)) • g (Φ m q) := by
  rw [← image_Φ m, integral_image_eq_integral_abs_det_fderiv_smul volume (measurableSet_D m)
    (fun q hq => (hasFDerivAt_Φ m q hq).hasFDerivWithinAt) (Φ_injOn m)]
  refine setIntegral_congr_fun (measurableSet_D m) fun q hq => ?_
  obtain ⟨ha, hb, hm⟩ := hq
  have hr : 0 < (Φ m q).1 := Real.sqrt_pos.2 (by linarith)
  rw [det_dΦ, smul_smul, abs_of_pos (by positivity)]
  congr 1
  field_simp


/-! ## Three dimensions -/

instance : Measure.IsAddHaarMeasure (volume : Measure ((ℝ × ℝ) × ℝ)) :=
  Measure.prod.instIsAddHaarMeasure _ _

/-- Polar coordinates in the transverse plane: ((r, θ), z) ↦ ((r cos θ, r sin θ), z). -/
def P (x : (ℝ × ℝ) × ℝ) : (ℝ × ℝ) × ℝ := (polarCoord.symm x.1, x.2)

lemma hasFDerivAt_P (x : (ℝ × ℝ) × ℝ) :
    HasFDerivAt P ((fderivPolarCoordSymm x.1).prodMap (ContinuousLinearMap.id ℝ ℝ)) x :=
  ((hasFDerivAt_polarCoord_symm x.1).comp x hasFDerivAt_fst).prodMk hasFDerivAt_snd |>.congr_fderiv
    (by ext <;> simp)

lemma det_P (x : (ℝ × ℝ) × ℝ) :
    ((fderivPolarCoordSymm x.1).prodMap (ContinuousLinearMap.id ℝ ℝ)).det = x.1.1 := by
  rw [ContinuousLinearMap.det, ContinuousLinearMap.coe_prodMap, LinearMap.det_prodMap]
  rw [← ContinuousLinearMap.det, det_fderivPolarCoordSymm]
  simp

lemma P_image : P '' (polarCoord.target ×ˢ univ) = polarCoord.source ×ˢ univ := by
  ext ⟨q, z⟩
  constructor
  · rintro ⟨⟨p, z'⟩, ⟨hp, -⟩, h⟩
    simp only [P, Prod.mk.injEq] at h
    rw [← h.1]
    exact ⟨polarCoord.map_target hp, trivial⟩
  · rintro ⟨hq, -⟩
    refine ⟨(polarCoord q, z), ⟨polarCoord.map_source hq, trivial⟩, ?_⟩
    show (polarCoord.symm (polarCoord q), z) = (q, z)
    rw [polarCoord.left_inv hq]

lemma P_injOn : InjOn P (polarCoord.target ×ˢ univ) := by
  rintro ⟨p, z⟩ ⟨hp, -⟩ ⟨p', z'⟩ ⟨hp', -⟩ h
  simp only [P, Prod.mk.injEq] at h
  rw [show p = p' from polarCoord.symm.injOn hp hp' h.1, h.2]

lemma source_prod_ae : (polarCoord.source ×ˢ univ : Set ((ℝ × ℝ) × ℝ)) =ᵐ[volume] univ := by
  rw [ae_eq_univ]
  have e : (polarCoord.source ×ˢ univ : Set ((ℝ × ℝ) × ℝ))ᶜ = polarCoord.sourceᶜ ×ˢ univ := by
    ext x; simp
  rw [e, Measure.volume_eq_prod, Measure.prod_prod, ae_eq_univ.1 polarCoord_source_ae_eq_univ,
    zero_mul]


variable {F : Type*} [NormedAddCommGroup F] [NormedSpace ℝ F]

/-- Step 1: cylindrical coordinates. -/
lemma polar3 (G : (ℝ × ℝ) × ℝ → F) :
    ∫ x, G x = ∫ x in polarCoord.target ×ˢ univ, |x.1.1| • G (P x) := by
  have hs : MeasurableSet (polarCoord.target ×ˢ (univ : Set ℝ)) :=
    (measurableSet_Ioi.prod measurableSet_Ioo).prod MeasurableSet.univ
  have h := integral_image_eq_integral_abs_det_fderiv_smul volume hs
    (fun x _ => (hasFDerivAt_P x).hasFDerivWithinAt) P_injOn G
  rw [P_image] at h
  simp_rw [det_P] at h
  rw [← h, ← setIntegral_univ]
  exact setIntegral_congr_set source_prod_ae.symm

lemma polar3_integrable {G : (ℝ × ℝ) × ℝ → F} (hG : Integrable G) :
    IntegrableOn (fun x => |x.1.1| • G (P x)) (polarCoord.target ×ˢ univ) := by
  have hs : MeasurableSet (polarCoord.target ×ˢ (univ : Set ℝ)) :=
    (measurableSet_Ioi.prod measurableSet_Ioo).prod MeasurableSet.univ
  have := (integrableOn_image_iff_integrableOn_abs_det_fderiv_smul volume hs
    (fun x _ => (hasFDerivAt_P x).hasFDerivWithinAt) P_injOn G).1 hG.integrableOn
  simpa only [det_P] using this

/-- The rearrangement ((r, z), θ) ↦ ((r, θ), z). -/
def swapE : (ℝ × ℝ) × ℝ ≃ᵐ (ℝ × ℝ) × ℝ :=
  (MeasurableEquiv.prodAssoc.trans ((MeasurableEquiv.refl ℝ).prodCongr MeasurableEquiv.prodComm)).trans
    MeasurableEquiv.prodAssoc.symm

lemma swapE_apply (y : (ℝ × ℝ) × ℝ) : swapE y = ((y.1.1, y.2), y.1.2) := rfl

lemma swapE_mp : MeasurePreserving swapE volume volume := by
  have h1 : MeasurePreserving (MeasurableEquiv.prodAssoc : (ℝ × ℝ) × ℝ ≃ᵐ ℝ × ℝ × ℝ) :=
    volume_preserving_prodAssoc
  have h2 : MeasurePreserving (Prod.map (id : ℝ → ℝ) (Prod.swap : ℝ × ℝ → ℝ × ℝ))
      (volume : Measure (ℝ × ℝ × ℝ)) volume :=
    (MeasurePreserving.id volume).prod (Measure.measurePreserving_swap (μ := volume) (ν := volume))
  exact (h1.symm _).comp (h2.comp h1)

lemma swapE_preimage :
    swapE ⁻¹' (polarCoord.target ×ˢ (univ : Set ℝ)) = (Ioi (0 : ℝ) ×ˢ univ) ×ˢ Ioo (-π) π := by
  ext y; simp [swapE_apply, polarCoord_target, and_comm]

/-- Light-cone map on three variables: ((a, b), θ) ↦ (Φ(a, b), θ). -/
def Q (x : (ℝ × ℝ) × ℝ) : (ℝ × ℝ) × ℝ := (Φ m x.1, x.2)

lemma hasFDerivAt_Q (x : (ℝ × ℝ) × ℝ) (hx : x.1 ∈ D m) :
    HasFDerivAt (Q m) ((dΦ m x.1).prodMap (ContinuousLinearMap.id ℝ ℝ)) x :=
  ((hasFDerivAt_Φ m x.1 hx).comp x hasFDerivAt_fst).prodMk hasFDerivAt_snd |>.congr_fderiv
    (by ext <;> simp)

lemma det_Q (x : (ℝ × ℝ) × ℝ) :
    ((dΦ m x.1).prodMap (ContinuousLinearMap.id ℝ ℝ)).det = 2 * (x.1.1 + x.1.2) / (Φ m x.1).1 := by
  rw [ContinuousLinearMap.det, ContinuousLinearMap.coe_prodMap, LinearMap.det_prodMap,
    ← ContinuousLinearMap.det, det_dΦ]
  simp

lemma Q_image : Q m '' (D m ×ˢ Ioo (-π) π) = (Ioi 0 ×ˢ univ) ×ˢ Ioo (-π) π := by
  rw [← image_Φ m]
  ext ⟨q, θ⟩
  constructor
  · rintro ⟨⟨q', θ'⟩, ⟨hq', hθ'⟩, h⟩
    simp only [Q, Prod.mk.injEq] at h
    obtain ⟨h1, h2⟩ := h
    exact ⟨⟨q', hq', h1⟩, h2 ▸ hθ'⟩
  · rintro ⟨⟨q', hq', h1⟩, hθ⟩
    exact ⟨(q', θ), ⟨hq', hθ⟩, by simp [Q, h1]⟩

lemma Q_injOn : InjOn (Q m) (D m ×ˢ Ioo (-π) π) := by
  rintro ⟨q, θ⟩ ⟨hq, -⟩ ⟨q', θ'⟩ ⟨hq', -⟩ h
  simp only [Q, Prod.mk.injEq] at h
  rw [show q = q' from Φ_injOn m hq hq' h.1, h.2]

lemma measurableSet_DI : MeasurableSet (D m ×ˢ Ioo (-π) π) :=
  (measurableSet_D m).prod measurableSet_Ioo

/-- The integrand after both changes. -/
def Gt (G : (ℝ × ℝ) × ℝ → F) (x : (ℝ × ℝ) × ℝ) : F :=
  G (((Φ m x.1).1 * cos x.2, (Φ m x.1).1 * sin x.2), x.1.2 - x.1.1)

lemma chain_eq (G : (ℝ × ℝ) × ℝ → F) (x : (ℝ × ℝ) × ℝ) (hx : x ∈ D m ×ˢ Ioo (-π) π) :
    |((dΦ m x.1).prodMap (ContinuousLinearMap.id ℝ ℝ)).det| •
      ((fun x : (ℝ × ℝ) × ℝ => |x.1.1| • G (P x)) ∘ swapE) (Q m x)
      = (2 * (x.1.1 + x.1.2)) • Gt m G x := by
  obtain ⟨⟨ha, hb, hm⟩, -⟩ := hx
  have hr : 0 < (Φ m x.1).1 := Real.sqrt_pos.2 (by linarith)
  simp only [Function.comp, swapE_apply, Q, P, polarCoord_symm_apply, Gt, det_Q, smul_smul]
  rw [abs_of_pos hr, abs_of_pos (by positivity)]
  congr 1
  generalize (Φ m x.1).1 = r at hr ⊢
  field_simp

/-- **d³p = 2E da db dθ** (Paper I, Eq. 3 → Eq. 4, the measure part). -/
theorem lightcone_integral {G : (ℝ × ℝ) × ℝ → F} (hG : Integrable G) :
    ∫ x, G x = ∫ q in D m, (2 * (q.1 + q.2)) • ∫ θ in Ioo (-π) π,
      G (((Φ m q).1 * cos θ, (Φ m q).1 * sin θ), q.2 - q.1) := by
  set K := fun x : (ℝ × ℝ) × ℝ => |x.1.1| • G (P x) with hK
  have hKi : IntegrableOn K (polarCoord.target ×ˢ univ) := polar3_integrable hG
  have e1 : ∫ x in polarCoord.target ×ˢ univ, K x
      = ∫ y in (Ioi (0 : ℝ) ×ˢ univ) ×ˢ Ioo (-π) π, (K ∘ swapE) y := by
    rw [← swapE_preimage]
    exact (swapE_mp.setIntegral_preimage_emb swapE.measurableEmbedding K _).symm
  have hKe : IntegrableOn (K ∘ swapE) ((Ioi (0 : ℝ) ×ˢ univ) ×ˢ Ioo (-π) π) := by
    rw [← swapE_preimage]
    exact (swapE_mp.integrableOn_comp_preimage swapE.measurableEmbedding).2 hKi
  have hQ : ∀ x ∈ D m ×ˢ Ioo (-π) π, HasFDerivWithinAt (Q m)
      ((dΦ m x.1).prodMap (ContinuousLinearMap.id ℝ ℝ)) (D m ×ˢ Ioo (-π) π) x :=
    fun x hx => (hasFDerivAt_Q m x (mem_prod.1 hx).1).hasFDerivWithinAt
  have e2 := integral_image_eq_integral_abs_det_fderiv_smul volume (measurableSet_DI m) hQ
    (Q_injOn m) (K ∘ swapE)
  rw [Q_image] at e2
  have hfin : IntegrableOn (fun x => (2 * (x.1.1 + x.1.2)) • Gt m G x) (D m ×ˢ Ioo (-π) π) := by
    have := (integrableOn_image_iff_integrableOn_abs_det_fderiv_smul volume (measurableSet_DI m) hQ
      (Q_injOn m) (K ∘ swapE)).1 (by rw [Q_image]; exact hKe)
    exact this.congr_fun (fun x hx => chain_eq m G x hx) (measurableSet_DI m)
  rw [polar3, e1, e2, setIntegral_congr_fun (measurableSet_DI m) (fun x hx => chain_eq m G x hx)]
  rw [Measure.volume_eq_prod, setIntegral_prod _ (by rw [← Measure.volume_eq_prod]; exact hfin)]
  refine setIntegral_congr_fun (measurableSet_D m) fun q _ => ?_
  simp only [Gt]
  exact integral_smul _ _


/-- Integrability transfers both ways along the light-cone change of variables. -/
theorem lightcone_integrable_iff (G : (ℝ × ℝ) × ℝ → F) :
    Integrable G ↔ IntegrableOn (fun x => (2 * (x.1.1 + x.1.2)) • Gt m G x) (D m ×ˢ Ioo (-π) π) := by
  have hs : MeasurableSet (polarCoord.target ×ˢ (univ : Set ℝ)) :=
    (measurableSet_Ioi.prod measurableSet_Ioo).prod MeasurableSet.univ
  have i1 : Integrable G ↔ IntegrableOn G (P '' (polarCoord.target ×ˢ univ)) := by
    rw [P_image]
    exact ⟨fun h => h.integrableOn, fun h => integrableOn_univ.1 (h.congr_set_ae source_prod_ae.symm)⟩
  have i2 := integrableOn_image_iff_integrableOn_abs_det_fderiv_smul volume hs
    (fun x _ => (hasFDerivAt_P x).hasFDerivWithinAt) P_injOn G
  simp_rw [det_P] at i2
  set K := fun x : (ℝ × ℝ) × ℝ => |x.1.1| • G (P x) with hK
  have i3 : IntegrableOn K (polarCoord.target ×ˢ univ) ↔
      IntegrableOn (K ∘ swapE) ((Ioi (0 : ℝ) ×ˢ univ) ×ˢ Ioo (-π) π) := by
    rw [← swapE_preimage]
    exact (swapE_mp.integrableOn_comp_preimage swapE.measurableEmbedding).symm
  have hQ : ∀ x ∈ D m ×ˢ Ioo (-π) π, HasFDerivWithinAt (Q m)
      ((dΦ m x.1).prodMap (ContinuousLinearMap.id ℝ ℝ)) (D m ×ˢ Ioo (-π) π) x :=
    fun x hx => (hasFDerivAt_Q m x (mem_prod.1 hx).1).hasFDerivWithinAt
  have i4 := integrableOn_image_iff_integrableOn_abs_det_fderiv_smul volume (measurableSet_DI m) hQ
    (Q_injOn m) (K ∘ swapE)
  rw [Q_image] at i4
  rw [i1, i2, i3, i4]
  exact integrableOn_congr_fun (fun x hx => chain_eq m G x hx) (measurableSet_DI m)

/-! ## Eq. (4) -/

/-- On-shell energy E(p) = √(|p|² + m²) and the light-cone components a, b. -/
def En (p : (ℝ × ℝ) × ℝ) : ℝ := √(p.1.1 ^ 2 + p.1.2 ^ 2 + p.2 ^ 2 + m ^ 2)
def aOf (p : (ℝ × ℝ) × ℝ) : ℝ := (En m p - p.2) / 2
def bOf (p : (ℝ × ℝ) × ℝ) : ℝ := (En m p + p.2) / 2

lemma energy_on_shell (q : ℝ × ℝ) (hq : q ∈ D m) (θ : ℝ) :
    let p : (ℝ × ℝ) × ℝ := (((Φ m q).1 * cos θ, (Φ m q).1 * sin θ), q.2 - q.1)
    En m p = q.1 + q.2 ∧ aOf m p = q.1 ∧ bOf m p = q.2 := by
  obtain ⟨ha, hb, hm⟩ := hq
  have hr2 : (Φ m q).1 ^ 2 = 4 * q.1 * q.2 - m ^ 2 := Real.sq_sqrt (by linarith)
  have hE : En m (((Φ m q).1 * cos θ, (Φ m q).1 * sin θ), q.2 - q.1) = q.1 + q.2 := by
    unfold En
    have : ((Φ m q).1 * cos θ) ^ 2 + ((Φ m q).1 * sin θ) ^ 2 + (q.2 - q.1) ^ 2 + m ^ 2
        = (q.1 + q.2) ^ 2 := by
      have hcs := sin_sq_add_cos_sq θ
      nlinarith [hr2, hcs]
    simp only
    rw [this, Real.sqrt_sq (by linarith)]
  refine ⟨hE, ?_, ?_⟩ <;> simp only [aOf, bOf, hE] <;> ring

/-- The scalar amplitude (2π)^{-3/2} F(p) √(a/E) of Eq. (3) after `AU_eq`, F = h/√(4πE). -/
def amp (h : ℝ × ℝ → ℝ) (p : (ℝ × ℝ) × ℝ) : ℝ :=
  ((√(2 * π)) ^ 3)⁻¹ * (h (aOf m p, bOf m p) / √(4 * π * En m p)) * √(aOf m p / En m p)

/-- The projected wavefunction A ψ(v, u, x⊥ = 0) of Eq. (3), spinor w taken out. -/
def psiA (h : ℝ × ℝ → ℝ) (v u : ℝ) : ℂ :=
  ∫ p, (amp m h p : ℂ) * Complex.exp (-Complex.I * (aOf m p * v + bOf m p * u))

lemma amp_on_shell (h : ℝ × ℝ → ℝ) (q : ℝ × ℝ) (hq : q ∈ D m) (θ : ℝ) :
    (2 * (q.1 + q.2)) * (2 * π) * amp m h (((Φ m q).1 * cos θ, (Φ m q).1 * sin θ), q.2 - q.1)
      = (π * √2)⁻¹ * (√q.1 * h q) := by
  obtain ⟨hE, ha', hb'⟩ := energy_on_shell m q hq θ
  obtain ⟨ha, hb, -⟩ := hq
  simp only [amp, hE, ha', hb']
  have hab : 0 < q.1 + q.2 := by linarith
  have e1 : √(4 * π * (q.1 + q.2)) = 2 * √π * √(q.1 + q.2) := by
    rw [Real.sqrt_mul' _ hab.le, Real.sqrt_mul' _ Real.pi_pos.le,
      show (4 : ℝ) = 2 ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]
  have e2 : √(2 * π) = √2 * √π := Real.sqrt_mul' _ Real.pi_pos.le
  have e3 : √(q.1 / (q.1 + q.2)) = √q.1 / √(q.1 + q.2) := Real.sqrt_div' _ hab.le
  rw [e1, e2, e3]
  have hs2 : √(q.1 + q.2) ^ 2 = q.1 + q.2 := Real.sq_sqrt hab.le
  have hp2 : √π ^ 2 = π := Real.sq_sqrt Real.pi_pos.le
  have h2 : √(2 : ℝ) ^ 2 = 2 := Real.sq_sqrt (by norm_num)
  have hsp : 0 < √(q.1 + q.2) := Real.sqrt_pos.2 hab
  have htp : 0 < √π := Real.sqrt_pos.2 Real.pi_pos
  have hwp : 0 < √(2 : ℝ) := Real.sqrt_pos.2 (by norm_num)
  generalize √(q.1 + q.2) = S at *
  generalize √π = T at *
  generalize √(2 : ℝ) = W at *
  rw [← hs2, ← hp2, show (W * T) ^ 3 = 2 * W * T ^ 3 by
    rw [mul_pow, show W ^ 3 = W ^ 2 * W by ring, h2]]
  rw [show ((q.1, q.2) : ℝ × ℝ) = q from rfl]
  field_simp

/-- **Eq. (4)**: A ψ(v, u, 0) = (π√2)⁻¹ ∫_D √a h(a, b) e^{-i(av + bu)} da db (times the spinor w),
for any envelope h with √a h integrable on D. -/
theorem eq4 (h : ℝ × ℝ → ℝ)
    (hint : IntegrableOn (fun q : ℝ × ℝ => √q.1 * h q) (D m)) (v u : ℝ) :
    psiA m h v u = ((π * √2)⁻¹ : ℂ) *
      ∫ q in D m, ((√q.1 * h q : ℝ) : ℂ) * Complex.exp (-Complex.I * (q.1 * v + q.2 * u)) := by
  set G := fun p : (ℝ × ℝ) × ℝ =>
    (amp m h p : ℂ) * Complex.exp (-Complex.I * (aOf m p * v + bOf m p * u)) with hG
  have key : ∀ q ∈ D m, ∀ θ,
      (2 * (q.1 + q.2)) • G (((Φ m q).1 * cos θ, (Φ m q).1 * sin θ), q.2 - q.1)
      = ((2 * π)⁻¹ : ℝ) • (((π * √2)⁻¹ : ℂ) *
        (((√q.1 * h q : ℝ) : ℂ) * Complex.exp (-Complex.I * (q.1 * v + q.2 * u)))) := by
    intro q hq θ
    obtain ⟨_, ha', hb'⟩ := energy_on_shell m q hq θ
    have e := amp_on_shell m h q hq θ
    have e' : ((π * √2)⁻¹ : ℂ) * ((√q.1 * h q : ℝ) : ℂ)
        = ((2 * (q.1 + q.2) * (2 * π) *
            amp m h (((Φ m q).1 * cos θ, (Φ m q).1 * sin θ), q.2 - q.1) : ℝ) : ℂ) := by
      rw [e]; push_cast; ring
    simp only [hG, ha', hb']
    rw [← mul_assoc, e']
    have : (π : ℂ) ≠ 0 := Complex.ofReal_ne_zero.2 Real.pi_ne_zero
    simp only [Complex.real_smul]
    push_cast
    field_simp
  have hGi : Integrable G := by
    rw [lightcone_integrable_iff m G]
    have hc : IntegrableOn (fun _ : ℝ => (1 : ℂ)) (Ioo (-π) π) := integrableOn_const (by simp)
    have hf : IntegrableOn (fun q : ℝ × ℝ => ((2 * π)⁻¹ : ℝ) • (((π * √2)⁻¹ : ℂ) *
        (((√q.1 * h q : ℝ) : ℂ) * Complex.exp (-Complex.I * (q.1 * v + q.2 * u))))) (D m) := by
      refine (Integrable.smul ((2 * π)⁻¹ : ℝ)
        (((Integrable.ofReal hint).mul_bdd (c := 1)
          (g := fun q : ℝ × ℝ => Complex.exp (-Complex.I * (q.1 * v + q.2 * u))) ?_ ?_).const_mul ((π * √2)⁻¹ : ℂ))).congr ?_
      · exact (Complex.continuous_exp.comp (by fun_prop)).aestronglyMeasurable
      · refine Filter.Eventually.of_forall fun q => ?_
        rw [Complex.norm_exp]
        simp
      · exact Filter.Eventually.of_forall fun q => by simp [mul_comm]
    have := hf.mul_prod hc
    rw [IntegrableOn, Measure.volume_eq_prod, ← Measure.prod_restrict]
    refine (this.congr ?_)
    rw [Measure.prod_restrict]
    refine (ae_restrict_iff' ((measurableSet_D m).prod measurableSet_Ioo)).2
      (Filter.Eventually.of_forall fun x hx => ?_)
    simp only [mul_one, Gt]
    exact (key x.1 (mem_prod.1 hx).1 x.2).symm
  unfold psiA
  rw [← hG, lightcone_integral m hGi]
  rw [← integral_const_mul]
  refine setIntegral_congr_fun (measurableSet_D m) fun q hq => ?_
  rw [← integral_smul]
  rw [setIntegral_congr_fun measurableSet_Ioo (fun θ _ => key q hq θ), setIntegral_const]
  simp only [Measure.real, Real.volume_Ioo, smul_smul]
  rw [ENNReal.toReal_ofReal (by linarith [Real.pi_pos])]
  rw [show (π - -π) * (2 * π)⁻¹ = 1 by field_simp; ring, one_smul]


/-- **Eq. (3) → Eq. (4) → Eqs. (5)-(6)**: for an envelope vanishing off D, the projected
wavefunction of Eq. (3) is the function `PaperIKernel.ph` whose smeared stress `kernel_reduction`
turns into the kernel form. -/
theorem psiA_eq_ph (h : ℝ × ℝ → ℝ) (hD : ∀ q ∉ D m, h q = 0)
    (hint : IntegrableOn (fun q : ℝ × ℝ => √q.1 * h q) (D m)) (v u : ℝ) :
    psiA m h v u = FNE.PaperIKernel.ph h (v, u) := by
  rw [eq4 m h hint, FNE.PaperIKernel.ph, FNE.PaperIKernel.c0]
  congr 1
  · push_cast; ring
  · rw [setIntegral_eq_integral_of_forall_compl_eq_zero (fun q hq => by simp [hD q hq])]
    rfl

end FNE.PaperIMeasure
