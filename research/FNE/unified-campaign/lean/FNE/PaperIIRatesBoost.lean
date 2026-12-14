import FNE.PaperIIBoostMat
import FNE.PaperIIRatesMix

open MeasureTheory Real ComplexConjugate
open scoped InnerProductSpace RealInnerProductSpace NNReal ENNReal

/-! # Paper II: upper rates in boosted geometries

The stress mean is boost covariant: for `(F, n, ψ)` it equals `sK²` times the stress mean for
`(Λ_*F, nK, bψ ψ)` (`stress_Bc`). Boosted orbitals stay square integrable, orthonormal and keep
the third-moment condition (`memLp_bψ`, `ortho_bψ`, `moment_bψ`), and the window constant `K̄`
is the same in every orthonormal frame (`Kbar_frame`). Together with the isotropic Fourier-form
bound this gives `rate_upper_boost`: a lower bound `-sK² r⁻⁴ K̄` whenever the boosted window
factorises as a dilated Theorem 1 window times a probability measure. -/

noncomputable section

namespace FNE.Boost

open FNE.PaperIIKernel FNE.PaperIIThm1Link

lemma Lf_smul {ιe ιd : Type*} [Fintype ιe] [Fintype ιd]
    (γE : Matrix ιe ιe ℂ) (γD : Matrix ιd ιd ℂ) (α : Matrix ιe ιd ℂ)
    (Ae : Matrix ιe ιe ℂ) (Ad : Matrix ιd ιd ℂ) (B : Matrix ιe ιd ℂ) (a : ℂ) :
    Lf γE γD α (a • Ae) (a • Ad) (a • B) = a * Lf γE γD α Ae Ad B := by
  unfold Lf
  simp only [Matrix.smul_apply, smul_eq_mul, mul_add, Finset.mul_sum, mul_assoc]
  congr 1
  refine Finset.sum_congr rfl fun x _ => Finset.sum_congr rfl fun i _ => ?_
  ring

/-- Frame independence of the window constant: `∫ hw` is the same for every orthonormal frame. -/
lemma integral_hw (n t1 t2 : V3)
    (hframe : ∀ p : V3, ‖p‖ ^ 2 = ⟪n, p⟫ ^ 2 + ⟪t1, p⟫ ^ 2 + ⟪t2, p⟫ ^ 2) :
    ∫ p, hw n t1 t2 p = ∫ y : V3, ∏ i, (1 + |y i|) ^ (-2 : ℝ) := by
  have hmp := (frameE n t1 t2 hframe).measurePreserving
  conv_rhs => rw [← hmp.integral_comp (frameE n t1 t2 hframe).toHomeomorph.measurableEmbedding]
  congr 1
  funext p
  have h := congrFun (show (hw n t1 t2) = fun p => ∏ i, (1 + |(frameE n t1 t2 hframe p) i|) ^ (-2 : ℝ)
    from funext fun p => by simp [hw, Fin.prod_univ_three, frameE, frameL]; ring) p
  exact h

lemma Kbar_frame (g : SchwartzMap V4 ℂ) (κ : V4 → ℝ) (n t1 t2 n' t1' t2' : V3)
    (hframe : ∀ p : V3, ‖p‖ ^ 2 = ⟪n, p⟫ ^ 2 + ⟪t1, p⟫ ^ 2 + ⟪t2, p⟫ ^ 2)
    (hframe' : ∀ p : V3, ‖p‖ ^ 2 = ⟪n', p⟫ ^ 2 + ⟪t1', p⟫ ^ 2 + ⟪t2', p⟫ ^ 2) :
    Kbar g n t1 t2 κ = Kbar g n' t1' t2' κ := by
  unfold Kbar hu
  rw [integral_add (hw_integrable n t1 t2 hframe) sing_integrable,
    integral_add (hw_integrable n' t1' t2' hframe') sing_integrable,
    integral_hw n t1 t2 hframe, integral_hw n' t1' t2' hframe']

/-- Every unit vector completes to an orthonormal frame. -/
lemma exists_frame {n : V3} (hn : ‖n‖ = 1) :
    ∃ t1 t2 : V3, ∀ p : V3, ‖p‖ ^ 2 = ⟪n, p⟫ ^ 2 + ⟪t1, p⟫ ^ 2 + ⟪t2, p⟫ ^ 2 := by
  obtain ⟨b, hb⟩ := exists_basis n hn
  refine ⟨b 1, b 2, fun p => ?_⟩
  rw [← hb, ← b.repr.norm_map, EuclideanSpace.norm_sq_eq, Fin.sum_univ_three]
  simp only [Real.norm_eq_abs, sq_abs, b.repr_apply_apply]

variable {m c : ℝ} {e : V3}

/-! ### The stress mean under a boost -/

/-- **Boost covariance of the stress mean.** -/
theorem stress_Bc {𝒜 : Type*} [Ring 𝒜] [StarRing 𝒜] [Algebra ℂ 𝒜] [StarModule ℂ 𝒜]
    {ιe ιd : Type*} [Fintype ιe] [DecidableEq ιe] [Fintype ιd] [DecidableEq ιd]
    (S : FNE.CAR.CARSystem (ιe ⊕ ιd) 𝒜) (ρ : FNE.CAR.State 𝒜)
    (hm : 0 < m) (hc : 0 < c) (he : ‖e‖ = 1) (F : Measure (ℝ × V3)) {n : V3} (hn : ‖n‖ = 1)
    (ψe : ιe → V3 → ℂ) (ψd : ιd → V3 → ℂ) :
    (ρ.ω (S.stress (Amat F m n ψe) (Amat F m n ψd) (Bmat F m n ψe ψd))).re
      = sK e c n ^ 2 * (ρ.ω (S.stress
          (Amat (Measure.map (Lam e c) F) m (nK e c n) (fun i => bψ m e c (ψe i)))
          (Amat (Measure.map (Lam e c) F) m (nK e c n) (fun j => bψ m e c (ψd j)))
          (Bmat (Measure.map (Lam e c) F) m (nK e c n) (fun i => bψ m e c (ψe i))
            (fun j => bψ m e c (ψd j))))).re := by
  rw [Amat_Bc hm hc he F hn ψe, Amat_Bc hm hc he F hn ψd, Bmat_Bc hm hc he F hn ψe ψd,
    stress_re_Lf, stress_re_Lf, Lf_smul, Complex.re_ofReal_mul]

/-! ### Boosted orbitals stay in the orbital class -/

lemma qmp_Bc (hm : 0 < m) (hc : 0 < c) (he : ‖e‖ = 1) :
    QuasiMeasurePreserving (Bc m e c) volume volume := by
  refine ⟨(continuous_Bc m c e).measurable.aemeasurable, ?_⟩
  have h1 : (volume : Measure V3) ≪ νE m := by
    rw [vol_eq hm]; exact withDensity_absolutelyContinuous _ _
  have h2 : νE m ≪ volume := by unfold νE; exact withDensity_absolutelyContinuous _ _
  have h3 : Measure.map (Bc m e c) (νE m) = νE m := (mp_bcE hm hc he).map_eq
  have h4 := h1.map (continuous_Bc m c e).measurable
  rw [h3] at h4
  exact h4.trans h2

lemma lint_vol (hm : 0 < m) (hc : 0 < c) (he : ‖e‖ = 1) (G : V3 → ℝ≥0∞) :
    ∫⁻ p, G p = ∫⁻ p, G (Bc m e c p) * ENNReal.ofReal (En m (Bc m e c p) / En m p) := by
  have hE : Measurable (fun p => ENNReal.ofReal (En m p)) := by unfold En; fun_prop
  conv_lhs => rw [vol_eq hm]
  rw [lintegral_withDensity_eq_lintegral_mul_non_measurable _ hE
    (ae_of_all _ fun _ => ENNReal.ofReal_lt_top)]
  rw [← (mp_bcE hm hc he).lintegral_comp_emb (bcE hm hc he).measurableEmbedding]
  unfold νE
  rw [lintegral_withDensity_eq_lintegral_mul_non_measurable _ (measurable_dE m)
    (ae_of_all _ fun _ => ENNReal.ofReal_lt_top)]
  refine lintegral_congr fun p => ?_
  simp only [Pi.mul_apply, bcE_apply, dE]
  have h1 := En_pos m hm p
  rw [← mul_assoc, ← ENNReal.ofReal_mul (inv_nonneg.2 h1.le), mul_comm]
  congr 2
  rw [inv_mul_eq_div]

lemma lint_bψ (hm : 0 < m) (hc : 0 < c) (he : ‖e‖ = 1) (ψ : V3 → ℂ) (w : V3 → ℝ)
    (hw : ∀ p, 0 ≤ w p) :
    ∫⁻ p, ENNReal.ofReal (‖bψ m e c ψ p‖ ^ 2 * w p)
      = ∫⁻ p, ENNReal.ofReal (‖ψ p‖ ^ 2 * w (Bc m e c p)) := by
  rw [lint_vol hm hc he]
  refine lintegral_congr fun p => ?_
  have h1 := En_pos m hm p; have h2 := En_pos m hm (Bc m e c p)
  rw [bψ_Bc hm hc he, norm_mul, Complex.norm_real, Real.norm_of_nonneg (Real.sqrt_nonneg _),
    mul_pow, Real.sq_sqrt (by positivity),
    ← ENNReal.ofReal_mul (mul_nonneg (by positivity) (hw _))]
  congr 1
  field_simp

lemma continuous_wt (hm : 0 < m) :
    Continuous fun p : V3 => ((√(En m (Bc m e c⁻¹ p) / En m p) : ℝ) : ℂ) := by
  refine Complex.continuous_ofReal.comp (Real.continuous_sqrt.comp ?_)
  exact ((continuous_En m).comp (continuous_Bc m c⁻¹ e)).div (continuous_En m)
    fun p => (En_pos m hm p).ne'

lemma aesm_bψ (hm : 0 < m) (hc : 0 < c) (he : ‖e‖ = 1) {ψ : V3 → ℂ}
    (hψ : AEStronglyMeasurable ψ volume) : AEStronglyMeasurable (bψ m e c ψ) volume := by
  unfold bψ
  exact (hψ.comp_quasiMeasurePreserving (qmp_Bc hm (inv_pos.2 hc) he)).mul
    (continuous_wt (c := c) (e := e) hm).aestronglyMeasurable

lemma integrable_bψ_w (hm : 0 < m) (hc : 0 < c) (he : ‖e‖ = 1) {ψ : V3 → ℂ}
    (hψ : AEStronglyMeasurable ψ volume) (w : V3 → ℝ) (hwc : Continuous w) (hw : ∀ p, 0 ≤ w p)
    (K : ℝ) (hK0 : 0 ≤ K) (hK : ∀ p, w (Bc m e c p) ≤ K * w p)
    (hI : Integrable (fun p => ‖ψ p‖ ^ 2 * w p)) :
    Integrable (fun p => ‖bψ m e c ψ p‖ ^ 2 * w p) := by
  refine ⟨((aesm_bψ hm hc he hψ).norm.pow 2).mul hwc.aestronglyMeasurable, ?_⟩
  unfold HasFiniteIntegral
  have e1 : ∀ p, ‖‖bψ m e c ψ p‖ ^ 2 * w p‖ₑ = ENNReal.ofReal (‖bψ m e c ψ p‖ ^ 2 * w p) :=
    fun p => Real.eNorm_eq_ofReal (mul_nonneg (by positivity) (hw p))
  have e2 : ∀ p, ‖‖ψ p‖ ^ 2 * w p‖ₑ = ENNReal.ofReal (‖ψ p‖ ^ 2 * w p) :=
    fun p => Real.eNorm_eq_ofReal (mul_nonneg (by positivity) (hw p))
  have hfin := hI.2
  unfold HasFiniteIntegral at hfin
  simp only [e2] at hfin
  simp only [e1]
  rw [lint_bψ hm hc he ψ w hw]
  calc ∫⁻ p, ENNReal.ofReal (‖ψ p‖ ^ 2 * w (Bc m e c p))
      ≤ ∫⁻ p, ENNReal.ofReal K * ENNReal.ofReal (‖ψ p‖ ^ 2 * w p) := by
        refine lintegral_mono fun p => ?_
        rw [← ENNReal.ofReal_mul hK0]
        refine ENNReal.ofReal_le_ofReal ?_
        have := hK p
        have h0 : 0 ≤ ‖ψ p‖ ^ 2 := by positivity
        nlinarith
    _ = ENNReal.ofReal K * ∫⁻ p, ENNReal.ofReal (‖ψ p‖ ^ 2 * w p) :=
        lintegral_const_mul' _ _ ENNReal.ofReal_ne_top
    _ < ⊤ := ENNReal.mul_lt_top ENNReal.ofReal_lt_top hfin

lemma memLp_bψ (hm : 0 < m) (hc : 0 < c) (he : ‖e‖ = 1) {ψ : V3 → ℂ} (hψ : MemLp ψ 2) :
    MemLp (bψ m e c ψ) 2 := by
  rw [memLp_two_iff_integrable_sq_norm (aesm_bψ hm hc he hψ.aestronglyMeasurable)]
  have hI := (memLp_two_iff_integrable_sq_norm hψ.aestronglyMeasurable).1 hψ
  have := integrable_bψ_w hm hc he hψ.aestronglyMeasurable (fun _ => 1) continuous_const (fun _ => zero_le_one) 1
    zero_le_one (fun _ => by norm_num) (by simpa using hI)
  simpa using this

lemma norm_Bc_le (hm : 0 < m) (hc : 0 < c) (he : ‖e‖ = 1) (p : V3) :
    1 + ‖Bc m e c p‖ ≤ (1 + (c + c⁻¹) * (1 + m)) * (1 + ‖p‖) := by
  have hn : ‖Bc m e c p‖ ≤ En m (Bc m e c p) := by
    unfold En; exact Real.le_sqrt_of_sq_le (by nlinarith [sq_nonneg m])
  have hx : |⟪e, p⟫| ≤ ‖p‖ := by
    have := abs_real_inner_le_norm e p; rwa [he, one_mul] at this
  have hpE : ‖p‖ ≤ En m p := by
    unfold En; exact Real.le_sqrt_of_sq_le (by nlinarith [sq_nonneg m])
  have hEm : En m p ≤ m + ‖p‖ := by
    unfold En
    rw [Real.sqrt_le_left]
    · nlinarith [norm_nonneg p, hm]
    · positivity
  have hP : En m (Bc m e c p) ≤ (c + c⁻¹) * En m p := by
    rw [En_Bc hm hc he]
    unfold Psi
    rw [Eμ_muT hm he]
    have h1 := neg_abs_le ⟪e, p⟫; have h2 := le_abs_self ⟪e, p⟫
    have hci : 0 < c⁻¹ := inv_pos.2 hc
    rw [div_eq_mul_inv (En m p - ⟪e, p⟫) c]
    nlinarith [mul_le_mul_of_nonneg_left (show En m p + ⟪e, p⟫ ≤ 2 * En m p by linarith) hc.le,
      mul_le_mul_of_nonneg_right (show En m p - ⟪e, p⟫ ≤ 2 * En m p by linarith) hci.le]
  have hcc : 0 ≤ c + c⁻¹ := by positivity
  have hpn := norm_nonneg p
  nlinarith [mul_le_mul_of_nonneg_left hEm hcc, mul_nonneg hcc hpn, mul_nonneg hcc hm.le]

lemma moment_bψ (hm : 0 < m) (hc : 0 < c) (he : ‖e‖ = 1) {ψ : V3 → ℂ} (hψ : MemLp ψ 2)
    (hI : Integrable (fun p => ‖ψ p‖ ^ 2 * (1 + ‖p‖) ^ 3)) :
    Integrable (fun p => ‖bψ m e c ψ p‖ ^ 2 * (1 + ‖p‖) ^ 3) := by
  set K0 := 1 + (c + c⁻¹) * (1 + m)
  have hK0 : 0 ≤ K0 := by positivity
  refine integrable_bψ_w hm hc he hψ.aestronglyMeasurable (fun p => (1 + ‖p‖) ^ 3) (by fun_prop)
    (fun p => by positivity) (K0 ^ 3) (by positivity) (fun p => ?_) hI
  rw [← mul_pow]
  exact pow_le_pow_left₀ (by positivity) (norm_Bc_le hm hc he p) 3

lemma ortho_bψ (hm : 0 < m) (hc : 0 < c) (he : ‖e‖ = 1) {ι : Type*} [DecidableEq ι]
    {ψ : ι → V3 → ℂ} (h : ∀ i i', ∫ p, conj (ψ i p) * ψ i' p = if i = i' then 1 else 0) :
    ∀ i i', ∫ p, conj (bψ m e c (ψ i) p) * bψ m e c (ψ i') p = if i = i' then 1 else 0 :=
  fun i i' => by rw [inner_bψ hm hc he, h]

/-! ### Upper rate in boosted geometry -/

/-- **Upper bound transported by a boost.** If the boosted window `Λ_* F` factorises as a
Theorem 1 window (in a frame of the boosted null direction `nK`) times a probability measure,
the stress mean for `F` is at least `-sK² r⁻⁴ K̄`. The constant `K̄` is frame independent
(`Kbar_frame`), so it is stated in any frame of the original direction `n`. -/
theorem rate_upper_boost (g : SchwartzMap V4 ℂ) {𝒜 : Type*} [Ring 𝒜] [StarRing 𝒜] [Algebra ℂ 𝒜]
    [StarModule ℂ 𝒜] {ιe ιd : Type*} [Fintype ιe] [DecidableEq ιe] [Fintype ιd] [DecidableEq ιd]
    (S : FNE.CAR.CARSystem (ιe ⊕ ιd) 𝒜) (ρ : FNE.CAR.State 𝒜)
    (hg : ∀ x, conj (g x) = g x) (hm : 0 < m) (r : ℝ) (hr : 0 < r) (hrm : r * m ≤ 1)
    (hc : 0 < c) (he : ‖e‖ = 1) {n : V3} (hn : ‖n‖ = 1) (t1 t2 t1' t2' : V3)
    (hframe : ∀ p : V3, ‖p‖ ^ 2 = ⟪n, p⟫ ^ 2 + ⟪t1, p⟫ ^ 2 + ⟪t2, p⟫ ^ 2)
    (hframe' : ∀ p : V3, ‖p‖ ^ 2 = ⟪nK e c n, p⟫ ^ 2 + ⟪t1', p⟫ ^ 2 + ⟪t2', p⟫ ^ 2)
    (κ : V4 → ℝ) (hκ0 : ∀ X, 0 ≤ κ X)
    (hAB : ∀ᵐ X, ∀ i, ‖Acoef g i X‖ ≤ (g X * g X).re * κ X ∧
      ‖Bcoef g i X‖ ≤ (g X * g X).re * κ X)
    (hmom : Integrable (fun X => (g X * g X).re * (1 + κ X) ^ 10))
    (F ν : Measure (ℝ × V3)) [IsProbabilityMeasure ν]
    (hF : ∀ P, Fhat (Measure.map (Lam e c) F) P
      = Fhat (Fw (nK e c n) t1' t2' (gr r hr g)) P * Fhat ν P)
    (ψe : ιe → V3 → ℂ) (ψd : ιd → V3 → ℂ)
    (hψe : ∀ i, MemLp (ψe i) 2) (hψd : ∀ j, MemLp (ψd j) 2)
    (hone : ∀ i i', ∫ p, conj (ψe i p) * ψe i' p = if i = i' then 1 else 0)
    (hond : ∀ j j', ∫ p, conj (ψd j p) * ψd j' p = if j = j' then 1 else 0)
    (hme : ∀ i, Integrable (fun p => ‖ψe i p‖ ^ 2 * (1 + ‖p‖) ^ 3))
    (hmd : ∀ j, Integrable (fun p => ‖ψd j p‖ ^ 2 * (1 + ‖p‖) ^ 3)) :
    -(sK e c n ^ 2 * ((r ^ 4)⁻¹ * Kbar g n t1 t2 κ))
      ≤ (ρ.ω (S.stress (Amat F m n ψe) (Amat F m n ψd) (Bmat F m n ψe ψd))).re := by
  rw [stress_Bc S ρ hm hc he F hn ψe ψd,
    Kbar_frame g κ n t1 t2 (nK e c n) t1' t2' hframe hframe']
  have h := rate_upper_fhat g m (nK e c n) t1' t2' S ρ hg hm r hr hrm (norm_nK hc he hn) hframe'
    κ hκ0 hAB hmom (Measure.map (Lam e c) F) ν hF
    (fun i => bψ m e c (ψe i)) (fun j => bψ m e c (ψd j))
    (fun i => memLp_bψ hm hc he (hψe i)) (fun j => memLp_bψ hm hc he (hψd j))
    (ortho_bψ hm hc he hone) (ortho_bψ hm hc he hond)
    (fun i => moment_bψ hm hc he (hψe i) (hme i)) (fun j => moment_bψ hm hc he (hψd j) (hmd j))
  have := mul_le_mul_of_nonneg_left h (sq_nonneg (sK e c n))
  linarith

end FNE.Boost
