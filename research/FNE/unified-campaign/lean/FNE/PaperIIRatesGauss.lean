/-
Paper II, upper rates for Gaussian states (S038).

A centred Gaussian spacetime smearing whose boosted covariance dominates the window's covariance
factorises as (window measure) * (Gaussian), so `rate_upper_boost` applies with the Gaussian window
`g0`. Corollaries: null plane tangent `ℓ⁻¹`, null plane any direction `ℓ⁻³`, timelike plane `ℓ⁻²`,
isotropic `μ⁻²`.
-/
import FNE.PaperIIGaussWindow
import FNE.PaperIIGaussMeasure

open MeasureTheory Real ComplexConjugate
open scoped RealInnerProductSpace
noncomputable section

namespace FNE.Gauss

open FNE.PaperIIKernel FNE.PaperIIThm1Link FNE.Boost
open scoped FourierTransform

variable {e : V3} {c : ℝ}

lemma Lam_smul (e : V3) (c t : ℝ) (P : ℝ × V3) : Lam e c (t • P) = t • Lam e c P := by
  unfold Lam
  ext
  · simp only [Prod.smul_fst, Prod.smul_snd, inner_smul_right, smul_eq_mul]; ring
  · simp only [Prod.smul_fst, Prod.smul_snd, inner_smul_right, smul_eq_mul]
    simp only [PiLp.add_apply, PiLp.smul_apply, smul_eq_mul]; ring

/-- The boost as a linear map. -/
def LamL (e : V3) (c : ℝ) : (ℝ × V3) →ₗ[ℝ] (ℝ × V3) where
  toFun := Lam e c
  map_add' := Lam_add e c
  map_smul' := Lam_smul e c

lemma Lam_plus (he : ‖e‖ = 1) (P : ℝ × V3) :
    (Lam e c P).1 + ⟪e, (Lam e c P).2⟫ = c * (P.1 + ⟪e, P.2⟫) := by
  unfold Lam
  simp only [inner_add_right, inner_smul_right, real_inner_self_eq_norm_sq, he]; ring

lemma Lam_minus (hc : c ≠ 0) (he : ‖e‖ = 1) (P : ℝ × V3) :
    (Lam e c P).1 - ⟪e, (Lam e c P).2⟫ = (P.1 - ⟪e, P.2⟫) / c := by
  unfold Lam
  simp only [inner_add_right, inner_smul_right, real_inner_self_eq_norm_sq, he]
  field_simp; ring

lemma Lam_perp (he : ‖e‖ = 1) (P : ℝ × V3) :
    ‖(Lam e c P).2‖ ^ 2 - ⟪e, (Lam e c P).2⟫ ^ 2 = ‖P.2‖ ^ 2 - ⟪e, P.2⟫ ^ 2 := by
  unfold Lam
  simp only
  set a := (c * (P.1 + ⟪e, P.2⟫) - (P.1 - ⟪e, P.2⟫) / c) / 2 - ⟪e, P.2⟫
  rw [norm_add_sq_real, inner_add_right, inner_smul_right, inner_smul_right, norm_smul,
    real_inner_self_eq_norm_sq, he, Real.norm_eq_abs]
  rw [mul_pow, sq_abs, real_inner_comm P.2 e]; ring

lemma Lam_snd (he : ‖e‖ = 1) (P : ℝ × V3) :
    (Lam e c P).2 = P.2 + (⟪e, (Lam e c P).2⟫ - ⟪e, P.2⟫) • e := by
  have h : ⟪e, (Lam e c P).2⟫ = ⟪e, P.2⟫ +
      ((c * (P.1 + ⟪e, P.2⟫) - (P.1 - ⟪e, P.2⟫) / c) / 2 - ⟪e, P.2⟫) := by
    unfold Lam
    simp only [inner_add_right, inner_smul_right, real_inner_self_eq_norm_sq, he]; ring
  rw [h, add_sub_cancel_left]; rfl

lemma Lam_inv (hc : c ≠ 0) (he : ‖e‖ = 1) (Q : ℝ × V3) : Lam e c (Lam e c⁻¹ Q) = Q := by
  set P := Lam e c⁻¹ Q with hPdef
  have h1 := Lam_plus (c := c) he P
  have h2 := Lam_minus hc he P
  have h1' := Lam_plus (c := c⁻¹) he Q
  have h2' := Lam_minus (inv_ne_zero hc) he Q
  rw [← hPdef] at h1' h2'
  rw [h1'] at h1
  rw [h2'] at h2
  have hA : (Lam e c P).1 + ⟪e, (Lam e c P).2⟫ = Q.1 + ⟪e, Q.2⟫ := by
    rw [h1]; field_simp
  have hB : (Lam e c P).1 - ⟪e, (Lam e c P).2⟫ = Q.1 - ⟪e, Q.2⟫ := by
    rw [h2]; field_simp
  have he1 : ⟪e, (Lam e c P).2⟫ = ⟪e, Q.2⟫ := by linarith
  have hf : (Lam e c P).1 = Q.1 := by linarith
  have hP2 := Lam_snd (c := c⁻¹) he Q
  rw [← hPdef] at hP2
  ext
  · exact hf
  · rw [Lam_snd he P, he1]
    nth_rewrite 1 [hP2]
    rw [add_assoc, ← add_smul]
    simp

lemma Fhat_map' (hc : 0 < c) (he : ‖e‖ = 1) (F : Measure (ℝ × V3)) (Q : ℝ × V3) :
    Fhat (Measure.map (Lam e c) F) Q = Fhat F (Lam e c⁻¹ Q) := by
  conv_lhs => rw [← Lam_inv hc.ne' he Q]
  exact Fhat_map hc he F _

/-- The light-cone frame map as a linear map. -/
def PtL (n t1 t2 : V3) : (ℝ × V3) →ₗ[ℝ] V4 where
  toFun := Pt n t1 t2
  map_add' P Q := by
    ext i; fin_cases i <;> simp [Pt, inner_add_right] <;> ring
  map_smul' t P := by
    ext i; fin_cases i <;> simp [Pt, inner_smul_right] <;> ring

lemma norm_Pt_le {n t1 t2 : V3}
    (hframe : ∀ p : V3, ‖p‖ ^ 2 = ⟪n, p⟫ ^ 2 + ⟪t1, p⟫ ^ 2 + ⟪t2, p⟫ ^ 2) (Q : ℝ × V3) :
    ‖Pt n t1 t2 Q‖ ^ 2 ≤ 3 / 2 * (Q.1 ^ 2 + ‖Q.2‖ ^ 2) := by
  rw [EuclideanSpace.norm_sq_eq, Fin.sum_univ_four]
  simp only [Pt, Real.norm_eq_abs, sq_abs]
  simp
  have := hframe Q.2
  nlinarith [sq_nonneg (Q.1 + ⟪n, Q.2⟫), sq_nonneg ⟪n, Q.2⟫, sq_nonneg ⟪t1, Q.2⟫,
    sq_nonneg ⟪t2, Q.2⟫]

/-- **Factorisation of a boosted Gaussian.** If the boosted covariance dominates `6π r²` times the
Euclidean norm, the boosted measure is the width-`r` Gaussian window measure convolved with a
centred Gaussian. -/
theorem gauss_factor (hc : 0 < c) (he : ‖e‖ = 1) {r : ℝ} (hr : 0 < r) {n' t1' t2' : V3}
    (hframe' : ∀ p : V3, ‖p‖ ^ 2 = ⟪n', p⟫ ^ 2 + ⟪t1', p⟫ ^ 2 + ⟪t2', p⟫ ^ 2)
    (F : Measure (ℝ × V3)) (BF : (ℝ × V3) →ₗ[ℝ] (ℝ × V3) →ₗ[ℝ] ℝ)
    (hsym : ∀ x y, BF x y = BF y x)
    (hF0 : ∀ P, Fhat F P = Complex.exp (-((BF P P : ℝ) : ℂ) / 2))
    (hdom : ∀ Q : ℝ × V3, 6 * π * r ^ 2 * (Q.1 ^ 2 + ‖Q.2‖ ^ 2)
      ≤ BF (Lam e c⁻¹ Q) (Lam e c⁻¹ Q)) :
    ∃ S : Matrix (Fin 4) (Fin 4) ℝ, ∀ Q, Fhat (Measure.map (Lam e c) F) Q
      = Fhat (Fw n' t1' t2' (gr r hr g0)) Q * Fhat (gaussM S) Q := by
  set W : (ℝ × V3) →ₗ[ℝ] (ℝ × V3) →ₗ[ℝ] ℝ :=
    (4 * π * r ^ 2) • (innerₗ V4).compl₁₂ (PtL n' t1' t2') (PtL n' t1' t2')
  set B' := BF.compl₁₂ (LamL e c⁻¹) (LamL e c⁻¹)
  have hW : ∀ Q, W Q Q = 4 * π * r ^ 2 * ‖Pt n' t1' t2' Q‖ ^ 2 := fun Q => by
    simp [W, PtL, real_inner_self_eq_norm_sq]
  have hB' : ∀ Q, B' Q Q = BF (Lam e c⁻¹ Q) (Lam e c⁻¹ Q) := fun Q => rfl
  obtain ⟨S, -, hS⟩ := exists_gauss (B' - W)
    (fun x y => by
      simp only [LinearMap.sub_apply, B', W, LinearMap.compl₁₂_apply, LinearMap.smul_apply,
        innerₗ_apply_apply, hsym (LamL e c⁻¹ x)]
      rw [real_inner_comm])
    (fun Q => by
      simp only [LinearMap.sub_apply]
      rw [hB', hW]
      have h1 := norm_Pt_le hframe' Q
      have h2 := hdom Q
      have : 0 ≤ π * r ^ 2 := by positivity
      nlinarith)
  refine ⟨S, fun Q => ?_⟩
  rw [Fhat_map' hc he, hF0, Fhat_Fw_g0 hr, hS]
  simp only [LinearMap.sub_apply]
  rw [hB', hW, Complex.ofReal_exp, ← Complex.exp_add]
  congr 1; push_cast; ring

lemma Kbar_g0_nonneg (n t1 t2 : V3) : 0 ≤ Kbar g0 n t1 t2 κ0 := by
  unfold Kbar
  have h1 : 0 ≤ ∫ X, (g0 X * g0 X).re * (1 + κ0 X) ^ 10 :=
    integral_nonneg fun X => by rw [g0_sq_re]; exact mul_nonneg (G2_pos X).le (by unfold κ0; positivity)
  have h2 : 0 ≤ ∫ Z, (1 + ‖Z‖) ^ 10 * ‖(𝓕 (g0 : V4 → ℂ)) Z‖ ^ 2 :=
    integral_nonneg fun Z => by positivity
  have h3 : 0 ≤ ∫ p, hu n t1 t2 p := integral_nonneg fun p => hu_nonneg n t1 t2 p
  have h4 : (0 : ℝ) ≤ Ku / (2 * π) ^ 3 := by unfold Ku; positivity
  positivity

open FNE.CAR FNE.CAR.CARSystem in
/-- **Upper rate for Gaussian states with a boost.** If the spacetime smearing `F` is a centred
Gaussian whose covariance, pulled back by the inverse boost, dominates `6π r²` times the Euclidean
norm, the stress is bounded below by `-(sK² r⁻⁴ K̄)` with the Gaussian window. -/
theorem rate_upper_gauss {𝒜 : Type*} [Ring 𝒜] [StarRing 𝒜] [Algebra ℂ 𝒜]
    [StarModule ℂ 𝒜] {ιe ιd : Type*} [Fintype ιe] [DecidableEq ιe] [Fintype ιd] [DecidableEq ιd]
    (S : CARSystem (ιe ⊕ ιd) 𝒜) (ρ : State 𝒜) {m : ℝ}
    (hm : 0 < m) {r : ℝ} (hr : 0 < r) (hrm : r * m ≤ 1)
    (hc : 0 < c) (he : ‖e‖ = 1) {n : V3} (hn : ‖n‖ = 1) (t1 t2 : V3)
    (hframe : ∀ p : V3, ‖p‖ ^ 2 = ⟪n, p⟫ ^ 2 + ⟪t1, p⟫ ^ 2 + ⟪t2, p⟫ ^ 2)
    (F : Measure (ℝ × V3)) (BF : (ℝ × V3) →ₗ[ℝ] (ℝ × V3) →ₗ[ℝ] ℝ)
    (hsym : ∀ x y, BF x y = BF y x)
    (hF0 : ∀ P, Fhat F P = Complex.exp (-((BF P P : ℝ) : ℂ) / 2))
    (hdom : ∀ Q : ℝ × V3, 6 * π * r ^ 2 * (Q.1 ^ 2 + ‖Q.2‖ ^ 2)
      ≤ BF (Lam e c⁻¹ Q) (Lam e c⁻¹ Q))
    (ψe : ιe → V3 → ℂ) (ψd : ιd → V3 → ℂ)
    (hψe : ∀ i, MemLp (ψe i) 2) (hψd : ∀ j, MemLp (ψd j) 2)
    (hone : ∀ i i', ∫ p, conj (ψe i p) * ψe i' p = if i = i' then 1 else 0)
    (hond : ∀ j j', ∫ p, conj (ψd j p) * ψd j' p = if j = j' then 1 else 0)
    (hme : ∀ i, Integrable (fun p => ‖ψe i p‖ ^ 2 * (1 + ‖p‖) ^ 3))
    (hmd : ∀ j, Integrable (fun p => ‖ψd j p‖ ^ 2 * (1 + ‖p‖) ^ 3)) :
    -(sK e c n ^ 2 * ((r ^ 4)⁻¹ * Kbar g0 n t1 t2 κ0))
      ≤ (ρ.ω (S.stress (Amat F m n ψe) (Amat F m n ψd) (Bmat F m n ψe ψd))).re := by
  obtain ⟨t1', t2', hframe'⟩ := exists_frame (norm_nK hc he hn)
  obtain ⟨Sg, hSg⟩ := gauss_factor hc he hr hframe' F BF hsym hF0 hdom
  exact rate_upper_boost g0 S ρ g0_conj hm r hr hrm hc he hn t1 t2 t1' t2' hframe hframe'
    κ0 (fun X => by unfold κ0; positivity) g0_hAB g0_hmom F (gaussM Sg) hSg
    ψe ψd hψe hψd hone hond hme hmd

/-! ### Geometric corollaries -/

lemma sK_self (he : ‖e‖ = 1) : sK e c e = c := by
  unfold sK Lam; simp only [real_inner_self_eq_norm_sq, he]; ring

lemma sK_le (hc : 0 < c) (he : ‖e‖ = 1) {n : V3} (hn : ‖n‖ = 1) : sK e c n ≤ c + c⁻¹ := by
  unfold sK Lam
  simp only
  have h := abs_real_inner_le_norm e n
  rw [he, hn, mul_one] at h
  have h1 := (abs_le.1 h).1
  have h2 := (abs_le.1 h).2
  have hci : 0 < c⁻¹ := inv_pos.2 hc
  have : c * (1 + ⟪e, n⟫) ≤ 2 * c := by nlinarith
  have : (1 - ⟪e, n⟫) / c ≤ 2 * c⁻¹ := by rw [div_eq_mul_inv]; nlinarith
  linarith

lemma Lam_one (e : V3) (Q : ℝ × V3) : Lam e 1 Q = Q := by
  unfold Lam; ext
  · simp only [one_mul, div_one]; ring
  · simp only [one_mul, div_one]
    rw [show (Q.1 + ⟪e, Q.2⟫ - (Q.1 - ⟪e, Q.2⟫)) / 2 - ⟪e, Q.2⟫ = 0 by ring, zero_smul, add_zero]

lemma rm_le {x m : ℝ} (hx : x ≤ 1) (hm : 0 < m) (hm1 : m ≤ 1) : √x * m ≤ 1 := by
  have := Real.sqrt_le_one.mpr hx
  nlinarith [Real.sqrt_nonneg x]

lemma bessel2 {f : V3} (he : ‖e‖ = 1) (hf : ‖f‖ = 1) (hef : ⟪e, f⟫ = 0) (v : V3) :
    ⟪e, v⟫ ^ 2 + ⟪f, v⟫ ^ 2 ≤ ‖v‖ ^ 2 := by
  have h := real_inner_self_nonneg (x := v - ⟪e, v⟫ • e - ⟪f, v⟫ • f)
  have hfe : ⟪f, e⟫ = 0 := by rw [real_inner_comm]; exact hef
  simp only [inner_sub_left, inner_sub_right, inner_smul_left, inner_smul_right,
    real_inner_self_eq_norm_sq, he, hf, hef, hfe, real_inner_comm v e, real_inner_comm v f,
    RCLike.conj_to_real] at h
  rw [real_inner_comm v e, real_inner_comm v f]
  nlinarith

lemma perp_nonneg (he : ‖e‖ = 1) (v : V3) : 0 ≤ ‖v‖ ^ 2 - ⟪e, v⟫ ^ 2 := by
  have h := abs_real_inner_le_norm e v
  rw [he, one_mul] at h
  nlinarith [abs_nonneg ⟪e, v⟫, sq_abs ⟪e, v⟫, norm_nonneg v]

/-- Domination for a Gaussian smeared around a null plane: width `ℓ` along `e`, width `σ₂`
across. -/
lemma dom_null {ℓ σ2 : ℝ} (hℓ : 0 < ℓ) (hℓ1 : ℓ ≤ 1) (hσ : 0 < σ2) (he : ‖e‖ = 1)
    (BF : (ℝ × V3) →ₗ[ℝ] (ℝ × V3) →ₗ[ℝ] ℝ)
    (hBF : ∀ P : ℝ × V3, ℓ ^ 2 * ((P.1 + ⟪e, P.2⟫) / 2) ^ 2
      + σ2 * (((P.1 - ⟪e, P.2⟫) / 2) ^ 2 + (‖P.2‖ ^ 2 - ⟪e, P.2⟫ ^ 2)) ≤ BF P P)
    (Q : ℝ × V3) :
    6 * π * (√(min 1 σ2 * ℓ / (12 * π))) ^ 2 * (Q.1 ^ 2 + ‖Q.2‖ ^ 2)
      ≤ BF (Lam e (√ℓ)⁻¹ Q) (Lam e (√ℓ)⁻¹ Q) := by
  set c := √ℓ with hcdef
  have hc : 0 < c := Real.sqrt_pos.2 hℓ
  have hc2 : c ^ 2 = ℓ := Real.sq_sqrt hℓ.le
  have hb := hBF (Lam e c⁻¹ Q)
  rw [Lam_plus he, Lam_minus (inv_ne_zero hc.ne') he, Lam_perp he] at hb
  set A := Q.1 + ⟪e, Q.2⟫
  set B := Q.1 - ⟪e, Q.2⟫
  set p := ‖Q.2‖ ^ 2 - ⟪e, Q.2⟫ ^ 2 with hp
  have e1 : ℓ ^ 2 * (c⁻¹ * A / 2) ^ 2 = ℓ * A ^ 2 / 4 := by
    rw [← hc2]; field_simp; ring
  have e2 : (B / c⁻¹ / 2) ^ 2 = ℓ * B ^ 2 / 4 := by
    rw [← hc2]; field_simp; ring
  rw [e1, e2] at hb
  have hr2 : (√(min 1 σ2 * ℓ / (12 * π))) ^ 2 = min 1 σ2 * ℓ / (12 * π) :=
    Real.sq_sqrt (by positivity)
  rw [hr2]
  have hpi : 0 < π := pi_pos
  have hsum : Q.1 ^ 2 + ‖Q.2‖ ^ 2 = (A ^ 2 + B ^ 2) / 2 + p := by
    simp only [A, B, hp]; ring
  rw [hsum]
  have hs1 : min 1 σ2 ≤ 1 := min_le_left _ _
  have hs2 : min 1 σ2 ≤ σ2 := min_le_right _ _
  have hs0 : 0 < min 1 σ2 := lt_min one_pos hσ
  have hp0 : 0 ≤ p := perp_nonneg he Q.2
  have : 6 * π * (min 1 σ2 * ℓ / (12 * π)) = min 1 σ2 * ℓ / 2 := by field_simp; ring
  rw [this]
  nlinarith [mul_le_mul_of_nonneg_right hs1 (by positivity : 0 ≤ ℓ * A ^ 2),
    mul_le_mul_of_nonneg_right hs2 (by positivity : 0 ≤ ℓ * B ^ 2),
    mul_le_mul_of_nonneg_right hs2 hp0, mul_le_mul_of_nonneg_left hℓ1 (mul_nonneg hs0.le hp0)]

/-- Domination for a Gaussian smeared around a timelike plane: width `ℓ` along the missing spatial
direction `f`, width `σ₂` otherwise; boost along `e ⊥ f` by `c = ℓ`. -/
lemma dom_time {ℓ σ2 : ℝ} {f : V3} (hℓ : 0 < ℓ) (hℓ1 : ℓ ≤ 1) (hσ : 0 < σ2) (he : ‖e‖ = 1)
    (hf : ‖f‖ = 1) (hef : ⟪e, f⟫ = 0)
    (BF : (ℝ × V3) →ₗ[ℝ] (ℝ × V3) →ₗ[ℝ] ℝ)
    (hBF : ∀ P : ℝ × V3, σ2 * (P.1 ^ 2 + ‖P.2‖ ^ 2 - ⟪f, P.2⟫ ^ 2) + ℓ ^ 2 * ⟪f, P.2⟫ ^ 2
      ≤ BF P P)
    (Q : ℝ × V3) :
    6 * π * (√(min 1 σ2 * ℓ ^ 2 / (6 * π))) ^ 2 * (Q.1 ^ 2 + ‖Q.2‖ ^ 2)
      ≤ BF (Lam e ℓ⁻¹ Q) (Lam e ℓ⁻¹ Q) := by
  have hb := hBF (Lam e ℓ⁻¹ Q)
  have hfP : ⟪f, (Lam e ℓ⁻¹ Q).2⟫ = ⟪f, Q.2⟫ := by
    unfold Lam
    simp only [inner_add_right, inner_smul_right]
    rw [real_inner_comm e f, hef, mul_zero, add_zero]
  have h1 := Lam_plus (c := ℓ⁻¹) he Q
  have h2 := Lam_minus (inv_ne_zero hℓ.ne') he Q
  have h3 := Lam_perp (c := ℓ⁻¹) he Q
  set P := Lam e ℓ⁻¹ Q
  set A := Q.1 + ⟪e, Q.2⟫
  set B := Q.1 - ⟪e, Q.2⟫
  have hP : P.1 ^ 2 + ‖P.2‖ ^ 2 =
      ((P.1 + ⟪e, P.2⟫) ^ 2 + (P.1 - ⟪e, P.2⟫) ^ 2) / 2 + (‖P.2‖ ^ 2 - ⟪e, P.2⟫ ^ 2) := by ring
  rw [h1, h2, h3, div_inv_eq_mul] at hP
  rw [hfP] at hb
  have hr2 : (√(min 1 σ2 * ℓ ^ 2 / (6 * π))) ^ 2 = min 1 σ2 * ℓ ^ 2 / (6 * π) :=
    Real.sq_sqrt (by positivity)
  rw [hr2]
  have hpi : 0 < π := pi_pos
  have : 6 * π * (min 1 σ2 * ℓ ^ 2 / (6 * π)) = min 1 σ2 * ℓ ^ 2 := by field_simp
  rw [this]
  set s := min 1 σ2
  have hs1 : s ≤ 1 := min_le_left _ _
  have hs2 : s ≤ σ2 := min_le_right _ _
  have hs0 : 0 < s := lt_min one_pos hσ
  set x := ⟪e, Q.2⟫
  set y := ⟪f, Q.2⟫
  set q := ‖Q.2‖ ^ 2 - x ^ 2 - y ^ 2 with hq
  have hq0 : 0 ≤ q := by have := bessel2 he hf hef Q.2; simp only [hq, x, y]; linarith
  have hsum : Q.1 ^ 2 + ‖Q.2‖ ^ 2 = (A ^ 2 + B ^ 2) / 2 + q + y ^ 2 := by
    simp only [A, B, hq, x]; ring
  rw [hsum]
  have hPA : (ℓ⁻¹ * A) ^ 2 ≥ ℓ ^ 2 * A ^ 2 := by
    have : ℓ ^ 2 ≤ ℓ⁻¹ ^ 2 := by
      apply pow_le_pow_left₀ hℓ.le
      rw [le_inv_comm₀ hℓ hℓ]; calc ℓ ≤ 1 := hℓ1
        _ ≤ ℓ⁻¹ := (one_le_inv₀ hℓ).2 hℓ1
    rw [mul_pow]; nlinarith [sq_nonneg A]
  have hP' : P.1 ^ 2 + ‖P.2‖ ^ 2 - y ^ 2 ≥ ℓ ^ 2 * (A ^ 2 + B ^ 2) / 2 + q := by
    rw [hP]; simp only [q, x]; nlinarith [hPA]
  have hl2 : ℓ ^ 2 ≤ 1 := by nlinarith
  nlinarith [mul_le_mul_of_nonneg_left hP' hσ.le, mul_le_mul_of_nonneg_right hs2
      (by positivity : 0 ≤ ℓ ^ 2 * (A ^ 2 + B ^ 2) / 2 + q),
    mul_le_mul_of_nonneg_left hl2 (mul_nonneg hs0.le hq0),
    mul_le_mul_of_nonneg_right hs1 (by positivity : 0 ≤ ℓ ^ 2 * y ^ 2)]

section Rates
open FNE.CAR FNE.CAR.CARSystem

variable {𝒜 : Type*} [Ring 𝒜] [StarRing 𝒜] [Algebra ℂ 𝒜]
    [StarModule ℂ 𝒜] {ιe ιd : Type*} [Fintype ιe] [DecidableEq ιe] [Fintype ιd] [DecidableEq ιd]
    (S : CARSystem (ιe ⊕ ιd) 𝒜) (ρ : State 𝒜) {m : ℝ} (hm : 0 < m) (hm1 : m ≤ 1)
    (F : Measure (ℝ × V3)) (BF : (ℝ × V3) →ₗ[ℝ] (ℝ × V3) →ₗ[ℝ] ℝ)
    (hsym : ∀ x y, BF x y = BF y x)
    (hF0 : ∀ P, Fhat F P = Complex.exp (-((BF P P : ℝ) : ℂ) / 2))
    (ψe : ιe → V3 → ℂ) (ψd : ιd → V3 → ℂ)
    (hψe : ∀ i, MemLp (ψe i) 2) (hψd : ∀ j, MemLp (ψd j) 2)
    (hone : ∀ i i', ∫ p, conj (ψe i p) * ψe i' p = if i = i' then 1 else 0)
    (hond : ∀ j j', ∫ p, conj (ψd j p) * ψd j' p = if j = j' then 1 else 0)
    (hme : ∀ i, Integrable (fun p => ‖ψe i p‖ ^ 2 * (1 + ‖p‖) ^ 3))
    (hmd : ∀ j, Integrable (fun p => ‖ψd j p‖ ^ 2 * (1 + ‖p‖) ^ 3))
include hm hm1 hsym hF0 hψe hψd hone hond hme hmd

/-- **Null-plane rate, tangent direction.** A Gaussian smeared to width `ℓ` along the null
direction `e` (and `σ₂` otherwise) gives a stress lower bound of order `ℓ⁻¹` along `n = e`. -/
theorem rate_null_tangent {ℓ σ2 : ℝ} (hℓ : 0 < ℓ) (hℓ1 : ℓ ≤ 1) (hσ : 0 < σ2) (he : ‖e‖ = 1)
    (t1 t2 : V3) (hframe : ∀ p : V3, ‖p‖ ^ 2 = ⟪e, p⟫ ^ 2 + ⟪t1, p⟫ ^ 2 + ⟪t2, p⟫ ^ 2)
    (hBF : ∀ P : ℝ × V3, ℓ ^ 2 * ((P.1 + ⟪e, P.2⟫) / 2) ^ 2
      + σ2 * (((P.1 - ⟪e, P.2⟫) / 2) ^ 2 + (‖P.2‖ ^ 2 - ⟪e, P.2⟫ ^ 2)) ≤ BF P P) :
    -((12 * π) ^ 2 * Kbar g0 e t1 t2 κ0 / (min 1 σ2 ^ 2 * ℓ))
      ≤ (ρ.ω (S.stress (Amat F m e ψe) (Amat F m e ψd) (Bmat F m e ψe ψd))).re := by
  have hs0 : 0 < min 1 σ2 := lt_min one_pos hσ
  have hpi : 0 < π := pi_pos
  have hx : min 1 σ2 * ℓ / (12 * π) ≤ 1 := by
    rw [div_le_one (by positivity)]
    nlinarith [min_le_left 1 σ2, Real.two_le_pi, mul_le_mul (min_le_left 1 σ2) hℓ1 hℓ.le zero_le_one]
  have hr : 0 < √(min 1 σ2 * ℓ / (12 * π)) := Real.sqrt_pos.2 (by positivity)
  have h := rate_upper_gauss S ρ hm hr (rm_le hx hm hm1) (Real.sqrt_pos.2 hℓ) he he t1 t2 hframe
    F BF hsym hF0 (dom_null hℓ hℓ1 hσ he BF hBF) ψe ψd hψe hψd hone hond hme hmd
  rw [sK_self he, Real.sq_sqrt hℓ.le,
    show (√(min 1 σ2 * ℓ / (12 * π))) ^ 4 = ((√(min 1 σ2 * ℓ / (12 * π))) ^ 2) ^ 2 by ring,
    Real.sq_sqrt (by positivity)] at h
  convert h using 2
  field_simp

/-- **Null-plane rate, any direction.** The same Gaussian gives a bound of order `ℓ⁻³` along any
unit direction `n`. -/
theorem rate_null_any {ℓ σ2 : ℝ} (hℓ : 0 < ℓ) (hℓ1 : ℓ ≤ 1) (hσ : 0 < σ2) (he : ‖e‖ = 1)
    {n : V3} (hn : ‖n‖ = 1)
    (t1 t2 : V3) (hframe : ∀ p : V3, ‖p‖ ^ 2 = ⟪n, p⟫ ^ 2 + ⟪t1, p⟫ ^ 2 + ⟪t2, p⟫ ^ 2)
    (hBF : ∀ P : ℝ × V3, ℓ ^ 2 * ((P.1 + ⟪e, P.2⟫) / 2) ^ 2
      + σ2 * (((P.1 - ⟪e, P.2⟫) / 2) ^ 2 + (‖P.2‖ ^ 2 - ⟪e, P.2⟫ ^ 2)) ≤ BF P P) :
    -(4 * (12 * π) ^ 2 * Kbar g0 n t1 t2 κ0 / (min 1 σ2 ^ 2 * ℓ ^ 3))
      ≤ (ρ.ω (S.stress (Amat F m n ψe) (Amat F m n ψd) (Bmat F m n ψe ψd))).re := by
  have hs0 : 0 < min 1 σ2 := lt_min one_pos hσ
  have hpi : 0 < π := pi_pos
  have hx : min 1 σ2 * ℓ / (12 * π) ≤ 1 := by
    rw [div_le_one (by positivity)]
    nlinarith [min_le_left 1 σ2, Real.two_le_pi, mul_le_mul (min_le_left 1 σ2) hℓ1 hℓ.le zero_le_one]
  have hr : 0 < √(min 1 σ2 * ℓ / (12 * π)) := Real.sqrt_pos.2 (by positivity)
  have hc : 0 < √ℓ := Real.sqrt_pos.2 hℓ
  have h := rate_upper_gauss S ρ hm hr (rm_le hx hm hm1) hc he hn t1 t2 hframe
    F BF hsym hF0 (dom_null hℓ hℓ1 hσ he BF hBF) ψe ψd hψe hψd hone hond hme hmd
  rw [show (√(min 1 σ2 * ℓ / (12 * π))) ^ 4 = ((√(min 1 σ2 * ℓ / (12 * π))) ^ 2) ^ 2 by ring,
    Real.sq_sqrt (by positivity)] at h
  have hsK := sK_le hc he hn
  have hsK0 := sK_pos hc he hn
  have hc1 : √ℓ ≤ 1 := Real.sqrt_le_one.mpr hℓ1
  have hci : √ℓ ≤ (√ℓ)⁻¹ := by rw [le_inv_comm₀ hc hc]; exact hc1.trans ((one_le_inv₀ hc).2 hc1)
  have hsq : sK e √ℓ n ^ 2 ≤ 4 / ℓ := by
    have h2 : sK e √ℓ n ≤ 2 * (√ℓ)⁻¹ := by linarith
    have : sK e √ℓ n ^ 2 ≤ (2 * (√ℓ)⁻¹) ^ 2 := pow_le_pow_left₀ hsK0.le h2 2
    rw [mul_pow, inv_pow, Real.sq_sqrt hℓ.le] at this
    linarith [show (4 : ℝ) / ℓ = 2 ^ 2 * ℓ⁻¹ by ring]
  have hK := Kbar_g0_nonneg n t1 t2
  have hpos : 0 ≤ ((min 1 σ2 * ℓ / (12 * π)) ^ 2)⁻¹ * Kbar g0 n t1 t2 κ0 := by positivity
  have := mul_le_mul_of_nonneg_right hsq hpos
  have heq : 4 / ℓ * (((min 1 σ2 * ℓ / (12 * π)) ^ 2)⁻¹ * Kbar g0 n t1 t2 κ0)
      = 4 * (12 * π) ^ 2 * Kbar g0 n t1 t2 κ0 / (min 1 σ2 ^ 2 * ℓ ^ 3) := by
    field_simp
  linarith

/-- **Timelike-plane rate.** A Gaussian smeared to width `ℓ` along the spatial direction `f`
(and `σ₂` otherwise), boosted along `e ⊥ f` by `ℓ`, gives a bound of order `ℓ⁻²` along `n = e`. -/
theorem rate_time_tangent {ℓ σ2 : ℝ} {f : V3} (hℓ : 0 < ℓ) (hℓ1 : ℓ ≤ 1) (hσ : 0 < σ2)
    (he : ‖e‖ = 1) (hf : ‖f‖ = 1) (hef : ⟪e, f⟫ = 0)
    (t1 t2 : V3) (hframe : ∀ p : V3, ‖p‖ ^ 2 = ⟪e, p⟫ ^ 2 + ⟪t1, p⟫ ^ 2 + ⟪t2, p⟫ ^ 2)
    (hBF : ∀ P : ℝ × V3, σ2 * (P.1 ^ 2 + ‖P.2‖ ^ 2 - ⟪f, P.2⟫ ^ 2) + ℓ ^ 2 * ⟪f, P.2⟫ ^ 2
      ≤ BF P P) :
    -((6 * π) ^ 2 * Kbar g0 e t1 t2 κ0 / (min 1 σ2 ^ 2 * ℓ ^ 2))
      ≤ (ρ.ω (S.stress (Amat F m e ψe) (Amat F m e ψd) (Bmat F m e ψe ψd))).re := by
  have hs0 : 0 < min 1 σ2 := lt_min one_pos hσ
  have hpi : 0 < π := pi_pos
  have hl2 : ℓ ^ 2 ≤ 1 := by nlinarith
  have hx : min 1 σ2 * ℓ ^ 2 / (6 * π) ≤ 1 := by
    rw [div_le_one (by positivity)]
    nlinarith [min_le_left 1 σ2, Real.two_le_pi, mul_le_mul (min_le_left 1 σ2) hl2 (sq_nonneg ℓ) zero_le_one]
  have hr : 0 < √(min 1 σ2 * ℓ ^ 2 / (6 * π)) := Real.sqrt_pos.2 (by positivity)
  have h := rate_upper_gauss S ρ hm hr (rm_le hx hm hm1) hℓ he he t1 t2 hframe
    F BF hsym hF0 (dom_time hℓ hℓ1 hσ he hf hef BF hBF) ψe ψd hψe hψd hone hond hme hmd
  rw [sK_self he,
    show (√(min 1 σ2 * ℓ ^ 2 / (6 * π))) ^ 4 = ((√(min 1 σ2 * ℓ ^ 2 / (6 * π))) ^ 2) ^ 2 by ring,
    Real.sq_sqrt (by positivity)] at h
  convert h using 2
  field_simp

/-- **Isotropic Gaussian rate.** A Gaussian whose covariance dominates `μ` times the Euclidean
norm gives a bound of order `μ⁻²` along any direction. -/
theorem rate_iso_gauss {μ : ℝ} (hμ : 0 < μ) (hμ1 : μ ≤ 1) {n : V3} (hn : ‖n‖ = 1)
    (t1 t2 : V3) (hframe : ∀ p : V3, ‖p‖ ^ 2 = ⟪n, p⟫ ^ 2 + ⟪t1, p⟫ ^ 2 + ⟪t2, p⟫ ^ 2)
    (hBF : ∀ P : ℝ × V3, μ * (P.1 ^ 2 + ‖P.2‖ ^ 2) ≤ BF P P) :
    -((6 * π) ^ 2 * Kbar g0 n t1 t2 κ0 / μ ^ 2)
      ≤ (ρ.ω (S.stress (Amat F m n ψe) (Amat F m n ψd) (Bmat F m n ψe ψd))).re := by
  have hpi : 0 < π := pi_pos
  have hx : μ / (6 * π) ≤ 1 := by
    rw [div_le_one (by positivity)]; nlinarith [Real.two_le_pi]
  have hr : 0 < √(μ / (6 * π)) := Real.sqrt_pos.2 (by positivity)
  have hdom : ∀ Q : ℝ × V3, 6 * π * (√(μ / (6 * π))) ^ 2 * (Q.1 ^ 2 + ‖Q.2‖ ^ 2)
      ≤ BF (Lam n 1⁻¹ Q) (Lam n 1⁻¹ Q) := fun Q => by
    rw [inv_one, Lam_one, Real.sq_sqrt (by positivity)]
    have := hBF Q
    have : 6 * π * (μ / (6 * π)) = μ := by field_simp
    nlinarith
  have h := rate_upper_gauss S ρ hm hr (rm_le hx hm hm1) one_pos hn hn t1 t2 hframe
    F BF hsym hF0 hdom ψe ψd hψe hψd hone hond hme hmd
  rw [sK_self hn,
    show (√(μ / (6 * π))) ^ 4 = ((√(μ / (6 * π))) ^ 2) ^ 2 by ring,
    Real.sq_sqrt (by positivity)] at h
  convert h using 2
  field_simp

end Rates

end FNE.Gauss
