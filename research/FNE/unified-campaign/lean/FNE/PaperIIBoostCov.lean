import FNE.PaperIIBoost

open MeasureTheory Real ComplexConjugate
open scoped InnerProductSpace RealInnerProductSpace

/-! # Paper II: Lorentz covariance of the stress kernels under boosts

`Lam e c` boosts four-vectors along the unit vector `e` (light-cone factor `c`), `Bc` is the
induced map on the mass shell (`P4_Bc`), and the Minkowski pairing is invariant (`mink_Lam`).
A boosted null direction is `Λ(1,n) = sK (1, nK)` with `nK` again a unit vector, and
`λⁿ_p = sK · λ^{nK}_{Bc p}`. Consequently (`Aker_Bc`, `Bker_Bc`)
`A_n(F)(p,q) = sK² √(E_{p'}E_{q'}/(E_pE_q)) · A_{nK}(Λ_*F)(p',q')` with `p' = Bc p`. -/

noncomputable section

namespace FNE.Boost

open FNE.PaperIIKernel

variable {m c : ℝ} {e : V3}

/-! ### Frame-free facts about `Bc` -/

/-- Transverse mass of `p` relative to `e`. -/
def muT (m : ℝ) (e p : V3) : ℝ := m ^ 2 + ‖p‖ ^ 2 - ⟪e, p⟫ ^ 2

lemma inner_le_norm (he : ‖e‖ = 1) (p : V3) : ⟪e, p⟫ ^ 2 ≤ ‖p‖ ^ 2 := by
  have h := abs_real_inner_le_norm e p
  rw [he, one_mul] at h
  have := abs_nonneg ⟪e, p⟫
  nlinarith [sq_abs ⟪e, p⟫]

lemma muT_pos (hm : 0 < m) (he : ‖e‖ = 1) (p : V3) : 0 < muT m e p := by
  unfold muT; have := inner_le_norm he p; nlinarith [sq_pos_of_pos hm]

lemma Eμ_muT (_hm : 0 < m) (_he : ‖e‖ = 1) (p : V3) : Eμ (muT m e p) ⟪e, p⟫ = En m p := by
  unfold Eμ En muT; ring_nf

lemma inner_shift (he : ‖e‖ = 1) (p : V3) (t : ℝ) : ⟪e, p + t • e⟫ = ⟪e, p⟫ + t := by
  rw [inner_add_right, inner_smul_right, real_inner_self_eq_norm_sq, he]; ring

lemma norm_shift (he : ‖e‖ = 1) (p : V3) (t : ℝ) :
    ‖p + t • e‖ ^ 2 = ‖p‖ ^ 2 + 2 * t * ⟪e, p⟫ + t ^ 2 := by
  rw [norm_add_sq_real, norm_smul, inner_smul_right, real_inner_comm, he, Real.norm_eq_abs]
  rw [mul_pow, sq_abs]; ring

lemma inner_Bc (he : ‖e‖ = 1) (p : V3) :
    ⟪e, Bc m e c p⟫ = phi (muT m e p) c ⟪e, p⟫ := by
  unfold Bc; rw [inner_shift he]; unfold muT; ring

lemma muT_Bc (he : ‖e‖ = 1) (p : V3) : muT m e (Bc m e c p) = muT m e p := by
  have h1 := inner_Bc (m := m) (c := c) he p
  unfold Bc at *
  unfold muT at *
  rw [norm_shift he, h1]; ring

lemma Bc_inv (hm : 0 < m) (hc : 0 < c) (he : ‖e‖ = 1) (p : V3) :
    Bc m e c⁻¹ (Bc m e c p) = p := by
  have h1 := inner_Bc (m := m) (c := c) he p
  have h2 := muT_Bc (m := m) (c := c) he p
  have h3 := phi_inv (muT_pos hm he p) hc ⟪e, p⟫
  have hB : Bc m e c⁻¹ (Bc m e c p) = Bc m e c p +
      (phi (muT m e (Bc m e c p)) c⁻¹ ⟪e, Bc m e c p⟫ - ⟪e, Bc m e c p⟫) • e := rfl
  rw [hB, h1, h2, h3]
  unfold Bc
  rw [add_assoc, ← add_smul]
  have : phi (m ^ 2 + ‖p‖ ^ 2 - ⟪e, p⟫ ^ 2) c ⟪e, p⟫ - ⟪e, p⟫ +
      (⟪e, p⟫ - phi (muT m e p) c ⟪e, p⟫) = 0 := by unfold muT; ring
  rw [this, zero_smul, add_zero]

lemma En_Bc (hm : 0 < m) (hc : 0 < c) (he : ‖e‖ = 1) (p : V3) :
    En m (Bc m e c p) = Psi (muT m e p) c ⟪e, p⟫ := by
  have hμ := muT_pos hm he p
  rw [← Eμ_phi hμ hc]
  have h1 := inner_Bc (m := m) (c := c) he p
  have h2 := muT_Bc (m := m) (c := c) he p
  rw [← Eμ_muT hm he, h2, h1]

/-! ### The Lorentz boost on spacetime vectors -/

/-- Boost of a four-vector `(t, v)` along `e`: `t + x ↦ c(t + x)`, `t - x ↦ (t - x)/c`. -/
def Lam (e : V3) (c : ℝ) (P : ℝ × V3) : ℝ × V3 :=
  ((c * (P.1 + ⟪e, P.2⟫) + (P.1 - ⟪e, P.2⟫) / c) / 2,
   P.2 + ((c * (P.1 + ⟪e, P.2⟫) - (P.1 - ⟪e, P.2⟫) / c) / 2 - ⟪e, P.2⟫) • e)

/-- Minkowski pairing (+ - - -). -/
def mink (P X : ℝ × V3) : ℝ := P.1 * X.1 - ⟪P.2, X.2⟫

lemma continuous_Lam (e : V3) (c : ℝ) : Continuous (Lam e c) := by
  unfold Lam; fun_prop

lemma Lam_sub (e : V3) (c : ℝ) (P Q : ℝ × V3) : Lam e c (P - Q) = Lam e c P - Lam e c Q := by
  unfold Lam
  ext
  · simp only [Prod.fst_sub, Prod.snd_sub, inner_sub_right]; ring
  · simp only [Prod.fst_sub, Prod.snd_sub, inner_sub_right, sub_smul]
    simp only [PiLp.sub_apply, PiLp.add_apply, PiLp.smul_apply, smul_eq_mul]; ring

lemma Lam_add (e : V3) (c : ℝ) (P Q : ℝ × V3) : Lam e c (P + Q) = Lam e c P + Lam e c Q := by
  unfold Lam
  ext
  · simp only [Prod.fst_add, Prod.snd_add, inner_add_right]; ring
  · simp only [Prod.fst_add, Prod.snd_add, inner_add_right]
    simp only [PiLp.add_apply, PiLp.smul_apply, smul_eq_mul]; ring

lemma mink_Lam (hc : 0 < c) (he : ‖e‖ = 1) (P X : ℝ × V3) :
    mink (Lam e c P) (Lam e c X) = mink P X := by
  unfold mink Lam
  simp only
  set a := (c * (P.1 + ⟪e, P.2⟫) - (P.1 - ⟪e, P.2⟫) / c) / 2 - ⟪e, P.2⟫
  set b := (c * (X.1 + ⟪e, X.2⟫) - (X.1 - ⟪e, X.2⟫) / c) / 2 - ⟪e, X.2⟫
  have hi : ⟪P.2 + a • e, X.2 + b • e⟫ = ⟪P.2, X.2⟫ + b * ⟪e, P.2⟫ + a * ⟪e, X.2⟫ + a * b := by
    rw [inner_add_left, inner_add_right, inner_add_right, inner_smul_left, inner_smul_right,
      inner_smul_left, inner_smul_right, real_inner_self_eq_norm_sq, he, real_inner_comm P.2 e]
    simp; ring
  rw [hi]
  simp only [a, b]
  field_simp
  ring

lemma P4_Bc (hm : 0 < m) (hc : 0 < c) (he : ‖e‖ = 1) (p : V3) :
    P4 m (Bc m e c p) = Lam e c (P4 m p) := by
  have hE := Eμ_muT (m := m) hm he p
  refine Prod.ext ?_ ?_
  · show En m (Bc m e c p) = (c * (En m p + ⟪e, p⟫) + (En m p - ⟪e, p⟫) / c) / 2
    rw [En_Bc hm hc he]
    unfold Psi
    rw [hE]
  · show Bc m e c p = p + ((c * (En m p + ⟪e, p⟫) - (En m p - ⟪e, p⟫) / c) / 2 - ⟪e, p⟫) • e
    have h : phi (m ^ 2 + ‖p‖ ^ 2 - ⟪e, p⟫ ^ 2) c ⟪e, p⟫
        = (c * (En m p + ⟪e, p⟫) - (En m p - ⟪e, p⟫) / c) / 2 := by
      unfold phi; rw [show m ^ 2 + ‖p‖ ^ 2 - ⟪e, p⟫ ^ 2 = muT m e p from rfl, hE]
    unfold Bc; rw [h]

/-! ### Fourier transform covariance -/

lemma Fhat_map (hc : 0 < c) (he : ‖e‖ = 1) (F : Measure (ℝ × V3)) (P : ℝ × V3) :
    Fhat (Measure.map (Lam e c) F) (Lam e c P) = Fhat F P := by
  unfold Fhat
  rw [integral_map (continuous_Lam e c).aemeasurable (continuous_phase' _).aestronglyMeasurable]
  refine integral_congr_ae (Filter.Eventually.of_forall fun x => ?_)
  have h := mink_Lam hc he P x
  unfold mink at h
  simp only [h]

lemma lam_pos' (hm : 0 < m) {n : V3} (hn : ‖n‖ = 1) (p : V3) : 0 < lam m n p := by
  unfold lam En
  have h := abs_real_inner_le_norm n p
  rw [hn, one_mul] at h
  have h2 : ‖p‖ < √(m ^ 2 + ‖p‖ ^ 2) :=
    (Real.lt_sqrt (norm_nonneg p)).2 (by nlinarith [sq_pos_of_pos hm])
  linarith [le_abs_self ⟪n, p⟫]

/-! ### The null direction after the boost -/

/-- Time component of the boosted null vector `Λ(1, n)`. -/
def sK (e : V3) (c : ℝ) (n : V3) : ℝ := (Lam e c (1, n)).1

/-- Boosted null direction: `Λ(1, n) = sK (1, nK)`. -/
def nK (e : V3) (c : ℝ) (n : V3) : V3 := (sK e c n)⁻¹ • (Lam e c (1, n)).2

lemma sK_pos (hc : 0 < c) (he : ‖e‖ = 1) {n : V3} (hn : ‖n‖ = 1) : 0 < sK e c n := by
  unfold sK Lam
  simp only
  have h := abs_real_inner_le_norm e n
  rw [he, hn, mul_one] at h
  have h1 := neg_abs_le ⟪e, n⟫; have h2 := le_abs_self ⟪e, n⟫
  have key : 0 < c * (c * (1 + ⟪e, n⟫) + (1 - ⟪e, n⟫) / c) := by
    rw [mul_add, mul_div_cancel₀ _ hc.ne']
    rcases le_or_gt ⟪e, n⟫ 0 with hy | hy
    · nlinarith [sq_nonneg c]
    · nlinarith [sq_pos_of_pos hc]
  have := (pos_iff_pos_of_mul_pos key).1 hc
  linarith

lemma lam_eq_mink (n p : V3) : lam m n p = mink (1, n) (P4 m p) := by
  unfold lam mink P4; simp

lemma lam_Bc (hm : 0 < m) (hc : 0 < c) (he : ‖e‖ = 1) {n : V3} (hn : ‖n‖ = 1) (p : V3) :
    lam m n p = sK e c n * lam m (nK e c n) (Bc m e c p) := by
  have hs := (sK_pos hc he hn).ne'
  rw [lam_eq_mink, ← mink_Lam hc he, ← P4_Bc hm hc he]
  unfold sK at hs
  unfold mink lam nK P4 sK
  simp only
  rw [inner_smul_left]
  simp only [conj_trivial]
  field_simp

lemma norm_nK (hc : 0 < c) (he : ‖e‖ = 1) {n : V3} (hn : ‖n‖ = 1) : ‖nK e c n‖ = 1 := by
  have hs := sK_pos hc he hn
  have h0 := mink_Lam hc he (1, n) (1, n)
  have h1 : mink (1, n) (1, n) = 0 := by
    unfold mink; simp only; rw [real_inner_self_eq_norm_sq, hn]; ring
  rw [h1] at h0
  unfold mink at h0
  have hw : ‖(Lam e c (1, n)).2‖ = sK e c n := by
    have : ‖(Lam e c (1, n)).2‖ ^ 2 = sK e c n ^ 2 := by
      rw [← real_inner_self_eq_norm_sq]; unfold sK; linarith
    have hn0 := norm_nonneg (Lam e c (1, n)).2
    nlinarith [sq_nonneg (‖(Lam e c (1, n)).2‖ - sK e c n),
      sq_nonneg (‖(Lam e c (1, n)).2‖ + sK e c n)]
  unfold nK
  rw [norm_smul, hw, Real.norm_eq_abs, abs_inv, abs_of_pos hs, inv_mul_cancel₀ hs.ne']

/-! ### Kernel covariance -/

lemma sqrt_split {s a b E1 E2 F1 F2 : ℝ} (hs : 0 < s) (_ha : 0 ≤ a) (_hb : 0 ≤ b)
    (hE1 : 0 < E1) (hE2 : 0 < E2) (hF1 : 0 < F1) (hF2 : 0 < F2) :
    √(s * a * (s * b) / (E1 * E2)) = s * √(F1 * F2 / (E1 * E2)) * √(a * b / (F1 * F2)) := by
  calc √(s * a * (s * b) / (E1 * E2))
      = √(s ^ 2 * (F1 * F2 / (E1 * E2) * (a * b / (F1 * F2)))) := by congr 1; field_simp
    _ = s * (√(F1 * F2 / (E1 * E2)) * √(a * b / (F1 * F2))) := by
      rw [Real.sqrt_mul (sq_nonneg s), Real.sqrt_sq hs.le, Real.sqrt_mul (by positivity)]
    _ = _ := by ring

theorem Aker_Bc (hm : 0 < m) (hc : 0 < c) (he : ‖e‖ = 1) (F : Measure (ℝ × V3))
    {n : V3} (hn : ‖n‖ = 1) (p q : V3) :
    Aker F m n p q = ((sK e c n ^ 2 * √(En m (Bc m e c p) * En m (Bc m e c q) /
        (En m p * En m q)) : ℝ) : ℂ) *
      Aker (Measure.map (Lam e c) F) m (nK e c n) (Bc m e c p) (Bc m e c q) := by
  have hF : Fhat F (P4 m p - P4 m q) =
      Fhat (Measure.map (Lam e c) F) (P4 m (Bc m e c p) - P4 m (Bc m e c q)) := by
    rw [P4_Bc hm hc he, P4_Bc hm hc he, ← Lam_sub, Fhat_map hc he]
  have hs := sK_pos hc he hn
  have hn' := norm_nK hc he hn
  have hlp := FNE.Boost.lam_pos' hm hn' (Bc m e c p)
  have hlq := FNE.Boost.lam_pos' hm hn' (Bc m e c q)
  unfold Aker pref
  rw [hF, lam_Bc hm hc he hn p, lam_Bc hm hc he hn q,
    sqrt_split hs hlp.le hlq.le (En_pos m hm p) (En_pos m hm q) (En_pos m hm _) (En_pos m hm _)]
  push_cast
  ring

theorem Bker_Bc (hm : 0 < m) (hc : 0 < c) (he : ‖e‖ = 1) (F : Measure (ℝ × V3))
    {n : V3} (hn : ‖n‖ = 1) (p q : V3) :
    Bker F m n p q = ((sK e c n ^ 2 * √(En m (Bc m e c p) * En m (Bc m e c q) /
        (En m p * En m q)) : ℝ) : ℂ) *
      Bker (Measure.map (Lam e c) F) m (nK e c n) (Bc m e c p) (Bc m e c q) := by
  have hF : Fhat F (P4 m p + P4 m q) =
      Fhat (Measure.map (Lam e c) F) (P4 m (Bc m e c p) + P4 m (Bc m e c q)) := by
    rw [P4_Bc hm hc he, P4_Bc hm hc he, ← Lam_add, Fhat_map hc he]
  have hs := sK_pos hc he hn
  have hn' := norm_nK hc he hn
  have hlp := FNE.Boost.lam_pos' hm hn' (Bc m e c p)
  have hlq := FNE.Boost.lam_pos' hm hn' (Bc m e c q)
  unfold Bker pref
  rw [hF, lam_Bc hm hc he hn p, lam_Bc hm hc he hn q,
    sqrt_split hs hlp.le hlq.le (En_pos m hm p) (En_pos m hm q) (En_pos m hm _) (En_pos m hm _)]
  push_cast
  ring

end FNE.Boost
