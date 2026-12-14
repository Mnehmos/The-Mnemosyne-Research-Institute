/-
Paper II (2.5) Theorem 3, upper halves (S039).

Uniform in the direction: for the null-plane Gaussian, Re<stress_n> >= -C l^-1 (1 + (1 - e.n)/l)^2;
for the timelike-plane Gaussian with normal f, Re<stress_n> >= -C l^-2 (1 + |f.n|/l)^2. The timelike
proof boosts along the in-plane direction closest to n by c = max(|f.n|, l), as in the paper.
-/
import FNE.PaperIIRatesGauss

open MeasureTheory Real ComplexConjugate
open scoped RealInnerProductSpace
noncomputable section

namespace FNE.Gauss

open FNE.PaperIIKernel FNE.PaperIIThm1Link FNE.Boost

variable {e : V3} {c : ℝ}

lemma sK_eq (e : V3) (c : ℝ) (n : V3) :
    sK e c n = (c * (1 + ⟪e, n⟫) + (1 - ⟪e, n⟫) / c) / 2 := rfl

lemma inner_le_one {u v : V3} (hu : ‖u‖ = 1) (hv : ‖v‖ = 1) : |⟪u, v⟫| ≤ 1 := by
  have := abs_real_inner_le_norm u v; rw [hu, hv, mul_one] at this; exact this

/-- A unit vector orthogonal to `f` that is as close to `n` as the plane allows. -/
lemma exists_inplane {f n : V3} (hf : ‖f‖ = 1) (hn : ‖n‖ = 1) :
    ∃ e' : V3, ‖e'‖ = 1 ∧ ⟪e', f⟫ = 0 ∧ 1 - ⟪f, n⟫ ^ 2 ≤ ⟪e', n⟫ := by
  set w := n - ⟪f, n⟫ • f with hw
  have hwn : ‖w‖ ^ 2 = 1 - ⟪f, n⟫ ^ 2 := by
    rw [hw, @norm_sub_sq_real, norm_smul, inner_smul_right, real_inner_comm n f, hn, hf,
      Real.norm_eq_abs, mul_pow, sq_abs]; ring
  have hwf : ⟪w, f⟫ = 0 := by
    rw [hw, inner_sub_left, inner_smul_left, real_inner_self_eq_norm_sq, hf, real_inner_comm n f]
    simp
  have hwn' : ⟪w, n⟫ = ‖w‖ ^ 2 := by
    have : ⟪w, w⟫ = ⟪w, n⟫ := by
      conv_lhs => rw [hw]
      rw [inner_sub_right, inner_smul_right, hwf, mul_zero, sub_zero]
    rw [← this, real_inner_self_eq_norm_sq]
  by_cases h0 : w = 0
  · obtain ⟨b, hb⟩ := exists_basis f hf
    refine ⟨b 1, b.orthonormal.1 1, ?_, ?_⟩
    · rw [← hb]; exact b.orthonormal.2 (by decide)
    · have hn' : n = ⟪f, n⟫ • f := by rw [← sub_eq_zero]; exact h0
      have h1 : ⟪b 1, f⟫ = 0 := by rw [← hb]; exact b.orthonormal.2 (by decide)
      have key : ⟪b 1, n⟫ = 0 := by
        have := congrArg (fun v => ⟪b 1, v⟫) hn'
        simp only [inner_smul_right, h1, mul_zero] at this; exact this
      rw [key]
      have : ‖w‖ ^ 2 = 0 := by rw [h0, norm_zero]; ring
      linarith
  · have hpos : 0 < ‖w‖ := norm_pos_iff.2 h0
    have hle : ‖w‖ ≤ 1 := by
      have : ‖w‖ ^ 2 ≤ 1 := by rw [hwn]; nlinarith [sq_nonneg ⟪f, n⟫]
      nlinarith
    refine ⟨‖w‖⁻¹ • w, ?_, ?_, ?_⟩
    · rw [norm_smul, norm_inv, norm_norm, inv_mul_cancel₀ hpos.ne']
    · rw [inner_smul_left, hwf]; simp
    · rw [inner_smul_left, hwn', ← hwn]
      simp only [RCLike.conj_to_real]
      rw [show ‖w‖⁻¹ * ‖w‖ ^ 2 = ‖w‖ by field_simp]
      nlinarith

/-- Timelike-plane domination with any boost factor `ℓ ≤ c ≤ 1` along `e ⊥ f`. -/
lemma dom_time_c {ℓ σ2 : ℝ} {f : V3} (hℓ : 0 < ℓ) (hσ : 0 < σ2) (hℓc : ℓ ≤ c) (hc1 : c ≤ 1)
    (he : ‖e‖ = 1) (hf : ‖f‖ = 1) (hef : ⟪e, f⟫ = 0)
    (BF : (ℝ × V3) →ₗ[ℝ] (ℝ × V3) →ₗ[ℝ] ℝ)
    (hBF : ∀ P : ℝ × V3, σ2 * (P.1 ^ 2 + ‖P.2‖ ^ 2 - ⟪f, P.2⟫ ^ 2) + ℓ ^ 2 * ⟪f, P.2⟫ ^ 2
      ≤ BF P P)
    (Q : ℝ × V3) :
    6 * π * (√(min 1 σ2 * ℓ ^ 2 / (6 * π))) ^ 2 * (Q.1 ^ 2 + ‖Q.2‖ ^ 2)
      ≤ BF (Lam e c⁻¹ Q) (Lam e c⁻¹ Q) := by
  have hc : 0 < c := hℓ.trans_le hℓc
  have hb := hBF (Lam e c⁻¹ Q)
  have hfP : ⟪f, (Lam e c⁻¹ Q).2⟫ = ⟪f, Q.2⟫ := by
    unfold Lam
    simp only [inner_add_right, inner_smul_right]
    rw [real_inner_comm e f, hef, mul_zero, add_zero]
  have h1 := Lam_plus (c := c⁻¹) he Q
  have h2 := Lam_minus (inv_ne_zero hc.ne') he Q
  have h3 := Lam_perp (c := c⁻¹) he Q
  set P := Lam e c⁻¹ Q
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
  have hℓ1 : ℓ ≤ 1 := hℓc.trans hc1
  have hPA : (c⁻¹ * A) ^ 2 ≥ ℓ ^ 2 * A ^ 2 := by
    have : ℓ ^ 2 ≤ c⁻¹ ^ 2 := by
      apply pow_le_pow_left₀ hℓ.le
      exact hℓ1.trans ((one_le_inv₀ hc).2 hc1)
    rw [mul_pow]; nlinarith [sq_nonneg A]
  have hPB : (B * c) ^ 2 ≥ ℓ ^ 2 * B ^ 2 := by
    have : ℓ ^ 2 ≤ c ^ 2 := pow_le_pow_left₀ hℓ.le hℓc 2
    rw [mul_pow]; nlinarith [sq_nonneg B]
  have hP' : P.1 ^ 2 + ‖P.2‖ ^ 2 - y ^ 2 ≥ ℓ ^ 2 * (A ^ 2 + B ^ 2) / 2 + q := by
    rw [hP]; simp only [q, x]; linarith [hPA, hPB]
  have hl2 : ℓ ^ 2 ≤ 1 := by nlinarith
  have ha := mul_le_mul_of_nonneg_left hP' hσ.le
  have hb2 := mul_le_mul_of_nonneg_right hs2 (by positivity : 0 ≤ ℓ ^ 2 * (A ^ 2 + B ^ 2) / 2 + q)
  have hc2 := mul_le_mul_of_nonneg_left hl2 (mul_nonneg hs0.le hq0)
  have hd := mul_le_mul_of_nonneg_right hs1 (by positivity : 0 ≤ ℓ ^ 2 * y ^ 2)
  linarith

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

/-- **Paper II Theorem 3, null plane, upper half (uniform in the direction).** For every unit
direction `n`, `Re⟨stress_n⟩ ≥ -C ℓ⁻¹ (1 + (1 - e·n)/ℓ)²`, with one constant for all `n`. -/
theorem thm3_null_upper {ℓ σ2 : ℝ} (hℓ : 0 < ℓ) (hℓ1 : ℓ ≤ 1) (hσ : 0 < σ2) (he : ‖e‖ = 1)
    {n : V3} (hn : ‖n‖ = 1)
    (t1 t2 : V3) (hframe : ∀ p : V3, ‖p‖ ^ 2 = ⟪n, p⟫ ^ 2 + ⟪t1, p⟫ ^ 2 + ⟪t2, p⟫ ^ 2)
    (hBF : ∀ P : ℝ × V3, ℓ ^ 2 * ((P.1 + ⟪e, P.2⟫) / 2) ^ 2
      + σ2 * (((P.1 - ⟪e, P.2⟫) / 2) ^ 2 + (‖P.2‖ ^ 2 - ⟪e, P.2⟫ ^ 2)) ≤ BF P P) :
    -((12 * π) ^ 2 * Kbar g0 n t1 t2 κ0 * (1 + (1 - ⟪e, n⟫) / ℓ) ^ 2 / (min 1 σ2 ^ 2 * ℓ))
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
  have hsK0 := sK_pos hc he hn
  have hxn := abs_le.1 (inner_le_one he hn)
  set x := ⟪e, n⟫
  have hl : √ℓ ^ 2 = ℓ := Real.sq_sqrt hℓ.le
  have hb : sK e √ℓ n ≤ √ℓ + (1 - x) / √ℓ := by
    rw [sK_eq]
    have : √ℓ * (1 + x) ≤ 2 * √ℓ := by nlinarith
    have : 0 ≤ (1 - x) / √ℓ := div_nonneg (by linarith) hc.le
    linarith
  have hsq : sK e √ℓ n ^ 2 ≤ ℓ * (1 + (1 - x) / ℓ) ^ 2 := by
    have := pow_le_pow_left₀ hsK0.le hb 2
    have heq : (√ℓ + (1 - x) / √ℓ) ^ 2 = ℓ * (1 + (1 - x) / ℓ) ^ 2 := by
      field_simp; rw [hl]; ring
    linarith
  have hK := Kbar_g0_nonneg n t1 t2
  have hpos : 0 ≤ ((min 1 σ2 * ℓ / (12 * π)) ^ 2)⁻¹ * Kbar g0 n t1 t2 κ0 := by positivity
  have := mul_le_mul_of_nonneg_right hsq hpos
  have heq : ℓ * (1 + (1 - x) / ℓ) ^ 2 * (((min 1 σ2 * ℓ / (12 * π)) ^ 2)⁻¹ * Kbar g0 n t1 t2 κ0)
      = (12 * π) ^ 2 * Kbar g0 n t1 t2 κ0 * (1 + (1 - x) / ℓ) ^ 2 / (min 1 σ2 ^ 2 * ℓ) := by
    field_simp
  linarith

/-- **Paper II Theorem 3, timelike plane, upper half (uniform in the direction).** For every unit
direction `n`, `Re⟨stress_n⟩ ≥ -C ℓ⁻² (1 + |f·n|/ℓ)²`, where `f` is the normal of the plane. -/
theorem thm3_time_upper {ℓ σ2 : ℝ} {f : V3} (hℓ : 0 < ℓ) (hℓ1 : ℓ ≤ 1) (hσ : 0 < σ2)
    (hf : ‖f‖ = 1) {n : V3} (hn : ‖n‖ = 1)
    (t1 t2 : V3) (hframe : ∀ p : V3, ‖p‖ ^ 2 = ⟪n, p⟫ ^ 2 + ⟪t1, p⟫ ^ 2 + ⟪t2, p⟫ ^ 2)
    (hBF : ∀ P : ℝ × V3, σ2 * (P.1 ^ 2 + ‖P.2‖ ^ 2 - ⟪f, P.2⟫ ^ 2) + ℓ ^ 2 * ⟪f, P.2⟫ ^ 2
      ≤ BF P P) :
    -(4 * (6 * π) ^ 2 * Kbar g0 n t1 t2 κ0 * (1 + |⟪f, n⟫| / ℓ) ^ 2 / (min 1 σ2 ^ 2 * ℓ ^ 2))
      ≤ (ρ.ω (S.stress (Amat F m n ψe) (Amat F m n ψd) (Bmat F m n ψe ψd))).re := by
  obtain ⟨e', he', hef, hen⟩ := exists_inplane hf hn
  set h := |⟪f, n⟫| with hhdef
  have hh0 : 0 ≤ h := abs_nonneg _
  have hh1 : h ≤ 1 := inner_le_one hf hn
  set c := max h ℓ with hcdef
  have hℓc : ℓ ≤ c := le_max_right _ _
  have hhc : h ≤ c := le_max_left _ _
  have hc1 : c ≤ 1 := max_le hh1 hℓ1
  have hc : 0 < c := hℓ.trans_le hℓc
  have hs0 : 0 < min 1 σ2 := lt_min one_pos hσ
  have hpi : 0 < π := pi_pos
  have hl2 : ℓ ^ 2 ≤ 1 := by nlinarith
  have hx : min 1 σ2 * ℓ ^ 2 / (6 * π) ≤ 1 := by
    rw [div_le_one (by positivity)]
    nlinarith [min_le_left 1 σ2, Real.two_le_pi, mul_le_mul (min_le_left 1 σ2) hl2 (sq_nonneg ℓ) zero_le_one]
  have hr : 0 < √(min 1 σ2 * ℓ ^ 2 / (6 * π)) := Real.sqrt_pos.2 (by positivity)
  have h0 := rate_upper_gauss S ρ hm hr (rm_le hx hm hm1) hc he' hn t1 t2 hframe
    F BF hsym hF0 (dom_time_c hℓ hσ hℓc hc1 he' hf hef BF hBF) ψe ψd hψe hψd hone hond hme hmd
  rw [show (√(min 1 σ2 * ℓ ^ 2 / (6 * π))) ^ 4 = ((√(min 1 σ2 * ℓ ^ 2 / (6 * π))) ^ 2) ^ 2 by ring,
    Real.sq_sqrt (by positivity)] at h0
  have hsK0 := sK_pos hc he' hn
  have hxn := abs_le.1 (inner_le_one he' hn)
  have hh2 : ⟪f, n⟫ ^ 2 = h ^ 2 := (sq_abs _).symm
  have hb : sK e' c n ≤ 2 * (ℓ + h) := by
    rw [sK_eq]
    have h1x : 1 - ⟪e', n⟫ ≤ h ^ 2 := by linarith
    have : c * (1 + ⟪e', n⟫) ≤ 2 * c := by nlinarith
    have : (1 - ⟪e', n⟫) / c ≤ h := by
      rw [div_le_iff₀ hc]; nlinarith
    have : c ≤ ℓ + h := max_le (by linarith) (by linarith)
    linarith
  have hsq : sK e' c n ^ 2 ≤ 4 * ℓ ^ 2 * (1 + h / ℓ) ^ 2 := by
    have := pow_le_pow_left₀ hsK0.le hb 2
    have heq : (2 * (ℓ + h)) ^ 2 = 4 * ℓ ^ 2 * (1 + h / ℓ) ^ 2 := by field_simp; ring
    linarith
  have hK := Kbar_g0_nonneg n t1 t2
  have hpos : 0 ≤ ((min 1 σ2 * ℓ ^ 2 / (6 * π)) ^ 2)⁻¹ * Kbar g0 n t1 t2 κ0 := by positivity
  have := mul_le_mul_of_nonneg_right hsq hpos
  have heq : 4 * ℓ ^ 2 * (1 + h / ℓ) ^ 2 *
      (((min 1 σ2 * ℓ ^ 2 / (6 * π)) ^ 2)⁻¹ * Kbar g0 n t1 t2 κ0)
      = 4 * (6 * π) ^ 2 * Kbar g0 n t1 t2 κ0 * (1 + h / ℓ) ^ 2 / (min 1 σ2 ^ 2 * ℓ ^ 2) := by
    field_simp
  linarith

end Rates

end FNE.Gauss
