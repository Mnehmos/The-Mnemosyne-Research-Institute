/-
# Paper II (draft 2.5), Theorem 2 rates: timelike plane, tangent direction, lower rate ℓ⁻²

F₀ is any probability measure carried by the timelike plane ⟪ν, x⟫ = c (ν a unit spatial normal) and
k = (1, n) is tangent to it, ⟪n, ν⟫ = 0. Widen F₀ by an independent centred Gaussian of standard
deviation ℓ along N = (0, ν). Then the deficit grows at least like ℓ⁻² (`thm2_rate_timelike_tangent`).

Construction. The timelike-tangent pair of S023 (centres of equal energy E with λ = a₀ and 2a₀) gets a
transverse momentum x along w ⟂ n, ν: c = (E - t) n + √(2tE - t² - m² - x²) ν + x w. The pair's
momentum difference is a₀ n (seen by F̂₀) plus a ν part of size at most √(4a₀E), which F̂₀ does not
see but the Gaussian damps; so E ≲ ℓ⁻². The deficit per pair is of order a₀²/E. Energies
E = R T² + 2i (i < T²), transverse points x = j (j < T) and T stacked values of a₀ (separated along ν,
since the ν coordinate √(2tE - …) is steep in t when E ≥ 32 T²/α₀) give T⁴ pairs, each with deficit
≈ 1/T², with T ≈ ℓ⁻¹: total ≈ ℓ⁻².
-/
import FNE.PaperIIRatesNullTan

open MeasureTheory Filter Topology Real ComplexConjugate ProbabilityTheory
open scoped InnerProductSpace RealInnerProductSpace NNReal

noncomputable section

set_option linter.unusedSectionVars false

namespace FNE.PaperIIKernel

section TLGeoW

variable (m : ℝ)

/-- Timelike-tangent centre at energy E with λ = t and transverse momentum x along w. -/
def cX (n ν w : V3) (E t x : ℝ) : V3 :=
  (E - t) • n + √(2 * t * E - t ^ 2 - m ^ 2 - x ^ 2) • ν + x • w

lemma cX_props {n ν w : V3} (hn : ‖n‖ = 1) (hν : ‖ν‖ = 1) (hw : ‖w‖ = 1) (hnν : ⟪n, ν⟫ = 0)
    (hnw : ⟪n, w⟫ = 0) (hνw : ⟪ν, w⟫ = 0) {E t x : ℝ} (hE : 0 < E)
    (hs : 0 ≤ 2 * t * E - t ^ 2 - m ^ 2 - x ^ 2) :
    En m (cX m n ν w E t x) = E ∧ lam m n (cX m n ν w E t x) = t := by
  obtain ⟨s, hsd⟩ : ∃ s, s = √(2 * t * E - t ^ 2 - m ^ 2 - x ^ 2) := ⟨_, rfl⟩
  have hs2 : s ^ 2 = 2 * t * E - t ^ 2 - m ^ 2 - x ^ 2 := by rw [hsd, Real.sq_sqrt hs]
  have hEn : En m (cX m n ν w E t x) = E := by
    unfold En cX
    rw [← hsd, norm_sq_frame hn hν hw hnν hnw hνw]
    rw [show m ^ 2 + ((E - t) ^ 2 + s ^ 2 + x ^ 2) = E ^ 2 by nlinarith [hs2]]
    exact Real.sqrt_sq hE.le
  refine ⟨hEn, ?_⟩
  unfold lam
  rw [hEn]
  unfold cX
  rw [inner_frame_w hn hν hw hnν hnw hνw]
  ring

/-- Lattice separation for timelike-tangent centres: different labels give centres at least 1 apart
along one of the unit directions w, n, ν. -/
lemma sep_cX {n ν w : V3} (hn : ‖n‖ = 1) (hν : ‖ν‖ = 1) (hw : ‖w‖ = 1) (hnν : ⟪n, ν⟫ = 0)
    (hnw : ⟪n, w⟫ = 0) (hνw : ⟪ν, w⟫ = 0) {α0 T E E' t t' x x' : ℝ} (hα0 : 0 < α0)
    (hα64 : α0 ≤ 1 / 64) (hT1 : 1 ≤ T) (ht1 : α0 ≤ t) (ht2 : t ≤ 4 * α0) (ht1' : α0 ≤ t')
    (ht2' : t' ≤ 4 * α0) (hEα : 64 * T ^ 2 ≤ α0 * E)
    (hs : 0 ≤ 2 * t * E - t ^ 2 - m ^ 2 - x ^ 2) (hs' : 0 ≤ 2 * t' * E' - t' ^ 2 - m ^ 2 - x' ^ 2)
    (hEg : E ≠ E' → 2 ≤ |E - E'|) (hxg : x ≠ x' → 1 ≤ |x - x'|)
    (htg : t ≠ t' → α0 / T ≤ |t - t'|) (hne : (E, x, t) ≠ (E', x', t')) :
    ∃ u : V3, ‖u‖ = 1 ∧ 1 ≤ |⟪u, cX m n ν w E t x - cX m n ν w E' t' x'⟫| := by
  obtain ⟨s, hsd⟩ : ∃ s, s = √(2 * t * E - t ^ 2 - m ^ 2 - x ^ 2) := ⟨_, rfl⟩
  obtain ⟨s', hsd'⟩ : ∃ s, s = √(2 * t' * E' - t' ^ 2 - m ^ 2 - x' ^ 2) := ⟨_, rfl⟩
  have hc : cX m n ν w E t x = (E - t) • n + s • ν + x • w := by unfold cX; rw [hsd]
  have hc' : cX m n ν w E' t' x' = (E' - t') • n + s' • ν + x' • w := by unfold cX; rw [hsd']
  have hs2 : s ^ 2 = 2 * t * E - t ^ 2 - m ^ 2 - x ^ 2 := by rw [hsd, Real.sq_sqrt hs]
  have hs2' : s' ^ 2 = 2 * t' * E' - t' ^ 2 - m ^ 2 - x' ^ 2 := by rw [hsd', Real.sq_sqrt hs']
  have hs0 : 0 ≤ s := by rw [hsd]; exact Real.sqrt_nonneg _
  have hs0' : 0 ≤ s' := by rw [hsd']; exact Real.sqrt_nonneg _
  rw [hc, hc']
  by_cases hx : x = x'
  · by_cases hE : E = E'
    · have ht : t ≠ t' := by
        intro h; exact hne (by rw [hE, hx, h])
      refine ⟨ν, hν, ?_⟩
      rw [inner_sub_right, inner_frame_w2 hn hν hw hnν hnw hνw,
        inner_frame_w2 hn hν hw hnν hnw hνw]
      subst hx hE
      by_contra hlt
      push_neg at hlt
      have hTp : 0 < T := by linarith
      have hE0 : 0 < E := by
        have : 0 < α0 * E := by nlinarith only [hEα, hTp]
        exact pos_of_mul_pos_right this hα0.le
      have hE8 : 8 * α0 ≤ E := by
        have h1 : α0 * E ≤ 1 / 64 * E := mul_le_mul_of_nonneg_right hα64 hE0.le
        have h2 : (64 : ℝ) ≤ 64 * T ^ 2 := by nlinarith only [hT1]
        linarith only [h1, h2, hEα, hα64]
      have h1 : (s - s') * (s + s') = (t - t') * (2 * E - t - t') := by
        nlinarith only [hs2, hs2']
      have h2 : |t - t'| * E ≤ |s - s'| * (s + s') := by
        have h3 : |(s - s') * (s + s')| = |s - s'| * (s + s') := by
          rw [abs_mul, abs_of_nonneg (by linarith : 0 ≤ s + s')]
        have h4 : |(t - t') * (2 * E - t - t')| = |t - t'| * (2 * E - t - t') := by
          rw [abs_mul, abs_of_nonneg (by linarith : 0 ≤ 2 * E - t - t')]
        rw [← h3, h1, h4]
        exact mul_le_mul_of_nonneg_left (by linarith) (abs_nonneg _)
      have h3 : |s - s'| * (s + s') ≤ s + s' :=
        mul_le_of_le_one_left (by linarith) hlt.le
      have h4 : α0 * E ≤ T * (s + s') := by
        have h5 := htg ht
        rw [div_le_iff₀ hTp] at h5
        have h6 := mul_le_mul_of_nonneg_right h5 hE0.le
        nlinarith only [h6, h2, h3, hTp]
      have hss : (s + s') ^ 2 ≤ 32 * α0 * E := by
        have ha : s ^ 2 ≤ 8 * α0 * E := by
          rw [hs2]; nlinarith only [ht2, hE0, sq_nonneg t, sq_nonneg m, sq_nonneg x]
        have hb : s' ^ 2 ≤ 8 * α0 * E := by
          rw [hs2']; nlinarith only [ht2', hE0, sq_nonneg t', sq_nonneg m, sq_nonneg x]
        nlinarith only [ha, hb, sq_nonneg (s - s')]
      have h7 : (α0 * E) ^ 2 ≤ T ^ 2 * (32 * α0 * E) := by
        have h8 := pow_le_pow_left₀ (by positivity) h4 2
        rw [mul_pow] at h8
        nlinarith only [h8, mul_le_mul_of_nonneg_left hss (sq_nonneg T)]
      have h9 : α0 * E ≤ 32 * T ^ 2 := by
        have h10 : 0 < α0 * E := by positivity
        nlinarith only [h7, h10]
      nlinarith only [h9, hEα, hTp]
    · refine ⟨n, hn, ?_⟩
      rw [inner_sub_right, inner_frame_w hn hν hw hnν hnw hνw,
        inner_frame_w hn hν hw hnν hnw hνw]
      have h1 := hEg hE
      have h2 : |t - t'| ≤ 3 * α0 := by rw [abs_le]; constructor <;> linarith
      have h3 := abs_sub_abs_le_abs_sub (E - E') (t - t')
      rw [show E - t - (E' - t') = (E - E') - (t - t') by ring]
      linarith
  · refine ⟨w, hw, ?_⟩
    rw [inner_sub_right, inner_frame_e hn hν hw hnν hnw hνw, inner_frame_e hn hν hw hnν hnw hνw]
    exact hxg hx

end TLGeoW

section TLPairW

variable (F0 : Measure (ℝ × V3)) [IsProbabilityMeasure F0] (m : ℝ)

set_option maxHeartbeats 800000 in
/-- One timelike-tangent box pair at energy E, transverse momentum x, positive width ℓ. -/
lemma pair_tl_w (hm : 0 < m) {n ν w : V3} (hn : ‖n‖ = 1) (hν : ‖ν‖ = 1) (hw : ‖w‖ = 1)
    (hnν : ⟪n, ν⟫ = 0) (hnw : ⟪n, w⟫ = 0) (hνw : ⟪ν, w⟫ = 0) (c : ℝ)
    (hF0 : ∀ᵐ x ∂F0, ⟪ν, x.2⟫ = c) {ℓ r a0 δ E x : ℝ} (ha0 : 0 < a0) (hδ : 0 < δ)
    (hrH : ∀ D : ℝ × V3, ‖D‖ < r → Hmod (widen F0 (0, ν) ℓ) D < 1 / 10000)
    (hH0 : Hmod F0 ((0 : ℝ), a0 • n) < 1 / 20000) (hℓE : ℓ ^ 2 * (4 * a0 * E) ≤ 1 / 10000)
    (hδr : 2 * δ < r) (hδa : δ ≤ a0 / 20000) (hEa : m ^ 2 + x ^ 2 + 4 * a0 ^ 2 ≤ 2 * a0 * E) :
    ∃ v : Fin 2 → ℂ, 0 < ∫ p, ‖orb δ ![cX m n ν w E a0 x, cX m n ν w E (2 * a0) x] v p‖ ^ 2 ∧
      (omean (widen F0 (0, ν) ℓ) m n (orb δ ![cX m n ν w E a0 x, cX m n ν w E (2 * a0) x] v)).re
        ≤ -((∫ p, tent δ p) * (∫ p, tent δ p) / (∫ p, tent δ p ^ 2)
            * (a0 ^ 2 / (2 * (2 * π) ^ 3) / E / 12))
          * ∫ p, ‖orb δ ![cX m n ν w E a0 x, cX m n ν w E (2 * a0) x] v p‖ ^ 2 := by
  obtain ⟨F, hFd⟩ : ∃ F, F = widen F0 (0, ν) ℓ := ⟨_, rfl⟩
  haveI : IsProbabilityMeasure F := hFd ▸ inferInstance
  rw [← hFd] at hrH ⊢
  have hn1 : ‖n‖ ≤ 1 := hn.le
  have hE2a : 2 * a0 ≤ E := by nlinarith [sq_nonneg m, sq_nonneg x]
  have hE : 0 < E := by linarith
  have hs1 : 0 ≤ 2 * a0 * E - a0 ^ 2 - m ^ 2 - x ^ 2 := by nlinarith
  have hs2 : 0 ≤ 2 * (2 * a0) * E - (2 * a0) ^ 2 - m ^ 2 - x ^ 2 := by nlinarith
  obtain ⟨hE1, hL1⟩ := cX_props m hn hν hw hnν hnw hνw hE hs1
  obtain ⟨hE2, hL2⟩ := cX_props m hn hν hw hnν hnw hνw hE hs2
  obtain ⟨c1, hc1⟩ : ∃ c, c = cX m n ν w E a0 x := ⟨_, rfl⟩
  obtain ⟨c2, hc2⟩ : ∃ c, c = cX m n ν w E (2 * a0) x := ⟨_, rfl⟩
  rw [← hc1] at hE1 hL1 ⊢
  rw [← hc2] at hE2 hL2 ⊢
  obtain ⟨s1, hs1d⟩ : ∃ s : ℝ, s = √(2 * a0 * E - a0 ^ 2 - m ^ 2 - x ^ 2) := ⟨_, rfl⟩
  obtain ⟨s2, hs2d⟩ : ∃ s : ℝ, s = √(2 * (2 * a0) * E - (2 * a0) ^ 2 - m ^ 2 - x ^ 2) := ⟨_, rfl⟩
  obtain ⟨t, ht⟩ : ∃ t : ℝ, t = s1 - s2 := ⟨_, rfl⟩
  have hdiff : c1 - c2 = a0 • n + t • ν := by
    rw [hc1, hc2, ht, hs1d, hs2d]; unfold cX; rw [sub_smul, sub_smul, sub_smul]; module
  have hsep : 2 * δ ≤ ‖c1 - c2‖ := by
    have h1 : ⟪n, c1 - c2⟫ = a0 := by
      rw [hdiff, inner_add_right, real_inner_smul_right, real_inner_smul_right, hnν,
        real_inner_self_eq_norm_sq, hn]; ring
    have h2 : |⟪n, c1 - c2⟫| ≤ ‖c1 - c2‖ := by
      have := abs_real_inner_le_norm n (c1 - c2); rwa [hn, one_mul] at this
    rw [h1, abs_of_pos ha0] at h2
    linarith
  have hG : 1 - 1 / 10000 ≤ ‖Fhat F (P4 m c1 - P4 m c2)‖ := by
    have hP : P4 m c1 - P4 m c2 = ((0 : ℝ), a0 • n + t • ν) := by
      simp only [P4, Prod.mk_sub_mk, hE1, hE2, sub_self, hdiff]
    rw [hFd, hP, norm_Fhat_widen]
    have hmk : mink ((0 : ℝ), a0 • n + t • ν) (0, ν) = -t := by
      unfold mink
      simp only [mul_zero, zero_sub, inner_add_left, real_inner_smul_left]
      rw [hnν, real_inner_self_eq_norm_sq, hν]; ring
    rw [hmk]
    have hsh := norm_Fhat_plane_shift F0 ν c hF0 ((0 : ℝ), a0 • n) t
    simp only at hsh
    rw [hsh]
    have h := norm_Fhat_sub_le F0 ((0 : ℝ), a0 • n) 0
    rw [sub_zero, Fhat_zero] at h
    have h3 := norm_sub_norm_le (1 : ℂ) (Fhat F0 ((0 : ℝ), a0 • n))
    rw [norm_one, norm_sub_rev] at h3
    have hX : 1 - 1 / 20000 ≤ ‖Fhat F0 ((0 : ℝ), a0 • n)‖ := by linarith
    -- the ν gap is at most √(4 a0 E)
    have hs10 : 0 ≤ s1 := by rw [hs1d]; exact Real.sqrt_nonneg _
    have hs12 : s1 ≤ s2 := by
      rw [hs1d, hs2d]; apply Real.sqrt_le_sqrt; nlinarith
    have hs2sq : s2 ^ 2 ≤ 4 * a0 * E := by
      rw [hs2d, Real.sq_sqrt hs2]; nlinarith [sq_nonneg m, sq_nonneg x]
    have ht2 : t ^ 2 ≤ 4 * a0 * E := by
      rw [ht]; nlinarith
    have hℓt : ℓ ^ 2 * (-t) ^ 2 ≤ 1 / 10000 := by
      rw [neg_sq]; have := mul_le_mul_of_nonneg_left ht2 (sq_nonneg ℓ); linarith
    have hY : 1 - 1 / 20000 ≤ Real.exp (-(ℓ ^ 2 * (-t) ^ 2 / 2)) := by
      have := Real.add_one_le_exp (-(ℓ ^ 2 * (-t) ^ 2 / 2)); linarith
    have := mul_le_mul hX hY (by norm_num) (norm_nonneg _)
    linarith
  -- ratio bounds on both boxes
  have hrat : ∀ i p, ‖p - ![c1, c2] i‖ < δ →
      |lam m n p - lam m n (![c1, c2] i)| ≤ 1 / 10000 * lam m n (![c1, c2] i) ∧
        |En m p - En m (![c1, c2] i)| ≤ 1 / 10000 * En m (![c1, c2] i) := by
    intro i p hp
    obtain ⟨h1, h2⟩ := box_simple m hn1 hp
    have hLi : a0 ≤ lam m n (![c1, c2] i) := by
      fin_cases i
      · simp [hL1]
      · simp [hL2]; linarith
    have hEi : En m (![c1, c2] i) = E := by
      fin_cases i
      · simp [hE1]
      · simp [hE2]
    rw [hEi] at h2 ⊢
    constructor <;> nlinarith
  -- centre size
  have hsz : ∀ i, lam m n (![c1, c2] i) ≤ 2 * a0 ∧ xr m n (![c1, c2] i) ≤ 2 * a0 / E := by
    intro i
    fin_cases i
    · simp only [Fin.zero_eta, Fin.isValue, Matrix.cons_val_zero]
      refine ⟨by rw [hL1]; linarith, ?_⟩
      unfold xr; rw [hL1, hE1]; exact div_le_div_of_nonneg_right (by linarith) hE.le
    · simp only [Fin.mk_one, Fin.isValue, Matrix.cons_val_one, Matrix.cons_val_fin_one]
      refine ⟨by rw [hL2], ?_⟩
      unfold xr; rw [hL2, hE2]
  have hb : ∀ i j p q', ‖p - ![c1, c2] i‖ < δ → ‖q' - ![c1, c2] j‖ < δ →
      ‖Aker F m n p q' - Aker F m n (![c1, c2] i) (![c1, c2] j)‖
        ≤ a0 ^ 2 / (2 * (2 * π) ^ 3) / E / 25 := by
    intro i j p q' hp hq'
    obtain ⟨h1, h3⟩ := hrat i p hp
    obtain ⟨h2, h4⟩ := hrat j q' hq'
    have h := Aker_rel F m n hm hn1 (by norm_num) (by norm_num) p q' _ _ h1 h2 h3 h4
    have hD := norm_P4_diff_le (m := m) p q' (![c1, c2] i) (![c1, c2] j) hp.le hq'.le
    have hH := hrH _ (lt_of_le_of_lt hD hδr)
    have hH0 : 0 ≤ Hmod F ((P4 m p - P4 m q') - (P4 m (![c1, c2] i) - P4 m (![c1, c2] j))) :=
      integral_nonneg fun _ => norm_nonneg _
    obtain ⟨hli, hxi⟩ := hsz i
    obtain ⟨hlj, hxj⟩ := hsz j
    have hx0j := xr_pos hm hn1 (![c1, c2] j)
    have hC : 0 < 2 * (2 * π) ^ 3 := by positivity
    have hpref : pref m n (![c1, c2] i) (![c1, c2] j) ≤ 2 * a0 / E / (2 * (2 * π) ^ 3) := by
      rw [pref_eq]
      apply div_le_div_of_nonneg_right _ hC.le
      have : xr m n (![c1, c2] i) * xr m n (![c1, c2] j) ≤ (2 * a0 / E) ^ 2 := by
        rw [sq]; exact mul_le_mul hxi hxj hx0j.le (by positivity)
      calc √(xr m n (![c1, c2] i) * xr m n (![c1, c2] j)) ≤ √((2 * a0 / E) ^ 2) :=
            Real.sqrt_le_sqrt this
        _ = 2 * a0 / E := Real.sqrt_sq (by positivity)
    have hpref0 : 0 ≤ pref m n (![c1, c2] i) (![c1, c2] j) := by
      rw [pref_eq]; positivity
    have hR : (lam m n (![c1, c2] i) + lam m n (![c1, c2] j)) * pref m n (![c1, c2] i) (![c1, c2] j)
        ≤ 8 * (a0 ^ 2 / (2 * (2 * π) ^ 3) / E) := by
      calc _ ≤ (4 * a0) * (2 * a0 / E / (2 * (2 * π) ^ 3)) :=
            mul_le_mul (by linarith) hpref hpref0 (by positivity)
        _ = _ := by field_simp; ring
    refine h.trans ?_
    calc _ ≤ 8 * (a0 ^ 2 / (2 * (2 * π) ^ 3) / E) * (5 * (1 / 10000) + 1 / 10000) :=
          mul_le_mul hR (by linarith) (by linarith) (by positivity)
      _ ≤ _ := by
          have : 0 < a0 ^ 2 / (2 * (2 * π) ^ 3) / E := by positivity
          nlinarith
  exact final_tl F m hm hn c1 c2 ha0 hE hδ hE1 hE2 hL1 hL2 hG hb hsep

end TLPairW

end FNE.PaperIIKernel

namespace FNE.PaperIIKernel

section TLTanMain

variable (F0 : Measure (ℝ × V3)) [IsProbabilityMeasure F0] (m : ℝ)

set_option maxHeartbeats 1000000 in
/-- **Paper II Theorem 2, rates table, timelike plane, tangent direction (lower rate ℓ⁻²).**
F₀ is carried by the timelike plane ⟪ν, x⟫ = c and k = (1, n) is tangent to it (⟪n, ν⟫ = 0). After
widening by a centred Gaussian of standard deviation ℓ along N = (0, ν), there are filled states
whose deficit is at least K/ℓ² for every small ℓ. -/
theorem thm2_rate_timelike_tangent (hm : 0 < m) (n : V3) (hn : ‖n‖ = 1) (ν : V3) (hν : ‖ν‖ = 1)
    (hnν : ⟪n, ν⟫ = 0) (c : ℝ) (hF0 : ∀ᵐ x ∂F0, ⟪ν, x.2⟫ = c) :
    ∃ K > 0, ∃ ℓ0 > 0, ∀ ℓ : ℝ, 0 < ℓ → ℓ ≤ ℓ0 →
      ∃ (σ : Type) (_ : Fintype σ) (_ : DecidableEq σ) (ψ : σ → V3 → ℂ),
        (∀ s, Continuous (ψ s) ∧ HasCompactSupport (ψ s)) ∧
        (∀ s t, ∫ p, conj (ψ s p) * ψ t p = if s = t then 1 else 0) ∧
        ∃ (X : Type) (_ : Fintype X) (_ : DecidableEq X)
          (S : FNE.CAR.CARSystem ((Empty ⊕ σ) ⊕ (Empty ⊕ Empty)) (Matrix X X ℂ))
          (ρ : FNE.CAR.State (Matrix X X ℂ)),
          S.HasCharge ρ (Fintype.card σ) ∧
          (ρ.ω (S.stress (Amat (widen F0 (0, ν) ℓ) m n (Sum.elim Empty.elim ψ))
              (Amat (widen F0 (0, ν) ℓ) m n
                (Sum.elim Empty.elim Empty.elim : Empty ⊕ Empty → V3 → ℂ))
              (Bmat (widen F0 (0, ν) ℓ) m n (Sum.elim Empty.elim ψ)
                (Sum.elim Empty.elim Empty.elim : Empty ⊕ Empty → V3 → ℂ)))).re
            ≤ -(K / ℓ ^ 2) := by
  -- uniform modulus for all widths ℓ ≤ 1
  obtain ⟨r0, hr0, hr0H⟩ : ∃ r > 0, ∀ D : ℝ × V3, ‖D‖ < r → Hmod F0 D < 1 / 20000 := by
    obtain ⟨r, hr, h⟩ := Metric.continuous_iff.1 (continuous_Hmod F0) 0 (1 / 20000) (by norm_num)
    refine ⟨r, hr, fun D hD => ?_⟩
    have h' := h D (by rwa [dist_zero_right])
    rw [Real.dist_eq, Hmod_zero, sub_zero] at h'
    exact (le_abs_self _).trans_lt h'
  obtain ⟨r, hrd⟩ : ∃ r : ℝ, r = min r0 (1 / 20000) := ⟨_, rfl⟩
  have hr : 0 < r := by rw [hrd]; exact lt_min hr0 (by norm_num)
  have hrH : ∀ ℓ : ℝ, 0 < ℓ → ℓ ≤ 1 → ∀ D : ℝ × V3, ‖D‖ < r →
      Hmod (widen F0 (0, ν) ℓ) D < 1 / 10000 := by
    intro ℓ hℓ hℓ1 D hD
    have h1 := Hmod_widen_le F0 (0, ν) hℓ D
    have h2 := hr0H D (lt_of_lt_of_le hD (by rw [hrd]; exact min_le_left _ _))
    have h3 : |mink D (0, ν)| ≤ ‖D‖ := by
      unfold mink
      simp only [mul_zero, zero_sub, abs_neg]
      have := abs_real_inner_le_norm D.2 ν
      rw [hν, mul_one] at this
      exact this.trans (norm_snd_le D)
    have h4 : ‖D‖ < 1 / 20000 := lt_of_lt_of_le hD (by rw [hrd]; exact min_le_right _ _)
    have h5 : ℓ * |mink D (0, ν)| ≤ |mink D (0, ν)| := by
      have := abs_nonneg (mink D (0, ν)); nlinarith
    linarith
  -- the λ spacing α0
  obtain ⟨α0, hα0d⟩ : ∃ α0 : ℝ, α0 = min (r0 / 4) (1 / 64) := ⟨_, rfl⟩
  have hα0 : 0 < α0 := by rw [hα0d]; exact lt_min (by positivity) (by norm_num)
  have hα64 : α0 ≤ 1 / 64 := by rw [hα0d]; exact min_le_right _ _
  have hα4 : 4 * α0 ≤ r0 := by
    have : α0 ≤ r0 / 4 := by rw [hα0d]; exact min_le_left _ _
    linarith
  obtain ⟨δ, hδd⟩ : ∃ δ : ℝ, δ = min (r / 4) (min (1 / 4) (α0 / 20000)) := ⟨_, rfl⟩
  have hδ : 0 < δ := by
    rw [hδd]; exact lt_min (by positivity) (lt_min (by norm_num) (by positivity))
  have hδr : 2 * δ < r := by
    have : δ ≤ r / 4 := by rw [hδd]; exact min_le_left _ _
    linarith
  have hδq : δ ≤ 1 / 4 := by rw [hδd]; exact (min_le_right _ _).trans (min_le_left _ _)
  have hδα : δ ≤ α0 / 20000 := by rw [hδd]; exact (min_le_right _ _).trans (min_le_right _ _)
  -- frame
  obtain ⟨w, hw, hwν, hnw⟩ := exists_perp ν n
  have hνw : ⟪ν, w⟫ = 0 := by rw [real_inner_comm]; exact hwν
  -- the energy offset R
  obtain ⟨R, hRd⟩ : ∃ R : ℕ, R = ⌈64 / α0⌉₊ := ⟨_, rfl⟩
  have hR1 : 64 / α0 ≤ (R : ℝ) := by rw [hRd]; exact Nat.le_ceil _
  have hR2 : (R : ℝ) < 64 / α0 + 1 := by rw [hRd]; exact Nat.ceil_lt_add_one (by positivity)
  have hαR1 : 64 ≤ α0 * R := by
    have := mul_le_mul_of_nonneg_left hR1 hα0.le
    rwa [mul_div_cancel₀ _ hα0.ne'] at this
  have hαR2 : α0 * R ≤ 64 + α0 := by
    have := mul_le_mul_of_nonneg_left hR2.le hα0.le
    rwa [mul_add, mul_div_cancel₀ _ hα0.ne', mul_one] at this
  -- thresholds
  obtain ⟨B, hBd⟩ : ∃ B : ℝ, B = max m 1 := ⟨_, rfl⟩
  have hBm : m ≤ B := by rw [hBd]; exact le_max_left _ _
  have hB1 : 1 ≤ B := by rw [hBd]; exact le_max_right _ _
  obtain ⟨A, hAd⟩ : ∃ A : ℝ, A = 1 / 2500 := ⟨_, rfl⟩
  have hA : 0 < A := by rw [hAd]; norm_num
  obtain ⟨κt, hκtd⟩ : ∃ κt : ℝ, κt = (∫ p, tent δ p) * (∫ p, tent δ p) / (∫ p, tent δ p ^ 2)
      * (α0 ^ 3 / (2 * (2 * π) ^ 3)) / (12 * 65) := ⟨_, rfl⟩
  have hIJ : 0 < (∫ p, tent δ p) * (∫ p, tent δ p) / (∫ p, tent δ p ^ 2) := by
    have := integral_tent_pos hδ; have := integral_tent_sq_pos hδ; positivity
  have hκt : 0 < κt := by rw [hκtd]; positivity
  refine ⟨κt * A ^ 2 / 4, by positivity, min 1 (A / (2 * (B + 1))),
    lt_min one_pos (by positivity), ?_⟩
  intro ℓ hℓ hℓ0
  have hℓ1 : ℓ ≤ 1 := hℓ0.trans (min_le_left _ _)
  have hℓB : ℓ ≤ A / (2 * (B + 1)) := hℓ0.trans (min_le_right _ _)
  -- the lattice size T = ⌊A/ℓ⌋
  obtain ⟨q, hqd⟩ : ∃ q : ℝ, q = A / ℓ := ⟨_, rfl⟩
  have hq0 : 0 ≤ q := by rw [hqd]; positivity
  have hqB : 2 * (B + 1) ≤ q := by
    rw [hqd, le_div_iff₀ hℓ]
    have := (le_div_iff₀ (by positivity : (0 : ℝ) < 2 * (B + 1))).1 hℓB
    linarith
  obtain ⟨T, hTd⟩ : ∃ T : ℕ, T = ⌊q⌋₊ := ⟨_, rfl⟩
  have hTle : (T : ℝ) ≤ q := by rw [hTd]; exact Nat.floor_le hq0
  have hTge : q - 1 < T := by rw [hTd]; have := Nat.lt_floor_add_one q; linarith
  have hTB : B ≤ T := by linarith
  have hT1 : (1 : ℝ) ≤ T := hB1.trans hTB
  have hTpos : (0 : ℝ) < T := by linarith
  have hmT : m ≤ T := hBm.trans hTB
  have hTq : q / 2 ≤ T := by linarith
  have hTℓ : (T : ℝ) * ℓ ≤ A := by
    have := hTle; rw [hqd, le_div_iff₀ hℓ] at this; exact this
  have hT2ℓ : ℓ ^ 2 * (T : ℝ) ^ 2 ≤ A ^ 2 := by
    have h := pow_le_pow_left₀ (by positivity) hTℓ 2
    rw [mul_pow] at h; linarith only [h]
  have hT2q : A ^ 2 / (4 * ℓ ^ 2) ≤ (T : ℝ) ^ 2 := by
    have h1 : (q / 2) ^ 2 ≤ (T : ℝ) ^ 2 := pow_le_pow_left₀ (by positivity) hTq 2
    rw [div_pow, hqd, div_pow] at h1
    calc A ^ 2 / (4 * ℓ ^ 2) = A ^ 2 / ℓ ^ 2 / 2 ^ 2 := by field_simp; ring
      _ ≤ _ := h1
  have hrHℓ := hrH ℓ hℓ hℓ1
  have hT2 : (0 : ℝ) < (T : ℝ) ^ 2 := by positivity
  -- λ values and energies
  obtain ⟨Av, hAv⟩ : ∃ Av : ℕ → ℝ, Av = fun N : ℕ => α0 * (N : ℝ) / (T : ℝ) := ⟨_, rfl⟩
  obtain ⟨Ev, hEv⟩ : ∃ Ev : ℕ → ℝ, Ev = fun i : ℕ => (R : ℝ) * (T : ℝ) ^ 2 + 2 * (i : ℝ) :=
    ⟨_, rfl⟩
  have hAvb : ∀ N : ℕ, T ≤ N → N ≤ 4 * T → α0 ≤ Av N ∧ Av N ≤ 4 * α0 := by
    intro N h1 h2
    have h1' : (T : ℝ) ≤ N := by exact_mod_cast h1
    have h2' : (N : ℝ) ≤ 4 * (T : ℝ) := by exact_mod_cast h2
    rw [hAv]; dsimp only
    constructor
    · rw [le_div_iff₀ hTpos]; have := mul_le_mul_of_nonneg_left h1' hα0.le; linarith only [this]
    · rw [div_le_iff₀ hTpos]; have := mul_le_mul_of_nonneg_left h2' hα0.le; linarith only [this]
  have hAv2 : ∀ k : ℕ, k < T → Av (T + k) ≤ 2 * α0 := by
    intro k hk
    have h' : ((T + k : ℕ) : ℝ) ≤ 2 * (T : ℝ) := by
      have : T + k ≤ 2 * T := by omega
      exact_mod_cast this
    rw [hAv]; dsimp only
    rw [div_le_iff₀ hTpos]; have := mul_le_mul_of_nonneg_left h' hα0.le; linarith only [this]
  have hEvb : ∀ i : ℕ, i < T * T → (R : ℝ) * (T : ℝ) ^ 2 ≤ Ev i ∧
      Ev i ≤ ((R : ℝ) + 2) * (T : ℝ) ^ 2 := by
    intro i hi
    have hi' : (i : ℝ) ≤ (T : ℝ) ^ 2 := by
      rw [sq]; exact_mod_cast hi.le
    rw [hEv]; dsimp only
    constructor
    · have : (0 : ℝ) ≤ i := Nat.cast_nonneg _; linarith
    · linarith
  have hαE : ∀ i : ℕ, i < T * T → 64 * (T : ℝ) ^ 2 ≤ α0 * Ev i ∧
      α0 * Ev i ≤ 65 * (T : ℝ) ^ 2 := by
    intro i hi
    obtain ⟨h1, h2⟩ := hEvb i hi
    constructor
    · have h3 := mul_le_mul_of_nonneg_left h1 hα0.le
      have h4 := mul_le_mul_of_nonneg_right hαR1 hT2.le
      nlinarith only [h3, h4]
    · have h3 := mul_le_mul_of_nonneg_left h2 hα0.le
      have h5 : α0 * ((R : ℝ) + 2) ≤ 65 := by nlinarith only [hαR2, hα64]
      have h4 := mul_le_mul_of_nonneg_right h5 hT2.le
      nlinarith only [h3, h4]
  have hrad : ∀ i N j : ℕ, i < T * T → T ≤ N → N ≤ 4 * T → j ≤ T →
      0 ≤ 2 * Av N * Ev i - Av N ^ 2 - m ^ 2 - (j : ℝ) ^ 2 := by
    intro i N j hi h1 h2 hj
    obtain ⟨ha1, ha2⟩ := hAvb N h1 h2
    obtain ⟨hE1, -⟩ := hαE i hi
    have hj' : (j : ℝ) ≤ T := by exact_mod_cast hj
    have hj0 : (0 : ℝ) ≤ j := Nat.cast_nonneg _
    have hE0 : 0 ≤ Ev i := by
      rw [hEv]; dsimp only; positivity
    have h3 := mul_le_mul_of_nonneg_right ha1 hE0
    have hm2 := mul_le_mul hmT hmT hm.le hTpos.le
    have hj2 := mul_le_mul hj' hj' hj0 hTpos.le
    have ha3 : Av N ^ 2 ≤ 1 := by
      have : 0 ≤ Av N := by linarith
      nlinarith only [this, ha2, hα64]
    nlinarith only [h3, hE1, hm2, hj2, ha3, hT1]
  -- the pairs
  have hpair : ∀ t : Fin (T * T) × Fin T × Fin T, ∃ v : Fin 2 → ℂ,
      0 < ∫ p, ‖orb δ ![cX m n ν w (Ev t.1) (Av (T + (t.2.2 : ℕ))) ((t.2.1 : ℕ) : ℝ),
          cX m n ν w (Ev t.1) (Av (2 * (T + (t.2.2 : ℕ)))) ((t.2.1 : ℕ) : ℝ)] v p‖ ^ 2 ∧
      (omean (widen F0 (0, ν) ℓ) m n (orb δ ![cX m n ν w (Ev t.1) (Av (T + (t.2.2 : ℕ)))
          ((t.2.1 : ℕ) : ℝ), cX m n ν w (Ev t.1) (Av (2 * (T + (t.2.2 : ℕ))))
          ((t.2.1 : ℕ) : ℝ)] v)).re
        ≤ -(κt / (T : ℝ) ^ 2) * ∫ p, ‖orb δ ![cX m n ν w (Ev t.1) (Av (T + (t.2.2 : ℕ)))
          ((t.2.1 : ℕ) : ℝ), cX m n ν w (Ev t.1) (Av (2 * (T + (t.2.2 : ℕ))))
          ((t.2.1 : ℕ) : ℝ)] v p‖ ^ 2 := by
    intro t
    have hi : (t.1 : ℕ) < T * T := t.1.isLt
    have hj : (t.2.1 : ℕ) ≤ T := t.2.1.isLt.le
    have hk : (t.2.2 : ℕ) < T := t.2.2.isLt
    have h2a : Av (2 * (T + (t.2.2 : ℕ))) = 2 * Av (T + (t.2.2 : ℕ)) := by
      rw [hAv]; dsimp only; push_cast; ring
    rw [h2a]
    have hrad1 := hrad t.1 (T + (t.2.2 : ℕ)) t.2.1 hi (by omega) (by omega) hj
    obtain ⟨hE1, hE2⟩ := hαE t.1 hi
    obtain ⟨E, hEd⟩ : ∃ E : ℝ, E = Ev t.1 := ⟨_, rfl⟩
    obtain ⟨x, hxd⟩ : ∃ x : ℝ, x = ((t.2.1 : ℕ) : ℝ) := ⟨_, rfl⟩
    obtain ⟨a, had⟩ : ∃ a : ℝ, a = Av (T + (t.2.2 : ℕ)) := ⟨_, rfl⟩
    rw [← hEd, ← hxd, ← had]
    rw [← hEd] at hE1 hE2
    rw [← hEd, ← had, ← hxd] at hrad1
    obtain ⟨ha1, -⟩ := hAvb (T + (t.2.2 : ℕ)) (by omega) (by omega)
    have ha2 := hAv2 _ hk
    rw [← had] at ha1 ha2
    have ha : 0 < a := by linarith
    have hx0 : 0 ≤ x := by rw [hxd]; exact Nat.cast_nonneg _
    have hx1 : x ≤ T := by rw [hxd]; exact_mod_cast hj
    have hE0 : 0 < E := by
      have : 0 < α0 * E := by nlinarith only [hE1, hT2]
      exact pos_of_mul_pos_right this hα0.le
    have hH0 : Hmod F0 ((0 : ℝ), a • n) < 1 / 20000 := by
      apply hr0H
      have : ‖((0 : ℝ), a • n)‖ = a := by
        rw [Prod.norm_def]
        simp [norm_smul, hn, abs_of_pos ha]
        exact ha.le
      rw [this]; linarith only [ha2, hα4, hα0]
    have hℓE : ℓ ^ 2 * (4 * a * E) ≤ 1 / 10000 := by
      have h1 : 4 * a * E ≤ 520 * (T : ℝ) ^ 2 := by
        have := mul_le_mul_of_nonneg_right ha2 hE0.le
        nlinarith only [this, hE2]
      have h2 := mul_le_mul_of_nonneg_left h1 (sq_nonneg ℓ)
      rw [hAd] at hT2ℓ
      nlinarith only [h2, hT2ℓ]
    have hδa : δ ≤ a / 20000 := by linarith only [hδα, ha1]
    have hEa : m ^ 2 + x ^ 2 + 4 * a ^ 2 ≤ 2 * a * E := by
      have h3 := mul_le_mul_of_nonneg_right ha1 hE0.le
      have hm2 := mul_le_mul hmT hmT hm.le hTpos.le
      have hx2 := mul_le_mul hx1 hx1 hx0 hTpos.le
      have ha3 : a ^ 2 ≤ 1 := by nlinarith only [ha, ha2, hα64]
      nlinarith only [h3, hE1, hm2, hx2, ha3, hT1]
    obtain ⟨v, hv1, hv2⟩ := pair_tl_w F0 m hm hn hν hw hnν hnw hνw c hF0 ha hδ hrHℓ hH0 hℓE hδr
      hδa hEa
    refine ⟨v, hv1, hv2.trans ?_⟩
    have hb : κt / (T : ℝ) ^ 2 ≤ (∫ p, tent δ p) * (∫ p, tent δ p) / (∫ p, tent δ p ^ 2)
        * (a ^ 2 / (2 * (2 * π) ^ 3) / E / 12) := by
      rw [hκtd, show (∫ p, tent δ p) * (∫ p, tent δ p) / (∫ p, tent δ p ^ 2)
          * (α0 ^ 3 / (2 * (2 * π) ^ 3)) / (12 * 65) / (T : ℝ) ^ 2
          = (∫ p, tent δ p) * (∫ p, tent δ p) / (∫ p, tent δ p ^ 2)
            * (α0 ^ 3 / (2 * (2 * π) ^ 3) / (12 * 65 * (T : ℝ) ^ 2)) by ring]
      apply mul_le_mul_of_nonneg_left _ hIJ.le
      obtain ⟨P, hPd⟩ : ∃ P : ℝ, P = 2 * (2 * π) ^ 3 := ⟨_, rfl⟩
      rw [← hPd]
      have hP : 0 < P := by rw [hPd]; positivity
      rw [div_div, div_div, div_div, div_le_div_iff₀ (by positivity) (by positivity)]
      have key : α0 ^ 3 * E ≤ 65 * (T : ℝ) ^ 2 * a ^ 2 := by
        have h1 : α0 ^ 2 ≤ a ^ 2 := pow_le_pow_left₀ hα0.le ha1 2
        have h2 := mul_le_mul_of_nonneg_right h1 (by positivity : 0 ≤ α0 * E)
        have h3 := mul_le_mul_of_nonneg_left hE2 (sq_nonneg a)
        nlinarith only [h2, h3]
      have := mul_le_mul_of_nonneg_left key (by positivity : 0 ≤ P * 12)
      nlinarith only [this]
    have := mul_le_mul_of_nonneg_right hb hv1.le
    linarith only [this]
  choose v hv using hpair
  obtain ⟨φ, hφ⟩ : ∃ φ : Fin (T * T) × Fin T × Fin T → V3 → ℂ,
      φ = fun t => orb δ ![cX m n ν w (Ev t.1) (Av (T + (t.2.2 : ℕ))) ((t.2.1 : ℕ) : ℝ),
          cX m n ν w (Ev t.1) (Av (2 * (T + (t.2.2 : ℕ)))) ((t.2.1 : ℕ) : ℝ)] (v t) :=
    ⟨_, rfl⟩
  have hnear : ∀ t p, φ t p ≠ 0 → ∃ N : ℕ, (N = T + (t.2.2 : ℕ) ∨
      N = 2 * (T + (t.2.2 : ℕ))) ∧
      ‖p - cX m n ν w (Ev t.1) (Av N) ((t.2.1 : ℕ) : ℝ)‖ < δ := by
    intro t p h
    rw [hφ] at h
    rcases orb_ne_zero h with h | h
    · exact ⟨_, Or.inl rfl, by simpa using h⟩
    · exact ⟨_, Or.inr rfl, by simpa using h⟩
  have hdisj : ∀ t t' p, t ≠ t' → φ t p = 0 ∨ φ t' p = 0 := by
    intro t t' p htt
    by_contra hcon
    rw [not_or] at hcon
    obtain ⟨N, hN, hp⟩ := hnear t p hcon.1
    obtain ⟨N', hN', hp'⟩ := hnear t' p hcon.2
    have hk := t.2.2.isLt
    have hk' := t'.2.2.isLt
    have hi := t.1.isLt
    have hi' := t'.1.isLt
    have hNb : T ≤ N ∧ N ≤ 4 * T := by omega
    have hNb' : T ≤ N' ∧ N' ≤ 4 * T := by omega
    obtain ⟨ha1, ha2⟩ := hAvb N hNb.1 hNb.2
    obtain ⟨ha1', ha2'⟩ := hAvb N' hNb'.1 hNb'.2
    have hs := hrad t.1 N t.2.1 hi hNb.1 hNb.2 t.2.1.isLt.le
    have hs' := hrad t'.1 N' t'.2.1 hi' hNb'.1 hNb'.2 t'.2.1.isLt.le
    have hEg : Ev t.1 ≠ Ev t'.1 → 2 ≤ |Ev t.1 - Ev t'.1| := by
      intro h
      have hii : (t.1 : ℕ) ≠ t'.1 := fun h' => h (by rw [h'])
      rw [hEv]; dsimp only
      rw [show (R : ℝ) * (T : ℝ) ^ 2 + 2 * ((t.1 : ℕ) : ℝ) - ((R : ℝ) * (T : ℝ) ^ 2
        + 2 * ((t'.1 : ℕ) : ℝ)) = 2 * (((t.1 : ℕ) : ℝ) - ((t'.1 : ℕ) : ℝ)) by ring, abs_mul,
        abs_two]
      linarith [nat_sep hii]
    have hxg : ((t.2.1 : ℕ) : ℝ) ≠ ((t'.2.1 : ℕ) : ℝ) →
        1 ≤ |((t.2.1 : ℕ) : ℝ) - ((t'.2.1 : ℕ) : ℝ)| :=
      fun h => nat_sep (fun h' => h (by rw [h']))
    have htg : Av N ≠ Av N' → α0 / (T : ℝ) ≤ |Av N - Av N'| := by
      intro h
      have hNN : N ≠ N' := fun h' => h (by rw [h'])
      rw [hAv]; dsimp only
      rw [show α0 * (N : ℝ) / (T : ℝ) - α0 * (N' : ℝ) / (T : ℝ)
        = α0 / (T : ℝ) * ((N : ℝ) - N') by ring, abs_mul,
        abs_of_pos (by positivity : 0 < α0 / (T : ℝ))]
      exact le_mul_of_one_le_right (by positivity) (nat_sep hNN)
    have hne : (Ev t.1, ((t.2.1 : ℕ) : ℝ), Av N) ≠ (Ev t'.1, ((t'.2.1 : ℕ) : ℝ), Av N') := by
      intro hh
      simp only [Prod.mk.injEq] at hh
      obtain ⟨h1, h2, h3⟩ := hh
      have hii : (t.1 : ℕ) = t'.1 := by
        rw [hEv] at h1; dsimp only at h1
        have : ((t.1 : ℕ) : ℝ) = ((t'.1 : ℕ) : ℝ) := by linarith
        exact_mod_cast this
      have hj : (t.2.1 : ℕ) = t'.2.1 := by exact_mod_cast h2
      have hNN : N = N' := by
        rw [hAv] at h3; dsimp only at h3
        have h4 := mul_left_cancel₀ hα0.ne' ((div_left_inj₀ hTpos.ne').1 h3)
        exact_mod_cast h4
      have hkk : (t.2.2 : ℕ) = t'.2.2 := by omega
      exact htt (Prod.ext (Fin.ext hii) (Prod.ext (Fin.ext hj) (Fin.ext hkk)))
    obtain ⟨u, hu, hsep⟩ := sep_cX m hn hν hw hnν hnw hνw hα0 hα64 hT1 ha1 ha2 ha1' ha2'
      (hαE t.1 hi).1 hs hs' hEg hxg htg hne
    exact far_apart hu hsep hδq hp hp'
  obtain ⟨ψ, hψc, hψo, X, h1, h2, S, ρ, hq, hmean⟩ :=
    slater_pack (widen F0 (0, ν) ℓ) m n φ
      (fun t => by rw [hφ]; exact ⟨continuous_orb _ _ _, hasCompactSupport_orb _ _ _⟩)
      (fun t => by rw [hφ]; exact (hv t).1) (fun _ => κt / (T : ℝ) ^ 2)
      (fun t => by rw [hφ]; exact (hv t).2) hdisj
  refine ⟨Fin (T * T) × Fin T × Fin T, inferInstance, inferInstance, ψ, hψc, hψo, X, h1, h2, S,
    ρ, hq, hmean.trans ?_⟩
  rw [Finset.sum_const, Finset.card_univ, Fintype.card_prod, Fintype.card_prod, Fintype.card_fin,
    Fintype.card_fin, nsmul_eq_mul, neg_le_neg_iff]
  push_cast
  calc κt * A ^ 2 / 4 / ℓ ^ 2 = κt * (A ^ 2 / (4 * ℓ ^ 2)) := by field_simp
    _ ≤ κt * (T : ℝ) ^ 2 := mul_le_mul_of_nonneg_left hT2q hκt.le
    _ = (T : ℝ) * T * ((T : ℝ) * T) * (κt / (T : ℝ) ^ 2) := by field_simp

end TLTanMain

end FNE.PaperIIKernel
