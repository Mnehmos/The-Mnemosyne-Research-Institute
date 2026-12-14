/-
# Paper II (draft 2.5), Theorem 2 rates: null plane, tangent direction, lower rate ℓ⁻¹

F₀ is any probability measure carried by the null hyperplane x⁰ = ⟪e, x⟫ + c and k = (1, e) is
tangent to it. Widen F₀ by an independent centred Gaussian of standard deviation ℓ along N = (1, -e).
Then the deficit grows at least like ℓ⁻¹ (`thm2_rate_null_tangent`).

Construction. The tangent box pair of S022 (centres with light-cone parameters a₀ and 2a₀ at a common
transverse momentum q ⟂ e) has deficit per unit norm of order a₀³/(m² + ‖q‖²). At positive width the
Gaussian sees the Minkowski pairing (m² + ‖q‖²)/(4a₀) of the momentum difference with N, so ‖q‖ is
limited to T ≈ ℓ^{-1/2}. Transverse points form a unit lattice in a square of side T, and for each one
T² values of a₀ are stacked (the steep light-cone sheets of S026 are separated along e). That gives
T⁴ pairs, each with deficit ≈ 1/T², total ≈ T² ≈ ℓ⁻¹.
-/
import FNE.PaperIIRatesNull

open MeasureTheory Filter Topology Real ComplexConjugate ProbabilityTheory
open scoped InnerProductSpace RealInnerProductSpace NNReal

noncomputable section

set_option linter.unusedSectionVars false

namespace FNE.PaperIIKernel

section NullTanPair

variable (F0 : Measure (ℝ × V3)) [IsProbabilityMeasure F0] (m : ℝ) {q : V3}

set_option maxHeartbeats 800000 in
/-- One tangent box pair at positive normal width ℓ: as `pair_tan`, with the Gaussian factor kept
near one by ℓ (m² + ‖q‖²)/(4a₀) ≤ 1/100. -/
lemma pair_tan_w (hm : 0 < m) {e : V3} (he : ‖e‖ = 1) (c0 : ℝ)
    (hF0 : ∀ᵐ x ∂F0, x.1 = ⟪e, x.2⟫ + c0) {ℓ r a0 δ : ℝ} (ha0 : 0 < a0) (hδ : 0 < δ)
    (hrH : ∀ D : ℝ × V3, ‖D‖ < r → Hmod (widen F0 (1, -e) ℓ) D < 1 / 10000)
    (hH0 : Hmod F0 ((0 : ℝ), (2 * a0) • e) < 1 / 20000)
    (hℓK : ℓ ^ 2 * ((m ^ 2 + ‖q‖ ^ 2) / (4 * a0)) ^ 2 ≤ 1 / 10000) (hδr : 2 * δ < r)
    (ha0m : 8 * a0 ≤ m) (hδ1 : δ ≤ m / 80000) (hδ2 : δ ≤ m ^ 2 / (320000 * a0))
    (hq : ⟪q, e⟫ = 0) :
    ∃ v : Fin 2 → ℂ, 0 < ∫ p, ‖orb δ ![cA m e q a0, cB m e q a0] v p‖ ^ 2 ∧
      (omean (widen F0 (1, -e) ℓ) m e (orb δ ![cA m e q a0, cB m e q a0] v)).re
        ≤ -((∫ p, tent δ p) * (∫ p, tent δ p) / (∫ p, tent δ p ^ 2)
            * (a0 ^ 3 / (2 * (2 * π) ^ 3) / (m ^ 2 + ‖q‖ ^ 2)))
          * ∫ p, ‖orb δ ![cA m e q a0, cB m e q a0] v p‖ ^ 2 := by
  obtain ⟨F, hFd⟩ : ∃ F, F = widen F0 (1, -e) ℓ := ⟨_, rfl⟩
  haveI : IsProbabilityMeasure F := hFd ▸ inferInstance
  rw [← hFd] at hrH ⊢
  have he1 : ‖e‖ ≤ 1 := he.le
  obtain ⟨K, hK⟩ : ∃ K, K = m ^ 2 + ‖q‖ ^ 2 := ⟨_, rfl⟩
  have hKm : m ^ 2 ≤ K := by rw [hK]; nlinarith [sq_nonneg ‖q‖]
  have hK0 : 0 < K := lt_of_lt_of_le (by positivity) hKm
  have hKa : 64 * a0 ^ 2 ≤ K := by nlinarith
  unfold cA cB
  rw [← hK]
  obtain ⟨c1, hc1⟩ : ∃ c, c = q + (K / (4 * a0) - a0) • e := ⟨_, rfl⟩
  obtain ⟨c2, hc2⟩ : ∃ c, c = q + (K / (8 * a0) - 2 * a0) • e := ⟨_, rfl⟩
  rw [← hc1, ← hc2]
  have hb1 : 0 < K / (4 * a0) := by positivity
  have hb2 : 0 < K / (8 * a0) := by positivity
  have hq1 : 4 * a0 * (K / (4 * a0)) = m ^ 2 + ‖q‖ ^ 2 := by rw [← hK]; field_simp
  have hq2 : 4 * (2 * a0) * (K / (8 * a0)) = m ^ 2 + ‖q‖ ^ 2 := by rw [← hK]; field_simp; ring
  have hE1 : En m c1 = (4 * a0 ^ 2 + K) / (4 * a0) := by
    rw [hc1, En_lc m he hq ha0 hb1 hq1]; field_simp
  have hE2 : En m c2 = (16 * a0 ^ 2 + K) / (8 * a0) := by
    rw [hc2, En_lc m he hq (by positivity) hb2 hq2]; field_simp; ring
  have hL1 : lam m e c1 = 2 * a0 := by rw [hc1, lam_lc m he hq ha0 hb1 hq1]
  have hL2 : lam m e c2 = 4 * a0 := by rw [hc2, lam_lc m he hq (by positivity) hb2 hq2]; ring
  have hdiff : c1 - c2 = (K / (8 * a0) + a0) • e := by
    rw [hc1, hc2, add_sub_add_left_eq_sub, ← sub_smul]; congr 1; field_simp; ring
  have hsep : 2 * δ ≤ ‖c1 - c2‖ := by
    rw [hdiff, norm_smul, he, mul_one, Real.norm_eq_abs, abs_of_pos (by positivity)]
    have := (num_delta m hm ha0 hδ hK (norm_nonneg q) (le_refl (0 : ℝ)) (le_refl _) hδ1 hδ2).2.2
    nlinarith
  have hG : 1 - 1 / 10000 ≤ ‖Fhat F (P4 m c1 - P4 m c2)‖ := by
    have hP : P4 m c1 - P4 m c2 = (K / (8 * a0) - a0, (K / (8 * a0) + a0) • e) := by
      simp only [P4, Prod.mk_sub_mk, hE1, hE2, hdiff]
      congr 1; field_simp; ring
    rw [hFd, hP, norm_Fhat_widen]
    have hmk : mink (K / (8 * a0) - a0, (K / (8 * a0) + a0) • e) (1, -e) = K / (4 * a0) := by
      unfold mink
      simp only [inner_neg_right, real_inner_smul_left]
      rw [real_inner_self_eq_norm_sq, he]; field_simp; ring
    rw [hmk]
    have hF := norm_Fhat_null_ge F0 e c0 hF0 (K / (8 * a0) - a0, (K / (8 * a0) + a0) • e)
    have hW : (K / (8 * a0) + a0) • e - (K / (8 * a0) - a0) • e = (2 * a0) • e := by module
    dsimp only at hF
    rw [hW] at hF
    have hX : 1 - 1 / 20000 ≤ ‖Fhat F0 (K / (8 * a0) - a0, (K / (8 * a0) + a0) • e)‖ :=
      le_trans (by linarith) hF
    rw [← hK] at hℓK
    have hY : 1 - 1 / 20000 ≤ Real.exp (-(ℓ ^ 2 * (K / (4 * a0)) ^ 2 / 2)) := by
      have := Real.add_one_le_exp (-(ℓ ^ 2 * (K / (4 * a0)) ^ 2 / 2)); linarith
    have := mul_le_mul hX hY (by norm_num) (norm_nonneg _)
    linarith
  -- ratio bounds on both boxes
  have hrat : ∀ i p, ‖p - ![c1, c2] i‖ < δ →
      |lam m e p - lam m e (![c1, c2] i)| ≤ 1 / 10000 * lam m e (![c1, c2] i) ∧
        |En m p - En m (![c1, c2] i)| ≤ 1 / 10000 * En m (![c1, c2] i) := by
    intro i p hp
    fin_cases i
    · obtain ⟨hN, hD, hE⟩ := num_delta (α := a0) (β := K / (4 * a0)) m hm ha0 hδ hK
        (norm_nonneg q) ha0.le
        (by rw [div_le_div_iff₀ (by positivity) (by positivity)]; nlinarith) hδ1 hδ2
      simp only [Fin.zero_eta, Fin.isValue, Matrix.cons_val_zero] at hp ⊢
      rw [hc1] at hp ⊢
      exact box_ratio m hm he hq ha0 hb1 hq1 (by norm_num) (by norm_num) p hp hN hD hE
    · obtain ⟨hN, hD, hE⟩ := num_delta (α := 2 * a0) (β := K / (8 * a0)) m hm ha0 hδ hK
        (norm_nonneg q) (by positivity) (le_refl _) hδ1 hδ2
      simp only [Fin.mk_one, Fin.isValue, Matrix.cons_val_one, Matrix.cons_val_fin_one] at hp ⊢
      rw [hc2] at hp ⊢
      exact box_ratio m hm he hq (by positivity) hb2 hq2 (by norm_num) (by norm_num) p hp hN hD hE
  -- centre size
  have hsz : ∀ i, lam m e (![c1, c2] i) ≤ 4 * a0 ∧ xr m e (![c1, c2] i) ≤ 32 * a0 ^ 2 / K := by
    intro i
    fin_cases i
    · simp only [Fin.zero_eta, Fin.isValue, Matrix.cons_val_zero]
      refine ⟨by rw [hL1]; linarith, ?_⟩
      unfold xr; rw [hL1, hE1, div_div_eq_mul_div, div_le_div_iff₀ (by positivity) hK0]
      nlinarith [sq_nonneg a0]
    · simp only [Fin.mk_one, Fin.isValue, Matrix.cons_val_one, Matrix.cons_val_fin_one]
      refine ⟨by rw [hL2], ?_⟩
      unfold xr; rw [hL2, hE2, div_div_eq_mul_div, div_le_div_iff₀ (by positivity) hK0]
      nlinarith [sq_nonneg a0]
  have hb : ∀ i j p q', ‖p - ![c1, c2] i‖ < δ → ‖q' - ![c1, c2] j‖ < δ →
      ‖Aker F m e p q' - Aker F m e (![c1, c2] i) (![c1, c2] j)‖
        ≤ 1536 / 10000 * (a0 ^ 3 / (2 * (2 * π) ^ 3) / K) := by
    intro i j p q' hp hq'
    obtain ⟨h1, h3⟩ := hrat i p hp
    obtain ⟨h2, h4⟩ := hrat j q' hq'
    have h := Aker_rel F m e hm he1 (by norm_num) (by norm_num) p q' _ _ h1 h2 h3 h4
    have hD := norm_P4_diff_le (m := m) p q' (![c1, c2] i) (![c1, c2] j) hp.le hq'.le
    have hH := hrH _ (lt_of_le_of_lt hD hδr)
    have hH0 : 0 ≤ Hmod F ((P4 m p - P4 m q') - (P4 m (![c1, c2] i) - P4 m (![c1, c2] j))) :=
      integral_nonneg fun _ => norm_nonneg _
    obtain ⟨hli, hxi⟩ := hsz i
    obtain ⟨hlj, hxj⟩ := hsz j
    have hx0i := xr_pos hm he1 (![c1, c2] i)
    have hx0j := xr_pos hm he1 (![c1, c2] j)
    have hC : 0 < 2 * (2 * π) ^ 3 := by positivity
    have hpref : pref m e (![c1, c2] i) (![c1, c2] j) ≤ 32 * a0 ^ 2 / K / (2 * (2 * π) ^ 3) := by
      rw [pref_eq]
      apply div_le_div_of_nonneg_right _ hC.le
      have : xr m e (![c1, c2] i) * xr m e (![c1, c2] j) ≤ (32 * a0 ^ 2 / K) ^ 2 := by
        rw [sq]; exact mul_le_mul hxi hxj hx0j.le (by positivity)
      calc √(xr m e (![c1, c2] i) * xr m e (![c1, c2] j)) ≤ √((32 * a0 ^ 2 / K) ^ 2) :=
            Real.sqrt_le_sqrt this
        _ = 32 * a0 ^ 2 / K := Real.sqrt_sq (by positivity)
    have hpref0 : 0 ≤ pref m e (![c1, c2] i) (![c1, c2] j) := by
      rw [pref_eq]; positivity
    have hL0 := (lam_pos hm he1 (![c1, c2] i)).le
    have hL0' := (lam_pos hm he1 (![c1, c2] j)).le
    have hR : (lam m e (![c1, c2] i) + lam m e (![c1, c2] j)) * pref m e (![c1, c2] i) (![c1, c2] j)
        ≤ 256 * (a0 ^ 3 / (2 * (2 * π) ^ 3) / K) := by
      calc _ ≤ (8 * a0) * (32 * a0 ^ 2 / K / (2 * (2 * π) ^ 3)) :=
            mul_le_mul (by linarith) hpref hpref0 (by positivity)
        _ = _ := by field_simp; ring
    have hR0 : 0 ≤ (lam m e (![c1, c2] i) + lam m e (![c1, c2] j))
        * pref m e (![c1, c2] i) (![c1, c2] j) := by positivity
    refine h.trans ?_
    calc _ ≤ 256 * (a0 ^ 3 / (2 * (2 * π) ^ 3) / K) * (5 * (1 / 10000) + 1 / 10000) :=
          mul_le_mul hR (by linarith) (by positivity) (by positivity)
      _ = _ := by ring
  exact final_tan F m hm he c1 c2 ha0 hK0 hδ (by nlinarith [sq_nonneg a0]) (by nlinarith)
    (by nlinarith [sq_nonneg a0]) (by nlinarith) hE1 hE2 hL1 hL2 hG hb hsep

end NullTanPair

section NullTanMain

variable (F0 : Measure (ℝ × V3)) [IsProbabilityMeasure F0] (m : ℝ)

lemma cA_eq_cL {w w2 e : V3} (hw : ‖w‖ = 1) (hw2 : ‖w2‖ = 1) (he : ‖e‖ = 1) (hww2 : ⟪w, w2⟫ = 0)
    (hwe : ⟪w, e⟫ = 0) (hw2e : ⟪w2, e⟫ = 0) (x y a : ℝ) :
    cA m e (x • w + y • w2) a = cL w w2 e m x y a := by
  have h := norm_sq_frame hw hw2 he hww2 hwe hw2e x y 0
  rw [zero_smul, add_zero] at h
  unfold cA cL; rw [h]; congr 2; ring

lemma cB_eq_cL {w w2 e : V3} (hw : ‖w‖ = 1) (hw2 : ‖w2‖ = 1) (he : ‖e‖ = 1) (hww2 : ⟪w, w2⟫ = 0)
    (hwe : ⟪w, e⟫ = 0) (hw2e : ⟪w2, e⟫ = 0) (x y a : ℝ) :
    cB m e (x • w + y • w2) a = cL w w2 e m x y (2 * a) := by
  have h := norm_sq_frame hw hw2 he hww2 hwe hw2e x y 0
  rw [zero_smul, add_zero] at h
  unfold cB cL; rw [h]; congr 2; ring

set_option maxHeartbeats 1000000 in
/-- **Paper II, Theorem 2, null plane, tangent direction, positive width: lower rate.**
For an initial distribution supported on the null plane x⁰ = ⟪e, x⟫ + c, widened by a Gaussian
of width ℓ along the null normal (1, -e), and the tangent null direction k = (1, e), some CAR state's
stress satisfies ⟨T⟩ ≤ -K/ℓ for all small ℓ (T⁴ tangent box pairs on stacked sheets, T ≈ ℓ^{-1/2}). -/
theorem thm2_rate_null_tangent (hm : 0 < m) (e : V3) (he : ‖e‖ = 1) (c : ℝ)
    (hF0 : ∀ᵐ x ∂F0, x.1 = ⟪e, x.2⟫ + c) :
    ∃ K > 0, ∃ ℓ0 > 0, ∀ ℓ : ℝ, 0 < ℓ → ℓ ≤ ℓ0 →
      ∃ (σ : Type) (_ : Fintype σ) (_ : DecidableEq σ) (ψ : σ → V3 → ℂ),
        (∀ s, Continuous (ψ s) ∧ HasCompactSupport (ψ s)) ∧
        (∀ s t, ∫ p, conj (ψ s p) * ψ t p = if s = t then 1 else 0) ∧
        ∃ (X : Type) (_ : Fintype X) (_ : DecidableEq X)
          (S : FNE.CAR.CARSystem ((Empty ⊕ σ) ⊕ (Empty ⊕ Empty)) (Matrix X X ℂ))
          (ρ : FNE.CAR.State (Matrix X X ℂ)),
          S.HasCharge ρ (Fintype.card σ) ∧
          (ρ.ω (S.stress (Amat (widen F0 (1, -e) ℓ) m e (Sum.elim Empty.elim ψ))
              (Amat (widen F0 (1, -e) ℓ) m e
                (Sum.elim Empty.elim Empty.elim : Empty ⊕ Empty → V3 → ℂ))
              (Bmat (widen F0 (1, -e) ℓ) m e (Sum.elim Empty.elim ψ)
                (Sum.elim Empty.elim Empty.elim : Empty ⊕ Empty → V3 → ℂ)))).re
            ≤ -(K / ℓ) := by
  -- uniform modulus for all widths ℓ ≤ 1
  obtain ⟨r0, hr0, hr0H⟩ : ∃ r > 0, ∀ D : ℝ × V3, ‖D‖ < r → Hmod F0 D < 1 / 20000 := by
    obtain ⟨r, hr, h⟩ := Metric.continuous_iff.1 (continuous_Hmod F0) 0 (1 / 20000) (by norm_num)
    refine ⟨r, hr, fun D hD => ?_⟩
    have h' := h D (by rwa [dist_zero_right])
    rw [Real.dist_eq, Hmod_zero, sub_zero] at h'
    exact (le_abs_self _).trans_lt h'
  obtain ⟨r, hrd⟩ : ∃ r : ℝ, r = min r0 (1 / 40000) := ⟨_, rfl⟩
  have hr : 0 < r := by rw [hrd]; exact lt_min hr0 (by norm_num)
  have hrH : ∀ ℓ : ℝ, 0 < ℓ → ℓ ≤ 1 → ∀ D : ℝ × V3, ‖D‖ < r →
      Hmod (widen F0 (1, -e) ℓ) D < 1 / 10000 := by
    intro ℓ hℓ hℓ1 D hD
    have h1 := Hmod_widen_le F0 (1, -e) hℓ D
    have h2 := hr0H D (lt_of_lt_of_le hD (by rw [hrd]; exact min_le_left _ _))
    have h3 : |mink D (1, -e)| ≤ 2 * ‖D‖ := by
      unfold mink
      simp only [mul_one, inner_neg_right, sub_neg_eq_add]
      have ha := abs_add_le D.1 ⟪D.2, e⟫
      have hb : |D.1| ≤ ‖D‖ := (Real.norm_eq_abs D.1).symm ▸ norm_fst_le D
      have hc : |⟪D.2, e⟫| ≤ ‖D‖ := by
        have := abs_real_inner_le_norm D.2 e
        rw [he, mul_one] at this
        exact this.trans (norm_snd_le D)
      linarith
    have h4 : ‖D‖ < 1 / 40000 := lt_of_lt_of_le hD (by rw [hrd]; exact min_le_right _ _)
    have h5 : ℓ * |mink D (1, -e)| ≤ |mink D (1, -e)| := by
      have := abs_nonneg (mink D (1, -e)); nlinarith
    linarith
  obtain ⟨δ, hδd⟩ : ∃ δ : ℝ, δ = min (r / 4) (min (1 / 4) (min (m / 80000) (m ^ 2 / 320000))) :=
    ⟨_, rfl⟩
  have hδ : 0 < δ := by
    rw [hδd]; exact lt_min (by positivity) (lt_min (by norm_num) (lt_min (by positivity)
      (by positivity)))
  have hδr : 2 * δ < r := by
    have : δ ≤ r / 4 := by rw [hδd]; exact min_le_left _ _
    linarith
  have hδq : δ ≤ 1 / 4 := by rw [hδd]; exact (min_le_right _ _).trans (min_le_left _ _)
  have hδ1 : δ ≤ m / 80000 := by
    rw [hδd]; exact ((min_le_right _ _).trans (min_le_right _ _)).trans (min_le_left _ _)
  have hδ2' : δ ≤ m ^ 2 / 320000 := by
    rw [hδd]; exact ((min_le_right _ _).trans (min_le_right _ _)).trans (min_le_right _ _)
  -- the sheet spacing α0
  obtain ⟨α0, hα0d⟩ : ∃ α0 : ℝ, α0 = min (r0 / 16) (min (1 / 64) (m / 16)) := ⟨_, rfl⟩
  have hα0 : 0 < α0 := by
    rw [hα0d]; exact lt_min (by positivity) (lt_min (by norm_num) (by positivity))
  have hα64 : α0 ≤ 1 / 64 := by rw [hα0d]; exact (min_le_right _ _).trans (min_le_left _ _)
  have hαm : α0 ≤ m / 16 := by rw [hα0d]; exact (min_le_right _ _).trans (min_le_right _ _)
  have hα16 : 16 * α0 ≤ r0 := by
    have : α0 ≤ r0 / 16 := by rw [hα0d]; exact min_le_left _ _
    linarith
  -- frame
  obtain ⟨w, hw, hwe, -⟩ := exists_perp e e
  obtain ⟨w2, hw2, hw2e, hww2⟩ := exists_perp e w
  -- thresholds
  obtain ⟨B, hBd⟩ : ∃ B : ℝ, B = max m 1 := ⟨_, rfl⟩
  have hBm : m ≤ B := by rw [hBd]; exact le_max_left _ _
  have hB1 : 1 ≤ B := by rw [hBd]; exact le_max_right _ _
  obtain ⟨A0, hA0d⟩ : ∃ A0 : ℝ, A0 = α0 / 150 := ⟨_, rfl⟩
  have hA0 : 0 < A0 := by rw [hA0d]; positivity
  obtain ⟨κt, hκtd⟩ : ∃ κt : ℝ, κt = (∫ p, tent δ p) * (∫ p, tent δ p) / (∫ p, tent δ p ^ 2)
      * (α0 ^ 3 / (2 * (2 * π) ^ 3)) / 6 := ⟨_, rfl⟩
  have hIJ : 0 < (∫ p, tent δ p) * (∫ p, tent δ p) / (∫ p, tent δ p ^ 2) := by
    have := integral_tent_pos hδ; have := integral_tent_sq_pos hδ; positivity
  have hκt : 0 < κt := by rw [hκtd]; positivity
  refine ⟨κt * A0 / 4, by positivity, min 1 (A0 / (4 * (B + 1) ^ 2)),
    lt_min one_pos (by positivity), ?_⟩
  intro ℓ hℓ hℓ0
  have hℓ1 : ℓ ≤ 1 := hℓ0.trans (min_le_left _ _)
  have hℓB : ℓ ≤ A0 / (4 * (B + 1) ^ 2) := hℓ0.trans (min_le_right _ _)
  -- the lattice size T = ⌊√(A0/ℓ)⌋
  obtain ⟨q, hqd⟩ : ∃ q : ℝ, q = Real.sqrt (A0 / ℓ) := ⟨_, rfl⟩
  have hq0 : 0 ≤ q := by rw [hqd]; exact Real.sqrt_nonneg _
  have hq2 : q ^ 2 = A0 / ℓ := by rw [hqd]; exact Real.sq_sqrt (by positivity)
  have hqB : 2 * (B + 1) ≤ q := by
    have h1 : 4 * (B + 1) ^ 2 ≤ A0 / ℓ := by
      rw [le_div_iff₀ hℓ]
      have := (le_div_iff₀ (by positivity : (0 : ℝ) < 4 * (B + 1) ^ 2)).1 hℓB
      linarith
    have h2 := Real.sqrt_le_sqrt h1
    rwa [show 4 * (B + 1) ^ 2 = (2 * (B + 1)) ^ 2 by ring, Real.sqrt_sq (by positivity),
      ← hqd] at h2
  obtain ⟨T, hTd⟩ : ∃ T : ℕ, T = ⌊q⌋₊ := ⟨_, rfl⟩
  have hTle : (T : ℝ) ≤ q := by rw [hTd]; exact Nat.floor_le hq0
  have hTge : q - 1 < T := by rw [hTd]; have := Nat.lt_floor_add_one q; linarith
  have hTB : B ≤ T := by linarith
  have hT1 : (1 : ℝ) ≤ T := hB1.trans hTB
  have hTpos : (0 : ℝ) < T := by linarith
  have hmT : m ≤ T := hBm.trans hTB
  have hTq : q / 2 ≤ T := by linarith
  have hT2A : (T : ℝ) ^ 2 * ℓ ≤ A0 := by
    have h1 : (T : ℝ) ^ 2 ≤ q ^ 2 := pow_le_pow_left₀ (by positivity) hTle 2
    rw [hq2, le_div_iff₀ hℓ] at h1; exact h1
  have hT2q : A0 / (4 * ℓ) ≤ (T : ℝ) ^ 2 := by
    have h1 : (q / 2) ^ 2 ≤ (T : ℝ) ^ 2 := pow_le_pow_left₀ (by positivity) hTq 2
    rw [div_pow, hq2] at h1
    calc A0 / (4 * ℓ) = A0 / ℓ / 2 ^ 2 := by field_simp; ring
      _ ≤ _ := h1
  have hrHℓ := hrH ℓ hℓ hℓ1
  -- a-values of the sheets
  obtain ⟨Av, hAv⟩ : ∃ Av : ℕ → ℝ, Av = fun N : ℕ => α0 * (N : ℝ) / (T : ℝ) ^ 2 := ⟨_, rfl⟩
  have hT2 : (0 : ℝ) < (T : ℝ) ^ 2 := by positivity
  have hAvb : ∀ N : ℕ, T * T ≤ N → N ≤ 4 * (T * T) → α0 ≤ Av N ∧ Av N ≤ 4 * α0 := by
    intro N h1 h2
    have h1' : (T : ℝ) ^ 2 ≤ N := by rw [sq]; exact_mod_cast h1
    have h2' : (N : ℝ) ≤ 4 * (T : ℝ) ^ 2 := by rw [sq]; exact_mod_cast h2
    rw [hAv]; dsimp only
    constructor
    · rw [le_div_iff₀ hT2]; have := mul_le_mul_of_nonneg_left h1' hα0.le; linarith only [this]
    · rw [div_le_iff₀ hT2]; have := mul_le_mul_of_nonneg_left h2' hα0.le; linarith only [this]
  have hAv2 : ∀ k : ℕ, k < T * T → Av (T * T + k) ≤ 2 * α0 := by
    intro k hk
    have h' : ((T * T + k : ℕ) : ℝ) ≤ 2 * (T : ℝ) ^ 2 := by
      have : T * T + k ≤ 2 * (T * T) := by omega
      rw [sq]; exact_mod_cast this
    rw [hAv]; dsimp only
    rw [div_le_iff₀ hT2]; have := mul_le_mul_of_nonneg_left h' hα0.le; linarith only [this]
  -- the pairs
  have hpair : ∀ t : Fin T × Fin T × Fin (T * T), ∃ v : Fin 2 → ℂ,
      0 < ∫ p, ‖orb δ ![cL w w2 e m ((T : ℝ) + ((t.1 : ℕ) : ℝ)) ((t.2.1 : ℕ) : ℝ)
          (Av (T * T + (t.2.2 : ℕ))), cL w w2 e m ((T : ℝ) + ((t.1 : ℕ) : ℝ)) ((t.2.1 : ℕ) : ℝ)
          (Av (2 * (T * T + (t.2.2 : ℕ))))] v p‖ ^ 2 ∧
      (omean (widen F0 (1, -e) ℓ) m e (orb δ ![cL w w2 e m ((T : ℝ) + ((t.1 : ℕ) : ℝ))
          ((t.2.1 : ℕ) : ℝ) (Av (T * T + (t.2.2 : ℕ))), cL w w2 e m ((T : ℝ) + ((t.1 : ℕ) : ℝ))
          ((t.2.1 : ℕ) : ℝ) (Av (2 * (T * T + (t.2.2 : ℕ))))] v)).re
        ≤ -(κt / (T : ℝ) ^ 2) * ∫ p, ‖orb δ ![cL w w2 e m ((T : ℝ) + ((t.1 : ℕ) : ℝ))
          ((t.2.1 : ℕ) : ℝ) (Av (T * T + (t.2.2 : ℕ))), cL w w2 e m ((T : ℝ) + ((t.1 : ℕ) : ℝ))
          ((t.2.1 : ℕ) : ℝ) (Av (2 * (T * T + (t.2.2 : ℕ))))] v p‖ ^ 2 := by
    intro t
    have hi : ((t.1 : ℕ) : ℝ) ≤ T := by exact_mod_cast t.1.isLt.le
    have hj : ((t.2.1 : ℕ) : ℝ) ≤ T := by exact_mod_cast t.2.1.isLt.le
    have hi0 : (0 : ℝ) ≤ ((t.1 : ℕ) : ℝ) := Nat.cast_nonneg _
    have hj0 : (0 : ℝ) ≤ ((t.2.1 : ℕ) : ℝ) := Nat.cast_nonneg _
    have hk : (t.2.2 : ℕ) < T * T := t.2.2.isLt
    have h2a : Av (2 * (T * T + (t.2.2 : ℕ))) = 2 * Av (T * T + (t.2.2 : ℕ)) := by
      rw [hAv]; dsimp only; push_cast; ring
    rw [h2a]
    obtain ⟨x, hxd⟩ : ∃ x : ℝ, x = (T : ℝ) + ((t.1 : ℕ) : ℝ) := ⟨_, rfl⟩
    obtain ⟨y, hyd⟩ : ∃ y : ℝ, y = ((t.2.1 : ℕ) : ℝ) := ⟨_, rfl⟩
    obtain ⟨a, had⟩ : ∃ a : ℝ, a = Av (T * T + (t.2.2 : ℕ)) := ⟨_, rfl⟩
    rw [← hxd, ← hyd, ← had]
    obtain ⟨ha1, -⟩ := hAvb (T * T + (t.2.2 : ℕ)) (by omega) (by omega)
    have ha2 := hAv2 _ hk
    rw [← had] at ha1 ha2
    have ha : 0 < a := by linarith
    have hx1 : (T : ℝ) ≤ x := by rw [hxd]; linarith
    have hx2 : x ≤ 2 * T := by rw [hxd]; linarith
    have hy0 : 0 ≤ y := by rw [hyd]; exact hj0
    have hy1 : y ≤ T := by rw [hyd]; exact hj
    rw [← cA_eq_cL m hw hw2 he hww2 hwe hw2e, ← cB_eq_cL m hw hw2 he hww2 hwe hw2e]
    obtain ⟨Q, hQd⟩ : ∃ Q : V3, Q = x • w + y • w2 := ⟨_, rfl⟩
    rw [← hQd]
    have hQe : ⟪Q, e⟫ = 0 := by
      rw [hQd, inner_add_left, real_inner_smul_left, real_inner_smul_left, hwe, hw2e]; ring
    have hQn : ‖Q‖ ^ 2 = x ^ 2 + y ^ 2 := by
      have h := norm_sq_frame hw hw2 he hww2 hwe hw2e x y 0
      rw [zero_smul, add_zero] at h; rw [hQd, h]; ring
    obtain ⟨K, hKd⟩ : ∃ K : ℝ, K = m ^ 2 + ‖Q‖ ^ 2 := ⟨_, rfl⟩
    have hK1 : (T : ℝ) ^ 2 ≤ K := by
      have := mul_le_mul hx1 hx1 hTpos.le (by linarith)
      rw [hKd, hQn]; nlinarith only [this, sq_nonneg m, sq_nonneg y]
    have hK6 : K ≤ 6 * (T : ℝ) ^ 2 := by
      have hm2 := mul_le_mul hmT hmT hm.le hTpos.le
      have hx2' := mul_le_mul hx2 hx2 (by linarith) (by linarith)
      have hy2 := mul_le_mul hy1 hy1 hy0 hTpos.le
      rw [hKd, hQn]; nlinarith only [hm2, hx2', hy2]
    have hK0 : 0 < K := lt_of_lt_of_le hT2 hK1
    -- the conditions of pair_tan_w
    have hH0 : Hmod F0 ((0 : ℝ), (2 * a) • e) < 1 / 20000 := by
      apply hr0H
      have : ‖((0 : ℝ), (2 * a) • e)‖ = 2 * a := by
        rw [Prod.norm_def]
        simp [norm_smul, he, abs_of_pos ha]
        exact ha.le
      rw [this]; linarith only [ha2, hα16, hα0]
    have hℓK : ℓ ^ 2 * ((m ^ 2 + ‖Q‖ ^ 2) / (4 * a)) ^ 2 ≤ 1 / 10000 := by
      rw [← hKd]
      obtain ⟨β, hβd⟩ : ∃ β : ℝ, β = K / (4 * a) := ⟨_, rfl⟩
      rw [← hβd]
      have h4 : 4 * a * β = K := by rw [hβd]; field_simp
      have hβ0 : 0 ≤ β := by rw [hβd]; positivity
      have h0 := mul_le_mul_of_nonneg_right ha1 hβ0
      have h5 : ℓ * (β * (4 * α0)) ≤ ℓ * (6 * (T : ℝ) ^ 2) :=
        mul_le_mul_of_nonneg_left (by linarith only [h4, h0, hK6]) hℓ.le
      have h6 : ℓ * β * (4 * α0) ≤ 1 / 100 * (4 * α0) := by
        rw [hA0d] at hT2A; nlinarith only [h5, hT2A]
      have h2 : ℓ * β ≤ 1 / 100 := le_of_mul_le_mul_right h6 (by positivity)
      have h3 := pow_le_pow_left₀ (by positivity) h2 2
      nlinarith only [h3]
    have ha0m : 8 * a ≤ m := by linarith only [ha2, hαm]
    have hδ2 : δ ≤ m ^ 2 / (320000 * a) := by
      rw [le_div_iff₀ (by positivity)]
      have h1 : δ * (320000 * a) ≤ δ * 320000 := by
        have : a ≤ 1 := by linarith only [ha2, hα64]
        nlinarith only [this, hδ]
      have h2 := (le_div_iff₀ (by norm_num : (0 : ℝ) < 320000)).1 hδ2'
      linarith only [h1, h2]
    obtain ⟨v, hv1, hv2⟩ := pair_tan_w F0 m hm he c hF0 ha hδ hrHℓ hH0 hℓK hδr ha0m hδ1 hδ2 hQe
    rw [← hKd] at hv2
    refine ⟨v, hv1, hv2.trans ?_⟩
    have hb : κt / (T : ℝ) ^ 2 ≤ (∫ p, tent δ p) * (∫ p, tent δ p) / (∫ p, tent δ p ^ 2)
        * (a ^ 3 / (2 * (2 * π) ^ 3) / K) := by
      rw [hκtd, show (∫ p, tent δ p) * (∫ p, tent δ p) / (∫ p, tent δ p ^ 2)
          * (α0 ^ 3 / (2 * (2 * π) ^ 3)) / 6 / (T : ℝ) ^ 2
          = (∫ p, tent δ p) * (∫ p, tent δ p) / (∫ p, tent δ p ^ 2)
            * (α0 ^ 3 / (2 * (2 * π) ^ 3) / (6 * (T : ℝ) ^ 2)) by ring]
      apply mul_le_mul_of_nonneg_left _ hIJ.le
      gcongr
    have := mul_le_mul_of_nonneg_right hb hv1.le
    linarith only [this]
  choose v hv using hpair
  obtain ⟨φ, hφ⟩ : ∃ φ : Fin T × Fin T × Fin (T * T) → V3 → ℂ,
      φ = fun t => orb δ ![cL w w2 e m ((T : ℝ) + ((t.1 : ℕ) : ℝ)) ((t.2.1 : ℕ) : ℝ)
          (Av (T * T + (t.2.2 : ℕ))), cL w w2 e m ((T : ℝ) + ((t.1 : ℕ) : ℝ)) ((t.2.1 : ℕ) : ℝ)
          (Av (2 * (T * T + (t.2.2 : ℕ))))] (v t) := ⟨_, rfl⟩
  -- every point in the support of a pair orbital is near one lattice centre
  have hnear : ∀ t p, φ t p ≠ 0 → ∃ N : ℕ, (N = T * T + (t.2.2 : ℕ) ∨
      N = 2 * (T * T + (t.2.2 : ℕ))) ∧
      ‖p - cL w w2 e m ((T : ℝ) + ((t.1 : ℕ) : ℝ)) ((t.2.1 : ℕ) : ℝ) (Av N)‖ < δ := by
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
    have hNb : T * T ≤ N ∧ N ≤ 4 * (T * T) := by omega
    have hNb' : T * T ≤ N' ∧ N' ≤ 4 * (T * T) := by omega
    obtain ⟨ha1, ha2⟩ := hAvb N hNb.1 hNb.2
    obtain ⟨ha1', ha2'⟩ := hAvb N' hNb'.1 hNb'.2
    have hA : (T : ℝ) ^ 2 ≤ m ^ 2 + ((T : ℝ) + ((t.1 : ℕ) : ℝ)) ^ 2 + ((t.2.1 : ℕ) : ℝ) ^ 2 := by
      have : (0 : ℝ) ≤ ((t.1 : ℕ) : ℝ) := Nat.cast_nonneg _
      nlinarith [sq_nonneg m, sq_nonneg ((t.2.1 : ℕ) : ℝ)]
    have hxg : (T : ℝ) + ((t.1 : ℕ) : ℝ) ≠ (T : ℝ) + ((t'.1 : ℕ) : ℝ) →
        1 ≤ |(T : ℝ) + ((t.1 : ℕ) : ℝ) - ((T : ℝ) + ((t'.1 : ℕ) : ℝ))| := by
      intro h
      rw [show (T : ℝ) + ((t.1 : ℕ) : ℝ) - ((T : ℝ) + ((t'.1 : ℕ) : ℝ))
        = ((t.1 : ℕ) : ℝ) - ((t'.1 : ℕ) : ℝ) by ring]
      exact nat_sep (fun h' => h (by rw [h']))
    have hyg : ((t.2.1 : ℕ) : ℝ) ≠ ((t'.2.1 : ℕ) : ℝ) →
        1 ≤ |((t.2.1 : ℕ) : ℝ) - ((t'.2.1 : ℕ) : ℝ)| :=
      fun h => nat_sep (fun h' => h (by rw [h']))
    have hag : Av N ≠ Av N' → α0 / (T : ℝ) ^ 2 ≤ |Av N - Av N'| := by
      intro h
      have hNN : N ≠ N' := fun h' => h (by rw [h'])
      rw [hAv]; dsimp only
      rw [show α0 * (N : ℝ) / (T : ℝ) ^ 2 - α0 * (N' : ℝ) / (T : ℝ) ^ 2
        = α0 / (T : ℝ) ^ 2 * ((N : ℝ) - N') by ring, abs_mul,
        abs_of_pos (by positivity : 0 < α0 / (T : ℝ) ^ 2)]
      exact le_mul_of_one_le_right (by positivity) (nat_sep hNN)
    have hne' : ((T : ℝ) + ((t.1 : ℕ) : ℝ), ((t.2.1 : ℕ) : ℝ), Av N)
        ≠ ((T : ℝ) + ((t'.1 : ℕ) : ℝ), ((t'.2.1 : ℕ) : ℝ), Av N') := by
      intro hh
      simp only [Prod.mk.injEq] at hh
      obtain ⟨h1, h2, h3⟩ := hh
      have hi : (t.1 : ℕ) = t'.1 := by exact_mod_cast add_left_cancel h1
      have hj : (t.2.1 : ℕ) = t'.2.1 := by exact_mod_cast h2
      have hNN : N = N' := by
        rw [hAv] at h3; dsimp only at h3
        have h4 := mul_left_cancel₀ hα0.ne' ((div_left_inj₀ hT2.ne').1 h3)
        exact_mod_cast h4
      have hkk : (t.2.2 : ℕ) = t'.2.2 := by
        generalize T * T = K at *
        omega
      exact htt (Prod.ext (Fin.ext hi) (Prod.ext (Fin.ext hj) (Fin.ext hkk)))
    obtain ⟨u, hu, hsep⟩ := sep_cL hw hw2 he hww2 hwe hw2e m hα0 hα64 hTpos ha1 ha2 ha1' ha2' hA
      hxg hyg hag hne'
    exact far_apart hu hsep hδq hp hp'
  obtain ⟨ψ, hψc, hψo, X, h1, h2, S, ρ, hq, hmean⟩ :=
    slater_pack (widen F0 (1, -e) ℓ) m e φ
      (fun t => by rw [hφ]; exact ⟨continuous_orb _ _ _, hasCompactSupport_orb _ _ _⟩)
      (fun t => by rw [hφ]; exact (hv t).1) (fun _ => κt / (T : ℝ) ^ 2)
      (fun t => by rw [hφ]; exact (hv t).2) hdisj
  refine ⟨Fin T × Fin T × Fin (T * T), inferInstance, inferInstance, ψ, hψc, hψo, X, h1, h2, S,
    ρ, hq, hmean.trans ?_⟩
  rw [Finset.sum_const, Finset.card_univ, Fintype.card_prod, Fintype.card_prod, Fintype.card_fin,
    Fintype.card_fin, nsmul_eq_mul, neg_le_neg_iff]
  push_cast
  calc κt * A0 / 4 / ℓ = κt * (A0 / (4 * ℓ)) := by field_simp
    _ ≤ κt * (T : ℝ) ^ 2 := mul_le_mul_of_nonneg_left hT2q hκt.le
    _ = (T : ℝ) * ((T : ℝ) * ((T : ℝ) * T)) * (κt / (T : ℝ) ^ 2) := by field_simp

end NullTanMain

end FNE.PaperIIKernel
