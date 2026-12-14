/-
# Paper II (draft 2.5), Theorem 3: lower rates uniform over directions away from tangency

The S036 null-plane construction (`thm2_rate_null_oblique`) gives, for one fixed non-tangent direction
n, a constant K and a threshold ℓ0. Every quantity it chooses before the width ℓ (the modulus of F̂₀,
the box size δ, the sheet spacing α0, the lattice threshold B, the constant K) depends on n only
through s = 1 - ⟪n, e⟫, and each estimate stays true when s is replaced by any smaller s₀ > 0.
`thm3_null_lower_uniform` runs the construction with s₀ and shows that one pair (K, ℓ0) serves every
direction with 1 - ⟪n, e⟫ ≥ s₀: the deficit is at least K ℓ⁻³ for all such n and all ℓ ≤ ℓ0.
This is the lower half of the Theorem 3 rate on every direction set bounded away from tangency.
The same holds for the timelike plane ⟪ν, x⟫ = c (`thm3_time_lower_uniform`): the S035 construction
(`thm2_rate_timelike_oblique`) depends on n only through κ = ⟪n, ν⟫, monotonically in κ², so one pair
(K, ℓ0) gives the deficit ≥ K ℓ⁻⁴ for every n with |⟪n, ν⟫| ≥ κ₀ > 0.
The paper's sharper form, with the explicit factor (1 + s/ℓ)² (null) or (1 + |n_y|/ℓ)² (timelike)
that stays valid as the direction approaches tangency at the scale ℓ, is not proved here.
-/
import FNE.PaperIIRatesNull
import FNE.PaperIIRates

open MeasureTheory Filter Topology Real ComplexConjugate ProbabilityTheory
open scoped InnerProductSpace RealInnerProductSpace NNReal

noncomputable section

set_option linter.unusedSectionVars false

namespace FNE.PaperIIKernel

section NullUniform

variable (F0 : Measure (ℝ × V3)) [IsProbabilityMeasure F0] (m : ℝ)

/-- **Paper II (2.5) Theorem 3, null plane, lower half on directions away from tangency.** One
pair (K, ℓ0) serves every null direction (1, n) with 1 - ⟪n, e⟫ ≥ s: the deficit is ≥ K ℓ⁻³. -/
theorem thm3_null_lower_uniform (hm : 0 < m) (e : V3) (he : ‖e‖ = 1) (c : ℝ)
    (hF0 : ∀ᵐ x ∂F0, x.1 = ⟪e, x.2⟫ + c) {s : ℝ} (hs0 : 0 < s) :
    ∃ K > 0, ∃ ℓ0 > 0, ∀ n : V3, ‖n‖ = 1 → s ≤ 1 - ⟪n, e⟫ → ∀ ℓ : ℝ, 0 < ℓ → ℓ ≤ ℓ0 →
      ∃ (σ : Type) (_ : Fintype σ) (_ : DecidableEq σ) (ψ : σ → V3 → ℂ),
        (∀ s, Continuous (ψ s) ∧ HasCompactSupport (ψ s)) ∧
        (∀ s t, ∫ p, conj (ψ s p) * ψ t p = if s = t then 1 else 0) ∧
        ∃ (X : Type) (_ : Fintype X) (_ : DecidableEq X)
          (S : FNE.CAR.CARSystem ((Empty ⊕ σ) ⊕ (Empty ⊕ Empty)) (Matrix X X ℂ))
          (ρ : FNE.CAR.State (Matrix X X ℂ)),
          S.HasCharge ρ (Fintype.card σ) ∧
          (ρ.ω (S.stress (Amat (widen F0 (1, -e) ℓ) m n (Sum.elim Empty.elim ψ))
              (Amat (widen F0 (1, -e) ℓ) m n
                (Sum.elim Empty.elim Empty.elim : Empty ⊕ Empty → V3 → ℂ))
              (Bmat (widen F0 (1, -e) ℓ) m n (Sum.elim Empty.elim ψ)
                (Sum.elim Empty.elim Empty.elim : Empty ⊕ Empty → V3 → ℂ)))).re
            ≤ -(K / ℓ ^ 3) := by
  have hη : 0 < s ^ 3 / 144000 := by positivity
  -- uniform modulus for all widths ℓ ≤ 1
  obtain ⟨r0, hr0, hr0H⟩ : ∃ r > 0, ∀ D : ℝ × V3, ‖D‖ < r → Hmod F0 D < s ^ 3 / 144000 / 2 := by
    obtain ⟨r, hr, h⟩ := Metric.continuous_iff.1 (continuous_Hmod F0) 0 (s ^ 3 / 144000 / 2)
      (by positivity)
    refine ⟨r, hr, fun D hD => ?_⟩
    have h' := h D (by rwa [dist_zero_right])
    rw [Real.dist_eq, Hmod_zero, sub_zero] at h'
    exact (le_abs_self _).trans_lt h'
  obtain ⟨r, hrd⟩ : ∃ r : ℝ, r = min r0 (s ^ 3 / 144000 / 4) := ⟨_, rfl⟩
  have hr : 0 < r := by rw [hrd]; exact lt_min hr0 (by positivity)
  have hrH : ∀ ℓ : ℝ, 0 < ℓ → ℓ ≤ 1 → ∀ D : ℝ × V3, ‖D‖ < r →
      Hmod (widen F0 (1, -e) ℓ) D < s ^ 3 / 144000 := by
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
    have h4 : ‖D‖ < s ^ 3 / 144000 / 4 := lt_of_lt_of_le hD (by rw [hrd]; exact min_le_right _ _)
    have h5 : ℓ * |mink D (1, -e)| ≤ |mink D (1, -e)| := by
      have := abs_nonneg (mink D (1, -e)); nlinarith
    linarith
  obtain ⟨δ, hδd⟩ : ∃ δ : ℝ, δ = min (r / 4) (1 / 4) := ⟨_, rfl⟩
  have hδ : 0 < δ := by rw [hδd]; exact lt_min (by positivity) (by norm_num)
  have hδr : 2 * δ < r := by
    have : δ ≤ r / 4 := by rw [hδd]; exact min_le_left _ _
    linarith
  have hδq : δ ≤ 1 / 4 := by rw [hδd]; exact min_le_right _ _
  -- the sheet spacing α0
  obtain ⟨α0, hα0d⟩ : ∃ α0 : ℝ, α0 = min (r0 / 16) (1 / 64) := ⟨_, rfl⟩
  have hα0 : 0 < α0 := by rw [hα0d]; exact lt_min (by positivity) (by norm_num)
  have hα64 : α0 ≤ 1 / 64 := by rw [hα0d]; exact min_le_right _ _
  have hα16 : 16 * α0 ≤ r0 := by
    have : α0 ≤ r0 / 16 := by rw [hα0d]; exact min_le_left _ _
    linarith
  -- thresholds
  obtain ⟨B, hBd⟩ : ∃ B : ℝ, B = max m (max (8 / s) (max (2534400 * δ / s ^ 4) 1)) := ⟨_, rfl⟩
  have hBm : m ≤ B := by rw [hBd]; exact le_max_left _ _
  have hB8 : 8 / s ≤ B := by rw [hBd]; exact (le_max_left _ _).trans (le_max_right _ _)
  have hBδ : 2534400 * δ / s ^ 4 ≤ B := by
    rw [hBd]; exact ((le_max_left _ _).trans (le_max_right _ _)).trans (le_max_right _ _)
  have hB1 : 1 ≤ B := by
    rw [hBd]; exact ((le_max_right _ _).trans (le_max_right _ _)).trans (le_max_right _ _)
  obtain ⟨A0, hA0d⟩ : ∃ A0 : ℝ, A0 = 2 * α0 * Real.sqrt (s ^ 3 / 144000) / 3 := ⟨_, rfl⟩
  have hA0 : 0 < A0 := by rw [hA0d]; have := Real.sqrt_pos.2 hη; positivity
  obtain ⟨κ1, hκ1d⟩ : ∃ κ1 : ℝ, κ1 = (∫ p, tent δ p) * (∫ p, tent δ p) / (∫ p, tent δ p ^ 2)
      * (s ^ 4 / (7400 * (2 * (2 * π) ^ 3))) := ⟨_, rfl⟩
  have hκ1 : 0 < κ1 := by
    rw [hκ1d]; have := integral_tent_pos hδ; have := integral_tent_sq_pos hδ; positivity
  refine ⟨κ1 * A0 ^ 3 / 64, by positivity, min 1 (A0 / (4 * (B + 1) ^ 2)),
    lt_min one_pos (by positivity), ?_⟩
  intro n hn hsn ℓ hℓ hℓ0
  obtain ⟨s', hsd'⟩ : ∃ s' : ℝ, s' = 1 - ⟪n, e⟫ := ⟨_, rfl⟩
  have hss : s ≤ s' := by rw [hsd']; exact hsn
  have hs'0 : 0 < s' := lt_of_lt_of_le hs0 hss
  have hpow3 : s ^ 3 / 144000 ≤ s' ^ 3 / 144000 := by
    have := pow_le_pow_left₀ hs0.le hss 3; linarith
  have hpow4 : 2534400 * δ / s' ^ 4 ≤ 2534400 * δ / s ^ 4 :=
    div_le_div_of_nonneg_left (by positivity) (by positivity) (pow_le_pow_left₀ hs0.le hss 4)
  -- frame
  obtain ⟨w, hw, hwe, hnw⟩ := exists_perp e n
  obtain ⟨w2, hw2, hw2e, hww2⟩ := exists_perp e w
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
  have hsT : 8 ≤ s * T := by
    have := (div_le_iff₀ hs0).1 (hB8.trans hTB); linarith
  have hδT : 2534400 * δ / s ^ 4 ≤ T := hBδ.trans hTB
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
      (omean (widen F0 (1, -e) ℓ) m n (orb δ ![cL w w2 e m ((T : ℝ) + ((t.1 : ℕ) : ℝ))
          ((t.2.1 : ℕ) : ℝ) (Av (T * T + (t.2.2 : ℕ))), cL w w2 e m ((T : ℝ) + ((t.1 : ℕ) : ℝ))
          ((t.2.1 : ℕ) : ℝ) (Av (2 * (T * T + (t.2.2 : ℕ))))] v)).re
        ≤ -(κ1 * (T : ℝ) ^ 2) * ∫ p, ‖orb δ ![cL w w2 e m ((T : ℝ) + ((t.1 : ℕ) : ℝ))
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
    obtain ⟨β, hβd⟩ : ∃ β : ℝ, β = (m ^ 2 + x ^ 2 + y ^ 2) / (4 * a) := ⟨_, rfl⟩
    have h4 : 4 * a * β = m ^ 2 + x ^ 2 + y ^ 2 := by rw [hβd]; field_simp
    have hβ0 : 0 ≤ β := by rw [hβd]; positivity
    have hx1 : (T : ℝ) ≤ x := by rw [hxd]; linarith
    have hx2 : x ≤ 2 * T := by rw [hxd]; linarith
    have hy0 : 0 ≤ y := by rw [hyd]; exact hj0
    have hy1 : y ≤ T := by rw [hyd]; exact hj
    -- β between 8 T² and 3 T²/(2 α0)
    have hTT : (T : ℝ) ^ 2 ≤ x ^ 2 := by
      have := mul_le_mul hx1 hx1 hTpos.le (by linarith); nlinarith only [this]
    have hβlo : 8 * (T : ℝ) ^ 2 ≤ β := by
      have h0 := mul_le_mul_of_nonneg_right ha2 hβ0
      have h1 : (T : ℝ) ^ 2 ≤ 8 * α0 * β := by
        nlinarith only [h4, h0, sq_nonneg m, sq_nonneg y, hTT]
      have h2 := mul_le_mul_of_nonneg_right hα64 hβ0
      linarith only [h1, h2]
    have hβhi : β * (4 * α0) ≤ 6 * (T : ℝ) ^ 2 := by
      have h0 := mul_le_mul_of_nonneg_right ha1 hβ0
      have hm2 := mul_le_mul hmT hmT hm.le hTpos.le
      have hx2' := mul_le_mul hx2 hx2 (by linarith) (by linarith)
      have hy2 := mul_le_mul hy1 hy1 hy0 hTpos.le
      nlinarith only [h4, h0, hm2, hx2', hy2]
    have hT2T : (T : ℝ) ≤ (T : ℝ) ^ 2 := by nlinarith only [hT1]
    have hβT : (T : ℝ) ≤ β := by linarith only [hβlo, hT2T]
    have hsβ : 64 * (T : ℝ) ≤ s * β := by
      have h0 := mul_le_mul_of_nonneg_left hβlo hs0.le
      nlinarith only [h0, hsT, hTpos]
    -- the conditions of pair_null
    have ha64 : a ≤ s * β / 64 := by linarith only [hsβ, ha2, hα64, hT1]
    have hy : |y| ≤ s * β / 32 := by rw [abs_of_nonneg hy0]; linarith only [hsβ, hy1, hTpos]
    have hH0 : Hmod F0 ((0 : ℝ), (2 * a) • e) < s ^ 3 / 144000 / 2 := by
      apply hr0H
      have : ‖((0 : ℝ), (2 * a) • e)‖ = 2 * a := by
        rw [Prod.norm_def]
        simp [norm_smul, he, abs_of_pos ha]
        exact ha.le
      rw [this]; linarith only [ha2, hα16, hα0]
    have hℓβ : ℓ ^ 2 * β ^ 2 ≤ s ^ 3 / 144000 := by
      have hsq := Real.sqrt_nonneg (s ^ 3 / 144000)
      have h1 : ℓ * β * (4 * α0) ≤ Real.sqrt (s ^ 3 / 144000) * (4 * α0) := by
        have h5 : ℓ * (β * (4 * α0)) ≤ ℓ * (6 * (T : ℝ) ^ 2) :=
          mul_le_mul_of_nonneg_left hβhi hℓ.le
        have h6 : (T : ℝ) ^ 2 * ℓ ≤ 2 * α0 * Real.sqrt (s ^ 3 / 144000) / 3 := by
          rw [← hA0d]; exact hT2A
        nlinarith only [h5, h6]
      have h2 : ℓ * β ≤ Real.sqrt (s ^ 3 / 144000) :=
        le_of_mul_le_mul_right h1 (by positivity)
      have h3 := pow_le_pow_left₀ (by positivity) h2 2
      rw [Real.sq_sqrt hη.le] at h3
      nlinarith only [h3]
    have hβδ : 2534400 * δ / s ^ 4 ≤ 7 * β / 8 := by linarith only [hδT, hβlo, hT2T, hTpos]
    have hβsep : 4 * δ ≤ β := by linarith only [hδq, hβT, hT1]
    have hsβ' : s * β ≤ s' * β := mul_le_mul_of_nonneg_right hss hβ0
    have ha64' : a ≤ s' * β / 64 := by linarith only [ha64, hsβ']
    have hy' : |y| ≤ s' * β / 32 := by linarith only [hy, hsβ']
    have hH0' : Hmod F0 ((0 : ℝ), (2 * a) • e) < s' ^ 3 / 144000 / 2 := by
      linarith only [hH0, hpow3]
    have hℓβ' : ℓ ^ 2 * β ^ 2 ≤ s' ^ 3 / 144000 := hℓβ.trans hpow3
    have hrH' : ∀ D : ℝ × V3, ‖D‖ < r → Hmod (widen F0 (1, -e) ℓ) D < s' ^ 3 / 144000 :=
      fun D hD => (hrHℓ D hD).trans_le hpow3
    have hβδ' : 2534400 * δ / s' ^ 4 ≤ 7 * β / 8 := hpow4.trans hβδ
    have h := pair_null F0 m hw hw2 he hww2 hwe hw2e hm hn hnw c hF0 hsd' hs'0 hβd ha ha64' hy'
      hH0' hℓβ' hδ hrH' hδr hβδ' hβsep
    obtain ⟨v, hv1, hv2⟩ := h
    refine ⟨v, hv1, hv2.trans ?_⟩
    have hκ' : κ1 ≤ (∫ p, tent δ p) * (∫ p, tent δ p) / (∫ p, tent δ p ^ 2)
        * (s' ^ 4 / (7400 * (2 * (2 * π) ^ 3))) := by
      rw [hκ1d]
      have := integral_tent_pos hδ; have := integral_tent_sq_pos hδ
      have h4 := pow_le_pow_left₀ hs0.le hss 4
      gcongr
    have hb : κ1 * (T : ℝ) ^ 2 ≤ (∫ p, tent δ p) * (∫ p, tent δ p) / (∫ p, tent δ p ^ 2)
        * (s' ^ 4 / (7400 * (2 * (2 * π) ^ 3))) * (7 * β / 8) :=
      (mul_le_mul_of_nonneg_left (by linarith only [hβlo, hT2]) hκ1.le).trans
        (mul_le_mul_of_nonneg_right hκ' (by linarith only [hβ0]))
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
    slater_pack (widen F0 (1, -e) ℓ) m n φ
      (fun t => by rw [hφ]; exact ⟨continuous_orb _ _ _, hasCompactSupport_orb _ _ _⟩)
      (fun t => by rw [hφ]; exact (hv t).1) (fun _ => κ1 * (T : ℝ) ^ 2)
      (fun t => by rw [hφ]; exact (hv t).2) hdisj
  refine ⟨Fin T × Fin T × Fin (T * T), inferInstance, inferInstance, ψ, hψc, hψo, X, h1, h2, S,
    ρ, hq, hmean.trans ?_⟩
  rw [Finset.sum_const, Finset.card_univ, Fintype.card_prod, Fintype.card_prod, Fintype.card_fin,
    Fintype.card_fin, nsmul_eq_mul, neg_le_neg_iff]
  push_cast
  have hT6 : (A0 / (4 * ℓ)) ^ 3 ≤ ((T : ℝ) ^ 2) ^ 3 := pow_le_pow_left₀ (by positivity) hT2q 3
  calc κ1 * A0 ^ 3 / 64 / ℓ ^ 3 = κ1 * (A0 / (4 * ℓ)) ^ 3 := by field_simp; ring
    _ ≤ κ1 * ((T : ℝ) ^ 2) ^ 3 := mul_le_mul_of_nonneg_left hT6 hκ1.le
    _ = (T : ℝ) * ((T : ℝ) * ((T : ℝ) * T)) * (κ1 * (T : ℝ) ^ 2) := by ring


end NullUniform

section TimeUniform

variable (F0 : Measure (ℝ × V3)) [IsProbabilityMeasure F0] (m : ℝ)

/-- **Paper II (2.5) Theorem 3, timelike plane, lower half on directions away from tangency.** One
pair (K, ℓ0) serves every null direction (1, n) with |⟪n, ν⟫| ≥ κ: the deficit is ≥ K ℓ⁻⁴. -/
theorem thm3_time_lower_uniform (hm : 0 < m) (ν : V3) (hν : ‖ν‖ = 1) (c : ℝ)
    (hF0 : ∀ᵐ x ∂F0, ⟪ν, x.2⟫ = c) {κ : ℝ} (hκpos : 0 < κ) :
    ∃ K > 0, ∃ ℓ0 > 0, ∀ n : V3, ‖n‖ = 1 → κ ≤ |⟪n, ν⟫| → ∀ ℓ : ℝ, 0 < ℓ → ℓ ≤ ℓ0 →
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
            ≤ -(K / ℓ ^ 4) := by
  have hκ2 : 0 < κ ^ 2 := by positivity
  have hκa : 0 < |κ| := abs_pos.2 hκpos.ne'
  have hκsq : |κ| ^ 2 = κ ^ 2 := sq_abs κ
  obtain ⟨η, hηd⟩ : ∃ η : ℝ, η = κ ^ 2 / 8388608 := ⟨_, rfl⟩
  have hη : 0 < η := by rw [hηd]; positivity
  -- uniform modulus for all widths ℓ ≤ 1
  obtain ⟨r0, hr0, hr0H⟩ : ∃ r > 0, ∀ D : ℝ × V3, ‖D‖ < r → Hmod F0 D < η / 2 := by
    obtain ⟨r, hr, h⟩ := Metric.continuous_iff.1 (continuous_Hmod F0) 0 (η / 2) (by positivity)
    refine ⟨r, hr, fun D hD => ?_⟩
    have h' := h D (by rwa [dist_zero_right])
    rw [Real.dist_eq, Hmod_zero, sub_zero] at h'
    exact (le_abs_self _).trans_lt h'
  obtain ⟨r, hrd⟩ : ∃ r : ℝ, r = min r0 (η / 2) := ⟨_, rfl⟩
  have hr : 0 < r := by rw [hrd]; exact lt_min hr0 (by positivity)
  have hrH : ∀ ℓ : ℝ, 0 < ℓ → ℓ ≤ 1 → ∀ D : ℝ × V3, ‖D‖ < r → Hmod (widen F0 (0, ν) ℓ) D < η := by
    intro ℓ hℓ hℓ1 D hD
    have h1 := Hmod_widen_le F0 (0, ν) hℓ D
    have h2 := hr0H D (lt_of_lt_of_le hD (by rw [hrd]; exact min_le_left _ _))
    have h3 : |mink D (0, ν)| ≤ ‖D‖ := by
      unfold mink
      simp only [mul_zero, zero_sub, abs_neg]
      have := abs_real_inner_le_norm D.2 ν
      rw [hν, mul_one] at this
      exact this.trans (norm_snd_le D)
    have h4 : ‖D‖ < η / 2 := lt_of_lt_of_le hD (by rw [hrd]; exact min_le_right _ _)
    have h5 : ℓ * |mink D (0, ν)| ≤ |mink D (0, ν)| := by
      have := abs_nonneg (mink D (0, ν)); nlinarith
    linarith
  obtain ⟨δ, hδd⟩ : ∃ δ : ℝ, δ = min (r / 4) (1 / 4) := ⟨_, rfl⟩
  have hδ : 0 < δ := by rw [hδd]; exact lt_min (by positivity) (by norm_num)
  have hδr : 2 * δ < r := by
    have : δ ≤ r / 4 := by rw [hδd]; exact min_le_left _ _
    linarith
  have hδq : δ ≤ 1 / 4 := by rw [hδd]; exact min_le_right _ _
  -- thresholds
  obtain ⟨B, hBd⟩ : ∃ B : ℝ, B = max m (max 1 (142606336 * δ / (2 * κ ^ 2))) := ⟨_, rfl⟩
  have hBm : m ≤ B := by rw [hBd]; exact le_max_left _ _
  have hB1 : 1 ≤ B := by rw [hBd]; exact (le_max_left _ _).trans (le_max_right _ _)
  have hBδ : 142606336 * δ / (2 * κ ^ 2) ≤ B := by
    rw [hBd]; exact (le_max_right _ _).trans (le_max_right _ _)
  obtain ⟨κ', hκ'd⟩ : ∃ κ' : ℝ, κ' = (∫ p, tent δ p) * (∫ p, tent δ p) / (∫ p, tent δ p ^ 2)
      * (κ ^ 2 / (262144 * (2 * (2 * π) ^ 3))) := ⟨_, rfl⟩
  have hκ' : 0 < κ' := by
    rw [hκ'd]; have := integral_tent_pos hδ; have := integral_tent_sq_pos hδ; positivity
  refine ⟨2 * κ' * (|κ| / 44) ^ 4, by positivity, min 1 (|κ| / (44 * (B + 1))),
    lt_min one_pos (by positivity), ?_⟩
  intro n hn hnκ ℓ hℓ hℓ0
  have hk2 : κ ^ 2 ≤ ⟪n, ν⟫ ^ 2 := by
    have h := pow_le_pow_left₀ hκpos.le hnκ 2
    rwa [sq_abs] at h
  -- frame
  obtain ⟨z, hz, hzν, hnz⟩ := exists_perp ν n
  obtain ⟨w, hw, hwν, hzw⟩ := exists_perp ν z
  have hℓ1 : ℓ ≤ 1 := hℓ0.trans (min_le_left _ _)
  have hℓB : ℓ ≤ |κ| / (44 * (B + 1)) := hℓ0.trans (min_le_right _ _)
  -- the lattice size
  obtain ⟨T, hTd⟩ : ∃ T : ℕ, T = ⌊|κ| / (22 * ℓ)⌋₊ := ⟨_, rfl⟩
  have hTle : (T : ℝ) ≤ |κ| / (22 * ℓ) := by rw [hTd]; exact Nat.floor_le (by positivity)
  have hTge : |κ| / (22 * ℓ) - 1 ≤ T := by
    rw [hTd]; have := Nat.lt_floor_add_one (|κ| / (22 * ℓ)); linarith
  have hBℓ : 44 * (B + 1) * ℓ ≤ |κ| := by
    have := (le_div_iff₀ (by positivity : (0 : ℝ) < 44 * (B + 1))).1 hℓB; linarith
  have hT2 : |κ| / (22 * ℓ) ≥ 2 * (B + 1) := by
    rw [ge_iff_le, le_div_iff₀ (by positivity)]; linarith
  have hTB : B ≤ T := by linarith
  have hT44 : |κ| / (44 * ℓ) ≤ T := by
    have : |κ| / (22 * ℓ) = 2 * (|κ| / (44 * ℓ)) := by field_simp; ring
    have h2 : 1 ≤ |κ| / (44 * ℓ) := by
      rw [le_div_iff₀ (by positivity)]; nlinarith
    linarith
  have hT1 : (1 : ℝ) ≤ T := hB1.trans hTB
  have hTpos : (0 : ℝ) < T := by linarith
  have hmT : m ≤ T := hBm.trans hTB
  have hℓT : 480 * (T : ℝ) ^ 2 * ℓ ^ 2 ≤ κ ^ 2 := by
    have h1 : (T : ℝ) * (22 * ℓ) ≤ |κ| := by
      have := (le_div_iff₀ (by positivity : (0 : ℝ) < 22 * ℓ)).1 hTle; linarith
    have h2 : ((T : ℝ) * (22 * ℓ)) ^ 2 ≤ |κ| ^ 2 := pow_le_pow_left₀ (by positivity) h1 2
    rw [hκsq] at h2; nlinarith [sq_nonneg ((T : ℝ) * ℓ)]
  have hδT : 142606336 * δ ≤ 2 * (T : ℝ) * κ ^ 2 := by
    have := (div_le_iff₀ (by positivity : (0 : ℝ) < 2 * κ ^ 2)).1 (hBδ.trans hTB); linarith
  have hδT' : δ ≤ T := by linarith
  have hrHℓ := hrH ℓ hℓ hℓ1
  have hη' : η ≤ ⟪n, ν⟫ ^ 2 / 8388608 := by rw [hηd]; linarith only [hk2]
  have hκ2' : 0 < ⟪n, ν⟫ ^ 2 := lt_of_lt_of_le hκ2 hk2
  have hℓT' : 480 * (T : ℝ) ^ 2 * ℓ ^ 2 ≤ ⟪n, ν⟫ ^ 2 := hℓT.trans hk2
  have hδT2 : 142606336 * δ ≤ 2 * (T : ℝ) * ⟪n, ν⟫ ^ 2 := by
    have := mul_le_mul_of_nonneg_left hk2 (by positivity : (0 : ℝ) ≤ 2 * T); linarith only [this, hδT]
  -- the pairs
  have hpair : ∀ s : Fin T × Fin T × Fin T, ∃ v : Fin 2 → ℂ,
      0 < ∫ p, ‖orb δ ![cR z w ν (2 * T + (s.1 : ℕ)) (s.2.1 : ℕ) (T + (s.2.2 : ℕ)),
        cR z w ν (2 * T + (s.1 : ℕ)) (s.2.1 : ℕ) (-(T + (s.2.2 : ℕ)))] v p‖ ^ 2 ∧
      (omean (widen F0 (0, ν) ℓ) m n (orb δ ![cR z w ν (2 * T + (s.1 : ℕ)) (s.2.1 : ℕ)
        (T + (s.2.2 : ℕ)), cR z w ν (2 * T + (s.1 : ℕ)) (s.2.1 : ℕ) (-(T + (s.2.2 : ℕ)))] v)).re
        ≤ -(κ' * (2 * T)) * ∫ p, ‖orb δ ![cR z w ν (2 * T + (s.1 : ℕ)) (s.2.1 : ℕ)
          (T + (s.2.2 : ℕ)), cR z w ν (2 * T + (s.1 : ℕ)) (s.2.1 : ℕ) (-(T + (s.2.2 : ℕ)))] v p‖ ^ 2 := by
    intro s
    have hi : ((s.1 : ℕ) : ℝ) ≤ T := by exact_mod_cast s.1.isLt.le
    have hj : ((s.2.1 : ℕ) : ℝ) ≤ T := by exact_mod_cast s.2.1.isLt.le
    have hk : ((s.2.2 : ℕ) : ℝ) ≤ T := by exact_mod_cast s.2.2.isLt.le
    have hi0 : (0 : ℝ) ≤ ((s.1 : ℕ) : ℝ) := Nat.cast_nonneg _
    have hj0 : (0 : ℝ) ≤ ((s.2.1 : ℕ) : ℝ) := Nat.cast_nonneg _
    have hk0 : (0 : ℝ) ≤ ((s.2.2 : ℕ) : ℝ) := Nat.cast_nonneg _
    have h := pair_rate hz hw hν hzw hzν hwν F0 m hm hn hnz c hF0 (T := T)
      (a := 2 * T + (s.1 : ℕ)) (b := (s.2.1 : ℕ)) (Y := T + (s.2.2 : ℕ))
      (by linarith) (by linarith) hj0 hj (by linarith) (by linarith) hmT hℓT' hκ2' hδ hrHℓ hη'
      hδr hδT2 hδT'
    obtain ⟨v, hv1, hv2⟩ := h
    refine ⟨v, hv1, hv2.trans ?_⟩
    have hκ'' : κ' ≤ (∫ p, tent δ p) * (∫ p, tent δ p) / (∫ p, tent δ p ^ 2)
        * (⟪n, ν⟫ ^ 2 / (262144 * (2 * (2 * π) ^ 3))) := by
      rw [hκ'd]
      have := integral_tent_pos hδ; have := integral_tent_sq_pos hδ
      gcongr
    have hb := mul_le_mul_of_nonneg_right hκ'' (by positivity : (0 : ℝ) ≤ 2 * T)
    have := mul_le_mul_of_nonneg_right hb hv1.le
    linarith only [this]
  choose v hv using hpair
  obtain ⟨φ, hφ⟩ : ∃ φ : Fin T × Fin T × Fin T → V3 → ℂ,
      φ = fun s => orb δ ![cR z w ν (2 * T + (s.1 : ℕ)) (s.2.1 : ℕ) (T + (s.2.2 : ℕ)),
        cR z w ν (2 * T + (s.1 : ℕ)) (s.2.1 : ℕ) (-(T + (s.2.2 : ℕ)))] (v s) := ⟨_, rfl⟩
  have hdisj : ∀ s t p, s ≠ t → φ s p = 0 ∨ φ t p = 0 := by
    intro s t p hst
    by_contra hcon
    rw [not_or] at hcon
    have hne : ((s.1 : ℕ), (s.2.1 : ℕ), (s.2.2 : ℕ)) ≠ ((t.1 : ℕ), (t.2.1 : ℕ), (t.2.2 : ℕ)) := by
      intro he
      simp only [Prod.mk.injEq] at he
      exact hst (Prod.ext (Fin.ext he.1) (Prod.ext (Fin.ext he.2.1) (Fin.ext he.2.2)))
    have hs := hcon.1; have ht := hcon.2
    rw [hφ] at hs ht
    obtain ⟨e, he⟩ : ∃ e : Fin 2, ‖p - cR z w ν (2 * T + (s.1 : ℕ)) (s.2.1 : ℕ)
        ((![T + ((s.2.2 : ℕ) : ℝ), -(T + ((s.2.2 : ℕ) : ℝ))] : Fin 2 → ℝ) e)‖ < δ := by
      rcases orb_ne_zero hs with h | h
      · exact ⟨0, by simpa using h⟩
      · exact ⟨1, by simpa using h⟩
    obtain ⟨e', he'⟩ : ∃ e' : Fin 2, ‖p - cR z w ν (2 * T + (t.1 : ℕ)) (t.2.1 : ℕ)
        ((![T + ((t.2.2 : ℕ) : ℝ), -(T + ((t.2.2 : ℕ) : ℝ))] : Fin 2 → ℝ) e')‖ < δ := by
      rcases orb_ne_zero ht with h | h
      · exact ⟨0, by simpa using h⟩
      · exact ⟨1, by simpa using h⟩
    obtain ⟨u, hu, hsep⟩ := sep_cR hz hw hν hzw hzν hwν hT1 hne e e'
    exact far_apart hu hsep hδq he he'
  obtain ⟨ψ, hψc, hψo, X, h1, h2, S, ρ, hq, hmean⟩ :=
    slater_pack (widen F0 (0, ν) ℓ) m n φ
      (fun s => by rw [hφ]; exact ⟨continuous_orb _ _ _, hasCompactSupport_orb _ _ _⟩)
      (fun s => by rw [hφ]; exact (hv s).1) (fun _ => κ' * (2 * T))
      (fun s => by rw [hφ]; exact (hv s).2) hdisj
  refine ⟨Fin T × Fin T × Fin T, inferInstance, inferInstance, ψ, hψc, hψo, X, h1, h2, S, ρ, hq,
    hmean.trans ?_⟩
  rw [Finset.sum_const, Finset.card_univ, Fintype.card_prod, Fintype.card_prod, Fintype.card_fin,
    nsmul_eq_mul, neg_le_neg_iff]
  push_cast
  have hT4 : (|κ| / 44) ^ 4 / ℓ ^ 4 ≤ (T : ℝ) ^ 4 := by
    rw [← div_pow, show |κ| / 44 / ℓ = |κ| / (44 * ℓ) by field_simp]
    exact pow_le_pow_left₀ (by positivity) hT44 4
  calc 2 * κ' * (|κ| / 44) ^ 4 / ℓ ^ 4 = 2 * κ' * ((|κ| / 44) ^ 4 / ℓ ^ 4) := by ring
    _ ≤ 2 * κ' * (T : ℝ) ^ 4 := mul_le_mul_of_nonneg_left hT4 (by positivity)
    _ = (T : ℝ) * (T * T) * (κ' * (2 * T)) := by ring

end TimeUniform

end FNE.PaperIIKernel
