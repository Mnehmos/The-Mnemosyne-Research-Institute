import FNE.PaperIIRates
import FNE.PaperIIThm2Space

/-!
# Paper II (draft 2.5), Theorem 2 rates: spacelike plane, positive width

A sampler carried by a time slice, widened by a Gaussian of width ℓ in time. Many independent
electron–positron pairs at momenta ±p with |p| ≲ 1/ℓ, each in a slight superposition of vacuum and
pair, give a stress mean ≤ -K/ℓ⁴.
-/

open MeasureTheory Matrix Real ProbabilityTheory NNReal
open scoped InnerProductSpace RealInnerProductSpace ComplexConjugate ComplexOrder

noncomputable section

set_option linter.unusedSectionVars false
set_option linter.mathlibStandardSet false

namespace FNE.PaperIIKernel

section Ground

/-- Ky Fan type bound: for an orthonormal family, -tr M₋ ≤ Σ Re vⱼ†Mvⱼ. -/
lemma neg_trace_le_sum {ι σ : Type*} [Fintype ι] [DecidableEq ι] [Fintype σ] [DecidableEq σ]
    {M : Matrix ι ι ℂ} (hM : M.IsHermitian) (v : σ → ι → ℂ)
    (hv : ∀ j k, star (v j) ⬝ᵥ v k = if j = k then 1 else 0) :
    -(M⁻).trace.re ≤ ∑ j, (star (v j) ⬝ᵥ (M *ᵥ v j)).re := by
  set Z := ∑ j, vecMulVec (v j) (star (v j)) with hZdef
  have hZ : Z.PosSemidef := by
    rw [hZdef]
    exact Matrix.posSemidef_sum _ fun j _ => posSemidef_vecMulVec_self_star (v j)
  have hZZ : Z * Z = Z := by
    rw [hZdef, Finset.sum_mul]
    refine Finset.sum_congr rfl fun j _ => ?_
    rw [Finset.mul_sum]
    simp only [vecMulVec_mul_vecMulVec, hv, ite_smul, one_smul, zero_smul]
    rw [Finset.sum_eq_single j]
    · simp
    · intro k _ hk; simp [Ne.symm hk]
    · simp
  have hZh : Zᴴ = Z := by
    rw [hZdef, conjTranspose_sum]
    refine Finset.sum_congr rfl fun j _ => ?_
    rw [conjTranspose_vecMulVec, star_star]
  have h1 : (1 - Z) = (1 - Z)ᴴ * (1 - Z) := by
    rw [conjTranspose_sub, conjTranspose_one, hZh, Matrix.sub_mul, Matrix.mul_sub,
      Matrix.mul_sub, Matrix.one_mul, Matrix.mul_one, Matrix.one_mul, hZZ]
    abel
  have hZ1 : (1 - Z).PosSemidef := by rw [h1]; exact posSemidef_conjTranspose_mul_self _
  have h := FNE.CAR.CARSystem.trace_step_one hM hZ hZ1
  have e : (M * Z).trace = ∑ j, star (v j) ⬝ᵥ (M *ᵥ v j) := by
    rw [hZdef, Finset.mul_sum, trace_sum]
    refine Finset.sum_congr rfl fun j _ => ?_
    rw [Matrix.trace_mul_comm, vecMulVec_mul, trace_vecMulVec, dotProduct_comm,
      ← dotProduct_mulVec]
  rw [e, Complex.re_sum] at h
  exact h


/-- The two-mode arithmetic of `pair_state`, as a vector choice. -/
lemma pair_vec (a d b : ℂ) {σ β : ℝ} (hσ : 0 < σ) (hβ : 0 < β) (hs : a.re + d.re ≤ σ)
    (hb : β ≤ ‖b‖) :
    ∃ (x : ℝ) (y : ℂ), (x : ℂ) * x + conj y * y = 1 ∧
      d.re + (conj (x : ℂ) * a * x + conj (x : ℂ) * b * y + conj y * conj b * x
        - conj y * d * y).re ≤ -min (β / 4) (β ^ 2 / (4 * σ)) := by
  set r := ‖b‖ with hr
  have hr0 : 0 < r := lt_of_lt_of_le hβ hb
  obtain ⟨t, ht⟩ : ∃ t : ℝ, t = min (1 / 2) (β ^ 2 / (4 * σ ^ 2)) := ⟨_, rfl⟩
  have ht0 : 0 ≤ t := by rw [ht]; exact le_min (by norm_num) (by positivity)
  have ht2 : t ≤ 1 / 2 := by rw [ht]; exact min_le_left _ _
  have htb : t ≤ β ^ 2 / (4 * σ ^ 2) := by rw [ht]; exact min_le_right _ _
  set x : ℝ := √t with hx
  set w : ℝ := √(1 - t) with hw
  have hx2 : x ^ 2 = t := Real.sq_sqrt ht0
  have hw2 : w ^ 2 = 1 - t := Real.sq_sqrt (by linarith)
  have hx0 : 0 ≤ x := Real.sqrt_nonneg _
  have hw0 : 0 ≤ w := Real.sqrt_nonneg _
  set y : ℂ := -((w / r : ℝ) : ℂ) * conj b with hy
  have hbb : conj b * b = ((r ^ 2 : ℝ) : ℂ) := by
    rw [hr, Complex.conj_mul', Complex.ofReal_pow]
  refine ⟨x, y, ?_, ?_⟩
  · rw [hy, map_mul, map_neg, Complex.conj_ofReal, Complex.conj_conj]
    have e : ((x : ℂ)) * x + -((w / r : ℝ) : ℂ) * b * (-((w / r : ℝ) : ℂ) * conj b)
        = ((x ^ 2 + w ^ 2 / r ^ 2 * r ^ 2 : ℝ) : ℂ) := by
      rw [show -((w / r : ℝ) : ℂ) * b * (-((w / r : ℝ) : ℂ) * conj b)
        = ((w / r : ℝ) : ℂ) ^ 2 * (conj b * b) by ring, hbb]
      push_cast; ring
    rw [e, div_mul_cancel₀ _ (by positivity), hx2, hw2]
    norm_num
  have hval : (conj (x : ℂ) * a * x + conj (x : ℂ) * b * y + conj y * conj b * x
      - conj y * d * y).re = t * a.re - 2 * (x * w) * r - (1 - t) * d.re := by
    have e1 : conj (x : ℂ) * a * x = ((x ^ 2 : ℝ) : ℂ) * a := by
      rw [Complex.conj_ofReal]; push_cast; ring
    have e2 : conj (x : ℂ) * b * y = -((x * w / r * r ^ 2 : ℝ) : ℂ) := by
      rw [Complex.conj_ofReal, hy,
        show (x : ℂ) * b * (-((w / r : ℝ) : ℂ) * conj b) = -((x : ℂ) * ((w / r : ℝ) : ℂ))
          * (conj b * b) by ring, hbb]
      push_cast; ring
    have e3 : conj y * conj b * x = -((x * w / r * r ^ 2 : ℝ) : ℂ) := by
      rw [hy, map_mul, map_neg, Complex.conj_ofReal, Complex.conj_conj,
        show -((w / r : ℝ) : ℂ) * b * conj b * x = -((x : ℂ) * ((w / r : ℝ) : ℂ))
          * (conj b * b) by ring, hbb]
      push_cast; ring
    have e4 : conj y * d * y = ((w ^ 2 / r ^ 2 * r ^ 2 : ℝ) : ℂ) * d := by
      rw [hy, map_mul, map_neg, Complex.conj_ofReal, Complex.conj_conj,
        show -((w / r : ℝ) : ℂ) * b * d * (-((w / r : ℝ) : ℂ) * conj b)
          = ((w / r : ℝ) : ℂ) ^ 2 * (conj b * b) * d by ring, hbb]
      push_cast; ring
    rw [e1, e2, e3, e4]
    simp only [Complex.sub_re, Complex.add_re, Complex.neg_re, Complex.re_ofReal_mul,
      Complex.ofReal_re]
    rw [hx2, div_mul_cancel₀ _ (by positivity : (r ^ 2 : ℝ) ≠ 0), hw2]
    field_simp
    ring
  rw [hval]
  have hw7 : 7 / 10 ≤ w := by
    rw [hw, show (7 / 10 : ℝ) = √((7 / 10) ^ 2) by rw [Real.sqrt_sq]; norm_num]
    exact Real.sqrt_le_sqrt (by nlinarith)
  have hxs : x * σ ≤ β / 2 := by
    have h2 : x ≤ β / (2 * σ) := by
      rw [hx, show β / (2 * σ) = √((β / (2 * σ)) ^ 2) by rw [Real.sqrt_sq (by positivity)]]
      exact Real.sqrt_le_sqrt (by rw [div_pow]; convert htb using 2; ring)
    calc x * σ ≤ β / (2 * σ) * σ := mul_le_mul_of_nonneg_right h2 hσ.le
      _ = β / 2 := by field_simp
  obtain ⟨μ, hμ⟩ : ∃ μ : ℝ, μ = min (1 / 2) (β / (2 * σ)) := ⟨_, rfl⟩
  have hμ0 : 0 ≤ μ := by rw [hμ]; exact le_min (by norm_num) (by positivity)
  have hμx : μ ≤ x := by
    rw [hx]
    refine Real.le_sqrt_of_sq_le ?_
    rw [ht]
    refine le_min ?_ ?_
    · have : μ ≤ 1 / 2 := by rw [hμ]; exact min_le_left _ _
      nlinarith
    · have : μ ≤ β / (2 * σ) := by rw [hμ]; exact min_le_right _ _
      calc μ ^ 2 ≤ (β / (2 * σ)) ^ 2 := pow_le_pow_left₀ hμ0 this 2
        _ = β ^ 2 / (4 * σ ^ 2) := by field_simp; ring
  have hmin : min (β / 4) (β ^ 2 / (4 * σ)) ≤ μ * β / 2 := by
    rcases min_cases (1 / 2 : ℝ) (β / (2 * σ)) with ⟨h, _⟩ | ⟨h, _⟩
    · rw [hμ, h]
      calc min (β / 4) (β ^ 2 / (4 * σ)) ≤ β / 4 := min_le_left _ _
        _ = 1 / 2 * β / 2 := by ring
    · rw [hμ, h]
      calc min (β / 4) (β ^ 2 / (4 * σ)) ≤ β ^ 2 / (4 * σ) := min_le_right _ _
        _ = β / (2 * σ) * β / 2 := by field_simp; ring
  have k1 : t * (a.re + d.re) ≤ t * σ := mul_le_mul_of_nonneg_left hs ht0
  have k2 : x * w * β ≤ x * w * r := mul_le_mul_of_nonneg_left hb (mul_nonneg hx0 hw0)
  have k3 : t * σ = x * (x * σ) := by rw [← hx2]; ring
  have k4 : x * (x * σ) ≤ x * (β / 2) := mul_le_mul_of_nonneg_left hxs hx0
  have k5 : x * (7 / 10) * β ≤ x * w * β :=
    mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left hw7 hx0) hβ.le
  have k6 : μ * β ≤ x * β := mul_le_mul_of_nonneg_right hμx hβ.le
  have k7 : 0 ≤ x * β := mul_nonneg hx0 hβ.le
  nlinarith

variable {σ : Type*} [Fintype σ] [DecidableEq σ]

lemma quad_single (Ae Ad B : Matrix σ σ ℂ) (j : σ) (x y : ℂ) :
    star (Sum.elim (Pi.single j x) (Pi.single j y) : σ ⊕ σ → ℂ) ⬝ᵥ
      (FNE.CAR.CARSystem.Sblock Ae Ad B *ᵥ Sum.elim (Pi.single j x) (Pi.single j y))
      = conj x * Ae j j * x + conj x * B j j * y + conj y * conj (B j j) * x
        - conj y * Ad j j * y := by
  simp only [dotProduct, mulVec, FNE.CAR.CARSystem.Sblock, Fintype.sum_sum_type, fromBlocks,
    Pi.star_apply, Sum.elim_inl, Sum.elim_inr, of_apply, Pi.single_apply, RCLike.star_def,
    apply_ite (starRingEnd ℂ), map_zero, ite_mul, zero_mul, mul_ite, mul_zero, Finset.sum_ite_eq',
    Finset.mem_univ, ite_true]
  rw [Matrix.neg_apply, Matrix.transpose_apply, Matrix.conjTranspose_apply, RCLike.star_def]
  ring

/-- **Many independent pairs.** Electron modes and positron modes indexed by σ; if every diagonal
pair (j, j) has Aⱼⱼ + Dⱼⱼ ≤ sⱼ and |Bⱼⱼ| ≥ βⱼ > 0, a state of some CAR system has
Re⟨T⟩ ≤ -Σⱼ min(βⱼ/4, βⱼ²/(4sⱼ)). -/
theorem pairs_state (Ae Ad B : Matrix σ σ ℂ) (hAe : Ae.IsHermitian) (hAd : Ad.IsHermitian)
    (s β : σ → ℝ) (hs0 : ∀ j, 0 < s j) (hβ0 : ∀ j, 0 < β j)
    (hs : ∀ j, (Ae j j).re + (Ad j j).re ≤ s j) (hb : ∀ j, β j ≤ ‖B j j‖) :
    ∃ (X : Type) (_ : Fintype X) (_ : DecidableEq X)
      (S : FNE.CAR.CARSystem (σ ⊕ σ) (Matrix X X ℂ)) (ρ : FNE.CAR.State (Matrix X X ℂ)),
      (ρ.ω (S.stress Ae Ad B)).re ≤ -∑ j, min (β j / 4) (β j ^ 2 / (4 * s j)) := by
  obtain ⟨X, h1, h2, S, ρ, hρ⟩ := FNE.CAR.CARSystem.ground_attained Ae Ad B hAe hAd
  refine ⟨X, h1, h2, S, ρ, ?_⟩
  have hpv := fun j => pair_vec (Ae j j) (Ad j j) (B j j) (hs0 j) (hβ0 j) (hs j) (hb j)
  choose x y hxy hq using hpv
  set v : σ → σ ⊕ σ → ℂ := fun j => Sum.elim (Pi.single j (x j : ℂ)) (Pi.single j (y j))
  have hv : ∀ j k, star (v j) ⬝ᵥ v k = if j = k then 1 else 0 := by
    intro j k
    by_cases hjk : j = k
    · subst hjk
      simp only [v, ite_true]
      rw [← hxy j]
      simp [dotProduct, Fintype.sum_sum_type, Pi.single_apply, Complex.conj_ofReal]
    · simp [v, dotProduct, Fintype.sum_sum_type, Pi.single_apply, hjk]
      simp [Ne.symm hjk]
  have hk := neg_trace_le_sum (FNE.CAR.CARSystem.Sblock_isHermitian Ae Ad B hAe hAd) v hv
  have hre : (ρ.ω (S.stress Ae Ad B)).re
      = ∑ j, (Ad j j).re - ((FNE.CAR.CARSystem.Sblock Ae Ad B)⁻).trace.re := by
    rw [hρ, Complex.sub_re, Matrix.trace, Complex.re_sum]; rfl
  rw [hre]
  have hsum : ∑ j, (Ad j j).re + ∑ j, (star (v j) ⬝ᵥ
      (FNE.CAR.CARSystem.Sblock Ae Ad B *ᵥ v j)).re
      ≤ -∑ j, min (β j / 4) (β j ^ 2 / (4 * s j)) := by
    rw [← Finset.sum_add_distrib, ← Finset.sum_neg_distrib]
    refine Finset.sum_le_sum fun j _ => ?_
    simp only [v]
    rw [quad_single]
    exact hq j
  linarith

end Ground

section RateSpace

lemma one_le_abs_nat_sub {i i' : ℕ} (h : i ≠ i') : 1 ≤ |(i : ℝ) - i'| := by
  rcases lt_or_gt_of_ne h with h | h
  · have : (i : ℝ) + 1 ≤ i' := by exact_mod_cast h
    rw [abs_sub_comm, abs_of_nonneg (by linarith)]; linarith
  · have : (i' : ℝ) + 1 ≤ i := by exact_mod_cast h
    rw [abs_of_nonneg (by linarith)]; linarith

/-- Distinct lattice points a z + b w + Y ν (integer offsets) are at least 1 apart along z, w or ν. -/
lemma sep_lat {z w ν : V3} (hz : ‖z‖ = 1) (hw : ‖w‖ = 1) (hν : ‖ν‖ = 1) (hzw : ⟪z, w⟫ = 0)
    (hzν : ⟪z, ν⟫ = 0) (hwν : ⟪w, ν⟫ = 0) (A B : ℝ) {i j k i' j' k' : ℕ}
    (h : (i, j, k) ≠ (i', j', k')) : ∃ u : V3, ‖u‖ = 1 ∧
      1 ≤ |⟪u, cR z w ν (A + i) j (B + k) - cR z w ν (A + i') j' (B + k')⟫| := by
  obtain ⟨a1, b1, c1⟩ := inner_cR hz hw hν hzw hzν hwν (A + i) j (B + k)
  obtain ⟨a2, b2, c2⟩ := inner_cR hz hw hν hzw hzν hwν (A + i') j' (B + k')
  by_cases hi : i = i'
  · by_cases hj : j = j'
    · have hk : k ≠ k' := fun hk => h (by rw [hi, hj, hk])
      refine ⟨ν, hν, ?_⟩
      rw [inner_sub_right, c1, c2, show B + (k : ℝ) - (B + k') = k - k' by ring]
      exact one_le_abs_nat_sub hk
    · refine ⟨w, hw, ?_⟩
      rw [inner_sub_right, b1, b2]; exact one_le_abs_nat_sub hj
  · refine ⟨z, hz, ?_⟩
    rw [inner_sub_right, a1, a2, show A + (i : ℝ) - (A + i') = i - i' by ring]
    exact one_le_abs_nat_sub hi

/-- A time-slice sampler widened in time: |F̂(s, 0)| = exp(-ℓ²s²/2). -/
lemma norm_Fhat_widen_time (F0 : Measure (ℝ × V3)) [IsProbabilityMeasure F0] (c : ℝ)
    (hF0 : ∀ᵐ x ∂F0, x.1 = c) (ℓ s : ℝ) :
    ‖Fhat (widen F0 (1, 0) ℓ) (s, 0)‖ = Real.exp (-(ℓ ^ 2 * s ^ 2 / 2)) := by
  rw [norm_Fhat_widen, Fhat_time F0 c s hF0, Complex.norm_exp_ofReal_mul_I, one_mul]
  unfold mink; simp

/-- Centre facts for the pair (p₀, -p₀) with ⟪n, p₀⟫ = Y, 2Y² ≤ |p₀|², m² + |p₀|² ≤ 4Y², and
|F̂(P₊ + P₋)| ≥ 5/7. -/
lemma rate_space_centre (F : Measure (ℝ × V3)) [IsProbabilityMeasure F] {m : ℝ} {n : V3}
    {Y : ℝ} (hY0 : 0 < Y) (p0 : V3) (hin : ⟪n, p0⟫ = Y) (h1 : 2 * Y ^ 2 ≤ ‖p0‖ ^ 2)
    (h2 : m ^ 2 + ‖p0‖ ^ 2 ≤ 4 * Y ^ 2) (hG : 5 / 7 ≤ ‖Fhat F (P4 m p0 + P4 m (-p0))‖) :
    En m p0 ≤ 2 * Y ∧ En m (-p0) ≤ 2 * Y ∧ Y ≤ En m p0 ∧ Y ≤ En m (-p0) ∧
    1 / 4 ≤ xr m n p0 ∧ 1 / 4 ≤ xr m n (-p0) ∧ lam m n p0 + lam m n (-p0) ≤ 4 * Y ∧
    Y / (2 * (2 * π) ^ 3) ≤ ‖Bker F m n p0 (-p0)‖ := by
  set C := 2 * (2 * π) ^ 3 with hC
  have hCp : 0 < C := by positivity
  obtain ⟨E, hE⟩ : ∃ E : ℝ, E = √(m ^ 2 + ‖p0‖ ^ 2) := ⟨_, rfl⟩
  have hEp : En m p0 = E := by rw [En, hE]
  have hEq : En m (-p0) = E := by rw [En, norm_neg, hE]
  have hE2 : E ^ 2 = m ^ 2 + ‖p0‖ ^ 2 := by rw [hE, Real.sq_sqrt (by positivity)]
  have hE0 : 0 ≤ E := by rw [hE]; exact Real.sqrt_nonneg _
  have hm2 : 0 ≤ m ^ 2 := sq_nonneg m
  have hEle : E ≤ 2 * Y := by
    have : E ^ 2 ≤ (2 * Y) ^ 2 := by nlinarith
    exact (pow_le_pow_iff_left₀ hE0 (by linarith) (by norm_num)).1 this
  have hE2Y : 2 * Y ^ 2 ≤ E ^ 2 := by linarith
  have hYE : Y ≤ E := by
    have : Y ^ 2 ≤ E ^ 2 := by nlinarith
    exact (pow_le_pow_iff_left₀ hY0.le hE0 (by norm_num)).1 this
  have hEpos : 0 < E := lt_of_lt_of_le hY0 hYE
  have h43 : 4 * Y ≤ 3 * E := by
    have : (4 * Y) ^ 2 ≤ (3 * E) ^ 2 := by nlinarith
    exact (pow_le_pow_iff_left₀ (by linarith) (by linarith) (by norm_num)).1 this
  have hinq : ⟪n, -p0⟫ = -Y := by rw [inner_neg_right, hin]
  have hlp : lam m n p0 = E - Y := by rw [lam, hEp, hin]
  have hlq : lam m n (-p0) = E + Y := by rw [lam, hEq, hinq]; ring
  have hxp : xr m n p0 = (E - Y) / E := by rw [xr, hlp, hEp]
  have hxq : xr m n (-p0) = (E + Y) / E := by rw [xr, hlq, hEq]
  refine ⟨hEp ▸ hEle, hEq ▸ hEle, hEp ▸ hYE, hEq ▸ hYE, ?_, ?_, ?_, ?_⟩
  · rw [hxp, le_div_iff₀ hEpos]; linarith
  · rw [hxq, le_div_iff₀ hEpos]; linarith
  · rw [hlp, hlq]; linarith
  · have hprod : 1 / 2 ≤ xr m n p0 * xr m n (-p0) := by
      rw [hxp, hxq, div_mul_div_comm, le_div_iff₀ (by positivity)]; nlinarith
    have hsq : 7 / 10 ≤ √(xr m n p0 * xr m n (-p0)) := by
      rw [show (7 / 10 : ℝ) = √((7 / 10) ^ 2) by rw [Real.sqrt_sq]; norm_num]
      exact Real.sqrt_le_sqrt (by nlinarith)
    unfold Bker
    rw [norm_mul, Complex.norm_real, Real.norm_eq_abs, pref_eq, hlp, hlq,
      show E - Y - (E + Y) = -(2 * Y) by ring, abs_mul, abs_neg, abs_of_pos (by linarith),
      abs_of_nonneg (by positivity)]
    have hG0 : 0 ≤ ‖Fhat F (P4 m p0 + P4 m (-p0))‖ := norm_nonneg _
    calc Y / C = 2 * Y * (7 / 10 / C) * (5 / 7) := by field_simp; ring
      _ ≤ 2 * Y * (√(xr m n p0 * xr m n (-p0)) / C) * ‖Fhat F (P4 m p0 + P4 m (-p0))‖ := by
        gcongr

/-- Arithmetic of one pair: min(β/4, β²/(4σ)) = K/768 for β = s²(Y/(2C))I², σ = s²(48Y/C)I². -/
lemma pair_min_eq {s I C Y : ℝ} (hK0 : 0 < s ^ 2 * (Y / C * (I * I))) (hC : 0 < C) (hY : 0 < Y) :
    min (s ^ 2 * (Y / (2 * C) * (I * I)) / 4)
      ((s ^ 2 * (Y / (2 * C) * (I * I))) ^ 2 / (4 * (s ^ 2 * (48 * Y / C * (I * I)))))
      = s ^ 2 * (Y / C * (I * I)) / 768 := by
  obtain ⟨K, hK⟩ : ∃ K : ℝ, K = s ^ 2 * (Y / C * (I * I)) := ⟨_, rfl⟩
  have e1 : s ^ 2 * (Y / (2 * C) * (I * I)) / 4 = K / 8 := by rw [hK]; ring
  have hs : s ^ 2 * (I * I) ≠ 0 := by
    intro h0; rw [show s ^ 2 * (Y / C * (I * I)) = Y / C * (s ^ 2 * (I * I)) by ring, h0,
      mul_zero] at hK0; exact lt_irrefl _ hK0
  have e2 : (s ^ 2 * (Y / (2 * C) * (I * I))) ^ 2 / (4 * (s ^ 2 * (48 * Y / C * (I * I))))
      = K / 768 := by
    rw [hK]; field_simp; ring
  rw [← hK] at hK0
  rw [e1, e2, ← hK, min_eq_right (by linarith)]

/-- **Paper II (2.5) Theorem 2, rates table, spacelike plane: the lower bound D ≳ ℓ⁻⁴.**
Let F₀ be any probability measure carried by the time slice x⁰ = c and widen it by an independent
centred Gaussian of standard deviation ℓ in time. For every unit n there are K > 0 and ℓ₀ > 0 such
that for every 0 < ℓ ≤ ℓ₀ there are orthonormal continuous compactly supported electron orbitals
gⱼ and positron orbitals hⱼ and a state of a CAR system on these modes whose stress mean is
≤ -K/ℓ⁴. (The matching upper bound needs Theorem 1 and is not part of this statement.) -/
theorem thm2_rate_space (m : ℝ) (hm : 0 < m) (n : V3) (hn : ‖n‖ = 1) (c : ℝ)
    (F0 : Measure (ℝ × V3)) [IsProbabilityMeasure F0] (hF0 : ∀ᵐ x ∂F0, x.1 = c) :
    ∃ K > 0, ∃ ℓ0 > 0, ∀ ℓ : ℝ, 0 < ℓ → ℓ ≤ ℓ0 →
      ∃ (σ : Type) (_ : Fintype σ) (_ : DecidableEq σ) (g h : σ → V3 → ℂ),
        (∀ j, Continuous (g j) ∧ HasCompactSupport (g j) ∧ Continuous (h j) ∧
          HasCompactSupport (h j)) ∧
        (∀ j k, ∫ p, conj (g j p) * g k p = if j = k then 1 else 0) ∧
        (∀ j k, ∫ p, conj (h j p) * h k p = if j = k then 1 else 0) ∧
        ∃ (X : Type) (_ : Fintype X) (_ : DecidableEq X)
          (S : FNE.CAR.CARSystem (σ ⊕ σ) (Matrix X X ℂ)) (ρ : FNE.CAR.State (Matrix X X ℂ)),
          (ρ.ω (S.stress (Amat (widen F0 (1, 0) ℓ) m n g) (Amat (widen F0 (1, 0) ℓ) m n h)
            (Bmat (widen F0 (1, 0) ℓ) m n g h))).re ≤ -(K / ℓ ^ 4) := by
  -- a modulus of continuity good for every width ℓ ≤ 1
  obtain ⟨r0, hr0, hr0H⟩ : ∃ r > 0, ∀ D : ℝ × V3, ‖D‖ < r → Hmod F0 D < 1 / 128 := by
    obtain ⟨r, hr, h⟩ := Metric.continuous_iff.1 (continuous_Hmod F0) 0 (1 / 128) (by norm_num)
    refine ⟨r, hr, fun D hD => ?_⟩
    have h' := h D (by rwa [dist_zero_right])
    rw [Real.dist_eq, Hmod_zero, sub_zero] at h'
    exact (le_abs_self _).trans_lt h'
  obtain ⟨r, hrd⟩ : ∃ r : ℝ, r = min r0 (1 / 128) := ⟨_, rfl⟩
  have hr : 0 < r := by rw [hrd]; exact lt_min hr0 (by norm_num)
  have hrH : ∀ ℓ : ℝ, 0 < ℓ → ℓ ≤ 1 → ∀ D : ℝ × V3, ‖D‖ < r →
      Hmod (widen F0 (1, 0) ℓ) D < 1 / 64 := by
    intro ℓ hℓ hℓ1 D hD
    have h1 := Hmod_widen_le F0 (1, 0) hℓ D
    have h2 := hr0H D (lt_of_lt_of_le hD (by rw [hrd]; exact min_le_left _ _))
    have h3 : |mink D (1, 0)| ≤ ‖D‖ := by
      unfold mink
      simp only [mul_one, inner_zero_right, sub_zero]
      exact (Real.norm_eq_abs D.1).symm ▸ norm_fst_le D
    have h4 : ‖D‖ < 1 / 128 := lt_of_lt_of_le hD (by rw [hrd]; exact min_le_right _ _)
    have h5 : ℓ * |mink D (1, 0)| ≤ |mink D (1, 0)| := by
      have := abs_nonneg (mink D (1, 0)); nlinarith
    linarith
  obtain ⟨δ, hδd⟩ : ∃ δ : ℝ, δ = min (r / 4) (1 / 4) := ⟨_, rfl⟩
  have hδ : 0 < δ := by rw [hδd]; exact lt_min (by positivity) (by norm_num)
  have hδr : 2 * δ < r := by
    have : δ ≤ r / 4 := by rw [hδd]; exact min_le_left _ _
    linarith
  have hδq : δ ≤ 1 / 4 := by rw [hδd]; exact min_le_right _ _
  have hδ1 : δ ≤ 1 := by linarith
  -- frame z, w ⊥ n
  obtain ⟨z, hz, hzn, -⟩ := exists_perp n n
  obtain ⟨w, hw, hwn, hzw⟩ := exists_perp n z
  -- packet constants
  obtain ⟨I, hIdef⟩ : ∃ I : ℝ, I = ∫ p, tent δ p := ⟨_, rfl⟩
  obtain ⟨J, hJdef⟩ : ∃ J : ℝ, J = ∫ p, tent δ p ^ 2 := ⟨_, rfl⟩
  have hI : 0 < I := hIdef ▸ integral_tent_pos hδ
  have hJ : 0 < J := hJdef ▸ integral_tent_sq_pos hδ
  obtain ⟨C, hC⟩ : ∃ C : ℝ, C = 2 * (2 * π) ^ 3 := ⟨_, rfl⟩
  have hCp : 0 < C := by rw [hC]; positivity
  obtain ⟨s, hs⟩ : ∃ s : ℝ, s = 1 / √J := ⟨_, rfl⟩
  have hs2 : s ^ 2 = 1 / J := by rw [hs, div_pow, Real.sq_sqrt hJ.le, one_pow]
  have hs2p : 0 < s ^ 2 := by rw [hs2]; positivity
  -- thresholds
  obtain ⟨B, hBd⟩ : ∃ B : ℝ, B = max m 136 := ⟨_, rfl⟩
  have hBm : m ≤ B := by rw [hBd]; exact le_max_left _ _
  have hB136 : 136 ≤ B := by rw [hBd]; exact le_max_right _ _
  obtain ⟨κ, hκd⟩ : ∃ κ : ℝ, κ = I * I / (192 * C * J) := ⟨_, rfl⟩
  have hκ : 0 < κ := by rw [hκd]; positivity
  refine ⟨κ * (1 / 60) ^ 4, by positivity, min 1 (1 / (60 * (B + 1))),
    lt_min one_pos (by positivity), ?_⟩
  intro ℓ hℓ hℓ0
  have hℓ1 : ℓ ≤ 1 := hℓ0.trans (min_le_left _ _)
  have hℓB : ℓ ≤ 1 / (60 * (B + 1)) := hℓ0.trans (min_le_right _ _)
  set F := widen F0 (1, 0) ℓ with hFdef
  clear_value F
  have hFprob : IsProbabilityMeasure F := by rw [hFdef]; infer_instance
  have hrHℓ : ∀ D : ℝ × V3, ‖D‖ < r → Hmod F D < 1 / 64 := by rw [hFdef]; exact hrH ℓ hℓ hℓ1
  -- lattice size
  obtain ⟨T, hTd⟩ : ∃ T : ℕ, T = ⌊1 / (30 * ℓ)⌋₊ := ⟨_, rfl⟩
  have hTle : (T : ℝ) ≤ 1 / (30 * ℓ) := by rw [hTd]; exact Nat.floor_le (by positivity)
  have hTge : 1 / (30 * ℓ) - 1 ≤ T := by
    rw [hTd]; have := Nat.lt_floor_add_one (1 / (30 * ℓ)); linarith
  have hx60 : B + 1 ≤ 1 / (60 * ℓ) := by
    rw [le_div_iff₀ (by positivity)]
    have := (le_div_iff₀ (by positivity : (0 : ℝ) < 60 * (B + 1))).1 hℓB
    linarith
  have h3060 : 1 / (30 * ℓ) = 2 * (1 / (60 * ℓ)) := by field_simp; ring
  have hT60 : 1 / (60 * ℓ) ≤ T := by linarith
  have hTB : B ≤ T := by linarith
  have hT136 : (136 : ℝ) ≤ T := hB136.trans hTB
  have hmT : m ≤ T := hBm.trans hTB
  have hTpos : (0 : ℝ) < T := by linarith
  have hTℓ : 30 * (T : ℝ) * ℓ ≤ 1 := by
    have := (le_div_iff₀ (by positivity : (0 : ℝ) < 30 * ℓ)).1 hTle; linarith
  have hTℓ2 : 900 * ((T : ℝ) ^ 2 * ℓ ^ 2) ≤ 1 := by
    have := pow_le_pow_left₀ (by positivity) hTℓ 2
    rw [one_pow] at this; nlinarith
  -- the centres
  obtain ⟨pc, hpc⟩ : ∃ pc : Fin T × Fin T × Fin T → V3, pc = fun j : Fin T × Fin T × Fin T =>
    cR z w n (5 * T + (j.1 : ℕ)) (j.2.1 : ℕ) (4 * T + (j.2.2 : ℕ)) := ⟨_, rfl⟩
  obtain ⟨Yc, hYc⟩ : ∃ Yc : Fin T × Fin T × Fin T → ℝ, Yc = fun j : Fin T × Fin T × Fin T => 4 * (T : ℝ) + ((j.2.2 : ℕ) : ℝ) :=
    ⟨_, rfl⟩
  have hcen : ∀ j : Fin T × Fin T × Fin T, En m (pc j) ≤ 2 * Yc j ∧ En m (-pc j) ≤ 2 * Yc j ∧ Yc j ≤ En m (pc j) ∧
      Yc j ≤ En m (-pc j) ∧ 1 / 4 ≤ xr m n (pc j) ∧ 1 / 4 ≤ xr m n (-pc j) ∧
      lam m n (pc j) + lam m n (-pc j) ≤ 4 * Yc j ∧
      Yc j / (2 * (2 * π) ^ 3) ≤ ‖Bker F m n (pc j) (-pc j)‖ := by
    intro j
    have hi : ((j.1 : ℕ) : ℝ) ≤ T := by exact_mod_cast j.1.isLt.le
    have hj : ((j.2.1 : ℕ) : ℝ) ≤ T := by exact_mod_cast j.2.1.isLt.le
    have hk : ((j.2.2 : ℕ) : ℝ) ≤ T := by exact_mod_cast j.2.2.isLt.le
    have hi0 : (0 : ℝ) ≤ ((j.1 : ℕ) : ℝ) := Nat.cast_nonneg _
    have hj0 : (0 : ℝ) ≤ ((j.2.1 : ℕ) : ℝ) := Nat.cast_nonneg _
    have hk0 : (0 : ℝ) ≤ ((j.2.2 : ℕ) : ℝ) := Nat.cast_nonneg _
    obtain ⟨a, ha⟩ : ∃ a : ℝ, a = 5 * T + ((j.1 : ℕ) : ℝ) := ⟨_, rfl⟩
    obtain ⟨b, hb⟩ : ∃ b : ℝ, b = ((j.2.1 : ℕ) : ℝ) := ⟨_, rfl⟩
    obtain ⟨Y, hY⟩ : ∃ Y : ℝ, Y = 4 * T + ((j.2.2 : ℕ) : ℝ) := ⟨_, rfl⟩
    have hpj : pc j = cR z w n a b Y := by rw [hpc, ha, hb, hY]
    have hYj : Yc j = Y := by rw [hYc, hY]
    rw [hpj, hYj]
    have hY4 : 4 * (T : ℝ) ≤ Y := by rw [hY]; linarith
    have hY5 : Y ≤ 5 * T := by rw [hY]; linarith
    have ha5 : 5 * (T : ℝ) ≤ a := by rw [ha]; linarith
    have ha6 : a ≤ 6 * T := by rw [ha]; linarith
    have hb0 : 0 ≤ b := by rw [hb]; exact hj0
    have hbT : b ≤ T := by rw [hb]; exact hj
    have hY0 : 0 < Y := by linarith
    have hnorm := norm_sq_cR hz hw hn hzw hzn hwn a b Y
    have hin := (inner_cR hz hw hn hzw hzn hwn a b Y).2.2
    have sYa : Y ^ 2 ≤ a ^ 2 := pow_le_pow_left₀ hY0.le (by linarith) 2
    have sa : a ^ 2 ≤ 36 * (T : ℝ) ^ 2 :=
      (pow_le_pow_left₀ (by linarith) ha6 2).trans (le_of_eq (by ring))
    have sb : b ^ 2 ≤ (T : ℝ) ^ 2 := pow_le_pow_left₀ hb0 hbT 2
    have sm : m ^ 2 ≤ (T : ℝ) ^ 2 := pow_le_pow_left₀ hm.le hmT 2
    have sY : 16 * (T : ℝ) ^ 2 ≤ Y ^ 2 :=
      (le_of_eq (by ring)).trans (pow_le_pow_left₀ (by positivity) hY4 2)
    have sY5 : Y ^ 2 ≤ 25 * (T : ℝ) ^ 2 :=
      (pow_le_pow_left₀ hY0.le hY5 2).trans (le_of_eq (by ring))
    have h1 : 2 * Y ^ 2 ≤ ‖cR z w n a b Y‖ ^ 2 := by
      rw [hnorm]; linarith [sq_nonneg b]
    have h2 : m ^ 2 + ‖cR z w n a b Y‖ ^ 2 ≤ 4 * Y ^ 2 := by rw [hnorm]; linarith
    refine rate_space_centre F hY0 _ hin h1 h2 ?_
    -- the Gaussian factor
    obtain ⟨E, hE⟩ : ∃ E : ℝ, E = En m (cR z w n a b Y) := ⟨_, rfl⟩
    have hsum : P4 m (cR z w n a b Y) + P4 m (-cR z w n a b Y) = ((2 * E : ℝ), (0 : V3)) := by
      have hEq : En m (-cR z w n a b Y) = E := by rw [hE, En, En, norm_neg]
      simp only [P4, hEq, ← hE, Prod.mk_add_mk, add_neg_cancel]; congr 1; ring
    rw [hsum, hFdef, norm_Fhat_widen_time F0 c hF0]
    have hE2 : E ^ 2 ≤ 100 * (T : ℝ) ^ 2 := by
      rw [hE, En, Real.sq_sqrt (by positivity)]; linarith
    have hx : ℓ ^ 2 * (2 * E) ^ 2 / 2 ≤ 2 / 7 := by
      have : ℓ ^ 2 * E ^ 2 ≤ ℓ ^ 2 * (100 * (T : ℝ) ^ 2) :=
        mul_le_mul_of_nonneg_left hE2 (by positivity)
      have e : ℓ ^ 2 * (2 * E) ^ 2 / 2 = 2 * (ℓ ^ 2 * E ^ 2) := by ring
      have e2 : ℓ ^ 2 * (100 * (T : ℝ) ^ 2) = 100 * ((T : ℝ) ^ 2 * ℓ ^ 2) := by ring
      rw [e]; linarith only [this, e2, hTℓ2]
    have := Real.add_one_le_exp (-(ℓ ^ 2 * (2 * E) ^ 2 / 2))
    exact le_trans (by linarith only [hx]) this
  -- packets
  set g : Fin T × Fin T × Fin T → V3 → ℂ := fun j p => (s : ℂ) * (pk δ (pc j) p : ℂ) with hg
  set h : Fin T × Fin T × Fin T → V3 → ℂ := fun j p => (s : ℂ) * (pk δ (-pc j) p : ℂ) with hh
  have hcont : ∀ a : V3, Continuous fun p => (s : ℂ) * (pk δ a p : ℂ) := fun a =>
    continuous_const.mul (Complex.continuous_ofReal.comp (continuous_pk δ a))
  have hcs : ∀ a : V3, HasCompactSupport fun p => (s : ℂ) * (pk δ a p : ℂ) := fun a =>
    ((hasCompactSupport_pk δ a).comp_left Complex.ofReal_zero).mul_left
  have hunit : ∀ a : V3, ∫ p, conj ((s : ℂ) * (pk δ a p : ℂ)) * ((s : ℂ) * (pk δ a p : ℂ)) = 1 := by
    intro a
    have e1 : ∀ p, conj ((s : ℂ) * (pk δ a p : ℂ)) * ((s : ℂ) * (pk δ a p : ℂ))
        = ((‖(s : ℂ) * (pk δ a p : ℂ)‖ ^ 2 : ℝ) : ℂ) := by
      intro p; rw [Complex.conj_mul']; push_cast; ring
    simp_rw [e1]
    rw [integral_complex_ofReal, norm_sq_smul_integral, hs2]
    have e : ∫ p, ‖(pk δ a p : ℂ)‖ ^ 2 = J := by
      rw [hJdef, ← integral_pk_sq δ a]
      congr 1; ext p
      rw [Complex.norm_real, Real.norm_eq_abs, sq_abs]
    rw [e, one_div_mul_cancel hJ.ne']; norm_num
  have hzero : ∀ a b : V3, (∀ p, pk δ a p = 0 ∨ pk δ b p = 0) →
      ∫ p, conj ((s : ℂ) * (pk δ a p : ℂ)) * ((s : ℂ) * (pk δ b p : ℂ)) = 0 := by
    intro a b hab
    rw [← integral_zero V3 ℂ]
    congr 1; ext p
    rcases hab p with h0 | h0 <;> simp [h0]
  have hdisj : ∀ (sg : ℝ), (sg = 1 ∨ sg = -1) → ∀ j k : Fin T × Fin T × Fin T, j ≠ k → ∀ p,
      pk δ (sg • pc j) p = 0 ∨ pk δ (sg • pc k) p = 0 := by
    intro sg hsg j k hjk p
    by_contra hcon
    rw [not_or] at hcon
    have hne : ((j.1 : ℕ), (j.2.1 : ℕ), (j.2.2 : ℕ)) ≠ ((k.1 : ℕ), (k.2.1 : ℕ), (k.2.2 : ℕ)) := by
      intro he
      simp only [Prod.mk.injEq] at he
      exact hjk (Prod.ext (Fin.ext he.1) (Prod.ext (Fin.ext he.2.1) (Fin.ext he.2.2)))
    have h1 := pk_ne_zero hcon.1
    have h2 := pk_ne_zero hcon.2
    obtain ⟨u, hu, hsep⟩ := sep_lat hz hw hn hzw hzn hwn (5 * T) (4 * T) hne
    refine far_apart hu ?_ hδq h1 h2
    rw [← smul_sub, inner_smul_right, abs_mul]
    rcases hsg with e | e <;> rw [e] <;> simpa [hpc] using hsep
  have hON : ∀ (sg : ℝ), (sg = 1 ∨ sg = -1) → ∀ j k : Fin T × Fin T × Fin T,
      ∫ p, conj ((s : ℂ) * (pk δ (sg • pc j) p : ℂ)) * ((s : ℂ) * (pk δ (sg • pc k) p : ℂ))
        = if j = k then 1 else 0 := by
    intro sg hsg j k
    by_cases hjk : j = k
    · subst hjk; rw [if_pos rfl]; exact hunit _
    · rw [if_neg hjk]; exact hzero _ _ (hdisj sg hsg j k hjk)
  refine ⟨Fin T × Fin T × Fin T, inferInstance, inferInstance, g, h,
    fun j => ⟨hcont _, hcs _, hcont _, hcs _⟩, ?_, ?_, ?_⟩
  · intro j k; have := hON 1 (Or.inl rfl) j k; simpa [hg] using this
  · intro j k; have := hON (-1) (Or.inr rfl) j k; simpa [hh] using this
  -- the entries
  set Ae := Amat F m n g
  set Ad := Amat F m n h
  set Bm := Bmat F m n g h
  have hs20 : 0 ≤ s ^ 2 := sq_nonneg s
  have hent : ∀ j : Fin T × Fin T × Fin T, (Ae j j).re + (Ad j j).re ≤ s ^ 2 * (48 * Yc j / C * (I * I)) ∧
      s ^ 2 * (Yc j / (2 * C) * (I * I)) ≤ ‖Bm j j‖ := by
    intro j
    obtain ⟨hE1, hE2, hY1, hY2, hx1, hx2, hlam, hB0⟩ := hcen j
    have hY544 : 544 ≤ Yc j := by
      have : (0 : ℝ) ≤ ((j.2.2 : ℕ) : ℝ) := Nat.cast_nonneg _
      simp only [hYc]; linarith
    obtain ⟨hA1, hA2, hB⟩ := space_bounds F m n hm hn.le (pc j) (-pc j) hδ hδ1
      hY544 hE1 hE2 hY1 hY2 hx1 hx2 hlam hB0 hrHℓ hδr
    rw [← hIdef, ← hC] at hA1 hA2 hB
    have eA : Ae j j = ((s ^ 2 : ℝ) : ℂ) * _ := Amat_smul_pk F m n s δ (pc j)
    have eD : Ad j j = ((s ^ 2 : ℝ) : ℂ) * _ := Amat_smul_pk F m n s δ (-pc j)
    have eB : Bm j j = ((s ^ 2 : ℝ) : ℂ) * _ := Bmat_smul_pk F m n s δ (pc j) (-pc j)
    have nA : ‖Ae j j‖ ≤ s ^ 2 * (24 * Yc j / C * (I * I)) := by
      rw [eA, norm_mul, Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg hs20]
      exact mul_le_mul_of_nonneg_left hA1 hs20
    have nD : ‖Ad j j‖ ≤ s ^ 2 * (24 * Yc j / C * (I * I)) := by
      rw [eD, norm_mul, Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg hs20]
      exact mul_le_mul_of_nonneg_left hA2 hs20
    refine ⟨?_, ?_⟩
    · have := Complex.re_le_norm (Ae j j); have := Complex.re_le_norm (Ad j j)
      have e : s ^ 2 * (48 * Yc j / C * (I * I)) = 2 * (s ^ 2 * (24 * Yc j / C * (I * I))) := by
        ring
      linarith
    · rw [eB, norm_mul, Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg hs20]
      exact mul_le_mul_of_nonneg_left hB hs20
  have hYpos : ∀ j : Fin T × Fin T × Fin T, 0 < Yc j := by
    intro j; have : (0 : ℝ) ≤ ((j.2.2 : ℕ) : ℝ) := Nat.cast_nonneg _
    simp only [hYc]; linarith
  obtain ⟨X, h1, h2, S, ρ, hρ⟩ := pairs_state Ae Ad Bm (Amat_isHermitian F m n _)
    (Amat_isHermitian F m n _) (fun j => s ^ 2 * (48 * Yc j / C * (I * I)))
    (fun j => s ^ 2 * (Yc j / (2 * C) * (I * I)))
    (fun j => by have := hYpos j; positivity) (fun j => by have := hYpos j; positivity)
    (fun j => (hent j).1) (fun j => (hent j).2)
  refine ⟨X, h1, h2, S, ρ, hρ.trans ?_⟩
  rw [neg_le_neg_iff]
  have hterm : ∀ j : Fin T × Fin T × Fin T, κ * T ≤ min (s ^ 2 * (Yc j / (2 * C) * (I * I)) / 4)
      ((s ^ 2 * (Yc j / (2 * C) * (I * I))) ^ 2 / (4 * (s ^ 2 * (48 * Yc j / C * (I * I))))) := by
    intro j
    have hY := hYpos j
    rw [pair_min_eq (by positivity) hCp hY, hs2, hκd]
    have hY4 : 4 * (T : ℝ) ≤ Yc j := by
      have : (0 : ℝ) ≤ ((j.2.2 : ℕ) : ℝ) := Nat.cast_nonneg _
      simp only [hYc]; linarith
    rw [div_mul_eq_mul_div, le_div_iff₀ (by positivity)]
    have e1 : I * I * T / (192 * C * J) * 768 = (4 * T) * (I * I / (C * J)) := by
      field_simp; ring
    have e2 : 1 / J * (Yc j / C * (I * I)) = Yc j * (I * I / (C * J)) := by
      field_simp
    rw [e1, e2]
    exact mul_le_mul_of_nonneg_right hY4 (by positivity)
  calc κ * (1 / 60) ^ 4 / ℓ ^ 4 = κ * (1 / (60 * ℓ)) ^ 4 := by field_simp
    _ ≤ κ * (T : ℝ) ^ 4 := by gcongr
    _ = ∑ _j : Fin T × Fin T × Fin T, κ * T := by
      rw [Finset.sum_const, Finset.card_univ]
      simp only [Fintype.card_prod, Fintype.card_fin, nsmul_eq_mul]; push_cast; ring
    _ ≤ _ := Finset.sum_le_sum fun j _ => hterm j

end RateSpace

end FNE.PaperIIKernel
