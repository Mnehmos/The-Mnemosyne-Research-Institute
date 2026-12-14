import FNE.PaperIVThm5Div
/-!
# Paper IV, Theorem 6: number ceiling, bin rounding, projection error and strip summability (S073)

Further finite steps of the Thm 6 bracket (the capped kernel and dilation steps are in
`PaperIVThm6`):

* `nstar_exists` : for `m > 0` the number ceiling `N* = max{n : n m < L}` exists, with the strict
  inequality attained.
* `bin_sums`, `upper_admissible`, `lower_of_true`, `optimizer_cap` : bins with
  `hi ≤ (1+ε) lo` give `∑ lo ≤ ∑ E ≤ ∑ hi ≤ (1+ε) ∑ lo`; upper-endpoint admissible configurations
  lie in the true cap, rounding a true input down is lower-endpoint admissible, and an `s⁺_j`
  optimizer has true support in `H ≤ (1+ε)L`.
* `rank_one_error` : `‖R w − X R Y w‖ ≤ (‖(1−X)u‖ ‖v‖ + ‖u‖ ‖(1−Y)v‖) ‖w‖` for `R = |u⟩⟨v|`, the
  paper's projection error for outer products.
* `tele_sum`, `tele_summable`, `strip_bound`, `strip_summable` : strips decaying like
  `(1+|l|)^{-N}` with leg products `O((1+L+|l|)^4)` are summable over `l ∈ ℤ` once `N ≥ 6`.

Not here: the trace-class integrals themselves, the strong convergence `X_j → I` and the
convergence `δ_j → 0`, the finite convex optimization, partial traces, and the convergence of the
dilated kernels.
-/

noncomputable section

namespace FNE.PaperIV.Thm6Steps

open Finset

/-- Number ceiling `N* = max{n ≥ 0 : n m < L}` for `m > 0`: it exists, and the strict inequality
is attained (equality at a positive rest threshold is excluded). -/
theorem nstar_exists (m L : ℝ) (hm : 0 < m) (hL : 0 < L) :
    ∃ N : ℕ, (N : ℝ) * m < L ∧ ∀ n : ℕ, (n : ℝ) * m < L → n ≤ N := by
  classical
  have hex : ∃ k : ℕ, ¬ ((k : ℝ) * m < L) := by
    obtain ⟨k, hk⟩ := exists_nat_gt (L / m)
    exact ⟨k, by rw [div_lt_iff₀ hm] at hk; linarith⟩
  let K := Nat.find hex
  have hK : ¬ ((K : ℝ) * m < L) := Nat.find_spec hex
  have hK0 : K ≠ 0 := by
    intro h; apply hK; rw [h]; simpa using hL
  refine ⟨K - 1, ?_, ?_⟩
  · have := Nat.find_min hex (show K - 1 < K by omega)
    push Not at this; exact this
  · intro n hn
    by_contra hlt
    push Not at hlt
    have hKn : K ≤ n := by omega
    apply hK
    have : (K : ℝ) ≤ n := by exact_mod_cast hKn
    nlinarith

/-- Energy bins: each occupied mode lies in a bin `[lo, hi]` with `hi ≤ (1+ε) lo`. Summing gives
`∑ lo ≤ ∑ E ≤ ∑ hi ≤ (1+ε) ∑ lo`. -/
theorem bin_sums {n : ℕ} (lo hi E : Fin n → ℝ) (ε : ℝ)
    (hlo : ∀ i, lo i ≤ E i) (hhi : ∀ i, E i ≤ hi i) (hbin : ∀ i, hi i ≤ (1 + ε) * lo i) :
    ∑ i, lo i ≤ ∑ i, E i ∧ ∑ i, E i ≤ ∑ i, hi i ∧ ∑ i, hi i ≤ (1 + ε) * ∑ i, lo i := by
  refine ⟨sum_le_sum fun i _ => hlo i, sum_le_sum fun i _ => hhi i, ?_⟩
  rw [mul_sum]; exact sum_le_sum fun i _ => hbin i

/-- Upper-endpoint admissible configurations belong to the actual cap. -/
theorem upper_admissible {n : ℕ} (hi E : Fin n → ℝ) (L : ℝ) (hhi : ∀ i, E i ≤ hi i)
    (h : ∑ i, hi i ≤ L) : ∑ i, E i ≤ L :=
  (sum_le_sum fun i _ => hhi i).trans h

/-- Rounding down a true input under the cap gives a lower-endpoint admissible configuration. -/
theorem lower_of_true {n : ℕ} (lo E : Fin n → ℝ) (L : ℝ) (hlo : ∀ i, lo i ≤ E i)
    (h : ∑ i, E i ≤ L) : ∑ i, lo i ≤ L :=
  (sum_le_sum fun i _ => hlo i).trans h

/-- An optimizer for `s⁺_j` (lower endpoints within `L`) has true support in `H ≤ (1+ε)L`. -/
theorem optimizer_cap {n : ℕ} (lo hi E : Fin n → ℝ) (ε L : ℝ) (hε : 0 ≤ ε)
    (hhi : ∀ i, E i ≤ hi i) (hbin : ∀ i, hi i ≤ (1 + ε) * lo i) (h : ∑ i, lo i ≤ L) :
    ∑ i, E i ≤ (1 + ε) * L := by
  have h1 : ∑ i, E i ≤ (1 + ε) * ∑ i, lo i := by
    rw [mul_sum]; exact sum_le_sum fun i _ => (hhi i).trans (hbin i)
  exact h1.trans (mul_le_mul_of_nonneg_left h (by linarith))

/-- Rank-one projection error: for `R w = ⟪v, w⟫ u` and a compression `X R Y` with `‖X u‖ ≤ ‖u‖`
and `Y` symmetric, `‖R w − X(R(Y w))‖ ≤ (‖u − Xu‖ ‖v‖ + ‖u‖ ‖v − Yv‖) ‖w‖`. -/
theorem rank_one_error {𝕜 E : Type*} [RCLike 𝕜] [NormedAddCommGroup E] [InnerProductSpace 𝕜 E]
    (X Y : E →ₗ[𝕜] E) (u v w : E) (hX : ‖X u‖ ≤ ‖u‖)
    (hY : ∀ a b, inner 𝕜 a (Y b) = inner 𝕜 (Y a) b) :
    ‖inner 𝕜 v w • u - X (inner 𝕜 v (Y w) • u)‖ ≤ (‖u - X u‖ * ‖v‖ + ‖u‖ * ‖v - Y v‖) * ‖w‖ := by
  have hsplit : inner 𝕜 v w • u - X (inner 𝕜 v (Y w) • u) =
      inner 𝕜 v w • (u - X u) + inner 𝕜 (v - Y v) w • X u := by
    rw [map_smul, inner_sub_left, ← hY, sub_smul, smul_sub]
    abel
  rw [hsplit]
  calc ‖inner 𝕜 v w • (u - X u) + inner 𝕜 (v - Y v) w • X u‖
      ≤ ‖inner 𝕜 v w • (u - X u)‖ + ‖inner 𝕜 (v - Y v) w • X u‖ := norm_add_le _ _
    _ = ‖inner 𝕜 v w‖ * ‖u - X u‖ + ‖inner 𝕜 (v - Y v) w‖ * ‖X u‖ := by
        rw [norm_smul, norm_smul]
    _ ≤ (‖v‖ * ‖w‖) * ‖u - X u‖ + (‖v - Y v‖ * ‖w‖) * ‖u‖ := by
        gcongr
        · exact norm_inner_le_norm v w
        · exact norm_inner_le_norm _ _
    _ = (‖u - X u‖ * ‖v‖ + ‖u‖ * ‖v - Y v‖) * ‖w‖ := by ring

/-- Telescoping: `∑_{n<N} 2/((n+1)(n+2)) = 2 − 2/(N+1)`. -/
theorem tele_sum (N : ℕ) :
    ∑ n ∈ range N, (2 : ℝ) / ((n + 1) * (n + 2)) = 2 - 2 / (N + 1) := by
  induction N with
  | zero => norm_num
  | succ k ih =>
    rw [sum_range_succ, ih]
    push_cast
    field_simp
    ring

theorem tele_summable : Summable (fun n : ℕ => (2 : ℝ) / ((n + 1) * (n + 2))) := by
  refine summable_of_sum_range_le (c := 2) (fun n => by positivity) (fun N => ?_)
  rw [tele_sum]
  have : 0 ≤ (2 : ℝ) / (N + 1) := by positivity
  linarith

/-- The strip weight is bounded by a constant times the telescoping term. -/
theorem strip_bound (L : ℝ) (hL : 0 ≤ L) (N : ℕ) (hN : 6 ≤ N) (t : ℝ) (ht : 0 ≤ t) :
    (1 + L + t) ^ 4 / (1 + t) ^ N ≤ (1 + L) ^ 4 * (2 / ((t + 1) * (t + 2))) := by
  have h1 : 0 < 1 + t := by linarith
  have hA : (1 + L + t) ^ 4 ≤ (1 + L) ^ 4 * (1 + t) ^ 4 := by
    rw [← mul_pow]
    exact pow_le_pow_left₀ (by positivity) (by nlinarith) 4
  have hB : (1 + t) ^ 6 ≤ (1 + t) ^ N := pow_le_pow_right₀ (by linarith) hN
  have hC : (t + 1) * (t + 2) ≤ 2 * (1 + t) ^ 2 := by nlinarith
  rw [div_le_iff₀ (by positivity)]
  calc (1 + L + t) ^ 4 ≤ (1 + L) ^ 4 * (1 + t) ^ 4 := hA
    _ = (1 + L) ^ 4 * (2 / (2 * (1 + t) ^ 2)) * (1 + t) ^ 6 := by
        field_simp
    _ ≤ (1 + L) ^ 4 * (2 / ((t + 1) * (t + 2))) * (1 + t) ^ 6 := by
        gcongr
    _ ≤ (1 + L) ^ 4 * (2 / ((t + 1) * (t + 2))) * (1 + t) ^ N := by
        apply mul_le_mul_of_nonneg_left hB (by positivity)

/-- Strip summability: with Fourier strips decaying like `(1+|l|)^{-N}` and leg-norm products
`O((1+L+|l|)^4)`, the sum over integer strips is finite once `N ≥ 6`. -/
theorem strip_summable (L : ℝ) (hL : 0 ≤ L) (N : ℕ) (hN : 6 ≤ N) :
    Summable (fun l : ℤ => (1 + L + |(l : ℝ)|) ^ 4 / (1 + |(l : ℝ)|) ^ N) := by
  have hnat : Summable (fun n : ℕ => (1 + L + |((n : ℤ) : ℝ)|) ^ 4 / (1 + |((n : ℤ) : ℝ)|) ^ N) := by
    refine Summable.of_nonneg_of_le (fun n => by positivity) (fun n => ?_)
      (tele_summable.mul_left ((1 + L) ^ 4))
    have := strip_bound L hL N hN (n : ℝ) (Nat.cast_nonneg n)
    simpa using this
  refine Summable.of_nat_of_neg hnat ?_
  simpa [abs_neg] using hnat

end FNE.PaperIV.Thm6Steps
