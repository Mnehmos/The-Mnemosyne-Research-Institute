import Mathlib

/-!
# FNE-V: machine-checked algebraic lemmas (Claude lineage)

Statements used in `research/FNE/verification/PROOFS.md`:
* `amgm_det`            : the AM-mean one-particle 2x2 block has determinant -(a-b)^2 (backflow mechanism).
* `two_sheet_charpoly`  : 1 + c^2 ± s, s^2 = 1 + 3c^2, are the eigenvalues of the reflected-sheet matrix.
* `two_sheet_neg`       : the lower one is negative for 0 < c < 1.
* `pair_eig_root`       : (D - r)/2, r^2 = D^2 + 4B^2, is an eigenvalue of [[0,-B],[-B,D]].
* `pair_gain_bound`     : (D - r)/2 ≤ -B^2/(|D| + |B|) for B ≠ 0  (per-mode BCS gain, Lemma 2').
* `moment_family`       : ε^(1-α/p) → ∞ as ε → 0+ when p < α (moment-restoration family, Prop. 6).
-/

namespace FneV

theorem amgm_det (a b : ℝ) : (2 * a) * (2 * b) - (a + b) ^ 2 = -(a - b) ^ 2 := by ring

theorem two_sheet_charpoly (c s : ℝ) (hc : c ^ 2 ≤ 1) (hs : s ^ 2 = 1 + 3 * c ^ 2) (σ : ℝ) (hσ : σ = 1 ∨ σ = -1) :
    ((1 - c) ^ 2 - (1 + c ^ 2 + σ * s)) * ((1 + c) ^ 2 - (1 + c ^ 2 + σ * s))
      - (Real.sqrt (1 - c ^ 2)) ^ 2 = 0 := by
  rw [Real.sq_sqrt (by linarith)]
  have hσ2 : σ ^ 2 = 1 := by rcases hσ with h | h <;> simp [h]
  linear_combination hs + s ^ 2 * hσ2

theorem two_sheet_neg (c : ℝ) (h0 : 0 < c) (h1 : c < 1) :
    1 + c ^ 2 - Real.sqrt (1 + 3 * c ^ 2) < 0 := by
  have hpos : 0 ≤ 1 + c ^ 2 := by positivity
  have hlt : (1 + c ^ 2) ^ 2 < 1 + 3 * c ^ 2 := by nlinarith [mul_pos h0 h0, mul_pos (mul_pos h0 h0) (sub_pos.2 h1)]
  have : 1 + c ^ 2 < Real.sqrt (1 + 3 * c ^ 2) := by
    rw [show (1 + c ^ 2) = Real.sqrt ((1 + c ^ 2) ^ 2) from (Real.sqrt_sq hpos).symm]
    exact Real.sqrt_lt_sqrt (by positivity) hlt
  linarith

theorem pair_eig_root (D B r : ℝ) (hr : r ^ 2 = D ^ 2 + 4 * B ^ 2) :
    ((D - r) / 2) ^ 2 - D * ((D - r) / 2) - B ^ 2 = 0 := by
  linear_combination (1 / 4 : ℝ) * hr

theorem pair_gain_bound (D B r : ℝ) (hB : B ≠ 0) (hr0 : 0 ≤ r) (hr : r ^ 2 = D ^ 2 + 4 * B ^ 2) :
    (D - r) / 2 ≤ -B ^ 2 / (|D| + |B|) := by
  have hBpos : 0 < |B| := abs_pos.mpr hB
  have hDn : 0 ≤ |D| := abs_nonneg D
  have hden : 0 < |D| + |B| := by positivity
  have hDabs : D ^ 2 = |D| ^ 2 := (sq_abs D).symm
  have hBabs : B ^ 2 = |B| ^ 2 := (sq_abs B).symm
  have hr_ge : |D| ≤ r := by
    by_contra h; push_neg at h; nlinarith [sq_nonneg B]
  have hr_le : r ≤ |D| + 2 * |B| := by
    by_contra h; push_neg at h; nlinarith
  have h1 : D - r ≤ 0 := by linarith [le_abs_self D]
  have h2 : (D + r) / 2 ≤ |D| + |B| := by linarith [le_abs_self D]
  rw [le_div_iff₀ hden]
  nlinarith [mul_le_mul_of_nonpos_left h2 h1]

/-- For p < α the moment-restoration family diverges: ε^(1-α/p) → +∞ as ε → 0+. -/
theorem moment_family (α p : ℝ) (hp : 0 < p) (hpa : p < α) :
    Filter.Tendsto (fun ε : ℝ => ε ^ (1 - α / p)) (nhdsWithin 0 (Set.Ioi 0)) Filter.atTop := by
  have hneg : 1 - α / p < 0 := by
    have : 1 < α / p := by rw [lt_div_iff₀ hp]; linarith
    linarith
  exact tendsto_rpow_neg_nhdsGT_zero (y := 1 - α / p) hneg

end FneV
