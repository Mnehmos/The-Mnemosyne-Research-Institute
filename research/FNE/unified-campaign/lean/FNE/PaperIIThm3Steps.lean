import FNE.PaperIIIThm5Steps
/-!
# Paper II, Theorem 3: explicit steps of the uniform transition (S069)

Upper bounds: the boosted null time component `k₀ = [(2-δ)√ℓ + δ/√ℓ]/2` has
`ℓ(1+t)²/16 ≤ k₀² ≤ ℓ(1+t)²`, `t = δ/ℓ`; for the timelike plane `r = max(h, ℓ)` gives
`r + h²/r ≤ 2r` and `(r/ℓ)² ≍ (1 + h/ℓ)²`. Null-plane lower half: `|n_⊥|² = δ(2-δ)` and
`|n_⊥|/√ℓ ≤ √(2t)`. Timelike intermediate tilt: the rescaled radius
`R² = 2Z - X² - h²Z² - m²/(Eh)²`, the sheet weights `λ±/(Eh²) = 1/(1+√(1-h²)) + √(1-h²)Z ∓ R`,
their center values (at least `1/2`, separated by `≥ √15/2` for `h ≤ 1/4`), and the scales
`Eh² ≥ cT`, `Eh³ ≍ h²/ℓ`, `h²/ℓ⁴ ≥ (T/(1+T))² ℓ⁻²(1+h/ℓ)²`.

Not formalized: the packet constructions themselves (the S036/S035 ones give the rates on direction
sets away from tangency, `PaperIIThm3Lower`), the determinant-margin continuity, and the packing count.
-/

open Real

namespace FNE.PaperII.Thm3Steps

/-- Null plane: with `δ = 1 - n_z` and `t = δ/ℓ`, the transverse part obeys
`|n_⊥|² = δ(2 - δ)` and `|n_⊥|/√ℓ ≤ √(2t)`. -/
theorem null_perp_bound {nx ny nz l : ℝ} (hn : nx ^ 2 + ny ^ 2 + nz ^ 2 = 1) (hl : 0 < l) :
    nx ^ 2 + ny ^ 2 = (1 - nz) * (2 - (1 - nz)) ∧
      sqrt (nx ^ 2 + ny ^ 2) / sqrt l ≤ sqrt (2 * ((1 - nz) / l)) := by
  have hz : nz ^ 2 ≤ 1 := by nlinarith [sq_nonneg nx, sq_nonneg ny]
  have hz1 : nz ≤ 1 := by nlinarith [sq_nonneg (nz - 1)]
  have hz2 : -1 ≤ nz := by nlinarith [sq_nonneg (nz + 1)]
  refine ⟨by nlinarith, ?_⟩
  rw [← sqrt_div' _ hl.le]
  apply sqrt_le_sqrt
  rw [div_le_iff₀ hl, mul_comm 2, div_mul_eq_mul_div, div_mul_cancel₀ _ hl.ne']
  nlinarith

/-- Null plane upper bound: the boosted time component `k₀ = [(2-δ)√ℓ + δ/√ℓ]/2` satisfies
`ℓ(1+t)²/16 ≤ k₀² ≤ ℓ(1+t)²` for `0 ≤ δ ≤ 2`, `0 < ℓ ≤ 1`, `t = δ/ℓ`; so the isotropic cost
`ℓ⁻²` times `k₀²` is `≍ ℓ⁻¹(1+t)²`, the u = 0 rate of Theorem 3. -/
theorem null_time_component {δ l : ℝ} (hδ0 : 0 ≤ δ) (hδ2 : δ ≤ 2) (hl : 0 < l) (hl1 : l ≤ 1) :
    l * (1 + δ / l) ^ 2 / 16 ≤ (((2 - δ) * sqrt l + δ / sqrt l) / 2) ^ 2 ∧
      (((2 - δ) * sqrt l + δ / sqrt l) / 2) ^ 2 ≤ l * (1 + δ / l) ^ 2 := by
  set t := δ / l with ht
  have hs : 0 < sqrt l := sqrt_pos.mpr hl
  have hk : ((2 - δ) * sqrt l + δ / sqrt l) / 2 = sqrt l * (2 - δ + t) / 2 := by
    rw [ht]; field_simp; rw [sq_sqrt hl.le]; ring
  have ht0 : 0 ≤ t := div_nonneg hδ0 hl.le
  have hk2 : (sqrt l * (2 - δ + t) / 2) ^ 2 = l * (2 - δ + t) ^ 2 / 4 := by
    rw [div_pow, mul_pow, sq_sqrt hl.le]; norm_num
  rw [hk, hk2]
  have hlow : (1 + t) / 2 ≤ 2 - δ + t := by
    rcases le_or_gt δ 1 with h | h
    · linarith
    · have : δ ≤ t := by rw [ht, le_div_iff₀ hl]; nlinarith
      linarith
  constructor
  · have := pow_le_pow_left₀ (by linarith) hlow 2
    nlinarith
  · have hup : 2 - δ + t ≤ 2 * (1 + t) := by linarith
    have := pow_le_pow_left₀ (by linarith) hup 2
    nlinarith

/-- Timelike plane upper bound: with `r = max(h, ℓ)`, `k₀' ≤ r + h²/r ≤ 2r`, and
`(1 + h/ℓ)²/4 ≤ (r/ℓ)² ≤ (1 + h/ℓ)²`, giving the y = 0 rate `ℓ⁻²(1 + |n_y|/ℓ)²`. -/
theorem timelike_time_component {h l : ℝ} (hh : 0 ≤ h) (hl : 0 < l) :
    max h l + h ^ 2 / max h l ≤ 2 * max h l ∧
      (1 + h / l) ^ 2 / 4 ≤ (max h l / l) ^ 2 ∧ (max h l / l) ^ 2 ≤ (1 + h / l) ^ 2 := by
  have hr : 0 < max h l := lt_max_of_lt_right hl
  have hhr : h ≤ max h l := le_max_left _ _
  have hlr : l ≤ max h l := le_max_right _ _
  refine ⟨?_, ?_, ?_⟩
  · have : h ^ 2 / max h l ≤ max h l := by
      rw [div_le_iff₀ hr]; nlinarith
    linarith
  · have h1 : (1 + h / l) / 2 ≤ max h l / l := by
      rw [div_le_div_iff₀ (by norm_num) hl]
      have : (1 + h / l) * l = l + h := by field_simp
      nlinarith
    have := pow_le_pow_left₀ (by positivity) h1 2
    nlinarith
  · have h1 : max h l / l ≤ 1 + h / l := by
      rw [div_le_iff₀ hl, add_mul, div_mul_cancel₀ _ hl.ne', one_mul]
      rcases le_total h l with h' | h'
      · rw [max_eq_right h']; linarith
      · rw [max_eq_left h']; linarith
    exact pow_le_pow_left₀ (by positivity) h1 2

/-- Timelike plane at intermediate tilt: with `p_x = EhX`, `p_z = E(1 - h²Z)` on the shell
`E² = m² + p_x² + y_p² + p_z²`, the rescaled transverse momentum `R = |y_p|/(Eh)` obeys
`R² = 2Z - X² - h²Z² - m²/(Eh)²`. -/
theorem tilt_R_sq {E h X Z m yp : ℝ} (hE : 0 < E) (hh : 0 < h)
    (hshell : E ^ 2 = m ^ 2 + (E * h * X) ^ 2 + yp ^ 2 + (E * (1 - h ^ 2 * Z)) ^ 2) :
    (yp / (E * h)) ^ 2 = 2 * Z - X ^ 2 - h ^ 2 * Z ^ 2 - m ^ 2 / (E * h) ^ 2 := by
  have hEh : E * h ≠ 0 := by positivity
  field_simp
  nlinarith [hshell]

/-- The two sheet weights `λ± = E - h y_± - √(1-h²) p_z` with `y_± = ±|y_p|` satisfy
`λ±/(Eh²) = 1/(1 + √(1-h²)) + √(1-h²) Z ∓ R`. -/
theorem tilt_lambda {E h Z R : ℝ} (hE : 0 < E) (hh0 : 0 < h) (hh1 : h < 1) (s : ℝ) :
    (E - h * (s * (E * h * R)) - sqrt (1 - h ^ 2) * (E * (1 - h ^ 2 * Z))) / (E * h ^ 2)
      = 1 / (1 + sqrt (1 - h ^ 2)) + sqrt (1 - h ^ 2) * Z - s * R := by
  have hq : 0 < 1 - h ^ 2 := by nlinarith
  set q := sqrt (1 - h ^ 2) with hqdef
  have hq2 : q ^ 2 = 1 - h ^ 2 := sq_sqrt hq.le
  have hq0 : 0 ≤ q := sqrt_nonneg _
  have hden : 1 + q ≠ 0 := by positivity
  have key : 1 / (1 + q) = (1 - q) / h ^ 2 := by
    rw [div_eq_div_iff hden (by positivity)]; nlinarith
  rw [key]
  field_simp
  ring

/-- At the massless center `X = Z = 1`, `R = √(1-h²)`, and the two weights become
`1/(1+s)` and `1/(1+s) + 2s` with `s = √(1-h²)`: both are at least `1/2` and they are
separated by `2s ≥ √15/2` for `h ≤ 1/4`. -/
theorem tilt_center {h : ℝ} (hh0 : 0 ≤ h) (hh1 : h ≤ 1 / 4) :
    (sqrt (2 * 1 - 1 ^ 2 - h ^ 2 * 1 ^ 2) = sqrt (1 - h ^ 2)) ∧
      1 / 2 ≤ 1 / (1 + sqrt (1 - h ^ 2)) ∧
      sqrt 15 / 2 ≤ 2 * sqrt (1 - h ^ 2) := by
  refine ⟨by congr 1; ring, ?_, ?_⟩
  · have : sqrt (1 - h ^ 2) ≤ 1 := by
      rw [sqrt_le_one]; nlinarith
    rw [div_le_div_iff₀ (by norm_num) (by positivity)]; linarith
  · have : sqrt 15 / 4 ≤ sqrt (1 - h ^ 2) := by
      rw [show sqrt 15 / 4 = sqrt (15 / 16) by
        rw [sqrt_div' _ (by norm_num : (0:ℝ) ≤ 16), show (16:ℝ) = 4 ^ 2 by norm_num,
          sqrt_sq (by norm_num)]]
      apply sqrt_le_sqrt; nlinarith
    linarith

/-- Intermediate-tilt scales: for `E ∈ [c, 2c]/(hℓ)` and `h ≥ Tℓ`, `Eh² ≥ cT` (so measured offsets
move `X, Z` by `O(ε/(cT))`), the deficit per orbital `Eh³` lies in `[c h²/ℓ, 2c h²/ℓ]`, and
`ℓ⁻³ · h²/ℓ = h²/ℓ⁴ ≥ (T/(1+T))² ℓ⁻²(1 + h/ℓ)²`, the asserted rate. -/
theorem tilt_scales {c T h l E : ℝ} (hc : 0 < c) (hT : 0 < T) (hl : 0 < l) (hTh : T * l ≤ h)
    (hE1 : c / (h * l) ≤ E) (hE2 : E ≤ 2 * c / (h * l)) :
    c * T ≤ E * h ^ 2 ∧ c * h ^ 2 / l ≤ E * h ^ 3 ∧ E * h ^ 3 ≤ 2 * c * h ^ 2 / l ∧
      (T / (1 + T)) ^ 2 * ((1 + h / l) ^ 2 / l ^ 2) ≤ h ^ 2 / l ^ 4 := by
  have hh : 0 < h := lt_of_lt_of_le (by positivity) hTh
  have hhl : 0 < h * l := by positivity
  have e1 : c * h / l ≤ E * h ^ 2 := by
    have := mul_le_mul_of_nonneg_right hE1 (by positivity : (0:ℝ) ≤ h ^ 2)
    calc c * h / l = c / (h * l) * h ^ 2 := by field_simp
      _ ≤ _ := this
  have e2 : c * T ≤ c * h / l := by
    rw [le_div_iff₀ hl]; nlinarith
  refine ⟨e2.trans e1, ?_, ?_, ?_⟩
  · have := mul_le_mul_of_nonneg_right hE1 (by positivity : (0:ℝ) ≤ h ^ 3)
    calc c * h ^ 2 / l = c / (h * l) * h ^ 3 := by field_simp
      _ ≤ _ := this
  · have := mul_le_mul_of_nonneg_right hE2 (by positivity : (0:ℝ) ≤ h ^ 3)
    calc E * h ^ 3 ≤ 2 * c / (h * l) * h ^ 3 := this
      _ = 2 * c * h ^ 2 / l := by field_simp
  · have hk : T / (1 + T) * (1 + h / l) ≤ h / l := by
      have hTl : T ≤ h / l := by rw [le_div_iff₀ hl]; linarith
      rw [div_mul_eq_mul_div, div_le_iff₀ (by linarith)]
      nlinarith
    have := pow_le_pow_left₀ (by positivity) hk 2
    calc (T / (1 + T)) ^ 2 * ((1 + h / l) ^ 2 / l ^ 2) = (T / (1 + T) * (1 + h / l)) ^ 2 / l ^ 2 := by ring
      _ ≤ (h / l) ^ 2 / l ^ 2 := by gcongr
      _ = h ^ 2 / l ^ 4 := by field_simp

end FNE.PaperII.Thm3Steps
