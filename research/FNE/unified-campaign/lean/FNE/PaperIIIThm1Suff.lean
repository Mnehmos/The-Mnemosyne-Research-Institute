import FNE.PaperIIIThm4
/-!
# Paper III, Theorem 1 sufficiency: elementary steps (S062)

Draft 2.5, Section 3. These are the finite inequalities and identities that the
sufficiency and endpoint arguments use. The operator estimates (Schur tests, block
Hilbert–Schmidt bounds, second quantization) are not here.

* `geo_ratio`: `√(xy)/(√x+√y)² ≤ 1/4`, used before (5).
* `gram_split`: `(λ+λ')/2 − √(λλ') = (√λ−√λ')²/2`, the positive Gram term removed for
  tangent and parallel-null supports.
* `remainder_rational`: `(√λ−√λ')²(√λ+√λ')² = (λ−λ')²`, the rationalisation behind (5).
* `null_remainder`: `(√a−√a')² ≤ 2(1+|a−a'|)²/√((1+a)(1+a'))` for `a, a' ≥ 0`, with the
  explicit constant `C = 2` (paper: unnamed `C`), split at `a+a' = 1` exactly as the paper says.
* `lightfront_energy`: `E = a + (m²+|q|²)/(4a)` with `a = (E−p_z)/2`.
* `trial_band`: the neutral vector (6) on a finite band with weights `ω ≥ ω₀`: moment `U`,
  overlap `−√(UJ)`, and `‖f‖² ≤ U/ω₀^s`.
-/

open Real

namespace FNE.PaperIII.Thm1Suff

/-- `√(xy)/(√x + √y)² ≤ 1/4` for `x, y ≥ 0` (not both zero). -/
theorem geo_ratio {x y : ℝ} (hx : 0 ≤ x) (hy : 0 ≤ y) (hxy : 0 < x + y) :
    sqrt (x * y) / (sqrt x + sqrt y) ^ 2 ≤ 1 / 4 := by
  have hsx := sqrt_nonneg x; have hsy := sqrt_nonneg y
  have hpos : 0 < sqrt x + sqrt y := by
    rcases lt_or_eq_of_le hx with h | h
    · have := sqrt_pos.mpr h; linarith
    · subst h; simp at hxy; have := sqrt_pos.mpr hxy; simp; linarith
  rw [div_le_iff₀ (by positivity), sqrt_mul hx]
  nlinarith [sq_nonneg (sqrt x - sqrt y)]

/-- Gram split of the derivative multiplier:
`(λ + λ')/2 - √(λλ') = (√λ - √λ')²/2`. -/
theorem gram_split {l l' : ℝ} (hl : 0 ≤ l) (hl' : 0 ≤ l') :
    (l + l') / 2 - sqrt (l * l') = (sqrt l - sqrt l') ^ 2 / 2 := by
  rw [sqrt_mul hl]
  have h1 := sq_sqrt hl; have h2 := sq_sqrt hl'
  nlinarith

/-- Rationalised remainder: `(√λ - √λ')² (√λ + √λ')² = (λ - λ')²`. -/
theorem remainder_rational {l l' : ℝ} (hl : 0 ≤ l) (hl' : 0 ≤ l') :
    (sqrt l - sqrt l') ^ 2 * (sqrt l + sqrt l') ^ 2 = (l - l') ^ 2 := by
  have h1 := sq_sqrt hl; have h2 := sq_sqrt hl'
  have : (sqrt l - sqrt l') * (sqrt l + sqrt l') = l - l' := by nlinarith
  rw [← mul_pow, this]

/-- Parallel null supports: `(√a - √a')² ≤ 2(1 + |a - a'|)²/√((1+a)(1+a'))` for `a, a' ≥ 0`
(explicit constant `C = 2`). -/
theorem null_remainder {a a' : ℝ} (ha : 0 ≤ a) (ha' : 0 ≤ a') :
    (sqrt a - sqrt a') ^ 2 ≤ 2 * (1 + |a - a'|) ^ 2 / sqrt ((1 + a) * (1 + a')) := by
  have hS : 0 < sqrt ((1 + a) * (1 + a')) := sqrt_pos.mpr (by positivity)
  have hSle : sqrt ((1 + a) * (1 + a')) ≤ (2 + a + a') / 2 := by
    rw [sqrt_le_left (by positivity)]
    nlinarith [sq_nonneg (a - a')]
  rw [le_div_iff₀ hS]
  have h1 := sq_sqrt ha; have h2 := sq_sqrt ha'
  have h0a := sqrt_nonneg a; have h0b := sqrt_nonneg a'
  have hd : 0 ≤ |a - a'| := abs_nonneg _
  have hsq : (a - a') ^ 2 = |a - a'| ^ 2 := (sq_abs _).symm
  rcases le_or_gt 1 (a + a') with hbig | hsmall
  · -- (√a - √a')² (a + a') ≤ (a - a')²
    have hr : (sqrt a - sqrt a') ^ 2 * (a + a') ≤ (a - a') ^ 2 := by
      have e := remainder_rational ha ha'
      have : a + a' ≤ (sqrt a + sqrt a') ^ 2 := by nlinarith
      nlinarith [sq_nonneg (sqrt a - sqrt a')]
    -- √((1+a)(1+a')) ≤ (2 + a + a')/2 ≤ (3/2)(a + a')
    have hS2 : sqrt ((1 + a) * (1 + a')) ≤ 3 / 2 * (a + a') := by linarith
    have hX : 0 ≤ (sqrt a - sqrt a') ^ 2 := sq_nonneg _
    calc (sqrt a - sqrt a') ^ 2 * sqrt ((1 + a) * (1 + a'))
        ≤ (sqrt a - sqrt a') ^ 2 * (3 / 2 * (a + a')) := mul_le_mul_of_nonneg_left hS2 hX
      _ ≤ 3 / 2 * (a - a') ^ 2 := by nlinarith
      _ ≤ 2 * (1 + |a - a'|) ^ 2 := by rw [hsq]; nlinarith
  · -- small: (√a - √a')² ≤ max(a, a') < 1 and √(...) ≤ 2
    have hX : (sqrt a - sqrt a') ^ 2 ≤ 1 := by
      have : (sqrt a - sqrt a') ^ 2 ≤ a + a' := by nlinarith [mul_nonneg h0a h0b]
      linarith
    have hS2 : sqrt ((1 + a) * (1 + a')) ≤ 2 := by linarith
    have hX0 : 0 ≤ (sqrt a - sqrt a') ^ 2 := sq_nonneg _
    calc (sqrt a - sqrt a') ^ 2 * sqrt ((1 + a) * (1 + a'))
        ≤ 1 * 2 := mul_le_mul hX hS2 hS.le (by norm_num)
      _ ≤ 2 * (1 + |a - a'|) ^ 2 := by nlinarith

/-- Light-front energy: with `a = (E - p_z)/2 > 0` and `E² = m² + |q|² + p_z²`,
`E = a + (m² + |q|²)/(4a)`. -/
theorem lightfront_energy {E pz m q2 : ℝ} (hE : E ^ 2 = m ^ 2 + q2 + pz ^ 2)
    (ha : 0 < (E - pz) / 2) :
    E = (E - pz) / 2 + (m ^ 2 + q2) / (4 * ((E - pz) / 2)) := by
  have hne : E - pz ≠ 0 := by linarith
  field_simp
  nlinarith [hE]

/-- The trial vector (6) on a finite band: with weights `ω_i ≥ ω₀ > 0`,
`J = Σ B_i²/ω_i^s > 0` and `f_i = -√(U/J) B_i/ω_i^s`, the moment is exactly `U`,
the pair overlap is `-√(UJ)`, and `‖f‖² ≤ U/ω₀^s`. -/
theorem trial_band {ι : Type*} (I : Finset ι) (ω B : ι → ℝ) {U s ω₀ : ℝ}
    (hU : 0 ≤ U) (hω₀ : 0 < ω₀) (hω : ∀ i ∈ I, ω₀ ≤ ω i) (hs : 0 ≤ s)
    (hJ : 0 < ∑ i ∈ I, B i ^ 2 / ω i ^ s) :
    let J := ∑ i ∈ I, B i ^ 2 / ω i ^ s
    let f := fun i => -sqrt (U / J) * B i / ω i ^ s
    (∑ i ∈ I, ω i ^ s * f i ^ 2 = U) ∧
    (∑ i ∈ I, f i * B i = -sqrt (U * J)) ∧
    (∑ i ∈ I, f i ^ 2 ≤ U / ω₀ ^ s) := by
  intro J f
  have hwpos : ∀ i ∈ I, 0 < ω i ^ s := fun i hi => by
    have := lt_of_lt_of_le hω₀ (hω i hi); positivity
  have hUJ : sqrt (U / J) ^ 2 = U / J := sq_sqrt (div_nonneg hU hJ.le)
  refine ⟨?_, ?_, ?_⟩
  · have : ∀ i ∈ I, ω i ^ s * f i ^ 2 = U / J * (B i ^ 2 / ω i ^ s) := by
      intro i hi
      have := (hwpos i hi).ne'
      simp only [f]; field_simp; rw [hUJ]; field_simp
    rw [Finset.sum_congr rfl this, ← Finset.mul_sum]
    show U / J * J = U
    exact div_mul_cancel₀ U (show J ≠ 0 from hJ.ne')
  · have : ∀ i ∈ I, f i * B i = -sqrt (U / J) * (B i ^ 2 / ω i ^ s) := by
      intro i hi; simp only [f]; ring
    rw [Finset.sum_congr rfl this, ← Finset.mul_sum]
    have e : sqrt (U / J) * J = sqrt (U * J) := by
      rw [show U * J = (U / J) * J ^ 2 by field_simp, sqrt_mul (div_nonneg hU hJ.le),
        sqrt_sq hJ.le]
    show -sqrt (U / J) * J = -sqrt (U * J)
    rw [neg_mul, e]
  · have hb : ∀ i ∈ I, f i ^ 2 ≤ U / J * (B i ^ 2 / ω i ^ s) / ω₀ ^ s := by
      intro i hi
      have hw := hwpos i hi
      have hle : ω₀ ^ s ≤ ω i ^ s := Real.rpow_le_rpow hω₀.le (hω i hi) hs
      have h0 : 0 < ω₀ ^ s := by positivity
      have e : f i ^ 2 = U / J * (B i ^ 2 / ω i ^ s) / ω i ^ s := by
        simp only [f]; rw [div_pow, mul_pow, neg_sq, hUJ]; field_simp
      rw [e]
      apply div_le_div_of_nonneg_left _ h0 hle
      positivity
    calc ∑ i ∈ I, f i ^ 2 ≤ ∑ i ∈ I, U / J * (B i ^ 2 / ω i ^ s) / ω₀ ^ s :=
          Finset.sum_le_sum hb
      _ = U / ω₀ ^ s := by
          rw [← Finset.sum_div, ← Finset.mul_sum]
          show U / J * J / ω₀ ^ s = U / ω₀ ^ s
          rw [div_mul_cancel₀ U (show J ≠ 0 from hJ.ne')]

end FNE.PaperIII.Thm1Suff
