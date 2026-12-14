import FNE.PaperIVThm7Sharp
import Mathlib.Analysis.MeanInequalitiesPow
/-!
# Paper IV, Theorem 7: Schur test and graph-bound inequalities (S075)

The finite inequalities behind the two uniform estimates of the Thm 7 lower bound.

* `schur_test` : `(∑ u_x K_xy v_y)² ≤ (R ‖u‖²)(C ‖v‖²)` when the rows of `|K|` sum to at most
  `R` and the columns to at most `C` (Schur's test, "apply Schur's test").
* `sum_rpow_le` : `∑ E_i^a ≤ (∑ E_i)^a` for `a ≥ 1` ("use `∑ E_i^a ≤ H^a` for `a ≥ 1`").
* `sum_sq_sq_le` : `(∑ E_i²)² ≤ (∑ E_i)⁴`, the step `(∑ E_i²)² ≤ H⁴` of the graph bound.
* `exponent_split` : the pairing exponents `2 − s/2`, `s/2` sum to `2`.
* `jacobian_amgm` : `(E + E′)√(E E′) ≤ (E + E′)²/2`, bounding the number-kernel Jacobian factor.

Not here: the strip partition of `ŵ` and its trace-norm bounds, the change of variables to
`y = (E, (E − p_z)/2)`, and the CAR sums over legs and sectors.
-/

noncomputable section

namespace FNE.PaperIV.Thm7Schur

open Finset

/-- Schur's test: `|∑ u_x K_xy v_y| ≤ √(R C) ‖u‖ ‖v‖` when every row of `|K|` sums to at most `R`
and every column to at most `C` (stated in squared form). -/
theorem schur_test {X Y : Type*} [Fintype X] [Fintype Y] (K : X → Y → ℝ) (u : X → ℝ)
    (v : Y → ℝ) {R C : ℝ} (hR : ∀ x, ∑ y, |K x y| ≤ R) (hC : ∀ y, ∑ x, |K x y| ≤ C) :
    (∑ x, ∑ y, u x * K x y * v y) ^ 2 ≤ (R * ∑ x, u x ^ 2) * (C * ∑ y, v y ^ 2) := by
  have h0 : |∑ x, ∑ y, u x * K x y * v y| ≤ ∑ x, ∑ y, |K x y| * |u x| * |v y| := by
    refine (abs_sum_le_sum_abs _ _).trans (sum_le_sum fun x _ => ?_)
    refine (abs_sum_le_sum_abs _ _).trans (le_of_eq (sum_congr rfl fun y _ => ?_))
    rw [abs_mul, abs_mul]; ring
  -- Cauchy-Schwarz on the product index with weights |K|
  have hcs : (∑ x, ∑ y, |K x y| * |u x| * |v y|) ^ 2 ≤
      (∑ x, ∑ y, |K x y| * u x ^ 2) * (∑ x, ∑ y, |K x y| * v y ^ 2) := by
    simp_rw [← Fintype.sum_prod_type']
    have key := sum_mul_sq_le_sq_mul_sq (univ : Finset (X × Y))
      (fun p => √|K p.1 p.2| * |u p.1|) (fun p => √|K p.1 p.2| * |v p.2|)
    have e1 : ∀ p : X × Y, √|K p.1 p.2| * |u p.1| * (√|K p.1 p.2| * |v p.2|) =
        |K p.1 p.2| * |u p.1| * |v p.2| := fun p => by
      have := Real.mul_self_sqrt (abs_nonneg (K p.1 p.2))
      calc √|K p.1 p.2| * |u p.1| * (√|K p.1 p.2| * |v p.2|)
          = (√|K p.1 p.2| * √|K p.1 p.2|) * |u p.1| * |v p.2| := by ring
        _ = _ := by rw [this]
    have e2 : ∀ p : X × Y, (√|K p.1 p.2| * |u p.1|) ^ 2 = |K p.1 p.2| * u p.1 ^ 2 := fun p => by
      rw [mul_pow, Real.sq_sqrt (abs_nonneg _), sq_abs]
    have e3 : ∀ p : X × Y, (√|K p.1 p.2| * |v p.2|) ^ 2 = |K p.1 p.2| * v p.2 ^ 2 := fun p => by
      rw [mul_pow, Real.sq_sqrt (abs_nonneg _), sq_abs]
    simp_rw [e1, e2, e3] at key
    exact key
  have hA : ∑ x, ∑ y, |K x y| * u x ^ 2 ≤ R * ∑ x, u x ^ 2 := by
    rw [mul_sum]
    refine sum_le_sum fun x _ => ?_
    rw [← sum_mul]
    exact mul_le_mul_of_nonneg_right (hR x) (sq_nonneg _)
  have hB : ∑ x, ∑ y, |K x y| * v y ^ 2 ≤ C * ∑ y, v y ^ 2 := by
    rw [sum_comm, mul_sum]
    refine sum_le_sum fun y _ => ?_
    rw [← sum_mul]
    exact mul_le_mul_of_nonneg_right (hC y) (sq_nonneg _)
  have hA0 : 0 ≤ ∑ x, ∑ y, |K x y| * u x ^ 2 := by positivity
  have hB0 : 0 ≤ ∑ x, ∑ y, |K x y| * v y ^ 2 := by positivity
  calc (∑ x, ∑ y, u x * K x y * v y) ^ 2 = |∑ x, ∑ y, u x * K x y * v y| ^ 2 := (sq_abs _).symm
    _ ≤ (∑ x, ∑ y, |K x y| * |u x| * |v y|) ^ 2 := pow_le_pow_left₀ (abs_nonneg _) h0 2
    _ ≤ _ := hcs
    _ ≤ _ := mul_le_mul hA hB hB0 (hA0.trans hA)

/-- Leg sums: for `a ≥ 1` and nonnegative leg energies, `∑ E_i^a ≤ (∑ E_i)^a ≤ H^a`. -/
theorem sum_rpow_le {ι : Type*} (s : Finset ι) (E : ι → ℝ) (hE : ∀ i, 0 ≤ E i) {a : ℝ}
    (ha : 1 ≤ a) : ∑ i ∈ s, E i ^ a ≤ (∑ i ∈ s, E i) ^ a := by
  classical
  induction s using Finset.induction_on with
  | empty => simp [Real.zero_rpow (by linarith : a ≠ 0)]
  | insert j s hj ih =>
    rw [sum_insert hj, sum_insert hj]
    calc E j ^ a + ∑ i ∈ s, E i ^ a ≤ E j ^ a + (∑ i ∈ s, E i) ^ a := by linarith
      _ ≤ (E j + ∑ i ∈ s, E i) ^ a :=
        Real.add_rpow_le_rpow_add (hE j) (sum_nonneg fun i _ => hE i) ha

/-- The graph bound's squares: `(∑ E_i²)² ≤ (∑ E_i)⁴`. -/
theorem sum_sq_sq_le {ι : Type*} (s : Finset ι) (E : ι → ℝ) (hE : ∀ i, 0 ≤ E i) :
    (∑ i ∈ s, E i ^ 2) ^ 2 ≤ (∑ i ∈ s, E i) ^ 4 := by
  have h := sum_rpow_le s E hE (a := 2) (by norm_num)
  simp only [Real.rpow_two] at h
  have h0 : 0 ≤ ∑ i ∈ s, E i ^ 2 := sum_nonneg fun i _ => sq_nonneg _
  calc (∑ i ∈ s, E i ^ 2) ^ 2 ≤ ((∑ i ∈ s, E i) ^ 2) ^ 2 := pow_le_pow_left₀ h0 h 2
    _ = (∑ i ∈ s, E i) ^ 4 := by ring

/-- Weight splitting for the high block: with `α + β = 2`, `E^{-α} A E'^{-β}` bounded and the
exponents `2 - s/2`, `s/2` of the pairing are such a split. -/
theorem exponent_split (s : ℝ) : (2 - s / 2) + s / 2 = 2 := by ring

/-- The number-kernel Jacobian bound: `(E + E')√(E E') ≤ (E + E')²/2`, so with weights
`E^{-α} E'^{-β}` (`α + β = 2`) the high block is bounded by a polynomial in the ratio. -/
theorem jacobian_amgm {E E' : ℝ} (h : 0 ≤ E) (h' : 0 ≤ E') :
    (E + E') * √(E * E') ≤ (E + E') ^ 2 / 2 := by
  have hs : √(E * E') ≤ (E + E') / 2 := by
    rw [Real.sqrt_le_left (by linarith)]
    nlinarith [sq_nonneg (E - E')]
  have : 0 ≤ E + E' := by linarith
  nlinarith

end FNE.PaperIV.Thm7Schur
