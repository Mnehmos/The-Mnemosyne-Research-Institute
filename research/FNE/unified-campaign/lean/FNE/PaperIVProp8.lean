import FNE.PaperIVProp3

/-!
# Paper IV, Proposition 8 (abstract steps, S058b)

The crossing error bound `‖C - Y C X‖ ≤ (1 + x)‖V‖ + ‖K - Y K X‖` for
`C = V + K`, `‖Y‖ ≤ 1`, `‖X‖ ≤ x` in any normed ring (the paper takes
`x = √(1+ε_j)` and `‖V‖ ≤ √(2Lc)`, the strip case being `V = 0`), the bin-ratio
bound, the order of limits (fix small `c`, then increase `j`), and convergence of
a finite sum of vanishing errors.

Not formalized: the trace-norm and Hilbert–Schmidt compression errors of the
actual kernels, the auxiliary input space, and the dilation comparison.
-/

namespace FNE.PaperIV.Prop8

variable {A : Type*} [NormedRing A]

/-- Paper IV Prop. 8, crossing error: for `C = V + K` and compressions with
`‖Y‖ ≤ 1`, `‖X‖ ≤ x`, `‖C - Y C X‖ ≤ (1 + x)‖V‖ + ‖K - Y K X‖`. -/
theorem crossing_error {V K X Y : A} {x : ℝ} (hY : ‖Y‖ ≤ 1) (hX : ‖X‖ ≤ x) :
    ‖(V + K) - Y * (V + K) * X‖ ≤ (1 + x) * ‖V‖ + ‖K - Y * K * X‖ := by
  have e : (V + K) - Y * (V + K) * X = (V - Y * V * X) + (K - Y * K * X) := by
    noncomm_ring
  rw [e]
  refine (norm_add_le _ _).trans (add_le_add ?_ le_rfl)
  have hx : 0 ≤ x := (norm_nonneg X).trans hX
  have h1 : ‖Y * V * X‖ ≤ ‖V‖ * x := by
    calc ‖Y * V * X‖ ≤ ‖Y‖ * ‖V‖ * ‖X‖ := by
          refine (norm_mul_le _ _).trans ?_
          exact mul_le_mul_of_nonneg_right (norm_mul_le _ _) (norm_nonneg _)
      _ ≤ 1 * ‖V‖ * x := by
          apply mul_le_mul (mul_le_mul_of_nonneg_right hY (norm_nonneg _)) hX
            (norm_nonneg _) (by positivity)
      _ = ‖V‖ * x := by ring
  calc ‖V - Y * V * X‖ ≤ ‖V‖ + ‖Y * V * X‖ := norm_sub_le _ _
    _ ≤ ‖V‖ + ‖V‖ * x := add_le_add le_rfl h1
    _ = (1 + x) * ‖V‖ := by ring

/-- Bin ratio: if `E ≤ (1+ε) E'` with `E' > 0` then `√(E/E') ≤ √(1+ε)`. -/
theorem bin_ratio {E E' ε : ℝ} (hE' : 0 < E') (h : E ≤ (1 + ε) * E') :
    Real.sqrt (E / E') ≤ Real.sqrt (1 + ε) := by
  apply Real.sqrt_le_sqrt
  rw [div_le_iff₀ hE']
  exact h

/-- Paper IV Prop. 8, order of limits: if the error is bounded by
`a c + b c j` where `a c → 0` as `c → 0⁺` and, for each fixed `c > 0`,
`b c j → 0` as `j → ∞`, then the infimum over `c > 0` tends to zero:
for every `ε > 0` there is `J` with, for all `j ≥ J`, some `c > 0` giving error `< ε`. -/
theorem fix_c_then_j {a : ℝ → ℝ} {b err : ℝ → ℕ → ℝ}
    (hbound : ∀ c, 0 < c → ∀ j, err c j ≤ a c + b c j)
    (ha : ∀ ε, 0 < ε → ∃ c, 0 < c ∧ a c < ε)
    (hb : ∀ c, 0 < c → ∀ ε, 0 < ε → ∃ J, ∀ j, J ≤ j → b c j < ε) :
    ∀ ε, 0 < ε → ∃ J, ∀ j, J ≤ j → ∃ c, 0 < c ∧ err c j < ε := by
  intro ε hε
  obtain ⟨c, hc, hac⟩ := ha (ε / 2) (by linarith)
  obtain ⟨J, hJ⟩ := hb c hc (ε / 2) (by linarith)
  refine ⟨J, fun j hj => ⟨c, hc, ?_⟩⟩
  have := hbound c hc j
  have := hJ j hj
  linarith

/-- Summed errors: if finitely many error sequences each tend to zero, so does
their sum (used for the low-kernel, high-block and crossing errors together). -/
theorem sum_errors_tendsto {ι : Type*} (s : Finset ι) (e : ι → ℕ → ℝ)
    (h : ∀ i ∈ s, Filter.Tendsto (e i) Filter.atTop (nhds 0)) :
    Filter.Tendsto (fun j => ∑ i ∈ s, e i j) Filter.atTop (nhds 0) := by
  have := tendsto_finsetSum s h
  simpa using this

end FNE.PaperIV.Prop8
