import FNE.PaperIIThm3Steps
import Mathlib.Analysis.Normed.Operator.BanachSteinhaus
/-!
# Paper IV, Theorem 3: the uniform boundedness step giving `K_L` (S070)

On a capped input space, pointwise bounded truncated crossing maps `T_R` (integer `R`) are uniformly
bounded (Banach–Steinhaus); compatibility under projection (`‖T_R x‖` nondecreasing in `R`) extends
the bound to every real cutoff; conversely unbounded norms give one input with unbounded outputs.
For `m > 0` a uniform norm bound is absorbed into `(K²/m)E`, and on the low space the one-dimensional
trace test is a uniform norm bound `(B + cL)`. With `PaperIVClaim` and `PaperIVThm3` this supplies the
constant `K_L` that the necessity proof assumes, once the capped crossing maps are given as bounded
operators on a Banach space.

Not formalized: the construction of the capped Fock space and of the truncated crossing maps as
bounded operators, and the compact-band boundedness argument.
-/

namespace FNE.PaperIV.Thm3UB

/-- Paper IV Thm 3, uniform boundedness: on a capped input space (any Banach space), if the truncated
crossing maps `T_R` (integer `R`) have bounded outputs on every input vector, their norms are bounded
uniformly in `R`. -/
theorem uniform_cap_bound {E F : Type*} [NormedAddCommGroup E] [NormedSpace ℂ E] [CompleteSpace E]
    [NormedAddCommGroup F] [NormedSpace ℂ F] (T : ℕ → E →L[ℂ] F)
    (h : ∀ x, ∃ C, ∀ n, ‖T n x‖ ≤ C) : ∃ K, ∀ n, ‖T n‖ ≤ K :=
  banach_steinhaus h

/-- With compatibility under projection (`‖T_R x‖` nondecreasing in `R`), the integer bound
extends to every real cutoff `R ≥ 0`. -/
theorem uniform_cap_bound_real {E F : Type*} [NormedAddCommGroup E] [NormedSpace ℂ E] [CompleteSpace E]
    [NormedAddCommGroup F] [NormedSpace ℂ F] (T : ℝ → E →L[ℂ] F)
    (hmono : ∀ R R' x, R ≤ R' → ‖T R x‖ ≤ ‖T R' x‖)
    (h : ∀ x, ∃ C, ∀ n : ℕ, ‖T n x‖ ≤ C) : ∃ K, ∀ R, 0 ≤ R → ‖T R‖ ≤ K := by
  obtain ⟨K, hK⟩ := banach_steinhaus (g := fun n : ℕ => T n) h
  refine ⟨max K 0, fun R hR => ?_⟩
  apply ContinuousLinearMap.opNorm_le_bound _ (le_max_right _ _)
  intro x
  have h1 := hmono R (⌈R⌉₊ : ℝ) x (Nat.le_ceil R)
  have h2 := (T (⌈R⌉₊ : ℝ)).le_opNorm x
  have h3 : ‖T (⌈R⌉₊ : ℝ)‖ ≤ max K 0 := (hK ⌈R⌉₊).trans (le_max_left _ _)
  calc ‖T R x‖ ≤ ‖T (⌈R⌉₊ : ℝ) x‖ := h1
    _ ≤ ‖T (⌈R⌉₊ : ℝ)‖ * ‖x‖ := h2
    _ ≤ max K 0 * ‖x‖ := mul_le_mul_of_nonneg_right h3 (norm_nonneg _)

/-- Conversely, if the norms are unbounded some single input has unbounded truncated outputs
(the vector built by exhaustion). -/
theorem exists_bad_vector {E F : Type*} [NormedAddCommGroup E] [NormedSpace ℂ E] [CompleteSpace E]
    [NormedAddCommGroup F] [NormedSpace ℂ F] (T : ℕ → E →L[ℂ] F)
    (hun : ∀ K, ∃ n, K < ‖T n‖) : ∃ x, ∀ C, ∃ n, C < ‖T n x‖ := by
  by_contra hc
  push Not at hc
  obtain ⟨K, hK⟩ := banach_steinhaus (g := T) hc
  obtain ⟨n, hn⟩ := hun K
  exact absurd (hK n) (not_le.mpr hn)

variable {V : Type*} [NormedAddCommGroup V]

/-- For `m > 0` a uniform norm bound is absorbed into the energy: if `‖Cf‖ ≤ K‖f‖` and
`⟨f, Ef⟩ ≥ m‖f‖²`, then `‖Cf‖² ≤ (K²/m)⟨f, Ef⟩`, so `tr[C†C - (K²/m)E]₊ = 0`. -/
theorem absorb_mass {W : Type*} [NormedAddCommGroup W] (C : V → W) (q : V → ℝ) {K m : ℝ} (hm : 0 < m)
    (hC : ∀ f, ‖C f‖ ≤ K * ‖f‖) (hq : ∀ f, m * ‖f‖ ^ 2 ≤ q f) (f : V) :
    ‖C f‖ ^ 2 ≤ K ^ 2 / m * q f := by
  have h1 : ‖C f‖ ^ 2 ≤ K ^ 2 * ‖f‖ ^ 2 := by
    have := pow_le_pow_left₀ (norm_nonneg _) (hC f) 2
    rwa [mul_pow] at this
  have h2 : K ^ 2 * ‖f‖ ^ 2 ≤ K ^ 2 / m * q f := by
    rw [div_mul_eq_mul_div, le_div_iff₀ hm]
    have := mul_le_mul_of_nonneg_left (hq f) (sq_nonneg K)
    nlinarith
  linarith

/-- On the low space (`⟨f, Ef⟩ ≤ L‖f‖²`) the one-dimensional form of the trace test,
`‖Cf‖² ≤ B‖f‖² + c⟨f, Ef⟩`, is a uniform norm bound `‖Cf‖² ≤ (B + cL)‖f‖²`. -/
theorem low_norm_bound {W : Type*} [NormedAddCommGroup W] (C : V → W) (q : V → ℝ) {B c L : ℝ}
    (hc : 0 ≤ c) (htest : ∀ f, ‖C f‖ ^ 2 ≤ B * ‖f‖ ^ 2 + c * q f)
    (hlow : ∀ f, q f ≤ L * ‖f‖ ^ 2) (f : V) : ‖C f‖ ^ 2 ≤ (B + c * L) * ‖f‖ ^ 2 := by
  have := mul_le_mul_of_nonneg_left (hlow f) hc
  nlinarith [htest f]

end FNE.PaperIV.Thm3UB
