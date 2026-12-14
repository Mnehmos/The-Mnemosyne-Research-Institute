/-
# Paper III (draft 2.1): energy moments and the cost of negative null stress

Formalized here (no `sorry`, no axiom):
* `rpow_add_le` / `sum_rpow_le` : the two elementary inequalities behind Eq. (4):
   (x+y)^s ≤ 2^{s-1}(x^s+y^s) and Σ xᵢ^s ≤ (Σ xᵢ)^s for s ≥ 1 (so dΓ(E^s) ≤ H^s configuration-wise).
* `pair_mean_le` / `pair_mean_optimizer` : Cauchy–Schwarz bound on the pair mean and the vector that
   attains it (the f of Eq. (6) in abstract Hilbert-space form).
* `neutral_vector_mean` : the interference of √(1-‖f‖²)|0⟩ + f|pair⟩ is -2√(U J)√(1-‖f‖²).
* `rare_event_unbounded` : proof-guide p.3: probability U/E at energy E keeps mean energy U while a
   deficit growing like E² contributes U·E, unbounded.
* `gram_det` : §3.1: the matrix (uᵢvⱼ + vᵢuⱼ)/2 has determinant -(u₁v₂ - u₂v₁)²/4.
* `angular_moment` : the moment ∫_{-1}^{1} x²(1-b²x²) dx = 2/3 - 2b²/5 behind Eq. (3).
* `ball_integral` : ∫_{-1}^{1} π(1-y²)(1-y)⁴ dy = 64π/21 (point support, §5).
* `exact_price_supporting_line` : Proposition 3 (exact price for mean energy), in a simplified form that
   uses only convexity under mixing and the vacuum point. See `exact_price` for the equality.
Not formalized: Theorem 1's case table (block Schur/Hilbert–Schmidt estimates), Proposition 1, Theorem 2,
Proposition 2 (sharp asymptotics), and the second-quantization bridges.
-/
import Mathlib.Analysis.MeanInequalitiesPow
import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Analysis.SpecialFunctions.Integrals.Basic

open Real NNReal

noncomputable section

namespace FNE.PaperIII

theorem rpow_add_le (x y : ℝ≥0) {s : ℝ} (hs : 1 ≤ s) :
    (x + y) ^ s ≤ 2 ^ (s - 1) * (x ^ s + y ^ s) :=
  NNReal.rpow_add_le_mul_rpow_add_rpow x y hs

theorem sum_rpow_le {ι : Type*} (t : Finset ι) (x : ι → ℝ≥0) {s : ℝ} (hs : 1 ≤ s) :
    ∑ i ∈ t, x i ^ s ≤ (∑ i ∈ t, x i) ^ s :=
  NNReal.sum_rpow_le_rpow_sum t x hs

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-- |⟨B, f⟩| ≤ √U ‖B‖ whenever ‖f‖² ≤ U. -/
theorem pair_mean_le (B f : E) (U : ℝ) (hf : ‖f‖ ^ 2 ≤ U) : |inner ℝ B f| ≤ √U * ‖B‖ := by
  have h1 : |inner ℝ B f| ≤ ‖B‖ * ‖f‖ := abs_real_inner_le_norm B f
  have h2 : ‖f‖ ≤ √U := Real.le_sqrt_of_sq_le hf
  nlinarith [norm_nonneg B, norm_nonneg f]

/-- The bound is attained by f = -(√U/‖B‖) B. -/
theorem pair_mean_optimizer (B : E) (hB : B ≠ 0) (U : ℝ) (hU : 0 ≤ U) :
    let f := -(√U / ‖B‖) • B
    ‖f‖ ^ 2 = U ∧ inner ℝ B f = -(√U * ‖B‖) := by
  intro f
  have hn : 0 < ‖B‖ := norm_pos_iff.2 hB
  constructor
  · simp only [f, norm_neg, norm_smul, Real.norm_eq_abs, abs_div, abs_of_nonneg (Real.sqrt_nonneg U),
      abs_of_pos hn]
    field_simp; rw [Real.sq_sqrt hU]
  · simp only [f, inner_smul_right, real_inner_self_eq_norm_sq]
    field_simp

/-- Eq. (6): with J = ‖B‖² and a pair amplitude of norm n = ‖f‖² < 1 attaining the optimum,
the interference term 2√(1-n)·⟨B,f⟩ equals -2√(U J)√(1-n). -/
theorem neutral_vector_mean (U J n : ℝ) (hU : 0 ≤ U) (_hJ : 0 ≤ J) :
    2 * √(1 - n) * (-(√U * √J)) = -2 * √(U * J) * √(1 - n) := by
  rw [Real.sqrt_mul hU]; ring

/-- Proof-guide p.3: mixing a state of energy E (deficit cE²) with vacuum at probability U/E. -/
theorem rare_event_unbounded (U c : ℝ) (hU : 0 < U) (hc : 0 < c) (M : ℝ) :
    ∃ E : ℝ, U < E ∧ (U / E) * E = U ∧ M < (U / E) * (c * E ^ 2) := by
  obtain ⟨E, hE⟩ := exists_gt (max U (M / (U * c)))
  have hEU : U < E := lt_of_le_of_lt (le_max_left _ _) hE
  have hE0 : 0 < E := hU.trans hEU
  refine ⟨E, hEU, by field_simp, ?_⟩
  have hM : M / (U * c) < E := lt_of_le_of_lt (le_max_right _ _) hE
  have : (U / E) * (c * E ^ 2) = U * c * E := by field_simp
  rw [this]; rw [div_lt_iff₀ (by positivity)] at hM; linarith

/-- §3.1: Gram-type matrix (uᵢvⱼ + vᵢuⱼ)/2. -/
theorem gram_det (u₁ u₂ v₁ v₂ : ℝ) :
    (u₁ * v₁ + v₁ * u₁) / 2 * ((u₂ * v₂ + v₂ * u₂) / 2) - ((u₁ * v₂ + v₁ * u₂) / 2) ^ 2
      = -(u₁ * v₂ - u₂ * v₁) ^ 2 / 4 := by ring

theorem angular_moment (b : ℝ) : ∫ x in (-1:ℝ)..1, x ^ 2 * (1 - b ^ 2 * x ^ 2) = 2/3 - 2 * b ^ 2 / 5 := by
  have : (fun x : ℝ => x ^ 2 * (1 - b ^ 2 * x ^ 2)) = fun x => x ^ 2 - b ^ 2 * x ^ 4 := by
    funext x; ring
  rw [this, intervalIntegral.integral_sub, intervalIntegral.integral_const_mul, integral_pow, integral_pow]
  · norm_num; ring
  · exact (continuous_pow 2).intervalIntegrable _ _
  · exact (continuous_const.mul (continuous_pow 4)).intervalIntegrable _ _

/-- Coefficients of (1 - y²)(1 - y)⁴ = 1 - 4y + 5y² - 5y⁴ + 4y⁵ - y⁶. -/
def ballCoeff (i : ℕ) : ℝ := [1, -4, 5, 0, -5, 4, -1].getD i 0

theorem ball_integral : ∫ y in (-1:ℝ)..1, π * (1 - y ^ 2) * (1 - y) ^ 4 = 64 * π / 21 := by
  have h : (fun y : ℝ => π * (1 - y ^ 2) * (1 - y) ^ 4) =
      fun y => π * ∑ i ∈ Finset.range 7, ballCoeff i * y ^ i := by
    funext y; simp [Finset.sum_range_succ, ballCoeff]; ring
  rw [h, intervalIntegral.integral_const_mul, intervalIntegral.integral_finsetSum (f := fun i x => ballCoeff i * x ^ i)
    (fun i _ => (continuous_const.mul (continuous_pow i)).intervalIntegrable _ _)]
  simp [intervalIntegral.integral_const_mul, integral_pow, Finset.sum_range_succ, ballCoeff]
  ring

/-! ## Proposition 3: an exact price for mean energy

`S` is the set of achievable pairs (h, x) = (⟨H⟩, -⟨T(F)⟩). It is closed under mixing (convex),
contains the vacuum (0, 0), and has h ≥ 0. If every state with h ≤ U has deficit ≤ D, then there is a
price c ≥ 0 with x - c·h ≤ D - c·U for every state. Combined with the trivial converse this is
D₁(U) = inf_c (cU + p(c)), attained. The paper's proof goes through concavity of D₁ and a supporting
slope; this version needs only the mixing chord through budget U. -/
theorem exact_price_supporting_line (S : Set (ℝ × ℝ))
    (hconv : ∀ p ∈ S, ∀ q ∈ S, ∀ θ : ℝ, 0 ≤ θ → θ ≤ 1 → (θ * p.1 + (1 - θ) * q.1, θ * p.2 + (1 - θ) * q.2) ∈ S)
    (hvac : ((0:ℝ), (0:ℝ)) ∈ S) (U D : ℝ) (hU : 0 < U)
    (hD : ∀ p ∈ S, p.1 ≤ U → p.2 ≤ D) :
    ∃ c : ℝ, 0 ≤ c ∧ ∀ p ∈ S, p.2 - c * p.1 ≤ D - c * U := by
  -- slopes from (U, D) to states above budget
  let A : Set ℝ := insert 0 {t | ∃ p ∈ S, U < p.1 ∧ t = (p.2 - D) / (p.1 - U)}
  -- every such slope is at most (D - x₁)/(U - h₁) for every state below budget (chord through U)
  have key : ∀ p ∈ S, U < p.1 → ∀ q ∈ S, q.1 < U → (p.2 - D) / (p.1 - U) ≤ (D - q.2) / (U - q.1) := by
    intro p hp hpU q hq hqU
    set θ := (p.1 - U) / (p.1 - q.1)
    have hden : 0 < p.1 - q.1 := by linarith
    have hθ0 : 0 ≤ θ := div_nonneg (by linarith) hden.le
    have hθ1 : θ ≤ 1 := (div_le_one hden).2 (by linarith)
    have hmix := hconv q hq p hp θ hθ0 hθ1
    have hE : θ * q.1 + (1 - θ) * p.1 = U := by simp only [θ]; field_simp; ring
    have hle := hD _ hmix (le_of_eq hE)
    simp only at hle
    rw [div_le_div_iff₀ (by linarith) (by linarith)]
    have : θ * q.2 + (1 - θ) * p.2 ≤ D := hle
    simp only [θ] at this
    rw [show (p.1 - U) / (p.1 - q.1) * q.2 + (1 - (p.1 - U) / (p.1 - q.1)) * p.2
        = ((p.1 - U) * q.2 + (U - q.1) * p.2) / (p.1 - q.1) by field_simp; ring,
      div_le_iff₀ hden] at this
    nlinarith
  have hvacD : (0:ℝ) ≤ D := hD _ hvac hU.le
  have hbdd : BddAbove A := by
    refine ⟨D / U, ?_⟩
    rintro t (rfl | ⟨p, hp, hpU, rfl⟩)
    · exact div_nonneg hvacD hU.le
    · have := key p hp hpU _ hvac hU; simpa using this
  refine ⟨sSup A, le_csSup hbdd (Set.mem_insert _ _), ?_⟩
  intro p hp
  rcases lt_trichotomy p.1 U with hlt | heq | hgt
  · -- below budget: sSup A ≤ (D - x)/(U - h)
    have hb : sSup A ≤ (D - p.2) / (U - p.1) := by
      apply csSup_le ⟨0, Set.mem_insert _ _⟩
      rintro t (rfl | ⟨q, hq, hqU, rfl⟩)
      · exact div_nonneg (by linarith [hD p hp hlt.le]) (by linarith)
      · exact key q hq hqU p hp hlt
    rw [le_div_iff₀ (by linarith)] at hb
    nlinarith
  · have := hD p hp heq.le; rw [heq]; linarith
  · have hs : (p.2 - D) / (p.1 - U) ≤ sSup A := le_csSup hbdd (Set.mem_insert_of_mem _ ⟨p, hp, hgt, rfl⟩)
    rw [div_le_iff₀ (by linarith)] at hs
    nlinarith

/-- The trivial converse: any price c gives the upper estimate D₁(U) ≤ cU + p(c). -/
theorem exact_price_upper (S : Set (ℝ × ℝ)) (c P U : ℝ) (hc : 0 ≤ c)
    (hP : ∀ p ∈ S, p.2 - c * p.1 ≤ P) : ∀ p ∈ S, p.1 ≤ U → p.2 ≤ c * U + P := by
  intro p hp hpU; have := hP p hp; nlinarith

end FNE.PaperIII
