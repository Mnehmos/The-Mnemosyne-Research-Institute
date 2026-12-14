/-
Paper II (draft 2.5), Theorem 4, the field-level estimates behind
  T = dΓ(P) + V,  V = -dΓ(K) + B(B),  ‖V‖ ≤ ‖K‖₁ + 2‖B‖₁,
and the compression remainder δ_j, in state form on the continuum CAR field:
* every pair term a†(x)a†(y) + a(y)a(x) has expectation at most 2‖x‖‖y‖ in any state;
* for rank-one decompositions K = Σ|u_k⟩⟨u_k|, B = Σ|x_k⟩⟨y_k| the expectation of V is at
  most Σ‖u_k‖² + 2Σ‖x_k‖‖y_k‖ in absolute value (trace norms are the infima of these sums);
* replacing x, y by compressed x', y' changes a pair expectation by at most
  2(‖x - x'‖‖y‖ + ‖x'‖‖y - y'‖), and a number term by at most ‖u - u'‖‖u‖ + ‖u'‖‖u - u'‖
  (the paper's ‖D - XDY‖₁ ≤ ∫ (‖(1-X)u‖‖v‖ + ‖u‖‖(1-Y)v‖) d|μ| with ‖Xu‖ ≤ ‖u‖).
The spectral sandwich ℓ_j - δ_j ≤ inf spec T ≤ q_j itself is not formalized here.
-/
import FNE.ContinuumCAR

open scoped ComplexOrder BigOperators InnerProductSpace
open FNE.CAR

set_option linter.unusedSectionVars false

namespace FNE.ContinuumCAR.CARField

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℂ E]
variable {𝒜 : Type*} [Ring 𝒜] [StarRing 𝒜] [Algebra ℂ 𝒜] [StarModule ℂ 𝒜]
variable (F : CARField E 𝒜) (ρ : State 𝒜)

/-- The pair term a†(x) a†(y) + a(y) a(x). -/
def pairOp (x y : E) : 𝒜 := F.ad x * F.ad y + F.a y * F.a x

lemma pairOp_add_left (x x' y : E) : F.pairOp (x + x') y = F.pairOp x y + F.pairOp x' y := by
  simp only [pairOp, map_add, F.a_add, add_mul, mul_add]; abel

lemma pairOp_add_right (x y y' : E) : F.pairOp x (y + y') = F.pairOp x y + F.pairOp x y' := by
  simp only [pairOp, map_add, F.a_add, add_mul, mul_add]; abel

theorem pair_norm_le (f g : E) : ‖ρ.ω (F.a g * F.a f)‖ ≤ ‖f‖ * ‖g‖ := by
  have h := F.pair_le ρ f g
  have h2 := F.occ_le ρ f
  have : ‖ρ.ω (F.a g * F.a f)‖ ^ 2 ≤ (‖f‖ * ‖g‖) ^ 2 := by
    calc _ ≤ F.occ ρ f * ‖g‖ ^ 2 := h
      _ ≤ ‖f‖ ^ 2 * ‖g‖ ^ 2 := mul_le_mul_of_nonneg_right h2 (sq_nonneg _)
      _ = _ := by ring
  exact (pow_le_pow_iff_left₀ (norm_nonneg _) (by positivity) two_ne_zero).1 this

theorem pairc_norm_le (x y : E) : ‖ρ.ω (F.ad x * F.ad y)‖ ≤ ‖x‖ * ‖y‖ := by
  have : ρ.ω (F.ad x * F.ad y) = star (ρ.ω (F.a y * F.a x)) := by
    rw [← ρ.map_star, star_mul, F.star_a, F.star_a]
  rw [this, norm_star]
  exact F.pair_norm_le ρ x y

theorem pairOp_norm_le (x y : E) : ‖ρ.ω (F.pairOp x y)‖ ≤ 2 * (‖x‖ * ‖y‖) := by
  rw [pairOp, map_add]
  calc _ ≤ ‖ρ.ω (F.ad x * F.ad y)‖ + ‖ρ.ω (F.a y * F.a x)‖ := norm_add_le _ _
    _ ≤ ‖x‖ * ‖y‖ + ‖x‖ * ‖y‖ := add_le_add (F.pairc_norm_le ρ x y) (F.pair_norm_le ρ x y)
    _ = _ := by ring

/-- Pair creation plus annihilation for B = Σ |x_k⟩⟨y_k|: |⟨B(B)⟩| ≤ 2 Σ ‖x_k‖‖y_k‖. -/
theorem pairSum_norm_le {ι : Type*} (s : Finset ι) (x y : ι → E) :
    ‖ρ.ω (∑ k ∈ s, F.pairOp (x k) (y k))‖ ≤ 2 * ∑ k ∈ s, ‖x k‖ * ‖y k‖ := by
  rw [map_sum, Finset.mul_sum]
  exact (norm_sum_le _ _).trans (Finset.sum_le_sum fun k _ => F.pairOp_norm_le ρ _ _)

/-- dΓ(K) for K = Σ |u_k⟩⟨u_k|. -/
def dG {ι : Type*} (s : Finset ι) (u : ι → E) : 𝒜 := ∑ k ∈ s, F.ad (u k) * F.a (u k)

/-- 0 ≤ ⟨dΓ(K)⟩ ≤ tr K. -/
theorem dG_bounds {ι : Type*} (s : Finset ι) (u : ι → E) :
    0 ≤ (ρ.ω (F.dG s u)).re ∧ (ρ.ω (F.dG s u)).re ≤ ∑ k ∈ s, ‖u k‖ ^ 2 := by
  simp only [dG, map_sum, Complex.re_sum]
  exact ⟨Finset.sum_nonneg fun k _ => F.occ_nonneg ρ (u k),
    Finset.sum_le_sum fun k _ => F.occ_le ρ (u k)⟩

/-- |⟨V⟩| ≤ ‖K‖₁ + 2‖B‖₁ for V = -dΓ(K) + B(B), in rank-one form. -/
theorem V_bound {ι κ : Type*} (s : Finset ι) (u : ι → E) (t : Finset κ) (x y : κ → E) :
    |(ρ.ω (-F.dG s u + ∑ k ∈ t, F.pairOp (x k) (y k))).re|
      ≤ ∑ k ∈ s, ‖u k‖ ^ 2 + 2 * ∑ k ∈ t, ‖x k‖ * ‖y k‖ := by
  obtain ⟨h0, h1⟩ := F.dG_bounds ρ s u
  have hp := (Complex.abs_re_le_norm _).trans (F.pairSum_norm_le ρ t x y)
  rw [map_add, map_neg, Complex.add_re, Complex.neg_re]
  rw [abs_le] at hp ⊢
  constructor <;> linarith [hp.1, hp.2]

/-- Compression of a pair term. -/
theorem pairOp_compress (x y x' y' : E) :
    ‖ρ.ω (F.pairOp x y) - ρ.ω (F.pairOp x' y')‖
      ≤ 2 * (‖x - x'‖ * ‖y‖ + ‖x'‖ * ‖y - y'‖) := by
  have e : F.pairOp x y = F.pairOp (x - x') y + (F.pairOp x' (y - y') + F.pairOp x' y') := by
    rw [← F.pairOp_add_right, sub_add_cancel, ← F.pairOp_add_left, sub_add_cancel]
  rw [e, map_add, map_add, ← add_assoc, add_sub_cancel_right]
  calc _ ≤ ‖ρ.ω (F.pairOp (x - x') y)‖ + ‖ρ.ω (F.pairOp x' (y - y'))‖ := norm_add_le _ _
    _ ≤ 2 * (‖x - x'‖ * ‖y‖) + 2 * (‖x'‖ * ‖y - y'‖) :=
        add_le_add (F.pairOp_norm_le ρ _ _) (F.pairOp_norm_le ρ _ _)
    _ = _ := by ring

/-- Compression of a number term. -/
theorem number_compress (u u' : E) :
    ‖ρ.ω (F.ad u * F.a u) - ρ.ω (F.ad u' * F.a u')‖ ≤ ‖u - u'‖ * ‖u‖ + ‖u'‖ * ‖u - u'‖ := by
  have e : F.ad u * F.a u = F.ad (u - u') * F.a u + (F.ad u' * F.a (u - u') + F.ad u' * F.a u') := by
    rw [← mul_add, ← F.a_add, sub_add_cancel, ← add_mul, ← map_add, sub_add_cancel]
  rw [e, map_add, map_add, ← add_assoc, add_sub_cancel_right]
  calc _ ≤ ‖F.gamma ρ u (u - u')‖ + ‖F.gamma ρ (u - u') u'‖ := norm_add_le _ _
    _ ≤ ‖u‖ * ‖u - u'‖ + ‖u - u'‖ * ‖u'‖ :=
        add_le_add (F.gamma_norm_le ρ _ _) (F.gamma_norm_le ρ _ _)
    _ = _ := by ring

end FNE.ContinuumCAR.CARField
