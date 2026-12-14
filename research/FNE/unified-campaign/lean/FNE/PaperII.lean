/-
# Paper II (draft 2.1): when does spacetime averaging bound free Dirac null stress?

Formalized here (no `sorry`, no axiom):
* `det_neg_iff`        : §3 determinant test: diag (f₁, f₂), off-diagonal (f₁+f₂)F̂/2 has negative
                          determinant iff |F̂|² > 4f₁f₂/(f₁+f₂)².
* `det_threshold_ratio_two` : at ratio two the threshold is 8/9.
* `det_full_interference` : proof-guide p.2: at |r| = 1 the determinant is -(x-y)²/4 (< 0 for x ≠ y).
* `shell_identity`     : §2 kinematic identity ee′rₐ = rₑ[L(r) + ¼Σcᵢdᵢ²] - ½dₑΣcᵢrᵢdᵢ on the shells
                          ea = L(a,q), e′a′ = L(a′,q′) (both signs of e allowed).
* `mixture_floor`      : a finite probability mixture of samplers that share a floor keeps it
                          (the "mixture of translates" step of Theorem 1).
* `blockDiag_check`    : §5: at B = 0 the formula q = tr A_d - tr S₋ returns -tr(A_e)₋ - tr(A_d)₋
                          (eigenvalue form).
Not formalized (analysis on Fock space): the positive representation T(F) = ∫ w S :O†O:, the UV
finiteness of the constant C, the rate table of Theorem 2, Theorem 3, and Nelson's theorem in §5.
-/
import Mathlib.Analysis.Real.Pi.Bounds

noncomputable section

namespace FNE.PaperII

theorem det_neg_iff (f₁ f₂ F : ℝ) (h₁ : 0 < f₁) (h₂ : 0 < f₂) :
    f₁ * f₂ - ((f₁ + f₂) * F / 2) ^ 2 < 0 ↔ 4 * f₁ * f₂ / (f₁ + f₂) ^ 2 < F ^ 2 := by
  have hpos : 0 < (f₁ + f₂) ^ 2 := by positivity
  rw [div_lt_iff₀ hpos]
  constructor <;> intro h <;> nlinarith

theorem det_threshold_ratio_two (f : ℝ) (hf : 0 < f) : 4 * f * (2 * f) / (f + 2 * f) ^ 2 = 8 / 9 := by
  field_simp; ring

theorem det_full_interference (x y : ℝ) : x * y - ((x + y) * 1 / 2) ^ 2 = -(x - y) ^ 2 / 4 := by ring

theorem det_full_interference_neg (x y : ℝ) (h : x ≠ y) : x * y - ((x + y) * 1 / 2) ^ 2 < 0 := by
  rw [det_full_interference]
  have : 0 < (x - y) ^ 2 := by have := sub_ne_zero.2 h; positivity
  linarith

/-- L(a, q) = a² + (|q|² + m²)/4 in the signed light-front variables of §2. -/
def Lsh (m a q₁ q₂ : ℝ) : ℝ := a ^ 2 + (q₁ ^ 2 + q₂ ^ 2 + m ^ 2) / 4

/-- §2: the multiplier identity, valid on either frequency sheet (e of either sign). -/
theorem shell_identity (m e a q₁ q₂ e' a' q₁' q₂' : ℝ)
    (h : e * a = Lsh m a q₁ q₂) (h' : e' * a' = Lsh m a' q₁' q₂') :
    let re := (e + e') / 2; let ra := (a + a') / 2; let r₁ := (q₁ + q₁') / 2; let r₂ := (q₂ + q₂') / 2
    let de := e - e'; let da := a - a'; let d₁ := q₁ - q₁'; let d₂ := q₂ - q₂'
    e * e' * ra = re * (Lsh m ra r₁ r₂ + (da ^ 2 + d₁ ^ 2 / 4 + d₂ ^ 2 / 4) / 4)
      - de / 2 * (ra * da + r₁ * d₁ / 4 + r₂ * d₂ / 4) := by
  intro re ra r₁ r₂ de da d₁ d₂
  simp only [Lsh] at h h' ⊢
  linear_combination (e' / 2) * h + (e / 2) * h'

/-- Finite mixtures keep a common floor. -/
theorem mixture_floor {ι : Type*} (s : Finset ι) (w f : ι → ℝ) (C : ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hsum : ∑ i ∈ s, w i = 1) (hf : ∀ i ∈ s, -C ≤ f i) :
    -C ≤ ∑ i ∈ s, w i * f i := by
  calc -C = ∑ i ∈ s, w i * (-C) := by rw [← Finset.sum_mul, hsum, one_mul]
    _ ≤ ∑ i ∈ s, w i * f i := Finset.sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (hf i hi) (hw i hi)

/-- Negative part t₋ = max(-t, 0). -/
def negPart (t : ℝ) : ℝ := max (-t) 0

/-- §5 at B = 0: S = A_e ⊕ (-A_dᵀ), so with eigenvalues x of A_e and y of A_d,
tr A_d - tr S₋ = Σ y - Σ x₋ - Σ (-y)₋ = -Σ x₋ - Σ y₋. -/
theorem blockDiag_check {n k : ℕ} (x : Fin n → ℝ) (y : Fin k → ℝ) :
    (∑ j, y j) - ((∑ i, negPart (x i)) + ∑ j, negPart (-(y j))) =
      -(∑ i, negPart (x i)) - ∑ j, negPart (y j) := by
  have : ∀ j, y j - negPart (-(y j)) = -negPart (y j) := by
    intro j; simp only [negPart, neg_neg]
    rcases le_total 0 (y j) with h | h
    · rw [max_eq_left h, max_eq_right (by linarith)]; ring
    · rw [max_eq_right h, max_eq_left (by linarith)]; ring
  have hs : (∑ j, y j) - ∑ j, negPart (-(y j)) = -∑ j, negPart (y j) := by
    rw [← Finset.sum_sub_distrib, ← Finset.sum_neg_distrib]; exact Finset.sum_congr rfl fun j _ => this j
  linarith

end FNE.PaperII
