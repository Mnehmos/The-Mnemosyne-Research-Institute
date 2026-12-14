/-
# Paper II (draft 2.5), Theorem 2: the strict two-mode determinant test

After removing positive leg factors the proof of Theorem 2 tests the 2×2 Hermitian matrix with
diagonal f₁, f₂ > 0 and off-diagonal (f₁+f₂)F̂/2:

* its determinant is negative iff |F̂|² > 4f₁f₂/(f₁+f₂)² (`det_neg_iff`);
* at ratio f₂ = 2f₁ this is |F̂|² > 8/9 (`ratio_two`);
* a negative determinant gives an explicit vector with negative quadratic form
  v = (-b, a): v*Mv = a(ad - |b|²) < 0 (`neg_form`).
-/
import Mathlib.Analysis.Complex.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity

open ComplexConjugate

noncomputable section

namespace FNE.PaperIIDetTest

/-- det [[f₁, (f₁+f₂)c/2], [(f₁+f₂)conj c/2, f₂]] = f₁f₂ - (f₁+f₂)²|c|²/4. -/
def det2 (f1 f2 : ℝ) (c : ℂ) : ℝ := f1 * f2 - (f1 + f2) ^ 2 * Complex.normSq c / 4

theorem det_neg_iff (f1 f2 : ℝ) (h1 : 0 < f1) (h2 : 0 < f2) (c : ℂ) :
    det2 f1 f2 c < 0 ↔ 4 * f1 * f2 / (f1 + f2) ^ 2 < Complex.normSq c := by
  unfold det2
  have hs : 0 < (f1 + f2) ^ 2 := by positivity
  rw [div_lt_iff₀ hs]
  constructor <;> intro h <;> nlinarith

theorem ratio_two (f1 : ℝ) (h1 : 0 < f1) (c : ℂ) :
    det2 f1 (2 * f1) c < 0 ↔ (8 : ℝ) / 9 < Complex.normSq c := by
  rw [det_neg_iff f1 (2 * f1) h1 (by linarith)]
  have : 4 * f1 * (2 * f1) / (f1 + 2 * f1) ^ 2 = 8 / 9 := by field_simp; ring
  rw [this]

/-- Quadratic form of [[a, b], [conj b, d]] at v. -/
def form2 (a d : ℝ) (b : ℂ) (v : Fin 2 → ℂ) : ℂ :=
  conj (v 0) * (a * v 0 + b * v 1) + conj (v 1) * (conj b * v 0 + d * v 1)

/-- A negative determinant with positive corner gives the explicit vector (-b, a). -/
theorem neg_form (a d : ℝ) (b : ℂ) (ha : 0 < a) (hdet : a * d - Complex.normSq b < 0) :
    (form2 a d b ![-b, (a : ℂ)]).re = a * (a * d - Complex.normSq b) ∧
      (form2 a d b ![-b, (a : ℂ)]).re < 0 := by
  have e : (form2 a d b ![-b, (a : ℂ)]).re = a * (a * d - Complex.normSq b) := by
    simp only [form2, Matrix.cons_val_zero, Matrix.cons_val_one, map_neg,
      Complex.conj_ofReal]
    simp [Complex.normSq_apply, Complex.mul_re, Complex.mul_im]
    ring
  exact ⟨e, by rw [e]; exact mul_neg_of_pos_of_neg ha hdet⟩

end FNE.PaperIIDetTest
