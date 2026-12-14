/-
# Paper IV, Theorem 2: the trace step tr(M Z) ≥ -2D

The trace test of Theorem 2 says tr(M)₋ ≤ D, where M₋ is the (spectral) negative part of the
Hermitian one-body matrix M. The proof then uses 0 ≤ Z ≤ 2I to conclude tr(M Z) ≥ -2D.
Here M₋ is Mathlib's continuous-functional-calculus negative part, so `trace M⁻` is exactly the sum
of the magnitudes of the negative eigenvalues. No `sorry`, no axiom.
-/
import Mathlib.Analysis.Matrix.Order
import Mathlib.Analysis.SpecialFunctions.ContinuousFunctionalCalculus.PosPart.Basic

open scoped MatrixOrder ComplexOrder

noncomputable section

namespace FNE.TraceStep

variable {n : Type*} [Fintype n] [DecidableEq n]

/-- tr(A B) ≥ 0 for positive semidefinite A, B (via B = √B √B and cyclicity). -/
theorem trace_mul_nonneg {A B : Matrix n n ℂ} (hA : A.PosSemidef) (hB : B.PosSemidef) :
    0 ≤ (A * B).trace := by
  have hB0 : 0 ≤ B := Matrix.nonneg_iff_posSemidef.2 hB
  set S := CFC.sqrt B
  have hS : S * S = B := CFC.sqrt_mul_sqrt_self B hB0
  have hSh : S.IsHermitian := (Matrix.nonneg_iff_posSemidef.1 (CFC.sqrt_nonneg B)).isHermitian
  have : (A * B).trace = (S.conjTranspose * A * S).trace := by
    rw [← hS, hSh.eq, ← Matrix.mul_assoc, Matrix.trace_mul_cycle]
  rw [this]
  exact (hA.conjTranspose_mul_mul_same S).trace_nonneg

/-- **Trace step.** If M is Hermitian, 0 ≤ Z ≤ 2I and tr(M₋) ≤ D, then Re tr(M Z) ≥ -2D. -/
theorem trace_step {M Z : Matrix n n ℂ} (hM : M.IsHermitian) (hZ : Z.PosSemidef)
    (hZ2 : ((2 : ℂ) • (1 : Matrix n n ℂ) - Z).PosSemidef) (D : ℝ)
    (hD : (M⁻).trace.re ≤ D) : -(2 * D) ≤ (M * Z).trace.re := by
  have hMs : IsSelfAdjoint M := hM
  have hP : (M⁺).PosSemidef := Matrix.nonneg_iff_posSemidef.1 (CFC.posPart_nonneg M)
  have hN : (M⁻).PosSemidef := Matrix.nonneg_iff_posSemidef.1 (CFC.negPart_nonneg M)
  have hsplit : M = M⁺ - M⁻ := (CFC.posPart_sub_negPart M hMs).symm
  have h1 : 0 ≤ (M⁺ * Z).trace := trace_mul_nonneg hP hZ
  have h2 : 0 ≤ (M⁻ * ((2 : ℂ) • (1 : Matrix n n ℂ) - Z)).trace := trace_mul_nonneg hN hZ2
  have e : (M * Z).trace = (M⁺ * Z).trace + (M⁻ * ((2 : ℂ) • (1 : Matrix n n ℂ) - Z)).trace
      - 2 * (M⁻).trace := by
    rw [show (M * Z).trace = ((M⁺ - M⁻) * Z).trace by rw [← hsplit]]
    simp only [Matrix.sub_mul, Matrix.mul_sub, Matrix.trace_sub, Matrix.mul_smul, Matrix.mul_one,
      Matrix.trace_smul, smul_eq_mul]
    ring
  have h1r := (Complex.le_def.1 h1).1
  have h2r := (Complex.le_def.1 h2).1
  simp only [Complex.zero_re] at h1r h2r
  rw [e]
  simp only [Complex.sub_re, Complex.add_re, Complex.mul_re]
  norm_num
  linarith

end FNE.TraceStep
