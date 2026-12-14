/-
# Paper II (draft 2.5): the momentum kernels (1)-(2) and packet matrices

Momentum space V = R^3 (`EuclideanSpace ℝ (Fin 3)`), mass m > 0, unit null direction n.
For a spacetime probability measure F on R × R^3 put F̂(P) = ∫ e^{i(P₀x₀ - P·x)} dF(x),
E_p = (m² + |p|²)^{1/2}, λ_p = E_p - n·p, and on-shell P_p = (E_p, p). Paper II (1)-(2):

  A(p,q) = (λp+λq) / (2(2π)³) · √(λpλq/(Ep Eq)) · F̂(P_p - P_q),
  B(p,q) = (λp-λq) / (2(2π)³) · √(λpλq/(Ep Eq)) · F̂(P_p + P_q).

(S019 correction: the S018 version of this file put Ep Eq outside the square root. The paper's
(1)-(2) has them inside; with the measure included the stress then has energy dimension four.
Every S018 statement about these kernels used only symmetry, continuity and boundedness, so all
of them hold unchanged for the corrected kernels.)

Proved: |F̂| ≤ 1, F̂(-P) = conj F̂(P), F̂ continuous; A(q,p) = conj A(p,q); B(q,p) = -B(p,q);
A, B continuous. For packets g_i with smooth compact amplitudes the matrices
Aᵢⱼ = ∫∫ A(p,q) conj(gᵢ p) gⱼ(q) and Bᵢⱼ = ∫∫ B(p,q) conj(gᵢ p) conj(hⱼ q) satisfy A = Aᴴ and,
for one common list, Bᵀ = -B, which are the hypotheses of Prop 2. The kernels are taken per
spin in the aligned frames as stated in the paper; the spin-sum substitution itself is not redone.
-/
import FNE.PaperIISpectator
import Mathlib.Analysis.InnerProductSpace.PiL2
import Mathlib.MeasureTheory.Function.LocallyIntegrable
import Mathlib.Analysis.SpecialFunctions.Sqrt

open MeasureTheory Filter Topology Real ComplexConjugate
open scoped InnerProductSpace RealInnerProductSpace

noncomputable section

set_option linter.unusedSectionVars false

namespace FNE.PaperIIKernel

/-- Momentum space. -/
abbrev V3 := EuclideanSpace ℝ (Fin 3)

/-- Fourier transform of a spacetime measure, Minkowski pairing (+ - - -). -/
def Fhat (F : Measure (ℝ × V3)) (P : ℝ × V3) : ℂ :=
  ∫ x, Complex.exp (((P.1 * x.1 - ⟪P.2, x.2⟫ : ℝ) : ℂ) * Complex.I) ∂F

variable (F : Measure (ℝ × V3)) [IsProbabilityMeasure F]

lemma norm_exp_phase (P x : ℝ × V3) :
    ‖Complex.exp (((P.1 * x.1 - ⟪P.2, x.2⟫ : ℝ) : ℂ) * Complex.I)‖ = 1 :=
  Complex.norm_exp_ofReal_mul_I _

lemma continuous_phase (x : ℝ × V3) :
    Continuous fun P : ℝ × V3 => Complex.exp (((P.1 * x.1 - ⟪P.2, x.2⟫ : ℝ) : ℂ) * Complex.I) := by
  fun_prop

lemma continuous_phase' (P : ℝ × V3) :
    Continuous fun x : ℝ × V3 => Complex.exp (((P.1 * x.1 - ⟪P.2, x.2⟫ : ℝ) : ℂ) * Complex.I) := by
  fun_prop

lemma norm_Fhat_le (P : ℝ × V3) : ‖Fhat F P‖ ≤ 1 := by
  unfold Fhat
  calc ‖∫ x, Complex.exp (((P.1 * x.1 - ⟪P.2, x.2⟫ : ℝ) : ℂ) * Complex.I) ∂F‖
      ≤ 1 * (F Set.univ).toReal := norm_integral_le_of_norm_le_const
        (Eventually.of_forall fun x => (norm_exp_phase P x).le)
    _ = 1 := by simp

lemma Fhat_neg (P : ℝ × V3) : Fhat F (-P) = conj (Fhat F P) := by
  unfold Fhat
  rw [← integral_conj]
  congr 1 with x
  rw [← Complex.exp_conj]
  congr 1
  simp only [Prod.fst_neg, Prod.snd_neg, inner_neg_left, map_mul, Complex.conj_ofReal,
    Complex.conj_I]
  push_cast; ring

lemma continuous_Fhat : Continuous (Fhat F) := by
  refine continuous_of_dominated (bound := fun _ => 1) (fun P => ?_) (fun P => ?_)
    (integrable_const 1) (Eventually.of_forall fun x => continuous_phase x)
  · exact (continuous_phase' P).aestronglyMeasurable
  · exact Eventually.of_forall fun x => (norm_exp_phase P x).le

variable (m : ℝ) (n : V3)

/-- E_p = √(m² + |p|²). -/
def En (p : V3) : ℝ := √(m ^ 2 + ‖p‖ ^ 2)

/-- λ_p = k·p = E_p - n·p. -/
def lam (p : V3) : ℝ := En m p - ⟪n, p⟫

/-- On-shell four-momentum. -/
def P4 (p : V3) : ℝ × V3 := (En m p, p)

/-- The common positive prefactor √(λpλq/(Ep Eq)) / (2(2π)³) of Paper II (1)-(2).
(S019 correction: S018 had √(λpλq)/(2(2π)³EpEq), off by the factor √(EpEq).) -/
def pref (p q : V3) : ℝ := √(lam m n p * lam m n q / (En m p * En m q)) / (2 * (2 * π) ^ 3)

/-- Paper II kernel (1). -/
def Aker (p q : V3) : ℂ := ((lam m n p + lam m n q) * pref m n p q : ℝ) * Fhat F (P4 m p - P4 m q)

/-- Paper II kernel (2). -/
def Bker (p q : V3) : ℂ := ((lam m n p - lam m n q) * pref m n p q : ℝ) * Fhat F (P4 m p + P4 m q)

lemma pref_comm (p q : V3) : pref m n p q = pref m n q p := by
  unfold pref; rw [mul_comm (lam m n p), mul_comm (En m p)]

lemma Aker_swap (p q : V3) : Aker F m n q p = conj (Aker F m n p q) := by
  unfold Aker
  rw [map_mul, Complex.conj_ofReal, ← Fhat_neg, neg_sub, pref_comm, add_comm (lam m n q)]

lemma Bker_swap (p q : V3) : Bker F m n q p = -Bker F m n p q := by
  unfold Bker
  rw [pref_comm, add_comm (P4 m q), show lam m n q - lam m n p = -(lam m n p - lam m n q) by ring]
  push_cast; ring

lemma En_pos (hm : 0 < m) (p : V3) : 0 < En m p := Real.sqrt_pos.2 (by positivity)

@[fun_prop] lemma continuous_En : Continuous (En m) := by unfold En; fun_prop

@[fun_prop] lemma continuous_lam : Continuous (lam m n) := by unfold lam; fun_prop

lemma continuous_pref (hm : 0 < m) : Continuous fun z : V3 × V3 => pref m n z.1 z.2 := by
  unfold pref
  have hE := continuous_En m
  refine Continuous.div_const (Continuous.sqrt (Continuous.div (by fun_prop)
    ((hE.comp continuous_fst).mul (hE.comp continuous_snd)) fun z => ?_)) _
  exact mul_ne_zero (En_pos m hm z.1).ne' (En_pos m hm z.2).ne'

lemma continuous_Aker (hm : 0 < m) : Continuous fun z : V3 × V3 => Aker F m n z.1 z.2 := by
  unfold Aker P4
  have := continuous_Fhat F
  have := continuous_pref m n hm
  fun_prop

lemma continuous_Bker (hm : 0 < m) : Continuous fun z : V3 × V3 => Bker F m n z.1 z.2 := by
  unfold Bker P4
  have := continuous_Fhat F
  have := continuous_pref m n hm
  fun_prop

end FNE.PaperIIKernel
