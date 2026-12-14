/-
# Paper I, simplified sign argument: the small-scale remainder

For an envelope ψ on [0, R] put
  A(ε) = ∫∫_{[0,R]²} (x + y) ψ(x) ψ(y) e^{-ε²(x-y)²/2} dx dy.
The substitution a = εx turns the a-part of the Paper I kernel for the scaled envelope ψ(a/ε) into
ε³ A(ε), so the sign of the scaled orbital's ⟨S⟩ is the sign of A(ε) (the b-part is positive).

Proved here (no `sorry`, no axiom):
* `A_zero`      : A(0) = 2 (∫ xψ)(∫ ψ).
* `A_remainder` : |A(ε) - A(0)| ≤ ε² R³ (∫ |ψ|)², i.e. ε³A(ε) = 2ε³(∫xψ)(∫ψ) + O(ε⁵).
* `A_neg`       : if (∫ xψ)(∫ ψ) < 0, then A(ε) < 0 for every ε with ε² R³ (∫|ψ|)² < 2|(∫xψ)(∫ψ)|.
* `A_neg_small` : the same as an "all small ε" statement.
ψ is taken continuous; the change of variables a = εx is the standard substitution and is not
formalized here.
-/
import Mathlib.MeasureTheory.Integral.Prod
import Mathlib.Analysis.SpecialFunctions.Exp

open MeasureTheory Set Real

noncomputable section

namespace FNE.Scaling

variable (R : ℝ) (ψ : ℝ → ℝ)

/-- Lebesgue measure on [0, R]. -/
abbrev μ : Measure ℝ := volume.restrict (Icc 0 R)

def A (ε : ℝ) : ℝ :=
  ∫ p, (p.1 + p.2) * ψ p.1 * ψ p.2 * exp (-(ε ^ 2 * (p.1 - p.2) ^ 2 / 2)) ∂((μ R).prod (μ R))
def m0 : ℝ := ∫ x, ψ x ∂(μ R)
def m1 : ℝ := ∫ x, x * ψ x ∂(μ R)
def nrm : ℝ := ∫ x, |ψ x| ∂(μ R)

lemma prod_eq : (μ R).prod (μ R) = volume.restrict (Icc 0 R ×ˢ Icc 0 R) := by
  rw [Measure.prod_restrict, ← Measure.volume_eq_prod]

lemma integrable_of_continuous {g : ℝ × ℝ → ℝ} (hg : Continuous g) :
    Integrable g ((μ R).prod (μ R)) := by
  rw [prod_eq]
  exact hg.continuousOn.integrableOn_compact (isCompact_Icc.prod isCompact_Icc)

lemma integrable1 {f : ℝ → ℝ} (hf : Continuous f) : Integrable f (μ R) :=
  hf.continuousOn.integrableOn_compact isCompact_Icc

variable {ψ}

theorem A_zero (hψ : Continuous ψ) : A R ψ 0 = 2 * m1 R ψ * m0 R ψ := by
  have h : (fun p : ℝ × ℝ => (p.1 + p.2) * ψ p.1 * ψ p.2 * exp (-((0:ℝ) ^ 2 * (p.1 - p.2) ^ 2 / 2)))
      = fun p => (p.1 * ψ p.1) * ψ p.2 + ψ p.1 * (p.2 * ψ p.2) := by
    funext p; simp; ring
  unfold A
  rw [h, integral_add (integrable_of_continuous R (by fun_prop)) (integrable_of_continuous R (by fun_prop)),
    integral_prod_mul (fun x => x * ψ x) ψ, integral_prod_mul ψ (fun x => x * ψ x)]
  unfold m0 m1; ring

lemma exp_neg_sub_one {u : ℝ} (hu : 0 ≤ u) : |exp (-u) - 1| ≤ u := by
  have h1 : exp (-u) ≤ 1 := Real.exp_le_one_iff.2 (by linarith)
  have h2 : -u + 1 ≤ exp (-u) := Real.add_one_le_exp (-u)
  rw [abs_of_nonpos (by linarith)]; linarith

theorem A_remainder (hψ : Continuous ψ) (hR : 0 ≤ R) (ε : ℝ) :
    |A R ψ ε - A R ψ 0| ≤ ε ^ 2 * R ^ 3 * nrm R ψ ^ 2 := by
  have hdiff : A R ψ ε - A R ψ 0 = ∫ p, (p.1 + p.2) * ψ p.1 * ψ p.2 *
      (exp (-(ε ^ 2 * (p.1 - p.2) ^ 2 / 2)) - 1) ∂((μ R).prod (μ R)) := by
    unfold A
    rw [← integral_sub (integrable_of_continuous R (by fun_prop)) (integrable_of_continuous R (by fun_prop))]
    congr 1; funext p; simp; ring
  have hg : Integrable (fun p : ℝ × ℝ => ε ^ 2 * R ^ 3 * (|ψ p.1| * |ψ p.2|)) ((μ R).prod (μ R)) :=
    integrable_of_continuous R (by fun_prop)
  have hbound : ∀ᵐ p ∂((μ R).prod (μ R)), ‖(p.1 + p.2) * ψ p.1 * ψ p.2 *
      (exp (-(ε ^ 2 * (p.1 - p.2) ^ 2 / 2)) - 1)‖ ≤ ε ^ 2 * R ^ 3 * (|ψ p.1| * |ψ p.2|) := by
    rw [prod_eq, ae_restrict_iff' (measurableSet_Icc.prod measurableSet_Icc)]
    refine Filter.Eventually.of_forall fun p hp => ?_
    obtain ⟨⟨hx0, hxR⟩, ⟨hy0, hyR⟩⟩ := hp
    have hu0 : 0 ≤ ε ^ 2 * (p.1 - p.2) ^ 2 / 2 := by positivity
    have he := exp_neg_sub_one hu0
    have hd : (p.1 - p.2) ^ 2 ≤ R ^ 2 := by nlinarith
    have hu : ε ^ 2 * (p.1 - p.2) ^ 2 / 2 ≤ ε ^ 2 * R ^ 2 / 2 := by
      have := mul_le_mul_of_nonneg_left hd (sq_nonneg ε); linarith
    have hs : |p.1 + p.2| ≤ 2 * R := by rw [abs_of_nonneg (by linarith)]; linarith
    rw [Real.norm_eq_abs, abs_mul, abs_mul, abs_mul]
    have hψψ : 0 ≤ |ψ p.1| * |ψ p.2| := by positivity
    calc |p.1 + p.2| * |ψ p.1| * |ψ p.2| * |exp (-(ε ^ 2 * (p.1 - p.2) ^ 2 / 2)) - 1|
        ≤ (2 * R) * (|ψ p.1| * |ψ p.2|) * (ε ^ 2 * R ^ 2 / 2) := by
          rw [mul_assoc |p.1 + p.2|]
          apply mul_le_mul (mul_le_mul_of_nonneg_right hs hψψ) (he.trans hu) (abs_nonneg _)
          positivity
      _ = ε ^ 2 * R ^ 3 * (|ψ p.1| * |ψ p.2|) := by ring
  have hI : ∫ p, ε ^ 2 * R ^ 3 * (|ψ p.1| * |ψ p.2|) ∂((μ R).prod (μ R)) = ε ^ 2 * R ^ 3 * nrm R ψ ^ 2 := by
    rw [integral_const_mul, integral_prod_mul (fun x => |ψ x|) (fun x => |ψ x|)]; unfold nrm; ring
  rw [hdiff, ← Real.norm_eq_abs, ← hI]
  exact norm_integral_le_of_norm_le hg hbound

theorem A_neg (hψ : Continuous ψ) (hR : 0 ≤ R) (hm : m1 R ψ * m0 R ψ < 0) (ε : ℝ)
    (hε : ε ^ 2 * R ^ 3 * nrm R ψ ^ 2 < 2 * |m1 R ψ * m0 R ψ|) : A R ψ ε < 0 := by
  have h0 := A_zero R hψ
  have hr := A_remainder R hψ hR ε
  rw [abs_of_neg hm] at hε
  have := (abs_le.1 hr).2
  linarith

theorem A_neg_small (hψ : Continuous ψ) (hR : 0 ≤ R) (hm : m1 R ψ * m0 R ψ < 0) :
    ∃ ε₀ > 0, ∀ ε, |ε| < ε₀ → A R ψ ε < 0 := by
  set c := R ^ 3 * nrm R ψ ^ 2 + 1
  have hc : 0 < c := by positivity
  have hpos : 0 < 2 * |m1 R ψ * m0 R ψ| := by have := abs_pos.2 hm.ne; linarith
  refine ⟨min 1 (2 * |m1 R ψ * m0 R ψ| / c), lt_min one_pos (div_pos hpos hc), fun ε hε => ?_⟩
  apply A_neg R hψ hR hm
  have h1 : |ε| < 1 := lt_of_lt_of_le hε (min_le_left _ _)
  have h2 : |ε| < 2 * |m1 R ψ * m0 R ψ| / c := lt_of_lt_of_le hε (min_le_right _ _)
  have hsq : ε ^ 2 ≤ |ε| := by
    rw [← sq_abs]; nlinarith [abs_nonneg ε]
  have hR3 : 0 ≤ R ^ 3 * nrm R ψ ^ 2 := by positivity
  calc ε ^ 2 * R ^ 3 * nrm R ψ ^ 2 = ε ^ 2 * (R ^ 3 * nrm R ψ ^ 2) := by ring
    _ ≤ |ε| * c := mul_le_mul hsq (by linarith) hR3 (abs_nonneg _)
    _ < 2 * |m1 R ψ * m0 R ψ| / c * c := mul_lt_mul_of_pos_right h2 hc
    _ = 2 * |m1 R ψ * m0 R ψ| := div_mul_cancel₀ _ hc.ne'

end FNE.Scaling
