/-
# Paper II (draft 2.5), Theorem 1: the finite-mode skeleton of the positive representation

Theorem 1 of Paper II bounds the null stress below by writing it as a superposition of normal-ordered
squares of windowed modes, T = ∫ S(θ) :O_θ† O_θ: dμ(θ), with O_θ = A₀ + B₀† (an electron
annihilator plus a positron creator), and then bounding each normal-ordered square from below:
  :O†O: = O†O − {B₀, B₀†} ≥ −‖y‖²     and     :O†O: = {A₀, A₀†} − OO† ≤ ‖x‖².
This file proves that part exactly, on every finite CAR system and every state:

* `stress_rank_one`: the stress observable built from rank-one packet matrices x x*, −y y*, x yᵀ is
  exactly the normal-ordered square :O†O:.
* `nord_ge`, `nord_le`: −‖y‖² ≤ Re⟨:O†O:⟩ ≤ ‖x‖² in every state.
* `stress_ge_of_rep`: if the packet matrices are integrals ∫ s(θ) (rank-one data)(θ) dμ (a positive
  representation with real weight s), then in every state
    Re⟨T⟩ ≥ −∫ (s⁺ ‖y_θ‖² + s⁻ ‖x_θ‖²) dμ.
* `shell_multiplier`: the algebraic identity behind the paper's choice of S (the frequency product
  e e′ r_a written with sum and difference variables), on the two mass shells.

What is NOT here: the Fourier identity showing that the Paper II kernels have such a representation
with the paper's windows, and the finiteness of the constant C. Those are the analytic parts of
Theorem 1 and remain open in Lean.
-/
import FNE.PaperIVThm2
import FNE.PaperIIKernel
import Mathlib.MeasureTheory.Function.L2Space

open MeasureTheory Matrix ComplexConjugate

noncomputable section

set_option linter.unusedSectionVars false

namespace FNE.CAR.CARSystem

open FNE.PaperIVBridge

variable {𝒜 : Type*} [Ring 𝒜] [StarRing 𝒜] [Algebra ℂ 𝒜] [StarModule ℂ 𝒜]
variable {ιe ιd : Type*} [Fintype ιe] [DecidableEq ιe] [Fintype ιd] [DecidableEq ιd]
variable (S : CARSystem (ιe ⊕ ιd) 𝒜) (ρ : State 𝒜)

/-- Electron annihilator smeared by x. -/
def wA (x : ιe → ℂ) : 𝒜 := S.a (Sum.elim x 0)

/-- Positron annihilator smeared by y. -/
def wB (y : ιd → ℂ) : 𝒜 := S.a (Sum.elim 0 y)

/-- The normal-ordered square :O†O: of the window mode O = A₀ + B₀†. -/
def nord (x : ιe → ℂ) (y : ιd → ℂ) : 𝒜 :=
  star (S.wA x) * S.wA x + star (S.wA x) * star (S.wB y) + S.wB y * S.wA x
    - star (S.wB y) * S.wB y

/-- Rank-one electron number block (x x*). -/
def rk1E (x : ιe → ℂ) : Matrix ιe ιe ℂ := fun i j => x i * star (x j)

/-- Rank-one positron number block (−y y*). -/
def rk1D (y : ιd → ℂ) : Matrix ιd ιd ℂ := fun i j => -(y i * star (y j))

/-- Rank-one pair block (x yᵀ). -/
def rk1B (x : ιe → ℂ) (y : ιd → ℂ) : Matrix ιe ιd ℂ := fun i j => x i * y j

lemma wA_eq (x : ιe → ℂ) : S.wA x = ∑ i, star (x i) • S.c (.inl i) := by
  simp [wA, a, Fintype.sum_sum_type]

lemma wB_eq (y : ιd → ℂ) : S.wB y = ∑ j, star (y j) • S.c (.inr j) := by
  simp [wB, a, Fintype.sum_sum_type]

lemma star_wA (x : ιe → ℂ) : star (S.wA x) = ∑ i, x i • star (S.c (.inl i)) := by
  simp [wA_eq, star_sum, star_smul]

lemma star_wB (y : ιd → ℂ) : star (S.wB y) = ∑ j, y j • star (S.c (.inr j)) := by
  simp [wB_eq, star_sum, star_smul]

/-- The stress observable of rank-one packet matrices is exactly the normal-ordered square. -/
theorem stress_rank_one (x : ιe → ℂ) (y : ιd → ℂ) :
    S.stress (rk1E x) (rk1D y) (rk1B x y) = S.nord x y := by
  unfold stress nord
  have h1 : S.oneBody (fromBlocks (rk1E x) 0 0 (rk1D y))
      = star (S.wA x) * S.wA x - star (S.wB y) * S.wB y := by
    rw [star_wA, star_wB, wA_eq, wB_eq]
    simp only [oneBody, Fintype.sum_sum_type, fromBlocks_apply₁₁, fromBlocks_apply₁₂,
      fromBlocks_apply₂₁, fromBlocks_apply₂₂, Matrix.zero_apply, zero_smul,
      Finset.sum_const_zero, add_zero, zero_add, Finset.sum_mul, Finset.mul_sum,
      smul_mul_smul_comm, rk1E, rk1D, neg_smul, Finset.sum_neg_distrib, sub_eq_add_neg]
    exact congrArg₂ (· + ·) Finset.sum_comm (congrArg Neg.neg Finset.sum_comm)
  have h2 : S.pairOp (rk1B x y) = star (S.wA x) * star (S.wB y) := by
    rw [star_wA, star_wB]
    simp only [pairOp, Finset.sum_mul, Finset.mul_sum, smul_mul_smul_comm, rk1B]
    exact Finset.sum_comm
  have h3 : star (S.pairOp (rk1B x y)) = S.wB y * S.wA x := by
    rw [h2, star_mul, star_star, star_star]
  rw [h1, ← h2, h3]
  abel

/-- :O†O: = O†O − {B₀, B₀†}. -/
lemma nord_eq_left (x : ιe → ℂ) (y : ιd → ℂ) :
    S.nord x y = star (S.wA x + star (S.wB y)) * (S.wA x + star (S.wB y))
      - ip (Sum.elim (0 : ιe → ℂ) y) (Sum.elim 0 y) • (1 : 𝒜) := by
  have hc := S.car_smeared (Sum.elim (0 : ιe → ℂ) y) (Sum.elim 0 y)
  simp only [ad] at hc
  change S.wB y * star (S.wB y) + star (S.wB y) * S.wB y = _ at hc
  rw [← hc]
  simp only [nord, star_add, star_star, add_mul, mul_add]
  abel

/-- :O†O: = {A₀, A₀†} − OO†. -/
lemma nord_eq_right (x : ιe → ℂ) (y : ιd → ℂ) :
    S.nord x y = ip (Sum.elim x (0 : ιd → ℂ)) (Sum.elim x 0) • (1 : 𝒜)
      - (S.wA x + star (S.wB y)) * star (S.wA x + star (S.wB y)) := by
  have hc := S.car_smeared (Sum.elim x (0 : ιd → ℂ)) (Sum.elim x 0)
  simp only [ad] at hc
  change S.wA x * star (S.wA x) + star (S.wA x) * S.wA x = _ at hc
  have haa := S.car_aa_smeared (Sum.elim x (0 : ιd → ℂ)) (Sum.elim 0 y)
  change S.wA x * S.wB y + S.wB y * S.wA x = 0 at haa
  have hcc : star (S.wB y) * star (S.wA x) + star (S.wA x) * star (S.wB y) = 0 := by
    have := congrArg star haa
    rwa [star_add, star_mul, star_mul, star_zero] at this
  rw [← hc]
  simp only [nord, star_add, star_star, add_mul, mul_add]
  have e1 : S.wA x * S.wB y = -(S.wB y * S.wA x) := eq_neg_of_add_eq_zero_left haa
  have e2 : star (S.wB y) * star (S.wA x) = -(star (S.wA x) * star (S.wB y)) :=
    eq_neg_of_add_eq_zero_left hcc
  rw [e1, e2]
  abel

/-- Squared norm of a coefficient vector. -/
def vn {κ : Type*} [Fintype κ] (x : κ → ℂ) : ℝ := ∑ i, ‖x i‖ ^ 2

lemma ip_elim_l (x : ιe → ℂ) : (ip (Sum.elim x (0 : ιd → ℂ)) (Sum.elim x 0)).re = vn x := by
  simp only [ip, Fintype.sum_sum_type, Sum.elim_inl, Sum.elim_inr, Pi.zero_apply, mul_zero,
    Finset.sum_const_zero, add_zero, Complex.re_sum, vn]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [Complex.star_def, Complex.conj_mul', ← Complex.ofReal_pow, Complex.ofReal_re]

lemma ip_elim_r (y : ιd → ℂ) : (ip (Sum.elim (0 : ιe → ℂ) y) (Sum.elim 0 y)).re = vn y := by
  simp only [ip, Fintype.sum_sum_type, Sum.elim_inl, Sum.elim_inr, Pi.zero_apply, star_zero,
    zero_mul, Finset.sum_const_zero, zero_add, Complex.re_sum, vn]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [Complex.star_def, Complex.conj_mul', ← Complex.ofReal_pow, Complex.ofReal_re]

/-- Re⟨:O†O:⟩ ≥ −‖y‖² in every state. -/
theorem nord_ge (x : ιe → ℂ) (y : ιd → ℂ) : -vn y ≤ (ρ.ω (S.nord x y)).re := by
  rw [nord_eq_left, map_sub, map_smul, ρ.map_one, smul_eq_mul, mul_one, Complex.sub_re,
    ip_elim_r]
  have := ρ.re_nonneg (S.wA x + star (S.wB y))
  linarith

/-- Re⟨:O†O:⟩ ≤ ‖x‖² in every state. -/
theorem nord_le (x : ιe → ℂ) (y : ιd → ℂ) : (ρ.ω (S.nord x y)).re ≤ vn x := by
  rw [nord_eq_right, map_sub, map_smul, ρ.map_one, smul_eq_mul, mul_one, Complex.sub_re,
    ip_elim_l]
  have := ρ.re_nonneg (star (S.wA x + star (S.wB y)))
  rw [star_star] at this
  linarith

/-- Pointwise bound used under the integral: s Re⟨:O†O:⟩ ≥ −(s⁺‖y‖² + s⁻‖x‖²). -/
theorem weighted_nord_ge (s : ℝ) (x : ιe → ℂ) (y : ιd → ℂ) :
    -(max s 0 * vn y + max (-s) 0 * vn x) ≤ s * (ρ.ω (S.nord x y)).re := by
  have h1 := S.nord_ge ρ x y
  have h2 := S.nord_le ρ x y
  have hx : 0 ≤ vn x := Finset.sum_nonneg fun i _ => sq_nonneg _
  have hy : 0 ≤ vn y := Finset.sum_nonneg fun i _ => sq_nonneg _
  rcases le_total 0 s with hs | hs
  · rw [max_eq_left hs, max_eq_right (by linarith : -s ≤ 0)]
    nlinarith
  · rw [max_eq_right hs, max_eq_left (by linarith : 0 ≤ -s)]
    nlinarith

/-- The complex-linear functional whose real part is the stress mean. -/
def Wf (Ae : Matrix ιe ιe ℂ) (Ad : Matrix ιd ιd ℂ) (B : Matrix ιe ιd ℂ) : ℂ :=
  (∑ i, ∑ j, Ae i j * S.gammaE ρ j i) + (∑ i, ∑ j, Ad i j * S.gammaD ρ j i)
    + 2 * ∑ i, ∑ j, B i j * star (S.alpha ρ i j)

lemma stress_re_Wf (Ae : Matrix ιe ιe ℂ) (Ad : Matrix ιd ιd ℂ) (B : Matrix ιe ιd ℂ) :
    (ρ.ω (S.stress Ae Ad B)).re = (S.Wf ρ Ae Ad B).re := by
  rw [stress_re]
  simp only [Wf, Matrix.trace, Matrix.diag, Matrix.mul_apply, Complex.add_re]
  congr 1
  simp [Complex.mul_re]

section Rep

variable {Θ : Type*} [MeasurableSpace Θ] (μ : Measure Θ)

/-- **Paper II Theorem 1, finite-mode skeleton.** If the packet matrices of the stress have a
positive representation, Ae = ∫ s x x*, Ad = −∫ s y y*, B = ∫ s x yᵀ (real weight s, window
coefficients x_θ, y_θ), then in every state of every finite CAR system
  Re⟨T⟩ ≥ −∫ (s⁺ ‖y_θ‖² + s⁻ ‖x_θ‖²) dμ. -/
theorem stress_ge_of_rep (s : Θ → ℝ) (x : Θ → ιe → ℂ) (y : Θ → ιd → ℂ)
    (Ae : Matrix ιe ιe ℂ) (Ad : Matrix ιd ιd ℂ) (B : Matrix ιe ιd ℂ)
    (hAe : ∀ i j, Ae i j = ∫ θ, (s θ : ℂ) * rk1E (x θ) i j ∂μ)
    (hAd : ∀ i j, Ad i j = ∫ θ, (s θ : ℂ) * rk1D (y θ) i j ∂μ)
    (hB : ∀ i j, B i j = ∫ θ, (s θ : ℂ) * rk1B (x θ) (y θ) i j ∂μ)
    (iAe : ∀ i j, Integrable (fun θ => (s θ : ℂ) * rk1E (x θ) i j) μ)
    (iAd : ∀ i j, Integrable (fun θ => (s θ : ℂ) * rk1D (y θ) i j) μ)
    (iB : ∀ i j, Integrable (fun θ => (s θ : ℂ) * rk1B (x θ) (y θ) i j) μ)
    (iC : Integrable (fun θ => max (s θ) 0 * vn (y θ) + max (-s θ) 0 * vn (x θ)) μ) :
    -∫ θ, (max (s θ) 0 * vn (y θ) + max (-s θ) 0 * vn (x θ)) ∂μ
      ≤ (ρ.ω (S.stress Ae Ad B)).re := by
  -- the three blocks as integrals
  have i1 : Integrable (fun θ => ∑ i, ∑ j, ((s θ : ℂ) * rk1E (x θ) i j) * S.gammaE ρ j i) μ :=
    integrable_finsetSum _ fun i _ => integrable_finsetSum _ fun j _ => (iAe i j).mul_const _
  have i2 : Integrable (fun θ => ∑ i, ∑ j, ((s θ : ℂ) * rk1D (y θ) i j) * S.gammaD ρ j i) μ :=
    integrable_finsetSum _ fun i _ => integrable_finsetSum _ fun j _ => (iAd i j).mul_const _
  have i3 : Integrable (fun θ => ∑ i, ∑ j, ((s θ : ℂ) * rk1B (x θ) (y θ) i j)
      * star (S.alpha ρ i j)) μ :=
    integrable_finsetSum _ fun i _ => integrable_finsetSum _ fun j _ => (iB i j).mul_const _
  have hE : (∑ i, ∑ j, Ae i j * S.gammaE ρ j i)
      = ∫ θ, ∑ i, ∑ j, ((s θ : ℂ) * rk1E (x θ) i j) * S.gammaE ρ j i ∂μ := by
    rw [integral_finsetSum _ fun i _ => integrable_finsetSum _ fun j _ =>
      (iAe i j).mul_const _]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [integral_finsetSum _ fun j _ => (iAe i j).mul_const _]
    refine Finset.sum_congr rfl fun j _ => ?_
    rw [integral_mul_const, hAe]
  have hD : (∑ i, ∑ j, Ad i j * S.gammaD ρ j i)
      = ∫ θ, ∑ i, ∑ j, ((s θ : ℂ) * rk1D (y θ) i j) * S.gammaD ρ j i ∂μ := by
    rw [integral_finsetSum _ fun i _ => integrable_finsetSum _ fun j _ =>
      (iAd i j).mul_const _]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [integral_finsetSum _ fun j _ => (iAd i j).mul_const _]
    refine Finset.sum_congr rfl fun j _ => ?_
    rw [integral_mul_const, hAd]
  have hP : (∑ i, ∑ j, B i j * star (S.alpha ρ i j))
      = ∫ θ, ∑ i, ∑ j, ((s θ : ℂ) * rk1B (x θ) (y θ) i j) * star (S.alpha ρ i j) ∂μ := by
    rw [integral_finsetSum _ fun i _ => integrable_finsetSum _ fun j _ =>
      (iB i j).mul_const _]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [integral_finsetSum _ fun j _ => (iB i j).mul_const _]
    refine Finset.sum_congr rfl fun j _ => ?_
    rw [integral_mul_const, hB]
  -- the integrand is s(θ) times the functional on the rank-one data
  obtain ⟨G, hGd⟩ : ∃ G : Θ → ℂ, G = fun θ =>
      (s θ : ℂ) * S.Wf ρ (rk1E (x θ)) (rk1D (y θ)) (rk1B (x θ) (y θ)) := ⟨_, rfl⟩
  have hGexp : ∀ θ, G θ = (∑ i, ∑ j, ((s θ : ℂ) * rk1E (x θ) i j) * S.gammaE ρ j i)
      + (∑ i, ∑ j, ((s θ : ℂ) * rk1D (y θ) i j) * S.gammaD ρ j i)
      + 2 * ∑ i, ∑ j, ((s θ : ℂ) * rk1B (x θ) (y θ) i j) * star (S.alpha ρ i j) := by
    intro θ
    rw [hGd]
    simp only [Wf, mul_add, Finset.mul_sum, mul_assoc]
    congr 1
    exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => by ring
  have hGi : Integrable G μ := by
    have : G = fun θ => (∑ i, ∑ j, ((s θ : ℂ) * rk1E (x θ) i j) * S.gammaE ρ j i)
      + (∑ i, ∑ j, ((s θ : ℂ) * rk1D (y θ) i j) * S.gammaD ρ j i)
      + 2 * ∑ i, ∑ j, ((s θ : ℂ) * rk1B (x θ) (y θ) i j) * star (S.alpha ρ i j) := funext hGexp
    rw [this]
    exact (i1.add i2).add (i3.const_mul 2)
  have hW : S.Wf ρ Ae Ad B = ∫ θ, G θ ∂μ := by
    rw [integral_congr_ae (Filter.Eventually.of_forall hGexp)]
    rw [integral_add (f := fun θ => (∑ i, ∑ j, ((s θ : ℂ) * rk1E (x θ) i j) * S.gammaE ρ j i)
      + (∑ i, ∑ j, ((s θ : ℂ) * rk1D (y θ) i j) * S.gammaD ρ j i))
      (g := fun θ => 2 * ∑ i, ∑ j, ((s θ : ℂ) * rk1B (x θ) (y θ) i j) * star (S.alpha ρ i j))
      (i1.add i2) (i3.const_mul 2)]
    rw [integral_add i1 i2, integral_const_mul, ← hE, ← hD, ← hP]
    rfl
  have hGre : ∀ θ, (G θ).re = s θ * (ρ.ω (S.nord (x θ) (y θ))).re := by
    intro θ
    rw [hGd]
    dsimp only
    rw [Complex.re_ofReal_mul, ← stress_re_Wf, stress_rank_one]
  rw [stress_re_Wf, hW, ← integral_neg]
  have hre : (∫ θ, G θ ∂μ).re = ∫ θ, (G θ).re ∂μ := (integral_re hGi).symm
  rw [hre]
  refine integral_mono iC.neg hGi.re fun θ => ?_
  dsimp only
  rw [hGre]
  exact S.weighted_nord_ge ρ (s θ) (x θ) (y θ)

end Rep

end FNE.CAR.CARSystem

namespace FNE.PaperIIThm1

/-- The frequency multiplier of Theorem 1. For signed light-cone momenta P = (e, a, q₁, q₂) and
P′ = (f, b, p₁, p₂) on the shells e a = L(P), f b = L(P′), with L(a, q) = a² + (|q|² + m²)/4, the
product e f r_a (r = (P + P′)/2, d = P − P′) is
  r_e [L(r) + ¼ Σ cᵢ dᵢ²] − ½ d_e Σ cᵢ rᵢ dᵢ,   c = (1, ¼, ¼). -/
theorem shell_multiplier (m e a q1 q2 f b p1 p2 : ℝ)
    (hP : e * a = a ^ 2 + (q1 ^ 2 + q2 ^ 2 + m ^ 2) / 4)
    (hP' : f * b = b ^ 2 + (p1 ^ 2 + p2 ^ 2 + m ^ 2) / 4) :
    e * f * ((a + b) / 2)
      = (e + f) / 2 * (((a + b) / 2) ^ 2 + (((q1 + p1) / 2) ^ 2 + ((q2 + p2) / 2) ^ 2 + m ^ 2) / 4
          + 1 / 4 * ((a - b) ^ 2 + 1 / 4 * (q1 - p1) ^ 2 + 1 / 4 * (q2 - p2) ^ 2))
        - 1 / 2 * (e - f) * ((a + b) / 2 * (a - b) + 1 / 4 * ((q1 + p1) / 2) * (q1 - p1)
          + 1 / 4 * ((q2 + p2) / 2) * (q2 - p2)) := by
  linear_combination (f / 2) * hP + (e / 2) * hP'

/-- Bessel's inequality for window coefficients: for orthonormal orbitals ψᵢ and any square-integrable
window vector v, Σᵢ |⟨ψᵢ, v⟩|² ≤ ‖v‖². This makes the constant of `stress_ge_of_rep` independent of the
orbitals. -/
theorem bessel_fun {κ : Type*} [Fintype κ] [DecidableEq κ] (ψ : κ → FNE.PaperIIKernel.V3 → ℂ)
    (hψ : ∀ i, MemLp (ψ i) 2) (hon : ∀ i j, ∫ p, conj (ψ i p) * ψ j p = if i = j then 1 else 0)
    (v : FNE.PaperIIKernel.V3 → ℂ) (hv : MemLp v 2) :
    FNE.CAR.CARSystem.vn (fun i => ∫ p, conj (ψ i p) * v p) ≤ ∫ p, ‖v p‖ ^ 2 := by
  have hin : ∀ (f g : FNE.PaperIIKernel.V3 → ℂ) (hf : MemLp f 2) (hg : MemLp g 2),
      inner ℂ (hf.toLp f) (hg.toLp g) = ∫ p, conj (f p) * g p := by
    intro f g hf hg
    rw [MeasureTheory.L2.inner_def]
    refine integral_congr_ae ?_
    filter_upwards [hf.coeFn_toLp, hg.coeFn_toLp] with p h1 h2
    rw [h1, h2, RCLike.inner_apply, mul_comm]
  have hON : Orthonormal ℂ (fun i => (hψ i).toLp (ψ i)) :=
    orthonormal_iff_ite.2 fun i j => by rw [hin, hon]
  have hB := hON.sum_inner_products_le (s := Finset.univ) (x := hv.toLp v)
  have hW : ‖hv.toLp v‖ ^ 2 = ∫ p, ‖v p‖ ^ 2 := by
    rw [← @inner_self_eq_norm_sq ℂ, hin]
    have : (fun p => conj (v p) * v p) = fun p => ((‖v p‖ ^ 2 : ℝ) : ℂ) := by
      funext p; rw [Complex.conj_mul', Complex.ofReal_pow]
    rw [this, integral_complex_ofReal]
    simp
  rw [hW] at hB
  simp only [FNE.CAR.CARSystem.vn]
  convert hB using 2 with i
  rw [hin]

open FNE.CAR FNE.CAR.CARSystem in
/-- **Theorem 1, finite-mode form with orbital-independent constant.** Suppose the packet matrices
of orthonormal electron orbitals ψe and positron orbitals ψd have a positive representation whose
window coefficients are overlaps with square-integrable window vectors Ve θ, Vd θ. Then in every
state of every finite CAR system the stress mean is at least
  −C,   C = ∫ (s⁺ ‖Vd θ‖² + s⁻ ‖Ve θ‖²) dμ,
a constant that does not depend on the orbitals or the state. -/
theorem thm1_of_window_rep {𝒜 : Type*} [Ring 𝒜] [StarRing 𝒜] [Algebra ℂ 𝒜] [StarModule ℂ 𝒜]
    {ιe ιd : Type*} [Fintype ιe] [DecidableEq ιe] [Fintype ιd] [DecidableEq ιd]
    (S : CARSystem (ιe ⊕ ιd) 𝒜) (ρ : State 𝒜)
    {Θ : Type*} [MeasurableSpace Θ] (μ : Measure Θ)
    (ψe : ιe → FNE.PaperIIKernel.V3 → ℂ) (ψd : ιd → FNE.PaperIIKernel.V3 → ℂ)
    (hψe : ∀ i, MemLp (ψe i) 2) (hψd : ∀ j, MemLp (ψd j) 2)
    (hone : ∀ i i', ∫ p, conj (ψe i p) * ψe i' p = if i = i' then 1 else 0)
    (hond : ∀ j j', ∫ p, conj (ψd j p) * ψd j' p = if j = j' then 1 else 0)
    (s : Θ → ℝ) (Ve Vd : Θ → FNE.PaperIIKernel.V3 → ℂ)
    (hVe : ∀ θ, MemLp (Ve θ) 2) (hVd : ∀ θ, MemLp (Vd θ) 2)
    (Ae : Matrix ιe ιe ℂ) (Ad : Matrix ιd ιd ℂ) (B : Matrix ιe ιd ℂ)
    (hAe : ∀ i j, Ae i j = ∫ θ, (s θ : ℂ) * rk1E (fun i => ∫ p, conj (ψe i p) * Ve θ p) i j ∂μ)
    (hAd : ∀ i j, Ad i j = ∫ θ, (s θ : ℂ) * rk1D (fun j => ∫ p, conj (ψd j p) * Vd θ p) i j ∂μ)
    (hB : ∀ i j, B i j = ∫ θ, (s θ : ℂ) * rk1B (fun i => ∫ p, conj (ψe i p) * Ve θ p)
      (fun j => ∫ p, conj (ψd j p) * Vd θ p) i j ∂μ)
    (iAe : ∀ i j, Integrable (fun θ => (s θ : ℂ)
      * rk1E (fun i => ∫ p, conj (ψe i p) * Ve θ p) i j) μ)
    (iAd : ∀ i j, Integrable (fun θ => (s θ : ℂ)
      * rk1D (fun j => ∫ p, conj (ψd j p) * Vd θ p) i j) μ)
    (iB : ∀ i j, Integrable (fun θ => (s θ : ℂ) * rk1B (fun i => ∫ p, conj (ψe i p) * Ve θ p)
      (fun j => ∫ p, conj (ψd j p) * Vd θ p) i j) μ)
    (iC : Integrable (fun θ => max (s θ) 0 * vn (fun j => ∫ p, conj (ψd j p) * Vd θ p)
      + max (-s θ) 0 * vn (fun i => ∫ p, conj (ψe i p) * Ve θ p)) μ)
    (iCV : Integrable (fun θ => max (s θ) 0 * (∫ p, ‖Vd θ p‖ ^ 2)
      + max (-s θ) 0 * (∫ p, ‖Ve θ p‖ ^ 2)) μ) :
    -∫ θ, (max (s θ) 0 * (∫ p, ‖Vd θ p‖ ^ 2) + max (-s θ) 0 * (∫ p, ‖Ve θ p‖ ^ 2)) ∂μ
      ≤ (ρ.ω (S.stress Ae Ad B)).re := by
  refine le_trans ?_ (S.stress_ge_of_rep ρ μ s _ _ Ae Ad B hAe hAd hB iAe iAd iB iC)
  rw [neg_le_neg_iff]
  refine integral_mono iC iCV fun θ => ?_
  have h1 := bessel_fun ψe hψe hone (Ve θ) (hVe θ)
  have h2 := bessel_fun ψd hψd hond (Vd θ) (hVd θ)
  have hs1 : 0 ≤ max (s θ) 0 := le_max_right _ _
  have hs2 : 0 ≤ max (-s θ) 0 := le_max_right _ _
  exact add_le_add (mul_le_mul_of_nonneg_left h2 hs1) (mul_le_mul_of_nonneg_left h1 hs2)

end FNE.PaperIIThm1
