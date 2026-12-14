import FNE.PaperIVThm7
/-
# Paper IV, Theorem 6: the finite steps

Paper IV (draft 2.5) Thm 6 brackets the largest capped standard deviation s(L) between finite
maxima s±_j. This file proves the finite, exact steps of that proof.

* `Plo`, `AL`, `AL_apply`, `AL_hh` : the capped number kernel A^[L] = AP + PA − PAP keeps every
  block except high-high, which it deletes.
* `oneBody_AL`, `cen_TL` : on an input whose high modes are empty, dΓ(A^[L]) acts as dΓ(A), so
  T^[L] = dΓ(A^[L]) + (pair part) has the same deficit and the same centered output as T
  ("This acts as T on the input cap ... the second moment is the squared output norm").
* `sd_shift`, `sd_le_shift` : ‖(T − z)Φ‖² = sd_Φ(T)² + |z − ⟨T⟩|², so sd is the infimum over shifts.
* `sd_lip` : |sd_Φ(T₁) − sd_Φ(T₂)| ≤ ‖(T₁ − T₂)Φ‖ ("this same error bounds the change of standard
  deviation in any state"; mixed states follow by purification).
* `energy_scale` : convexity of the dispersion, E(rp) ≤ r E(p) + (1 − r) m for 0 ≤ r ≤ 1.
* `r_mem`, `dilate_cap` : the paper's r_j = (L/(1+ε) − b)/((1+ε)L − b) lies in (0, 1), and dilating
  every momentum of an n-particle sector with n m ≤ b and total energy ≤ (1+ε)L by r_j brings the
  total to ≤ L/(1+ε) (the identity r(1+ε)L + (1−r)b = L/(1+ε)).

Not here: trace-class bounds on AP_L and B (strip partition), the finite-mode approximation
X_j → I and its trace-norm error δ_j, the convex optimization on finite Fock spaces, the rounding
and partial-trace comparison, and convergence of the dilated kernels.
-/


open scoped Matrix BigOperators ComplexOrder
noncomputable section
set_option linter.unusedSectionVars false

namespace FNE.PaperIV.Thm6

open Matrix FNE.CAR

section Capped
variable {X : Type*} [Fintype X] [DecidableEq X]
variable {ι : Type*} [Fintype ι] [DecidableEq ι]
variable (S : CARSystem ι (Matrix X X ℂ)) (Lo : Finset ι)

/-- Projection onto the low (input-cap) modes. -/
def Plo : Matrix ι ι ℂ := Matrix.diagonal fun a => if a ∈ Lo then 1 else 0

/-- The capped number kernel A^[L] = AP + PA − PAP: only the high-high block is deleted. -/
def AL (A : Matrix ι ι ℂ) : Matrix ι ι ℂ := A * Plo Lo + Plo Lo * A - Plo Lo * A * Plo Lo

lemma AL_apply (A : Matrix ι ι ℂ) (a b : ι) :
    AL Lo A a b = if a ∈ Lo ∨ b ∈ Lo then A a b else 0 := by
  simp only [AL, Plo, Matrix.sub_apply, Matrix.add_apply, Matrix.mul_diagonal,
    Matrix.diagonal_mul]
  split_ifs <;> simp_all

lemma AL_hh (A : Matrix ι ι ℂ) (a b : ι) (ha : a ∉ Lo) (hb : b ∉ Lo) : AL Lo A a b = 0 := by
  rw [AL_apply]; simp [ha, hb]

/-- On an input whose high modes are empty, dΓ(A^[L]) acts as dΓ(A). -/
lemma oneBody_AL {Φ : X → ℂ} (hΦ : ∀ b, b ∉ Lo → S.c b *ᵥ Φ = 0) (A : Matrix ι ι ℂ) :
    S.oneBody (AL Lo A) *ᵥ Φ = S.oneBody A *ᵥ Φ := by
  simp only [CARSystem.oneBody, Matrix.sum_mulVec, Matrix.smul_mulVec, ← mulVec_mulVec]
  refine Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun b _ => ?_
  by_cases hb : b ∈ Lo
  · rw [AL_apply, if_pos (Or.inr hb)]
  · rw [hΦ b hb]; simp

/-- Hence T^[L] = dΓ(A^[L]) + Q has the same output as T = dΓ(A) + Q on such an input, so the
same deficit and the same centered output (standard deviation), for any pair part Q. -/
theorem cen_TL {Φ : X → ℂ} (hΦ : ∀ b, b ∉ Lo → S.c b *ᵥ Φ = 0) (A : Matrix ι ι ℂ)
    (Q : Matrix X X ℂ) :
    Thm7.dfc (S.oneBody (AL Lo A) + Q) Φ = Thm7.dfc (S.oneBody A + Q) Φ ∧
      Thm7.cen (S.oneBody (AL Lo A) + Q) Φ = Thm7.cen (S.oneBody A + Q) Φ := by
  have h : (S.oneBody (AL Lo A) + Q) *ᵥ Φ = (S.oneBody A + Q) *ᵥ Φ := by
    rw [add_mulVec, add_mulVec, oneBody_AL S Lo hΦ]
  have hd : Thm7.dfc (S.oneBody (AL Lo A) + Q) Φ = Thm7.dfc (S.oneBody A + Q) Φ := by
    simp only [Thm7.dfc, h]
  refine ⟨hd, ?_⟩
  rw [Thm7.cen, Thm7.cen, hd, add_mulVec, add_mulVec (S.oneBody A + Q), h]

end Capped

section SD
variable {X : Type*} [Fintype X] [DecidableEq X]
variable (Φ : X → ℂ)

open FNE.PaperIV.Thm7

/-- sd as an infimum: ‖(T − z)Φ‖² = sd_Φ(T)² + |z − ⟨T⟩|² for every complex z. -/
lemma sd_shift (T : Matrix X X ℂ) (hT : T.IsHermitian) (h1 : star Φ ⬝ᵥ Φ = 1) (z : ℂ) :
    ‖WithLp.toLp 2 ((T - z • (1 : Matrix X X ℂ)) *ᵥ Φ)‖ ^ 2
      = ‖WithLp.toLp 2 (cen T Φ)‖ ^ 2 + Complex.normSq ((dfc T Φ : ℂ) + z) := by
  have hc : (T - z • (1 : Matrix X X ℂ)) *ᵥ Φ = cen T Φ - ((dfc T Φ : ℂ) + z) • Φ := by
    rw [cen, sub_mulVec, add_mulVec, Matrix.smul_mulVec, Matrix.smul_mulVec, one_mulVec, add_smul]
    abel
  have ho := cen_orth T Φ hT h1
  have ho' : star (cen T Φ) ⬝ᵥ Φ = 0 := by
    have : star (cen T Φ) ⬝ᵥ Φ = star (star Φ ⬝ᵥ cen T Φ) := by
      simp [dotProduct, star_sum, mul_comm]
    rw [this, ho, star_zero]
  rw [hc, Prop5.norm_toLp_sq, Prop5.norm_toLp_sq, star_sub, star_smul, sub_dotProduct,
    dotProduct_sub, dotProduct_sub, smul_dotProduct, dotProduct_smul, smul_dotProduct,
    dotProduct_smul, ho, ho', h1]
  simp only [smul_eq_mul, mul_zero, mul_one, sub_zero, zero_sub, sub_neg_eq_add, Complex.add_re]
  congr 1
  rw [Complex.normSq_apply, Complex.mul_re, Complex.star_def, Complex.conj_re, Complex.conj_im]
  ring

lemma sd_le_shift (T : Matrix X X ℂ) (hT : T.IsHermitian) (h1 : star Φ ⬝ᵥ Φ = 1) (z : ℂ) :
    ‖WithLp.toLp 2 (cen T Φ)‖ ≤ ‖WithLp.toLp 2 ((T - z • (1 : Matrix X X ℂ)) *ᵥ Φ)‖ := by
  refine (pow_le_pow_iff_left₀ (norm_nonneg _) (norm_nonneg _) two_ne_zero).1 ?_
  rw [sd_shift Φ T hT h1 z]
  linarith [Complex.normSq_nonneg ((dfc T Φ : ℂ) + z)]

/-- **The output error bounds the change of standard deviation** (Thm 6 proof, finite form):
|sd_Φ(T₁) − sd_Φ(T₂)| ≤ ‖(T₁ − T₂)Φ‖. -/
theorem sd_lip (T₁ T₂ : Matrix X X ℂ) (h₁ : T₁.IsHermitian) (h₂ : T₂.IsHermitian)
    (h1 : star Φ ⬝ᵥ Φ = 1) :
    |‖WithLp.toLp 2 (cen T₁ Φ)‖ - ‖WithLp.toLp 2 (cen T₂ Φ)‖|
      ≤ ‖WithLp.toLp 2 ((T₁ - T₂) *ᵥ Φ)‖ := by
  have key : ∀ A B : Matrix X X ℂ, A.IsHermitian →
      ‖WithLp.toLp 2 (cen A Φ)‖ ≤ ‖WithLp.toLp 2 (cen B Φ)‖ + ‖WithLp.toLp 2 ((A - B) *ᵥ Φ)‖ := by
    intro A B hA
    have h := sd_le_shift Φ A hA h1 (-(dfc B Φ : ℂ))
    have e : (A - (-(dfc B Φ : ℂ)) • (1 : Matrix X X ℂ)) *ᵥ Φ = cen B Φ + (A - B) *ᵥ Φ := by
      rw [cen, sub_mulVec, add_mulVec, sub_mulVec, neg_smul, Matrix.neg_mulVec]
      abel
    rw [e, WithLp.toLp_add] at h
    exact h.trans (norm_add_le _ _)
  have k1 := key T₁ T₂ h₁
  have k2 := key T₂ T₁ h₂
  have e : (T₂ - T₁) *ᵥ Φ = -((T₁ - T₂) *ᵥ Φ) := by rw [← neg_mulVec, neg_sub]
  rw [e, WithLp.toLp_neg, norm_neg] at k2
  rw [abs_le]; constructor <;> linarith

end SD

section Scaling

/-- Convexity of the dispersion: E(rp) ≤ r E(p) + (1 − r) m for 0 ≤ r ≤ 1. -/
lemma energy_scale {m r p : ℝ} (hm : 0 ≤ m) (hr0 : 0 ≤ r) (hr1 : r ≤ 1) :
    √(m ^ 2 + (r * p) ^ 2) ≤ r * √(m ^ 2 + p ^ 2) + (1 - r) * m := by
  have hE : m ≤ √(m ^ 2 + p ^ 2) := Real.le_sqrt_of_sq_le (by nlinarith [sq_nonneg p])
  have hE0 : 0 ≤ √(m ^ 2 + p ^ 2) := Real.sqrt_nonneg _
  have hsq := Real.sq_sqrt (by positivity : (0 : ℝ) ≤ m ^ 2 + p ^ 2)
  rw [Real.sqrt_le_left (by nlinarith)]
  have key : (r * √(m ^ 2 + p ^ 2) + (1 - r) * m) ^ 2 - (m ^ 2 + (r * p) ^ 2)
      = 2 * (r * (1 - r)) * (m * (√(m ^ 2 + p ^ 2) - m)) := by
    linear_combination r ^ 2 * hsq
  nlinarith [mul_nonneg (mul_nonneg hr0 (sub_nonneg.2 hr1)) (mul_nonneg hm (sub_nonneg.2 hE))]

/-- The paper's dilation factor r = (L/(1+ε) − b)/((1+ε)L − b) lies in (0, 1). -/
lemma r_mem {L ε b : ℝ} (hL : 0 < L) (hε : 0 < ε) (hb : 0 ≤ b) (hbL : b < L / (1 + ε)) :
    0 < (L / (1 + ε) - b) / ((1 + ε) * L - b) ∧ (L / (1 + ε) - b) / ((1 + ε) * L - b) < 1 := by
  have h1 : L / (1 + ε) < (1 + ε) * L := by
    rw [div_lt_iff₀ (by linarith)]; nlinarith [mul_pos hε hL, mul_pos (mul_pos hε hε) hL]
  have hden : 0 < (1 + ε) * L - b := by linarith
  constructor
  · exact div_pos (by linarith) hden
  · rw [div_lt_one hden]; linarith

/-- **Uniform comparison step.** If n particles of mass m (n m ≤ b) have total energy at most
(1 + ε)L, dilating all momenta by r = (L/(1+ε) − b)/((1+ε)L − b) brings the total to at most
L/(1 + ε). -/
theorem dilate_cap {n : ℕ} (p : Fin n → ℝ) {m L ε b : ℝ} (hm : 0 ≤ m) (hL : 0 < L) (hε : 0 < ε)
    (hb : 0 ≤ b) (hbL : b < L / (1 + ε)) (hnm : n * m ≤ b)
    (hE : ∑ i, √(m ^ 2 + p i ^ 2) ≤ (1 + ε) * L) :
    ∑ i, √(m ^ 2 + ((L / (1 + ε) - b) / ((1 + ε) * L - b) * p i) ^ 2) ≤ L / (1 + ε) := by
  set r := (L / (1 + ε) - b) / ((1 + ε) * L - b)
  obtain ⟨hr0, hr1⟩ := r_mem hL hε hb hbL
  have hden : 0 < (1 + ε) * L - b := by
    have : L / (1 + ε) < (1 + ε) * L := by rw [div_lt_iff₀ (by linarith)]; nlinarith [mul_pos hε hL, mul_pos (mul_pos hε hε) hL]
    linarith
  have hid : r * ((1 + ε) * L) + (1 - r) * b = L / (1 + ε) := by
    have h := div_mul_cancel₀ (L / (1 + ε) - b) hden.ne'
    linear_combination h
  calc ∑ i, √(m ^ 2 + (r * p i) ^ 2)
      ≤ ∑ i, (r * √(m ^ 2 + p i ^ 2) + (1 - r) * m) :=
        Finset.sum_le_sum fun i _ => energy_scale hm hr0.le hr1.le
    _ = r * ∑ i, √(m ^ 2 + p i ^ 2) + (1 - r) * (n * m) := by
        rw [Finset.sum_add_distrib, Finset.mul_sum]; simp; ring
    _ ≤ r * ((1 + ε) * L) + (1 - r) * b := by
        have h1r : 0 ≤ 1 - r := by linarith
        nlinarith [mul_le_mul_of_nonneg_left hE hr0.le, mul_le_mul_of_nonneg_left hnm h1r]
    _ = L / (1 + ε) := hid

end Scaling

end FNE.PaperIV.Thm6
