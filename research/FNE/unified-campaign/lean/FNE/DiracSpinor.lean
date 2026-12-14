/-
# The Dirac spinor layer of Paper III, §1

The kernels (1)-(2) rest on one spinor identity: with M = 1 - α·n for a unit vector n,

  M^{1/2} U U† M^{1/2} = M^{1/2} V V† M^{1/2} = (λ_p / E_p) M/2,   λ_p = E_p - n·p,

where U U† = (1 + h(p)/E)/2, V V† = (1 - h(-p)/E)/2, h(p) = α·p + β m. Proved here:

* `alpha`, `beta` : the Dirac matrices (standard representation), and `clifford`, `clifford_beta`,
  `beta_sq` : {αᵢ, αⱼ} = 2δᵢⱼ, {αᵢ, β} = 0, β² = 1, by direct computation.
* `alphaN_sq` : (α·n)² = |n|², so = 1 for a unit vector.
* `anticomm_transverse` : α·q + mβ anticommutes with α·n when q ⊥ n.
* `M_sq` : M² = 2M, so M/2 is a projection and M^{1/2} = M/√2.
* `sandwich_abstract` : in any ring, if A² = 1 and T anticommutes with A, then
  (1-A)(c + aA + T)(1-A) = 2(c-a)(1-A) (compression kills the transverse Clifford part and β).
* `spin_sum_U`, `spin_sum_V` : M (U U†) M = M (V V†) M = (λ/E) M, which is the displayed identity
  since M^{1/2} = M/√2.
-/
import Mathlib.Analysis.Matrix.Order

open scoped BigOperators Matrix

noncomputable section

set_option linter.unusedSectionVars false

namespace FNE.Dirac

/-! ## Abstract compression identities -/

section Abstract

variable {R : Type*} [Ring R] [Algebra ℂ R]

lemma M_sq_abstract (A : R) (hA : A * A = 1) : (1 - A) * (1 - A) = (2 : ℂ) • (1 - A) := by
  have : (1 - A) * (1 - A) = 1 - A - A + A * A := by noncomm_ring
  rw [this, hA]; module

lemma MAM (A : R) (hA : A * A = 1) : (1 - A) * A * (1 - A) = (-2 : ℂ) • (1 - A) := by
  have : (1 - A) * A * (1 - A) = A - A * A - A * A + A * A * A := by noncomm_ring
  rw [this, hA, one_mul]; module

lemma MTM (A T : R) (hA : A * A = 1) (hT : T * A = -(A * T)) : (1 - A) * T * (1 - A) = 0 := by
  have hATA : A * T * A = -T := by rw [mul_assoc, hT, mul_neg, ← mul_assoc, hA, one_mul]
  have : (1 - A) * T * (1 - A) = T - A * T - T * A + A * T * A := by noncomm_ring
  rw [this, hT, hATA]; abel

/-- Compression by M = 1 - A: (1-A)(c + aA + T)(1-A) = 2(c-a)(1-A). -/
theorem sandwich_abstract (A T : R) (hA : A * A = 1) (hT : T * A = -(A * T)) (c a : ℂ) :
    (1 - A) * (c • 1 + a • A + T) * (1 - A) = (2 * (c - a)) • (1 - A) := by
  have e : (1 - A) * (c • 1 + a • A + T) * (1 - A)
      = c • ((1 - A) * (1 - A)) + a • ((1 - A) * A * (1 - A)) + (1 - A) * T * (1 - A) := by
    simp only [mul_add, add_mul, mul_smul_comm, smul_mul_assoc, mul_one]
  rw [e, M_sq_abstract A hA, MAM A hA, MTM A T hA hT, smul_smul, smul_smul]
  module

end Abstract

/-! ## The Dirac matrices -/

/-- α₁, α₂, α₃ in the standard representation, αₖ = [[0, σₖ], [σₖ, 0]]. -/
def alpha : Fin 3 → Matrix (Fin 4) (Fin 4) ℂ :=
  ![!![0, 0, 0, 1; 0, 0, 1, 0; 0, 1, 0, 0; 1, 0, 0, 0],
    !![0, 0, 0, -Complex.I; 0, 0, Complex.I, 0; 0, -Complex.I, 0, 0; Complex.I, 0, 0, 0],
    !![0, 0, 1, 0; 0, 0, 0, -1; 1, 0, 0, 0; 0, -1, 0, 0]]

/-- β = diag(1, 1, -1, -1). -/
def beta : Matrix (Fin 4) (Fin 4) ℂ := !![1, 0, 0, 0; 0, 1, 0, 0; 0, 0, -1, 0; 0, 0, 0, -1]

theorem clifford (i j : Fin 3) :
    alpha i * alpha j + alpha j * alpha i = if i = j then (2 : ℂ) • 1 else 0 := by
  fin_cases i <;> fin_cases j <;>
    (ext a b; fin_cases a <;> fin_cases b <;>
      simp [alpha, Matrix.mul_apply, Fin.sum_univ_four, Matrix.one_apply] <;> ring_nf <;>
      simp [Complex.I_sq] <;> norm_num)

theorem clifford_beta (i : Fin 3) : alpha i * beta + beta * alpha i = 0 := by
  fin_cases i <;>
    (ext a b; fin_cases a <;> fin_cases b <;>
      simp [alpha, beta, Matrix.mul_apply, Fin.sum_univ_four])

theorem beta_sq : beta * beta = 1 := by
  ext a b; fin_cases a <;> fin_cases b <;> simp [beta, Matrix.mul_apply, Fin.sum_univ_four,
    Matrix.one_apply]

/-- α·v for a real vector v. -/
def alphaDot (v : Fin 3 → ℝ) : Matrix (Fin 4) (Fin 4) ℂ := ∑ i, (v i : ℂ) • alpha i

def dot (u v : Fin 3 → ℝ) : ℝ := ∑ i, u i * v i

/-- (α·u)(α·v) + (α·v)(α·u) = 2 (u·v). -/
theorem alphaDot_anticomm (u v : Fin 3 → ℝ) :
    alphaDot u * alphaDot v + alphaDot v * alphaDot u = (2 * (dot u v : ℂ)) • 1 := by
  calc alphaDot u * alphaDot v + alphaDot v * alphaDot u
      = ∑ i, ∑ j, ((u i : ℂ) * v j) • (alpha i * alpha j)
          + ∑ i, ∑ j, ((v i : ℂ) * u j) • (alpha i * alpha j) := by
        simp only [alphaDot, Finset.sum_mul, Finset.mul_sum, smul_mul_smul_comm]
        rw [Finset.sum_comm (f := fun x y => ((u y : ℂ) * v x) • (alpha y * alpha x)),
          Finset.sum_comm (f := fun x y => ((v y : ℂ) * u x) • (alpha y * alpha x))]
    _ = ∑ i, ∑ j, ((u i : ℂ) * v j) • (alpha i * alpha j + alpha j * alpha i) := by
        rw [Finset.sum_comm (f := fun i j => ((v i : ℂ) * u j) • (alpha i * alpha j)),
          ← Finset.sum_add_distrib]
        refine Finset.sum_congr rfl fun i _ => ?_
        rw [← Finset.sum_add_distrib]
        refine Finset.sum_congr rfl fun j _ => ?_
        rw [smul_add, mul_comm (v j : ℂ)]
    _ = ∑ i, ((u i : ℂ) * v i) • ((2 : ℂ) • (1 : Matrix (Fin 4) (Fin 4) ℂ)) := by
        refine Finset.sum_congr rfl fun i _ => ?_
        simp only [clifford, smul_ite, smul_zero, Finset.sum_ite_eq, Finset.mem_univ, ite_true]
    _ = (2 * (dot u v : ℂ)) • 1 := by
        simp only [smul_smul]
        rw [← Finset.sum_smul]
        congr 1
        simp only [dot, Complex.ofReal_sum, Complex.ofReal_mul, Finset.mul_sum]
        exact Finset.sum_congr rfl fun i _ => by ring

/-- (α·n)² = |n|² = 1 for a unit vector. -/
theorem alphaN_sq (n : Fin 3 → ℝ) (hn : dot n n = 1) : alphaDot n * alphaDot n = 1 := by
  have h := alphaDot_anticomm n n
  have h2 : (2 : ℂ) • (alphaDot n * alphaDot n) = (2 : ℂ) • (1 : Matrix (Fin 4) (Fin 4) ℂ) := by
    rw [two_smul, h, hn]; simp
  exact smul_right_injective _ (two_ne_zero) h2

theorem beta_anticomm (v : Fin 3 → ℝ) : beta * alphaDot v + alphaDot v * beta = 0 := by
  simp only [alphaDot, Finset.mul_sum, Finset.sum_mul, mul_smul_comm, smul_mul_assoc,
    ← Finset.sum_add_distrib, ← smul_add]
  refine Finset.sum_eq_zero fun i _ => ?_
  rw [add_comm, clifford_beta, smul_zero]

/-- The transverse part r(α·q) + sβ anticommutes with α·n when q ⊥ n. -/
theorem anticomm_transverse (n q : Fin 3 → ℝ) (hq : dot q n = 0) (r s : ℂ) :
    (r • alphaDot q + s • beta) * alphaDot n = -(alphaDot n * (r • alphaDot q + s • beta)) := by
  have h1 := alphaDot_anticomm q n
  rw [hq] at h1
  have h2 := beta_anticomm n
  rw [eq_neg_iff_add_eq_zero]
  have : (r • alphaDot q + s • beta) * alphaDot n + alphaDot n * (r • alphaDot q + s • beta)
      = r • (alphaDot q * alphaDot n + alphaDot n * alphaDot q)
        + s • (beta * alphaDot n + alphaDot n * beta) := by
    simp only [add_mul, mul_add, smul_mul_assoc, mul_smul_comm, smul_add]; abel
  rw [this, h1, h2]; simp

/-- M² = 2M: M/2 is a projection, so M^{1/2} = M/√2. -/
theorem M_sq (n : Fin 3 → ℝ) (hn : dot n n = 1) :
    (1 - alphaDot n) * (1 - alphaDot n) = (2 : ℂ) • (1 - alphaDot n) :=
  M_sq_abstract _ (alphaN_sq n hn)

/-- α·p = (n·p) α·n + α·q with q = p - (n·p) n. -/
lemma alphaDot_decomp (n p : Fin 3 → ℝ) :
    alphaDot p = (dot n p : ℂ) • alphaDot n + alphaDot (fun i => p i - dot n p * n i) := by
  simp only [alphaDot, Finset.smul_sum, smul_smul, ← Finset.sum_add_distrib, ← add_smul]
  refine Finset.sum_congr rfl fun i _ => ?_
  congr 1; push_cast; ring

lemma dot_perp (n p : Fin 3 → ℝ) (hn : dot n n = 1) :
    dot (fun i => p i - dot n p * n i) n = 0 := by
  have h : dot (fun i => p i - dot n p * n i) n = dot n p - dot n p * dot n n := by
    simp only [dot, sub_mul, Finset.sum_sub_distrib, Finset.mul_sum]
    congr 1
    · exact Finset.sum_congr rfl fun i _ => mul_comm _ _
    · exact Finset.sum_congr rfl fun i _ => by ring
  rw [h, hn]; ring

/-- h(p) = α·p + β m. -/
def hD (p : Fin 3 → ℝ) (m : ℝ) : Matrix (Fin 4) (Fin 4) ℂ := alphaDot p + (m : ℂ) • beta

/-- **Spin sum, particles**: M (U U†) M = (λ/E) M, U U† = (1 + h(p)/E)/2, λ = E - n·p. -/
theorem spin_sum_U (n p : Fin 3 → ℝ) (hn : dot n n = 1) (m E : ℝ) (hE : E ≠ 0) :
    (1 - alphaDot n) * ((1 / 2 : ℂ) • (1 + (1 / E : ℂ) • hD p m)) * (1 - alphaDot n)
      = (((E - dot n p) / E : ℝ) : ℂ) • (1 - alphaDot n) := by
  set q : Fin 3 → ℝ := fun i => p i - dot n p * n i
  have hX : (1 / 2 : ℂ) • (1 + (1 / E : ℂ) • hD p m)
      = (1 / 2 : ℂ) • 1 + ((1 / (2 * E) : ℂ) * dot n p) • alphaDot n
        + ((1 / (2 * E) : ℂ) • alphaDot q + ((1 / (2 * E) : ℂ) * m) • beta) := by
    rw [hD, alphaDot_decomp n p]
    module
  rw [hX, sandwich_abstract _ _ (alphaN_sq n hn)
    (anticomm_transverse n q (dot_perp n p hn) _ _)]
  congr 1
  push_cast; field_simp

/-- **Spin sum, antiparticles**: M (V V†) M = (λ/E) M, V V† = (1 - h(-p)/E)/2. -/
theorem spin_sum_V (n p : Fin 3 → ℝ) (hn : dot n n = 1) (m E : ℝ) (hE : E ≠ 0) :
    (1 - alphaDot n) * ((1 / 2 : ℂ) • (1 - (1 / E : ℂ) • hD (-p) m)) * (1 - alphaDot n)
      = (((E - dot n p) / E : ℝ) : ℂ) • (1 - alphaDot n) := by
  set q : Fin 3 → ℝ := fun i => p i - dot n p * n i
  have hneg : alphaDot (-p) = -alphaDot p := by
    simp [alphaDot, Finset.sum_neg_distrib]
  have hX : (1 / 2 : ℂ) • (1 - (1 / E : ℂ) • hD (-p) m)
      = (1 / 2 : ℂ) • 1 + ((1 / (2 * E) : ℂ) * dot n p) • alphaDot n
        + ((1 / (2 * E) : ℂ) • alphaDot q + (-(1 / (2 * E) : ℂ) * m) • beta) := by
    rw [hD, hneg, alphaDot_decomp n p]
    module
  rw [hX, sandwich_abstract _ _ (alphaN_sq n hn)
    (anticomm_transverse n q (dot_perp n p hn) _ _)]
  congr 1
  push_cast; field_simp

end FNE.Dirac
