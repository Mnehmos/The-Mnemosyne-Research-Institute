/-
# Paper I, Eq. (2): the light-cone spinor U(p)

With αz² = 1, αz Hermitian, C Hermitian, C αz = -αz C and C² = 4ab, a unit spinor w with
αz w = -w, and U = √(a/E) (w + C w/(2a)), E = a + b, p_z = b - a:

* `U_eigen`  : H U = E U for H = p_z αz + C,
* `U_norm`   : U† U = 1,
* `AU_eq`    : A U = √(a/E) w for A = (1 - αz)/2 (so A U does not depend on the azimuth of p⊥).

`C_standard` instantiates the hypotheses with the standard Dirac matrices: C = α·q + m β with
q ⊥ z, C² = (|q|² + m²) = 4ab on the mass shell.
-/
import FNE.DiracSpinor

open scoped BigOperators Matrix

noncomputable section

set_option linter.unusedSectionVars false

namespace FNE.PaperISpinor

open Matrix

variable {n : Type*} [Fintype n] [DecidableEq n]

lemma herm_dot {M : Matrix n n ℂ} (hM : M.IsHermitian) (x y : n → ℂ) :
    star (M *ᵥ x) ⬝ᵥ y = star x ⬝ᵥ (M *ᵥ y) := by
  rw [star_mulVec, hM.eq, dotProduct_mulVec]

variable (αz C : Matrix n n ℂ) (w : n → ℂ) (a b : ℝ)

/-- U(p) = √(a/E) (w + C w / (2a)). -/
def U : n → ℂ := ((√(a / (a + b)) : ℝ) : ℂ) • (w + ((1 / (2 * a) : ℝ) : ℂ) • (C *ᵥ w))

variable {αz C w a b}

lemma alpha_Cw (hanti : C * αz = -(αz * C)) (hw : αz *ᵥ w = -w) : αz *ᵥ (C *ᵥ w) = C *ᵥ w := by
  rw [mulVec_mulVec, show αz * C = -(C * αz) by rw [hanti, neg_neg], neg_mulVec, ← mulVec_mulVec,
    hw, mulVec_neg, neg_neg]

/-- **H U = E U.** -/
theorem U_eigen (hanti : C * αz = -(αz * C)) (hC2 : C * C = ((4 * a * b : ℝ) : ℂ) • 1)
    (hw : αz *ᵥ w = -w) (ha : 0 < a) :
    ((((b - a : ℝ) : ℂ) • αz + C) *ᵥ U C w a b) = ((a + b : ℝ) : ℂ) • U C w a b := by
  have h1 : (((b - a : ℝ) : ℂ) • αz + C) *ᵥ w = (-((b - a : ℝ) : ℂ)) • w + C *ᵥ w := by
    rw [add_mulVec, smul_mulVec, hw, smul_neg, neg_smul]
  have h2 : (((b - a : ℝ) : ℂ) • αz + C) *ᵥ (C *ᵥ w)
      = ((b - a : ℝ) : ℂ) • (C *ᵥ w) + ((4 * a * b : ℝ) : ℂ) • w := by
    rw [add_mulVec, smul_mulVec, alpha_Cw hanti hw, mulVec_mulVec, hC2, smul_mulVec,
      one_mulVec]
  simp only [U, mulVec_smul, mulVec_add, h1, h2]
  have ha' : (a : ℂ) ≠ 0 := by exact_mod_cast ha.ne'
  ext i
  simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul]
  push_cast
  field_simp
  ring

/-- **U† U = 1.** -/
theorem U_norm (hαz : αz.IsHermitian) (hC : C.IsHermitian) (hanti : C * αz = -(αz * C))
    (hC2 : C * C = ((4 * a * b : ℝ) : ℂ) • 1) (hw : αz *ᵥ w = -w) (hw1 : star w ⬝ᵥ w = 1)
    (ha : 0 < a) (hb : 0 < b) : star (U C w a b) ⬝ᵥ U C w a b = 1 := by
  have hx : star w ⬝ᵥ (C *ᵥ w) = 0 := by
    have e : star w ⬝ᵥ (C *ᵥ w) = -(star w ⬝ᵥ (C *ᵥ w)) := by
      calc star w ⬝ᵥ (C *ᵥ w) = star w ⬝ᵥ (αz *ᵥ (C *ᵥ w)) := by rw [alpha_Cw hanti hw]
        _ = star (αz *ᵥ w) ⬝ᵥ (C *ᵥ w) := (herm_dot hαz w _).symm
        _ = -(star w ⬝ᵥ (C *ᵥ w)) := by rw [hw, star_neg, neg_dotProduct]
    have : (2 : ℂ) * (star w ⬝ᵥ (C *ᵥ w)) = 0 := by linear_combination e
    simpa using this
  have hy : star (C *ᵥ w) ⬝ᵥ w = 0 := by rw [herm_dot hC, hx]
  have hz : star (C *ᵥ w) ⬝ᵥ (C *ᵥ w) = ((4 * a * b : ℝ) : ℂ) := by
    rw [herm_dot hC, mulVec_mulVec, hC2, smul_mulVec, one_mulVec, dotProduct_smul, hw1,
      smul_eq_mul, mul_one]
  simp only [U, star_smul, star_add, smul_dotProduct, dotProduct_smul, add_dotProduct,
    dotProduct_add, hw1, hx, hy, hz, Complex.star_def, Complex.conj_ofReal, smul_eq_mul]
  have hE : 0 < a + b := by linarith
  have hs : (√(a / (a + b)) : ℂ) * (√(a / (a + b)) : ℂ) = ((a / (a + b) : ℝ) : ℂ) := by
    rw [← Complex.ofReal_mul, Real.mul_self_sqrt (div_nonneg ha.le hE.le)]
  have ha' : (a : ℂ) ≠ 0 := by exact_mod_cast ha.ne'
  have hE' : ((a + b : ℝ) : ℂ) ≠ 0 := by exact_mod_cast hE.ne'
  calc _ = (√(a / (a + b)) : ℂ) * (√(a / (a + b)) : ℂ)
        * (1 + ((1 / (2 * a) : ℝ) : ℂ) * ((1 / (2 * a) : ℝ) : ℂ) * ((4 * a * b : ℝ) : ℂ)) := by
          ring
    _ = 1 := by
        rw [hs]; push_cast at hE' ⊢; field_simp; ring

/-- **A U = √(a/E) w** for A = (1 - αz)/2: independent of C, hence of the azimuth of p⊥. -/
theorem AU_eq (hanti : C * αz = -(αz * C)) (hw : αz *ᵥ w = -w) :
    (((1 / 2 : ℂ)) • (1 - αz)) *ᵥ U C w a b = ((√(a / (a + b)) : ℝ) : ℂ) • w := by
  have h1 : (((1 / 2 : ℂ)) • (1 - αz)) *ᵥ w = w := by
    rw [smul_mulVec, sub_mulVec, one_mulVec, hw, sub_neg_eq_add, ← two_smul ℂ w, smul_smul]
    norm_num
  have h2 : (((1 / 2 : ℂ)) • (1 - αz)) *ᵥ (C *ᵥ w) = 0 := by
    rw [smul_mulVec, sub_mulVec, one_mulVec, alpha_Cw hanti hw, sub_self, smul_zero]
  simp only [U, mulVec_smul, mulVec_add, h1, h2, smul_zero, add_zero]

/-! ## From ψ† A i∂ψ to conj φ · i∂φ -/

/-- For a Hermitian idempotent A, ψ† A χ = (Aψ)† (Aχ). -/
theorem proj_inner {A : Matrix n n ℂ} (hAH : A.IsHermitian) (hA2 : A * A = A) (ψ χ : n → ℂ) :
    star ψ ⬝ᵥ (A *ᵥ χ) = star (A *ᵥ ψ) ⬝ᵥ (A *ᵥ χ) := by
  rw [herm_dot hAH, mulVec_mulVec, hA2]

/-- If Aψ = φ w and Aχ = φ' w with w†w = 1, then ψ† A χ = conj φ · φ'. -/
theorem proj_scalar {A : Matrix n n ℂ} (hAH : A.IsHermitian) (hA2 : A * A = A) (ψ χ w : n → ℂ)
    (hw1 : star w ⬝ᵥ w = 1) (φ φ' : ℂ) (hψ : A *ᵥ ψ = φ • w) (hχ : A *ᵥ χ = φ' • w) :
    star ψ ⬝ᵥ (A *ᵥ χ) = star φ * φ' := by
  rw [proj_inner hAH hA2, hψ, hχ, star_smul, smul_dotProduct, dotProduct_smul, hw1, smul_eq_mul,
    smul_eq_mul, mul_one]

/-- A = (1 - αz)/2 is a Hermitian idempotent when αz is Hermitian with αz² = 1. -/
theorem A_proj (hαz : αz.IsHermitian) (hαz2 : αz * αz = 1) :
    ((1 / 2 : ℂ) • (1 - αz)).IsHermitian ∧ ((1 / 2 : ℂ) • (1 - αz)) * ((1 / 2 : ℂ) • (1 - αz))
      = (1 / 2 : ℂ) • (1 - αz) := by
  constructor
  · unfold IsHermitian
    rw [conjTranspose_smul, conjTranspose_sub, conjTranspose_one, hαz.eq]
    congr 1; simp
  · rw [smul_mul_smul_comm, sub_mul, mul_sub, mul_sub, one_mul, mul_one, one_mul, hαz2]
    rw [show (1 : Matrix n n ℂ) - αz - (αz - 1) = (2 : ℂ) • (1 - αz) by
      rw [two_smul]; abel, smul_smul]
    norm_num

/-! ## The on-shell measure d³p = 2E da db dθ -/

/-- The Jacobian matrix of (a, b, θ) ↦ (r cos θ, r sin θ, b - a), r = √(4ab - m²) > 0, has
determinant -2(a + b) = -2E. So |det| = 2E: d³p = 2E da db dθ. -/
theorem jacobian_det (a b m θ : ℝ) (hr : 0 < 4 * a * b - m ^ 2) :
    let r := √(4 * a * b - m ^ 2)
    Matrix.det !![2 * b / r * Real.cos θ, 2 * a / r * Real.cos θ, -(r * Real.sin θ);
                  2 * b / r * Real.sin θ, 2 * a / r * Real.sin θ, r * Real.cos θ;
                  -1, 1, 0] = -(2 * (a + b)) := by
  intro r
  have hr0 : r ≠ 0 := (Real.sqrt_pos.2 hr).ne'
  simp [Matrix.det_fin_three]
  field_simp
  ring_nf
  rw [Real.cos_sq']
  ring_nf

/-! ## The standard representation -/

open FNE.Dirac in
/-- In the standard representation, C = α·q + m β with q ⊥ ẑ anticommutes with αz = α·ẑ and
squares to |q|² + m², which is 4ab on the mass shell 4ab = |p⊥|² + m². -/
theorem C_standard (q : Fin 3 → ℝ) (hq : dot q ![0, 0, 1] = 0) (m : ℝ) :
    (alphaDot q + (m : ℂ) • beta) * alphaDot ![0, 0, 1]
        = -(alphaDot ![0, 0, 1] * (alphaDot q + (m : ℂ) • beta)) ∧
      (alphaDot q + (m : ℂ) • beta) * (alphaDot q + (m : ℂ) • beta)
        = ((dot q q + m ^ 2 : ℝ) : ℂ) • 1 := by
  refine ⟨by simpa using anticomm_transverse ![0, 0, 1] q hq 1 m, ?_⟩
  have h1 := alphaDot_anticomm q q
  have h2 := beta_anticomm q
  have h3 : alphaDot q * alphaDot q = ((dot q q : ℝ) : ℂ) • 1 := by
    have : (2 : ℂ) • (alphaDot q * alphaDot q) = (2 : ℂ) • (((dot q q : ℝ) : ℂ) • 1) := by
      rw [two_smul, h1, smul_smul]
    exact smul_right_injective _ two_ne_zero this
  have e : (alphaDot q + (m : ℂ) • beta) * (alphaDot q + (m : ℂ) • beta)
      = alphaDot q * alphaDot q + (m : ℂ) • (beta * alphaDot q + alphaDot q * beta)
        + ((m : ℂ) * m) • (beta * beta) := by
    simp only [add_mul, mul_add, smul_mul_assoc, mul_smul_comm, smul_add, smul_smul]; abel
  rw [e, h2, beta_sq, h3, smul_zero, add_zero, ← add_smul]
  congr 1; push_cast; ring

end FNE.PaperISpinor
