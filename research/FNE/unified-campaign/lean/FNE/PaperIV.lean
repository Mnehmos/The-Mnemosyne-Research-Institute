/-
# Paper IV (draft 2.1): time windows, the two tests, and pulse thresholds

Formalized here (no `sorry`, no axiom):
* `sq_triangle_matrix` : (A+B)(A+B)ᴴ ≤ 2AAᴴ + 2BBᴴ in the Loewner order (the "squared triangle
   inequality" used for R(a₁) ≤ 2R(a) + 2R(a₀)).
* `key_estimate`       : the key estimate 0 ≤ Z ≤ 2I of Theorem 2, from its four stated order facts, in
   any ordered additive group (stated for 2Z to avoid halves).
* `theorem2_collect`   : the final collection step of Theorem 2, from the trace test, the high-pair
   test, the energy bound ‖a₁‖² ≤ h/L and the low-pair cost. It gives the paper's bound
   ⟨T⟩ ≥ -4D - (2c + C_L + D/(2L))h - 2√(hJ_low).
* `rpow_tail_integrable_iff` : ∫₁^∞ ω^p (1+ω²)^(-α) dω < ∞ ⟺ p - 2α < -1 (α > 0).
* `gamma_mean_threshold` (p = 3: α > 2), `gamma_variance_threshold` (p = 4: α > 5/2),
  `gamma_nine_quarters` (α = 9/4 passes the mean test and fails the variance test).
Not formalized: Theorem 1's operator statements, the CAR bounds R(a) ≤ γ ≤ I, tr(M Z) ≥ -2D for
0 ≤ Z ≤ 2I with tr(M)₋ ≤ D, Propositions 1-5, and the approximation arguments.
-/
import Mathlib.LinearAlgebra.Matrix.PosDef
import Mathlib.Analysis.SpecialFunctions.ImproperIntegrals
import Mathlib.Analysis.SpecialFunctions.Pow.Real

open MeasureTheory Set Real
open scoped ComplexOrder

noncomputable section

namespace FNE.PaperIV

/-- Squared triangle inequality in the Loewner order. -/
theorem sq_triangle_matrix {n m : Type*} [Fintype n] [Fintype m] [DecidableEq n]
    (A B : Matrix n m ℂ) :
    (2 • (A * A.conjTranspose) + 2 • (B * B.conjTranspose) - (A + B) * (A + B).conjTranspose).PosSemidef := by
  have h : 2 • (A * A.conjTranspose) + 2 • (B * B.conjTranspose) - (A + B) * (A + B).conjTranspose
      = (A - B) * (A - B).conjTranspose := by
    rw [Matrix.conjTranspose_add, Matrix.conjTranspose_sub]
    simp only [two_smul, Matrix.add_mul, Matrix.mul_add, Matrix.sub_mul, Matrix.mul_sub]
    abel
  rw [h]
  exact Matrix.posSemidef_self_mul_conjTranspose _

/-- Key estimate of Theorem 2 (doubled): with R₀ := R(a₀), R₁ := R(a₁), Rₐ := R(a),
g := γ, Pg := PγP, from R₀ ≤ PγP, R₁ ≤ 2Rₐ + 2R₀, Rₐ ≤ γ ≤ I, PγP ≤ I and R₁ ≥ 0 we get
0 ≤ 2γ + 2PγP - R₁ ≤ 4I, i.e. 0 ≤ Z ≤ 2I. -/
theorem key_estimate {α : Type*} [AddCommGroup α] [PartialOrder α] [IsOrderedAddMonoid α]
    (g Pg R₀ R₁ Ra I : α)
    (h0 : R₀ ≤ Pg) (h1 : R₁ ≤ 2 • Ra + 2 • R₀) (ha : Ra ≤ g) (hg : g ≤ I) (hPg : Pg ≤ I)
    (hR1 : 0 ≤ R₁) :
    0 ≤ 2 • g + 2 • Pg - R₁ ∧ 2 • g + 2 • Pg - R₁ ≤ 4 • I := by
  constructor
  · rw [sub_nonneg]
    calc R₁ ≤ 2 • Ra + 2 • R₀ := h1
      _ ≤ 2 • g + 2 • Pg := add_le_add (nsmul_le_nsmul_right ha 2) (nsmul_le_nsmul_right h0 2)
  · calc 2 • g + 2 • Pg - R₁ ≤ 2 • g + 2 • Pg := sub_le_self _ hR1
      _ ≤ 2 • I + 2 • I := add_le_add (nsmul_le_nsmul_right hg 2) (nsmul_le_nsmul_right hPg 2)
      _ = 4 • I := by rw [← add_nsmul]

/-- Collection step of Theorem 2. `M` is the one-body matrix of T + cH (that is how the trace test
tr(M_X)₋ ≤ D arises), so ⟨T(F)⟩ + c h = tr Mγ + 2Re⟨B,a₀⟩ + 2Re⟨B,a₁⟩, and
`trMZ = tr Mγ + tr M PγP - ½Q(a₁)`. All other inputs are the inequalities the proof establishes. -/
theorem theorem2_collect (T trMg trMPgP Q1 pair0 pair1 trMZ n1 h D c CL L Jlow : ℝ)
    (hT : T + c * h = trMg + pair0 + pair1)
    (hZ : trMZ = trMg + trMPgP - Q1 / 2)
    (hZtest : -(2 * D) ≤ trMZ)                         -- trace test with 0 ≤ Z ≤ 2I
    (hpair : -(2 * D) - D / 2 * n1 ≤ Q1 / 2 + pair1)   -- high pair test on |0⟩ + a₁/2
    (hn1 : n1 ≤ h / L)                                 -- Eq. (4): ‖a₁‖² ≤ h/L
    (hPgP : trMPgP ≤ (CL + c) * h)                     -- low normal part
    (hlow : -(2 * √(h * Jlow)) ≤ pair0)                -- low pair mean
    (hD : 0 < D) (hL : 0 < L) :
    -(4 * D) - (2 * c + CL + D / (2 * L)) * h - 2 * √(h * Jlow) ≤ T := by
  have hn : D / 2 * n1 ≤ D / (2 * L) * h := by
    have := mul_le_mul_of_nonneg_left hn1 (by positivity : (0:ℝ) ≤ D / 2)
    calc D / 2 * n1 ≤ D / 2 * (h / L) := this
      _ = D / (2 * L) * h := by field_simp
  nlinarith

/-- Tail test for |ĝ_α(ω)|² = (1+ω²)^(-α) against the weight ω^p. -/
theorem rpow_tail_integrable_iff (p α : ℝ) (hα : 0 < α) :
    IntegrableOn (fun ω : ℝ => ω ^ p * (1 + ω ^ 2) ^ (-α)) (Ioi 1) ↔ p - 2 * α < -1 := by
  have hcont : ContinuousOn (fun ω : ℝ => ω ^ p * (1 + ω ^ 2) ^ (-α)) (Ioi 1) := by
    intro x hx
    have hx0 : 0 < x := lt_trans one_pos hx
    apply ContinuousAt.continuousWithinAt
    apply ContinuousAt.mul
    · exact continuousAt_id.rpow_const (Or.inl hx0.ne')
    · have hne : (1 + x ^ 2 : ℝ) ≠ 0 := by positivity
      exact (continuousAt_const.add (continuousAt_id.pow 2)).rpow_const (Or.inl hne)
  have hmeas : AEStronglyMeasurable (fun ω : ℝ => ω ^ p * (1 + ω ^ 2) ^ (-α)) (volume.restrict (Ioi 1)) :=
    hcont.aestronglyMeasurable measurableSet_Ioi
  -- two-sided comparison with ω^(p-2α) on (1, ∞)
  have hup : ∀ ω ∈ Ioi (1:ℝ), ω ^ p * (1 + ω ^ 2) ^ (-α) ≤ ω ^ (p - 2 * α) := by
    intro ω hω
    have h0 : 0 < ω := lt_trans one_pos hω
    have : (1 + ω ^ 2) ^ (-α) ≤ (ω ^ 2) ^ (-α) :=
      Real.rpow_le_rpow_of_nonpos (by positivity) (by linarith) (by linarith)
    have e : (ω ^ 2) ^ (-α) = ω ^ (-2 * α) := by
      rw [← Real.rpow_natCast, ← Real.rpow_mul h0.le]; norm_num
    calc ω ^ p * (1 + ω ^ 2) ^ (-α) ≤ ω ^ p * (ω ^ 2) ^ (-α) :=
          mul_le_mul_of_nonneg_left this (Real.rpow_nonneg h0.le _)
      _ = ω ^ (p - 2 * α) := by rw [e, ← Real.rpow_add h0]; ring_nf
  have hlo : ∀ ω ∈ Ioi (1:ℝ), (2:ℝ) ^ (-α) * ω ^ (p - 2 * α) ≤ ω ^ p * (1 + ω ^ 2) ^ (-α) := by
    intro ω hω
    have h0 : 0 < ω := lt_trans one_pos hω
    have h1' : (1:ℝ) < ω := hω
    have h1 : (1:ℝ) ≤ ω ^ 2 := by nlinarith
    have : (2 * ω ^ 2) ^ (-α) ≤ (1 + ω ^ 2) ^ (-α) :=
      Real.rpow_le_rpow_of_nonpos (by positivity) (by linarith) (by linarith)
    have e : (2 * ω ^ 2) ^ (-α) = (2:ℝ) ^ (-α) * ω ^ (-2 * α) := by
      rw [Real.mul_rpow (by norm_num) (by positivity), ← Real.rpow_natCast, ← Real.rpow_mul h0.le]
      norm_num
    calc (2:ℝ) ^ (-α) * ω ^ (p - 2 * α) = ω ^ p * (2 * ω ^ 2) ^ (-α) := by
          rw [e, sub_eq_add_neg, Real.rpow_add h0]; ring_nf
      _ ≤ ω ^ p * (1 + ω ^ 2) ^ (-α) := mul_le_mul_of_nonneg_left this (Real.rpow_nonneg h0.le _)
  constructor
  · intro hI
    rw [← integrableOn_Ioi_rpow_iff (s := p - 2 * α) one_pos]
    have hI2 : IntegrableOn (fun ω : ℝ => (2:ℝ) ^ (-α) * ω ^ (p - 2 * α)) (Ioi 1) := by
      refine Integrable.mono' hI ?_ ?_
      · exact ((continuousOn_const.mul (fun x hx => (continuousAt_id.rpow_const
          (Or.inl (lt_trans one_pos hx).ne')).continuousWithinAt))).aestronglyMeasurable measurableSet_Ioi
      · refine (ae_restrict_iff' measurableSet_Ioi).2 (Filter.Eventually.of_forall fun ω hω => ?_)
        have h0 : 0 < ω := lt_trans one_pos hω
        rw [Real.norm_eq_abs, abs_of_nonneg (mul_nonneg (Real.rpow_nonneg (by norm_num) _)
          (Real.rpow_nonneg h0.le _))]
        exact hlo ω hω
    show Integrable _ (volume.restrict (Ioi 1))
    refine (Integrable.const_mul hI2 ((2:ℝ) ^ α)).congr ?_
    refine (ae_restrict_iff' measurableSet_Ioi).2 (Filter.Eventually.of_forall fun ω _ => ?_)
    show (2:ℝ) ^ α * ((2:ℝ) ^ (-α) * ω ^ (p - 2 * α)) = ω ^ (p - 2 * α)
    rw [← mul_assoc, ← Real.rpow_add (by norm_num)]; simp
  · intro hp
    have hI := integrableOn_Ioi_rpow_of_lt hp one_pos
    refine Integrable.mono' hI hmeas ?_
    refine (ae_restrict_iff' measurableSet_Ioi).2 (Filter.Eventually.of_forall fun ω hω => ?_)
    have h0 : 0 < ω := lt_trans one_pos hω
    rw [Real.norm_eq_abs, abs_of_nonneg (mul_nonneg (Real.rpow_nonneg h0.le _)
      (Real.rpow_nonneg (by positivity) _))]
    exact hup ω hω

/-- Mean test (g ∈ H^{3/2}): weight ω³. Threshold α > 2. -/
theorem gamma_mean_threshold (α : ℝ) (hα : 0 < α) :
    IntegrableOn (fun ω : ℝ => ω ^ (3:ℝ) * (1 + ω ^ 2) ^ (-α)) (Ioi 1) ↔ 2 < α := by
  rw [rpow_tail_integrable_iff 3 α hα]; constructor <;> intro h <;> linarith

/-- Variance test (g ∈ H²): weight ω⁴. Threshold α > 5/2. -/
theorem gamma_variance_threshold (α : ℝ) (hα : 0 < α) :
    IntegrableOn (fun ω : ℝ => ω ^ (4:ℝ) * (1 + ω ^ 2) ^ (-α)) (Ioi 1) ↔ 5 / 2 < α := by
  rw [rpow_tail_integrable_iff 4 α hα]; constructor <;> intro h <;> linarith

/-- α = 9/4 separates the two tests. -/
theorem gamma_nine_quarters :
    IntegrableOn (fun ω : ℝ => ω ^ (3:ℝ) * (1 + ω ^ 2) ^ (-(9/4:ℝ))) (Ioi 1) ∧
    ¬ IntegrableOn (fun ω : ℝ => ω ^ (4:ℝ) * (1 + ω ^ 2) ^ (-(9/4:ℝ))) (Ioi 1) := by
  refine ⟨(gamma_mean_threshold _ (by norm_num)).2 (by norm_num), fun h => ?_⟩
  have := (gamma_variance_threshold _ (by norm_num)).1 h
  norm_num at this

end FNE.PaperIV
