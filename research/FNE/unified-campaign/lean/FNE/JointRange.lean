/-
Joint numerical range of two symmetric operators is convex (Toeplitz-Hausdorff), and its
consequence used in Paper III Prop 4 and the Paper IV Thm 2 remark (draft 2.5):
any finite mixture of unit vectors can be replaced by one unit vector with the same two
expectation values. No finite dimension is assumed.
-/
import Mathlib.Analysis.InnerProductSpace.Symmetric
import Mathlib.Topology.Order.IntermediateValue
import Mathlib.Analysis.SpecialFunctions.Pow.Real

open scoped InnerProductSpace ComplexConjugate
open Set

set_option linter.unusedSectionVars false

namespace FNE.JointRange

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℂ E]

/-- Expectation value ⟨v, H v⟩ (real part). -/
def ev (H : E →ₗ[ℂ] E) (v : E) : ℝ := (⟪H v, v⟫_ℂ).re

lemma ev_id (v : E) : ev LinearMap.id v = ‖v‖ ^ 2 := by
  simp [ev]
  norm_cast

lemma ev_smul (H : E →ₗ[ℂ] E) (c : ℂ) (v : E) : ev H (c • v) = ‖c‖ ^ 2 * ev H v := by
  simp only [ev, map_smul, inner_smul_left, inner_smul_right, ← mul_assoc]
  simp only [Complex.mul_re, Complex.mul_im, Complex.conj_re, Complex.conj_im]
  rw [Complex.sq_norm, Complex.normSq_apply]
  ring

lemma ev_comb (H : E →ₗ[ℂ] E) (hH : H.IsSymmetric) (a b : ℝ) (u w : E) :
    ev H ((a : ℂ) • u + (b : ℂ) • w)
      = a ^ 2 * ev H u + b ^ 2 * ev H w + 2 * a * b * (⟪H u, w⟫_ℂ).re := by
  have hc : ⟪H w, u⟫_ℂ = conj ⟪H u, w⟫_ℂ := (hH w u).trans (inner_conj_symm w (H u)).symm
  simp only [ev, map_add, map_smul, inner_add_left, inner_add_right, inner_smul_left,
    inner_smul_right, Complex.conj_ofReal, hc]
  simp only [Complex.add_re, Complex.mul_re, Complex.ofReal_re, Complex.ofReal_im,
    Complex.conj_re, Complex.conj_im]
  ring

lemma exists_phase (z : ℂ) : ∃ ω : ℂ, ‖ω‖ = 1 ∧ (ω * z).re = 0 := by
  by_cases hz : z = 0
  · exact ⟨1, by simp, by simp [hz]⟩
  have hn : 0 < ‖z‖ := norm_pos_iff.2 hz
  refine ⟨⟨z.im / ‖z‖, z.re / ‖z‖⟩, ?_, ?_⟩
  · have h2 : ‖(⟨z.im / ‖z‖, z.re / ‖z‖⟩ : ℂ)‖ ^ 2 = 1 := by
      rw [Complex.sq_norm, Complex.normSq_apply]
      have := Complex.sq_norm z
      rw [Complex.normSq_apply] at this
      field_simp
      nlinarith [this]
    have h0 := norm_nonneg (⟨z.im / ‖z‖, z.re / ‖z‖⟩ : ℂ)
    nlinarith [h2, h0]
  · simp only [Complex.mul_re]
    ring

/-- Two-point convexity of the joint range of two symmetric operators. -/
theorem convex2 (H T : E →ₗ[ℂ] E) (hH : H.IsSymmetric) (hT : T.IsSymmetric) (u w : E)
    (hu : ‖u‖ = 1) (hw : ‖w‖ = 1) (t : ℝ) (ht0 : 0 ≤ t) (ht1 : t ≤ 1) :
    ∃ v : E, ‖v‖ = 1 ∧ ev H v = (1 - t) * ev H u + t * ev H w ∧
      ev T v = (1 - t) * ev T u + t * ev T w := by
  set pH := ev H u
  set pT := ev T u
  set dx := ev H w - pH
  set dy := ev T w - pT
  by_cases hPQ : dx = 0 ∧ dy = 0
  · have h1 : ev H w = ev H u := by have := hPQ.1; simp only [dx, pH] at this; linarith
    have h2 : ev T w = ev T u := by have := hPQ.2; simp only [dy, pT] at this; linarith
    refine ⟨u, hu, ?_, ?_⟩
    · rw [h1]; ring
    · rw [h2]; ring
  have hD : 0 < dx ^ 2 + dy ^ 2 := by
    rcases not_and_or.1 hPQ with h | h
    · have := pow_pos (abs_pos.2 h) 2; rw [sq_abs] at this; nlinarith [sq_nonneg dy]
    · have := pow_pos (abs_pos.2 h) 2; rw [sq_abs] at this; nlinarith [sq_nonneg dx]
  set D2 := dx ^ 2 + dy ^ 2
  set α := -dy
  set β := dx
  set c := α * pH + β * pT
  set z : ℂ := (α : ℂ) * ⟪H u, w⟫_ℂ + (β : ℂ) * ⟪T u, w⟫_ℂ - (c : ℂ) * ⟪u, w⟫_ℂ
  obtain ⟨ω, hω, hωz⟩ := exists_phase z
  set w' := ω • w
  have hωsq : ‖ω‖ ^ 2 = 1 := by rw [hω]; norm_num
  have hw'H : ev H w' = ev H w := by rw [ev_smul, hωsq, one_mul]
  have hw'T : ev T w' = ev T w := by rw [ev_smul, hωsq, one_mul]
  have hw'n : ‖w'‖ = 1 := by rw [norm_smul, hω, hw, one_mul]
  have hid : (LinearMap.id : E →ₗ[ℂ] E).IsSymmetric := LinearMap.IsSymmetric.id
  -- the path and its three quadratic forms
  let v : ℝ → E := fun s => (((1 - s : ℝ)) : ℂ) • u + ((s : ℝ) : ℂ) • w'
  set xH := (⟪H u, w'⟫_ℂ).re
  set xT := (⟪T u, w'⟫_ℂ).re
  set xI := (⟪u, w'⟫_ℂ).re
  have fH : ∀ s, ev H (v s) = (1 - s) ^ 2 * pH + s ^ 2 * ev H w + 2 * (1 - s) * s * xH := by
    intro s; rw [ev_comb H hH, hw'H]
  have fT : ∀ s, ev T (v s) = (1 - s) ^ 2 * pT + s ^ 2 * ev T w + 2 * (1 - s) * s * xT := by
    intro s; rw [ev_comb T hT, hw'T]
  have fN : ∀ s, ‖v s‖ ^ 2 = (1 - s) ^ 2 + s ^ 2 + 2 * (1 - s) * s * xI := by
    intro s
    have := ev_comb LinearMap.id hid (1 - s) s u w'
    rw [ev_id, ev_id, ev_id, hu, hw'n] at this
    simp only [one_pow, mul_one, LinearMap.id_apply] at this
    exact this
  -- the line through P and Q stays fixed along the path
  have hcross : α * xH + β * xT - c * xI = 0 := by
    have hz : (ω * z).re = α * xH + β * xT - c * xI := by
      simp only [z, xH, xT, xI, w', inner_smul_right]
      rw [show ω * ((α : ℂ) * ⟪H u, w⟫_ℂ + (β : ℂ) * ⟪T u, w⟫_ℂ - (c : ℂ) * ⟪u, w⟫_ℂ)
          = (α : ℂ) * (ω * ⟪H u, w⟫_ℂ) + (β : ℂ) * (ω * ⟪T u, w⟫_ℂ) - (c : ℂ) * (ω * ⟪u, w⟫_ℂ)
          by ring]
      simp [Complex.re_ofReal_mul]
    rw [← hz, hωz]
  have hQline : α * ev H w + β * ev T w = c := by
    simp only [α, β, c, dx, dy]; ring
  have hline : ∀ s, α * ev H (v s) + β * ev T (v s) = c * ‖v s‖ ^ 2 := by
    intro s
    rw [fH, fT, fN]
    have : α * (2 * (1 - s) * s * xH) + β * (2 * (1 - s) * s * xT)
        = c * (2 * (1 - s) * s * xI) := by linear_combination (2 * (1 - s) * s) * hcross
    have h2 : α * (s ^ 2 * ev H w) + β * (s ^ 2 * ev T w) = c * s ^ 2 := by
      linear_combination s ^ 2 * hQline
    have hc : α * pH + β * pT = c := rfl
    linear_combination this + h2 + (1 - s) ^ 2 * hc
  -- the path never passes through 0
  have hpos : ∀ s ∈ Icc (0 : ℝ) 1, 0 < ‖v s‖ ^ 2 := by
    intro s _
    by_contra hle
    have h0 : v s = 0 := by
      have : ‖v s‖ = 0 := by nlinarith [norm_nonneg (v s), sq_nonneg ‖v s‖]
      exact norm_eq_zero.1 this
    have heq : (((1 - s : ℝ)) : ℂ) • u = (((-s : ℝ)) : ℂ) • w' := by
      have := eq_neg_of_add_eq_zero_left h0
      rw [this, ← neg_smul]; push_cast; rfl
    have hn := congrArg (ev LinearMap.id) heq
    rw [ev_smul, ev_smul, ev_id, ev_id, hu, hw'n, Complex.norm_real, Complex.norm_real,
      Real.norm_eq_abs, Real.norm_eq_abs, sq_abs, sq_abs] at hn
    have hs : s = 1 / 2 := by nlinarith
    have hh := congrArg (ev H) heq
    have ht' := congrArg (ev T) heq
    rw [ev_smul, ev_smul, hw'H, Complex.norm_real, Complex.norm_real, Real.norm_eq_abs,
      Real.norm_eq_abs, sq_abs, sq_abs, hs] at hh
    rw [ev_smul, ev_smul, hw'T, Complex.norm_real, Complex.norm_real, Real.norm_eq_abs,
      Real.norm_eq_abs, sq_abs, sq_abs, hs] at ht'
    apply hPQ
    constructor
    · show ev H w - ev H u = 0
      norm_num at hh; linarith
    · show ev T w - ev T u = 0
      norm_num at ht'; linarith
  -- the coordinate along P → Q is continuous and runs from 0 to 1
  let g : ℝ → ℝ := fun s =>
    ((ev H (v s) / ‖v s‖ ^ 2 - pH) * dx + (ev T (v s) / ‖v s‖ ^ 2 - pT) * dy) / D2
  have hg : ContinuousOn g (Icc 0 1) := by
    have cH : Continuous fun s : ℝ => ev H (v s) := by
      simp_rw [fH]; fun_prop
    have cT : Continuous fun s : ℝ => ev T (v s) := by
      simp_rw [fT]; fun_prop
    have cN : Continuous fun s : ℝ => ‖v s‖ ^ 2 := by
      simp_rw [fN]; fun_prop
    have hN : ∀ s ∈ Icc (0 : ℝ) 1, ‖v s‖ ^ 2 ≠ 0 := fun s hs => (hpos s hs).ne'
    exact ((((cH.continuousOn.div cN.continuousOn hN).sub continuousOn_const).mul
      continuousOn_const).add (((cT.continuousOn.div cN.continuousOn hN).sub
      continuousOn_const).mul continuousOn_const)).div_const _
  have hv0 : v 0 = u := by simp [v]
  have hv1 : v 1 = w' := by simp [v]
  have hg0 : g 0 = 0 := by simp [g, hv0, hu, pH, pT]
  have hg1 : g 1 = 1 := by
    simp only [g, hv1, hw'n, hw'H, hw'T, one_pow, div_one]
    change (dx * dx + dy * dy) / (dx ^ 2 + dy ^ 2) = 1
    rw [div_eq_one_iff_eq hD.ne']; ring
  obtain ⟨s, hs, hgs⟩ := intermediate_value_Icc zero_le_one hg (by rw [hg0, hg1]; exact ⟨ht0, ht1⟩)
  -- normalise
  have hN := hpos s hs
  set N := ‖v s‖ ^ 2
  set X := ev H (v s) / N
  set Y := ev T (v s) / N
  have hXY : α * (X - pH) + β * (Y - pT) = 0 := by
    have := hline s
    simp only [X, Y]
    field_simp
    simp only [c] at this
    linear_combination this
  have hgt : (X - pH) * dx + (Y - pT) * dy = t * D2 := by
    have := hgs; simp only [g] at this; field_simp at this; linarith
  have eX : X - pH = t * dx := by
    apply mul_right_cancel₀ hD.ne'
    simp only [α, β] at hXY
    linear_combination dx * hgt - dy * hXY
  have eY : Y - pT = t * dy := by
    apply mul_right_cancel₀ hD.ne'
    simp only [α, β] at hXY
    linear_combination dy * hgt + dx * hXY
  refine ⟨((Real.sqrt N)⁻¹ : ℝ) • v s, ?_, ?_, ?_⟩
  · rw [norm_smul, Real.norm_eq_abs, abs_inv, abs_of_nonneg (Real.sqrt_nonneg _),
      ← Real.sqrt_sq (norm_nonneg (v s)), inv_mul_cancel₀ (Real.sqrt_pos.2 hN).ne']
  · rw [show ((Real.sqrt N)⁻¹ : ℝ) • v s = (((Real.sqrt N)⁻¹ : ℝ) : ℂ) • v s by
      rw [Complex.coe_smul], ev_smul, Complex.norm_real, Real.norm_eq_abs, sq_abs, inv_pow,
      Real.sq_sqrt hN.le]
    have : X = pH + t * dx := by linarith
    simp only [X] at this
    rw [inv_mul_eq_div, this]; simp only [dx]; ring
  · rw [show ((Real.sqrt N)⁻¹ : ℝ) • v s = (((Real.sqrt N)⁻¹ : ℝ) : ℂ) • v s by
      rw [Complex.coe_smul], ev_smul, Complex.norm_real, Real.norm_eq_abs, sq_abs, inv_pow,
      Real.sq_sqrt hN.le]
    have : Y = pT + t * dy := by linarith
    simp only [Y] at this
    rw [inv_mul_eq_div, this]; simp only [dy]; ring

/-- Any finite mixture of unit vectors can be replaced by one unit vector with the same
expectation values of two symmetric operators (the step "any finite neutral mixture can be
replaced by a neutral vector" in Paper III Prop 4 and the Paper IV Thm 2 remark; apply it on
the neutral subspace with the compressed operators). -/
theorem mixture (H T : E →ₗ[ℂ] E) (hH : H.IsSymmetric) (hT : T.IsSymmetric) {ι : Type*}
    (s : Finset ι) (p : ι → ℝ) (v : ι → E) (hp : ∀ i ∈ s, 0 ≤ p i)
    (hsum : ∑ i ∈ s, p i = 1) (hv : ∀ i ∈ s, ‖v i‖ = 1) :
    ∃ x : E, ‖x‖ = 1 ∧ ev H x = ∑ i ∈ s, p i * ev H (v i) ∧
      ev T x = ∑ i ∈ s, p i * ev T (v i) := by
  classical
  induction s using Finset.induction_on generalizing p with
  | empty => simp at hsum
  | insert a s ha IH =>
    rw [Finset.sum_insert ha] at hsum
    simp only [Finset.sum_insert ha]
    have hpa : 0 ≤ p a := hp a (Finset.mem_insert_self a s)
    have hps : ∀ i ∈ s, 0 ≤ p i := fun i hi => hp i (Finset.mem_insert_of_mem hi)
    have hvs : ∀ i ∈ s, ‖v i‖ = 1 := fun i hi => hv i (Finset.mem_insert_of_mem hi)
    have hva : ‖v a‖ = 1 := hv a (Finset.mem_insert_self a s)
    set q := ∑ i ∈ s, p i
    have hq0 : 0 ≤ q := Finset.sum_nonneg hps
    rcases hq0.eq_or_lt with hq | hq
    · have hz : ∀ i ∈ s, p i = 0 := (Finset.sum_eq_zero_iff_of_nonneg hps).1 hq.symm
      have h1 : p a = 1 := by linarith
      have e : ∀ f : ι → ℝ, ∑ i ∈ s, p i * f i = 0 := fun f =>
        Finset.sum_eq_zero fun i hi => by rw [hz i hi, zero_mul]
      refine ⟨v a, hva, ?_, ?_⟩ <;> rw [e, h1] <;> ring
    · obtain ⟨x', hx', hH', hT'⟩ := IH (fun i => p i / q)
        (fun i hi => div_nonneg (hps i hi) hq.le)
        (by rw [← Finset.sum_div]; exact div_self hq.ne') hvs
      obtain ⟨x, hx, hxH, hxT⟩ := convex2 H T hH hT (v a) x' hva hx' q hq.le (by linarith)
      have key : ∀ f : ι → ℝ, q * ∑ i ∈ s, p i / q * f i = ∑ i ∈ s, p i * f i := by
        intro f
        rw [Finset.mul_sum]
        exact Finset.sum_congr rfl fun i _ => by field_simp
      refine ⟨x, hx, ?_, ?_⟩
      · rw [hxH, hH', key]; congr 1; rw [show 1 - q = p a by linarith]
      · rw [hxT, hT', key]; congr 1; rw [show 1 - q = p a by linarith]

end FNE.JointRange
