/-
# Paper II (draft 2.5), Theorem 2: null plane, tangent direction, zero normal width

Let F be a spacetime probability measure carried by a null hyperplane x⁰ = ⟪e, x⟫ + c and let the
null direction be tangent to it, k = (1, e). Then there are CAR states of any finite charge, built from
orthonormal continuous compactly supported orbitals, with arbitrarily negative stress mean
(`thm2_null_tangent_state`).

Construction (the paper's null-plane paragraph, tangent case). In light-cone momenta α, β with
transverse part q ⟂ e and 4αβ = m² + ‖q‖² one has E = α + β and λ = 2α. Two centres with α = a₀ and
α = 2a₀ at the same q form a box pair whose centre matrix has determinant (8192 - 9216 |F̂|²) times a
positive factor, negative once |F̂| is near one; F̂ sees only 2a₀ e. The deficit per unit norm of one
pair is of order a₀³ δ³ / (m² + ‖q‖²). Pairs at distinct integer transverse points have disjoint
supports, so a Slater determinant adds their means, and the lattice sum of 1/(m² + i² + j²) diverges
(dyadic blocks each contribute at least 1/(m² + 8)).

Box errors use a relative estimate: λ = (m² + ‖p_⊥‖²)/(E + ⟪e, p⟫), so on a box of width δ the ratios
λ_p/λ_c and E_p/E_c stay within 1 ± τ, and the kernel changes by at most its centre size times
(5τ + Hmod).
-/
import FNE.PaperIIThm2Space

open MeasureTheory Filter Topology Real ComplexConjugate
open scoped InnerProductSpace RealInnerProductSpace

noncomputable section

set_option linter.unusedSectionVars false

namespace FNE.PaperIIKernel

section Geometry

variable (m : ℝ)

lemma En_lc {e q : V3} (he : ‖e‖ = 1) (hq : ⟪q, e⟫ = 0) {α β : ℝ} (hα : 0 < α) (hβ : 0 < β)
    (h : 4 * α * β = m ^ 2 + ‖q‖ ^ 2) : En m (q + (β - α) • e) = α + β := by
  unfold En
  have hn : ‖q + (β - α) • e‖ ^ 2 = ‖q‖ ^ 2 + (β - α) ^ 2 := by
    rw [norm_add_sq_real, norm_smul, real_inner_smul_right, hq, he, Real.norm_eq_abs, mul_one,
      sq_abs]
    ring
  rw [hn, show m ^ 2 + (‖q‖ ^ 2 + (β - α) ^ 2) = (α + β) ^ 2 by nlinarith,
    Real.sqrt_sq (by linarith)]

lemma lam_lc {e q : V3} (he : ‖e‖ = 1) (hq : ⟪q, e⟫ = 0) {α β : ℝ} (hα : 0 < α) (hβ : 0 < β)
    (h : 4 * α * β = m ^ 2 + ‖q‖ ^ 2) : lam m e (q + (β - α) • e) = 2 * α := by
  unfold lam
  rw [En_lc m he hq hα hβ h, inner_add_right, real_inner_comm, hq, real_inner_smul_right,
    real_inner_self_eq_norm_sq, he]
  ring

lemma inner_e_lc {e q : V3} (he : ‖e‖ = 1) (hq : ⟪q, e⟫ = 0) (t : ℝ) :
    ⟪e, q + t • e⟫ = t := by
  rw [inner_add_right, real_inner_comm, hq, real_inner_smul_right, real_inner_self_eq_norm_sq, he]
  ring

/-- λ times the light-cone denominator is the transverse mass. -/
lemma lam_mul_D {e : V3} (p : V3) :
    lam m e p * (En m p + ⟪e, p⟫) = m ^ 2 + ‖p‖ ^ 2 - ⟪e, p⟫ ^ 2 := by
  unfold lam En
  have := Real.sq_sqrt (show 0 ≤ m ^ 2 + ‖p‖ ^ 2 by positivity)
  nlinarith

lemma D_pos (hm : 0 < m) {e : V3} (he : ‖e‖ ≤ 1) (p : V3) : 0 < En m p + ⟪e, p⟫ := by
  have h1 := abs_inner_le he p
  have h2 := norm_lt_En hm p
  linarith [neg_abs_le ⟪e, p⟫]

/-- Change of the transverse mass across a box. -/
lemma N_diff {e q : V3} (he : ‖e‖ = 1) (hq : ⟪q, e⟫ = 0) (t : ℝ) (p : V3) :
    (m ^ 2 + ‖p‖ ^ 2 - ⟪e, p⟫ ^ 2) - (m ^ 2 + ‖q + t • e‖ ^ 2 - ⟪e, q + t • e⟫ ^ 2)
      = 2 * ⟪p - (q + t • e), q⟫ + ‖p - (q + t • e)‖ ^ 2 - ⟪e, p - (q + t • e)⟫ ^ 2 := by
  obtain ⟨h, rfl⟩ : ∃ h, p = (q + t • e) + h := ⟨p - (q + t • e), by abel⟩
  rw [add_sub_cancel_left]
  have hee : ⟪e, e⟫ = 1 := by rw [real_inner_self_eq_norm_sq, he]; norm_num
  have hqe' : ⟪e, q⟫ = 0 := by rw [real_inner_comm]; exact hq
  have h1 : ‖q + t • e + h‖ ^ 2 = ‖q + t • e‖ ^ 2 + 2 * ⟪q + t • e, h⟫ + ‖h‖ ^ 2 :=
    norm_add_sq_real _ _
  have h2 : ⟪e, q + t • e + h⟫ = t + ⟪e, h⟫ := by
    rw [inner_add_right, inner_add_right, hqe', real_inner_smul_right, hee]; ring
  have h3 : ⟪e, q + t • e⟫ = t := by
    rw [inner_add_right, hqe', real_inner_smul_right, hee]; ring
  have h4 : ⟪q + t • e, h⟫ = ⟪h, q⟫ + t * ⟪e, h⟫ := by
    rw [inner_add_left, real_inner_smul_left, real_inner_comm]
  rw [h1, h2, h3, h4]
  ring

end Geometry

section RelNum

lemma num_ratio {Np Nc Dp Dc τ : ℝ} (hNc : 0 < Nc) (hDc : 0 < Dc) (hτ0 : 0 ≤ τ) (hτ1 : τ ≤ 1)
    (hN : |Np - Nc| ≤ τ / 4 * Nc) (hD : |Dp - Dc| ≤ τ / 4 * Dc) :
    |Np / Dp - Nc / Dc| ≤ τ * (Nc / Dc) := by
  have hD1 := (abs_le.1 hD).1
  have hDp : 3 / 4 * Dc ≤ Dp := by nlinarith
  have hDp0 : 0 < Dp := by linarith
  have e : Np / Dp - Nc / Dc = ((Np - Nc) * Dc - Nc * (Dp - Dc)) / (Dp * Dc) := by
    field_simp; ring
  rw [e, abs_div, abs_of_pos (mul_pos hDp0 hDc), div_le_iff₀ (mul_pos hDp0 hDc)]
  have k1 : |(Np - Nc) * Dc - Nc * (Dp - Dc)| ≤ τ / 2 * Nc * Dc := by
    have a1 : |(Np - Nc) * Dc| ≤ τ / 4 * Nc * Dc := by
      rw [abs_mul, abs_of_pos hDc]; exact mul_le_mul_of_nonneg_right hN hDc.le
    have a2 : |Nc * (Dp - Dc)| ≤ Nc * (τ / 4 * Dc) := by
      rw [abs_mul, abs_of_pos hNc]; exact mul_le_mul_of_nonneg_left hD hNc.le
    calc _ ≤ |(Np - Nc) * Dc| + |Nc * (Dp - Dc)| := abs_sub _ _
      _ ≤ _ := by nlinarith
  have k2 : τ / 2 * Nc * Dc ≤ τ * (Nc / Dc) * (Dp * Dc) := by
    rw [show τ * (Nc / Dc) * (Dp * Dc) = τ * Nc * Dp by field_simp]
    have : 0 ≤ τ * Nc := mul_nonneg hτ0 hNc.le
    nlinarith
  linarith

lemma num_xr {L L' E E' τ : ℝ} (hL' : 0 < L') (hE' : 0 < E') (hτ0 : 0 ≤ τ) (hτ1 : τ ≤ 1 / 3)
    (hL : |L - L'| ≤ τ * L') (hE : |E - E'| ≤ τ * E') :
    |L / E - L' / E'| ≤ 3 * τ * (L' / E') := by
  have hE1 := (abs_le.1 hE).1
  have hEp : 2 / 3 * E' ≤ E := by nlinarith
  have hE0 : 0 < E := by linarith
  have e : L / E - L' / E' = ((L - L') * E' - L' * (E - E')) / (E * E') := by
    field_simp; ring
  rw [e, abs_div, abs_of_pos (mul_pos hE0 hE'), div_le_iff₀ (mul_pos hE0 hE')]
  have k1 : |(L - L') * E' - L' * (E - E')| ≤ 2 * τ * L' * E' := by
    have a1 : |(L - L') * E'| ≤ τ * L' * E' := by
      rw [abs_mul, abs_of_pos hE']; exact mul_le_mul_of_nonneg_right hL hE'.le
    have a2 : |L' * (E - E')| ≤ L' * (τ * E') := by
      rw [abs_mul, abs_of_pos hL']; exact mul_le_mul_of_nonneg_left hE hL'.le
    calc _ ≤ |(L - L') * E'| + |L' * (E - E')| := abs_sub _ _
      _ ≤ _ := by nlinarith
  have k2 : 2 * τ * L' * E' ≤ 3 * τ * (L' / E') * (E * E') := by
    rw [show 3 * τ * (L' / E') * (E * E') = 3 * τ * L' * E by field_simp]
    have : 0 ≤ τ * L' := mul_nonneg hτ0 hL'.le
    nlinarith
  linarith

lemma sqrt_ratio {x x' t : ℝ} (_hx' : 0 ≤ x') (ht : 0 ≤ t) (h1 : x ≤ t ^ 2 * x') :
    √x ≤ t * √x' := by
  calc √x ≤ √(t ^ 2 * x') := Real.sqrt_le_sqrt h1
    _ = t * √x' := by rw [Real.sqrt_mul (sq_nonneg t), Real.sqrt_sq ht]

lemma sqrt_ratio' {x x' t : ℝ} (ht : 0 ≤ t) (h1 : t ^ 2 * x' ≤ x) (_hx' : 0 ≤ x') :
    t * √x' ≤ √x := by
  calc t * √x' = √(t ^ 2 * x') := by rw [Real.sqrt_mul (sq_nonneg t), Real.sqrt_sq ht]
    _ ≤ √x := Real.sqrt_le_sqrt h1

lemma num_rel {L1 L2 L1' L2' x1 x2 x1' x2' τ : ℝ} (hL1' : 0 < L1') (hL2' : 0 < L2')
    (hx1' : 0 < x1') (hx2' : 0 < x2') (hτ0 : 0 ≤ τ) (hτ1 : τ ≤ 1 / 3)
    (hL1 : |L1 - L1'| ≤ τ * L1') (hL2 : |L2 - L2'| ≤ τ * L2')
    (hx1 : |x1 - x1'| ≤ 3 * τ * x1') (hx2 : |x2 - x2'| ≤ 3 * τ * x2') :
    |(L1 + L2) * √(x1 * x2) - (L1' + L2') * √(x1' * x2')|
      ≤ 5 * τ * ((L1' + L2') * √(x1' * x2')) := by
  obtain ⟨hL1a, hL1b⟩ := abs_le.1 hL1
  obtain ⟨hL2a, hL2b⟩ := abs_le.1 hL2
  obtain ⟨hx1a, hx1b⟩ := abs_le.1 hx1
  obtain ⟨hx2a, hx2b⟩ := abs_le.1 hx2
  obtain ⟨S', hS'⟩ : ∃ S', S' = L1' + L2' := ⟨_, rfl⟩
  obtain ⟨S, hS⟩ : ∃ S, S = L1 + L2 := ⟨_, rfl⟩
  obtain ⟨P', hP'⟩ : ∃ P', P' = x1' * x2' := ⟨_, rfl⟩
  obtain ⟨P, hP⟩ : ∃ P, P = x1 * x2 := ⟨_, rfl⟩
  rw [← hS, ← hS', ← hP, ← hP']
  have hS'0 : 0 < S' := by rw [hS']; linarith
  have hSa : (1 - τ) * S' ≤ S := by rw [hS, hS']; linarith
  have hSb : S ≤ (1 + τ) * S' := by rw [hS, hS']; linarith
  have hP'0 : 0 < P' := by rw [hP']; positivity
  have hx1l : (1 - 3 * τ) * x1' ≤ x1 := by linarith
  have hx2l : (1 - 3 * τ) * x2' ≤ x2 := by linarith
  have h3 : 0 ≤ 1 - 3 * τ := by linarith
  have hPa : (1 - 3 * τ) ^ 2 * P' ≤ P := by
    rw [hP, hP']
    have hx1n : 0 ≤ x1 := le_trans (by positivity) hx1l
    have := mul_le_mul hx1l hx2l (by positivity) hx1n
    nlinarith
  have hPb : P ≤ (1 + 3 * τ) ^ 2 * P' := by
    rw [hP, hP']
    have hx1n : 0 ≤ x1 := le_trans (by positivity) hx1l
    have hx2n : 0 ≤ x2 := le_trans (by positivity) hx2l
    have := mul_le_mul (by linarith : x1 ≤ (1 + 3 * τ) * x1') (by linarith : x2 ≤ (1 + 3 * τ) * x2')
      hx2n (by positivity)
    nlinarith
  have hsa := sqrt_ratio' h3 hPa hP'0.le
  have hsb := sqrt_ratio hP'0.le (by linarith) hPb
  have hs0 : 0 ≤ √P' := Real.sqrt_nonneg _
  have hS0 : 0 ≤ S := by nlinarith
  have up : S * √P ≤ (1 + τ) * (1 + 3 * τ) * (S' * √P') := by
    calc S * √P ≤ ((1 + τ) * S') * ((1 + 3 * τ) * √P') :=
          mul_le_mul hSb hsb (Real.sqrt_nonneg _) (by positivity)
      _ = _ := by ring
  have lo : (1 - τ) * (1 - 3 * τ) * (S' * √P') ≤ S * √P := by
    calc (1 - τ) * (1 - 3 * τ) * (S' * √P') = ((1 - τ) * S') * ((1 - 3 * τ) * √P') := by ring
      _ ≤ S * √P := mul_le_mul hSa hsa (by positivity) hS0
  have hQ : 0 ≤ S' * √P' := by positivity
  rw [abs_le]
  constructor <;> nlinarith

end RelNum

section Rel

variable (F : Measure (ℝ × V3)) [IsProbabilityMeasure F] (m : ℝ) (n : V3)

/-- Relative perturbation of kernel (1): if λ and E change by at most a fraction τ at both legs,
the kernel changes by at most its centre modulus times 5τ + Hmod. -/
lemma Aker_rel (hm : 0 < m) (hn : ‖n‖ ≤ 1) {τ : ℝ} (hτ0 : 0 ≤ τ) (hτ1 : τ ≤ 1 / 3)
    (p q p' q' : V3) (h1 : |lam m n p - lam m n p'| ≤ τ * lam m n p')
    (h2 : |lam m n q - lam m n q'| ≤ τ * lam m n q')
    (h3 : |En m p - En m p'| ≤ τ * En m p') (h4 : |En m q - En m q'| ≤ τ * En m q') :
    ‖Aker F m n p q - Aker F m n p' q'‖
      ≤ (lam m n p' + lam m n q') * pref m n p' q'
        * (5 * τ + Hmod F ((P4 m p - P4 m q) - (P4 m p' - P4 m q'))) := by
  have hC : 0 < 2 * (2 * π) ^ 3 := by positivity
  have hx1 := num_xr (lam_pos hm hn p') (En_pos m hm p') hτ0 hτ1 h1 h3
  have hx2 := num_xr (lam_pos hm hn q') (En_pos m hm q') hτ0 hτ1 h2 h4
  have hR := num_rel (lam_pos hm hn p') (lam_pos hm hn q') (xr_pos hm hn p') (xr_pos hm hn q')
    hτ0 hτ1 h1 h2 hx1 hx2
  obtain ⟨R, hRd⟩ : ∃ R, R = (lam m n p + lam m n q) * pref m n p q := ⟨_, rfl⟩
  obtain ⟨R', hRd'⟩ : ∃ R', R' = (lam m n p' + lam m n q') * pref m n p' q' := ⟨_, rfl⟩
  have hRR : |R - R'| ≤ 5 * τ * R' := by
    rw [hRd, hRd', pref_eq, pref_eq]
    have e1 : (lam m n p + lam m n q) * (√(xr m n p * xr m n q) / (2 * (2 * π) ^ 3))
        - (lam m n p' + lam m n q') * (√(xr m n p' * xr m n q') / (2 * (2 * π) ^ 3))
        = ((lam m n p + lam m n q) * √(xr m n p * xr m n q)
          - (lam m n p' + lam m n q') * √(xr m n p' * xr m n q')) / (2 * (2 * π) ^ 3) := by ring
    rw [e1, abs_div, abs_of_pos hC, div_le_iff₀ hC]
    unfold xr at hR ⊢
    calc _ ≤ _ := hR
      _ = _ := by field_simp
  have hR'0 : 0 ≤ R' := by
    rw [hRd']; exact mul_nonneg (add_pos (lam_pos hm hn p') (lam_pos hm hn q')).le
      (div_nonneg (Real.sqrt_nonneg _) hC.le)
  unfold Aker
  rw [← hRd, ← hRd']
  have e : (R : ℂ) * Fhat F (P4 m p - P4 m q) - (R' : ℂ) * Fhat F (P4 m p' - P4 m q')
      = ((R - R' : ℝ) : ℂ) * Fhat F (P4 m p - P4 m q)
        + (R' : ℂ) * (Fhat F (P4 m p - P4 m q) - Fhat F (P4 m p' - P4 m q')) := by
    push_cast; ring
  rw [e]
  refine (norm_add_le _ _).trans ?_
  rw [norm_mul, norm_mul, Complex.norm_real, Complex.norm_real, Real.norm_eq_abs,
    Real.norm_eq_abs, abs_of_nonneg hR'0]
  have k1 : |R - R'| * ‖Fhat F (P4 m p - P4 m q)‖ ≤ 5 * τ * R' := by
    calc _ ≤ |R - R'| * 1 := mul_le_mul_of_nonneg_left (norm_Fhat_le F _) (abs_nonneg _)
      _ ≤ _ := by rw [mul_one]; exact hRR
  have k2 : R' * ‖Fhat F (P4 m p - P4 m q) - Fhat F (P4 m p' - P4 m q')‖
      ≤ R' * Hmod F ((P4 m p - P4 m q) - (P4 m p' - P4 m q')) :=
    mul_le_mul_of_nonneg_left (norm_Fhat_sub_le F _ _) hR'0
  nlinarith

end Rel

section Box

variable (m : ℝ)

lemma norm_lc_sq {e q : V3} (he : ‖e‖ = 1) (hq : ⟪q, e⟫ = 0) (t : ℝ) :
    ‖q + t • e‖ ^ 2 = ‖q‖ ^ 2 + t ^ 2 := by
  rw [norm_add_sq_real, norm_smul, real_inner_smul_right, hq, he, Real.norm_eq_abs, mul_one,
    sq_abs]
  ring

/-- On a box of width δ around a light-cone centre, λ and E stay within a fraction τ (tangent
direction n = e). -/
lemma box_ratio (hm : 0 < m) {e q : V3} (he : ‖e‖ = 1) (hq : ⟪q, e⟫ = 0) {α β δ τ : ℝ}
    (hα : 0 < α) (hβ : 0 < β) (h : 4 * α * β = m ^ 2 + ‖q‖ ^ 2) (hτ0 : 0 ≤ τ) (hτ1 : τ ≤ 1)
    (p : V3) (hp : ‖p - (q + (β - α) • e)‖ < δ)
    (hN : 2 * δ * ‖q‖ + δ ^ 2 ≤ τ / 4 * (m ^ 2 + ‖q‖ ^ 2)) (hD : 2 * δ ≤ τ / 4 * (2 * β))
    (hE : δ ≤ τ * (α + β)) :
    |lam m e p - lam m e (q + (β - α) • e)| ≤ τ * lam m e (q + (β - α) • e) ∧
      |En m p - En m (q + (β - α) • e)| ≤ τ * En m (q + (β - α) • e) := by
  have he1 : ‖e‖ ≤ 1 := he.le
  obtain ⟨c, hc⟩ : ∃ c, c = q + (β - α) • e := ⟨_, rfl⟩
  rw [← hc] at hp ⊢
  have hEc : En m c = α + β := hc ▸ En_lc m he hq hα hβ h
  have hec : ⟪e, c⟫ = β - α := hc ▸ inner_e_lc he hq (β - α)
  have hEl : |En m p - En m c| ≤ ‖p - c‖ := En_lip m p c
  refine ⟨?_, by rw [hEc]; rw [hEc] at hEl; linarith⟩
  have hDp := D_pos m hm he1 p
  have hDc := D_pos m hm he1 c
  have hlp : lam m e p = (m ^ 2 + ‖p‖ ^ 2 - ⟪e, p⟫ ^ 2) / (En m p + ⟪e, p⟫) := by
    rw [eq_div_iff hDp.ne', lam_mul_D]
  have hlc : lam m e c = (m ^ 2 + ‖c‖ ^ 2 - ⟪e, c⟫ ^ 2) / (En m c + ⟪e, c⟫) := by
    rw [eq_div_iff hDc.ne', lam_mul_D]
  have hNc : m ^ 2 + ‖c‖ ^ 2 - ⟪e, c⟫ ^ 2 = m ^ 2 + ‖q‖ ^ 2 := by
    rw [hc, norm_lc_sq he hq, ← hc, hec]; ring
  have hDcv : En m c + ⟪e, c⟫ = 2 * β := by rw [hEc, hec]; ring
  rw [hlp, hlc]
  have hNdiff := N_diff m he hq (β - α) p
  rw [← hc] at hNdiff
  have hK : 0 < m ^ 2 + ‖q‖ ^ 2 := by positivity
  have k1 : |(m ^ 2 + ‖p‖ ^ 2 - ⟪e, p⟫ ^ 2) - (m ^ 2 + ‖c‖ ^ 2 - ⟪e, c⟫ ^ 2)|
      ≤ τ / 4 * (m ^ 2 + ‖c‖ ^ 2 - ⟪e, c⟫ ^ 2) := by
    rw [hNdiff, hNc]
    have a1 : |⟪p - c, q⟫| ≤ ‖p - c‖ * ‖q‖ := abs_real_inner_le_norm _ _
    have a2 : ⟪e, p - c⟫ ^ 2 ≤ ‖p - c‖ ^ 2 := by
      have := abs_inner_le he1 (p - c)
      rw [← sq_abs]; exact pow_le_pow_left₀ (abs_nonneg _) this 2
    have a3 : 0 ≤ ⟪e, p - c⟫ ^ 2 := sq_nonneg _
    have a4 : ‖p - c‖ * ‖q‖ ≤ δ * ‖q‖ := mul_le_mul_of_nonneg_right hp.le (norm_nonneg _)
    have a5 : ‖p - c‖ ^ 2 ≤ δ ^ 2 := pow_le_pow_left₀ (norm_nonneg _) hp.le 2
    rw [abs_le]; constructor
    · nlinarith [neg_abs_le ⟪p - c, q⟫]
    · nlinarith [le_abs_self ⟪p - c, q⟫]
  have k2 : |(En m p + ⟪e, p⟫) - (En m c + ⟪e, c⟫)| ≤ τ / 4 * (En m c + ⟪e, c⟫) := by
    have a1 : |⟪e, p⟫ - ⟪e, c⟫| ≤ ‖p - c‖ := by
      rw [← inner_sub_right]; exact abs_inner_le he1 _
    calc _ = |(En m p - En m c) + (⟪e, p⟫ - ⟪e, c⟫)| := by congr 1; ring
      _ ≤ |En m p - En m c| + |⟪e, p⟫ - ⟪e, c⟫| := abs_add_le _ _
      _ ≤ τ / 4 * (En m c + ⟪e, c⟫) := by rw [hDcv]; linarith
  exact num_ratio (by rw [hNc]; exact hK) hDc hτ0 hτ1 k1 k2

end Box

section Orb

variable (F : Measure (ℝ × V3)) [IsProbabilityMeasure F] (m : ℝ) (n : V3)

/-- `assemble` with the orbital named: the two-box orbital `orb δ c v` itself. -/
lemma assemble_orb (hm : 0 < m) {δ ε X : ℝ} (hδ : 0 < δ) (c : Fin 2 → V3) (v : Fin 2 → ℂ)
    (hb : ∀ i j p q, ‖p - c i‖ < δ → ‖q - c j‖ < δ →
      ‖Aker F m n p q - Aker F m n (c i) (c j)‖ ≤ ε)
    (hsep : 2 * δ ≤ ‖c 0 - c 1‖)
    (hS : (∑ i, ∑ j, conj (v i) * v j * Aker F m n (c i) (c j)).re ≤ -X)
    (hε : ε * (∑ i, ‖v i‖) ^ 2 ≤ X / 2) (hv : 0 < ‖v 0‖ ^ 2 + ‖v 1‖ ^ 2) (M : ℝ)
    (hM : |M| * ((‖v 0‖ ^ 2 + ‖v 1‖ ^ 2) * ∫ p, tent δ p ^ 2)
      ≤ ((∫ p, tent δ p) * ∫ p, tent δ p) * (X / 2)) :
    0 < ∫ p, ‖orb δ c v p‖ ^ 2 ∧
      (omean F m n (orb δ c v)).re ≤ -M * ∫ p, ‖orb δ c v p‖ ^ 2 := by
  refine ⟨?_, ?_⟩
  · rw [orb_norm c v hsep]; exact mul_pos hv (integral_tent_sq_pos hδ)
  set II := (∫ p, tent δ p) * ∫ p, tent δ p with hII
  have hII0 : 0 ≤ II := mul_self_nonneg _
  set S := ∑ i, ∑ j, conj (v i) * v j * Aker F m n (c i) (c j)
  have h2 := two_box F m n hm c v hb
  have hre : (omean F m n (orb δ c v)).re ≤ II * S.re + ε * II * (∑ i, ‖v i‖) ^ 2 := by
    have h3 := (Complex.re_le_norm (omean F m n (orb δ c v) - (II : ℂ) * S)).trans h2
    rw [Complex.sub_re, Complex.re_ofReal_mul] at h3
    linarith
  rw [orb_norm c v hsep]
  have h4 : II * S.re ≤ II * (-X) := mul_le_mul_of_nonneg_left hS hII0
  have h5 : ε * II * (∑ i, ‖v i‖) ^ 2 ≤ II * (X / 2) := by
    rw [mul_assoc, mul_comm II, ← mul_assoc, mul_comm II (X / 2)]
    exact mul_le_mul_of_nonneg_right hε hII0
  have h6 : -|M| * ((‖v 0‖ ^ 2 + ‖v 1‖ ^ 2) * ∫ p, tent δ p ^ 2)
      ≤ -M * ((‖v 0‖ ^ 2 + ‖v 1‖ ^ 2) * ∫ p, tent δ p ^ 2) :=
    mul_le_mul_of_nonneg_right (neg_le_neg (le_abs_self M))
      (mul_nonneg hv.le (integral_nonneg fun p => sq_nonneg _))
  nlinarith

/-- `two_centre` with the orbital named. -/
lemma two_centre_orb (hm : 0 < m) {δ ε X a d : ℝ} {b : ℂ} (hδ : 0 < δ) (c1 c2 : V3)
    (h11 : Aker F m n c1 c1 = (a : ℂ)) (h22 : Aker F m n c2 c2 = (d : ℂ))
    (h12 : Aker F m n c1 c2 = b) (h21 : Aker F m n c2 c1 = conj b) (ha : 0 < a)
    (hX : a * (a * d - Complex.normSq b) ≤ -X)
    (hb : ∀ i j p q, ‖p - ![c1, c2] i‖ < δ → ‖q - ![c1, c2] j‖ < δ →
      ‖Aker F m n p q - Aker F m n (![c1, c2] i) (![c1, c2] j)‖ ≤ ε)
    (hsep : 2 * δ ≤ ‖c1 - c2‖) (hε : ε * (‖b‖ + a) ^ 2 ≤ X / 2) (hX0 : 0 < X) (M : ℝ)
    (hM : |M| * ((Complex.normSq b + a ^ 2) * ∫ p, tent δ p ^ 2)
      ≤ ((∫ p, tent δ p) * ∫ p, tent δ p) * (X / 2)) :
    ∃ v : Fin 2 → ℂ, 0 < ∫ p, ‖orb δ ![c1, c2] v p‖ ^ 2 ∧
      (omean F m n (orb δ ![c1, c2] v)).re ≤ -M * ∫ p, ‖orb δ ![c1, c2] v p‖ ^ 2 := by
  have hdetneg : a * d - Complex.normSq b < 0 := by
    by_contra h; rw [not_lt] at h; nlinarith [mul_nonneg ha.le h]
  obtain ⟨hform, -⟩ := FNE.PaperIIDetTest.neg_form a d b ha hdetneg
  have hS := sum2_eq_form2 (Aker F m n) c1 c2 a d b h11 h22 h12 h21 ![-b, (a : ℂ)]
  have hsumv : ∑ i, ‖(![-b, (a : ℂ)] : Fin 2 → ℂ) i‖ = ‖b‖ + a := by
    simp only [Fin.sum_univ_two, Matrix.cons_val_zero, Matrix.cons_val_one,
      norm_neg, Complex.norm_real, Real.norm_eq_abs, abs_of_pos ha]
  have hv0 : ‖(![-b, (a : ℂ)] : Fin 2 → ℂ) 0‖ ^ 2 = Complex.normSq b := by
    show ‖-b‖ ^ 2 = _; rw [norm_neg, Complex.normSq_eq_norm_sq]
  have hv1 : ‖(![-b, (a : ℂ)] : Fin 2 → ℂ) 1‖ ^ 2 = a ^ 2 := by
    show ‖(a : ℂ)‖ ^ 2 = _; rw [Complex.norm_real, Real.norm_eq_abs, sq_abs]
  refine ⟨![-b, (a : ℂ)], assemble_orb F m n hm hδ ![c1, c2] ![-b, (a : ℂ)] hb hsep
    (by rw [hS, hform]; exact hX) (by rw [hsumv]; exact hε) ?_ M ?_⟩
  · rw [hv0, hv1]; exact add_pos_of_nonneg_of_pos (Complex.normSq_nonneg b) (pow_pos ha 2)
  · rw [hv0, hv1]; exact hM

lemma orb_ne_zero {δ : ℝ} {c : Fin 2 → V3} {v : Fin 2 → ℂ} {p : V3} (h : orb δ c v p ≠ 0) :
    ‖p - c 0‖ < δ ∨ ‖p - c 1‖ < δ := by
  by_contra hc
  rw [not_or, not_lt, not_lt] at hc
  apply h
  have h0 : pk δ (c 0) p = 0 := by
    by_contra h0; exact absurd (tent_ne_zero h0) (not_lt.2 hc.1)
  have h1 : pk δ (c 1) p = 0 := by
    by_contra h1; exact absurd (tent_ne_zero h1) (not_lt.2 hc.2)
  simp [orb, h0, h1]

end Orb

section TanNum

lemma num_tan_a {y K P1 : ℝ} (hy : 0 < y) (hK : 0 < K) (hP1 : K ≤ P1) (hP1' : P1 ≤ 17 * K / 16) :
    30 * (y / K) ≤ 32 * y / P1 ∧ 32 * y / P1 ≤ 32 * (y / K) := by
  have hP0 : 0 < P1 := by linarith
  constructor
  · rw [mul_div_assoc', div_le_div_iff₀ hK hP0]; nlinarith
  · rw [mul_div_assoc', div_le_div_iff₀ hP0 hK]; nlinarith

lemma num_tan_det {y K P1 P2 G : ℝ} (hy : 0 < y) (hK : 0 < K) (hP1 : K ≤ P1)
    (hP1' : P1 ≤ 17 * K / 16) (hP2 : K ≤ P2) (hP2' : P2 ≤ 5 * K / 4) (hG : 1 - 1 / 10000 ≤ G) :
    32 * y / P1 * (256 * y / P2) - 9216 * y ^ 2 * G ^ 2 / (P1 * P2) ≤ -(760 * (y / K) ^ 2) := by
  have hP10 : 0 < P1 := by linarith
  have hP20 : 0 < P2 := by linarith
  have hG2 : (1 - 1 / 10000 : ℝ) ^ 2 ≤ G ^ 2 := pow_le_pow_left₀ (by norm_num) hG 2
  have e : 32 * y / P1 * (256 * y / P2) - 9216 * y ^ 2 * G ^ 2 / (P1 * P2)
      = -((9216 * G ^ 2 - 8192) * y ^ 2 / (P1 * P2)) := by field_simp; ring
  rw [e, neg_le_neg_iff, div_pow, mul_div_assoc', div_le_div_iff₀ (by positivity) (by positivity)]
  have hPP : P1 * P2 ≤ 85 * K ^ 2 / 64 := by
    have := mul_le_mul hP1' hP2' hP20.le (by positivity); nlinarith
  have hc : 1022 ≤ 9216 * G ^ 2 - 8192 := by nlinarith
  have hy2 : 0 < y ^ 2 := by positivity
  calc 760 * y ^ 2 * (P1 * P2) ≤ 760 * y ^ 2 * (85 * K ^ 2 / 64) :=
        mul_le_mul_of_nonneg_left hPP (by positivity)
    _ ≤ 1022 * y ^ 2 * K ^ 2 := by nlinarith [sq_nonneg K]
    _ ≤ (9216 * G ^ 2 - 8192) * y ^ 2 * K ^ 2 := by
        have := mul_le_mul_of_nonneg_right hc (by positivity : (0 : ℝ) ≤ y ^ 2 * K ^ 2)
        linarith

lemma num_tan_nb {y K P1 P2 G : ℝ} (hK : 0 < K) (hP1 : K ≤ P1) (hP2 : K ≤ P2) (hG0 : 0 ≤ G)
    (hG : G ≤ 1) : 9216 * y ^ 2 * G ^ 2 / (P1 * P2) ≤ 9216 * (y / K) ^ 2 := by
  have hP10 : 0 < P1 := by linarith
  have hP20 : 0 < P2 := by linarith
  rw [div_pow, mul_div_assoc', div_le_div_iff₀ (by positivity) (by positivity)]
  have hG2 : G ^ 2 ≤ 1 := pow_le_one₀ hG0 hG
  have hPP : K ^ 2 ≤ P1 * P2 := by nlinarith
  have h1 : 9216 * y ^ 2 * G ^ 2 * K ^ 2 ≤ 9216 * y ^ 2 * 1 * K ^ 2 := by
    apply mul_le_mul_of_nonneg_right _ (sq_nonneg K)
    exact mul_le_mul_of_nonneg_left hG2 (by positivity)
  have h2 : 9216 * y ^ 2 * K ^ 2 ≤ 9216 * y ^ 2 * (P1 * P2) :=
    mul_le_mul_of_nonneg_left hPP (by positivity)
  linarith

/-- The three two-centre side conditions for the tangent pair, with ρ = y/K. -/
lemma num_tan_rest {ρ a nb I J : ℝ} (hρ : 0 < ρ) (hI : 0 < I) (hJ : 0 < J) (ha0 : 0 ≤ a)
    (ha : a ≤ 32 * ρ) (_hnb0 : 0 ≤ nb) (hnb : nb ≤ 9216 * ρ ^ 2) (nbn : ℝ) (hnbn0 : 0 ≤ nbn)
    (hnbn : nbn ≤ 96 * ρ) :
    1536 / 10000 * ρ * (nbn + a) ^ 2 ≤ 22000 * ρ ^ 3 / 2 ∧
      |I * I / J * ρ| * ((nb + a ^ 2) * J) ≤ (I * I) * (22000 * ρ ^ 3 / 2) := by
  constructor
  · have hs : (nbn + a) ^ 2 ≤ (128 * ρ) ^ 2 := pow_le_pow_left₀ (by positivity) (by linarith) 2
    have := mul_le_mul_of_nonneg_left hs (by positivity : (0 : ℝ) ≤ 1536 / 10000 * ρ)
    nlinarith [pow_pos hρ 3]
  · rw [abs_of_nonneg (by positivity)]
    have ha2 : a ^ 2 ≤ (32 * ρ) ^ 2 := pow_le_pow_left₀ ha0 ha 2
    have hs : nb + a ^ 2 ≤ 10240 * ρ ^ 2 := by nlinarith
    have e : I * I / J * ρ * ((nb + a ^ 2) * J) = I * I * ρ * (nb + a ^ 2) := by
      field_simp
    rw [e]
    have := mul_le_mul_of_nonneg_left hs (by positivity : (0 : ℝ) ≤ I * I * ρ)
    nlinarith [mul_pos (mul_pos hI hI) (pow_pos hρ 3)]

end TanNum

section TanPair

variable (F : Measure (ℝ × V3)) [IsProbabilityMeasure F] (m : ℝ)

/-- One tangent box pair: centre data and box error give an orbital with mean
≤ -(I²/J) a₀³/(C K) per unit norm. -/
lemma final_tan (hm : 0 < m) {e : V3} (he : ‖e‖ = 1) (c1 c2 : V3) {a0 K P1 P2 δ : ℝ}
    (ha0 : 0 < a0) (hK : 0 < K) (hδ : 0 < δ) (hP1 : K ≤ P1) (hP1' : P1 ≤ 17 * K / 16)
    (hP2 : K ≤ P2) (hP2' : P2 ≤ 5 * K / 4)
    (hE1 : En m c1 = P1 / (4 * a0)) (hE2 : En m c2 = P2 / (8 * a0))
    (hL1 : lam m e c1 = 2 * a0) (hL2 : lam m e c2 = 4 * a0)
    (hG : 1 - 1 / 10000 ≤ ‖Fhat F (P4 m c1 - P4 m c2)‖)
    (hb : ∀ i j p q, ‖p - ![c1, c2] i‖ < δ → ‖q - ![c1, c2] j‖ < δ →
      ‖Aker F m e p q - Aker F m e (![c1, c2] i) (![c1, c2] j)‖
        ≤ 1536 / 10000 * (a0 ^ 3 / (2 * (2 * π) ^ 3) / K))
    (hsep : 2 * δ ≤ ‖c1 - c2‖) :
    ∃ v : Fin 2 → ℂ, 0 < ∫ p, ‖orb δ ![c1, c2] v p‖ ^ 2 ∧
      (omean F m e (orb δ ![c1, c2] v)).re
        ≤ -((∫ p, tent δ p) * (∫ p, tent δ p) / (∫ p, tent δ p ^ 2)
            * (a0 ^ 3 / (2 * (2 * π) ^ 3) / K)) * ∫ p, ‖orb δ ![c1, c2] v p‖ ^ 2 := by
  have he1 : ‖e‖ ≤ 1 := he.le
  obtain ⟨C, hC⟩ : ∃ C : ℝ, C = 2 * (2 * π) ^ 3 := ⟨_, rfl⟩
  have hCp : 0 < C := by rw [hC]; positivity
  obtain ⟨I, hI⟩ : ∃ I : ℝ, I = ∫ p, tent δ p := ⟨_, rfl⟩
  obtain ⟨J, hJ⟩ : ∃ J : ℝ, J = ∫ p, tent δ p ^ 2 := ⟨_, rfl⟩
  have hIp : 0 < I := hI ▸ integral_tent_pos hδ
  have hJp : 0 < J := hJ ▸ integral_tent_sq_pos hδ
  rw [← hC] at hb ⊢
  rw [← hI, ← hJ]
  obtain ⟨y, hy⟩ : ∃ y : ℝ, y = a0 ^ 3 / C := ⟨_, rfl⟩
  have hyp : 0 < y := by rw [hy]; positivity
  rw [← hy] at hb ⊢
  obtain ⟨ρ, hρ⟩ : ∃ ρ : ℝ, ρ = y / K := ⟨_, rfl⟩
  have hρp : 0 < ρ := by rw [hρ]; positivity
  rw [← hρ] at hb ⊢
  have hP10 : 0 < P1 := by linarith
  have hP20 : 0 < P2 := by linarith
  have h11 : Aker F m e c1 c1 = ((32 * y / P1 : ℝ) : ℂ) := by
    rw [Aker_self F m e hm he1 c1, hL1, hE1, ← hC, hy]
    congr 1; field_simp; ring
  have h22 : Aker F m e c2 c2 = ((256 * y / P2 : ℝ) : ℂ) := by
    rw [Aker_self F m e hm he1 c2, hL2, hE2, ← hC, hy]
    congr 1; field_simp; ring
  have h21 : Aker F m e c2 c1 = conj (Aker F m e c1 c2) := Aker_swap F m e c1 c2
  obtain ⟨G, hGd⟩ : ∃ G, ‖Fhat F (P4 m c1 - P4 m c2)‖ = G := ⟨_, rfl⟩
  rw [hGd] at hG
  have hG1 : G ≤ 1 := hGd ▸ norm_Fhat_le F _
  have hG0 : 0 ≤ G := hGd ▸ norm_nonneg _
  have hnb : Complex.normSq (Aker F m e c1 c2) = 9216 * y ^ 2 * G ^ 2 / (P1 * P2) := by
    rw [Complex.normSq_eq_norm_sq, norm_Aker_sq F m e hm he1, hGd, ← hC]
    simp only [xr, hL1, hL2, hE1, hE2]
    rw [hy]; field_simp; ring
  obtain ⟨ha30, ha32⟩ := num_tan_a hyp (by linarith : 0 < K) hP1 hP1'
  rw [← hρ] at ha30 ha32
  have hdet := num_tan_det hyp (by linarith : 0 < K) hP1 hP1' hP2 hP2' hG
  rw [← hρ] at hdet
  have hnb2 := num_tan_nb (y := y) (by linarith : 0 < K) hP1 hP2 hG0 hG1
  rw [← hρ] at hnb2
  have hnbn : ‖Aker F m e c1 c2‖ ≤ 96 * ρ := by
    have h1 : ‖Aker F m e c1 c2‖ ^ 2 ≤ (96 * ρ) ^ 2 := by
      rw [← Complex.normSq_eq_norm_sq, hnb]; nlinarith
    exact (pow_le_pow_iff_left₀ (norm_nonneg _) (by positivity) two_ne_zero).1 h1
  have ha : 0 < 32 * y / P1 := by positivity
  obtain ⟨hε, hM⟩ := num_tan_rest hρp hIp hJp ha.le ha32 (Complex.normSq_nonneg _)
    (hnb ▸ hnb2) _ (norm_nonneg _) hnbn
  refine two_centre_orb F m e hm hδ c1 c2 h11 h22 rfl h21 ha ?_ hb hsep hε (by positivity) _ ?_
  · rw [hnb]
    have hD : 32 * y / P1 * (256 * y / P2) - 9216 * y ^ 2 * G ^ 2 / (P1 * P2) ≤ 0 := by
      nlinarith [sq_nonneg ρ]
    calc 32 * y / P1 * (32 * y / P1 * (256 * y / P2) - 9216 * y ^ 2 * G ^ 2 / (P1 * P2))
        ≤ 30 * ρ * (32 * y / P1 * (256 * y / P2) - 9216 * y ^ 2 * G ^ 2 / (P1 * P2)) :=
          mul_le_mul_of_nonpos_right ha30 hD
      _ ≤ 30 * ρ * (-(760 * ρ ^ 2)) := mul_le_mul_of_nonneg_left hdet (by positivity)
      _ ≤ -(22000 * ρ ^ 3) := by nlinarith [pow_pos hρp 3]
  · rw [← hI, ← hJ]; exact hM

end TanPair

section TanGeo

variable (F : Measure (ℝ × V3)) [IsProbabilityMeasure F] (m : ℝ)

lemma num_delta {a0 δ K Q α β : ℝ} (hm : 0 < m) (ha0 : 0 < a0) (hδ : 0 < δ)
    (hK : K = m ^ 2 + Q ^ 2) (_hQ : 0 ≤ Q) (hα : 0 ≤ α) (hβ : K / (8 * a0) ≤ β)
    (hδ1 : δ ≤ m / 80000) (hδ2 : δ ≤ m ^ 2 / (320000 * a0)) :
    2 * δ * Q + δ ^ 2 ≤ 1 / 10000 / 4 * (m ^ 2 + Q ^ 2) ∧ 2 * δ ≤ 1 / 10000 / 4 * (2 * β) ∧
      δ ≤ 1 / 10000 * (α + β) := by
  have hKm : m ^ 2 ≤ K := by rw [hK]; nlinarith
  have hb1 : m ^ 2 / (8 * a0) ≤ β :=
    (div_le_div_of_nonneg_right hKm (by positivity)).trans hβ
  have hb2 : 40000 * δ ≤ m ^ 2 / (8 * a0) := by
    have : m ^ 2 / (8 * a0) = 40000 * (m ^ 2 / (320000 * a0)) := by field_simp; ring
    rw [this]; linarith
  refine ⟨?_, by linarith, by linarith⟩
  have h1 : 2 * δ * Q * m ≤ δ * (Q ^ 2 + m ^ 2) := by nlinarith [sq_nonneg (Q - m)]
  have h2 : 80000 * δ ≤ m := by linarith
  have h3 : 2 * δ * Q * 80000 ≤ Q ^ 2 + m ^ 2 := by
    by_contra hc
    rw [not_le] at hc
    have : δ * (Q ^ 2 + m ^ 2) * 80000 < 2 * δ * Q * m * 80000 := by nlinarith
    nlinarith
  have h4 : δ ^ 2 * 80000 ≤ m ^ 2 := by nlinarith
  nlinarith

/-- The two tangent centres at transverse momentum q. -/
def cA (e q : V3) (a0 : ℝ) : V3 := q + ((m ^ 2 + ‖q‖ ^ 2) / (4 * a0) - a0) • e
def cB (e q : V3) (a0 : ℝ) : V3 := q + ((m ^ 2 + ‖q‖ ^ 2) / (8 * a0) - 2 * a0) • e

/-- One tangent box pair at transverse momentum q ⟂ e. -/
lemma pair_tan (hm : 0 < m) {e : V3} (he : ‖e‖ = 1) (c0 : ℝ)
    (hF : ∀ᵐ x ∂F, x.1 = ⟪e, x.2⟫ + c0) {r a0 δ : ℝ} (ha0 : 0 < a0) (hδ : 0 < δ)
    (hrH : ∀ D : ℝ × V3, ‖D‖ < r → Hmod F D < 1 / 10000) (h2a0 : 2 * a0 < r) (hδr : 2 * δ < r)
    (ha0m : 8 * a0 ≤ m) (hδ1 : δ ≤ m / 80000) (hδ2 : δ ≤ m ^ 2 / (320000 * a0))
    (q : V3) (hq : ⟪q, e⟫ = 0) :
    ∃ v : Fin 2 → ℂ, 0 < ∫ p, ‖orb δ ![cA m e q a0, cB m e q a0] v p‖ ^ 2 ∧
      (omean F m e (orb δ ![cA m e q a0, cB m e q a0] v)).re
        ≤ -((∫ p, tent δ p) * (∫ p, tent δ p) / (∫ p, tent δ p ^ 2)
            * (a0 ^ 3 / (2 * (2 * π) ^ 3) / (m ^ 2 + ‖q‖ ^ 2)))
          * ∫ p, ‖orb δ ![cA m e q a0, cB m e q a0] v p‖ ^ 2 := by
  have he1 : ‖e‖ ≤ 1 := he.le
  obtain ⟨K, hK⟩ : ∃ K, K = m ^ 2 + ‖q‖ ^ 2 := ⟨_, rfl⟩
  have hKm : m ^ 2 ≤ K := by rw [hK]; nlinarith [sq_nonneg ‖q‖]
  have hK0 : 0 < K := lt_of_lt_of_le (by positivity) hKm
  have hKa : 64 * a0 ^ 2 ≤ K := by nlinarith
  unfold cA cB
  rw [← hK]
  obtain ⟨c1, hc1⟩ : ∃ c, c = q + (K / (4 * a0) - a0) • e := ⟨_, rfl⟩
  obtain ⟨c2, hc2⟩ : ∃ c, c = q + (K / (8 * a0) - 2 * a0) • e := ⟨_, rfl⟩
  rw [← hc1, ← hc2]
  have hb1 : 0 < K / (4 * a0) := by positivity
  have hb2 : 0 < K / (8 * a0) := by positivity
  have hq1 : 4 * a0 * (K / (4 * a0)) = m ^ 2 + ‖q‖ ^ 2 := by rw [← hK]; field_simp
  have hq2 : 4 * (2 * a0) * (K / (8 * a0)) = m ^ 2 + ‖q‖ ^ 2 := by rw [← hK]; field_simp; ring
  have hE1 : En m c1 = (4 * a0 ^ 2 + K) / (4 * a0) := by
    rw [hc1, En_lc m he hq ha0 hb1 hq1]; field_simp
  have hE2 : En m c2 = (16 * a0 ^ 2 + K) / (8 * a0) := by
    rw [hc2, En_lc m he hq (by positivity) hb2 hq2]; field_simp; ring
  have hL1 : lam m e c1 = 2 * a0 := by rw [hc1, lam_lc m he hq ha0 hb1 hq1]
  have hL2 : lam m e c2 = 4 * a0 := by rw [hc2, lam_lc m he hq (by positivity) hb2 hq2]; ring
  have hdiff : c1 - c2 = (K / (8 * a0) + a0) • e := by
    rw [hc1, hc2, add_sub_add_left_eq_sub, ← sub_smul]; congr 1; field_simp; ring
  have hsep : 2 * δ ≤ ‖c1 - c2‖ := by
    rw [hdiff, norm_smul, he, mul_one, Real.norm_eq_abs, abs_of_pos (by positivity)]
    have := (num_delta m hm ha0 hδ hK (norm_nonneg q) (le_refl (0 : ℝ)) (le_refl _) hδ1 hδ2).2.2
    nlinarith
  have hG : 1 - 1 / 10000 ≤ ‖Fhat F (P4 m c1 - P4 m c2)‖ := by
    refine le_trans ?_ (norm_Fhat_null_ge F e c0 hF _)
    have hW : (P4 m c1 - P4 m c2).2 - (P4 m c1 - P4 m c2).1 • e = (2 * a0) • e := by
      simp only [P4, Prod.fst_sub, Prod.snd_sub, hE1, hE2, hdiff, ← sub_smul]
      congr 1; field_simp; ring
    rw [hW]
    have hnorm : ‖((0 : ℝ), (2 * a0) • e)‖ < r := by
      rw [Prod.norm_def, norm_zero, norm_smul, he, mul_one, Real.norm_eq_abs,
        abs_of_pos (by positivity), max_eq_right (by positivity)]
      exact h2a0
    linarith [hrH _ hnorm]
  -- ratio bounds on both boxes
  have hrat : ∀ i p, ‖p - ![c1, c2] i‖ < δ →
      |lam m e p - lam m e (![c1, c2] i)| ≤ 1 / 10000 * lam m e (![c1, c2] i) ∧
        |En m p - En m (![c1, c2] i)| ≤ 1 / 10000 * En m (![c1, c2] i) := by
    intro i p hp
    fin_cases i
    · obtain ⟨hN, hD, hE⟩ := num_delta (α := a0) (β := K / (4 * a0)) m hm ha0 hδ hK
        (norm_nonneg q) ha0.le
        (by rw [div_le_div_iff₀ (by positivity) (by positivity)]; nlinarith) hδ1 hδ2
      simp only [Fin.zero_eta, Fin.isValue, Matrix.cons_val_zero] at hp ⊢
      rw [hc1] at hp ⊢
      exact box_ratio m hm he hq ha0 hb1 hq1 (by norm_num) (by norm_num) p hp hN hD hE
    · obtain ⟨hN, hD, hE⟩ := num_delta (α := 2 * a0) (β := K / (8 * a0)) m hm ha0 hδ hK
        (norm_nonneg q) (by positivity) (le_refl _) hδ1 hδ2
      simp only [Fin.mk_one, Fin.isValue, Matrix.cons_val_one, Matrix.cons_val_fin_one] at hp ⊢
      rw [hc2] at hp ⊢
      exact box_ratio m hm he hq (by positivity) hb2 hq2 (by norm_num) (by norm_num) p hp hN hD hE
  -- centre size
  have hsz : ∀ i, lam m e (![c1, c2] i) ≤ 4 * a0 ∧ xr m e (![c1, c2] i) ≤ 32 * a0 ^ 2 / K := by
    intro i
    fin_cases i
    · simp only [Fin.zero_eta, Fin.isValue, Matrix.cons_val_zero]
      refine ⟨by rw [hL1]; linarith, ?_⟩
      unfold xr; rw [hL1, hE1, div_div_eq_mul_div, div_le_div_iff₀ (by positivity) hK0]
      nlinarith [sq_nonneg a0]
    · simp only [Fin.mk_one, Fin.isValue, Matrix.cons_val_one, Matrix.cons_val_fin_one]
      refine ⟨by rw [hL2], ?_⟩
      unfold xr; rw [hL2, hE2, div_div_eq_mul_div, div_le_div_iff₀ (by positivity) hK0]
      nlinarith [sq_nonneg a0]
  have hb : ∀ i j p q', ‖p - ![c1, c2] i‖ < δ → ‖q' - ![c1, c2] j‖ < δ →
      ‖Aker F m e p q' - Aker F m e (![c1, c2] i) (![c1, c2] j)‖
        ≤ 1536 / 10000 * (a0 ^ 3 / (2 * (2 * π) ^ 3) / K) := by
    intro i j p q' hp hq'
    obtain ⟨h1, h3⟩ := hrat i p hp
    obtain ⟨h2, h4⟩ := hrat j q' hq'
    have h := Aker_rel F m e hm he1 (by norm_num) (by norm_num) p q' _ _ h1 h2 h3 h4
    have hD := norm_P4_diff_le (m := m) p q' (![c1, c2] i) (![c1, c2] j) hp.le hq'.le
    have hH := hrH _ (lt_of_le_of_lt hD hδr)
    have hH0 : 0 ≤ Hmod F ((P4 m p - P4 m q') - (P4 m (![c1, c2] i) - P4 m (![c1, c2] j))) :=
      integral_nonneg fun _ => norm_nonneg _
    obtain ⟨hli, hxi⟩ := hsz i
    obtain ⟨hlj, hxj⟩ := hsz j
    have hx0i := xr_pos hm he1 (![c1, c2] i)
    have hx0j := xr_pos hm he1 (![c1, c2] j)
    have hC : 0 < 2 * (2 * π) ^ 3 := by positivity
    have hpref : pref m e (![c1, c2] i) (![c1, c2] j) ≤ 32 * a0 ^ 2 / K / (2 * (2 * π) ^ 3) := by
      rw [pref_eq]
      apply div_le_div_of_nonneg_right _ hC.le
      have : xr m e (![c1, c2] i) * xr m e (![c1, c2] j) ≤ (32 * a0 ^ 2 / K) ^ 2 := by
        rw [sq]; exact mul_le_mul hxi hxj hx0j.le (by positivity)
      calc √(xr m e (![c1, c2] i) * xr m e (![c1, c2] j)) ≤ √((32 * a0 ^ 2 / K) ^ 2) :=
            Real.sqrt_le_sqrt this
        _ = 32 * a0 ^ 2 / K := Real.sqrt_sq (by positivity)
    have hpref0 : 0 ≤ pref m e (![c1, c2] i) (![c1, c2] j) := by
      rw [pref_eq]; positivity
    have hL0 := (lam_pos hm he1 (![c1, c2] i)).le
    have hL0' := (lam_pos hm he1 (![c1, c2] j)).le
    have hR : (lam m e (![c1, c2] i) + lam m e (![c1, c2] j)) * pref m e (![c1, c2] i) (![c1, c2] j)
        ≤ 256 * (a0 ^ 3 / (2 * (2 * π) ^ 3) / K) := by
      calc _ ≤ (8 * a0) * (32 * a0 ^ 2 / K / (2 * (2 * π) ^ 3)) :=
            mul_le_mul (by linarith) hpref hpref0 (by positivity)
        _ = _ := by field_simp; ring
    have hR0 : 0 ≤ (lam m e (![c1, c2] i) + lam m e (![c1, c2] j))
        * pref m e (![c1, c2] i) (![c1, c2] j) := by positivity
    refine h.trans ?_
    calc _ ≤ 256 * (a0 ^ 3 / (2 * (2 * π) ^ 3) / K) * (5 * (1 / 10000) + 1 / 10000) :=
          mul_le_mul hR (by linarith) (by positivity) (by positivity)
      _ = _ := by ring
  exact final_tan F m hm he c1 c2 ha0 hK0 hδ (by nlinarith [sq_nonneg a0]) (by nlinarith)
    (by nlinarith [sq_nonneg a0]) (by nlinarith) hE1 hE2 hL1 hL2 hG hb hsep

end TanGeo

section Lattice

/-- Dyadic lower bound for the lattice sum of 1/(m² + i² + j²): each block [2ᵏ, 2ᵏ⁺¹)² adds at least
1/(m² + 8), so the sum over [0, 2ᵏ)² is at least k/(m² + 8). -/
lemma lattice_sum {m : ℝ} (hm : 0 < m) (k : ℕ) :
    (k : ℝ) / (m ^ 2 + 8) ≤ ∑ i ∈ Finset.range (2 ^ k), ∑ j ∈ Finset.range (2 ^ k),
      1 / (m ^ 2 + (i : ℝ) ^ 2 + (j : ℝ) ^ 2) := by
  have hpos : ∀ i j : ℕ, 0 ≤ 1 / (m ^ 2 + (i : ℝ) ^ 2 + (j : ℝ) ^ 2) := fun i j => by positivity
  induction k with
  | zero => simp; positivity
  | succ k ih =>
    obtain ⟨N, hN⟩ : ∃ N, N = 2 ^ k := ⟨_, rfl⟩
    rw [← hN] at ih
    have hN1 : 1 ≤ N := by rw [hN]; exact Nat.one_le_two_pow
    have h2 : 2 ^ (k + 1) = N + N := by rw [hN, pow_succ]; ring
    rw [h2]
    set f : ℕ → ℕ → ℝ := fun i j => 1 / (m ^ 2 + (i : ℝ) ^ 2 + (j : ℝ) ^ 2) with hf
    have hrow : ∀ i, ∑ j ∈ Finset.range (N + N), f i j
        = ∑ j ∈ Finset.range N, f i j + ∑ j ∈ Finset.range N, f i (N + j) :=
      fun i => Finset.sum_range_add _ _ _
    have hrow0 : ∀ i, 0 ≤ ∑ j ∈ Finset.range N, f i (N + j) :=
      fun i => Finset.sum_nonneg fun j _ => hpos _ _
    have hrow1 : ∀ i, 0 ≤ ∑ j ∈ Finset.range N, f i j :=
      fun i => Finset.sum_nonneg fun j _ => hpos _ _
    have hsplit : ∑ i ∈ Finset.range (N + N), ∑ j ∈ Finset.range (N + N), f i j
        = ∑ i ∈ Finset.range N, ∑ j ∈ Finset.range (N + N), f i j
          + ∑ i ∈ Finset.range N, ∑ j ∈ Finset.range (N + N), f (N + i) j :=
      Finset.sum_range_add _ _ _
    have hA : ∑ i ∈ Finset.range N, ∑ j ∈ Finset.range N, f i j
        ≤ ∑ i ∈ Finset.range N, ∑ j ∈ Finset.range (N + N), f i j :=
      Finset.sum_le_sum fun i _ => by rw [hrow i]; linarith [hrow0 i]
    have hB : ∑ i ∈ Finset.range N, ∑ j ∈ Finset.range N, f (N + i) (N + j)
        ≤ ∑ i ∈ Finset.range N, ∑ j ∈ Finset.range (N + N), f (N + i) j :=
      Finset.sum_le_sum fun i _ => by rw [hrow (N + i)]; linarith [hrow1 (N + i)]
    have hNr : (1 : ℝ) ≤ N := by exact_mod_cast hN1
    have hterm : ∀ i ∈ Finset.range N, ∀ j ∈ Finset.range N,
        1 / ((m ^ 2 + 8) * (N : ℝ) ^ 2) ≤ f (N + i) (N + j) := by
      intro i hi j hj
      rw [Finset.mem_range] at hi hj
      have hi' : ((N + i : ℕ) : ℝ) ≤ 2 * N := by push_cast; exact_mod_cast (by omega : N + i ≤ 2 * N)
      have hj' : ((N + j : ℕ) : ℝ) ≤ 2 * N := by push_cast; exact_mod_cast (by omega : N + j ≤ 2 * N)
      simp only [hf]
      apply one_div_le_one_div_of_le (by positivity)
      have a1 : ((N + i : ℕ) : ℝ) ^ 2 ≤ (2 * N) ^ 2 := pow_le_pow_left₀ (by positivity) hi' 2
      have a2 : ((N + j : ℕ) : ℝ) ^ 2 ≤ (2 * N) ^ 2 := pow_le_pow_left₀ (by positivity) hj' 2
      have hN2 : (1 : ℝ) ≤ (N : ℝ) ^ 2 := by nlinarith
      have a3 : m ^ 2 ≤ m ^ 2 * (N : ℝ) ^ 2 := by
        nlinarith [mul_le_mul_of_nonneg_left hN2 (sq_nonneg m)]
      nlinarith
    have hblock : 1 / (m ^ 2 + 8) ≤ ∑ i ∈ Finset.range N, ∑ j ∈ Finset.range N, f (N + i) (N + j) := by
      calc 1 / (m ^ 2 + 8)
          = ∑ i ∈ Finset.range N, ∑ j ∈ Finset.range N, 1 / ((m ^ 2 + 8) * (N : ℝ) ^ 2) := by
            simp only [Finset.sum_const, Finset.card_range, nsmul_eq_mul]
            field_simp
        _ ≤ _ := Finset.sum_le_sum fun i hi => Finset.sum_le_sum fun j hj => hterm i hi j hj
    show ((k + 1 : ℕ) : ℝ) / (m ^ 2 + 8)
      ≤ ∑ i ∈ Finset.range (N + N), ∑ j ∈ Finset.range (N + N), f i j
    rw [hsplit]
    have hk : ((k + 1 : ℕ) : ℝ) / (m ^ 2 + 8) = k / (m ^ 2 + 8) + 1 / (m ^ 2 + 8) := by
      push_cast; ring
    rw [hk]
    linarith

end Lattice

section TanMain

variable (F : Measure (ℝ × V3)) [IsProbabilityMeasure F] (m : ℝ)

lemma inner_perp_lc {w e q : V3} (hwe : ⟪w, e⟫ = 0) (t : ℝ) : ⟪w, q + t • e⟫ = ⟪w, q⟫ := by
  rw [inner_add_right, real_inner_smul_right, hwe, mul_zero, add_zero]

lemma far_apart {w c c' p : V3} {δ : ℝ} (hw : ‖w‖ = 1) (h1 : 1 ≤ |⟪w, c - c'⟫|) (hδ : δ ≤ 1 / 4)
    (hp : ‖p - c‖ < δ) (hp' : ‖p - c'‖ < δ) : False := by
  have h2 : |⟪w, c - c'⟫| ≤ ‖c - c'‖ := by
    have := abs_real_inner_le_norm w (c - c'); rw [hw, one_mul] at this; exact this
  have h3 : ‖c - c'‖ ≤ ‖p - c‖ + ‖p - c'‖ := by
    calc ‖c - c'‖ = ‖(p - c') - (p - c)‖ := by congr 1; abel
      _ ≤ ‖p - c'‖ + ‖p - c‖ := norm_sub_le _ _
      _ = _ := add_comm _ _
  linarith

lemma nat_sep {i i' : ℕ} (h : i ≠ i') : 1 ≤ |(i : ℝ) - i'| := by
  rcases Nat.lt_or_gt_of_ne h with h | h
  · have : (i : ℝ) + 1 ≤ i' := by exact_mod_cast h
    rw [abs_sub_comm, abs_of_nonneg (by linarith)]; linarith
  · have : (i' : ℝ) + 1 ≤ i := by exact_mod_cast h
    rw [abs_of_nonneg (by linarith)]; linarith

lemma sum_fin_prod (N : ℕ) (g : ℕ → ℕ → ℝ) :
    ∑ s : Fin N × Fin N, g s.1 s.2 = ∑ i ∈ Finset.range N, ∑ j ∈ Finset.range N, g i j := by
  rw [Fintype.sum_prod_type, Fin.sum_univ_eq_sum_range (fun i => ∑ j : Fin N, g i j) N]
  refine Finset.sum_congr rfl fun i _ => ?_
  exact Fin.sum_univ_eq_sum_range (fun j => g i j) N

/-- **Paper II (2.5) Theorem 2, null plane, tangent direction, zero normal width.** For a
probability measure carried by the null hyperplane x⁰ = ⟪e, x⟫ + c₀ and the tangent null direction
k = (1, e), and every M, there are finitely many orthonormal continuous compactly supported orbitals
and a CAR state that fills them (charge = their number) whose stress mean is ≤ -M. -/
theorem thm2_null_tangent_state (hm : 0 < m) (e : V3) (he : ‖e‖ = 1) (c0 : ℝ)
    (hF : ∀ᵐ x ∂F, x.1 = ⟪e, x.2⟫ + c0) (M : ℝ) :
    ∃ (σ : Type) (_ : Fintype σ) (_ : DecidableEq σ) (ψ : σ → V3 → ℂ),
      (∀ s, Continuous (ψ s) ∧ HasCompactSupport (ψ s)) ∧
      (∀ s t, ∫ p, conj (ψ s p) * ψ t p = if s = t then 1 else 0) ∧
      ∃ (X : Type) (_ : Fintype X) (_ : DecidableEq X)
        (S : FNE.CAR.CARSystem ((Empty ⊕ σ) ⊕ (Empty ⊕ Empty)) (Matrix X X ℂ))
        (ρ : FNE.CAR.State (Matrix X X ℂ)),
        S.HasCharge ρ (Fintype.card σ) ∧
        (ρ.ω (S.stress (Amat F m e (Sum.elim Empty.elim ψ))
            (Amat F m e (Sum.elim Empty.elim Empty.elim : Empty ⊕ Empty → V3 → ℂ))
            (Bmat F m e (Sum.elim Empty.elim ψ)
              (Sum.elim Empty.elim Empty.elim : Empty ⊕ Empty → V3 → ℂ)))).re ≤ -M := by
  obtain ⟨w1, hw1, hw1e, -⟩ := exists_perp e e
  obtain ⟨w2, hw2, hw2e, hw12⟩ := exists_perp e w1
  have hη : (0 : ℝ) < 1 / 10000 := by norm_num
  obtain ⟨r, hr, hrH⟩ : ∃ r > 0, ∀ D : ℝ × V3, ‖D‖ < r → Hmod F D < 1 / 10000 := by
    obtain ⟨r, hr, h⟩ := Metric.continuous_iff.1 (continuous_Hmod F) 0 _ hη
    refine ⟨r, hr, fun D hD => ?_⟩
    have h' := h D (by rwa [dist_zero_right])
    rw [Real.dist_eq, Hmod_zero, sub_zero] at h'
    exact (le_abs_self _).trans_lt h'
  obtain ⟨a0, ha0d⟩ : ∃ a0 : ℝ, a0 = min (r / 4) (m / 8) := ⟨_, rfl⟩
  have ha0 : 0 < a0 := by rw [ha0d]; exact lt_min (by positivity) (by positivity)
  have h2a0 : 2 * a0 < r := by
    have := min_le_left (r / 4) (m / 8); rw [← ha0d] at this; linarith
  have ha0m : 8 * a0 ≤ m := by
    have := min_le_right (r / 4) (m / 8); rw [← ha0d] at this; linarith
  obtain ⟨δ, hδd⟩ : ∃ δ : ℝ,
      δ = min (min (m / 80000) (m ^ 2 / (320000 * a0))) (min (r / 4) (1 / 4)) := ⟨_, rfl⟩
  have hδ : 0 < δ := by
    rw [hδd]
    exact lt_min (lt_min (by positivity) (by positivity)) (lt_min (by positivity) (by norm_num))
  have hδ1 : δ ≤ m / 80000 := by rw [hδd]; exact (min_le_left _ _).trans (min_le_left _ _)
  have hδ2 : δ ≤ m ^ 2 / (320000 * a0) := by
    rw [hδd]; exact (min_le_left _ _).trans (min_le_right _ _)
  have hδr : 2 * δ < r := by
    have : δ ≤ r / 4 := by rw [hδd]; exact (min_le_right _ _).trans (min_le_left _ _)
    linarith
  have hδq : δ ≤ 1 / 4 := by rw [hδd]; exact (min_le_right _ _).trans (min_le_right _ _)
  obtain ⟨κ, hκ⟩ : ∃ κ : ℝ, κ = (∫ p, tent δ p) * (∫ p, tent δ p) / (∫ p, tent δ p ^ 2)
      * (a0 ^ 3 / (2 * (2 * π) ^ 3)) := ⟨_, rfl⟩
  have hκ0 : 0 < κ := by
    rw [hκ]; have := integral_tent_pos hδ; have := integral_tent_sq_pos hδ; positivity
  obtain ⟨k, hk⟩ := exists_nat_gt (|M| * (m ^ 2 + 8) / κ)
  obtain ⟨N, hN⟩ : ∃ N : ℕ, N = 2 ^ k := ⟨_, rfl⟩
  -- transverse lattice points
  obtain ⟨qq, hqq⟩ : ∃ qq : Fin N × Fin N → V3,
      qq = fun s => ((s.1 : ℕ) : ℝ) • w1 + ((s.2 : ℕ) : ℝ) • w2 := ⟨_, rfl⟩
  have hw1w1 : ⟪w1, w1⟫ = 1 := by rw [real_inner_self_eq_norm_sq, hw1]; norm_num
  have hw2w2 : ⟪w2, w2⟫ = 1 := by rw [real_inner_self_eq_norm_sq, hw2]; norm_num
  have hw21 : ⟪w2, w1⟫ = 0 := by rw [real_inner_comm]; exact hw12
  have hqe : ∀ s, ⟪qq s, e⟫ = 0 := fun s => by
    rw [hqq]; simp only [inner_add_left, real_inner_smul_left, hw1e, hw2e]; ring
  have hq1 : ∀ s, ⟪w1, qq s⟫ = ((s.1 : ℕ) : ℝ) := fun s => by
    rw [hqq]; simp only [inner_add_right, real_inner_smul_right, hw1w1, hw12]; ring
  have hq2 : ∀ s, ⟪w2, qq s⟫ = ((s.2 : ℕ) : ℝ) := fun s => by
    rw [hqq]; simp only [inner_add_right, real_inner_smul_right, hw2w2, hw21]; ring
  have hqn : ∀ s, ‖qq s‖ ^ 2 = ((s.1 : ℕ) : ℝ) ^ 2 + ((s.2 : ℕ) : ℝ) ^ 2 := fun s => by
    rw [← real_inner_self_eq_norm_sq]
    conv_lhs => rw [hqq]
    simp only [inner_add_left, inner_add_right, real_inner_smul_left, real_inner_smul_right,
      hw1w1, hw2w2, hw12, hw21]
    ring
  have hpair := fun s => pair_tan F m hm he c0 hF ha0 hδ hrH h2a0 hδr ha0m hδ1 hδ2 (qq s) (hqe s)
  choose v hv using hpair
  obtain ⟨φ, hφ⟩ : ∃ φ : Fin N × Fin N → V3 → ℂ,
      φ = fun s => orb δ ![cA m e (qq s) a0, cB m e (qq s) a0] (v s) := ⟨_, rfl⟩
  have hφN : ∀ s, 0 < ∫ p, ‖φ s p‖ ^ 2 := fun s => by rw [hφ]; exact (hv s).1
  have hφM : ∀ s, (omean F m e (φ s)).re
      ≤ -(κ / (m ^ 2 + ‖qq s‖ ^ 2)) * ∫ p, ‖φ s p‖ ^ 2 := fun s => by
    have h := (hv s).2
    rw [hφ]
    convert h using 3
    rw [hκ]; ring
  obtain ⟨tt, htt⟩ : ∃ tt : Fin N × Fin N → ℝ, tt = fun s => 1 / √(∫ p, ‖φ s p‖ ^ 2) := ⟨_, rfl⟩
  have htt2 : ∀ s, tt s ^ 2 = 1 / ∫ p, ‖φ s p‖ ^ 2 := fun s => by
    rw [htt]; simp only; rw [div_pow, Real.sq_sqrt (hφN s).le, one_pow]
  obtain ⟨ψ, hψ⟩ : ∃ ψ : Fin N × Fin N → V3 → ℂ, ψ = fun s p => (tt s : ℂ) * φ s p := ⟨_, rfl⟩
  -- supports
  have hcent : ∀ s (i : Fin 2), ⟪w1, (![cA m e (qq s) a0, cB m e (qq s) a0] : Fin 2 → V3) i⟫
      = ((s.1 : ℕ) : ℝ) ∧ ⟪w2, (![cA m e (qq s) a0, cB m e (qq s) a0] : Fin 2 → V3) i⟫
      = ((s.2 : ℕ) : ℝ) := by
    intro s i
    fin_cases i
    · simp only [Fin.zero_eta, Fin.isValue, Matrix.cons_val_zero, cA]
      rw [inner_perp_lc hw1e, inner_perp_lc hw2e, hq1, hq2]; exact ⟨rfl, rfl⟩
    · simp only [Fin.mk_one, Fin.isValue, Matrix.cons_val_one, Matrix.cons_val_fin_one, cB]
      rw [inner_perp_lc hw1e, inner_perp_lc hw2e, hq1, hq2]; exact ⟨rfl, rfl⟩
  have hdisj : ∀ s t p, s ≠ t → φ s p = 0 ∨ φ t p = 0 := by
    intro s t p hst
    by_contra hc
    rw [not_or] at hc
    obtain ⟨hs, ht⟩ := hc
    rw [hφ] at hs ht
    obtain ⟨i, hi⟩ : ∃ i : Fin 2, ‖p - (![cA m e (qq s) a0, cB m e (qq s) a0] : Fin 2 → V3) i‖ < δ := by
      rcases orb_ne_zero hs with h | h
      · exact ⟨0, h⟩
      · exact ⟨1, h⟩
    obtain ⟨j, hj⟩ : ∃ j : Fin 2, ‖p - (![cA m e (qq t) a0, cB m e (qq t) a0] : Fin 2 → V3) j‖ < δ := by
      rcases orb_ne_zero ht with h | h
      · exact ⟨0, h⟩
      · exact ⟨1, h⟩
    obtain ⟨hs1, hs2⟩ := hcent s i
    obtain ⟨ht1, ht2⟩ := hcent t j
    by_cases h1 : (s.1 : ℕ) = (t.1 : ℕ)
    · have h2 : (s.2 : ℕ) ≠ (t.2 : ℕ) := by
        intro h2; exact hst (Prod.ext (Fin.ext h1) (Fin.ext h2))
      refine far_apart hw2 ?_ hδq hi hj
      rw [inner_sub_right, hs2, ht2]; exact nat_sep h2
    · refine far_apart hw1 ?_ hδq hi hj
      rw [inner_sub_right, hs1, ht1]; exact nat_sep h1
  refine ⟨Fin N × Fin N, inferInstance, inferInstance, ψ, ?_, ?_, ?_⟩
  · intro s
    rw [hψ, hφ]
    exact ⟨continuous_const.mul (continuous_orb _ _ _), (hasCompactSupport_orb _ _ _).mul_left⟩
  · intro s t
    split_ifs with hst
    · subst hst
      have hpt : ∀ p, conj (ψ s p) * ψ s p = ((‖ψ s p‖ ^ 2 : ℝ) : ℂ) := fun p => by
        rw [Complex.conj_mul']; push_cast; ring
      rw [show (fun p => conj (ψ s p) * ψ s p) = fun p => ((‖ψ s p‖ ^ 2 : ℝ) : ℂ) from
        funext hpt, integral_complex_ofReal]
      have : ∫ p, ‖ψ s p‖ ^ 2 = 1 := by
        rw [hψ]; simp only
        rw [norm_sq_smul_integral, htt2, one_div_mul_cancel (hφN s).ne']
      rw [this]; norm_num
    · have hpt : ∀ p, conj (ψ s p) * ψ t p = 0 := fun p => by
        rw [hψ]; simp only
        rcases hdisj s t p hst with h | h <;> simp [h]
      simp [hpt]
  -- the CAR state
  obtain ⟨X, h1, h2, S, ρ, hq, hmean⟩ := FNE.CAR.CARSystem.spectator_sector
    (Amat F m e (Sum.elim Empty.elim ψ))
    (Amat F m e (Sum.elim Empty.elim Empty.elim : Empty ⊕ Empty → V3 → ℂ))
    (Bmat F m e (Sum.elim Empty.elim ψ) (Sum.elim Empty.elim Empty.elim : Empty ⊕ Empty → V3 → ℂ))
    (by ext i; exact i.elim) (by ext i; exact i.elim) (by ext i; exact i.elim)
  refine ⟨X, h1, h2, S, ρ, by simpa using hq, ?_⟩
  rw [hmean]
  have e0 : (Amat F m e (Sum.elim Empty.elim ψ)).toBlocks₁₁.trace = 0 :=
    Matrix.trace_eq_zero_of_isEmpty _
  have e1 : ((FNE.CAR.CARSystem.Sblock (Amat F m e (Sum.elim Empty.elim ψ)).toBlocks₁₁
      (Amat F m e (Sum.elim Empty.elim ψ)).toBlocks₁₁
      (Bmat F m e (Sum.elim Empty.elim ψ)
        (Sum.elim Empty.elim Empty.elim : Empty ⊕ Empty → V3 → ℂ)).toBlocks₁₁)⁻).trace = 0 :=
    Matrix.trace_eq_zero_of_isEmpty _
  have e2 : ∑ s : Fin N × Fin N, Amat F m e (Sum.elim Empty.elim ψ) (.inr s) (.inr s)
      = ∑ s, omean F m e (ψ s) := by
    simp [Amat, omean]
  have e3 : ∑ s : Empty, Amat F m e (Sum.elim Empty.elim Empty.elim : Empty ⊕ Empty → V3 → ℂ)
      (.inr s) (.inr s) = 0 := Fintype.sum_empty _
  rw [e0, e1, e2, e3, zero_sub, neg_zero, zero_add, add_zero, Complex.re_sum]
  have hone : ∀ s, (omean F m e (ψ s)).re ≤ -(κ / (m ^ 2 + ‖qq s‖ ^ 2)) := fun s => by
    have : ψ s = fun p => (tt s : ℂ) * φ s p := by rw [hψ]
    rw [this, omean_smul, Complex.re_ofReal_mul, htt2]
    calc 1 / (∫ p, ‖φ s p‖ ^ 2) * (omean F m e (φ s)).re
        ≤ 1 / (∫ p, ‖φ s p‖ ^ 2) * (-(κ / (m ^ 2 + ‖qq s‖ ^ 2)) * ∫ p, ‖φ s p‖ ^ 2) :=
          mul_le_mul_of_nonneg_left (hφM s) (by have := hφN s; positivity)
      _ = _ := by have := (hφN s).ne'; field_simp
  have hsum : ∑ s : Fin N × Fin N, κ / (m ^ 2 + ‖qq s‖ ^ 2)
      = κ * ∑ i ∈ Finset.range N, ∑ j ∈ Finset.range N, 1 / (m ^ 2 + (i : ℝ) ^ 2 + (j : ℝ) ^ 2) := by
    rw [← sum_fin_prod N (fun i j => 1 / (m ^ 2 + (i : ℝ) ^ 2 + (j : ℝ) ^ 2)), Finset.mul_sum]
    refine Finset.sum_congr rfl fun s _ => ?_
    rw [hqn s]; ring
  have hlat := lattice_sum hm k
  rw [← hN] at hlat
  have hkκ : |M| < κ * ((k : ℝ) / (m ^ 2 + 8)) := by
    rw [div_lt_iff₀ hκ0] at hk
    rw [mul_div_assoc', lt_div_iff₀ (by positivity)]
    linarith
  calc ∑ s, (omean F m e (ψ s)).re ≤ ∑ s : Fin N × Fin N, -(κ / (m ^ 2 + ‖qq s‖ ^ 2)) :=
        Finset.sum_le_sum fun s _ => hone s
    _ = -(κ * ∑ i ∈ Finset.range N, ∑ j ∈ Finset.range N,
          1 / (m ^ 2 + (i : ℝ) ^ 2 + (j : ℝ) ^ 2)) := by rw [Finset.sum_neg_distrib, hsum]
    _ ≤ -(κ * ((k : ℝ) / (m ^ 2 + 8))) := by
        rw [neg_le_neg_iff]; exact mul_le_mul_of_nonneg_left hlat hκ0.le
    _ ≤ -M := by linarith [le_abs_self M]

end TanMain

end FNE.PaperIIKernel
