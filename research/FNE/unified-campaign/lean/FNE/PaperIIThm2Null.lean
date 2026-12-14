/-
# Paper II (draft 2.5), Theorem 2: null plane, direction not tangent, zero normal width

Let F be a spacetime probability measure carried by a null hyperplane x⁰ = ⟪e, x⟫ + c (e a unit
spatial vector), and let the null direction k = (1, n) not be tangent to it: ⟪n, e⟫ ≠ 1. Then the
one-particle quadratic form of kernel (1) is unbounded below on continuous compactly supported
orbitals (`thm2_null_oblique`), and charge-one CAR states have arbitrarily negative stress mean
(`thm2_null_state`).

Construction (the paper's null-plane paragraph, made explicit). In light-cone momenta
a = (E - p·e)/2, b = (E + p·e)/2 with transverse part Q w (w ⟂ e, n) one has 4ab = m² + Q², E = a + b,
λ = (1 + ⟪n,e⟫) a + (1 - ⟪n,e⟫) b. Take centres with a = a₀, 2a₀ and common Q. F̂ only sees the
difference 2a₀ e (the b-difference is dual to the null coordinate), so |F̂| is close to 1 for small
a₀, while λ₁ - λ₂ ≈ (1 - ⟪n,e⟫) b₁ / 2 stays a fixed fraction of λ₁ + λ₂. The determinant identity
4λ₁λ₂ - (λ₁+λ₂)²|F̂|² = -(λ₁-λ₂)² + (1-|F̂|²)(λ₁+λ₂)² then gives a negative 2×2 centre matrix whose
deficit per unit norm grows linearly in b₁ (the paper's Q → ∞).
-/
import FNE.PaperIIThm2Timelike

open MeasureTheory Filter Topology Real ComplexConjugate
open scoped InnerProductSpace RealInnerProductSpace

noncomputable section

set_option linter.unusedSectionVars false

namespace FNE.PaperIIKernel

variable (F : Measure (ℝ × V3)) [IsProbabilityMeasure F] (m : ℝ) (n : V3)

/-- F̂ of a measure carried by a null hyperplane x⁰ = ⟪e, x⟫ + c only sees D.2 - D.1 e. -/
lemma Fhat_null (e : V3) (c : ℝ) (hF : ∀ᵐ x ∂F, x.1 = ⟪e, x.2⟫ + c) (D : ℝ × V3) :
    Fhat F D = Complex.exp (((D.1 * c : ℝ) : ℂ) * Complex.I) * Fhat F (0, D.2 - D.1 • e) := by
  unfold Fhat
  rw [← integral_const_mul]
  refine integral_congr_ae ?_
  filter_upwards [hF] with x hx
  rw [← Complex.exp_add]
  congr 1
  simp only [zero_mul, zero_sub, inner_sub_left, real_inner_smul_left, hx]
  push_cast
  ring

lemma norm_Fhat_null_ge (e : V3) (c : ℝ) (hF : ∀ᵐ x ∂F, x.1 = ⟪e, x.2⟫ + c) (D : ℝ × V3) :
    1 - Hmod F (0, D.2 - D.1 • e) ≤ ‖Fhat F D‖ := by
  rw [Fhat_null F e c hF D, norm_mul, Complex.norm_exp_ofReal_mul_I, one_mul]
  have h := norm_Fhat_sub_le F (0, D.2 - D.1 • e) 0
  rw [sub_zero, Fhat_zero] at h
  have h2 := norm_sub_norm_le (Fhat F (0, D.2 - D.1 • e)) 1
  have h3 : ‖Fhat F (0, D.2 - D.1 • e)‖ ≥ 1 - ‖Fhat F (0, D.2 - D.1 • e) - 1‖ := by
    have := norm_sub_norm_le (1 : ℂ) (Fhat F (0, D.2 - D.1 • e))
    rw [norm_one, norm_sub_rev] at this; linarith
  linarith

/-- Light-cone centres: p = Q w + (β - α) e with 4αβ = m² + Q² has E = α + β. -/
lemma En_lightcone {e w : V3} (he : ‖e‖ = 1) (hw : ‖w‖ = 1) (hwe : ⟪w, e⟫ = 0) {Q α β : ℝ}
    (hα : 0 < α) (hβ : 0 < β) (hQ : 4 * α * β = m ^ 2 + Q ^ 2) :
    En m (Q • w + (β - α) • e) = α + β := by
  unfold En
  have hn : ‖Q • w + (β - α) • e‖ ^ 2 = Q ^ 2 + (β - α) ^ 2 := by
    rw [norm_add_sq_real, norm_smul, norm_smul, real_inner_smul_left, real_inner_smul_right, hwe,
      hw, he, Real.norm_eq_abs, Real.norm_eq_abs, mul_pow, mul_pow, sq_abs, sq_abs]
    ring
  rw [hn, show m ^ 2 + (Q ^ 2 + (β - α) ^ 2) = (α + β) ^ 2 by nlinarith,
    Real.sqrt_sq (by linarith)]

lemma lam_lightcone {e w : V3} (he : ‖e‖ = 1) (hw : ‖w‖ = 1) (hwe : ⟪w, e⟫ = 0)
    (hnw : ⟪n, w⟫ = 0) {Q α β : ℝ} (hα : 0 < α) (hβ : 0 < β) (hQ : 4 * α * β = m ^ 2 + Q ^ 2) :
    lam m n (Q • w + (β - α) • e) = (1 + ⟪n, e⟫) * α + (1 - ⟪n, e⟫) * β := by
  unfold lam
  rw [En_lightcone m he hw hwe hα hβ hQ, inner_add_right, real_inner_smul_right,
    real_inner_smul_right, hnw]
  ring

/-- Generic two-centre conclusion: a positive corner, a centre form ≤ -X and a box error ≤ X/2 give
an orbital with mean ≤ -M‖φ‖². -/
lemma two_centre (hm : 0 < m) {δ ε X a d : ℝ} {b : ℂ} (hδ : 0 < δ) (c1 c2 : V3)
    (h11 : Aker F m n c1 c1 = (a : ℂ)) (h22 : Aker F m n c2 c2 = (d : ℂ))
    (h12 : Aker F m n c1 c2 = b) (h21 : Aker F m n c2 c1 = conj b) (ha : 0 < a)
    (hX0 : 0 < X) (hX : a * (a * d - Complex.normSq b) ≤ -X)
    (hb : ∀ i j p q, ‖p - ![c1, c2] i‖ < δ → ‖q - ![c1, c2] j‖ < δ →
      ‖Aker F m n p q - Aker F m n (![c1, c2] i) (![c1, c2] j)‖ ≤ ε)
    (hsep : 2 * δ ≤ ‖c1 - c2‖) (hε : ε * (‖b‖ + a) ^ 2 ≤ X / 2) (M : ℝ)
    (hM : |M| * ((Complex.normSq b + a ^ 2) * ∫ p, tent δ p ^ 2)
      ≤ ((∫ p, tent δ p) * ∫ p, tent δ p) * (X / 2)) :
    ∃ φ : V3 → ℂ, Continuous φ ∧ HasCompactSupport φ ∧ 0 < ∫ p, ‖φ p‖ ^ 2 ∧
      (omean F m n φ).re ≤ -M * ∫ p, ‖φ p‖ ^ 2 := by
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
  refine assemble F m n hm hδ ![c1, c2] ![-b, (a : ℂ)] hb hsep
    (by rw [hS, hform]; exact hX) (by rw [hsumv]; exact hε) ?_ M ?_
  · rw [hv0, hv1]; exact add_pos_of_nonneg_of_pos (Complex.normSq_nonneg b) (pow_pos ha 2)
  · rw [hv0, hv1]; exact hM

section NullNum

lemma num_null_basic {s u δ : ℝ} (hs0 : 0 < s) (hs2 : s ≤ 2) (hδ : 0 < δ) (hu : 8 * δ / s ≤ u) :
    s * u ≤ (2 - s) * δ + s * u ∧ (2 - s) * δ + s * u ≤ 5 * (s * u) / 4 ∧
    s * u / 2 ≤ (2 - s) * (2 * δ) + s * (u / 2) ∧ (2 - s) * (2 * δ) + s * (u / 2) ≤ s * u ∧
    u ≤ δ + u ∧ δ + u ≤ 5 * u / 4 ∧ u / 2 ≤ 2 * δ + u / 2 ∧ 2 * δ + u / 2 ≤ u ∧
    s * u / 4 ≤ ((2 - s) * δ + s * u) - ((2 - s) * (2 * δ) + s * (u / 2)) ∧ 0 < u := by
  have h8 : 8 * δ ≤ s * u := by rwa [div_le_iff₀ hs0, mul_comm u] at hu
  have hu0 : 0 < u := by nlinarith
  have hδu : δ ≤ u / 4 := by nlinarith
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, hu0⟩ <;> nlinarith

lemma num_null_X {s u η C L1 L2 E1 E2 G : ℝ} (hs0 : 0 < s) (hC : 0 < C) (hu : 0 < u)
    (hL1 : s * u ≤ L1) (hL1' : L1 ≤ 5 * (s * u) / 4) (hL2 : s * u / 2 ≤ L2)
    (hL2' : L2 ≤ s * u) (hE1 : u ≤ E1) (hE1' : E1 ≤ 5 * u / 4) (hE2 : u / 2 ≤ E2)
    (hE2' : E2 ≤ u) (hdL : s * u / 4 ≤ L1 - L2) (hη : η ≤ 1 / 384) (hη0 : 0 ≤ η)
    (hG1 : 1 - η ≤ G) (hG : G ≤ 1) :
    2 * L1 ^ 2 / (E1 * C) * (2 * L1 ^ 2 / (E1 * C) * (2 * L2 ^ 2 / (E2 * C))
      - (L1 + L2) ^ 2 * (L1 / E1 * (L2 / E2)) / C ^ 2 * G ^ 2) ≤ -(s ^ 6 * u ^ 3 / (50 * C ^ 3)) := by
  have hE1p : 0 < E1 := by linarith
  have hE2p : 0 < E2 := by linarith
  have hsu : 0 < s * u := mul_pos hs0 hu
  set x := L1 / E1 with hx
  set y := L2 / E2 with hy
  have hx0 : 4 * s / 5 ≤ x := by rw [hx, le_div_iff₀ hE1p]; nlinarith
  have hy0 : s / 2 ≤ y := by rw [hy, le_div_iff₀ hE2p]; nlinarith
  set B := 4 * L1 * L2 - (L1 + L2) ^ 2 * G ^ 2 with hB
  have hG0 : 0 ≤ G := by linarith
  have hG2 : 1 - 2 * η ≤ G ^ 2 := by nlinarith
  have hsum : L1 + L2 ≤ 9 * (s * u) / 4 := by linarith
  have hsum0 : 0 ≤ L1 + L2 := by linarith
  have hsq : (L1 + L2) ^ 2 ≤ 6 * (s * u) ^ 2 := by nlinarith
  have hdsq : (s * u / 4) ^ 2 ≤ (L1 - L2) ^ 2 := pow_le_pow_left₀ (by positivity) hdL 2
  have hBle : B ≤ -((s * u) ^ 2 / 32) := by
    have e : B = -(L1 - L2) ^ 2 + (1 - G ^ 2) * (L1 + L2) ^ 2 := by rw [hB]; ring
    have h1 : (1 - G ^ 2) * (L1 + L2) ^ 2 ≤ (2 * η) * (6 * (s * u) ^ 2) :=
      mul_le_mul (by linarith) hsq (sq_nonneg _) (by linarith)
    rw [e]; nlinarith
  have e : 2 * L1 ^ 2 / (E1 * C) * (2 * L1 ^ 2 / (E1 * C) * (2 * L2 ^ 2 / (E2 * C))
      - (L1 + L2) ^ 2 * (L1 / E1 * (L2 / E2)) / C ^ 2 * G ^ 2)
      = (2 * L1 * x / C) * ((x * y / C ^ 2) * B) := by
    rw [hx, hy, hB]; field_simp; ring
  rw [e]
  have hP : 8 * s ^ 2 * u / (5 * C) ≤ 2 * L1 * x / C := by
    rw [div_le_div_iff₀ (by positivity) hC]
    have : s * u * (4 * s / 5) ≤ L1 * x := mul_le_mul hL1 hx0 (by positivity) (by linarith)
    nlinarith
  have hQ : 2 * s ^ 2 / (5 * C ^ 2) ≤ x * y / C ^ 2 := by
    rw [div_le_div_iff₀ (by positivity) (by positivity)]
    have : (4 * s / 5) * (s / 2) ≤ x * y := mul_le_mul hx0 hy0 (by positivity) (by linarith)
    nlinarith [sq_nonneg C]
  have hBn : B < 0 := by have : 0 < (s * u) ^ 2 / 32 := by positivity
                         linarith
  have h1 : (x * y / C ^ 2) * B ≤ (2 * s ^ 2 / (5 * C ^ 2)) * (-((s * u) ^ 2 / 32)) := by
    calc (x * y / C ^ 2) * B ≤ (2 * s ^ 2 / (5 * C ^ 2)) * B :=
          mul_le_mul_of_nonpos_right hQ hBn.le
      _ ≤ (2 * s ^ 2 / (5 * C ^ 2)) * (-((s * u) ^ 2 / 32)) :=
          mul_le_mul_of_nonneg_left hBle (by positivity)
  have hneg : (2 * s ^ 2 / (5 * C ^ 2)) * (-((s * u) ^ 2 / 32)) ≤ 0 := by
    have : 0 ≤ (2 * s ^ 2 / (5 * C ^ 2)) * ((s * u) ^ 2 / 32) := by positivity
    linarith
  calc (2 * L1 * x / C) * ((x * y / C ^ 2) * B)
      ≤ (2 * L1 * x / C) * ((2 * s ^ 2 / (5 * C ^ 2)) * (-((s * u) ^ 2 / 32))) :=
        mul_le_mul_of_nonneg_left h1 (by
          have : 0 < 8 * s ^ 2 * u / (5 * C) := by positivity
          linarith)
    _ ≤ (8 * s ^ 2 * u / (5 * C)) * ((2 * s ^ 2 / (5 * C ^ 2)) * (-((s * u) ^ 2 / 32))) :=
        mul_le_mul_of_nonpos_right hP hneg
    _ = -(s ^ 6 * u ^ 3 / (50 * C ^ 3)) := by field_simp; ring

lemma num_null_box {s u δ η Li Lj Ei Ej Hh : ℝ} (hs0 : 0 < s) (hu : 0 < u) (hδ : 0 ≤ δ)
    (hLi0 : 0 ≤ Li) (hLj0 : 0 ≤ Lj) (hL : Li + Lj ≤ 5 * (s * u) / 2) (hEi : u / 2 ≤ Ei)
    (hEj : u / 2 ≤ Ej) (hH0 : 0 ≤ Hh) (hH : Hh ≤ η) :
    8 * δ + (Li + Lj) * (4 * δ * (1 / Ei + 1 / Ej) / (s / 2) + 2 * Hh)
      ≤ 88 * δ + 5 * (s * u) * η := by
  have hEi0 : 0 < Ei := by linarith
  have hEj0 : 0 < Ej := by linarith
  have h1 : 1 / Ei ≤ 2 / u := by rw [div_le_div_iff₀ hEi0 hu]; linarith
  have h2 : 1 / Ej ≤ 2 / u := by rw [div_le_div_iff₀ hEj0 hu]; linarith
  have h3 : 4 * δ * (1 / Ei + 1 / Ej) / (s / 2) ≤ 32 * δ / (s * u) := by
    have : 4 * δ * (1 / Ei + 1 / Ej) ≤ 4 * δ * (4 / u) := by
      apply mul_le_mul_of_nonneg_left _ (by linarith)
      have : 2 / u + 2 / u = 4 / u := by ring
      linarith
    calc 4 * δ * (1 / Ei + 1 / Ej) / (s / 2) ≤ 4 * δ * (4 / u) / (s / 2) :=
          div_le_div_of_nonneg_right this (by linarith)
      _ = 32 * δ / (s * u) := by field_simp; ring
  have hL0 : 0 ≤ Li + Lj := by linarith
  have hA : (Li + Lj) * (4 * δ * (1 / Ei + 1 / Ej) / (s / 2)) ≤ 80 * δ := by
    calc (Li + Lj) * (4 * δ * (1 / Ei + 1 / Ej) / (s / 2)) ≤ (Li + Lj) * (32 * δ / (s * u)) :=
          mul_le_mul_of_nonneg_left h3 hL0
      _ ≤ (5 * (s * u) / 2) * (32 * δ / (s * u)) :=
          mul_le_mul_of_nonneg_right hL (by positivity)
      _ = 80 * δ := by field_simp; ring
  have hB : (Li + Lj) * (2 * Hh) ≤ 5 * (s * u) * η := by
    calc (Li + Lj) * (2 * Hh) ≤ (5 * (s * u) / 2) * (2 * Hh) :=
          mul_le_mul_of_nonneg_right hL (by linarith)
      _ ≤ (5 * (s * u) / 2) * (2 * η) := mul_le_mul_of_nonneg_left (by linarith) (by positivity)
      _ = 5 * (s * u) * η := by ring
  nlinarith

lemma num_null_eps {s u δ C nb a : ℝ} (hs0 : 0 < s) (hs2 : s ≤ 2) (hu : 0 < u) (hδ : 0 ≤ δ)
    (hC : 0 < C) (hnb0 : 0 ≤ nb) (hnb : nb ≤ 5 * (s * u) / C) (ha0 : 0 ≤ a) (ha : a ≤ 7 * (s * u) / C)
    (hu2 : 2534400 * δ / s ^ 4 ≤ u) :
    (88 * δ + 5 * (s * u) * (s ^ 3 / 144000)) / C * (nb + a) ^ 2 ≤ s ^ 6 * u ^ 3 / (50 * C ^ 3) / 2 := by
  have hsum : nb + a ≤ 12 * (s * u) / C := by
    have : 5 * (s * u) / C + 7 * (s * u) / C = 12 * (s * u) / C := by ring
    linarith
  have hs2' : (nb + a) ^ 2 ≤ (12 * (s * u) / C) ^ 2 := pow_le_pow_left₀ (by positivity) hsum 2
  have hδu : 2534400 * δ ≤ s ^ 4 * u := by rwa [div_le_iff₀ (by positivity), mul_comm u] at hu2
  have hnum : (88 * δ + 5 * (s * u) * (s ^ 3 / 144000)) * (144 * (s * u) ^ 2)
      ≤ s ^ 6 * u ^ 3 / 100 := by
    have hsu2 : 0 ≤ s ^ 2 * u ^ 2 := by positivity
    nlinarith [mul_le_mul_of_nonneg_right hδu hsu2]
  calc (88 * δ + 5 * (s * u) * (s ^ 3 / 144000)) / C * (nb + a) ^ 2
      ≤ (88 * δ + 5 * (s * u) * (s ^ 3 / 144000)) / C * (12 * (s * u) / C) ^ 2 :=
        mul_le_mul_of_nonneg_left hs2' (by positivity)
    _ = (88 * δ + 5 * (s * u) * (s ^ 3 / 144000)) * (144 * (s * u) ^ 2) / C ^ 3 := by
        field_simp; ring
    _ ≤ s ^ 6 * u ^ 3 / 100 / C ^ 3 := div_le_div_of_nonneg_right hnum (by positivity)
    _ = s ^ 6 * u ^ 3 / (50 * C ^ 3) / 2 := by field_simp; ring

lemma num_null_M {s u C I J nb2 a M : ℝ} (hs0 : 0 < s) (hs2 : s ≤ 2) (hu : 0 < u) (hC : 0 < C)
    (hI : 0 < I) (hJ : 0 < J) (hnb : nb2 ≤ 25 * (s * u) ^ 2 / C ^ 2) (ha0 : 0 ≤ a)
    (ha : a ≤ 7 * (s * u) / C) (hu3 : 7400 * |M| * J * C / (I ^ 2 * s ^ 4) ≤ u) :
    |M| * ((nb2 + a ^ 2) * J) ≤ (I * I) * (s ^ 6 * u ^ 3 / (50 * C ^ 3) / 2) := by
  have ha2 : a ^ 2 ≤ (7 * (s * u) / C) ^ 2 := pow_le_pow_left₀ ha0 ha 2
  have hN : nb2 + a ^ 2 ≤ 74 * (s * u) ^ 2 / C ^ 2 := by
    have : (7 * (s * u) / C) ^ 2 = 49 * (s * u) ^ 2 / C ^ 2 := by ring
    have : 25 * (s * u) ^ 2 / C ^ 2 + 49 * (s * u) ^ 2 / C ^ 2 = 74 * (s * u) ^ 2 / C ^ 2 := by ring
    linarith
  have hB : 7400 * |M| * J * C ≤ u * (I ^ 2 * s ^ 4) := by
    rwa [div_le_iff₀ (by positivity)] at hu3
  have hM0 := abs_nonneg M
  calc |M| * ((nb2 + a ^ 2) * J) ≤ |M| * (74 * (s * u) ^ 2 / C ^ 2 * J) :=
        mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_right hN hJ.le) hM0
    _ = (7400 * |M| * J * C) * (s ^ 2 * u ^ 2) / (100 * C ^ 3) := by field_simp; ring
    _ ≤ (u * (I ^ 2 * s ^ 4)) * (s ^ 2 * u ^ 2) / (100 * C ^ 3) := by gcongr
    _ = (I * I) * (s ^ 6 * u ^ 3 / (50 * C ^ 3) / 2) := by field_simp; ring

end NullNum

/-- Final estimate for the null-plane case, with plain variables. -/
lemma final_null (hm : 0 < m) (hn1 : ‖n‖ ≤ 1) (c1 c2 : V3) {s u δ r M : ℝ}
    (hs0 : 0 < s) (hs2 : s ≤ 2) (hδ : 0 < δ)
    (hrH : ∀ D : ℝ × V3, ‖D‖ < r → Hmod F D < s ^ 3 / 144000) (hδr : 2 * δ < r)
    (hu1 : 8 * δ / s ≤ u) (hu2 : 2534400 * δ / s ^ 4 ≤ u)
    (hu3 : 7400 * |M| * (∫ p, tent δ p ^ 2) * (2 * (2 * π) ^ 3) / ((∫ p, tent δ p) ^ 2 * s ^ 4) ≤ u)
    (hsep : 2 * δ ≤ ‖c1 - c2‖)
    (hE1 : En m c1 = δ + u) (hE2 : En m c2 = 2 * δ + u / 2)
    (hL1 : lam m n c1 = (2 - s) * δ + s * u) (hL2 : lam m n c2 = (2 - s) * (2 * δ) + s * (u / 2))
    (hG : 1 - s ^ 3 / 144000 ≤ ‖Fhat F (P4 m c1 - P4 m c2)‖) :
    ∃ φ : V3 → ℂ, Continuous φ ∧ HasCompactSupport φ ∧ 0 < ∫ p, ‖φ p‖ ^ 2 ∧
      (omean F m n φ).re ≤ -M * ∫ p, ‖φ p‖ ^ 2 := by
  obtain ⟨C, hC⟩ : ∃ C : ℝ, C = 2 * (2 * π) ^ 3 := ⟨_, rfl⟩
  have hCp : 0 < C := by rw [hC]; positivity
  obtain ⟨I, hI⟩ : ∃ I : ℝ, I = ∫ p, tent δ p := ⟨_, rfl⟩
  obtain ⟨J, hJ⟩ : ∃ J : ℝ, J = ∫ p, tent δ p ^ 2 := ⟨_, rfl⟩
  rw [← hC, ← hI, ← hJ] at hu3
  have hIp : 0 < I := hI ▸ integral_tent_pos hδ
  have hJp : 0 < J := hJ ▸ integral_tent_sq_pos hδ
  obtain ⟨hL1a, hL1b, hL2a, hL2b, hE1a, hE1b, hE2a, hE2b, hdL, hu0⟩ :=
    num_null_basic hs0 hs2 hδ hu1
  rw [← hL1] at hL1a hL1b hdL
  rw [← hL2] at hL2a hL2b hdL
  rw [← hE1] at hE1a hE1b
  rw [← hE2] at hE2a hE2b
  obtain ⟨L1, hL1d⟩ : ∃ L, lam m n c1 = L := ⟨_, rfl⟩
  obtain ⟨L2, hL2d⟩ : ∃ L, lam m n c2 = L := ⟨_, rfl⟩
  obtain ⟨E1, hE1d⟩ : ∃ E, En m c1 = E := ⟨_, rfl⟩
  obtain ⟨E2, hE2d⟩ : ∃ E, En m c2 = E := ⟨_, rfl⟩
  rw [hL1d] at hL1a hL1b hdL
  rw [hL2d] at hL2a hL2b hdL
  rw [hE1d] at hE1a hE1b
  rw [hE2d] at hE2a hE2b
  have hsu : 0 < s * u := mul_pos hs0 hu0
  have hη : s ^ 3 / 144000 ≤ 1 / 384 := by
    have : s ^ 3 ≤ 2 ^ 3 := pow_le_pow_left₀ hs0.le hs2 3
    linarith
  have hη0 : 0 ≤ s ^ 3 / 144000 := by positivity
  -- centre matrix
  obtain ⟨a, hadef⟩ : ∃ a : ℝ, a = 2 * L1 ^ 2 / (E1 * C) := ⟨_, rfl⟩
  obtain ⟨d, hddef⟩ : ∃ d : ℝ, d = 2 * L2 ^ 2 / (E2 * C) := ⟨_, rfl⟩
  have h11 : Aker F m n c1 c1 = (a : ℂ) := by
    rw [Aker_self F m n hm hn1 c1, hL1d, hE1d, ← hC, hadef]
  have h22 : Aker F m n c2 c2 = (d : ℂ) := by
    rw [Aker_self F m n hm hn1 c2, hL2d, hE2d, ← hC, hddef]
  have h21 : Aker F m n c2 c1 = conj (Aker F m n c1 c2) := Aker_swap F m n c1 c2
  obtain ⟨G, hGd⟩ : ∃ G, ‖Fhat F (P4 m c1 - P4 m c2)‖ = G := ⟨_, rfl⟩
  rw [hGd] at hG
  have hG1 : G ≤ 1 := hGd ▸ norm_Fhat_le F _
  have hnb : Complex.normSq (Aker F m n c1 c2)
      = (L1 + L2) ^ 2 * (L1 / E1 * (L2 / E2)) / C ^ 2 * G ^ 2 := by
    rw [Complex.normSq_eq_norm_sq, norm_Aker_sq F m n hm hn1, hGd, ← hC]
    simp only [xr, hL1d, hL2d, hE1d, hE2d]
  have hE1p : 0 < E1 := by linarith
  have hE2p : 0 < E2 := by linarith
  have hL1p : 0 < L1 := by linarith
  have hL2p : 0 < L2 := by linarith
  have hx1 : L1 / E1 ≤ 2 := by
    have := xr_le hm hn1 c1; simp only [xr, hL1d, hE1d] at this; exact this
  have hx2 : L2 / E2 ≤ 2 := by
    have := xr_le hm hn1 c2; simp only [xr, hL2d, hE2d] at this; exact this
  have hX := num_null_X (η := s ^ 3 / 144000) (G := G) hs0 hCp hu0 hL1a hL1b hL2a hL2b hE1a hE1b
    hE2a hE2b hdL hη hη0 hG hG1
  have ha : 0 < a := by rw [hadef]; positivity
  -- bounds on b and a
  have hnb2 : Complex.normSq (Aker F m n c1 c2) ≤ 25 * (s * u) ^ 2 / C ^ 2 := by
    rw [hnb]
    have hxy : L1 / E1 * (L2 / E2) ≤ 4 := by
      have := mul_le_mul hx1 hx2 (by positivity) (by norm_num); linarith
    have hG2 : G ^ 2 ≤ 1 := pow_le_one₀ (hGd ▸ norm_nonneg _) hG1
    have hsq : (L1 + L2) ^ 2 ≤ (9 * (s * u) / 4) ^ 2 := pow_le_pow_left₀ (by positivity) (by linarith) 2
    have h1 : (L1 + L2) ^ 2 * (L1 / E1 * (L2 / E2)) ≤ (9 * (s * u) / 4) ^ 2 * 4 :=
      mul_le_mul hsq hxy (by positivity) (by positivity)
    have h2 : (L1 + L2) ^ 2 * (L1 / E1 * (L2 / E2)) / C ^ 2 * G ^ 2
        ≤ (L1 + L2) ^ 2 * (L1 / E1 * (L2 / E2)) / C ^ 2 := by
      have : 0 ≤ (L1 + L2) ^ 2 * (L1 / E1 * (L2 / E2)) / C ^ 2 := by positivity
      exact mul_le_of_le_one_right this hG2
    have h3 : (9 * (s * u) / 4) ^ 2 * 4 ≤ 25 * (s * u) ^ 2 := by
      have e : (9 * (s * u) / 4) ^ 2 * 4 = 81 / 4 * (s * u) ^ 2 := by ring
      rw [e]; linarith [sq_nonneg (s * u)]
    exact h2.trans ((div_le_div_of_nonneg_right h1 (sq_nonneg C)).trans
      (div_le_div_of_nonneg_right h3 (sq_nonneg C)))
  have hnbn : ‖Aker F m n c1 c2‖ ≤ 5 * (s * u) / C := by
    have h1 : ‖Aker F m n c1 c2‖ ^ 2 ≤ (5 * (s * u) / C) ^ 2 := by
      rw [← Complex.normSq_eq_norm_sq]; convert hnb2 using 1; ring
    exact (pow_le_pow_iff_left₀ (norm_nonneg _) (by positivity) two_ne_zero).1 h1
  have ha7 : a ≤ 7 * (s * u) / C := by
    rw [hadef, div_le_div_iff₀ (by positivity) hCp]
    have k1 : L1 ^ 2 ≤ (5 * (s * u) / 4) ^ 2 := pow_le_pow_left₀ hL1p.le hL1b 2
    have k2 : (5 * (s * u) / 4) ^ 2 = 25 / 16 * (s * (s * u) * u) := by ring
    have k3 : s * (s * u) * u ≤ 2 * (s * u) * u :=
      mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_right hs2 hsu.le) hu0.le
    have k4 : (s * u) * u ≤ (s * u) * E1 := mul_le_mul_of_nonneg_left hE1a hsu.le
    have k5 : 2 * L1 ^ 2 ≤ 7 * (s * u) * E1 := by
      have : 0 ≤ (s * u) * u := by positivity
      linarith
    calc 2 * L1 ^ 2 * C ≤ 7 * (s * u) * E1 * C := mul_le_mul_of_nonneg_right k5 hCp.le
      _ = 7 * (s * u) * (E1 * C) := by ring
  -- box error
  have hctr : ∀ i : Fin 2, s / 2 ≤ xr m n (![c1, c2] i) ∧ u / 2 ≤ En m (![c1, c2] i) ∧
      0 ≤ lam m n (![c1, c2] i) ∧ lam m n (![c1, c2] i) ≤ 5 * (s * u) / 4 := by
    intro i; fin_cases i
    · show s / 2 ≤ xr m n c1 ∧ u / 2 ≤ En m c1 ∧ 0 ≤ lam m n c1 ∧ lam m n c1 ≤ 5 * (s * u) / 4
      simp only [xr, hL1d, hE1d]
      refine ⟨?_, by linarith, hL1p.le, hL1b⟩
      rw [le_div_iff₀ hE1p]
      have : s / 2 * E1 ≤ s / 2 * (5 * u / 4) := mul_le_mul_of_nonneg_left hE1b (by positivity)
      have : s / 2 * (5 * u / 4) = 5 / 8 * (s * u) := by ring
      linarith
    · show s / 2 ≤ xr m n c2 ∧ u / 2 ≤ En m c2 ∧ 0 ≤ lam m n c2 ∧ lam m n c2 ≤ 5 * (s * u) / 4
      simp only [xr, hL2d, hE2d]
      refine ⟨?_, hE2a, hL2p.le, by linarith⟩
      rw [le_div_iff₀ hE2p]
      have : s / 2 * E2 ≤ s / 2 * u := mul_le_mul_of_nonneg_left hE2b (by positivity)
      have : s / 2 * u = s * u / 2 := by ring
      linarith
  have hb : ∀ i j p q, ‖p - ![c1, c2] i‖ < δ → ‖q - ![c1, c2] j‖ < δ →
      ‖Aker F m n p q - Aker F m n (![c1, c2] i) (![c1, c2] j)‖
        ≤ (88 * δ + 5 * (s * u) * (s ^ 3 / 144000)) / C := by
    intro i j p q hp hq
    obtain ⟨hxi, hEi, hLi0, hLi⟩ := hctr i
    obtain ⟨hxj, hEj, hLj0, hLj⟩ := hctr j
    have h := Aker_pert F hm hn1 (by positivity : (0 : ℝ) < s / 2) p q _ _ hp.le hq.le hxi hxj
    have hD := norm_P4_diff_le (m := m) p q (![c1, c2] i) (![c1, c2] j) hp.le hq.le
    have hH : Hmod F ((P4 m p - P4 m q) - (P4 m (![c1, c2] i) - P4 m (![c1, c2] j)))
        < s ^ 3 / 144000 := hrH _ (by linarith)
    have hH0 : 0 ≤ Hmod F ((P4 m p - P4 m q) - (P4 m (![c1, c2] i) - P4 m (![c1, c2] j))) :=
      integral_nonneg fun _ => norm_nonneg _
    rw [← hC] at h
    refine h.trans (div_le_div_of_nonneg_right ?_ hCp.le)
    exact num_null_box hs0 hu0 hδ.le hLi0 hLj0 (by linarith) hEi hEj hH0 hH.le
  have hX0 : 0 < s ^ 6 * u ^ 3 / (50 * C ^ 3) := by positivity
  refine two_centre F m n hm hδ c1 c2 h11 h22 rfl h21 ha hX0 ?_ hb hsep ?_ M ?_
  · rw [hnb, hadef, hddef]; exact hX
  · exact num_null_eps hs0 hs2 hu0 hδ.le hCp (norm_nonneg _) hnbn ha.le ha7 hu2
  · rw [← hI, ← hJ]
    exact num_null_M hs0 hs2 hu0 hCp hIp hJp hnb2 ha.le ha7 hu3

/-- From a negative orbital to a charge-one CAR state: normalise φ and put one electron in it. -/
lemma state_of_orbital {M : ℝ} (φ : V3 → ℂ) (hφc : Continuous φ) (hφs : HasCompactSupport φ)
    (hN : 0 < ∫ p, ‖φ p‖ ^ 2) (hφ : (omean F m n φ).re ≤ -M * ∫ p, ‖φ p‖ ^ 2) :
    ∃ ψ : V3 → ℂ, Continuous ψ ∧ HasCompactSupport ψ ∧ ∫ p, ‖ψ p‖ ^ 2 = 1 ∧
      ∃ (X : Type) (_ : Fintype X) (_ : DecidableEq X)
        (S : FNE.CAR.CARSystem ((Empty ⊕ Unit) ⊕ (Empty ⊕ Empty)) (Matrix X X ℂ))
        (ρ : FNE.CAR.State (Matrix X X ℂ)),
        S.HasCharge ρ 1 ∧
        (ρ.ω (S.stress (Amat F m n (Sum.elim Empty.elim fun _ : Unit => ψ))
            (Amat F m n (Sum.elim Empty.elim Empty.elim : Empty ⊕ Empty → V3 → ℂ))
            (Bmat F m n (Sum.elim Empty.elim fun _ : Unit => ψ)
              (Sum.elim Empty.elim Empty.elim : Empty ⊕ Empty → V3 → ℂ)))).re ≤ -M := by
  set N := ∫ p, ‖φ p‖ ^ 2 with hNdef
  set t : ℝ := 1 / √N with ht
  have ht2 : t ^ 2 = 1 / N := by rw [ht, div_pow, Real.sq_sqrt hN.le, one_pow]
  refine ⟨fun p => (t : ℂ) * φ p, continuous_const.mul hφc, hφs.mul_left, ?_, ?_⟩
  · rw [norm_sq_smul_integral, ht2, one_div_mul_cancel hN.ne']
  obtain ⟨X, h1, h2, S, ρ, hq, hmean⟩ := FNE.CAR.CARSystem.spectator_sector
    (Amat F m n (Sum.elim Empty.elim fun _ : Unit => fun p => (t : ℂ) * φ p))
    (Amat F m n (Sum.elim Empty.elim Empty.elim : Empty ⊕ Empty → V3 → ℂ))
    (Bmat F m n (Sum.elim Empty.elim fun _ : Unit => fun p => (t : ℂ) * φ p)
      (Sum.elim Empty.elim Empty.elim : Empty ⊕ Empty → V3 → ℂ))
    (by ext i; exact i.elim) (by ext i; exact i.elim) (by ext i; exact i.elim)
  refine ⟨X, h1, h2, S, ρ, by simpa using hq, ?_⟩
  rw [hmean]
  have e0 : (Amat F m n (Sum.elim Empty.elim fun _ : Unit => fun p => (t : ℂ) * φ p)).toBlocks₁₁.trace
      = 0 := Matrix.trace_eq_zero_of_isEmpty _
  have e1 : ((FNE.CAR.CARSystem.Sblock
      (Amat F m n (Sum.elim Empty.elim fun _ : Unit => fun p => (t : ℂ) * φ p)).toBlocks₁₁
      (Amat F m n (Sum.elim Empty.elim fun _ : Unit => fun p => (t : ℂ) * φ p)).toBlocks₁₁
      (Bmat F m n (Sum.elim Empty.elim fun _ : Unit => fun p => (t : ℂ) * φ p)
        (Sum.elim Empty.elim Empty.elim : Empty ⊕ Empty → V3 → ℂ)).toBlocks₁₁)⁻).trace = 0 :=
    Matrix.trace_eq_zero_of_isEmpty _
  have e2 : ∑ s : Unit, Amat F m n (Sum.elim Empty.elim fun _ : Unit => fun p => (t : ℂ) * φ p)
      (.inr s) (.inr s) = omean F m n (fun p => (t : ℂ) * φ p) := by
    simp [Amat, omean]
  have e3 : ∑ s : Empty, Amat F m n (Sum.elim Empty.elim Empty.elim : Empty ⊕ Empty → V3 → ℂ)
      (.inr s) (.inr s) = 0 := Fintype.sum_empty _
  rw [e0, e1, e2, e3, zero_sub, neg_zero, zero_add, add_zero, omean_smul, Complex.re_ofReal_mul,
    ht2]
  calc 1 / N * (omean F m n φ).re ≤ 1 / N * (-M * N) :=
        mul_le_mul_of_nonneg_left hφ (by positivity)
    _ = -M := by field_simp

/-- **Paper II (2.5) Theorem 2, null plane, direction not tangent, zero normal width.** For a
probability measure carried by the null hyperplane x⁰ = ⟪e, x⟫ + c with ⟪n, e⟫ ≠ 1 (k not tangent),
and every M, there is a continuous compactly supported orbital φ ≠ 0 with ⟨φ, A φ⟩ ≤ -M ‖φ‖². -/
theorem thm2_null_oblique (hm : 0 < m) (hn : ‖n‖ = 1) (e : V3) (he : ‖e‖ = 1) (c : ℝ)
    (hF : ∀ᵐ x ∂F, x.1 = ⟪e, x.2⟫ + c) (hne : ⟪n, e⟫ ≠ 1) (M : ℝ) :
    ∃ φ : V3 → ℂ, Continuous φ ∧ HasCompactSupport φ ∧ 0 < ∫ p, ‖φ p‖ ^ 2 ∧
      (omean F m n φ).re ≤ -M * ∫ p, ‖φ p‖ ^ 2 := by
  have hn1 : ‖n‖ ≤ 1 := hn.le
  obtain ⟨w, hw, hwe, hnw⟩ := exists_perp e n
  have hle : ⟪n, e⟫ ≤ 1 := (real_inner_le_norm n e).trans (by rw [hn, he]; norm_num)
  have hge : -1 ≤ ⟪n, e⟫ := by
    have h := abs_real_inner_le_norm n e
    rw [hn, he, one_mul] at h
    linarith [neg_abs_le ⟪n, e⟫]
  obtain ⟨s, hs⟩ : ∃ s : ℝ, s = 1 - ⟪n, e⟫ := ⟨_, rfl⟩
  have hs0 : 0 < s := by rw [hs]; have := lt_of_le_of_ne hle hne; linarith
  have hs2 : s ≤ 2 := by rw [hs]; linarith
  have hηp : 0 < s ^ 3 / 144000 := by positivity
  obtain ⟨r, hr, hrH⟩ : ∃ r > 0, ∀ D : ℝ × V3, ‖D‖ < r → Hmod F D < s ^ 3 / 144000 := by
    obtain ⟨r, hr, h⟩ := Metric.continuous_iff.1 (continuous_Hmod F) 0 _ hηp
    refine ⟨r, hr, fun D hD => ?_⟩
    have h' := h D (by rwa [dist_zero_right])
    rw [Real.dist_eq, Hmod_zero, sub_zero] at h'
    exact (le_abs_self _).trans_lt h'
  obtain ⟨δ, hδdef⟩ : ∃ δ : ℝ, δ = min (r / 4) 1 := ⟨_, rfl⟩
  have hδ : 0 < δ := by rw [hδdef]; exact lt_min (by positivity) one_pos
  have hδr : 2 * δ < r := by have := min_le_left (r / 4) 1; rw [← hδdef] at this; linarith
  obtain ⟨u, hu⟩ : ∃ u : ℝ, u = 8 * δ / s + 2534400 * δ / s ^ 4
      + 7400 * |M| * (∫ p, tent δ p ^ 2) * (2 * (2 * π) ^ 3) / ((∫ p, tent δ p) ^ 2 * s ^ 4)
      + m ^ 2 / δ + 4 * δ + 1 := ⟨_, rfl⟩
  have t1 : 0 ≤ 8 * δ / s := by positivity
  have t2 : 0 ≤ 2534400 * δ / s ^ 4 := by positivity
  have t3 : 0 ≤ 7400 * |M| * (∫ p, tent δ p ^ 2) * (2 * (2 * π) ^ 3)
      / ((∫ p, tent δ p) ^ 2 * s ^ 4) := by
    have := (integral_tent_sq_pos hδ).le
    positivity
  have t4 : 0 ≤ m ^ 2 / δ := by positivity
  have hu1 : 8 * δ / s ≤ u := by linarith
  have hu2 : 2534400 * δ / s ^ 4 ≤ u := by linarith
  have hu3 : 7400 * |M| * (∫ p, tent δ p ^ 2) * (2 * (2 * π) ^ 3)
      / ((∫ p, tent δ p) ^ 2 * s ^ 4) ≤ u := by linarith
  have hu4 : m ^ 2 / δ ≤ u := by linarith
  have hu5 : 4 * δ ≤ u := by linarith
  have hu0 : 0 < u := by linarith
  have hum : m ^ 2 ≤ 4 * u * δ := by
    have h := mul_le_mul_of_nonneg_right hu4 hδ.le
    rw [div_mul_cancel₀ _ hδ.ne'] at h
    nlinarith
  obtain ⟨Q, hQ⟩ : ∃ Q : ℝ, Q = √(4 * u * δ - m ^ 2) := ⟨_, rfl⟩
  have hQ2 : Q ^ 2 = 4 * u * δ - m ^ 2 := by rw [hQ, Real.sq_sqrt (by linarith)]
  have hE1 : En m (Q • w + (u - δ) • e) = δ + u :=
    En_lightcone m he hw hwe hδ hu0 (by rw [hQ2]; ring)
  have hE2 : En m (Q • w + (u / 2 - 2 * δ) • e) = 2 * δ + u / 2 :=
    En_lightcone m he hw hwe (by positivity) (by positivity) (by rw [hQ2]; ring)
  have hL1 : lam m n (Q • w + (u - δ) • e) = (2 - s) * δ + s * u := by
    rw [lam_lightcone m n he hw hwe hnw hδ hu0 (by rw [hQ2]; ring), hs]; ring
  have hL2 : lam m n (Q • w + (u / 2 - 2 * δ) • e) = (2 - s) * (2 * δ) + s * (u / 2) := by
    rw [lam_lightcone m n he hw hwe hnw (by positivity) (by positivity) (by rw [hQ2]; ring), hs]
    ring
  have hdiff : (Q • w + (u - δ) • e) - (Q • w + (u / 2 - 2 * δ) • e) = (u / 2 + δ) • e := by
    rw [add_sub_add_left_eq_sub, ← sub_smul]; congr 1; ring
  have hsep : 2 * δ ≤ ‖(Q • w + (u - δ) • e) - (Q • w + (u / 2 - 2 * δ) • e)‖ := by
    rw [hdiff, norm_smul, he, mul_one, Real.norm_eq_abs, abs_of_pos (by positivity)]
    linarith
  have hG : 1 - s ^ 3 / 144000
      ≤ ‖Fhat F (P4 m (Q • w + (u - δ) • e) - P4 m (Q • w + (u / 2 - 2 * δ) • e))‖ := by
    refine le_trans ?_ (norm_Fhat_null_ge F e c hF _)
    have hW : (P4 m (Q • w + (u - δ) • e) - P4 m (Q • w + (u / 2 - 2 * δ) • e)).2
        - (P4 m (Q • w + (u - δ) • e) - P4 m (Q • w + (u / 2 - 2 * δ) • e)).1 • e
        = (2 * δ) • e := by
      simp only [P4, Prod.fst_sub, Prod.snd_sub, hE1, hE2, hdiff, ← sub_smul]
      congr 1; ring
    rw [hW]
    have hnorm : ‖((0 : ℝ), (2 * δ) • e)‖ < r := by
      rw [Prod.norm_def, norm_zero, norm_smul, he, mul_one, Real.norm_eq_abs,
        abs_of_pos (by positivity), max_eq_right (by positivity)]
      exact hδr
    linarith [hrH _ hnorm]
  exact final_null F m n hm hn1 _ _ hs0 hs2 hδ hrH hδr hu1 hu2 hu3 hsep hE1 hE2 hL1 hL2 hG

/-- **Paper II (2.5) Theorem 2, null plane, direction not tangent, as a CAR state statement.** -/
theorem thm2_null_state (hm : 0 < m) (hn : ‖n‖ = 1) (e : V3) (he : ‖e‖ = 1) (c : ℝ)
    (hF : ∀ᵐ x ∂F, x.1 = ⟪e, x.2⟫ + c) (hne : ⟪n, e⟫ ≠ 1) (M : ℝ) :
    ∃ ψ : V3 → ℂ, Continuous ψ ∧ HasCompactSupport ψ ∧ ∫ p, ‖ψ p‖ ^ 2 = 1 ∧
      ∃ (X : Type) (_ : Fintype X) (_ : DecidableEq X)
        (S : FNE.CAR.CARSystem ((Empty ⊕ Unit) ⊕ (Empty ⊕ Empty)) (Matrix X X ℂ))
        (ρ : FNE.CAR.State (Matrix X X ℂ)),
        S.HasCharge ρ 1 ∧
        (ρ.ω (S.stress (Amat F m n (Sum.elim Empty.elim fun _ : Unit => ψ))
            (Amat F m n (Sum.elim Empty.elim Empty.elim : Empty ⊕ Empty → V3 → ℂ))
            (Bmat F m n (Sum.elim Empty.elim fun _ : Unit => ψ)
              (Sum.elim Empty.elim Empty.elim : Empty ⊕ Empty → V3 → ℂ)))).re ≤ -M := by
  obtain ⟨φ, hφc, hφs, hN, hφ⟩ := thm2_null_oblique F m n hm hn e he c hF hne M
  exact state_of_orbital F m n φ hφc hφs hN hφ

end FNE.PaperIIKernel
