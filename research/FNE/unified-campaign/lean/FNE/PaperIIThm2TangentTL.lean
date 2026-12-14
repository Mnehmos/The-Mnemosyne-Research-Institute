/-
# Paper II (draft 2.5), Theorem 2: timelike plane, tangent null direction, zero normal width

Let F be a spacetime probability measure carried by a timelike plane ⟪ν, x⟫ = c (ν a unit spatial
normal) and let the null direction k = (1, n) be tangent to it, ⟪n, ν⟫ = 0. Then there are CAR states
of any finite charge, built from orthonormal continuous compactly supported orbitals, with
arbitrarily negative stress mean (`thm2_timelike_tangent_state`).

Construction. F̂ does not see the ν component of a momentum difference (it is a pure phase), and
λ = E - ⟪n, p⟫ does not depend on it either. At fixed energy E the two centres
c_t = (E - t) n + √(2tE - t² - m²) ν, t = a₀ and t = 2a₀, have E_c = E and λ = t, and differ by
a₀ n plus a ν part, so |F̂| is near one between them once a₀ is small. The centre matrix is
(a₀²/(C E)) [[2, 3√2 F̂], [3√2 F̂*, 8]], determinant (16 - 18|F̂|²) (a₀²/(CE))², negative. The deficit
per unit norm of one pair is (I²/J) a₀²/(12 C E). Pairs at energies E_j = L (j + 1) have disjoint
supports (E is 1-Lipschitz and the energies are at least L ≥ 1 apart), so a Slater determinant adds
their means, and the harmonic sum diverges (dyadic blocks each give at least 1/2).

Box errors: on a ball of radius δ, λ and E move by at most 2δ and δ (E is 1-Lipschitz), a small
fraction of λ ≥ a₀ and E ≥ 2a₀.
-/
import FNE.PaperIIThm2Tangent

open MeasureTheory Filter Topology Real ComplexConjugate
open scoped InnerProductSpace RealInnerProductSpace

noncomputable section

set_option linter.unusedSectionVars false

namespace FNE.PaperIIKernel

section TLGeo

variable (F : Measure (ℝ × V3)) [IsProbabilityMeasure F] (m : ℝ)

/-- F̂ of a measure carried by ⟪ν, x⟫ = c: a shift of the momentum along ν is a pure phase. -/
lemma Fhat_plane_shift (ν : V3) (c : ℝ) (hF : ∀ᵐ x ∂F, ⟪ν, x.2⟫ = c) (D : ℝ × V3) (s : ℝ) :
    Fhat F (D.1, D.2 + s • ν) = Complex.exp (((-(s * c)) : ℝ) * Complex.I) * Fhat F D := by
  unfold Fhat
  rw [← integral_const_mul]
  refine integral_congr_ae ?_
  filter_upwards [hF] with x hx
  rw [← Complex.exp_add]
  congr 1
  simp only [inner_add_left, real_inner_smul_left, hx]
  push_cast
  ring

lemma norm_Fhat_plane_shift (ν : V3) (c : ℝ) (hF : ∀ᵐ x ∂F, ⟪ν, x.2⟫ = c) (D : ℝ × V3) (s : ℝ) :
    ‖Fhat F (D.1, D.2 + s • ν)‖ = ‖Fhat F D‖ := by
  rw [Fhat_plane_shift F ν c hF, norm_mul, Complex.norm_exp_ofReal_mul_I, one_mul]

/-- The timelike-tangent centre at energy E with λ = t. -/
def cT (n ν : V3) (E t : ℝ) : V3 := (E - t) • n + √(2 * t * E - t ^ 2 - m ^ 2) • ν

lemma cT_props {n ν : V3} (hn : ‖n‖ = 1) (hν : ‖ν‖ = 1) (hnν : ⟪n, ν⟫ = 0) {E t : ℝ}
    (hE : 0 < E) (hs : 0 ≤ 2 * t * E - t ^ 2 - m ^ 2) :
    En m (cT m n ν E t) = E ∧ lam m n (cT m n ν E t) = t := by
  have hnn : ⟪n, n⟫ = 1 := by rw [real_inner_self_eq_norm_sq, hn]; norm_num
  have hνν : ⟪ν, ν⟫ = 1 := by rw [real_inner_self_eq_norm_sq, hν]; norm_num
  have hνn : ⟪ν, n⟫ = 0 := by rw [real_inner_comm]; exact hnν
  obtain ⟨s, hsd⟩ : ∃ s, s = √(2 * t * E - t ^ 2 - m ^ 2) := ⟨_, rfl⟩
  have hs2 : s ^ 2 = 2 * t * E - t ^ 2 - m ^ 2 := by rw [hsd, Real.sq_sqrt hs]
  have hEn : En m (cT m n ν E t) = E := by
    unfold En cT
    rw [← hsd, ← real_inner_self_eq_norm_sq]
    simp only [inner_add_left, inner_add_right, real_inner_smul_left, real_inner_smul_right,
      hnn, hνν, hnν, hνn]
    rw [show m ^ 2 + ((E - t) * ((E - t) * 1) + (E - t) * (s * 0)
        + (s * ((E - t) * 0) + s * (s * 1))) = E ^ 2 by nlinarith [hs2]]
    exact Real.sqrt_sq hE.le
  refine ⟨hEn, ?_⟩
  unfold lam
  rw [hEn]
  unfold cT
  rw [inner_add_right, real_inner_smul_right, real_inner_smul_right, hnn, hnν]
  ring

lemma cT_diff (n ν : V3) (E a0 : ℝ) :
    cT m n ν E a0 - cT m n ν E (2 * a0) = a0 • n
      + (√(2 * a0 * E - a0 ^ 2 - m ^ 2) - √(2 * (2 * a0) * E - (2 * a0) ^ 2 - m ^ 2)) • ν := by
  unfold cT
  rw [sub_smul, sub_smul, sub_smul]
  module

/-- On a ball of radius δ, λ moves by at most 2δ and E by at most δ. -/
lemma box_simple {n : V3} (hn : ‖n‖ ≤ 1) {c p : V3} {δ : ℝ} (hp : ‖p - c‖ < δ) :
    |lam m n p - lam m n c| ≤ 2 * δ ∧ |En m p - En m c| ≤ δ := by
  have h1 := En_lip m p c
  have h2 : |⟪n, p - c⟫| ≤ ‖p - c‖ :=
    (abs_real_inner_le_norm n _).trans (by nlinarith [norm_nonneg (p - c)])
  refine ⟨?_, by linarith⟩
  unfold lam
  rw [show En m p - ⟪n, p⟫ - (En m c - ⟪n, c⟫) = (En m p - En m c) - ⟪n, p - c⟫ by
    rw [inner_sub_right]; ring]
  exact (abs_sub _ _).trans (by linarith)

end TLGeo

section TLNum

lemma num_tl {y G : ℝ} (hy : 0 < y) (hG : 1 - 1 / 10000 ≤ G) :
    2 * y * (2 * y * (8 * y) - 18 * y ^ 2 * G ^ 2) ≤ -(39 / 10 * y ^ 3) := by
  have hG2 : (1 - 1 / 10000 : ℝ) ^ 2 ≤ G ^ 2 := pow_le_pow_left₀ (by norm_num) hG 2
  have h : 2 * y * (2 * y * (8 * y) - 18 * y ^ 2 * G ^ 2) = -(y ^ 3 * (36 * G ^ 2 - 32)) := by ring
  rw [h, neg_le_neg_iff]
  have : 39 / 10 ≤ 36 * G ^ 2 - 32 := by nlinarith
  nlinarith [pow_pos hy 3]

end TLNum

section TLPair

variable (F : Measure (ℝ × V3)) [IsProbabilityMeasure F] (m : ℝ)

lemma final_tl (hm : 0 < m) {n : V3} (hn : ‖n‖ = 1) (c1 c2 : V3) {a0 E δ : ℝ}
    (ha0 : 0 < a0) (hE : 0 < E) (hδ : 0 < δ)
    (hE1 : En m c1 = E) (hE2 : En m c2 = E) (hL1 : lam m n c1 = a0) (hL2 : lam m n c2 = 2 * a0)
    (hG : 1 - 1 / 10000 ≤ ‖Fhat F (P4 m c1 - P4 m c2)‖)
    (hb : ∀ i j p q, ‖p - ![c1, c2] i‖ < δ → ‖q - ![c1, c2] j‖ < δ →
      ‖Aker F m n p q - Aker F m n (![c1, c2] i) (![c1, c2] j)‖
        ≤ a0 ^ 2 / (2 * (2 * π) ^ 3) / E / 25)
    (hsep : 2 * δ ≤ ‖c1 - c2‖) :
    ∃ v : Fin 2 → ℂ, 0 < ∫ p, ‖orb δ ![c1, c2] v p‖ ^ 2 ∧
      (omean F m n (orb δ ![c1, c2] v)).re
        ≤ -((∫ p, tent δ p) * (∫ p, tent δ p) / (∫ p, tent δ p ^ 2)
            * (a0 ^ 2 / (2 * (2 * π) ^ 3) / E / 12)) * ∫ p, ‖orb δ ![c1, c2] v p‖ ^ 2 := by
  have hn1 : ‖n‖ ≤ 1 := hn.le
  obtain ⟨C, hC⟩ : ∃ C : ℝ, C = 2 * (2 * π) ^ 3 := ⟨_, rfl⟩
  have hCp : 0 < C := by rw [hC]; positivity
  obtain ⟨I, hI⟩ : ∃ I : ℝ, I = ∫ p, tent δ p := ⟨_, rfl⟩
  obtain ⟨J, hJ⟩ : ∃ J : ℝ, J = ∫ p, tent δ p ^ 2 := ⟨_, rfl⟩
  have hIp : 0 < I := hI ▸ integral_tent_pos hδ
  have hJp : 0 < J := hJ ▸ integral_tent_sq_pos hδ
  rw [← hC] at hb ⊢
  rw [← hI, ← hJ]
  obtain ⟨y, hy⟩ : ∃ y : ℝ, y = a0 ^ 2 / C / E := ⟨_, rfl⟩
  have hyp : 0 < y := by rw [hy]; positivity
  rw [← hy] at hb ⊢
  have h11 : Aker F m n c1 c1 = ((2 * y : ℝ) : ℂ) := by
    rw [Aker_self F m n hm hn1 c1, hL1, hE1, ← hC, hy]
    congr 1; field_simp
  have h22 : Aker F m n c2 c2 = ((8 * y : ℝ) : ℂ) := by
    rw [Aker_self F m n hm hn1 c2, hL2, hE2, ← hC, hy]
    congr 1; field_simp; ring
  have h21 : Aker F m n c2 c1 = conj (Aker F m n c1 c2) := Aker_swap F m n c1 c2
  obtain ⟨G, hGd⟩ : ∃ G, ‖Fhat F (P4 m c1 - P4 m c2)‖ = G := ⟨_, rfl⟩
  rw [hGd] at hG
  have hG1 : G ≤ 1 := hGd ▸ norm_Fhat_le F _
  have hnb : Complex.normSq (Aker F m n c1 c2) = 18 * y ^ 2 * G ^ 2 := by
    rw [Complex.normSq_eq_norm_sq, norm_Aker_sq F m n hm hn1, hGd, ← hC]
    simp only [xr, hL1, hL2, hE1, hE2]
    rw [hy]; field_simp; ring
  have hnb2 : Complex.normSq (Aker F m n c1 c2) ≤ 18 * y ^ 2 := by
    rw [hnb]
    have : G ^ 2 ≤ 1 := pow_le_one₀ (by linarith) hG1
    nlinarith [sq_nonneg y]
  have hnbn : ‖Aker F m n c1 c2‖ ≤ 17 / 4 * y := by
    have h1 : ‖Aker F m n c1 c2‖ ^ 2 ≤ (17 / 4 * y) ^ 2 := by
      rw [← Complex.normSq_eq_norm_sq]; nlinarith
    exact (pow_le_pow_iff_left₀ (norm_nonneg _) (by positivity) two_ne_zero).1 h1
  have ha : (0 : ℝ) < 2 * y := by positivity
  refine two_centre_orb F m n hm hδ c1 c2 h11 h22 rfl h21 ha (X := 39 / 10 * y ^ 3)
    (ε := y / 25) ?_ hb hsep ?_ (by positivity) _ ?_
  · rw [hnb]; exact num_tl hyp hG
  · have h0 := norm_nonneg (Aker F m n c1 c2)
    have hs : (‖Aker F m n c1 c2‖ + 2 * y) ^ 2 ≤ (25 / 4 * y) ^ 2 :=
      pow_le_pow_left₀ (by positivity) (by linarith) 2
    have := mul_le_mul_of_nonneg_left hs (by positivity : (0 : ℝ) ≤ y / 25)
    nlinarith [pow_pos hyp 3]
  · simp only [← hI, ← hJ]
    rw [abs_of_nonneg (by positivity)]
    have hs : Complex.normSq (Aker F m n c1 c2) + (2 * y) ^ 2 ≤ 22 * y ^ 2 := by nlinarith
    have e : I * I / J * (y / 12) * ((Complex.normSq (Aker F m n c1 c2) + (2 * y) ^ 2) * J)
        = I * I * (y / 12) * (Complex.normSq (Aker F m n c1 c2) + (2 * y) ^ 2) := by
      field_simp
    rw [e]
    have := mul_le_mul_of_nonneg_left hs (by positivity : (0 : ℝ) ≤ I * I * (y / 12))
    nlinarith [mul_pos (mul_pos hIp hIp) (pow_pos hyp 3)]

end TLPair

section TLPairGeo

variable (F : Measure (ℝ × V3)) [IsProbabilityMeasure F] (m : ℝ)

/-- One timelike-tangent box pair at energy E. -/
lemma pair_tl (hm : 0 < m) {n ν : V3} (hn : ‖n‖ = 1) (hν : ‖ν‖ = 1) (hnν : ⟪n, ν⟫ = 0) (c : ℝ)
    (hF : ∀ᵐ x ∂F, ⟪ν, x.2⟫ = c) {r a0 δ E : ℝ} (ha0 : 0 < a0) (hδ : 0 < δ)
    (hrH : ∀ D : ℝ × V3, ‖D‖ < r → Hmod F D < 1 / 10000) (ha0r : a0 < r) (hδr : 2 * δ < r)
    (hδa : δ ≤ a0 / 20000) (hEa : (m ^ 2 + 4 * a0 ^ 2) / (2 * a0) ≤ E) :
    ∃ v : Fin 2 → ℂ, 0 < ∫ p, ‖orb δ ![cT m n ν E a0, cT m n ν E (2 * a0)] v p‖ ^ 2 ∧
      (omean F m n (orb δ ![cT m n ν E a0, cT m n ν E (2 * a0)] v)).re
        ≤ -((∫ p, tent δ p) * (∫ p, tent δ p) / (∫ p, tent δ p ^ 2)
            * (a0 ^ 2 / (2 * (2 * π) ^ 3) / E / 12))
          * ∫ p, ‖orb δ ![cT m n ν E a0, cT m n ν E (2 * a0)] v p‖ ^ 2 := by
  have hn1 : ‖n‖ ≤ 1 := hn.le
  have hEa' : m ^ 2 + 4 * a0 ^ 2 ≤ 2 * a0 * E := by
    have := (div_le_iff₀ (by positivity : (0 : ℝ) < 2 * a0)).1 hEa; linarith
  have hE2a : 2 * a0 ≤ E := by nlinarith [sq_nonneg m]
  have hE : 0 < E := by linarith
  have hs1 : 0 ≤ 2 * a0 * E - a0 ^ 2 - m ^ 2 := by nlinarith
  have hs2 : 0 ≤ 2 * (2 * a0) * E - (2 * a0) ^ 2 - m ^ 2 := by nlinarith
  obtain ⟨hE1, hL1⟩ := cT_props m hn hν hnν hE hs1
  obtain ⟨hE2, hL2⟩ := cT_props m hn hν hnν hE hs2
  obtain ⟨c1, hc1⟩ : ∃ c, c = cT m n ν E a0 := ⟨_, rfl⟩
  obtain ⟨c2, hc2⟩ : ∃ c, c = cT m n ν E (2 * a0) := ⟨_, rfl⟩
  rw [← hc1] at hE1 hL1 ⊢
  rw [← hc2] at hE2 hL2 ⊢
  obtain ⟨t, ht⟩ : ∃ t : ℝ, t = √(2 * a0 * E - a0 ^ 2 - m ^ 2)
      - √(2 * (2 * a0) * E - (2 * a0) ^ 2 - m ^ 2) := ⟨_, rfl⟩
  have hdiff : c1 - c2 = a0 • n + t • ν := by rw [hc1, hc2, ht]; exact cT_diff m n ν E a0
  have hsep : 2 * δ ≤ ‖c1 - c2‖ := by
    have h1 : ⟪n, c1 - c2⟫ = a0 := by
      rw [hdiff, inner_add_right, real_inner_smul_right, real_inner_smul_right, hnν,
        real_inner_self_eq_norm_sq, hn]; ring
    have h2 : |⟪n, c1 - c2⟫| ≤ ‖c1 - c2‖ := by
      have := abs_real_inner_le_norm n (c1 - c2); rwa [hn, one_mul] at this
    rw [h1, abs_of_pos ha0] at h2
    linarith
  have hG : 1 - 1 / 10000 ≤ ‖Fhat F (P4 m c1 - P4 m c2)‖ := by
    have hP : P4 m c1 - P4 m c2 = ((0 : ℝ), a0 • n + t • ν) := by
      simp only [P4, Prod.mk_sub_mk, hE1, hE2, sub_self, hdiff]
    have hsh := norm_Fhat_plane_shift F ν c hF ((0 : ℝ), a0 • n) t
    simp only at hsh
    rw [hP, hsh]
    have h := norm_Fhat_sub_le F ((0 : ℝ), a0 • n) 0
    rw [sub_zero, Fhat_zero] at h
    have hnorm : ‖((0 : ℝ), a0 • n)‖ < r := by
      rw [Prod.norm_def, norm_zero, norm_smul, hn, mul_one, Real.norm_eq_abs,
        abs_of_pos ha0, max_eq_right ha0.le]
      exact ha0r
    have hH := hrH _ hnorm
    have h3 := norm_sub_norm_le (1 : ℂ) (Fhat F ((0 : ℝ), a0 • n))
    rw [norm_one, norm_sub_rev] at h3
    linarith
  -- ratio bounds on both boxes
  have hrat : ∀ i p, ‖p - ![c1, c2] i‖ < δ →
      |lam m n p - lam m n (![c1, c2] i)| ≤ 1 / 10000 * lam m n (![c1, c2] i) ∧
        |En m p - En m (![c1, c2] i)| ≤ 1 / 10000 * En m (![c1, c2] i) := by
    intro i p hp
    obtain ⟨h1, h2⟩ := box_simple m hn1 hp
    have hLi : a0 ≤ lam m n (![c1, c2] i) := by
      fin_cases i
      · simp [hL1]
      · simp [hL2]; linarith
    have hEi : En m (![c1, c2] i) = E := by
      fin_cases i
      · simp [hE1]
      · simp [hE2]
    rw [hEi] at h2 ⊢
    constructor <;> nlinarith
  -- centre size
  have hsz : ∀ i, lam m n (![c1, c2] i) ≤ 2 * a0 ∧ xr m n (![c1, c2] i) ≤ 2 * a0 / E := by
    intro i
    fin_cases i
    · simp only [Fin.zero_eta, Fin.isValue, Matrix.cons_val_zero]
      refine ⟨by rw [hL1]; linarith, ?_⟩
      unfold xr; rw [hL1, hE1]; exact div_le_div_of_nonneg_right (by linarith) hE.le
    · simp only [Fin.mk_one, Fin.isValue, Matrix.cons_val_one, Matrix.cons_val_fin_one]
      refine ⟨by rw [hL2], ?_⟩
      unfold xr; rw [hL2, hE2]
  have hb : ∀ i j p q', ‖p - ![c1, c2] i‖ < δ → ‖q' - ![c1, c2] j‖ < δ →
      ‖Aker F m n p q' - Aker F m n (![c1, c2] i) (![c1, c2] j)‖
        ≤ a0 ^ 2 / (2 * (2 * π) ^ 3) / E / 25 := by
    intro i j p q' hp hq'
    obtain ⟨h1, h3⟩ := hrat i p hp
    obtain ⟨h2, h4⟩ := hrat j q' hq'
    have h := Aker_rel F m n hm hn1 (by norm_num) (by norm_num) p q' _ _ h1 h2 h3 h4
    have hD := norm_P4_diff_le (m := m) p q' (![c1, c2] i) (![c1, c2] j) hp.le hq'.le
    have hH := hrH _ (lt_of_le_of_lt hD hδr)
    have hH0 : 0 ≤ Hmod F ((P4 m p - P4 m q') - (P4 m (![c1, c2] i) - P4 m (![c1, c2] j))) :=
      integral_nonneg fun _ => norm_nonneg _
    obtain ⟨hli, hxi⟩ := hsz i
    obtain ⟨hlj, hxj⟩ := hsz j
    have hx0j := xr_pos hm hn1 (![c1, c2] j)
    have hC : 0 < 2 * (2 * π) ^ 3 := by positivity
    have hpref : pref m n (![c1, c2] i) (![c1, c2] j) ≤ 2 * a0 / E / (2 * (2 * π) ^ 3) := by
      rw [pref_eq]
      apply div_le_div_of_nonneg_right _ hC.le
      have : xr m n (![c1, c2] i) * xr m n (![c1, c2] j) ≤ (2 * a0 / E) ^ 2 := by
        rw [sq]; exact mul_le_mul hxi hxj hx0j.le (by positivity)
      calc √(xr m n (![c1, c2] i) * xr m n (![c1, c2] j)) ≤ √((2 * a0 / E) ^ 2) :=
            Real.sqrt_le_sqrt this
        _ = 2 * a0 / E := Real.sqrt_sq (by positivity)
    have hpref0 : 0 ≤ pref m n (![c1, c2] i) (![c1, c2] j) := by
      rw [pref_eq]; positivity
    have hR : (lam m n (![c1, c2] i) + lam m n (![c1, c2] j)) * pref m n (![c1, c2] i) (![c1, c2] j)
        ≤ 8 * (a0 ^ 2 / (2 * (2 * π) ^ 3) / E) := by
      calc _ ≤ (4 * a0) * (2 * a0 / E / (2 * (2 * π) ^ 3)) :=
            mul_le_mul (by linarith) hpref hpref0 (by positivity)
        _ = _ := by field_simp; ring
    refine h.trans ?_
    calc _ ≤ 8 * (a0 ^ 2 / (2 * (2 * π) ^ 3) / E) * (5 * (1 / 10000) + 1 / 10000) :=
          mul_le_mul hR (by linarith) (by linarith) (by positivity)
      _ ≤ _ := by
          have : 0 < a0 ^ 2 / (2 * (2 * π) ^ 3) / E := by positivity
          nlinarith
  exact final_tl F m hm hn c1 c2 ha0 hE hδ hE1 hE2 hL1 hL2 hG hb hsep

end TLPairGeo

section TLMain

variable (F : Measure (ℝ × V3)) [IsProbabilityMeasure F] (m : ℝ)

/-- Dyadic lower bound for the harmonic sum. -/
lemma harm_dyadic (k : ℕ) :
    (k : ℝ) / 2 ≤ ∑ j ∈ Finset.range (2 ^ k), 1 / ((j : ℝ) + 1) := by
  induction k with
  | zero => norm_num
  | succ k ih =>
    rw [pow_succ, mul_two, Finset.sum_range_add]
    have hblock : (1 : ℝ) / 2 ≤ ∑ x ∈ Finset.range (2 ^ k), 1 / (((2 ^ k + x : ℕ) : ℝ) + 1) := by
      have hP : (0 : ℝ) < 2 ^ k := by positivity
      have hterm : ∀ x ∈ Finset.range (2 ^ k),
          1 / (2 * (2 : ℝ) ^ k) ≤ 1 / (((2 ^ k + x : ℕ) : ℝ) + 1) := by
        intro x hx
        have hx' : (x : ℝ) + 1 ≤ 2 ^ k := by
          have := Finset.mem_range.1 hx
          have : x + 1 ≤ 2 ^ k := this
          exact_mod_cast this
        apply one_div_le_one_div_of_le (by positivity)
        push_cast; linarith
      calc (1 : ℝ) / 2 = ∑ _x ∈ Finset.range (2 ^ k), 1 / (2 * (2 : ℝ) ^ k) := by
            rw [Finset.sum_const, Finset.card_range, nsmul_eq_mul]; push_cast; field_simp
        _ ≤ _ := Finset.sum_le_sum hterm
    push_cast at ih hblock ⊢
    linarith

/-- **Paper II (2.5) Theorem 2, timelike plane, tangent null direction, zero normal width.** For a
probability measure carried by the timelike plane ⟪ν, x⟫ = c and a null direction k = (1, n) tangent
to it (⟪n, ν⟫ = 0), and every M, there are finitely many orthonormal continuous compactly supported
orbitals and a CAR state that fills them (charge = their number) whose stress mean is ≤ -M. -/
theorem thm2_timelike_tangent_state (hm : 0 < m) (n : V3) (hn : ‖n‖ = 1) (ν : V3) (hν : ‖ν‖ = 1)
    (hnν : ⟪n, ν⟫ = 0) (c : ℝ) (hF : ∀ᵐ x ∂F, ⟪ν, x.2⟫ = c) (M : ℝ) :
    ∃ (σ : Type) (_ : Fintype σ) (_ : DecidableEq σ) (ψ : σ → V3 → ℂ),
      (∀ s, Continuous (ψ s) ∧ HasCompactSupport (ψ s)) ∧
      (∀ s t, ∫ p, conj (ψ s p) * ψ t p = if s = t then 1 else 0) ∧
      ∃ (X : Type) (_ : Fintype X) (_ : DecidableEq X)
        (S : FNE.CAR.CARSystem ((Empty ⊕ σ) ⊕ (Empty ⊕ Empty)) (Matrix X X ℂ))
        (ρ : FNE.CAR.State (Matrix X X ℂ)),
        S.HasCharge ρ (Fintype.card σ) ∧
        (ρ.ω (S.stress (Amat F m n (Sum.elim Empty.elim ψ))
            (Amat F m n (Sum.elim Empty.elim Empty.elim : Empty ⊕ Empty → V3 → ℂ))
            (Bmat F m n (Sum.elim Empty.elim ψ)
              (Sum.elim Empty.elim Empty.elim : Empty ⊕ Empty → V3 → ℂ)))).re ≤ -M := by
  have hη : (0 : ℝ) < 1 / 10000 := by norm_num
  obtain ⟨r, hr, hrH⟩ : ∃ r > 0, ∀ D : ℝ × V3, ‖D‖ < r → Hmod F D < 1 / 10000 := by
    obtain ⟨r, hr, h⟩ := Metric.continuous_iff.1 (continuous_Hmod F) 0 _ hη
    refine ⟨r, hr, fun D hD => ?_⟩
    have h' := h D (by rwa [dist_zero_right])
    rw [Real.dist_eq, Hmod_zero, sub_zero] at h'
    exact (le_abs_self _).trans_lt h'
  obtain ⟨a0, ha0d⟩ : ∃ a0 : ℝ, a0 = r / 2 := ⟨_, rfl⟩
  have ha0 : 0 < a0 := by rw [ha0d]; positivity
  have ha0r : a0 < r := by rw [ha0d]; linarith
  obtain ⟨δ, hδd⟩ : ∃ δ : ℝ, δ = min (a0 / 20000) (1 / 4) := ⟨_, rfl⟩
  have hδ : 0 < δ := by rw [hδd]; exact lt_min (by positivity) (by norm_num)
  have hδa : δ ≤ a0 / 20000 := by rw [hδd]; exact min_le_left _ _
  have hδq : δ ≤ 1 / 4 := by rw [hδd]; exact min_le_right _ _
  have hδr : 2 * δ < r := by linarith
  obtain ⟨L, hLd⟩ : ∃ L : ℝ, L = (m ^ 2 + 4 * a0 ^ 2) / (2 * a0) + 1 := ⟨_, rfl⟩
  have hL0 : 0 ≤ (m ^ 2 + 4 * a0 ^ 2) / (2 * a0) := by positivity
  have hL1 : 1 ≤ L := by rw [hLd]; linarith
  have hL : 0 < L := by linarith
  obtain ⟨κ, hκ⟩ : ∃ κ : ℝ, κ = (∫ p, tent δ p) * (∫ p, tent δ p) / (∫ p, tent δ p ^ 2)
      * (a0 ^ 2 / (2 * (2 * π) ^ 3) / L / 12) := ⟨_, rfl⟩
  have hκ0 : 0 < κ := by
    rw [hκ]; have := integral_tent_pos hδ; have := integral_tent_sq_pos hδ; positivity
  obtain ⟨k, hk⟩ := exists_nat_gt (2 * |M| / κ)
  obtain ⟨N, hN⟩ : ∃ N : ℕ, N = 2 ^ k := ⟨_, rfl⟩
  obtain ⟨EE, hEE⟩ : ∃ EE : Fin N → ℝ, EE = fun (j : Fin N) => L * (((j : ℕ) : ℝ) + 1) := ⟨_, rfl⟩
  have hEEL : ∀ j, L ≤ EE j := fun j => by
    rw [hEE]; simp only
    nlinarith [(Nat.cast_nonneg (j : ℕ) : (0 : ℝ) ≤ (j : ℕ))]
  have hEa : ∀ j, (m ^ 2 + 4 * a0 ^ 2) / (2 * a0) ≤ EE j := fun j => by
    have := hEEL j; rw [hLd] at this; linarith
  have hpair := fun j => pair_tl F m hm hn hν hnν c hF ha0 hδ hrH ha0r hδr hδa (hEa j)
  choose v hv using hpair
  obtain ⟨φ, hφ⟩ : ∃ φ : Fin N → V3 → ℂ,
      φ = fun j => orb δ ![cT m n ν (EE j) a0, cT m n ν (EE j) (2 * a0)] (v j) := ⟨_, rfl⟩
  have hφN : ∀ s, 0 < ∫ p, ‖φ s p‖ ^ 2 := fun s => by rw [hφ]; exact (hv s).1
  have hφM : ∀ s, (omean F m n (φ s)).re
      ≤ -((∫ p, tent δ p) * (∫ p, tent δ p) / (∫ p, tent δ p ^ 2)
          * (a0 ^ 2 / (2 * (2 * π) ^ 3) / EE s / 12)) * ∫ p, ‖φ s p‖ ^ 2 := fun s => by
    rw [hφ]; exact (hv s).2
  obtain ⟨tt, htt⟩ : ∃ tt : Fin N → ℝ, tt = fun s => 1 / √(∫ p, ‖φ s p‖ ^ 2) := ⟨_, rfl⟩
  have htt2 : ∀ s, tt s ^ 2 = 1 / ∫ p, ‖φ s p‖ ^ 2 := fun s => by
    rw [htt]; simp only; rw [div_pow, Real.sq_sqrt (hφN s).le, one_pow]
  obtain ⟨ψ, hψ⟩ : ∃ ψ : Fin N → V3 → ℂ, ψ = fun s p => (tt s : ℂ) * φ s p := ⟨_, rfl⟩
  -- centre energies
  have hcen : ∀ s (i : Fin 2),
      En m ((![cT m n ν (EE s) a0, cT m n ν (EE s) (2 * a0)] : Fin 2 → V3) i) = EE s := by
    intro s i
    have hEa' : m ^ 2 + 4 * a0 ^ 2 ≤ 2 * a0 * EE s := by
      have := (div_le_iff₀ (by positivity : (0 : ℝ) < 2 * a0)).1 (hEa s); linarith
    have hE : 0 < EE s := by linarith [hEEL s]
    fin_cases i
    · simp only [Fin.zero_eta, Fin.isValue, Matrix.cons_val_zero]
      exact (cT_props m hn hν hnν hE (by nlinarith)).1
    · simp only [Fin.mk_one, Fin.isValue, Matrix.cons_val_one, Matrix.cons_val_fin_one]
      exact (cT_props m hn hν hnν hE (by nlinarith)).1
  have hnear : ∀ s p, φ s p ≠ 0 → |En m p - EE s| < δ := by
    intro s p hs
    rw [hφ] at hs
    obtain ⟨i, hi⟩ : ∃ i : Fin 2,
        ‖p - (![cT m n ν (EE s) a0, cT m n ν (EE s) (2 * a0)] : Fin 2 → V3) i‖ < δ := by
      rcases orb_ne_zero hs with h | h
      · exact ⟨0, h⟩
      · exact ⟨1, h⟩
    rw [← hcen s i]
    exact (En_lip m _ _).trans_lt hi
  have hdisj : ∀ s t p, s ≠ t → φ s p = 0 ∨ φ t p = 0 := by
    intro s t p hst
    by_contra hc
    rw [not_or] at hc
    have h1 := hnear s p hc.1
    have h2 := hnear t p hc.2
    have hne : (s : ℕ) ≠ (t : ℕ) := fun h => hst (Fin.ext h)
    have hsep := nat_sep hne
    have hdiff : |EE s - EE t| = L * |((s : ℕ) : ℝ) - ((t : ℕ) : ℝ)| := by
      rw [hEE]; simp only
      rw [show L * (((s : ℕ) : ℝ) + 1) - L * (((t : ℕ) : ℝ) + 1)
        = L * (((s : ℕ) : ℝ) - ((t : ℕ) : ℝ)) by ring, abs_mul, abs_of_pos hL]
    have h3 : |EE s - EE t| ≤ |En m p - EE t| + |En m p - EE s| := by
      calc |EE s - EE t| = |(En m p - EE t) - (En m p - EE s)| := by ring_nf
        _ ≤ _ := abs_sub _ _
    have h4 : 1 ≤ |EE s - EE t| := by
      rw [hdiff]; nlinarith [abs_nonneg (((s : ℕ) : ℝ) - ((t : ℕ) : ℝ))]
    linarith
  refine ⟨Fin N, inferInstance, inferInstance, ψ, ?_, ?_, ?_⟩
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
  obtain ⟨X, h1, h2, S, ρ, hq, hmean⟩ := FNE.CAR.CARSystem.spectator_sector
    (Amat F m n (Sum.elim Empty.elim ψ))
    (Amat F m n (Sum.elim Empty.elim Empty.elim : Empty ⊕ Empty → V3 → ℂ))
    (Bmat F m n (Sum.elim Empty.elim ψ) (Sum.elim Empty.elim Empty.elim : Empty ⊕ Empty → V3 → ℂ))
    (by ext i; exact i.elim) (by ext i; exact i.elim) (by ext i; exact i.elim)
  refine ⟨X, h1, h2, S, ρ, by simpa using hq, ?_⟩
  rw [hmean]
  have e0 : (Amat F m n (Sum.elim Empty.elim ψ)).toBlocks₁₁.trace = 0 :=
    Matrix.trace_eq_zero_of_isEmpty _
  have e1 : ((FNE.CAR.CARSystem.Sblock (Amat F m n (Sum.elim Empty.elim ψ)).toBlocks₁₁
      (Amat F m n (Sum.elim Empty.elim ψ)).toBlocks₁₁
      (Bmat F m n (Sum.elim Empty.elim ψ)
        (Sum.elim Empty.elim Empty.elim : Empty ⊕ Empty → V3 → ℂ)).toBlocks₁₁)⁻).trace = 0 :=
    Matrix.trace_eq_zero_of_isEmpty _
  have e2 : ∑ s : Fin N, Amat F m n (Sum.elim Empty.elim ψ) (.inr s) (.inr s)
      = ∑ s, omean F m n (ψ s) := by
    simp [Amat, omean]
  have e3 : ∑ s : Empty, Amat F m n (Sum.elim Empty.elim Empty.elim : Empty ⊕ Empty → V3 → ℂ)
      (.inr s) (.inr s) = 0 := Fintype.sum_empty _
  rw [e0, e1, e2, e3, zero_sub, neg_zero, zero_add, add_zero, Complex.re_sum]
  have hone : ∀ s, (omean F m n (ψ s)).re ≤ -(κ * (1 / (((s : ℕ) : ℝ) + 1))) := fun s => by
    have : ψ s = fun p => (tt s : ℂ) * φ s p := by rw [hψ]
    rw [this, omean_smul, Complex.re_ofReal_mul, htt2]
    have hκs : (∫ p, tent δ p) * (∫ p, tent δ p) / (∫ p, tent δ p ^ 2)
        * (a0 ^ 2 / (2 * (2 * π) ^ 3) / EE s / 12) = κ * (1 / (((s : ℕ) : ℝ) + 1)) := by
      rw [hκ, hEE]; simp only
      have : (((s : ℕ) : ℝ) + 1) ≠ 0 := by positivity
      field_simp
    calc 1 / (∫ p, ‖φ s p‖ ^ 2) * (omean F m n (φ s)).re
        ≤ 1 / (∫ p, ‖φ s p‖ ^ 2) * (-(κ * (1 / (((s : ℕ) : ℝ) + 1))) * ∫ p, ‖φ s p‖ ^ 2) := by
          rw [← hκs]
          exact mul_le_mul_of_nonneg_left (hφM s) (by have := hφN s; positivity)
      _ = _ := by have := (hφN s).ne'; field_simp
  have hsum : ∑ s : Fin N, κ * (1 / (((s : ℕ) : ℝ) + 1))
      = κ * ∑ j ∈ Finset.range N, 1 / ((j : ℝ) + 1) := by
    rw [← Finset.mul_sum]
    congr 1
    exact Fin.sum_univ_eq_sum_range (fun j => 1 / ((j : ℝ) + 1)) N
  have hharm := harm_dyadic k
  rw [← hN] at hharm
  have hkκ : |M| ≤ κ * ((k : ℝ) / 2) := by
    rw [div_lt_iff₀ hκ0] at hk
    nlinarith
  calc ∑ s, (omean F m n (ψ s)).re ≤ ∑ s : Fin N, -(κ * (1 / (((s : ℕ) : ℝ) + 1))) :=
        Finset.sum_le_sum fun s _ => hone s
    _ = -(κ * ∑ j ∈ Finset.range N, 1 / ((j : ℝ) + 1)) := by rw [Finset.sum_neg_distrib, hsum]
    _ ≤ -(κ * ((k : ℝ) / 2)) := by
        rw [neg_le_neg_iff]; exact mul_le_mul_of_nonneg_left hharm hκ0.le
    _ ≤ -M := by linarith [le_abs_self M]

end TLMain

end FNE.PaperIIKernel
