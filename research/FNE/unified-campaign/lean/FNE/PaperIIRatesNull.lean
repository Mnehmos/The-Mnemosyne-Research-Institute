/-
# Paper II (draft 2.5), Theorem 2 rates: null plane, direction not tangent, lower rate ℓ⁻³

F₀ is any probability measure carried by the null hyperplane x⁰ = ⟪e, x⟫ + c, and k = (1, n) with
⟪n, e⟫ ≠ 1. Widen F₀ by an independent centred Gaussian of standard deviation ℓ along N = (1, -e),
which is transverse to the plane (the missing light-cone coordinate). Then the deficit grows at least
like ℓ⁻³ (`thm2_rate_null_oblique`).

Construction (the paper's null-plane paragraph with the box count made explicit). Light-cone
centres p = x w + y w₂ + (β - a) e with 4aβ = m² + x² + y² have E = a + β and
λ = (2 - s) a + s β - y⟪n, w₂⟫, s = 1 - ⟪n, e⟫. Pair the centres (a, β) and (2a, β/2) at the same
transverse point. Their momentum difference has light-cone part 2a e (seen by F̂₀) and Minkowski
pairing β with N (damped by the Gaussian), so β ≤ c/ℓ. Transverse points form a unit lattice in a
square of side T ≈ ℓ^{-1/2}, and for each one T² values of a are stacked (the steep light-cone sheets
are separated along e). That gives T⁴ ≈ ℓ⁻² pairs, each with deficit ≈ β ≈ ℓ⁻¹.
-/
import FNE.PaperIIRates

open MeasureTheory Filter Topology Real ComplexConjugate ProbabilityTheory
open scoped InnerProductSpace RealInnerProductSpace NNReal

noncomputable section

set_option linter.unusedSectionVars false

namespace FNE.PaperIIKernel

section NullGen

variable (F : Measure (ℝ × V3)) [IsProbabilityMeasure F] (m : ℝ) (n : V3)

/-- The null-plane two-centre estimate with the energies and λ only constrained to ranges, and the
deficit per unit norm stated explicitly (proportional to u). -/
lemma final_null_gen (hm : 0 < m) (hn1 : ‖n‖ ≤ 1) (c1 c2 : V3) {s u δ r : ℝ}
    (hs0 : 0 < s) (hs2 : s ≤ 2) (hδ : 0 < δ) (hu0 : 0 < u)
    (hrH : ∀ D : ℝ × V3, ‖D‖ < r → Hmod F D < s ^ 3 / 144000) (hδr : 2 * δ < r)
    (hu2 : 2534400 * δ / s ^ 4 ≤ u) (hsep : 2 * δ ≤ ‖c1 - c2‖)
    {E1 E2 L1 L2 : ℝ} (hE1d : En m c1 = E1) (hE2d : En m c2 = E2) (hL1d : lam m n c1 = L1)
    (hL2d : lam m n c2 = L2)
    (hL1a : s * u ≤ L1) (hL1b : L1 ≤ 5 * (s * u) / 4) (hL2a : s * u / 2 ≤ L2)
    (hL2b : L2 ≤ s * u) (hE1a : u ≤ E1) (hE1b : E1 ≤ 5 * u / 4) (hE2a : u / 2 ≤ E2)
    (hE2b : E2 ≤ u) (hdL : s * u / 4 ≤ L1 - L2)
    (hG : 1 - s ^ 3 / 144000 ≤ ‖Fhat F (P4 m c1 - P4 m c2)‖) :
    ∃ v : Fin 2 → ℂ, 0 < ∫ p, ‖orb δ ![c1, c2] v p‖ ^ 2 ∧
      (omean F m n (orb δ ![c1, c2] v)).re
        ≤ -((∫ p, tent δ p) * (∫ p, tent δ p) / (∫ p, tent δ p ^ 2)
            * (s ^ 4 / (7400 * (2 * (2 * π) ^ 3))) * u) * ∫ p, ‖orb δ ![c1, c2] v p‖ ^ 2 := by
  obtain ⟨C, hC⟩ : ∃ C : ℝ, C = 2 * (2 * π) ^ 3 := ⟨_, rfl⟩
  have hCp : 0 < C := by rw [hC]; positivity
  obtain ⟨I, hI⟩ : ∃ I : ℝ, I = ∫ p, tent δ p := ⟨_, rfl⟩
  obtain ⟨J, hJ⟩ : ∃ J : ℝ, J = ∫ p, tent δ p ^ 2 := ⟨_, rfl⟩
  have hIp : 0 < I := hI ▸ integral_tent_pos hδ
  have hJp : 0 < J := hJ ▸ integral_tent_sq_pos hδ
  rw [← hC, ← hI, ← hJ]
  have hsu : 0 < s * u := mul_pos hs0 hu0
  have hη : s ^ 3 / 144000 ≤ 1 / 384 := by
    have : s ^ 3 ≤ 2 ^ 3 := pow_le_pow_left₀ hs0.le hs2 3
    linarith
  have hη0 : 0 ≤ s ^ 3 / 144000 := by positivity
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
  have hnb2 : Complex.normSq (Aker F m n c1 c2) ≤ 25 * (s * u) ^ 2 / C ^ 2 := by
    rw [hnb]
    have hxy : L1 / E1 * (L2 / E2) ≤ 4 := by
      have := mul_le_mul hx1 hx2 (by positivity) (by norm_num); linarith
    have hG2 : G ^ 2 ≤ 1 := pow_le_one₀ (hGd ▸ norm_nonneg _) hG1
    have hsq : (L1 + L2) ^ 2 ≤ (9 * (s * u) / 4) ^ 2 :=
      pow_le_pow_left₀ (by positivity) (by linarith) 2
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
  refine two_centre_orb F m n hm hδ c1 c2 h11 h22 rfl h21 ha
    (X := s ^ 6 * u ^ 3 / (50 * C ^ 3)) ?_ hb hsep ?_ hX0 _ ?_
  · rw [hnb, hadef, hddef]; exact hX
  · exact num_null_eps hs0 hs2 hu0 hδ.le hCp (norm_nonneg _) hnbn ha.le ha7 hu2
  · have hM0 : 0 ≤ I * I / J * (s ^ 4 / (7400 * C)) * u := by positivity
    simp only [← hI, ← hJ]
    refine num_null_M hs0 hs2 hu0 hCp hIp hJp hnb2 ha.le ha7 (le_of_eq ?_)
    rw [abs_of_nonneg hM0]
    field_simp

end NullGen

section NullGeo

/-- Light-cone centre x w + y w₂ + (β - a) e with β = (m² + x² + y²)/(4a). -/
def cL (w w2 e : V3) (m x y a : ℝ) : V3 :=
  x • w + y • w2 + ((m ^ 2 + x ^ 2 + y ^ 2) / (4 * a) - a) • e

variable {w w2 e : V3} (hw : ‖w‖ = 1) (hw2 : ‖w2‖ = 1) (he : ‖e‖ = 1) (hww2 : ⟪w, w2⟫ = 0)
  (hwe : ⟪w, e⟫ = 0) (hw2e : ⟪w2, e⟫ = 0)
include hw hw2 he hww2 hwe hw2e

lemma norm_sq_frame (x y t : ℝ) : ‖x • w + y • w2 + t • e‖ ^ 2 = x ^ 2 + y ^ 2 + t ^ 2 := by
  have hww : ⟪w, w⟫ = 1 := by rw [real_inner_self_eq_norm_sq, hw]; norm_num
  have h22 : ⟪w2, w2⟫ = 1 := by rw [real_inner_self_eq_norm_sq, hw2]; norm_num
  have hee : ⟪e, e⟫ = 1 := by rw [real_inner_self_eq_norm_sq, he]; norm_num
  rw [← real_inner_self_eq_norm_sq]
  simp only [inner_add_left, inner_add_right, real_inner_smul_left, real_inner_smul_right, hww,
    h22, hee, hww2, hwe, hw2e, real_inner_comm w w2, real_inner_comm w e, real_inner_comm w2 e]
  ring

lemma inner_frame_w (x y t : ℝ) : ⟪w, x • w + y • w2 + t • e⟫ = x := by
  have hww : ⟪w, w⟫ = 1 := by rw [real_inner_self_eq_norm_sq, hw]; norm_num
  simp only [inner_add_right, real_inner_smul_right, hww, hww2, hwe]; ring

lemma inner_frame_w2 (x y t : ℝ) : ⟪w2, x • w + y • w2 + t • e⟫ = y := by
  have h22 : ⟪w2, w2⟫ = 1 := by rw [real_inner_self_eq_norm_sq, hw2]; norm_num
  simp only [inner_add_right, real_inner_smul_right, h22, hw2e, real_inner_comm w w2, hww2]; ring

lemma inner_frame_e (x y t : ℝ) : ⟪e, x • w + y • w2 + t • e⟫ = t := by
  have hee : ⟪e, e⟫ = 1 := by rw [real_inner_self_eq_norm_sq, he]; norm_num
  simp only [inner_add_right, real_inner_smul_right, hee, real_inner_comm w e, hwe,
    real_inner_comm w2 e, hw2e]; ring

lemma En_cL (m : ℝ) {x y a : ℝ} (ha : 0 < a) :
    En m (cL w w2 e m x y a) = a + (m ^ 2 + x ^ 2 + y ^ 2) / (4 * a) := by
  unfold En cL
  rw [norm_sq_frame hw hw2 he hww2 hwe hw2e]
  obtain ⟨β, hβ⟩ : ∃ β, β = (m ^ 2 + x ^ 2 + y ^ 2) / (4 * a) := ⟨_, rfl⟩
  have h4 : 4 * a * β = m ^ 2 + x ^ 2 + y ^ 2 := by rw [hβ]; field_simp
  have hβ0 : 0 ≤ β := by rw [hβ]; positivity
  rw [← hβ, show m ^ 2 + (x ^ 2 + y ^ 2 + (β - a) ^ 2) = (a + β) ^ 2 by nlinarith,
    Real.sqrt_sq (by linarith)]

lemma inner_cL (n : V3) (hnw : ⟪n, w⟫ = 0) (m x y a : ℝ) :
    ⟪n, cL w w2 e m x y a⟫ = y * ⟪n, w2⟫ + ((m ^ 2 + x ^ 2 + y ^ 2) / (4 * a) - a) * ⟪n, e⟫ := by
  unfold cL
  simp only [inner_add_right, real_inner_smul_right, hnw]; ring

/-- Distinct light-cone centres from the lattice are at least 1 apart along some unit direction:
along w or w₂ when the transverse points differ, along e when only a differs (the sheets
a ↦ (m² + x² + y²)/(4a) - a are steep there). -/
lemma sep_cL (m : ℝ) {α0 T x y a x' y' a' : ℝ} (hα0 : 0 < α0) (hα64 : α0 ≤ 1 / 64) (hT : 0 < T)
    (ha1 : α0 ≤ a) (ha2 : a ≤ 4 * α0) (ha1' : α0 ≤ a') (ha2' : a' ≤ 4 * α0)
    (hA : T ^ 2 ≤ m ^ 2 + x ^ 2 + y ^ 2)
    (hxg : x ≠ x' → 1 ≤ |x - x'|) (hyg : y ≠ y' → 1 ≤ |y - y'|)
    (hag : a ≠ a' → α0 / T ^ 2 ≤ |a - a'|) (hne : (x, y, a) ≠ (x', y', a')) :
    ∃ u : V3, ‖u‖ = 1 ∧ 1 ≤ |⟪u, cL w w2 e m x y a - cL w w2 e m x' y' a'⟫| := by
  by_cases hx : x = x'
  · by_cases hy : y = y'
    · subst hx hy
      have ha : a ≠ a' := fun h => hne (by rw [h])
      refine ⟨e, he, ?_⟩
      unfold cL
      rw [inner_sub_right, inner_frame_e hw hw2 he hww2 hwe hw2e,
        inner_frame_e hw hw2 he hww2 hwe hw2e]
      obtain ⟨A, hAd⟩ : ∃ A, A = m ^ 2 + x ^ 2 + y ^ 2 := ⟨_, rfl⟩
      rw [← hAd] at hA ⊢
      have hg := hag ha
      have hT2 : 0 < T ^ 2 := by positivity
      have ha0 : 0 < a := by linarith
      have ha0' : 0 < a' := by linarith
      have key : ∀ b b' : ℝ, 0 < b → 0 < b' → b ≤ 4 * α0 → b' ≤ 4 * α0 → b < b' →
          α0 / T ^ 2 ≤ b' - b → 1 ≤ (A / (4 * b) - b) - (A / (4 * b') - b') := by
        intro b b' hb hb' hb4 hb4' hbb hgap
        have h1 : α0 ≤ A * (b' - b) := by
          have := mul_le_mul hA hgap (by positivity) (by linarith)
          rwa [show T ^ 2 * (α0 / T ^ 2) = α0 by field_simp] at this
        have h2 : 4 * b * b' ≤ α0 := by
          have : 4 * b * b' ≤ 4 * (4 * α0) * (4 * α0) := by
            have := mul_le_mul hb4 hb4' hb'.le (by linarith); nlinarith
          nlinarith
        have h3 : A / (4 * b) - A / (4 * b') = A * (b' - b) / (4 * b * b') := by
          field_simp
        have h4 : 1 ≤ A * (b' - b) / (4 * b * b') := by
          rw [le_div_iff₀ (by positivity)]; linarith
        linarith
      rcases lt_or_gt_of_ne ha with h | h
      · have hg' : α0 / T ^ 2 ≤ a' - a := by rwa [abs_sub_comm, abs_of_pos (by linarith)] at hg
        exact (key a a' ha0 ha0' ha2 ha2' h hg').trans (le_abs_self _)
      · have hg' : α0 / T ^ 2 ≤ a - a' := by rwa [abs_of_pos (by linarith)] at hg
        have := key a' a ha0' ha0 ha2' ha2 h hg'
        rw [abs_sub_comm]; exact this.trans (le_abs_self _)
    · refine ⟨w2, hw2, ?_⟩
      unfold cL
      rw [inner_sub_right, inner_frame_w2 hw hw2 he hww2 hwe hw2e,
        inner_frame_w2 hw hw2 he hww2 hwe hw2e]
      exact hyg hy
  · refine ⟨w, hw, ?_⟩
    unfold cL
    rw [inner_sub_right, inner_frame_w hw hw2 he hww2 hwe hw2e,
      inner_frame_w hw hw2 he hww2 hwe hw2e]
    exact hxg hx

end NullGeo

section NullPair

variable (F0 : Measure (ℝ × V3)) [IsProbabilityMeasure F0] (m : ℝ)
variable {w w2 e : V3} (hw : ‖w‖ = 1) (hw2 : ‖w2‖ = 1) (he : ‖e‖ = 1) (hww2 : ⟪w, w2⟫ = 0)
  (hwe : ⟪w, e⟫ = 0) (hw2e : ⟪w2, e⟫ = 0)
include hw hw2 he hww2 hwe hw2e

/-- **One null-plane pair at positive width.** Centres with light-cone parameters (a, β) and
(2a, β/2) at the transverse point (x, y); deficit per unit norm at least a fixed multiple of β. -/
lemma pair_null (hm : 0 < m) {n : V3} (hn : ‖n‖ = 1) (hnw : ⟪n, w⟫ = 0) (c : ℝ)
    (hF0 : ∀ᵐ z ∂F0, z.1 = ⟪e, z.2⟫ + c) {s β ℓ x y a δ r : ℝ} (hs : s = 1 - ⟪n, e⟫)
    (hs0 : 0 < s) (hβ : β = (m ^ 2 + x ^ 2 + y ^ 2) / (4 * a)) (ha : 0 < a)
    (ha64 : a ≤ s * β / 64) (hy : |y| ≤ s * β / 32)
    (hH0 : Hmod F0 ((0 : ℝ), (2 * a) • e) < s ^ 3 / 144000 / 2)
    (hℓβ : ℓ ^ 2 * β ^ 2 ≤ s ^ 3 / 144000) (hδ : 0 < δ)
    (hrH : ∀ D : ℝ × V3, ‖D‖ < r → Hmod (widen F0 (1, -e) ℓ) D < s ^ 3 / 144000)
    (hδr : 2 * δ < r) (hβδ : 2534400 * δ / s ^ 4 ≤ 7 * β / 8) (hβsep : 4 * δ ≤ β) :
    ∃ v : Fin 2 → ℂ,
      0 < ∫ p, ‖orb δ ![cL w w2 e m x y a, cL w w2 e m x y (2 * a)] v p‖ ^ 2 ∧
      (omean (widen F0 (1, -e) ℓ) m n (orb δ ![cL w w2 e m x y a, cL w w2 e m x y (2 * a)] v)).re
        ≤ -((∫ p, tent δ p) * (∫ p, tent δ p) / (∫ p, tent δ p ^ 2)
            * (s ^ 4 / (7400 * (2 * (2 * π) ^ 3))) * (7 * β / 8))
          * ∫ p, ‖orb δ ![cL w w2 e m x y a, cL w w2 e m x y (2 * a)] v p‖ ^ 2 := by
  have hne1 : ⟪n, e⟫ ≤ 1 := (real_inner_le_norm n e).trans (by rw [hn, he]; norm_num)
  have hne2 : -1 ≤ ⟪n, e⟫ := by
    have h := abs_real_inner_le_norm n e
    rw [hn, he, one_mul] at h
    linarith [neg_abs_le ⟪n, e⟫]
  have hs2 : s ≤ 2 := by rw [hs]; linarith
  have hβ0 : 0 < β := by rw [hβ]; positivity
  have hne : ⟪n, e⟫ = 1 - s := by rw [hs]; ring
  obtain ⟨g, hg⟩ : ∃ g, g = ⟪n, w2⟫ := ⟨_, rfl⟩
  have hg1 : |g| ≤ 1 := by
    have h := abs_real_inner_le_norm n w2
    rw [hn, hw2, one_mul, ← hg] at h; exact h
  have hyg : |y * g| ≤ |y| := by
    rw [abs_mul]; exact mul_le_of_le_one_right (abs_nonneg _) hg1
  have hyg1 : y * g ≤ s * β / 32 := (le_abs_self _).trans (hyg.trans hy)
  have hyg2 : -(y * g) ≤ s * β / 32 := (neg_le_abs _).trans (hyg.trans hy)
  -- the two centres
  have hA : (m ^ 2 + x ^ 2 + y ^ 2) / (4 * (2 * a)) = β / 2 := by
    rw [hβ]; field_simp
  have hE1 : En m (cL w w2 e m x y a) = a + β := by
    rw [En_cL hw hw2 he hww2 hwe hw2e m ha, ← hβ]
  have hE2 : En m (cL w w2 e m x y (2 * a)) = 2 * a + β / 2 := by
    rw [En_cL hw hw2 he hww2 hwe hw2e m (by positivity), hA]
  have hL1 : lam m n (cL w w2 e m x y a) = (2 - s) * a + s * β - y * g := by
    unfold lam
    rw [hE1, inner_cL hw hw2 he hww2 hwe hw2e n hnw, ← hβ, ← hg, hne]; ring
  have hL2 : lam m n (cL w w2 e m x y (2 * a)) = 2 * ((2 - s) * a) + s * (β / 2) - y * g := by
    unfold lam
    rw [hE2, inner_cL hw hw2 he hww2 hwe hw2e n hnw, hA, ← hg, hne]; ring
  have ht0 : 0 ≤ (2 - s) * a := mul_nonneg (by linarith) ha.le
  have ht1 : (2 - s) * a ≤ 2 * a := by nlinarith
  have hsβ : 0 < s * β := mul_pos hs0 hβ0
  have hsβ2 : s * β ≤ 2 * β := by nlinarith
  have hdiff : cL w w2 e m x y a - cL w w2 e m x y (2 * a) = (β / 2 + a) • e := by
    unfold cL; rw [hA, ← hβ]; module
  have hsep : 2 * δ ≤ ‖cL w w2 e m x y a - cL w w2 e m x y (2 * a)‖ := by
    rw [hdiff, norm_smul, he, mul_one, Real.norm_eq_abs, abs_of_pos (by positivity)]
    linarith
  have hP : P4 m (cL w w2 e m x y a) - P4 m (cL w w2 e m x y (2 * a))
      = (β / 2 - a, (β / 2 + a) • e) := by
    simp only [P4, Prod.mk_sub_mk, hE1, hE2, hdiff]
    congr 1; ring
  obtain ⟨η, hηd⟩ : ∃ η : ℝ, η = s ^ 3 / 144000 := ⟨_, rfl⟩
  have hη : η ≤ 1 / 18000 := by
    have : s ^ 3 ≤ 2 ^ 3 := pow_le_pow_left₀ hs0.le hs2 3
    rw [hηd]; linarith
  have hG : 1 - s ^ 3 / 144000
      ≤ ‖Fhat (widen F0 (1, -e) ℓ) (P4 m (cL w w2 e m x y a) - P4 m (cL w w2 e m x y (2 * a)))‖ := by
    rw [← hηd, hP, norm_Fhat_widen]
    have hmk : mink (β / 2 - a, (β / 2 + a) • e) (1, -e) = β := by
      unfold mink
      simp only [inner_neg_right, real_inner_smul_left]
      rw [real_inner_self_eq_norm_sq, he]; ring
    rw [hmk]
    have hF := norm_Fhat_null_ge F0 e c hF0 (β / 2 - a, (β / 2 + a) • e)
    have hW : (β / 2 + a) • e - (β / 2 - a) • e = (2 * a) • e := by module
    dsimp only at hF
    rw [hW] at hF
    rw [← hηd] at hH0 hℓβ
    have hX : 1 - η / 2 ≤ ‖Fhat F0 (β / 2 - a, (β / 2 + a) • e)‖ :=
      le_trans (by linarith) hF
    have hY : 1 - η / 2 ≤ Real.exp (-(ℓ ^ 2 * β ^ 2 / 2)) := by
      have := Real.add_one_le_exp (-(ℓ ^ 2 * β ^ 2 / 2)); linarith
    have h0 : 0 ≤ 1 - η / 2 := by linarith
    have := mul_le_mul hX hY h0 (norm_nonneg _)
    linarith [sq_nonneg η]
  rw [hs] at hβδ hrH hG
  obtain ⟨v, hv1, hv2⟩ := final_null_gen (widen F0 (1, -e) ℓ) m n hm hn.le _ _ (s := 1 - ⟪n, e⟫)
    (u := 7 * β / 8) (by linarith) (by linarith) hδ (by positivity) hrH hδr hβδ hsep hE1 hE2 hL1 hL2
    (by rw [← hs]; linarith) (by rw [← hs]; linarith) (by rw [← hs]; linarith)
    (by rw [← hs]; linarith) (by linarith) (by linarith) (by linarith) (by linarith)
    (by rw [← hs]; linarith) hG
  rw [← hs] at hv2
  exact ⟨v, hv1, hv2⟩

end NullPair

section NullMain

variable (F0 : Measure (ℝ × V3)) [IsProbabilityMeasure F0] (m : ℝ)

set_option maxHeartbeats 1000000 in
/-- **Paper II, Theorem 2, null plane, oblique direction, positive width: lower rate.**
For an initial distribution supported on the null plane x⁰ = ⟪e, x⟫ + c, widened by a Gaussian
of width ℓ along the null normal (1, -e), and a direction n with ⟪n, e⟫ ≠ 1, some CAR state's
stress satisfies ⟨T⟩ ≤ -K/ℓ³ for all small ℓ (stacked light-cone sheets, ~ℓ⁻² pairs). -/
theorem thm2_rate_null_oblique (hm : 0 < m) (n : V3) (hn : ‖n‖ = 1) (e : V3) (he : ‖e‖ = 1)
    (hne : ⟪n, e⟫ ≠ 1) (c : ℝ) (hF0 : ∀ᵐ x ∂F0, x.1 = ⟪e, x.2⟫ + c) :
    ∃ K > 0, ∃ ℓ0 > 0, ∀ ℓ : ℝ, 0 < ℓ → ℓ ≤ ℓ0 →
      ∃ (σ : Type) (_ : Fintype σ) (_ : DecidableEq σ) (ψ : σ → V3 → ℂ),
        (∀ s, Continuous (ψ s) ∧ HasCompactSupport (ψ s)) ∧
        (∀ s t, ∫ p, conj (ψ s p) * ψ t p = if s = t then 1 else 0) ∧
        ∃ (X : Type) (_ : Fintype X) (_ : DecidableEq X)
          (S : FNE.CAR.CARSystem ((Empty ⊕ σ) ⊕ (Empty ⊕ Empty)) (Matrix X X ℂ))
          (ρ : FNE.CAR.State (Matrix X X ℂ)),
          S.HasCharge ρ (Fintype.card σ) ∧
          (ρ.ω (S.stress (Amat (widen F0 (1, -e) ℓ) m n (Sum.elim Empty.elim ψ))
              (Amat (widen F0 (1, -e) ℓ) m n
                (Sum.elim Empty.elim Empty.elim : Empty ⊕ Empty → V3 → ℂ))
              (Bmat (widen F0 (1, -e) ℓ) m n (Sum.elim Empty.elim ψ)
                (Sum.elim Empty.elim Empty.elim : Empty ⊕ Empty → V3 → ℂ)))).re
            ≤ -(K / ℓ ^ 3) := by
  have hne1 : ⟪n, e⟫ ≤ 1 := (real_inner_le_norm n e).trans (by rw [hn, he]; norm_num)
  obtain ⟨s, hsd⟩ : ∃ s : ℝ, s = 1 - ⟪n, e⟫ := ⟨_, rfl⟩
  have hs0 : 0 < s := by rw [hsd]; have := lt_of_le_of_ne hne1 hne; linarith
  have hη : 0 < s ^ 3 / 144000 := by positivity
  -- uniform modulus for all widths ℓ ≤ 1
  obtain ⟨r0, hr0, hr0H⟩ : ∃ r > 0, ∀ D : ℝ × V3, ‖D‖ < r → Hmod F0 D < s ^ 3 / 144000 / 2 := by
    obtain ⟨r, hr, h⟩ := Metric.continuous_iff.1 (continuous_Hmod F0) 0 (s ^ 3 / 144000 / 2)
      (by positivity)
    refine ⟨r, hr, fun D hD => ?_⟩
    have h' := h D (by rwa [dist_zero_right])
    rw [Real.dist_eq, Hmod_zero, sub_zero] at h'
    exact (le_abs_self _).trans_lt h'
  obtain ⟨r, hrd⟩ : ∃ r : ℝ, r = min r0 (s ^ 3 / 144000 / 4) := ⟨_, rfl⟩
  have hr : 0 < r := by rw [hrd]; exact lt_min hr0 (by positivity)
  have hrH : ∀ ℓ : ℝ, 0 < ℓ → ℓ ≤ 1 → ∀ D : ℝ × V3, ‖D‖ < r →
      Hmod (widen F0 (1, -e) ℓ) D < s ^ 3 / 144000 := by
    intro ℓ hℓ hℓ1 D hD
    have h1 := Hmod_widen_le F0 (1, -e) hℓ D
    have h2 := hr0H D (lt_of_lt_of_le hD (by rw [hrd]; exact min_le_left _ _))
    have h3 : |mink D (1, -e)| ≤ 2 * ‖D‖ := by
      unfold mink
      simp only [mul_one, inner_neg_right, sub_neg_eq_add]
      have ha := abs_add_le D.1 ⟪D.2, e⟫
      have hb : |D.1| ≤ ‖D‖ := (Real.norm_eq_abs D.1).symm ▸ norm_fst_le D
      have hc : |⟪D.2, e⟫| ≤ ‖D‖ := by
        have := abs_real_inner_le_norm D.2 e
        rw [he, mul_one] at this
        exact this.trans (norm_snd_le D)
      linarith
    have h4 : ‖D‖ < s ^ 3 / 144000 / 4 := lt_of_lt_of_le hD (by rw [hrd]; exact min_le_right _ _)
    have h5 : ℓ * |mink D (1, -e)| ≤ |mink D (1, -e)| := by
      have := abs_nonneg (mink D (1, -e)); nlinarith
    linarith
  obtain ⟨δ, hδd⟩ : ∃ δ : ℝ, δ = min (r / 4) (1 / 4) := ⟨_, rfl⟩
  have hδ : 0 < δ := by rw [hδd]; exact lt_min (by positivity) (by norm_num)
  have hδr : 2 * δ < r := by
    have : δ ≤ r / 4 := by rw [hδd]; exact min_le_left _ _
    linarith
  have hδq : δ ≤ 1 / 4 := by rw [hδd]; exact min_le_right _ _
  -- the sheet spacing α0
  obtain ⟨α0, hα0d⟩ : ∃ α0 : ℝ, α0 = min (r0 / 16) (1 / 64) := ⟨_, rfl⟩
  have hα0 : 0 < α0 := by rw [hα0d]; exact lt_min (by positivity) (by norm_num)
  have hα64 : α0 ≤ 1 / 64 := by rw [hα0d]; exact min_le_right _ _
  have hα16 : 16 * α0 ≤ r0 := by
    have : α0 ≤ r0 / 16 := by rw [hα0d]; exact min_le_left _ _
    linarith
  -- frame
  obtain ⟨w, hw, hwe, hnw⟩ := exists_perp e n
  obtain ⟨w2, hw2, hw2e, hww2⟩ := exists_perp e w
  -- thresholds
  obtain ⟨B, hBd⟩ : ∃ B : ℝ, B = max m (max (8 / s) (max (2534400 * δ / s ^ 4) 1)) := ⟨_, rfl⟩
  have hBm : m ≤ B := by rw [hBd]; exact le_max_left _ _
  have hB8 : 8 / s ≤ B := by rw [hBd]; exact (le_max_left _ _).trans (le_max_right _ _)
  have hBδ : 2534400 * δ / s ^ 4 ≤ B := by
    rw [hBd]; exact ((le_max_left _ _).trans (le_max_right _ _)).trans (le_max_right _ _)
  have hB1 : 1 ≤ B := by
    rw [hBd]; exact ((le_max_right _ _).trans (le_max_right _ _)).trans (le_max_right _ _)
  obtain ⟨A0, hA0d⟩ : ∃ A0 : ℝ, A0 = 2 * α0 * Real.sqrt (s ^ 3 / 144000) / 3 := ⟨_, rfl⟩
  have hA0 : 0 < A0 := by rw [hA0d]; have := Real.sqrt_pos.2 hη; positivity
  obtain ⟨κ1, hκ1d⟩ : ∃ κ1 : ℝ, κ1 = (∫ p, tent δ p) * (∫ p, tent δ p) / (∫ p, tent δ p ^ 2)
      * (s ^ 4 / (7400 * (2 * (2 * π) ^ 3))) := ⟨_, rfl⟩
  have hκ1 : 0 < κ1 := by
    rw [hκ1d]; have := integral_tent_pos hδ; have := integral_tent_sq_pos hδ; positivity
  refine ⟨κ1 * A0 ^ 3 / 64, by positivity, min 1 (A0 / (4 * (B + 1) ^ 2)),
    lt_min one_pos (by positivity), ?_⟩
  intro ℓ hℓ hℓ0
  have hℓ1 : ℓ ≤ 1 := hℓ0.trans (min_le_left _ _)
  have hℓB : ℓ ≤ A0 / (4 * (B + 1) ^ 2) := hℓ0.trans (min_le_right _ _)
  -- the lattice size T = ⌊√(A0/ℓ)⌋
  obtain ⟨q, hqd⟩ : ∃ q : ℝ, q = Real.sqrt (A0 / ℓ) := ⟨_, rfl⟩
  have hq0 : 0 ≤ q := by rw [hqd]; exact Real.sqrt_nonneg _
  have hq2 : q ^ 2 = A0 / ℓ := by rw [hqd]; exact Real.sq_sqrt (by positivity)
  have hqB : 2 * (B + 1) ≤ q := by
    have h1 : 4 * (B + 1) ^ 2 ≤ A0 / ℓ := by
      rw [le_div_iff₀ hℓ]
      have := (le_div_iff₀ (by positivity : (0 : ℝ) < 4 * (B + 1) ^ 2)).1 hℓB
      linarith
    have h2 := Real.sqrt_le_sqrt h1
    rwa [show 4 * (B + 1) ^ 2 = (2 * (B + 1)) ^ 2 by ring, Real.sqrt_sq (by positivity),
      ← hqd] at h2
  obtain ⟨T, hTd⟩ : ∃ T : ℕ, T = ⌊q⌋₊ := ⟨_, rfl⟩
  have hTle : (T : ℝ) ≤ q := by rw [hTd]; exact Nat.floor_le hq0
  have hTge : q - 1 < T := by rw [hTd]; have := Nat.lt_floor_add_one q; linarith
  have hTB : B ≤ T := by linarith
  have hT1 : (1 : ℝ) ≤ T := hB1.trans hTB
  have hTpos : (0 : ℝ) < T := by linarith
  have hmT : m ≤ T := hBm.trans hTB
  have hsT : 8 ≤ s * T := by
    have := (div_le_iff₀ hs0).1 (hB8.trans hTB); linarith
  have hδT : 2534400 * δ / s ^ 4 ≤ T := hBδ.trans hTB
  have hTq : q / 2 ≤ T := by linarith
  have hT2A : (T : ℝ) ^ 2 * ℓ ≤ A0 := by
    have h1 : (T : ℝ) ^ 2 ≤ q ^ 2 := pow_le_pow_left₀ (by positivity) hTle 2
    rw [hq2, le_div_iff₀ hℓ] at h1; exact h1
  have hT2q : A0 / (4 * ℓ) ≤ (T : ℝ) ^ 2 := by
    have h1 : (q / 2) ^ 2 ≤ (T : ℝ) ^ 2 := pow_le_pow_left₀ (by positivity) hTq 2
    rw [div_pow, hq2] at h1
    calc A0 / (4 * ℓ) = A0 / ℓ / 2 ^ 2 := by field_simp; ring
      _ ≤ _ := h1
  have hrHℓ := hrH ℓ hℓ hℓ1
  -- a-values of the sheets
  obtain ⟨Av, hAv⟩ : ∃ Av : ℕ → ℝ, Av = fun N : ℕ => α0 * (N : ℝ) / (T : ℝ) ^ 2 := ⟨_, rfl⟩
  have hT2 : (0 : ℝ) < (T : ℝ) ^ 2 := by positivity
  have hAvb : ∀ N : ℕ, T * T ≤ N → N ≤ 4 * (T * T) → α0 ≤ Av N ∧ Av N ≤ 4 * α0 := by
    intro N h1 h2
    have h1' : (T : ℝ) ^ 2 ≤ N := by rw [sq]; exact_mod_cast h1
    have h2' : (N : ℝ) ≤ 4 * (T : ℝ) ^ 2 := by rw [sq]; exact_mod_cast h2
    rw [hAv]; dsimp only
    constructor
    · rw [le_div_iff₀ hT2]; have := mul_le_mul_of_nonneg_left h1' hα0.le; linarith only [this]
    · rw [div_le_iff₀ hT2]; have := mul_le_mul_of_nonneg_left h2' hα0.le; linarith only [this]
  have hAv2 : ∀ k : ℕ, k < T * T → Av (T * T + k) ≤ 2 * α0 := by
    intro k hk
    have h' : ((T * T + k : ℕ) : ℝ) ≤ 2 * (T : ℝ) ^ 2 := by
      have : T * T + k ≤ 2 * (T * T) := by omega
      rw [sq]; exact_mod_cast this
    rw [hAv]; dsimp only
    rw [div_le_iff₀ hT2]; have := mul_le_mul_of_nonneg_left h' hα0.le; linarith only [this]
  -- the pairs
  have hpair : ∀ t : Fin T × Fin T × Fin (T * T), ∃ v : Fin 2 → ℂ,
      0 < ∫ p, ‖orb δ ![cL w w2 e m ((T : ℝ) + ((t.1 : ℕ) : ℝ)) ((t.2.1 : ℕ) : ℝ)
          (Av (T * T + (t.2.2 : ℕ))), cL w w2 e m ((T : ℝ) + ((t.1 : ℕ) : ℝ)) ((t.2.1 : ℕ) : ℝ)
          (Av (2 * (T * T + (t.2.2 : ℕ))))] v p‖ ^ 2 ∧
      (omean (widen F0 (1, -e) ℓ) m n (orb δ ![cL w w2 e m ((T : ℝ) + ((t.1 : ℕ) : ℝ))
          ((t.2.1 : ℕ) : ℝ) (Av (T * T + (t.2.2 : ℕ))), cL w w2 e m ((T : ℝ) + ((t.1 : ℕ) : ℝ))
          ((t.2.1 : ℕ) : ℝ) (Av (2 * (T * T + (t.2.2 : ℕ))))] v)).re
        ≤ -(κ1 * (T : ℝ) ^ 2) * ∫ p, ‖orb δ ![cL w w2 e m ((T : ℝ) + ((t.1 : ℕ) : ℝ))
          ((t.2.1 : ℕ) : ℝ) (Av (T * T + (t.2.2 : ℕ))), cL w w2 e m ((T : ℝ) + ((t.1 : ℕ) : ℝ))
          ((t.2.1 : ℕ) : ℝ) (Av (2 * (T * T + (t.2.2 : ℕ))))] v p‖ ^ 2 := by
    intro t
    have hi : ((t.1 : ℕ) : ℝ) ≤ T := by exact_mod_cast t.1.isLt.le
    have hj : ((t.2.1 : ℕ) : ℝ) ≤ T := by exact_mod_cast t.2.1.isLt.le
    have hi0 : (0 : ℝ) ≤ ((t.1 : ℕ) : ℝ) := Nat.cast_nonneg _
    have hj0 : (0 : ℝ) ≤ ((t.2.1 : ℕ) : ℝ) := Nat.cast_nonneg _
    have hk : (t.2.2 : ℕ) < T * T := t.2.2.isLt
    have h2a : Av (2 * (T * T + (t.2.2 : ℕ))) = 2 * Av (T * T + (t.2.2 : ℕ)) := by
      rw [hAv]; dsimp only; push_cast; ring
    rw [h2a]
    obtain ⟨x, hxd⟩ : ∃ x : ℝ, x = (T : ℝ) + ((t.1 : ℕ) : ℝ) := ⟨_, rfl⟩
    obtain ⟨y, hyd⟩ : ∃ y : ℝ, y = ((t.2.1 : ℕ) : ℝ) := ⟨_, rfl⟩
    obtain ⟨a, had⟩ : ∃ a : ℝ, a = Av (T * T + (t.2.2 : ℕ)) := ⟨_, rfl⟩
    rw [← hxd, ← hyd, ← had]
    obtain ⟨ha1, -⟩ := hAvb (T * T + (t.2.2 : ℕ)) (by omega) (by omega)
    have ha2 := hAv2 _ hk
    rw [← had] at ha1 ha2
    have ha : 0 < a := by linarith
    obtain ⟨β, hβd⟩ : ∃ β : ℝ, β = (m ^ 2 + x ^ 2 + y ^ 2) / (4 * a) := ⟨_, rfl⟩
    have h4 : 4 * a * β = m ^ 2 + x ^ 2 + y ^ 2 := by rw [hβd]; field_simp
    have hβ0 : 0 ≤ β := by rw [hβd]; positivity
    have hx1 : (T : ℝ) ≤ x := by rw [hxd]; linarith
    have hx2 : x ≤ 2 * T := by rw [hxd]; linarith
    have hy0 : 0 ≤ y := by rw [hyd]; exact hj0
    have hy1 : y ≤ T := by rw [hyd]; exact hj
    -- β between 8 T² and 3 T²/(2 α0)
    have hTT : (T : ℝ) ^ 2 ≤ x ^ 2 := by
      have := mul_le_mul hx1 hx1 hTpos.le (by linarith); nlinarith only [this]
    have hβlo : 8 * (T : ℝ) ^ 2 ≤ β := by
      have h0 := mul_le_mul_of_nonneg_right ha2 hβ0
      have h1 : (T : ℝ) ^ 2 ≤ 8 * α0 * β := by
        nlinarith only [h4, h0, sq_nonneg m, sq_nonneg y, hTT]
      have h2 := mul_le_mul_of_nonneg_right hα64 hβ0
      linarith only [h1, h2]
    have hβhi : β * (4 * α0) ≤ 6 * (T : ℝ) ^ 2 := by
      have h0 := mul_le_mul_of_nonneg_right ha1 hβ0
      have hm2 := mul_le_mul hmT hmT hm.le hTpos.le
      have hx2' := mul_le_mul hx2 hx2 (by linarith) (by linarith)
      have hy2 := mul_le_mul hy1 hy1 hy0 hTpos.le
      nlinarith only [h4, h0, hm2, hx2', hy2]
    have hT2T : (T : ℝ) ≤ (T : ℝ) ^ 2 := by nlinarith only [hT1]
    have hβT : (T : ℝ) ≤ β := by linarith only [hβlo, hT2T]
    have hsβ : 64 * (T : ℝ) ≤ s * β := by
      have h0 := mul_le_mul_of_nonneg_left hβlo hs0.le
      nlinarith only [h0, hsT, hTpos]
    -- the conditions of pair_null
    have ha64 : a ≤ s * β / 64 := by linarith only [hsβ, ha2, hα64, hT1]
    have hy : |y| ≤ s * β / 32 := by rw [abs_of_nonneg hy0]; linarith only [hsβ, hy1, hTpos]
    have hH0 : Hmod F0 ((0 : ℝ), (2 * a) • e) < s ^ 3 / 144000 / 2 := by
      apply hr0H
      have : ‖((0 : ℝ), (2 * a) • e)‖ = 2 * a := by
        rw [Prod.norm_def]
        simp [norm_smul, he, abs_of_pos ha]
        exact ha.le
      rw [this]; linarith only [ha2, hα16, hα0]
    have hℓβ : ℓ ^ 2 * β ^ 2 ≤ s ^ 3 / 144000 := by
      have hsq := Real.sqrt_nonneg (s ^ 3 / 144000)
      have h1 : ℓ * β * (4 * α0) ≤ Real.sqrt (s ^ 3 / 144000) * (4 * α0) := by
        have h5 : ℓ * (β * (4 * α0)) ≤ ℓ * (6 * (T : ℝ) ^ 2) :=
          mul_le_mul_of_nonneg_left hβhi hℓ.le
        have h6 : (T : ℝ) ^ 2 * ℓ ≤ 2 * α0 * Real.sqrt (s ^ 3 / 144000) / 3 := by
          rw [← hA0d]; exact hT2A
        nlinarith only [h5, h6]
      have h2 : ℓ * β ≤ Real.sqrt (s ^ 3 / 144000) :=
        le_of_mul_le_mul_right h1 (by positivity)
      have h3 := pow_le_pow_left₀ (by positivity) h2 2
      rw [Real.sq_sqrt hη.le] at h3
      nlinarith only [h3]
    have hβδ : 2534400 * δ / s ^ 4 ≤ 7 * β / 8 := by linarith only [hδT, hβlo, hT2T, hTpos]
    have hβsep : 4 * δ ≤ β := by linarith only [hδq, hβT, hT1]
    have h := pair_null F0 m hw hw2 he hww2 hwe hw2e hm hn hnw c hF0 hsd hs0 hβd ha ha64 hy hH0
      hℓβ hδ hrHℓ hδr hβδ hβsep
    rw [← hκ1d] at h
    obtain ⟨v, hv1, hv2⟩ := h
    refine ⟨v, hv1, hv2.trans ?_⟩
    have hb : κ1 * (T : ℝ) ^ 2 ≤ κ1 * (7 * β / 8) :=
      mul_le_mul_of_nonneg_left (by linarith only [hβlo, hT2]) hκ1.le
    have := mul_le_mul_of_nonneg_right hb hv1.le
    linarith only [this]
  choose v hv using hpair
  obtain ⟨φ, hφ⟩ : ∃ φ : Fin T × Fin T × Fin (T * T) → V3 → ℂ,
      φ = fun t => orb δ ![cL w w2 e m ((T : ℝ) + ((t.1 : ℕ) : ℝ)) ((t.2.1 : ℕ) : ℝ)
          (Av (T * T + (t.2.2 : ℕ))), cL w w2 e m ((T : ℝ) + ((t.1 : ℕ) : ℝ)) ((t.2.1 : ℕ) : ℝ)
          (Av (2 * (T * T + (t.2.2 : ℕ))))] (v t) := ⟨_, rfl⟩
  -- every point in the support of a pair orbital is near one lattice centre
  have hnear : ∀ t p, φ t p ≠ 0 → ∃ N : ℕ, (N = T * T + (t.2.2 : ℕ) ∨
      N = 2 * (T * T + (t.2.2 : ℕ))) ∧
      ‖p - cL w w2 e m ((T : ℝ) + ((t.1 : ℕ) : ℝ)) ((t.2.1 : ℕ) : ℝ) (Av N)‖ < δ := by
    intro t p h
    rw [hφ] at h
    rcases orb_ne_zero h with h | h
    · exact ⟨_, Or.inl rfl, by simpa using h⟩
    · exact ⟨_, Or.inr rfl, by simpa using h⟩
  have hdisj : ∀ t t' p, t ≠ t' → φ t p = 0 ∨ φ t' p = 0 := by
    intro t t' p htt
    by_contra hcon
    rw [not_or] at hcon
    obtain ⟨N, hN, hp⟩ := hnear t p hcon.1
    obtain ⟨N', hN', hp'⟩ := hnear t' p hcon.2
    have hk := t.2.2.isLt
    have hk' := t'.2.2.isLt
    have hNb : T * T ≤ N ∧ N ≤ 4 * (T * T) := by omega
    have hNb' : T * T ≤ N' ∧ N' ≤ 4 * (T * T) := by omega
    obtain ⟨ha1, ha2⟩ := hAvb N hNb.1 hNb.2
    obtain ⟨ha1', ha2'⟩ := hAvb N' hNb'.1 hNb'.2
    have hA : (T : ℝ) ^ 2 ≤ m ^ 2 + ((T : ℝ) + ((t.1 : ℕ) : ℝ)) ^ 2 + ((t.2.1 : ℕ) : ℝ) ^ 2 := by
      have : (0 : ℝ) ≤ ((t.1 : ℕ) : ℝ) := Nat.cast_nonneg _
      nlinarith [sq_nonneg m, sq_nonneg ((t.2.1 : ℕ) : ℝ)]
    have hxg : (T : ℝ) + ((t.1 : ℕ) : ℝ) ≠ (T : ℝ) + ((t'.1 : ℕ) : ℝ) →
        1 ≤ |(T : ℝ) + ((t.1 : ℕ) : ℝ) - ((T : ℝ) + ((t'.1 : ℕ) : ℝ))| := by
      intro h
      rw [show (T : ℝ) + ((t.1 : ℕ) : ℝ) - ((T : ℝ) + ((t'.1 : ℕ) : ℝ))
        = ((t.1 : ℕ) : ℝ) - ((t'.1 : ℕ) : ℝ) by ring]
      exact nat_sep (fun h' => h (by rw [h']))
    have hyg : ((t.2.1 : ℕ) : ℝ) ≠ ((t'.2.1 : ℕ) : ℝ) →
        1 ≤ |((t.2.1 : ℕ) : ℝ) - ((t'.2.1 : ℕ) : ℝ)| :=
      fun h => nat_sep (fun h' => h (by rw [h']))
    have hag : Av N ≠ Av N' → α0 / (T : ℝ) ^ 2 ≤ |Av N - Av N'| := by
      intro h
      have hNN : N ≠ N' := fun h' => h (by rw [h'])
      rw [hAv]; dsimp only
      rw [show α0 * (N : ℝ) / (T : ℝ) ^ 2 - α0 * (N' : ℝ) / (T : ℝ) ^ 2
        = α0 / (T : ℝ) ^ 2 * ((N : ℝ) - N') by ring, abs_mul,
        abs_of_pos (by positivity : 0 < α0 / (T : ℝ) ^ 2)]
      exact le_mul_of_one_le_right (by positivity) (nat_sep hNN)
    have hne' : ((T : ℝ) + ((t.1 : ℕ) : ℝ), ((t.2.1 : ℕ) : ℝ), Av N)
        ≠ ((T : ℝ) + ((t'.1 : ℕ) : ℝ), ((t'.2.1 : ℕ) : ℝ), Av N') := by
      intro hh
      simp only [Prod.mk.injEq] at hh
      obtain ⟨h1, h2, h3⟩ := hh
      have hi : (t.1 : ℕ) = t'.1 := by exact_mod_cast add_left_cancel h1
      have hj : (t.2.1 : ℕ) = t'.2.1 := by exact_mod_cast h2
      have hNN : N = N' := by
        rw [hAv] at h3; dsimp only at h3
        have h4 := mul_left_cancel₀ hα0.ne' ((div_left_inj₀ hT2.ne').1 h3)
        exact_mod_cast h4
      have hkk : (t.2.2 : ℕ) = t'.2.2 := by
        generalize T * T = K at *
        omega
      exact htt (Prod.ext (Fin.ext hi) (Prod.ext (Fin.ext hj) (Fin.ext hkk)))
    obtain ⟨u, hu, hsep⟩ := sep_cL hw hw2 he hww2 hwe hw2e m hα0 hα64 hTpos ha1 ha2 ha1' ha2' hA
      hxg hyg hag hne'
    exact far_apart hu hsep hδq hp hp'
  obtain ⟨ψ, hψc, hψo, X, h1, h2, S, ρ, hq, hmean⟩ :=
    slater_pack (widen F0 (1, -e) ℓ) m n φ
      (fun t => by rw [hφ]; exact ⟨continuous_orb _ _ _, hasCompactSupport_orb _ _ _⟩)
      (fun t => by rw [hφ]; exact (hv t).1) (fun _ => κ1 * (T : ℝ) ^ 2)
      (fun t => by rw [hφ]; exact (hv t).2) hdisj
  refine ⟨Fin T × Fin T × Fin (T * T), inferInstance, inferInstance, ψ, hψc, hψo, X, h1, h2, S,
    ρ, hq, hmean.trans ?_⟩
  rw [Finset.sum_const, Finset.card_univ, Fintype.card_prod, Fintype.card_prod, Fintype.card_fin,
    Fintype.card_fin, nsmul_eq_mul, neg_le_neg_iff]
  push_cast
  have hT6 : (A0 / (4 * ℓ)) ^ 3 ≤ ((T : ℝ) ^ 2) ^ 3 := pow_le_pow_left₀ (by positivity) hT2q 3
  calc κ1 * A0 ^ 3 / 64 / ℓ ^ 3 = κ1 * (A0 / (4 * ℓ)) ^ 3 := by field_simp; ring
    _ ≤ κ1 * ((T : ℝ) ^ 2) ^ 3 := mul_le_mul_of_nonneg_left hT6 hκ1.le
    _ = (T : ℝ) * ((T : ℝ) * ((T : ℝ) * T)) * (κ1 * (T : ℝ) ^ 2) := by ring

end NullMain

end FNE.PaperIIKernel
