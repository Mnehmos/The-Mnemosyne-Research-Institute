/-
# Paper II (draft 2.5), Theorem 2: timelike plane, oblique direction, zero normal width

Let F be a spacetime probability measure carried by a timelike plane ⟪ν, x⟫ = c (ν a unit
spatial normal), and let the null direction n be oblique: ⟪n, ν⟫ ≠ 0. Then the one-particle
quadratic form of kernel (1) is unbounded below on continuous compactly supported orbitals
(`thm2_timelike_oblique`), and every charge-one CAR state model built on such an orbital has
arbitrarily negative stress mean (`thm2_timelike_state`).

Construction (the paper's "two sheets at identical measured centres", made explicit): choose a
unit z ⟂ ν, n and centres c± = y(z ± ν). They have equal energy E = √(m² + 2y²), so their
four-momentum difference (0, 2yν) is normal to the plane and |F̂| = 1 there, while
λ± = E ∓ y⟪n,ν⟫ differ. The 2×2 centre matrix then has negative determinant
-4λ₊λ₋y²⟪n,ν⟫²/(E²C²) and the vector (-A₊₋, A₊₊) gives a negative form of order E³. Tent
packets of a fixed small width δ keep the sign by `two_box` and `Aker_pert`, and the deficit per
unit norm grows linearly in E as y → ∞ ("at zero width one box pair suffices as E → ∞").
-/
import FNE.PaperIIThm2Box

open MeasureTheory Filter Topology Real ComplexConjugate
open scoped InnerProductSpace RealInnerProductSpace

noncomputable section

set_option linter.unusedSectionVars false

namespace FNE.PaperIIKernel

/-- In R³ there is a unit vector orthogonal to any two given vectors. -/
lemma exists_perp (ν n : V3) : ∃ z : V3, ‖z‖ = 1 ∧ ⟪z, ν⟫ = 0 ∧ ⟪n, z⟫ = 0 := by
  classical
  set K : Submodule ℝ V3 := Submodule.span ℝ ((({ν, n} : Finset V3)) : Set V3) with hK
  have h1 : Module.finrank ℝ K ≤ 2 :=
    (finrank_span_finset_le_card ({ν, n} : Finset V3)).trans Finset.card_le_two
  have h2 : Module.finrank ℝ K + Module.finrank ℝ Kᗮ = 3 := by
    rw [K.finrank_add_finrank_orthogonal, finrank_euclideanSpace_fin]
  obtain ⟨w, hw⟩ := (Module.finrank_pos_iff_exists_ne_zero (R := ℝ) (M := Kᗮ)).1 (by omega)
  have hw0 : (w : V3) ≠ 0 := fun h => hw (Subtype.ext h)
  have hmem := (Submodule.mem_orthogonal K (w : V3)).1 w.2
  have hν : ⟪ν, (w : V3)⟫ = 0 := hmem ν (Submodule.subset_span (by simp))
  have hn : ⟪n, (w : V3)⟫ = 0 := hmem n (Submodule.subset_span (by simp))
  refine ⟨‖(w : V3)‖⁻¹ • (w : V3), norm_smul_inv_norm hw0, ?_, ?_⟩
  · rw [real_inner_smul_left, real_inner_comm, hν, mul_zero]
  · rw [real_inner_smul_right, hn, mul_zero]

variable (F : Measure (ℝ × V3)) [IsProbabilityMeasure F] (m : ℝ) (n : V3)

/-- Diagonal of kernel (1): A(p,p) = 2λ_p²/(E_p C), C = 2(2π)³. -/
lemma Aker_self (hm : 0 < m) (hn : ‖n‖ ≤ 1) (p : V3) :
    Aker F m n p p = ((2 * lam m n p ^ 2 / (En m p * (2 * (2 * π) ^ 3)) : ℝ) : ℂ) := by
  unfold Aker
  rw [sub_self, Fhat_zero, mul_one, pref_eq, Real.sqrt_mul_self (xr_pos hm hn p).le]
  congr 1
  unfold xr
  have := En_pos m hm p
  field_simp
  ring

/-- Modulus of kernel (1). -/
lemma norm_Aker_sq (hm : 0 < m) (hn : ‖n‖ ≤ 1) (p q : V3) :
    ‖Aker F m n p q‖ ^ 2 = (lam m n p + lam m n q) ^ 2 * (xr m n p * xr m n q)
      / (2 * (2 * π) ^ 3) ^ 2 * ‖Fhat F (P4 m p - P4 m q)‖ ^ 2 := by
  unfold Aker
  rw [norm_mul, Complex.norm_real, Real.norm_eq_abs, mul_pow, sq_abs, pref_eq, mul_pow, div_pow,
    Real.sq_sqrt (mul_pos (xr_pos hm hn p) (xr_pos hm hn q)).le]
  ring

section Centres

variable {z ν : V3} (hz : ‖z‖ = 1) (hν : ‖ν‖ = 1) (hzν : ⟪z, ν⟫ = 0) (hnz : ⟪n, z⟫ = 0)
include hz hν hzν

lemma norm_sq_cplus (y : ℝ) : ‖y • (z + ν)‖ ^ 2 = 2 * y ^ 2 := by
  rw [norm_smul, mul_pow, Real.norm_eq_abs, sq_abs, norm_add_sq_real, hz, hν, hzν]; ring

lemma norm_sq_cminus (y : ℝ) : ‖y • (z - ν)‖ ^ 2 = 2 * y ^ 2 := by
  rw [norm_smul, mul_pow, Real.norm_eq_abs, sq_abs, norm_sub_sq_real, hz, hν, hzν]; ring

lemma En_cplus_sq (y : ℝ) : En m (y • (z + ν)) ^ 2 = m ^ 2 + 2 * y ^ 2 := by
  unfold En; rw [Real.sq_sqrt (by positivity), norm_sq_cplus hz hν hzν]

lemma En_cminus_eq (y : ℝ) : En m (y • (z - ν)) = En m (y • (z + ν)) := by
  unfold En; rw [norm_sq_cplus hz hν hzν, norm_sq_cminus hz hν hzν]

omit hz hν hzν in
lemma cdiff (y : ℝ) : y • (z + ν) - y • (z - ν) = (2 * y) • ν := by
  rw [← smul_sub, add_sub_sub_cancel, ← two_smul ℝ ν, smul_smul, mul_comm]

include hnz

lemma lam_cplus (y : ℝ) : lam m n (y • (z + ν)) = En m (y • (z + ν)) - y * ⟪n, ν⟫ := by
  unfold lam; rw [real_inner_smul_right, inner_add_right, hnz, zero_add]

lemma lam_cminus (y : ℝ) : lam m n (y • (z - ν)) = En m (y • (z + ν)) + y * ⟪n, ν⟫ := by
  unfold lam; rw [En_cminus_eq m hz hν hzν, real_inner_smul_right, inner_sub_right, hnz]; ring

end Centres


/-- The 2×2 double sum against a kernel with prescribed centre values is `form2`. -/
lemma sum2_eq_form2 (K : V3 → V3 → ℂ) (c0 c1 : V3) (a d : ℝ) (b : ℂ) (h00 : K c0 c0 = a)
    (h11 : K c1 c1 = d) (h01 : K c0 c1 = b) (h10 : K c1 c0 = conj b) (v : Fin 2 → ℂ) :
    ∑ i, ∑ j, conj (v i) * v j * K (![c0, c1] i) (![c0, c1] j)
      = FNE.PaperIIDetTest.form2 a d b v := by
  simp only [Fin.sum_univ_two, Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.head_cons,
    h00, h11, h01, h10, FNE.PaperIIDetTest.form2]
  ring

/-- Assembly: a two-box orbital whose centre form is ≤ -X and whose box error is ≤ X/2 has
mean ≤ -M‖φ‖². -/
lemma assemble (hm : 0 < m) {δ ε X : ℝ} (hδ : 0 < δ) (c : Fin 2 → V3) (v : Fin 2 → ℂ)
    (hb : ∀ i j p q, ‖p - c i‖ < δ → ‖q - c j‖ < δ →
      ‖Aker F m n p q - Aker F m n (c i) (c j)‖ ≤ ε)
    (hsep : 2 * δ ≤ ‖c 0 - c 1‖)
    (hS : (∑ i, ∑ j, conj (v i) * v j * Aker F m n (c i) (c j)).re ≤ -X)
    (hε : ε * (∑ i, ‖v i‖) ^ 2 ≤ X / 2) (hv : 0 < ‖v 0‖ ^ 2 + ‖v 1‖ ^ 2) (M : ℝ)
    (hM : |M| * ((‖v 0‖ ^ 2 + ‖v 1‖ ^ 2) * ∫ p, tent δ p ^ 2)
      ≤ ((∫ p, tent δ p) * ∫ p, tent δ p) * (X / 2)) :
    ∃ φ : V3 → ℂ, Continuous φ ∧ HasCompactSupport φ ∧ 0 < ∫ p, ‖φ p‖ ^ 2 ∧
      (omean F m n φ).re ≤ -M * ∫ p, ‖φ p‖ ^ 2 := by
  refine ⟨orb δ c v, continuous_orb δ c v, hasCompactSupport_orb δ c v, ?_, ?_⟩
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

lemma num_ReS {E C Lp Lm y k : ℝ} (hE : 0 < E) (hC : 0 < C) (hLp : E / 4 ≤ Lp)
    (hLm : E / 4 ≤ Lm) (hy : E ^ 2 ≤ 3 * y ^ 2) :
    2 * Lp ^ 2 / (E * C) * (-(4 * (Lp * Lm) * y ^ 2 * k ^ 2) / (E ^ 2 * C ^ 2))
      ≤ -(E ^ 3 * k ^ 2 / (96 * C ^ 3)) := by
  have hLp0 : 0 < Lp := by linarith
  have hLm0 : 0 < Lm := by linarith
  have e : 2 * Lp ^ 2 / (E * C) * (-(4 * (Lp * Lm) * y ^ 2 * k ^ 2) / (E ^ 2 * C ^ 2))
      = -((8 * Lp ^ 3 * Lm * y ^ 2) * k ^ 2 / (E ^ 3 * C ^ 3)) := by
    field_simp; ring
  rw [e, neg_le_neg_iff, div_le_div_iff₀ (by positivity) (by positivity)]
  have h1 : (E / 4) ^ 3 ≤ Lp ^ 3 := pow_le_pow_left₀ (by positivity) hLp 3
  have h2 : (E / 4) ^ 3 * (E / 4) ≤ Lp ^ 3 * Lm := mul_le_mul h1 hLm (by positivity) (by positivity)
  have h3 : (E / 4) ^ 3 * (E / 4) * (E ^ 2 / 3) ≤ Lp ^ 3 * Lm * y ^ 2 :=
    mul_le_mul h2 (by linarith) (by positivity) (by positivity)
  have hk : 0 ≤ k ^ 2 := sq_nonneg k
  have h4 : E ^ 6 * k ^ 2 ≤ 96 * (8 * Lp ^ 3 * Lm * y ^ 2) * k ^ 2 := by
    apply mul_le_mul_of_nonneg_right _ hk; nlinarith
  have hC3 : 0 < C ^ 3 := by positivity
  calc E ^ 3 * k ^ 2 * (E ^ 3 * C ^ 3) = (E ^ 6 * k ^ 2) * C ^ 3 := by ring
    _ ≤ (96 * (8 * Lp ^ 3 * Lm * y ^ 2) * k ^ 2) * C ^ 3 := mul_le_mul_of_nonneg_right h4 hC3.le
    _ = 8 * Lp ^ 3 * Lm * y ^ 2 * k ^ 2 * (96 * C ^ 3) := by ring

lemma num_eps {E C δ k nb a : ℝ} (hE : 0 < E) (hC : 0 < C) (hδ : 0 ≤ δ) (hk : 0 < k ^ 2)
    (hnb0 : 0 ≤ nb) (hnb : nb ≤ 2 * E / C) (ha0 : 0 ≤ a) (ha : a ≤ 8 * E / C)
    (hyA : 5222400 * δ / k ^ 2 ≤ E) :
    (136 * δ + 8 * E * (k ^ 2 / 307200)) / C * (nb + a) ^ 2
      ≤ E ^ 3 * k ^ 2 / (96 * C ^ 3) / 2 := by
  have hs : nb + a ≤ 10 * E / C := by
    calc nb + a ≤ 2 * E / C + 8 * E / C := add_le_add hnb ha
      _ = 10 * E / C := by ring
  have hs2 : (nb + a) ^ 2 ≤ (10 * E / C) ^ 2 := pow_le_pow_left₀ (by positivity) hs 2
  have hδk : 5222400 * δ ≤ E * k ^ 2 := by rwa [div_le_iff₀ hk] at hyA
  have hnum : (136 * δ + 8 * E * (k ^ 2 / 307200)) * (100 * E ^ 2) ≤ E ^ 3 * k ^ 2 / 192 := by
    nlinarith [sq_nonneg E]
  calc (136 * δ + 8 * E * (k ^ 2 / 307200)) / C * (nb + a) ^ 2
      ≤ (136 * δ + 8 * E * (k ^ 2 / 307200)) / C * (10 * E / C) ^ 2 :=
        mul_le_mul_of_nonneg_left hs2 (by positivity)
    _ = (136 * δ + 8 * E * (k ^ 2 / 307200)) * (100 * E ^ 2) / C ^ 3 := by field_simp; ring
    _ ≤ E ^ 3 * k ^ 2 / 192 / C ^ 3 := div_le_div_of_nonneg_right hnum (by positivity)
    _ = E ^ 3 * k ^ 2 / (96 * C ^ 3) / 2 := by field_simp; ring

lemma num_M {E C k I J nb2 a M : ℝ} (hE : 0 < E) (hC : 0 < C) (hk : 0 < k ^ 2) (hI : 0 < I)
    (hJ : 0 < J) (hnb : nb2 ≤ 4 * E ^ 2 / C ^ 2) (ha0 : 0 ≤ a) (ha : a ≤ 8 * E / C)
    (hyB : 13056 * |M| * J * C / (I ^ 2 * k ^ 2) ≤ E) :
    |M| * ((nb2 + a ^ 2) * J) ≤ (I * I) * (E ^ 3 * k ^ 2 / (96 * C ^ 3) / 2) := by
  have ha2 : a ^ 2 ≤ (8 * E / C) ^ 2 := pow_le_pow_left₀ ha0 ha 2
  have hN : nb2 + a ^ 2 ≤ 68 * E ^ 2 / C ^ 2 := by
    have : (8 * E / C) ^ 2 = 64 * E ^ 2 / C ^ 2 := by ring
    have : 4 * E ^ 2 / C ^ 2 + 64 * E ^ 2 / C ^ 2 = 68 * E ^ 2 / C ^ 2 := by ring
    linarith
  have hB : 13056 * |M| * J * C ≤ E * (I ^ 2 * k ^ 2) := by
    rwa [div_le_iff₀ (by positivity)] at hyB
  have hM0 := abs_nonneg M
  calc |M| * ((nb2 + a ^ 2) * J) ≤ |M| * (68 * E ^ 2 / C ^ 2 * J) :=
        mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_right hN hJ.le) hM0
    _ = (13056 * |M| * J * C) * E ^ 2 / (192 * C ^ 3) := by field_simp; ring
    _ ≤ (E * (I ^ 2 * k ^ 2)) * E ^ 2 / (192 * C ^ 3) := by
        gcongr
    _ = (I * I) * (E ^ 3 * k ^ 2 / (96 * C ^ 3) / 2) := by field_simp; ring


lemma num_box {δ E η Li Lj Hh : ℝ} (hδ : 0 ≤ δ) (hE : 0 < E) (hLi0 : 0 ≤ Li) (hLi : Li ≤ 2 * E)
    (hLj0 : 0 ≤ Lj) (hLj : Lj ≤ 2 * E) (hH0 : 0 ≤ Hh) (hH : Hh ≤ η) :
    8 * δ + (Li + Lj) * (4 * δ * (1 / E + 1 / E) / (1 / 4) + 2 * Hh) ≤ 136 * δ + 8 * E * η := by
  have e : 4 * δ * (1 / E + 1 / E) / (1 / 4) = 32 * δ / E := by field_simp; ring
  rw [e]
  have hL0 : 0 ≤ Li + Lj := by linarith
  have hL4 : Li + Lj ≤ 4 * E := by linarith
  have hA : (Li + Lj) * (32 * δ / E) ≤ 128 * δ := by
    rw [mul_div_assoc', div_le_iff₀ hE]; nlinarith
  have hB : (Li + Lj) * (2 * Hh) ≤ 8 * E * η := by
    have h1 : (Li + Lj) * (2 * Hh) ≤ (4 * E) * (2 * Hh) :=
      mul_le_mul_of_nonneg_right hL4 (by linarith)
    have h2 : (4 * E) * (2 * Hh) ≤ (4 * E) * (2 * η) :=
      mul_le_mul_of_nonneg_left (by linarith) (by linarith)
    linarith
  linarith

/-- Final estimate for the timelike oblique case, stated with plain variables. -/
lemma final_step (hm : 0 < m) (hn1 : ‖n‖ ≤ 1) (cp cm : V3) {E Lp Lm y κ C δ r I J a d : ℝ}
    {b : ℂ} (hEm : En m cm = E) (hEp : En m cp = E) (hLpd : lam m n cp = Lp)
    (hLp1 : E / 4 ≤ Lp) (hLp2 : Lp ≤ 2 * E) (hLm1 : E / 4 ≤ Lm) (hLm2 : Lm ≤ 2 * E)
    (hLmd : lam m n cm = Lm) (hE : 0 < E) (hE3 : E ^ 2 ≤ 3 * y ^ 2)
    (hLL : Lp * Lm = E ^ 2 - y ^ 2 * κ ^ 2) (hκ2 : 0 < κ ^ 2) (hC : C = 2 * (2 * π) ^ 3)
    (hδ : 0 < δ) (hrH : ∀ D : ℝ × V3, ‖D‖ < r → Hmod F D < κ ^ 2 / 307200) (hδr : 2 * δ < r)
    (hI : I = ∫ p, tent δ p) (hJ : J = ∫ p, tent δ p ^ 2)
    (hyAE : 5222400 * δ / κ ^ 2 ≤ E) {M : ℝ}
    (hyBE : 13056 * |M| * J * C / (I ^ 2 * κ ^ 2) ≤ E) (hsep0 : 2 * δ ≤ ‖cp - cm‖)
    (hadef : a = 2 * Lp ^ 2 / (E * C)) (hddef : d = 2 * Lm ^ 2 / (E * C))
    (hbdef : b = Aker F m n cp cm) (hKpp : Aker F m n cp cp = (a : ℂ))
    (hKmm : Aker F m n cm cm = (d : ℂ)) (hKmp : Aker F m n cm cp = conj b)
    (hb2 : Complex.normSq b = 4 * Lp * Lm / C ^ 2)
    (hdet : a * d - Complex.normSq b = -(4 * (Lp * Lm) * y ^ 2 * κ ^ 2) / (E ^ 2 * C ^ 2))
    (hdetneg : a * d - Complex.normSq b < 0) (ha : 0 < a) :
    ∃ φ : V3 → ℂ, Continuous φ ∧ HasCompactSupport φ ∧ 0 < ∫ p, ‖φ p‖ ^ 2 ∧
      (omean F m n φ).re ≤ -M * ∫ p, ‖φ p‖ ^ 2 := by
  have hCp : 0 < C := by rw [hC]; positivity
  have hIp : 0 < I := hI ▸ integral_tent_pos hδ
  have hJp : 0 < J := hJ ▸ integral_tent_sq_pos hδ
  obtain ⟨hform, -⟩ := FNE.PaperIIDetTest.neg_form a d b ha hdetneg
  have hS := sum2_eq_form2 (Aker F m n) cp cm a d b hKpp hKmm hbdef.symm hKmp ![-b, (a : ℂ)]
  -- bounds on centre data
  have hnb2 : Complex.normSq b ≤ 4 * E ^ 2 / C ^ 2 := by
    have hLE : Lp * Lm ≤ E ^ 2 := by
      rw [hLL]; have := mul_nonneg (sq_nonneg y) (sq_nonneg κ); linarith
    rw [hb2]
    have h4 : 4 * Lp * Lm ≤ 4 * E ^ 2 := by linarith
    exact div_le_div_of_nonneg_right h4 (sq_nonneg C)
  have hnb0 : 0 ≤ ‖b‖ := norm_nonneg b
  have hnb : ‖b‖ ≤ 2 * E / C := by
    have h1 : ‖b‖ ^ 2 ≤ (2 * E / C) ^ 2 := by
      rw [← Complex.normSq_eq_norm_sq]; convert hnb2 using 1; ring
    exact (pow_le_pow_iff_left₀ hnb0 (by positivity) two_ne_zero).1 h1
  have ha8 : a ≤ 8 * E / C := by
    have hsq : Lp ^ 2 ≤ (2 * E) ^ 2 := pow_le_pow_left₀ (by linarith) hLp2 2
    rw [hadef, div_le_div_iff₀ (by positivity) hCp]
    nlinarith [mul_le_mul_of_nonneg_right hsq hCp.le]
  -- box error
  have hctr : ∀ i : Fin 2, xr m n (![cp, cm] i) = lam m n (![cp, cm] i) / E ∧
      En m (![cp, cm] i) = E ∧ E / 4 ≤ lam m n (![cp, cm] i) ∧ lam m n (![cp, cm] i) ≤ 2 * E := by
    intro i; fin_cases i
    · show xr m n cp = lam m n cp / E ∧ En m cp = E ∧ E / 4 ≤ lam m n cp ∧ lam m n cp ≤ 2 * E
      rw [hLpd]; exact ⟨by unfold xr; rw [hLpd, hEp], hEp, hLp1, hLp2⟩
    · show xr m n cm = lam m n cm / E ∧ En m cm = E ∧ E / 4 ≤ lam m n cm ∧ lam m n cm ≤ 2 * E
      rw [hLmd]; exact ⟨by unfold xr; rw [hLmd, hEm], hEm, hLm1, hLm2⟩
  have hb : ∀ i j p q, ‖p - ![cp, cm] i‖ < δ → ‖q - ![cp, cm] j‖ < δ →
      ‖Aker F m n p q - Aker F m n (![cp, cm] i) (![cp, cm] j)‖
        ≤ (136 * δ + 8 * E * (κ ^ 2 / 307200)) / C := by
    intro i j p q hp hq
    obtain ⟨hxi, hEi, hLi1, hLi2⟩ := hctr i
    obtain ⟨hxj, hEj, hLj1, hLj2⟩ := hctr j
    have hβi : (1 / 4 : ℝ) ≤ xr m n (![cp, cm] i) := by
      rw [hxi, le_div_iff₀ hE]; linarith
    have hβj : (1 / 4 : ℝ) ≤ xr m n (![cp, cm] j) := by
      rw [hxj, le_div_iff₀ hE]; linarith
    have h := Aker_pert F hm hn1 (by norm_num : (0 : ℝ) < 1 / 4) p q _ _ hp.le hq.le hβi hβj
    have hD := norm_P4_diff_le (m := m) p q (![cp, cm] i) (![cp, cm] j) hp.le hq.le
    have hH : Hmod F ((P4 m p - P4 m q) - (P4 m (![cp, cm] i) - P4 m (![cp, cm] j))) < κ ^ 2 / 307200 :=
      hrH _ (by linarith)
    have hH0 : 0 ≤ Hmod F ((P4 m p - P4 m q) - (P4 m (![cp, cm] i) - P4 m (![cp, cm] j))) :=
      integral_nonneg fun _ => norm_nonneg _
    rw [hEi, hEj, ← hC] at h
    refine h.trans (div_le_div_of_nonneg_right ?_ hCp.le)
    exact num_box hδ.le hE (by linarith) hLi2 (by linarith) hLj2 hH0 hH.le
  have hsep : 2 * δ ≤ ‖![cp, cm] 0 - ![cp, cm] 1‖ := by
    exact hsep0
  have hsumv : ∑ i, ‖(![-b, (a : ℂ)] : Fin 2 → ℂ) i‖ = ‖b‖ + a := by
    simp only [Fin.sum_univ_two, Matrix.cons_val_zero, Matrix.cons_val_one,
      norm_neg, Complex.norm_real, Real.norm_eq_abs, abs_of_pos ha]
  have hv0 : ‖(![-b, (a : ℂ)] : Fin 2 → ℂ) 0‖ ^ 2 = Complex.normSq b := by
    show ‖-b‖ ^ 2 = _; rw [norm_neg, Complex.normSq_eq_norm_sq]
  have hv1 : ‖(![-b, (a : ℂ)] : Fin 2 → ℂ) 1‖ ^ 2 = a ^ 2 := by
    show ‖(a : ℂ)‖ ^ 2 = _; rw [Complex.norm_real, Real.norm_eq_abs, sq_abs]
  have hReS : (FNE.PaperIIDetTest.form2 a d b ![-b, (a : ℂ)]).re
      ≤ -(E ^ 3 * κ ^ 2 / (96 * C ^ 3)) := by
    rw [hform, hdet]
    rw [hadef]; exact num_ReS hE hCp hLp1 hLm1 hE3
  refine assemble F m n hm hδ ![cp, cm] ![-b, (a : ℂ)] hb hsep (by rw [hS]; exact hReS) ?_ ?_ M ?_
  · rw [hsumv]
    exact num_eps hE hCp hδ.le hκ2 hnb0 hnb ha.le ha8 hyAE
  · rw [hv0, hv1]; exact add_pos_of_nonneg_of_pos (Complex.normSq_nonneg b) (pow_pos ha 2)
  · rw [hv0, hv1]
    rw [← hI, ← hJ]
    exact num_M hE hCp hκ2 hIp hJp hnb2 ha.le ha8 hyBE

/-- **Paper II (2.5) Theorem 2, timelike plane, oblique direction, zero normal width.**
For a probability measure carried by the plane ⟪ν, x⟫ = c with ⟪n, ν⟫ ≠ 0, and every M, there is
a continuous compactly supported orbital φ ≠ 0 with ⟨φ, A φ⟩ ≤ -M ‖φ‖². -/
theorem thm2_timelike_oblique (hm : 0 < m) (hn : ‖n‖ = 1) (ν : V3) (hν : ‖ν‖ = 1) (c : ℝ)
    (hF : ∀ᵐ x ∂F, ⟪ν, x.2⟫ = c) (hκ : ⟪n, ν⟫ ≠ 0) (M : ℝ) :
    ∃ φ : V3 → ℂ, Continuous φ ∧ HasCompactSupport φ ∧ 0 < ∫ p, ‖φ p‖ ^ 2 ∧
      (omean F m n φ).re ≤ -M * ∫ p, ‖φ p‖ ^ 2 := by
  have hn1 : ‖n‖ ≤ 1 := hn.le
  obtain ⟨z, hz, hzν, hnz⟩ := exists_perp ν n
  set κ := ⟪n, ν⟫ with hκdef
  have hκ1 : |κ| ≤ 1 := (abs_real_inner_le_norm n ν).trans (by rw [hn, hν]; norm_num)
  have hκ2 : 0 < κ ^ 2 := by positivity
  have hκsq : κ ^ 2 ≤ 1 := by nlinarith [abs_nonneg κ, sq_abs κ]
  set C : ℝ := 2 * (2 * π) ^ 3 with hC
  have hCp : 0 < C := by positivity
  set η : ℝ := κ ^ 2 / 307200 with hη
  have hηp : 0 < η := by positivity
  obtain ⟨r, hr, hrH⟩ : ∃ r > 0, ∀ D : ℝ × V3, ‖D‖ < r → Hmod F D < η := by
    obtain ⟨r, hr, h⟩ := Metric.continuous_iff.1 (continuous_Hmod F) 0 η hηp
    refine ⟨r, hr, fun D hD => ?_⟩
    have h' := h D (by rwa [dist_zero_right])
    rw [Real.dist_eq, Hmod_zero, sub_zero] at h'
    exact (le_abs_self _).trans_lt h'
  set δ : ℝ := min (r / 4) 1 with hδdef
  have hδ : 0 < δ := lt_min (by positivity) one_pos
  have hδr : 2 * δ < r := by have := min_le_left (r / 4) 1; linarith
  set I := ∫ p, tent δ p with hIdef
  set J := ∫ p, tent δ p ^ 2 with hJdef
  have hI : 0 < I := integral_tent_pos hδ
  have hJ : 0 < J := integral_tent_sq_pos hδ
  set yA : ℝ := 5222400 * δ / κ ^ 2 with hyA
  set yB : ℝ := 13056 * |M| * J * C / (I ^ 2 * κ ^ 2) with hyB
  have hyA0 : 0 ≤ yA := by positivity
  have hyB0 : 0 ≤ yB := by positivity
  set y : ℝ := m + δ + 1 + yA + yB with hy
  have hym : m ≤ y := by linarith
  have hyδ : δ < y := by linarith
  have hyp : 0 < y := by linarith
  set cp : V3 := y • (z + ν) with hcp
  set cm : V3 := y • (z - ν) with hcm
  set E := En m cp with hEdef
  have hEsq : E ^ 2 = m ^ 2 + 2 * y ^ 2 := En_cplus_sq m hz hν hzν y
  have hEm : En m cm = E := En_cminus_eq m hz hν hzν y
  have hE : 0 < E := En_pos m hm cp
  have hEy : y ≤ E := by nlinarith
  have hE3 : E ^ 2 ≤ 3 * y ^ 2 := by nlinarith
  have hy34 : 4 * y ≤ 3 * E := by nlinarith
  have hyAE : yA ≤ E := by linarith
  have hyBE : yB ≤ E := by linarith
  set Lp := lam m n cp with hLpdef
  set Lm := lam m n cm with hLmdef
  have hLp : Lp = E - y * κ := lam_cplus m n hz hν hzν hnz y
  have hLm : Lm = E + y * κ := lam_cminus m n hz hν hzν hnz y
  have hyk : |y * κ| ≤ y := by rw [abs_mul, abs_of_pos hyp]; nlinarith [abs_nonneg κ]
  have hyk1 := neg_abs_le (y * κ); have hyk2 := le_abs_self (y * κ)
  have hLp1 : E / 4 ≤ Lp := by rw [hLp]; linarith
  have hLp2 : Lp ≤ 2 * E := by rw [hLp]; linarith
  have hLm1 : E / 4 ≤ Lm := by rw [hLm]; linarith
  have hLm2 : Lm ≤ 2 * E := by rw [hLm]; linarith
  have hLL : Lp * Lm = E ^ 2 - y ^ 2 * κ ^ 2 := by rw [hLp, hLm]; ring
  -- centre matrix
  set a : ℝ := 2 * Lp ^ 2 / (E * C) with hadef
  set d : ℝ := 2 * Lm ^ 2 / (E * C) with hddef
  set b : ℂ := Aker F m n cp cm with hbdef
  have hLp0 : 0 < Lp := by linarith
  have hLm0 : 0 < Lm := by linarith
  have ha : 0 < a := div_pos (by positivity) (by positivity)
  have hKpp : Aker F m n cp cp = (a : ℂ) := Aker_self F m n hm hn1 cp
  have hKmm : Aker F m n cm cm = (d : ℂ) := by rw [Aker_self F m n hm hn1 cm, hEm]
  have hKmp : Aker F m n cm cp = conj b := Aker_swap F m n cp cm
  have hP4 : P4 m cp - P4 m cm = (0, (2 * y) • ν) := by
    refine Prod.ext ?_ ?_
    · simp only [P4, Prod.fst_sub, hEm]; rw [hEdef]; exact sub_self _
    · simp only [P4, Prod.snd_sub]; exact cdiff y
  have hxp : xr m n cp = Lp / E := rfl
  have hxm : xr m n cm = Lm / E := by simp only [xr, hEm]; rfl
  have hb2 : Complex.normSq b = 4 * Lp * Lm / C ^ 2 := by
    rw [Complex.normSq_eq_norm_sq, hbdef, norm_Aker_sq F m n hm hn1, hP4,
      norm_Fhat_plane F ν c (2 * y) hF, hxp, hxm]
    have hsum : Lp + Lm = 2 * E := by rw [hLp, hLm]; ring
    rw [hsum]
    field_simp
    ring
  have hdet : a * d - Complex.normSq b
      = -(4 * (Lp * Lm) * y ^ 2 * κ ^ 2) / (E ^ 2 * C ^ 2) := by
    rw [hb2]
    have e1 : a * d - 4 * Lp * Lm / C ^ 2
        = (4 * (Lp * Lm) ^ 2 - 4 * (Lp * Lm) * E ^ 2) / (E ^ 2 * C ^ 2) := by
      simp only [hadef, hddef]; field_simp; ring
    rw [e1]
    have e2 : 4 * (Lp * Lm) ^ 2 - 4 * (Lp * Lm) * E ^ 2 = -(4 * (Lp * Lm) * y ^ 2 * κ ^ 2) := by
      rw [hLL]; ring
    rw [e2]
  have hdetneg : a * d - Complex.normSq b < 0 := by
    rw [hdet, neg_div]
    exact neg_neg_of_pos (by positivity)
  have hsep0 : 2 * δ ≤ ‖cp - cm‖ := by
    have h2y : (0 : ℝ) < 2 * y := by linarith
    have e : cp - cm = (2 * y) • ν := cdiff y
    rw [e, norm_smul, hν, mul_one, Real.norm_eq_abs, abs_of_pos h2y]
    linarith
  exact final_step F m n hm hn1 cp cm hEm hEdef.symm hLpdef.symm hLp1 hLp2 hLm1 hLm2
    hLmdef.symm hE hE3 hLL hκ2 hC hδ hrH hδr hIdef hJdef hyAE hyBE hsep0 hadef hddef hbdef
    hKpp hKmm hKmp hb2 hdet hdetneg ha

lemma omean_smul (t : ℝ) (φ : V3 → ℂ) :
    omean F m n (fun p => (t : ℂ) * φ p) = ((t ^ 2 : ℝ) : ℂ) * omean F m n φ := by
  unfold omean
  rw [← integral_const_mul]
  congr 1; ext z
  simp only [map_mul, Complex.conj_ofReal, Complex.ofReal_pow]
  ring

lemma norm_sq_smul_integral (t : ℝ) (φ : V3 → ℂ) :
    ∫ p, ‖(t : ℂ) * φ p‖ ^ 2 = t ^ 2 * ∫ p, ‖φ p‖ ^ 2 := by
  rw [← integral_const_mul]
  congr 1; ext p
  rw [norm_mul, Complex.norm_real, Real.norm_eq_abs, mul_pow, sq_abs]

/-- **Paper II (2.5) Theorem 2, timelike oblique case, as a CAR state statement.** For a
probability measure carried by a timelike plane with ⟪n, ν⟫ ≠ 0 and every M there is a unit
continuous compactly supported orbital ψ and a charge-one state (one electron in ψ, built on the
from-scratch Fock space) whose stress mean, for the number and pair matrices of kernels (1)-(2),
is ≤ -M. -/
theorem thm2_timelike_state (hm : 0 < m) (hn : ‖n‖ = 1) (ν : V3) (hν : ‖ν‖ = 1) (c : ℝ)
    (hF : ∀ᵐ x ∂F, ⟪ν, x.2⟫ = c) (hκ : ⟪n, ν⟫ ≠ 0) (M : ℝ) :
    ∃ ψ : V3 → ℂ, Continuous ψ ∧ HasCompactSupport ψ ∧ ∫ p, ‖ψ p‖ ^ 2 = 1 ∧
      ∃ (X : Type) (_ : Fintype X) (_ : DecidableEq X)
        (S : FNE.CAR.CARSystem ((Empty ⊕ Unit) ⊕ (Empty ⊕ Empty)) (Matrix X X ℂ))
        (ρ : FNE.CAR.State (Matrix X X ℂ)),
        S.HasCharge ρ 1 ∧
        (ρ.ω (S.stress (Amat F m n (Sum.elim Empty.elim fun _ : Unit => ψ))
            (Amat F m n (Sum.elim Empty.elim Empty.elim : Empty ⊕ Empty → V3 → ℂ))
            (Bmat F m n (Sum.elim Empty.elim fun _ : Unit => ψ)
              (Sum.elim Empty.elim Empty.elim : Empty ⊕ Empty → V3 → ℂ)))).re ≤ -M := by
  obtain ⟨φ, hφc, hφs, hN, hφ⟩ := thm2_timelike_oblique F m n hm hn ν hν c hF hκ M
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

end FNE.PaperIIKernel
