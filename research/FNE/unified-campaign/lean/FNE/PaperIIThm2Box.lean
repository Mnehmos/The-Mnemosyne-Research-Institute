/-
# Paper II (draft 2.5), Theorem 2: two-box orbitals

An orbital φ = v₀ g₀ + v₁ g₁ built from tent packets g_i centred at c_i. Its one-particle mean
⟨φ, A φ⟩ = ∫∫ A(p,q) conj φ(p) φ(q) is within ε I² (|v₀|+|v₁|)² of I² Σ conj vᵢ vⱼ A(cᵢ,cⱼ),
where I = ∫ g and ε bounds the kernel's motion on the boxes (`two_box`). When the boxes are
disjoint, ∫|φ|² = (|v₀|² + |v₁|²) ∫ g² (`orb_norm`).
-/
import FNE.PaperIIThm2Tools

open MeasureTheory Filter Topology Real ComplexConjugate
open scoped InnerProductSpace RealInnerProductSpace

noncomputable section

set_option linter.unusedSectionVars false

namespace FNE.PaperIIKernel

variable (F : Measure (ℝ × V3)) [IsProbabilityMeasure F] (m : ℝ) (n : V3)

/-- One-orbital mean ⟨φ, A φ⟩ for kernel (1). It is the diagonal entry of `Amat` for the
one-element packet list φ. -/
def omean (φ : V3 → ℂ) : ℂ := ∫ z, Aker F m n z.1 z.2 * (conj (φ z.1) * φ z.2) ∂μ2

lemma omean_eq_Amat (φ : V3 → ℂ) : omean F m n φ = Amat F m n (fun _ : Unit => φ) () () := rfl

/-- Tent packet centred at c. -/
def pk (δ : ℝ) (c : V3) (p : V3) : ℝ := tent δ (p - c)

/-- Two-packet orbital. -/
def orb (δ : ℝ) (c : Fin 2 → V3) (v : Fin 2 → ℂ) (p : V3) : ℂ :=
  v 0 * (pk δ (c 0) p : ℂ) + v 1 * (pk δ (c 1) p : ℂ)

lemma continuous_pk (δ : ℝ) (c : V3) : Continuous (pk δ c) :=
  (continuous_tent δ).comp (continuous_id.sub continuous_const)

lemma hasCompactSupport_pk (δ : ℝ) (c : V3) : HasCompactSupport (pk δ c) := by
  have h := (hasCompactSupport_tent δ).comp_homeomorph (Homeomorph.subRight c)
  exact h

lemma integral_pk (δ : ℝ) (c : V3) : ∫ p, pk δ c p = ∫ p, tent δ p :=
  integral_sub_right_eq_self (fun p => tent δ p) c

lemma integral_pk_sq (δ : ℝ) (c : V3) : ∫ p, pk δ c p ^ 2 = ∫ p, tent δ p ^ 2 :=
  integral_sub_right_eq_self (fun p => tent δ p ^ 2) c

lemma pk_ne_zero {δ : ℝ} {c p : V3} (h : pk δ c p ≠ 0) : ‖p - c‖ < δ := tent_ne_zero h

lemma continuous_orb (δ : ℝ) (c : Fin 2 → V3) (v : Fin 2 → ℂ) : Continuous (orb δ c v) := by
  unfold orb
  have h0 := continuous_pk δ (c 0); have h1 := continuous_pk δ (c 1)
  fun_prop

lemma hasCompactSupport_orb (δ : ℝ) (c : Fin 2 → V3) (v : Fin 2 → ℂ) :
    HasCompactSupport (orb δ c v) := by
  unfold orb
  refine HasCompactSupport.add ?_ ?_
  · exact ((hasCompactSupport_pk δ (c 0)).comp_left Complex.ofReal_zero).mul_left
  · exact ((hasCompactSupport_pk δ (c 1)).comp_left Complex.ofReal_zero).mul_left

/-- Packet-matrix entry. -/
def boxEntry (δ : ℝ) (c : Fin 2 → V3) (i j : Fin 2) : ℂ :=
  ∫ z, Aker F m n z.1 z.2 * (conj ((pk δ (c i) z.1 : ℂ)) * (pk δ (c j) z.2 : ℂ)) ∂μ2

lemma pk_kernel_integrable (hm : 0 < m) (δ : ℝ) (a b : V3) :
    Integrable (fun z : V3 × V3 => Aker F m n z.1 z.2
      * (conj ((pk δ a z.1 : ℂ)) * (pk δ b z.2 : ℂ))) μ2 := by
  have huc : Continuous fun p => (pk δ a p : ℂ) := Complex.continuous_ofReal.comp (continuous_pk δ a)
  have hwc : Continuous fun p => (pk δ b p : ℂ) := Complex.continuous_ofReal.comp (continuous_pk δ b)
  have husc : HasCompactSupport fun p => (pk δ a p : ℂ) :=
    (hasCompactSupport_pk δ a).comp_left Complex.ofReal_zero
  have hwsc : HasCompactSupport fun p => (pk δ b p : ℂ) :=
    (hasCompactSupport_pk δ b).comp_left Complex.ofReal_zero
  have hK : Continuous fun z : V3 × V3 => Aker F m n z.1 z.2 := continuous_Aker F m n hm
  exact kernel_integrand_integrable (fun z : V3 × V3 => Aker F m n z.1 z.2) hK
    (g := fun p => (pk δ a p : ℂ)) (h := fun p => (pk δ b p : ℂ)) huc husc hwc hwsc

lemma omean_orb (hm : 0 < m) (δ : ℝ) (c : Fin 2 → V3) (v : Fin 2 → ℂ) :
    omean F m n (orb δ c v) = ∑ i, ∑ j, conj (v i) * v j * boxEntry F m n δ c i j := by
  have hint : ∀ i j, Integrable (fun z : V3 × V3 => Aker F m n z.1 z.2
      * (conj ((pk δ (c i) z.1 : ℂ)) * (pk δ (c j) z.2 : ℂ))) μ2 := fun i j =>
    pk_kernel_integrable F m n hm δ (c i) (c j)
  unfold omean boxEntry
  have hfun : (fun z : V3 × V3 => Aker F m n z.1 z.2 * (conj (orb δ c v z.1) * orb δ c v z.2))
      = fun z => ∑ i, ∑ j, conj (v i) * v j * (Aker F m n z.1 z.2
          * (conj ((pk δ (c i) z.1 : ℂ)) * (pk δ (c j) z.2 : ℂ))) := by
    funext z
    simp only [orb, Fin.sum_univ_two, map_add, map_mul, Complex.conj_ofReal]
    ring
  rw [hfun, integral_finsetSum _ (fun i _ => integrable_finsetSum _ fun j _ =>
    (hint i j).const_mul _)]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [integral_finsetSum _ (fun j _ => (hint i j).const_mul _)]
  refine Finset.sum_congr rfl fun j _ => ?_
  rw [integral_const_mul]

/-- **Two-box estimate.** -/
lemma two_box (hm : 0 < m) {δ ε : ℝ} (c : Fin 2 → V3) (v : Fin 2 → ℂ)
    (hb : ∀ i j p q, ‖p - c i‖ < δ → ‖q - c j‖ < δ →
      ‖Aker F m n p q - Aker F m n (c i) (c j)‖ ≤ ε) :
    ‖omean F m n (orb δ c v) - (((∫ p, tent δ p) * ∫ p, tent δ p : ℝ) : ℂ)
        * ∑ i, ∑ j, conj (v i) * v j * Aker F m n (c i) (c j)‖
      ≤ ε * ((∫ p, tent δ p) * ∫ p, tent δ p) * (∑ i, ‖v i‖) ^ 2 := by
  set I := ∫ p, tent δ p
  have hI : 0 ≤ I := integral_nonneg (tent_nonneg δ)
  have hbox : ∀ i j, ‖boxEntry F m n δ c i j - Aker F m n (c i) (c j) * ((I * I : ℝ) : ℂ)‖
      ≤ ε * (I * I) := by
    intro i j
    have h := box_estimate (fun p q => Aker F m n p q) (continuous_Aker F m n hm)
      (Aker F m n (c i) (c j)) ε (pk δ (c i)) (pk δ (c j)) (continuous_pk δ (c i))
      (hasCompactSupport_pk δ (c i)) (fun p => tent_nonneg δ _) (continuous_pk δ (c j))
      (hasCompactSupport_pk δ (c j)) (fun p => tent_nonneg δ _)
      (fun p q hp hq => hb i j p q (pk_ne_zero hp) (pk_ne_zero hq))
    rw [integral_pk, integral_pk] at h
    exact h
  rw [omean_orb F m n hm]
  have e : (∑ i, ∑ j, conj (v i) * v j * boxEntry F m n δ c i j)
      - ((I * I : ℝ) : ℂ) * ∑ i, ∑ j, conj (v i) * v j * Aker F m n (c i) (c j)
      = ∑ i, ∑ j, conj (v i) * v j
          * (boxEntry F m n δ c i j - Aker F m n (c i) (c j) * ((I * I : ℝ) : ℂ)) := by
    simp only [Fin.sum_univ_two]; ring
  rw [e]
  calc ‖∑ i, ∑ j, conj (v i) * v j
          * (boxEntry F m n δ c i j - Aker F m n (c i) (c j) * ((I * I : ℝ) : ℂ))‖
      ≤ ∑ i, ∑ j, ‖v i‖ * ‖v j‖ * (ε * (I * I)) := by
        refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun i _ => ?_)
        refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun j _ => ?_)
        rw [norm_mul, norm_mul, Complex.norm_conj]
        gcongr
        exact hbox i j
    _ = ε * (I * I) * (∑ i, ‖v i‖) ^ 2 := by
        simp only [Fin.sum_univ_two]; ring

/-- Norm of a two-box orbital with disjoint boxes. -/
lemma orb_norm {δ : ℝ} (c : Fin 2 → V3) (v : Fin 2 → ℂ) (hsep : 2 * δ ≤ ‖c 0 - c 1‖) :
    ∫ p, ‖orb δ c v p‖ ^ 2 = (‖v 0‖ ^ 2 + ‖v 1‖ ^ 2) * ∫ p, tent δ p ^ 2 := by
  have hpt : ∀ p, ‖orb δ c v p‖ ^ 2 = ‖v 0‖ ^ 2 * pk δ (c 0) p ^ 2 + ‖v 1‖ ^ 2 * pk δ (c 1) p ^ 2 := by
    intro p
    by_cases h0 : pk δ (c 0) p = 0
    · simp [orb, h0, mul_pow, Complex.norm_real, Real.norm_eq_abs, sq_abs]
    · have h1 : pk δ (c 1) p = 0 := by
        by_contra h1
        have a := pk_ne_zero h0; have b := pk_ne_zero h1
        have : ‖c 0 - c 1‖ ≤ ‖p - c 0‖ + ‖p - c 1‖ := by
          rw [show c 0 - c 1 = (p - c 1) - (p - c 0) by abel]
          exact (norm_sub_le _ _).trans (by linarith)
        linarith
      simp [orb, h1, mul_pow, Complex.norm_real, Real.norm_eq_abs, sq_abs]
  have i0 : Integrable (fun p => pk δ (c 0) p ^ 2) := by
    have hc : Continuous fun p => pk δ (c 0) p ^ 2 := (continuous_pk δ (c 0)).pow 2
    have hs : HasCompactSupport fun p => pk δ (c 0) p ^ 2 := by
      simpa [Function.comp_def] using
        (hasCompactSupport_pk δ (c 0)).comp_left (g := fun t : ℝ => t ^ 2) (by norm_num)
    exact hc.integrable_of_hasCompactSupport hs
  have i1 : Integrable (fun p => pk δ (c 1) p ^ 2) := by
    have hc : Continuous fun p => pk δ (c 1) p ^ 2 := (continuous_pk δ (c 1)).pow 2
    have hs : HasCompactSupport fun p => pk δ (c 1) p ^ 2 := by
      simpa [Function.comp_def] using
        (hasCompactSupport_pk δ (c 1)).comp_left (g := fun t : ℝ => t ^ 2) (by norm_num)
    exact hc.integrable_of_hasCompactSupport hs
  simp_rw [hpt]
  rw [integral_add (i0.const_mul _) (i1.const_mul _), integral_const_mul, integral_const_mul]
  unfold pk
  rw [integral_sub_right_eq_self (fun p => tent δ p ^ 2) (c 0),
    integral_sub_right_eq_self (fun p => tent δ p ^ 2) (c 1)]
  ring

end FNE.PaperIIKernel
