/-
# Paper III, Eq. (6): the neutral pair vector, built from the CAR

For a vacuum ρ₀ of any CAR system with electron modes `ιe` and positron modes `ιd`, and a pair
amplitude F with t² + Σ|Fᵢⱼ|² = 1, the vector √(1-‖F‖²)|0⟩ + Σ Fᵢⱼ bᵢ†dⱼ†|0⟩ is the state

  ω_F(X) = ρ₀(W* X W),   W = t + Σ Fᵢⱼ cₑᵢ† c_dⱼ†.

Proved from the CAR and the vacuum property alone (no Wick theorem assumed):

* `State.conj` : X ↦ ρ(W* X W) is a state whenever ρ(W*W) = 1.
* `contr`, `contr2`, `vac4`, `vac6` : the vacuum contractions used below.
* `pairW_norm` : ρ₀(W*W) = t² + Σ|Fᵢⱼ|².
* `pairState_alpha` : the pair matrix of ω_F is αᵢⱼ = t Fᵢⱼ.
* `pairState_gammaE`, `pairState_gammaD` : γᴱᵢᵢ = Σⱼ|Fᵢⱼ|², γᴰⱼⱼ = Σᵢ|Fᵢⱼ|².
* `pairState_dGamma` : ⟨dΓ(E^s)⟩ = Σᵢⱼ (eᵢ^s + dⱼ^s)|Fᵢⱼ|².
* `attain` : with Fᵢⱼ = -λ conj(Bᵢⱼ)/(eᵢ+dⱼ)^s the pair mean is Re Σ Bα = -t λ J_s and
  ⟨dΓ(E^s)⟩ ≤ λ² J_s, so the estimate `pair_mean_le` is attained up to the factor t·2^{(1-s)/2}
  (t → 1 as the budget → 0; at s = 1 the two bounds coincide in that limit).
-/
import FNE.MomentCAR
import FNE.PaperIII

open scoped ComplexOrder BigOperators Matrix

noncomputable section

set_option linter.unusedSectionVars false

namespace FNE.CAR

variable {𝒜 : Type*} [Ring 𝒜] [StarRing 𝒜] [Algebra ℂ 𝒜] [StarModule ℂ 𝒜]

namespace State

/-- The conjugated state X ↦ ρ(W* X W), for ρ(W*W) = 1. -/
def conj (ρ : State 𝒜) (W : 𝒜) (hW : ρ.ω (star W * W) = 1) : State 𝒜 where
  ω := ρ.ω.comp ((LinearMap.mulLeft ℂ (star W)).comp (LinearMap.mulRight ℂ W))
  map_one := by
    change ρ.ω (star W * (1 * W)) = 1
    rw [one_mul, hW]
  map_star X := by
    change ρ.ω (star W * (star X * W)) = star (ρ.ω (star W * (X * W)))
    rw [← ρ.map_star]
    congr 1
    simp [star_mul, mul_assoc]
  pos X := by
    change 0 ≤ ρ.ω (star W * (star X * X * W))
    have : star W * (star X * X * W) = star (X * W) * (X * W) := by
      simp [star_mul, mul_assoc]
    rw [this]
    exact ρ.pos _

lemma conj_apply (ρ : State 𝒜) (W : 𝒜) (hW : ρ.ω (star W * W) = 1) (X : 𝒜) :
    (ρ.conj W hW).ω X = ρ.ω (star W * (X * W)) := rfl

end State

namespace CARSystem

section Contractions

variable {ι : Type*} [Fintype ι] [DecidableEq ι] (S : CARSystem ι 𝒜) {ρ₀ : State 𝒜}

lemma mixed (k n : ι) :
    S.c k * star (S.c n) = (if k = n then 1 else 0) - star (S.c n) * S.c k :=
  eq_sub_of_add_eq (S.car_mixed k n)

variable {S}

lemma vac_c (hvac : S.IsVacuum ρ₀) (X : 𝒜) (k : ι) : ρ₀.ω (X * S.c k) = 0 := by
  rw [← S.single_a]; exact hvac X _

lemma vac_cstar (hvac : S.IsVacuum ρ₀) (k : ι) (X : 𝒜) : ρ₀.ω (star (S.c k) * X) = 0 := by
  have h := vac_c hvac (star X) k
  rw [show star (S.c k) * X = star (star X * S.c k) by simp [star_mul], ρ₀.map_star, h, star_zero]

/-- ρ₀(X cₖ cₙ†) = δₖₙ ρ₀(X). -/
lemma contr (hvac : S.IsVacuum ρ₀) (X : 𝒜) (k n : ι) :
    ρ₀.ω (X * S.c k * star (S.c n)) = (if k = n then 1 else 0) * ρ₀.ω X := by
  rw [mul_assoc, S.mixed, mul_sub, map_sub, ← mul_assoc X (star _) _, vac_c hvac]
  split_ifs <;> simp

/-- ρ₀(X cₗ cₘ† cₙ†) = δₗₘ ρ₀(X cₙ†) - δₗₙ ρ₀(X cₘ†). -/
lemma contr2 (hvac : S.IsVacuum ρ₀) (X : 𝒜) (l m n : ι) :
    ρ₀.ω (X * S.c l * star (S.c m) * star (S.c n))
      = (if l = m then 1 else 0) * ρ₀.ω (X * star (S.c n))
        - (if l = n then 1 else 0) * ρ₀.ω (X * star (S.c m)) := by
  have h : X * S.c l * star (S.c m) * star (S.c n)
      = (if l = m then X else 0) * star (S.c n) - X * star (S.c m) * S.c l * star (S.c n) := by
    rw [mul_assoc X (S.c l), S.mixed]
    split_ifs <;> noncomm_ring
  rw [h, map_sub, contr hvac]
  split_ifs <;> simp

lemma two (hvac : S.IsVacuum ρ₀) (k n : ι) :
    ρ₀.ω (S.c k * star (S.c n)) = if k = n then 1 else 0 := by
  have h := contr hvac 1 k n
  simpa [ρ₀.map_one] using h

/-- ρ₀(cₖ cₗ cₘ† cₙ†) = δₗₘδₖₙ - δₗₙδₖₘ. -/
lemma vac4 (hvac : S.IsVacuum ρ₀) (k l m n : ι) :
    ρ₀.ω (S.c k * S.c l * star (S.c m) * star (S.c n))
      = (if l = m then 1 else 0) * (if k = n then 1 else 0)
        - (if l = n then 1 else 0) * (if k = m then 1 else 0) := by
  rw [contr2 hvac, two hvac, two hvac]

/-- Four annihilators against two creators vanish. -/
lemma vac6 (hvac : S.IsVacuum ρ₀) (a b k l m n : ι) :
    ρ₀.ω (S.c a * S.c b * S.c k * S.c l * star (S.c m) * star (S.c n)) = 0 := by
  rw [contr2 hvac, contr hvac, contr hvac, vac_c hvac]; simp

end Contractions

section Pair

variable {ιe ιd : Type*} [Fintype ιe] [DecidableEq ιe] [Fintype ιd] [DecidableEq ιd]
variable (S : CARSystem (ιe ⊕ ιd) 𝒜) {ρ₀ : State 𝒜}

/-- The pair creator Σ Fᵢⱼ cₑᵢ† c_dⱼ†. -/
def pairOp (F : Matrix ιe ιd ℂ) : 𝒜 :=
  ∑ i, ∑ j, F i j • (star (S.c (.inl i)) * star (S.c (.inr j)))

lemma star_pairOp (F : Matrix ιe ιd ℂ) :
    star (S.pairOp F) = ∑ i, ∑ j, star (F i j) • (S.c (.inr j) * S.c (.inl i)) := by
  simp [pairOp, star_sum, star_smul, star_mul]

/-- W = t + Σ Fᵢⱼ cₑᵢ† c_dⱼ†. -/
def pairW (t : ℝ) (F : Matrix ιe ιd ℂ) : 𝒜 := (t : ℂ) • 1 + S.pairOp F

lemma star_pairW (t : ℝ) (F : Matrix ιe ιd ℂ) :
    star (S.pairW t F) = (t : ℂ) • 1 + star (S.pairOp F) := by
  simp [pairW, star_smul]

lemma expand (t : ℝ) (F : Matrix ιe ιd ℂ) (X : 𝒜) :
    ρ₀.ω (star (S.pairW t F) * (X * S.pairW t F))
      = (t : ℂ) * t * ρ₀.ω X + t * ρ₀.ω (X * S.pairOp F) + t * ρ₀.ω (star (S.pairOp F) * X)
        + ρ₀.ω (star (S.pairOp F) * X * S.pairOp F) := by
  rw [star_pairW]
  simp only [pairW, add_mul, mul_add, smul_mul_assoc, mul_smul_comm, one_mul, mul_one, map_add,
    map_smul, smul_eq_mul, mul_assoc]
  ring

variable {S}

lemma vac_pairOp (hvac : S.IsVacuum ρ₀) (F : Matrix ιe ιd ℂ) (Y : 𝒜) :
    ρ₀.ω (S.pairOp F * Y) = 0 := by
  simp only [pairOp, Finset.sum_mul, map_sum, smul_mul_assoc, map_smul, mul_assoc,
    vac_cstar hvac, smul_zero, Finset.sum_const_zero]

lemma vac_starPairOp (hvac : S.IsVacuum ρ₀) (F : Matrix ιe ιd ℂ) (Y : 𝒜) :
    ρ₀.ω (Y * star (S.pairOp F)) = 0 := by
  simp only [star_pairOp, Finset.mul_sum, map_sum, mul_smul_comm, map_smul, ← mul_assoc,
    vac_c hvac, smul_zero, Finset.sum_const_zero]

lemma vac_pairOp1 (hvac : S.IsVacuum ρ₀) (F : Matrix ιe ιd ℂ) : ρ₀.ω (S.pairOp F) = 0 := by
  simpa using vac_pairOp hvac F 1

lemma vac_starPairOp1 (hvac : S.IsVacuum ρ₀) (F : Matrix ιe ιd ℂ) :
    ρ₀.ω (star (S.pairOp F)) = 0 := by
  simpa using vac_starPairOp hvac F 1

lemma right_expand (F : Matrix ιe ιd ℂ) (X : 𝒜) :
    ρ₀.ω (X * S.pairOp F)
      = ∑ k, ∑ l, F k l * ρ₀.ω (X * star (S.c (.inl k)) * star (S.c (.inr l))) := by
  simp only [pairOp, Finset.mul_sum, map_sum, mul_smul_comm, map_smul, smul_eq_mul, mul_assoc]

lemma sandwich (F : Matrix ιe ιd ℂ) (X : 𝒜) :
    ρ₀.ω (star (S.pairOp F) * X * S.pairOp F)
      = ∑ k, ∑ l, ∑ a, ∑ b, F k l * (star (F a b) *
          ρ₀.ω (S.c (.inr b) * (S.c (.inl a) * (X * (star (S.c (.inl k)) * star (S.c (.inr l))))))) := by
  rw [star_pairOp]
  simp only [pairOp, Finset.sum_mul, Finset.mul_sum, smul_mul_assoc, mul_smul_comm,
    map_sum, map_smul, smul_eq_mul, mul_assoc]

/-- ρ₀(W*W) = t² + Σ|Fᵢⱼ|². -/
theorem pairW_norm (hvac : S.IsVacuum ρ₀) (t : ℝ) (F : Matrix ιe ιd ℂ) :
    ρ₀.ω (star (S.pairW t F) * S.pairW t F)
      = ((t ^ 2 + ∑ i, ∑ j, Complex.normSq (F i j) : ℝ) : ℂ) := by
  have h := S.expand (ρ₀ := ρ₀) t F 1
  simp only [one_mul, mul_one] at h
  rw [h, ρ₀.map_one, vac_pairOp1 hvac, vac_starPairOp1 hvac,
    show star (S.pairOp F) * S.pairOp F = star (S.pairOp F) * 1 * S.pairOp F by rw [mul_one],
    sandwich]
  have e : ∀ a b k l, ρ₀.ω (S.c (.inr b) * (S.c (.inl a) * (1 * (star (S.c (.inl k))
      * star (S.c (.inr l)))))) = (if a = k then 1 else 0) * (if b = l then 1 else 0) := by
    intro a b k l
    rw [one_mul, ← mul_assoc, ← mul_assoc, vac4 hvac]
    simp
  simp only [e, mul_ite, mul_one, mul_zero, ite_mul, zero_mul, Finset.sum_ite_eq,
    Finset.sum_ite_eq', Finset.mem_univ, ite_true]
  push_cast
  simp only [Complex.normSq_eq_conj_mul_self, Complex.star_def]
  simp only [mul_zero, add_zero, sq]
  congr 1
  exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => mul_comm (F i j) _

/-- The neutral pair state ω_F(X) = ρ₀(W* X W), t² + Σ|F|² = 1. -/
def pairState (hvac : S.IsVacuum ρ₀) (t : ℝ) (F : Matrix ιe ιd ℂ)
    (ht : t ^ 2 + ∑ i, ∑ j, Complex.normSq (F i j) = 1) : State 𝒜 :=
  ρ₀.conj (S.pairW t F) (by rw [pairW_norm hvac, ht]; simp)

/-- The pair matrix of ω_F is t F. -/
theorem pairState_alpha (hvac : S.IsVacuum ρ₀) (t : ℝ) (F : Matrix ιe ιd ℂ)
    (ht : t ^ 2 + ∑ i, ∑ j, Complex.normSq (F i j) = 1) (i : ιe) (j : ιd) :
    S.alpha (pairState hvac t F ht) i j = t * F i j := by
  simp only [alpha, pairState, State.conj_apply]
  have h1 : ρ₀.ω (S.c (.inr j) * S.c (.inl i)) = 0 := vac_c hvac _ _
  have h2 : ρ₀.ω (star (S.pairOp F) * (S.c (.inr j) * S.c (.inl i))) = 0 := by
    rw [← mul_assoc]; exact vac_c hvac _ _
  rw [S.expand, h1, h2, right_expand, sandwich]
  have e1 : ∀ k l, ρ₀.ω (S.c (.inr j) * S.c (.inl i) * star (S.c (.inl k)) * star (S.c (.inr l)))
      = (if i = k then 1 else 0) * (if j = l then 1 else 0) := by
    intro k l; rw [vac4 hvac]; simp
  have e2 : ∀ a b k l, ρ₀.ω (S.c (.inr b) * (S.c (.inl a) * (S.c (.inr j) * S.c (.inl i)
      * (star (S.c (.inl k)) * star (S.c (.inr l)))))) = 0 := by
    intro a b k l; simp only [← mul_assoc]; exact vac6 hvac _ _ _ _ _ _
  simp only [e1, e2, mul_zero, Finset.sum_const_zero, add_zero, zero_add, mul_ite, mul_one,
    Finset.sum_ite_eq, Finset.mem_univ, ite_true]

/-- Electron occupations of ω_F: γᴱᵢᵢ' = Σⱼ Fᵢⱼ conj(Fᵢ'ⱼ). -/
theorem pairState_gammaE (hvac : S.IsVacuum ρ₀) (t : ℝ) (F : Matrix ιe ιd ℂ)
    (ht : t ^ 2 + ∑ i, ∑ j, Complex.normSq (F i j) = 1) (i i' : ιe) :
    S.gammaE (pairState hvac t F ht) i i' = ∑ j, star (F i' j) * F i j := by
  simp only [gammaE, pairState, State.conj_apply]
  have h1 : ρ₀.ω (star (S.c (.inl i')) * S.c (.inl i)) = 0 := vac_c hvac _ _
  have h2 : ρ₀.ω (star (S.pairOp F) * (star (S.c (.inl i')) * S.c (.inl i))) = 0 := by
    rw [← mul_assoc]; exact vac_c hvac _ _
  rw [S.expand, h1, h2, right_expand, sandwich]
  have e1 : ∀ k l, ρ₀.ω (star (S.c (.inl i')) * S.c (.inl i) * star (S.c (.inl k))
      * star (S.c (.inr l))) = 0 := by
    intro k l; simp only [mul_assoc]; exact vac_cstar hvac _ _
  have e2 : ∀ a b k l, ρ₀.ω (S.c (.inr b) * (S.c (.inl a) * (star (S.c (.inl i')) * S.c (.inl i)
      * (star (S.c (.inl k)) * star (S.c (.inr l))))))
      = (if i = k then 1 else 0) * ((if a = i' then 1 else 0) * (if b = l then 1 else 0)) := by
    intro a b k l
    simp only [← mul_assoc]
    rw [contr2 hvac, vac4 hvac]
    simp
  simp only [e1, e2, mul_zero, Finset.sum_const_zero, add_zero, zero_add, mul_ite, mul_one,
    Finset.sum_ite_eq, Finset.sum_ite_eq', Finset.mem_univ, ite_true]
  rw [Finset.sum_comm]
  simp only [Finset.sum_ite_eq, Finset.mem_univ, ite_true]
  exact Finset.sum_congr rfl fun _ _ => mul_comm _ _

/-- Positron occupations of ω_F: γᴰⱼⱼ' = Σᵢ Fᵢⱼ conj(Fᵢⱼ'). -/
theorem pairState_gammaD (hvac : S.IsVacuum ρ₀) (t : ℝ) (F : Matrix ιe ιd ℂ)
    (ht : t ^ 2 + ∑ i, ∑ j, Complex.normSq (F i j) = 1) (j j' : ιd) :
    S.gammaD (pairState hvac t F ht) j j' = ∑ i, star (F i j') * F i j := by
  simp only [gammaD, pairState, State.conj_apply]
  have h1 : ρ₀.ω (star (S.c (.inr j')) * S.c (.inr j)) = 0 := vac_c hvac _ _
  have h2 : ρ₀.ω (star (S.pairOp F) * (star (S.c (.inr j')) * S.c (.inr j))) = 0 := by
    rw [← mul_assoc]; exact vac_c hvac _ _
  rw [S.expand, h1, h2, right_expand, sandwich]
  have e1 : ∀ k l, ρ₀.ω (star (S.c (.inr j')) * S.c (.inr j) * star (S.c (.inl k))
      * star (S.c (.inr l))) = 0 := by
    intro k l; simp only [mul_assoc]; exact vac_cstar hvac _ _
  have e2 : ∀ a b k l, ρ₀.ω (S.c (.inr b) * (S.c (.inl a) * (star (S.c (.inr j')) * S.c (.inr j)
      * (star (S.c (.inl k)) * star (S.c (.inr l))))))
      = (if j = l then 1 else 0) * ((if a = k then 1 else 0) * (if b = j' then 1 else 0)) := by
    intro a b k l
    simp only [← mul_assoc]
    rw [contr2 hvac, vac4 hvac, vac4 hvac]
    simp
  simp only [e1, e2, mul_zero, Finset.sum_const_zero, add_zero, zero_add, mul_ite, mul_one,
    Finset.sum_ite_eq, Finset.sum_ite_eq', Finset.mem_univ, ite_true]
  exact Finset.sum_congr rfl fun _ _ => mul_comm _ _

lemma re_star_mul_self (z : ℂ) : (star z * z).re = Complex.normSq z := by
  rw [Complex.star_def, ← Complex.normSq_eq_conj_mul_self, Complex.ofReal_re]

/-- ⟨dΓ(E^s)⟩ in the pair state: Σᵢⱼ (eᵢ^s + dⱼ^s)|Fᵢⱼ|². -/
theorem pairState_dGamma (hvac : S.IsVacuum ρ₀) (t : ℝ) (F : Matrix ιe ιd ℂ)
    (ht : t ^ 2 + ∑ i, ∑ j, Complex.normSq (F i j) = 1) (e : ιe → ℝ) (d : ιd → ℝ) (s : ℝ) :
    ((pairState hvac t F ht).ω (S.dGammaPow e d s)).re
      = ∑ i, ∑ j, (e i ^ s + d j ^ s) * Complex.normSq (F i j) := by
  rw [dGammaPow_re]
  simp only [pairState_gammaE, pairState_gammaD, Complex.re_sum, re_star_mul_self,
    Finset.mul_sum, add_mul, Finset.sum_add_distrib]
  congr 1
  rw [Finset.sum_comm]

/-- **Eq. (6) attains the pair-mean estimate.** With Fᵢⱼ = -λ conj(Bᵢⱼ)/(eᵢ+dⱼ)^s, the pair state
has Re Σ Bᵢⱼαᵢⱼ = -t λ J_s and ⟨dΓ(E^s)⟩ ≤ λ² J_s, J_s = Σ |Bᵢⱼ|²/(eᵢ+dⱼ)^s. -/
theorem attain (hvac : S.IsVacuum ρ₀) (e : ιe → ℝ) (d : ιd → ℝ) (he : ∀ i, 0 < e i)
    (hd : ∀ j, 0 < d j) {s : ℝ} (hs : 1 ≤ s) (B : Matrix ιe ιd ℂ) (lam t : ℝ) (F : Matrix ιe ιd ℂ)
    (hF : ∀ i j, F i j = -(lam : ℂ) * star (B i j) / (((e i + d j) ^ s : ℝ) : ℂ))
    (ht : t ^ 2 + ∑ i, ∑ j, Complex.normSq (F i j) = 1) :
    (∑ i, ∑ j, B i j * S.alpha (pairState hvac t F ht) i j).re
        = -(t * lam * ∑ i, ∑ j, Complex.normSq (B i j) / (e i + d j) ^ s)
      ∧ ((pairState hvac t F ht).ω (S.dGammaPow e d s)).re
        ≤ lam ^ 2 * ∑ i, ∑ j, Complex.normSq (B i j) / (e i + d j) ^ s := by
  have wpos : ∀ i j, 0 < (e i + d j) ^ s := fun i j => Real.rpow_pos_of_pos (add_pos (he i) (hd j)) s
  constructor
  · simp only [pairState_alpha, Complex.re_sum, Finset.mul_sum, ← Finset.sum_neg_distrib]
    refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
    have hw : (((e i + d j) ^ s : ℝ) : ℂ) ≠ 0 := by exact_mod_cast (wpos i j).ne'
    have : B i j * (↑t * F i j)
        = ((-(t * lam * (Complex.normSq (B i j) / (e i + d j) ^ s)) : ℝ) : ℂ) := by
      rw [hF, Complex.ofReal_neg, Complex.ofReal_mul, Complex.ofReal_mul, Complex.ofReal_div,
        Complex.normSq_eq_conj_mul_self]
      field_simp
      rfl
    rw [this, Complex.ofReal_re]
  · rw [pairState_dGamma, Finset.mul_sum]
    refine Finset.sum_le_sum fun i _ => ?_
    rw [Finset.mul_sum]
    refine Finset.sum_le_sum fun j _ => ?_
    have hn : Complex.normSq (F i j) = lam ^ 2 * Complex.normSq (B i j) / ((e i + d j) ^ s) ^ 2 := by
      rw [hF, Complex.normSq_div, Complex.normSq_mul, Complex.normSq_neg, Complex.normSq_ofReal,
        Complex.normSq_ofReal, Complex.star_def, Complex.normSq_conj]
      ring
    have hsup : e i ^ s + d j ^ s ≤ (e i + d j) ^ s :=
      Real.add_rpow_le_rpow_add (he i).le (hd j).le hs
    rw [hn]
    have w := wpos i j
    have hB := Complex.normSq_nonneg (B i j)
    rw [show lam ^ 2 * (Complex.normSq (B i j) / (e i + d j) ^ s)
        = (e i + d j) ^ s * (lam ^ 2 * Complex.normSq (B i j) / ((e i + d j) ^ s) ^ 2) by
      field_simp]
    exact mul_le_mul_of_nonneg_right hsup (by positivity)

end Pair

end CARSystem

end FNE.CAR
