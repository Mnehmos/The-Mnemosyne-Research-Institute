/-
# Paper II (draft 2.5), Proposition 2: the ground value in the zero-charge sector

With Aᵉ = Aᵈ = A and Bᵀ = -B, the minimum tr A - tr S₋ of ⟨T⟩ (`ground_value`) is reached by a
state of definite charge zero: fill the negative levels of S and half of its zero levels
(the pairing count `fill_count` makes this exactly n levels), starting from a Fock vacuum.
The charge Q = Σ bᵢ†bᵢ - Σ dⱼ†dⱼ has zero variance in that state.
-/
import FNE.PaperIIAttain
import FNE.PaperIIPairing

open scoped MatrixOrder ComplexOrder Matrix BigOperators

noncomputable section

set_option linter.unusedSectionVars false

namespace FNE.CAR.CARSystem

open Matrix

variable {𝒜 : Type*} [Ring 𝒜] [StarRing 𝒜] [Algebra ℂ 𝒜] [StarModule ℂ 𝒜]

section num

variable {ι : Type*} [Fintype ι] [DecidableEq ι]

/-- Number operator N = Σ cₖ†cₖ. -/
def numOp (T : CARSystem ι 𝒜) : 𝒜 := ∑ k, star (T.c k) * T.c k

lemma numOp_rotate (T : CARSystem ι 𝒜) (U : Matrix ι ι ℂ) (hU : U * Uᴴ = 1) (hU' : Uᴴ * U = 1) :
    (T.rotate U hU).numOp = T.numOp := by
  simp only [numOp, rotate, star_sum, star_smul, Finset.sum_mul, Finset.mul_sum, smul_mul_smul_comm]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun x _ => ?_
  rw [Finset.sum_comm]
  simp_rw [← Finset.sum_smul]
  have h : ∀ y, ∑ k, star (U k y) * U k x = if y = x then 1 else 0 := by
    intro y
    have := congrFun (congrFun hU' y) x
    simpa [Matrix.mul_apply, conjTranspose_apply, Matrix.one_apply] using this
  simp_rw [h, ite_smul, one_smul, zero_smul, Finset.sum_ite_eq', Finset.mem_univ, ite_true]

lemma numOp_flip (T : CARSystem ι 𝒜) (p : ι → Prop) [DecidablePred p] :
    (T.flip p).numOp = ((Finset.univ.filter p).card : ℂ) • (1 : 𝒜)
      + ∑ k, (if p k then (-1 : ℂ) else 1) • (star (T.c k) * T.c k) := by
  have e : ∀ k, star ((T.flip p).c k) * (T.flip p).c k
      = (if p k then (1 : ℂ) else 0) • (1 : 𝒜)
        + (if p k then (-1 : ℂ) else 1) • (star (T.c k) * T.c k) := by
    intro k
    simp only [flip]
    by_cases hk : p k
    · simp only [hk, ite_true, star_star, one_smul, neg_smul]
      have := T.car_mixed k k
      simp only [ite_true] at this
      rw [← this]; abel
    · simp [hk]
  simp only [numOp, e, Finset.sum_add_distrib, ← Finset.sum_smul, Finset.sum_boole]

/-- In a vacuum, a combination Σ sₖ cₖ†cₖ has zero second moment. -/
lemma vac_sq (T : CARSystem ι 𝒜) {ρ₀ : State 𝒜} (hvac : T.IsVacuum ρ₀) (s : ι → ℂ) :
    ρ₀.ω ((∑ k, s k • (star (T.c k) * T.c k)) * ∑ k, s k • (star (T.c k) * T.c k)) = 0 := by
  rw [Finset.mul_sum, map_sum]
  refine Finset.sum_eq_zero fun k _ => ?_
  rw [mul_smul_comm, map_smul, ← mul_assoc, vac_c hvac, smul_zero]

end num

section charge

variable {ιe ιd : Type*} [Fintype ιe] [DecidableEq ιe] [Fintype ιd] [DecidableEq ιd]

/-- Charge Q = Σ bᵢ†bᵢ - Σ dⱼ†dⱼ. -/
def charge (S : CARSystem (ιe ⊕ ιd) 𝒜) : 𝒜 :=
  ∑ i, star (S.c (.inl i)) * S.c (.inl i) - ∑ j, star (S.c (.inr j)) * S.c (.inr j)

/-- A state has definite charge q when Q - q has zero second moment. -/
def HasCharge (S : CARSystem (ιe ⊕ ιd) 𝒜) (ρ : State 𝒜) (q : ℂ) : Prop :=
  ρ.ω ((S.charge - q • 1) * (S.charge - q • 1)) = 0

lemma charge_ph (C : CARSystem (ιe ⊕ ιd) 𝒜) :
    (C.ph).charge = C.numOp - (Fintype.card ιd : ℂ) • (1 : 𝒜) := by
  have e : ∀ j, C.c (.inr j) * star (C.c (.inr j)) = 1 - star (C.c (.inr j)) * C.c (.inr j) := by
    intro j; rw [eq_sub_iff_add_eq, C.car_mixed]; simp
  simp only [charge, ph, Sum.elim_inl, Sum.elim_inr, star_star, e, numOp, Fintype.sum_sum_type,
    Finset.sum_sub_distrib, Finset.sum_const, Finset.card_univ]
  rw [← Nat.cast_smul_eq_nsmul ℂ]
  abel

end charge

/-- tr(M P) = -tr M₋ for P the projector onto any set of eigenvectors that contains every negative
level and only nonpositive ones. -/
lemma trace_fillProj {n : Type*} [Fintype n] [DecidableEq n] {M : Matrix n n ℂ}
    (hM : M.IsHermitian) (p : n → Prop) [DecidablePred p]
    (h1 : ∀ k, hM.eigenvalues k < 0 → p k) (h2 : ∀ k, p k → hM.eigenvalues k ≤ 0) :
    (M * ((hM.eigenvectorUnitary : Matrix n n ℂ) * diagonal (fun k => if p k then (1 : ℂ) else 0)
        * (hM.eigenvectorUnitary : Matrix n n ℂ)ᴴ)).trace = -(M⁻).trace := by
  set U := (hM.eigenvectorUnitary : Matrix n n ℂ) with hUdef
  have hUU : Uᴴ * U = 1 := by
    rw [← Matrix.star_eq_conjTranspose]
    exact Matrix.mem_unitaryGroup_iff'.1 hM.eigenvectorUnitary.2
  have hN : M⁻ = U * diagonal (RCLike.ofReal ∘ (fun x : ℝ => x⁻) ∘ hM.eigenvalues) * Uᴴ := by
    rw [CFC.negPart_def, cfcₙ_eq_cfc, hM.cfc_eq]
    simp [Matrix.IsHermitian.cfc, Unitary.conjStarAlgAut_apply, U, Matrix.star_eq_conjTranspose]
  have hM' : M = U * diagonal (RCLike.ofReal ∘ hM.eigenvalues) * Uᴴ := by
    conv_lhs => rw [hM.spectral_theorem]
    simp [Unitary.conjStarAlgAut_apply, U, Matrix.star_eq_conjTranspose]
  set D := diagonal (fun k => if p k then (1 : ℂ) else 0) with hD
  set ev := hM.eigenvalues with hev
  clear_value U D ev
  rw [hN, hM', conj_mul_conj hUU, trace_conj_unitary hUU, trace_conj_unitary hUU, hD,
    diagonal_mul_diagonal, trace_diagonal, trace_diagonal, ← Finset.sum_neg_distrib]
  refine Finset.sum_congr rfl fun k _ => ?_
  simp only [Function.comp_apply]
  split_ifs with h
  · rw [negPart_eq_neg.2 (h2 k h)]; push_cast; ring
  · have : 0 ≤ ev k := not_lt.1 fun h' => h (h1 k h')
    rw [negPart_eq_zero.2 this]; simp

/-- **Paper II (2.5) Prop 2, finite form.** With Aᵉ = Aᵈ = A and Bᵀ = -B, the ground value
tr A - tr S₋ is reached by a state of definite charge zero. -/
theorem ground_charge_zero {ι : Type*} [Fintype ι] [DecidableEq ι] (A B : Matrix ι ι ℂ)
    (hA : A.IsHermitian) (hB : Bᵀ = -B) :
    ∃ (X : Type) (_ : Fintype X) (_ : DecidableEq X) (S : CARSystem (ι ⊕ ι) (Matrix X X ℂ))
      (ρ : State (Matrix X X ℂ)),
      S.HasCharge ρ 0 ∧ ρ.ω (S.stress A A B) = A.trace - ((Sblock A A B)⁻).trace := by
  obtain ⟨X, _, _, R, ρ₀, hvac⟩ := FNE.Fock.fock_exists (ι ⊕ ι)
  have hM : (Sblock A A B).IsHermitian := FNE.PaperIIPairing.Sp_isHermitian hA
  obtain ⟨hev, hcount⟩ := FNE.PaperIIPairing.fill_count (B := B) hA hB
  change Even (Finset.univ.filter fun k => hM.eigenvalues k = 0).card at hev
  change (Finset.univ.filter fun k => hM.eigenvalues k < 0).card
      + (Finset.univ.filter fun k => hM.eigenvalues k = 0).card / 2 = Fintype.card ι at hcount
  obtain ⟨Z, hZsub, hZcard⟩ := Finset.exists_subset_card_eq
    (Nat.div_le_self (Finset.univ.filter fun k => hM.eigenvalues k = 0).card 2)
  let p : ι ⊕ ι → Prop := fun k => hM.eigenvalues k < 0 ∨ k ∈ Z
  have hZ0 : ∀ k ∈ Z, hM.eigenvalues k = 0 := fun k hk => (Finset.mem_filter.1 (hZsub hk)).2
  have hpcard : (Finset.univ.filter p).card = Fintype.card ι := by
    rw [Finset.filter_or, Finset.card_union_of_disjoint]
    · rw [show (Finset.univ.filter fun k => k ∈ Z) = Z by ext k; simp, hZcard, hcount]
    · rw [Finset.disjoint_left]
      intro k hk hkZ
      have h0 := hZ0 k (Finset.mem_filter.1 hkZ).2
      have := (Finset.mem_filter.1 hk).2
      linarith
  set U := (hM.eigenvectorUnitary : Matrix (ι ⊕ ι) (ι ⊕ ι) ℂ) with hUdef
  have hU : U * Uᴴ = 1 := by
    rw [← Matrix.star_eq_conjTranspose]
    exact Matrix.mem_unitaryGroup_iff.1 hM.eigenvectorUnitary.2
  have hU' : Uᴴ * U = 1 := by
    rw [← Matrix.star_eq_conjTranspose]
    exact Matrix.mem_unitaryGroup_iff'.1 hM.eigenvectorUnitary.2
  let C := (R.flip p).rotate U hU
  refine ⟨X, inferInstance, inferInstance, C.ph, ρ₀, ?_, ?_⟩
  · unfold HasCharge
    rw [charge_ph, numOp_rotate _ _ hU hU', numOp_flip, hpcard, zero_smul, sub_zero,
      add_sub_cancel_left]
    exact vac_sq R hvac _
  · rw [stress_ph, map_add, oneBody_trace, map_smul, ρ₀.map_one, smul_eq_mul, mul_one,
      gamma_ph_ph, gamma_rotate, gamma_flip_vac _ hvac, trace_fillProj hM p (fun k h => Or.inl h)]
    · ring
    · rintro k (h | h)
      · exact h.le
      · exact (hZ0 k h).le

/-- **Paper II (2.5) Prop 2, finite form**: the minimum of ⟨T⟩ over zero-charge states equals the
unrestricted minimum tr A - tr S₋. -/
theorem ground_value_charge_zero {ι : Type*} [Fintype ι] [DecidableEq ι] (A B : Matrix ι ι ℂ)
    (hA : A.IsHermitian) (hB : Bᵀ = -B) :
    (∀ {𝒜 : Type*} [Ring 𝒜] [StarRing 𝒜] [Algebra ℂ 𝒜] [StarModule ℂ 𝒜]
        (S : CARSystem (ι ⊕ ι) 𝒜) (ρ : State 𝒜),
        A.trace.re - ((Sblock A A B)⁻).trace.re ≤ (ρ.ω (S.stress A A B)).re) ∧
    ∃ (X : Type) (_ : Fintype X) (_ : DecidableEq X) (S : CARSystem (ι ⊕ ι) (Matrix X X ℂ))
      (ρ : State (Matrix X X ℂ)),
      S.HasCharge ρ 0 ∧ (ρ.ω (S.stress A A B)).re = A.trace.re - ((Sblock A A B)⁻).trace.re := by
  refine ⟨fun S ρ => S.ground_lower ρ A A B hA hA, ?_⟩
  obtain ⟨X, h1, h2, S, ρ, hq, h⟩ := ground_charge_zero A B hA hB
  exact ⟨X, h1, h2, S, ρ, hq, by rw [h, Complex.sub_re]⟩

end FNE.CAR.CARSystem
