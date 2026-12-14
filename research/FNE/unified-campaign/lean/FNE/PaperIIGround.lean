/-
# Paper II, §5: the finite-dimensional ground-state formula

With b = electron annihilators and d = positron annihilators, the particle-hole operators
C = (b, d†) again obey the CAR (`ph`). For the stress T = dΓ(Aᵉ) + dΓ(Aᵈ) + Σ Bᵢⱼ bᵢ†dⱼ† + h.c.
(`stress`, as in Paper IV) and S = [[Aᵉ, B], [B†, -Aᵈᵀ]]:

* `stress_ph`    : T = C† S C + tr Aᵈ   (reordering the last block),
* `ground_lower` : ⟨T⟩ ≥ tr Aᵈ - tr S₋ for every state,

so q = tr Aᵈ - tr S₋ is a lower bound in every representation; at B = 0 it is -tr(Aᵉ)₋ - tr(Aᵈ)₋.
-/
import FNE.PaperIVThm2

open scoped MatrixOrder ComplexOrder Matrix BigOperators

noncomputable section

set_option linter.unusedSectionVars false

namespace FNE.CAR.CARSystem

open Matrix FNE.PaperIVBridge

variable {𝒜 : Type*} [Ring 𝒜] [StarRing 𝒜] [Algebra ℂ 𝒜] [StarModule ℂ 𝒜]
variable {ιe ιd : Type*} [Fintype ιe] [DecidableEq ιe] [Fintype ιd] [DecidableEq ιd]
variable (S : CARSystem (ιe ⊕ ιd) 𝒜) (ρ : State 𝒜)

/-- The particle-hole system C = (b, d†). -/
def ph : CARSystem (ιe ⊕ ιd) 𝒜 where
  c := Sum.elim (fun i => S.c (.inl i)) (fun j => star (S.c (.inr j)))
  car_mixed := by
    rintro (i | j) (i' | j')
    · simpa using S.car_mixed (.inl i) (.inl i')
    · simp only [Sum.elim_inl, Sum.elim_inr, star_star, reduceCtorEq, ite_false]
      exact S.car_aa _ _
    · simp only [Sum.elim_inl, Sum.elim_inr, reduceCtorEq, ite_false]
      rw [← star_mul, ← star_mul, ← star_add, add_comm, S.car_aa, star_zero]
    · simp only [Sum.elim_inr, star_star, Sum.inr.injEq]
      rw [add_comm, S.car_mixed (.inr j') (.inr j)]
      simp only [Sum.inr.injEq]
      exact if_congr eq_comm rfl rfl
  car_aa := by
    rintro (i | j) (i' | j')
    · exact S.car_aa _ _
    · simpa using S.car_mixed (.inl i) (.inr j')
    · simpa [add_comm] using S.car_mixed (.inl i') (.inr j)
    · simp only [Sum.elim_inr]
      rw [← star_mul, ← star_mul, ← star_add, add_comm, S.car_aa, star_zero]

/-- S = [[Aᵉ, B], [B†, -Aᵈᵀ]]. -/
def Sblock (Ae : Matrix ιe ιe ℂ) (Ad : Matrix ιd ιd ℂ) (B : Matrix ιe ιd ℂ) :
    Matrix (ιe ⊕ ιd) (ιe ⊕ ιd) ℂ :=
  fromBlocks Ae B Bᴴ (-Adᵀ)

lemma Sblock_isHermitian (Ae : Matrix ιe ιe ℂ) (Ad : Matrix ιd ιd ℂ) (B : Matrix ιe ιd ℂ)
    (hAe : Ae.IsHermitian) (hAd : Ad.IsHermitian) : (Sblock Ae Ad B).IsHermitian := by
  unfold Sblock
  refine IsHermitian.fromBlocks hAe (by simp) ?_
  unfold IsHermitian
  rw [conjTranspose_neg]
  congr 1
  ext i j
  simp only [conjTranspose_apply, transpose_apply]
  exact congrFun (congrFun hAd.eq j) i

/-- The hole-hole block: Σ (-Aᵈᵀ)ⱼⱼ' dⱼ dⱼ'† = -tr Aᵈ + Σ Aᵈ dⱼ† dⱼ'. -/
lemma hole_block (Ad : Matrix ιd ιd ℂ) :
    ∑ j : ιd, ∑ j' : ιd, (-Adᵀ) j j' • (S.c (.inr j) * star (S.c (.inr j')))
      = -(Ad.trace • (1 : 𝒜)) +
        ∑ j : ιd, ∑ j' : ιd, Ad j j' • (star (S.c (.inr j)) * S.c (.inr j')) := by
  have e : ∀ j j' : ιd, S.c (.inr j) * star (S.c (.inr j'))
      = (if j = j' then (1 : 𝒜) else 0) - star (S.c (.inr j')) * S.c (.inr j) := by
    intro j j'
    rw [eq_sub_iff_add_eq, S.car_mixed]; simp
  have step : ∀ j j' : ιd, (-Adᵀ) j j' • (S.c (.inr j) * star (S.c (.inr j')))
      = -((if j = j' then Ad j j' else 0) • (1 : 𝒜))
        + Ad j' j • (star (S.c (.inr j')) * S.c (.inr j)) := by
    intro j j'
    rw [e, Matrix.neg_apply, Matrix.transpose_apply, smul_sub, neg_smul, neg_smul]
    split_ifs with h
    · subst h; simp
    · simp
  simp only [step, Finset.sum_add_distrib, Finset.sum_neg_distrib, ite_smul, zero_smul,
    Finset.sum_ite_eq, Finset.mem_univ, ite_true]
  rw [Finset.sum_comm (f := fun j j' => Ad j' j • (star (S.c (.inr j')) * S.c (.inr j)))]
  simp only [Matrix.trace, Matrix.diag, Finset.sum_smul]

/-- **T = C† S C + tr Aᵈ.** -/
theorem stress_ph (Ae : Matrix ιe ιe ℂ) (Ad : Matrix ιd ιd ℂ) (B : Matrix ιe ιd ℂ) :
    S.stress Ae Ad B = (S.ph).oneBody (Sblock Ae Ad B) + Ad.trace • (1 : 𝒜) := by
  have lhs : S.stress Ae Ad B =
      (∑ i : ιe, ∑ i' : ιe, Ae i i' • (star (S.c (.inl i)) * S.c (.inl i')))
      + (∑ j : ιd, ∑ j' : ιd, Ad j j' • (star (S.c (.inr j)) * S.c (.inr j')))
      + S.pairOp B + star (S.pairOp B) := by
    simp [stress, oneBody, Fintype.sum_sum_type]
  have rhs : (S.ph).oneBody (Sblock Ae Ad B) =
      (∑ i : ιe, ∑ i' : ιe, Ae i i' • (star (S.c (.inl i)) * S.c (.inl i')))
      + S.pairOp B
      + (∑ j : ιd, ∑ i : ιe, star (B i j) • (S.c (.inr j) * S.c (.inl i)))
      + ∑ j : ιd, ∑ j' : ιd, (-Adᵀ) j j' • (S.c (.inr j) * star (S.c (.inr j'))) := by
    simp only [oneBody, ph, Sblock, Fintype.sum_sum_type, fromBlocks_apply₁₁,
      fromBlocks_apply₁₂, fromBlocks_apply₂₁, fromBlocks_apply₂₂, Sum.elim_inl, Sum.elim_inr,
      star_star, conjTranspose_apply, pairOp, Finset.sum_add_distrib]
    abel
  rw [lhs, rhs, hole_block, star_pairOp,
    Finset.sum_comm (f := fun j i => star (B i j) • (S.c (.inr j) * S.c (.inl i)))]
  abel

/-- 0 ≤ Z ≤ 1 and tr M₋ give Re tr(M Z) ≥ -tr M₋. -/
lemma trace_step_one {n : Type*} [Fintype n] [DecidableEq n] {M Z : Matrix n n ℂ}
    (hM : M.IsHermitian) (hZ : Z.PosSemidef) (hZ1 : (1 - Z).PosSemidef) :
    -(M⁻).trace.re ≤ (M * Z).trace.re := by
  have hMs : IsSelfAdjoint M := hM
  have hP : (M⁺).PosSemidef := Matrix.nonneg_iff_posSemidef.1 (CFC.posPart_nonneg M)
  have hN : (M⁻).PosSemidef := Matrix.nonneg_iff_posSemidef.1 (CFC.negPart_nonneg M)
  have hsplit : M = M⁺ - M⁻ := (CFC.posPart_sub_negPart M hMs).symm
  have h1 := FNE.TraceStep.trace_mul_nonneg hP hZ
  have h2 := FNE.TraceStep.trace_mul_nonneg hN hZ1
  have e : (M * Z).trace = (M⁺ * Z).trace + (M⁻ * (1 - Z)).trace - (M⁻).trace := by
    rw [show (M * Z).trace = ((M⁺ - M⁻) * Z).trace by rw [← hsplit]]
    simp only [Matrix.sub_mul, Matrix.mul_sub, Matrix.trace_sub, Matrix.mul_one]
    ring
  have h1r := (Complex.le_def.1 h1).1
  have h2r := (Complex.le_def.1 h2).1
  simp only [Complex.zero_re] at h1r h2r
  rw [e, Complex.sub_re, Complex.add_re]
  linarith

/-- **Paper II §5, lower bound**: ⟨T⟩ ≥ tr Aᵈ - tr S₋ for every state. -/
theorem ground_lower (Ae : Matrix ιe ιe ℂ) (Ad : Matrix ιd ιd ℂ) (B : Matrix ιe ιd ℂ)
    (hAe : Ae.IsHermitian) (hAd : Ad.IsHermitian) :
    Ad.trace.re - ((Sblock Ae Ad B)⁻).trace.re ≤ (ρ.ω (S.stress Ae Ad B)).re := by
  rw [stress_ph, map_add, oneBody_trace, map_smul, ρ.map_one, smul_eq_mul, mul_one,
    Complex.add_re]
  have := trace_step_one (Sblock_isHermitian Ae Ad B hAe hAd) ((S.ph).gamma_posSemidef ρ)
    ((S.ph).one_sub_gamma_posSemidef ρ)
  linarith

end FNE.CAR.CARSystem
