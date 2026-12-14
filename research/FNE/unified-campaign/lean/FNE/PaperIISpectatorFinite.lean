/-
# Paper II (draft 2.5), Prop 2, nonzero charge: the finite spectator formula

Electron modes ι ⊕ σ and positron modes ι ⊕ τ: ι are the neutral packet modes (shared by both
species, so Aᵉ and Aᵈ have the same neutral block A), σ are electron spectators and τ positron
spectators. `spectator_sector` builds, from the Fock vacuum, a state of definite charge
|σ| - |τ| whose stress mean is

  tr A - tr (S_neutral)₋ + Σ_{s ∈ σ} Aᵉ(s,s) + Σ_{t ∈ τ} Aᵈ(t,t),

i.e. the zero-charge ground value of the neutral block plus each spectator's own one-body mean.
Every coupling between spectators and neutral modes, and between spectators, drops out: these
are the paper's "cross means vanish by definite spectator occupation".
-/
import FNE.PaperIICharge

open scoped MatrixOrder ComplexOrder Matrix BigOperators

noncomputable section

set_option linter.unusedSectionVars false

namespace FNE.CAR.CARSystem

open Matrix

variable {ι σ τ : Type*} [Fintype ι] [DecidableEq ι] [Fintype σ] [DecidableEq σ]
  [Fintype τ] [DecidableEq τ]

/-- The regrouping (ι ⊕ σ) ⊕ (ι ⊕ τ) ≃ (ι ⊕ ι) ⊕ (σ ⊕ τ): neutral modes first, spectators last. -/
abbrev grp (ι σ τ : Type*) : (ι ⊕ σ) ⊕ (ι ⊕ τ) ≃ (ι ⊕ ι) ⊕ (σ ⊕ τ) := Equiv.sumSumSumComm ι σ ι τ

lemma trace_submatrix_equiv {m n : Type*} [Fintype m] [Fintype n] (M : Matrix n n ℂ) (e : m ≃ n) :
    (M.submatrix e e).trace = M.trace := by
  simp only [Matrix.trace, Matrix.diag, submatrix_apply]
  exact e.sum_comp (fun y => M y y)

/-- The neutral block of the regrouped S matrix is the neutral S matrix. -/
lemma sblock_grp_11 (Ae : Matrix (ι ⊕ σ) (ι ⊕ σ) ℂ) (Ad : Matrix (ι ⊕ τ) (ι ⊕ τ) ℂ)
    (B : Matrix (ι ⊕ σ) (ι ⊕ τ) ℂ) (hAd : Ad.toBlocks₁₁ = Ae.toBlocks₁₁) :
    ((Sblock Ae Ad B).submatrix (grp ι σ τ).symm (grp ι σ τ).symm).toBlocks₁₁
      = Sblock Ae.toBlocks₁₁ Ae.toBlocks₁₁ B.toBlocks₁₁ := by
  have h : ∀ i j, Ad (.inl i) (.inl j) = Ae (.inl i) (.inl j) := fun i j =>
    congrFun (congrFun hAd i) j
  ext (i | i) (j | j) <;> simp [Sblock, toBlocks₁₁, Equiv.sumSumSumComm, h]

/-- The spectator block of the regrouped S matrix. -/
lemma sblock_grp_22 (Ae : Matrix (ι ⊕ σ) (ι ⊕ σ) ℂ) (Ad : Matrix (ι ⊕ τ) (ι ⊕ τ) ℂ)
    (B : Matrix (ι ⊕ σ) (ι ⊕ τ) ℂ) :
    ((Sblock Ae Ad B).submatrix (grp ι σ τ).symm (grp ι σ τ).symm).toBlocks₂₂
      = Sblock Ae.toBlocks₂₂ Ad.toBlocks₂₂ B.toBlocks₂₂ := by
  ext (i | i) (j | j) <;> simp [Sblock, toBlocks₂₂, Equiv.sumSumSumComm]

/-- tr(M · (G ⊕ H)) = tr(M₁₁ G) + tr(M₂₂ H). -/
lemma trace_mul_blockDiag {m n : Type*} [Fintype m] [Fintype n] [DecidableEq m] [DecidableEq n]
    (M : Matrix (m ⊕ n) (m ⊕ n) ℂ) (G : Matrix m m ℂ) (H : Matrix n n ℂ) :
    (M * fromBlocks G 0 0 H).trace = (M.toBlocks₁₁ * G).trace + (M.toBlocks₂₂ * H).trace := by
  conv_lhs => rw [← fromBlocks_toBlocks M]
  rw [fromBlocks_multiply, trace_fromBlocks]
  simp

/-- **Paper II (2.5) Prop 2, spectator formula.** With neutral blocks Aᵉ₁₁ = Aᵈ₁₁ = A Hermitian
and B₁₁ antisymmetric, some state of definite charge |σ| - |τ| has stress mean equal to the
neutral zero-charge ground value plus the spectators' own one-body means. -/
theorem spectator_sector (Ae : Matrix (ι ⊕ σ) (ι ⊕ σ) ℂ) (Ad : Matrix (ι ⊕ τ) (ι ⊕ τ) ℂ)
    (B : Matrix (ι ⊕ σ) (ι ⊕ τ) ℂ) (hAd : Ad.toBlocks₁₁ = Ae.toBlocks₁₁)
    (hA : Ae.toBlocks₁₁.IsHermitian) (hB : B.toBlocks₁₁ᵀ = -B.toBlocks₁₁) :
    ∃ (X : Type) (_ : Fintype X) (_ : DecidableEq X)
      (S : CARSystem ((ι ⊕ σ) ⊕ (ι ⊕ τ)) (Matrix X X ℂ)) (ρ : State (Matrix X X ℂ)),
      S.HasCharge ρ ((Fintype.card σ : ℂ) - Fintype.card τ) ∧
      ρ.ω (S.stress Ae Ad B) = Ae.toBlocks₁₁.trace
          - ((Sblock Ae.toBlocks₁₁ Ae.toBlocks₁₁ B.toBlocks₁₁)⁻).trace
          + ∑ s, Ae (.inr s) (.inr s) + ∑ t, Ad (.inr t) (.inr t) := by
  set A := Ae.toBlocks₁₁ with hAdef
  set Bn := B.toBlocks₁₁ with hBndef
  set e := grp ι σ τ with hedef
  obtain ⟨X, _, _, R, ρ₀, hvac⟩ := FNE.Fock.fock_exists ((ι ⊕ σ) ⊕ (ι ⊕ τ))
  have hM : (Sblock A A Bn).IsHermitian := FNE.PaperIIPairing.Sp_isHermitian hA
  obtain ⟨hev, hcount⟩ := FNE.PaperIIPairing.fill_count (B := Bn) hA hB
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
  -- occupation pattern: neutral levels by p, electron spectators filled, positron spectators empty
  let b : (ι ⊕ ι) ⊕ (σ ⊕ τ) → Bool :=
    Sum.elim (fun k => decide (p k)) (Sum.elim (fun _ => true) (fun _ => false))
  let gn : ι ⊕ ι → ℂ := fun k => if p k then 1 else 0
  let gs : σ ⊕ τ → ℂ := Sum.elim (fun _ => 1) (fun _ => 0)
  let pf : (ι ⊕ σ) ⊕ (ι ⊕ τ) → Prop := fun x => b (e x) = true
  have hD : diagonal (fun x => if pf x then (1 : ℂ) else 0)
      = (fromBlocks (diagonal gn) 0 0 (diagonal gs)).submatrix e e := by
    rw [fromBlocks_diagonal, submatrix_diagonal_equiv]
    congr 1; funext x
    simp only [Function.comp_apply, pf, gn, gs]
    rcases e x with k | s | t <;> simp [b]
  set Un := (hM.eigenvectorUnitary : Matrix (ι ⊕ ι) (ι ⊕ ι) ℂ) with hUndef
  have hUn : Un * Unᴴ = 1 := by
    rw [← Matrix.star_eq_conjTranspose]
    exact Matrix.mem_unitaryGroup_iff.1 hM.eigenvectorUnitary.2
  have hUn' : Unᴴ * Un = 1 := by
    rw [← Matrix.star_eq_conjTranspose]
    exact Matrix.mem_unitaryGroup_iff'.1 hM.eigenvectorUnitary.2
  let blk : Matrix ((ι ⊕ ι) ⊕ (σ ⊕ τ)) ((ι ⊕ ι) ⊕ (σ ⊕ τ)) ℂ := fromBlocks Un 0 0 1
  let W := blk.submatrix e e
  have hWh : Wᴴ = blkᴴ.submatrix e e := conjTranspose_submatrix _ _ _
  have hW : W * Wᴴ = 1 := by
    rw [hWh, submatrix_mul_equiv, fromBlocks_conjTranspose, fromBlocks_multiply]
    simp [hUn]
  have hW' : Wᴴ * W = 1 := by
    rw [hWh, submatrix_mul_equiv, fromBlocks_conjTranspose, fromBlocks_multiply]
    simp [hUn']
  let C := (R.flip pf).rotate W hW
  refine ⟨X, inferInstance, inferInstance, C.ph, ρ₀, ?_, ?_⟩
  · -- charge
    have hcard : (Finset.univ.filter pf).card = Fintype.card ι + Fintype.card σ := by
      rw [Finset.card_filter]
      rw [e.sum_comp (fun y => if b y = true then 1 else 0)]
      rw [Fintype.sum_sum_type]
      have hn : (∑ k : ι ⊕ ι, if b (Sum.inl k) = true then 1 else 0) = Fintype.card ι := by
        rw [← hpcard, Finset.card_filter]; simp [b]; rfl
      rw [hn]
      simp [b, Fintype.sum_sum_type]
    unfold HasCharge
    rw [charge_ph, numOp_rotate _ _ hW hW', numOp_flip, hcard]
    have : ∀ Y : Matrix X X ℂ, ((↑(Fintype.card ι + Fintype.card σ) : ℂ) • (1 : Matrix X X ℂ) + Y
        - (Fintype.card (ι ⊕ τ) : ℂ) • 1 - ((Fintype.card σ : ℂ) - Fintype.card τ) • 1) = Y := by
      intro Y
      rw [Fintype.card_sum]; push_cast
      module
    rw [this]
    exact vac_sq R hvac _
  · -- stress mean
    rw [stress_ph, map_add, oneBody_trace, map_smul, ρ₀.map_one, smul_eq_mul, mul_one,
      gamma_ph_ph, gamma_rotate, gamma_flip_vac _ hvac, hD, hWh, submatrix_mul_equiv,
      submatrix_mul_equiv]
    have hS : Sblock Ae Ad B = ((Sblock Ae Ad B).submatrix e.symm e.symm).submatrix e e := by
      simp [submatrix_submatrix]
    rw [hS, submatrix_mul_equiv, trace_submatrix_equiv]
    have hblk : blk * fromBlocks (diagonal gn) 0 0 (diagonal gs) * blkᴴ
        = fromBlocks (Un * diagonal gn * Unᴴ) 0 0 (diagonal gs) := by
      simp only [blk, fromBlocks_conjTranspose, fromBlocks_multiply]
      simp
    rw [hblk, trace_mul_blockDiag, sblock_grp_11 Ae Ad B hAd, sblock_grp_22,
      trace_fillProj hM p (fun k h => Or.inl h)]
    · have hspec : (Sblock Ae.toBlocks₂₂ Ad.toBlocks₂₂ B.toBlocks₂₂ * diagonal gs).trace
          = ∑ s, Ae (.inr s) (.inr s) := by
        simp [Matrix.trace, mul_diagonal, Fintype.sum_sum_type, Sblock, gs, toBlocks₂₂]
      have hAdtr : Ad.trace = A.trace + ∑ t, Ad (.inr t) (.inr t) := by
        rw [← hAd]
        simp [Matrix.trace, Fintype.sum_sum_type, toBlocks₁₁]
      rw [hspec, hAdtr]
      ring
    · rintro k (h | h)
      · exact h.le
      · exact (hZ0 k h).le

end FNE.CAR.CARSystem
