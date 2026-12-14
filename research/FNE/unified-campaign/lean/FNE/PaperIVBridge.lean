/-
# Paper IV, Theorem 2: the key estimate and the trace test, from the CAR

Here the order facts that `FNE.PaperIV.key_estimate` took as inputs are proved from the CAR for an
arbitrary state (`FNE.CARBounds`), and the trace test `hZtest` of `theorem2_collect` is derived
with `FNE.TraceStep`.

Setting: electron modes `Sum.inl`, positron modes `Sum.inr` of one CAR system; γₑ, γ_d the number
densities, aᵢⱼ = ⟨d_j b_i⟩ the pair amplitude, Pₑ, P_d orthogonal projections (energies ≤ L),
a₀ = (Pₑ ⊗ P_d) a = Pₑ a P_dᵀ, a₁ = a - a₀, and R(f) = f fᴴ ⊕ fᵀ (fᵀ)ᴴ.

* `key_estimate_e`, `key_estimate_d` : 0 ≤ 2Z ≤ 4I on each species block, any state.
* `Z_bounds` : 0 ≤ Z ≤ 2I for Z = γ + PγP - ½R(a₁) on the whole space.
* `trace_test` : tr(M Z) ≥ -2D whenever M is Hermitian with tr(M)₋ ≤ D.
* `theorem2_CAR` : the bound of Theorem 2 with `hZtest` discharged.
-/
import FNE.CARBounds
import FNE.TraceStep
import FNE.PaperIV
import FNE.Fock

open scoped MatrixOrder ComplexOrder Matrix BigOperators

noncomputable section

namespace FNE.PaperIVBridge

open Matrix FNE.CAR

section Proj
variable {n m : Type*} [Fintype n] [DecidableEq n] [Fintype m] [DecidableEq m]

/-- Orthogonal projection. -/
structure IsProj (P : Matrix n n ℂ) : Prop where
  herm : Pᴴ = P
  idem : P * P = P

lemma IsProj.transpose {P : Matrix n n ℂ} (h : IsProj P) : IsProj Pᵀ where
  herm := by
    ext i j
    have := congrFun (congrFun h.herm j) i
    simpa [conjTranspose_apply] using this
  idem := by rw [← transpose_mul, h.idem]

lemma IsProj.le_one {P : Matrix n n ℂ} (h : IsProj P) : P ≤ 1 := by
  rw [le_iff]
  have e : 1 - P = (1 - P) * (1 - P)ᴴ := by
    rw [conjTranspose_sub, conjTranspose_one, h.herm, sub_mul, mul_sub, mul_sub, h.idem]; simp
  rw [e]; exact posSemidef_self_mul_conjTranspose _

lemma IsProj.conj_mono {P : Matrix n n ℂ} (h : IsProj P) {A B : Matrix n n ℂ} (hAB : A ≤ B) :
    P * A * P ≤ P * B * P := by
  rw [le_iff] at hAB ⊢
  have e : P * B * P - P * A * P = P * (B - A) * Pᴴ := by rw [h.herm, mul_sub, sub_mul]
  rw [e]; exact hAB.mul_mul_conjTranspose_same P

lemma IsProj.conj_le_one {P : Matrix n n ℂ} (h : IsProj P) {A : Matrix n n ℂ} (hA : A ≤ 1) :
    P * A * P ≤ 1 :=
  calc P * A * P ≤ P * 1 * P := h.conj_mono hA
    _ = P := by rw [Matrix.mul_one, h.idem]
    _ ≤ 1 := h.le_one

/-- Contraction on the other leg: if a aᴴ ≤ γ and Q Qᴴ ≤ I then (P a Q)(P a Q)ᴴ ≤ P γ P. -/
lemma contraction {P : Matrix n n ℂ} (hP : IsProj P) (γ : Matrix n n ℂ) (a : Matrix n m ℂ)
    (Q : Matrix m m ℂ) (ha : a * aᴴ ≤ γ) (hQ : Q * Qᴴ ≤ 1) :
    (P * a * Q) * (P * a * Q)ᴴ ≤ P * γ * P := by
  have e1 : (P * a * Q) * (P * a * Q)ᴴ = (P * a) * (Q * Qᴴ) * (P * a)ᴴ := by
    simp only [conjTranspose_mul, Matrix.mul_assoc]
  have e2 : (P * a) * (P * a)ᴴ = P * (a * aᴴ) * P := by
    simp only [conjTranspose_mul, hP.herm, Matrix.mul_assoc]
  calc (P * a * Q) * (P * a * Q)ᴴ = (P * a) * (Q * Qᴴ) * (P * a)ᴴ := e1
    _ ≤ (P * a) * (1 : Matrix m m ℂ) * (P * a)ᴴ := by
        rw [le_iff] at hQ ⊢
        rw [← Matrix.sub_mul, ← Matrix.mul_sub]
        exact hQ.mul_mul_conjTranspose_same _
    _ = P * (a * aᴴ) * P := by rw [Matrix.mul_one, e2]
    _ ≤ P * γ * P := hP.conj_mono ha

/-- Block-diagonal matrices of PSD blocks are PSD. -/
lemma fromBlocks_psd {A : Matrix n n ℂ} {B : Matrix m m ℂ} (hA : A.PosSemidef)
    (hB : B.PosSemidef) : (fromBlocks A 0 0 B).PosSemidef := by
  refine PosSemidef.of_dotProduct_mulVec_nonneg
    (IsHermitian.fromBlocks hA.1 (by simp) hB.1) fun x => ?_
  have h1 := hA.dotProduct_mulVec_nonneg (fun i => x (Sum.inl i))
  have h2 := hB.dotProduct_mulVec_nonneg (fun j => x (Sum.inr j))
  rw [fromBlocks_mulVec]
  simp only [dotProduct, Fintype.sum_sum_type, Sum.elim_inl, Sum.elim_inr, zero_mulVec,
    add_zero, zero_add, Pi.star_apply] at h1 h2 ⊢
  exact add_nonneg h1 h2

end Proj

end FNE.PaperIVBridge

namespace FNE.CAR.CARSystem

open Matrix FNE.PaperIVBridge

variable {𝒜 : Type*} [Ring 𝒜] [StarRing 𝒜] [Algebra ℂ 𝒜] [StarModule ℂ 𝒜]
variable {ιe ιd : Type*} [Fintype ιe] [DecidableEq ιe] [Fintype ιd] [DecidableEq ιd]

variable (S : CARSystem (ιe ⊕ ιd) 𝒜) (ρ : State 𝒜)

/-- Positron number density. -/
def gammaD : Matrix ιd ιd ℂ := fun i j => ρ.ω (star (S.c (.inr j)) * S.c (.inr i))

/-- Electron leg R(f) = f fᴴ. -/
def Re (f : Matrix ιe ιd ℂ) : Matrix ιe ιe ℂ := f * fᴴ
/-- Positron leg R(f) = fᵀ (fᵀ)ᴴ. -/
def Rd (f : Matrix ιe ιd ℂ) : Matrix ιd ιd ℂ := fᵀ * fᵀᴴ

lemma gammaE_le_one : S.gammaE ρ ≤ 1 := by
  rw [le_iff]
  have h := (S.one_sub_gamma_posSemidef ρ).submatrix (Sum.inl : ιe → ιe ⊕ ιd)
  have e : (1 - S.gamma ρ).submatrix Sum.inl Sum.inl = 1 - S.gammaE ρ := by
    ext i j; simp [Matrix.one_apply, gammaE, gamma]
  rwa [e] at h

/-- Key estimate on the electron block: 0 ≤ 2γ + 2PγP - R(a₁) ≤ 4I. -/
theorem key_estimate_e (Pe : Matrix ιe ιe ℂ) (Pd : Matrix ιd ιd ℂ) (hPe : IsProj Pe)
    (hPd : IsProj Pd) :
    let a := S.alpha ρ
    let a₁ := a - Pe * a * Pdᵀ
    let γ := S.gammaE ρ
    0 ≤ 2 • γ + 2 • (Pe * γ * Pe) - Re a₁ ∧ 2 • γ + 2 • (Pe * γ * Pe) - Re a₁ ≤ 4 • 1 := by
  intro a a₁ γ
  have ha : a * aᴴ ≤ γ := (le_iff).2 (S.pair_posSemidef ρ)
  have hQ : Pdᵀ * Pdᵀᴴ ≤ 1 := by
    rw [hPd.transpose.herm, hPd.transpose.idem]; exact hPd.transpose.le_one
  have h0 := contraction hPe γ a Pdᵀ ha hQ
  have h1 : Re a₁ ≤ 2 • (a * aᴴ) + 2 • ((Pe * a * Pdᵀ) * (Pe * a * Pdᵀ)ᴴ) := by
    rw [le_iff]
    have := FNE.PaperIV.sq_triangle_matrix a (-(Pe * a * Pdᵀ))
    simpa [Re, a₁, sub_eq_add_neg, conjTranspose_neg] using this
  exact FNE.PaperIV.key_estimate γ (Pe * γ * Pe) _ (Re a₁) (a * aᴴ) 1 h0 h1 ha
    (S.gammaE_le_one ρ) (hPe.conj_le_one (S.gammaE_le_one ρ))
    ((le_iff).2 (by simpa [Re] using posSemidef_self_mul_conjTranspose a₁))

/-- Electrons and positrons swapped. -/
def swap : CARSystem (ιd ⊕ ιe) 𝒜 := S.reindex (Equiv.sumComm ιd ιe)

lemma swap_gammaE : (S.swap).gammaE ρ = S.gammaD ρ := rfl

lemma swap_alpha : (S.swap).alpha ρ = -(S.alpha ρ)ᵀ := by
  ext i j
  simp only [alpha, swap, reindex, Equiv.sumComm_apply, Sum.swap_inl, Sum.swap_inr]
  change ρ.ω (S.c (Sum.inl j) * S.c (Sum.inr i)) = -(ρ.ω (S.c (.inr i) * S.c (.inl j)))
  rw [eq_neg_iff_add_eq_zero, ← map_add, S.car_aa, map_zero]

/-- Key estimate on the positron block. -/
theorem key_estimate_d (Pe : Matrix ιe ιe ℂ) (Pd : Matrix ιd ιd ℂ) (hPe : IsProj Pe)
    (hPd : IsProj Pd) :
    let a := S.alpha ρ
    let a₁ := a - Pe * a * Pdᵀ
    let γ := S.gammaD ρ
    0 ≤ 2 • γ + 2 • (Pd * γ * Pd) - Rd a₁ ∧ 2 • γ + 2 • (Pd * γ * Pd) - Rd a₁ ≤ 4 • 1 := by
  intro a a₁ γ
  have h := (S.swap).key_estimate_e ρ Pd Pe hPd hPe
  simp only [swap_gammaE, swap_alpha] at h
  have e : Re (-aᵀ - Pd * -aᵀ * Peᵀ) = Rd a₁ := by
    have : -aᵀ - Pd * -aᵀ * Peᵀ = -(a₁ᵀ) := by
      simp only [a₁, transpose_sub, transpose_mul, transpose_transpose, Matrix.mul_neg,
        Matrix.neg_mul, Matrix.mul_assoc]; abel
    rw [this]; simp [Re, Rd, conjTranspose_neg]
  rwa [e] at h

/-- The full Z = γ + PγP - ½R(a₁) on electrons ⊕ positrons. -/
def Z (Pe : Matrix ιe ιe ℂ) (Pd : Matrix ιd ιd ℂ) : Matrix (ιe ⊕ ιd) (ιe ⊕ ιd) ℂ :=
  let a₁ := S.alpha ρ - Pe * S.alpha ρ * Pdᵀ
  (1 / 2 : ℂ) • fromBlocks (2 • S.gammaE ρ + 2 • (Pe * S.gammaE ρ * Pe) - Re a₁) 0 0
    (2 • S.gammaD ρ + 2 • (Pd * S.gammaD ρ * Pd) - Rd a₁)

/-- **Key estimate of Theorem 2**: 0 ≤ Z ≤ 2I, for every state (no quasi-free assumption). -/
theorem Z_bounds (Pe : Matrix ιe ιe ℂ) (Pd : Matrix ιd ιd ℂ) (hPe : IsProj Pe)
    (hPd : IsProj Pd) :
    (S.Z ρ Pe Pd).PosSemidef ∧ ((2 : ℂ) • (1 : Matrix (ιe ⊕ ιd) (ιe ⊕ ιd) ℂ) - S.Z ρ Pe Pd).PosSemidef := by
  obtain ⟨he0, he4⟩ := S.key_estimate_e ρ Pe Pd hPe hPd
  obtain ⟨hd0, hd4⟩ := S.key_estimate_d ρ Pe Pd hPe hPd
  rw [nonneg_iff_posSemidef] at he0 hd0
  rw [le_iff] at he4 hd4
  have hhalf : (0 : ℂ) ≤ 1 / 2 := by rw [Complex.le_def]; norm_num
  constructor
  · exact (fromBlocks_psd he0 hd0).smul hhalf
  · have e : (2 : ℂ) • (1 : Matrix (ιe ⊕ ιd) (ιe ⊕ ιd) ℂ) - S.Z ρ Pe Pd
        = (1 / 2 : ℂ) • fromBlocks
            (4 • 1 - (2 • S.gammaE ρ + 2 • (Pe * S.gammaE ρ * Pe) - Re (S.alpha ρ - Pe * S.alpha ρ * Pdᵀ))) 0 0
            (4 • 1 - (2 • S.gammaD ρ + 2 • (Pd * S.gammaD ρ * Pd) - Rd (S.alpha ρ - Pe * S.alpha ρ * Pdᵀ))) := by
      ext (i | i) (j | j) <;>
        simp only [Z, fromBlocks_apply₁₁, fromBlocks_apply₁₂, fromBlocks_apply₂₁,
          fromBlocks_apply₂₂, Matrix.sub_apply, Matrix.smul_apply, Matrix.zero_apply,
          Matrix.add_apply, Matrix.one_apply, Sum.inl.injEq, Sum.inr.injEq, reduceCtorEq,
          smul_eq_mul, if_false] <;>
        (try simp only [nsmul_eq_mul]) <;>
        (try split_ifs) <;> push_cast <;> ring
    rw [e]; exact (fromBlocks_psd he4 hd4).smul hhalf

/-- **Trace test**: tr(M Z) ≥ -2D for Hermitian M with tr(M)₋ ≤ D (this is `hZtest`). -/
theorem trace_test (Pe : Matrix ιe ιe ℂ) (Pd : Matrix ιd ιd ℂ) (hPe : IsProj Pe)
    (hPd : IsProj Pd) (M : Matrix (ιe ⊕ ιd) (ιe ⊕ ιd) ℂ) (hM : M.IsHermitian) (D : ℝ)
    (hD : (M⁻).trace.re ≤ D) : -(2 * D) ≤ (M * S.Z ρ Pe Pd).trace.re :=
  FNE.TraceStep.trace_step hM (S.Z_bounds ρ Pe Pd hPe hPd).1 (S.Z_bounds ρ Pe Pd hPe hPd).2 D hD

/-- **Theorem 2 with the trace test proved.** The remaining hypotheses are the identities that
define the paper's symbols (`hT`, `hZ`) and the high-pair, energy and low-mode estimates. -/
theorem theorem2_CAR (Pe : Matrix ιe ιe ℂ) (Pd : Matrix ιd ιd ℂ) (hPe : IsProj Pe)
    (hPd : IsProj Pd) (M : Matrix (ιe ⊕ ιd) (ιe ⊕ ιd) ℂ) (hM : M.IsHermitian)
    (T trMg trMPgP Q1 pair0 pair1 n1 h D c CL L Jlow : ℝ)
    (hMD : (M⁻).trace.re ≤ D)
    (hT : T + c * h = trMg + pair0 + pair1)
    (hZ : (M * S.Z ρ Pe Pd).trace.re = trMg + trMPgP - Q1 / 2)
    (hpair : -(2 * D) - D / 2 * n1 ≤ Q1 / 2 + pair1)
    (hn1 : n1 ≤ h / L) (hPgP : trMPgP ≤ (CL + c) * h) (hlow : -(2 * √(h * Jlow)) ≤ pair0)
    (hD : 0 < D) (hL : 0 < L) :
    -(4 * D) - (2 * c + CL + D / (2 * L)) * h - 2 * √(h * Jlow) ≤ T :=
  FNE.PaperIV.theorem2_collect T trMg trMPgP Q1 pair0 pair1 _ n1 h D c CL L Jlow hT hZ
    (S.trace_test ρ Pe Pd hPe hPd M hM D hMD) hpair hn1 hPgP hlow hD hL

end FNE.CAR.CARSystem
