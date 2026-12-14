/-
# Paper IV, Theorem 2 on finitely many modes, with every input proved

S010 left six inputs of `theorem2_CAR` as hypotheses (`hT`, `hZ`, `hpair`, `hn1`, `hPgP`, `hlow`).
Here the stress observable is an actual element of the CAR algebra,

  T = Σ Aᵉᵢⱼ bᵢ†bⱼ + Σ Aᵈᵢⱼ dᵢ†dⱼ + Σ Bᵢⱼ bᵢ†dⱼ† + h.c.,   H = Σ Eᵢ bᵢ†bᵢ + Σ Eⱼ dⱼ†dⱼ,

and the six inputs are derived for an arbitrary state of an arbitrary CAR system:

* `hT`, `hZ` : exact identities (traces of the block matrices).
* `hpair` : from the high pair test applied to f = a₁ and 2√(D y) ≤ 2D + y/2.
* `hn1` : ‖a₁‖² ≤ ⟨H⟩/L from Eq. (4) at s = 1 (`moment_ineq`).
* `hPgP` : from P A P ≤ C_L E and γ ≥ 0 (`trace_mul_nonneg`).
* `hlow` : from the pair-mean Cauchy–Schwarz bound (`pair_mean_le`) on the low block.

`theorem2_finite` : if the trace test tr(M)₋ ≤ D and the high pair test hold, then every state has
⟨T⟩ ≥ -4D - (2c + C_L + D/(2L)) ⟨H⟩ - 2 √(⟨H⟩ J_low).
-/
import FNE.PaperIVBridge
import FNE.MomentCAR
import FNE.PairState

open scoped MatrixOrder ComplexOrder Matrix BigOperators

noncomputable section

set_option linter.unusedSectionVars false

namespace FNE.CAR.CARSystem

open Matrix FNE.PaperIVBridge

variable {𝒜 : Type*} [Ring 𝒜] [StarRing 𝒜] [Algebra ℂ 𝒜] [StarModule ℂ 𝒜]
variable {ιe ιd : Type*} [Fintype ιe] [DecidableEq ιe] [Fintype ιd] [DecidableEq ιd]
variable (S : CARSystem (ιe ⊕ ιd) 𝒜) (ρ : State 𝒜)

/-- ⟨Σ Kᵢⱼ cᵢ†cⱼ⟩ = tr(K γ). -/
lemma oneBody_trace {ι : Type*} [Fintype ι] [DecidableEq ι] (T : CARSystem ι 𝒜)
    (K : Matrix ι ι ℂ) : ρ.ω (T.oneBody K) = (K * T.gamma ρ).trace := by
  simp only [oneBody, map_sum, map_smul, smul_eq_mul, Matrix.trace, Matrix.diag,
    Matrix.mul_apply, gamma]

/-- The stress observable on finitely many modes. -/
def stress (Ae : Matrix ιe ιe ℂ) (Ad : Matrix ιd ιd ℂ) (B : Matrix ιe ιd ℂ) : 𝒜 :=
  S.oneBody (fromBlocks Ae 0 0 Ad) + S.pairOp B + star (S.pairOp B)

/-- The pair mean ⟨Σ Bᵢⱼ bᵢ†dⱼ†⟩ = Σ Bᵢⱼ conj(αᵢⱼ). -/
lemma pairOp_mean (B : Matrix ιe ιd ℂ) :
    ρ.ω (S.pairOp B) = ∑ i, ∑ j, B i j * star (S.alpha ρ i j) := by
  simp only [pairOp, map_sum, map_smul, smul_eq_mul, alpha]
  refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
  congr 1
  rw [← ρ.map_star, star_mul]

lemma trace_blocks (Ae : Matrix ιe ιe ℂ) (Ad : Matrix ιd ιd ℂ) :
    (fromBlocks Ae 0 0 Ad * S.gamma ρ).trace
      = (Ae * S.gammaE ρ).trace + (Ad * S.gammaD ρ).trace := by
  have e : S.gamma ρ = fromBlocks (S.gammaE ρ) ((S.gamma ρ).toBlocks₁₂)
      ((S.gamma ρ).toBlocks₂₁) (S.gammaD ρ) := by
    rw [← fromBlocks_toBlocks (S.gamma ρ)]; rfl
  rw [e, fromBlocks_multiply, trace_fromBlocks]
  simp

/-- ⟨T⟩ = Re tr(Aᵉγᴱ) + Re tr(Aᵈγᴰ) + 2 Re Σ Bᵢⱼ conj αᵢⱼ. -/
theorem stress_re (Ae : Matrix ιe ιe ℂ) (Ad : Matrix ιd ιd ℂ) (B : Matrix ιe ιd ℂ) :
    (ρ.ω (S.stress Ae Ad B)).re = ((Ae * S.gammaE ρ).trace + (Ad * S.gammaD ρ).trace).re
      + 2 * (∑ i, ∑ j, B i j * star (S.alpha ρ i j)).re := by
  rw [stress, map_add, map_add, ρ.map_star, oneBody_trace, trace_blocks, pairOp_mean]
  simp only [Complex.add_re, Complex.star_def, Complex.conj_re]
  ring

/-- Energy matrix diag(E). -/
def Ediag {ι : Type*} [Fintype ι] [DecidableEq ι] (E : ι → ℝ) : Matrix ι ι ℂ :=
  diagonal fun i => (E i : ℂ)

/-- Indicator of low energy (E ≤ L) as a real number. -/
def lowInd {ι : Type*} (E : ι → ℝ) (L : ℝ) (i : ι) : ℝ := if E i ≤ L then 1 else 0

/-- The projection onto low-energy modes. -/
def lowProj {ι : Type*} [Fintype ι] [DecidableEq ι] (E : ι → ℝ) (L : ℝ) : Matrix ι ι ℂ :=
  diagonal fun i => (lowInd E L i : ℂ)

lemma lowInd_sq {ι : Type*} (E : ι → ℝ) (L : ℝ) (i : ι) : lowInd E L i * lowInd E L i = lowInd E L i := by
  unfold lowInd; split_ifs <;> norm_num

lemma lowInd_nonneg {ι : Type*} (E : ι → ℝ) (L : ℝ) (i : ι) : 0 ≤ lowInd E L i := by
  unfold lowInd; split_ifs <;> norm_num

lemma lowInd_le_one {ι : Type*} (E : ι → ℝ) (L : ℝ) (i : ι) : lowInd E L i ≤ 1 := by
  unfold lowInd; split_ifs <;> norm_num

lemma lowProj_isProj {ι : Type*} [Fintype ι] [DecidableEq ι] (E : ι → ℝ) (L : ℝ) :
    IsProj (lowProj E L) where
  herm := by
    rw [lowProj, diagonal_conjTranspose]; congr 1
  idem := by
    rw [lowProj, diagonal_mul_diagonal]; congr 1; funext i
    rw [← Complex.ofReal_mul, lowInd_sq]

lemma lowProj_transpose {ι : Type*} [Fintype ι] [DecidableEq ι] (E : ι → ℝ) (L : ℝ) :
    (lowProj E L)ᵀ = lowProj E L := diagonal_transpose _

/-- a₁ = α - Pₑ α P_dᵀ, entrywise. -/
lemma a1_apply (Ee : ιe → ℝ) (Ed : ιd → ℝ) (L : ℝ) (i : ιe) (j : ιd) :
    (S.alpha ρ - lowProj Ee L * S.alpha ρ * (lowProj Ed L)ᵀ) i j
      = (1 - (lowInd Ee L i * lowInd Ed L j : ℝ)) * S.alpha ρ i j := by
  rw [lowProj_transpose]
  simp only [lowProj, Matrix.sub_apply, mul_diagonal, diagonal_mul]
  push_cast; ring

lemma a0_apply (Ee : ιe → ℝ) (Ed : ιd → ℝ) (L : ℝ) (i : ιe) (j : ιd) :
    (lowProj Ee L * S.alpha ρ * (lowProj Ed L)ᵀ) i j
      = ((lowInd Ee L i * lowInd Ed L j : ℝ)) * S.alpha ρ i j := by
  rw [lowProj_transpose]
  simp only [lowProj, mul_diagonal, diagonal_mul]
  push_cast; ring

/-- The block matrix M = (Aᵉ + cE) ⊕ (Aᵈ + cE). -/
def Mmat (Ae : Matrix ιe ιe ℂ) (Ad : Matrix ιd ιd ℂ) (Ee : ιe → ℝ) (Ed : ιd → ℝ) (c : ℝ) :
    Matrix (ιe ⊕ ιd) (ιe ⊕ ιd) ℂ :=
  fromBlocks (Ae + Ediag (fun i => c * Ee i)) 0 0 (Ad + Ediag (fun j => c * Ed j))

/-- Q(f) = Re tr(Mₑ f fᴴ) + Re tr(M_d fᵀ (fᵀ)ᴴ). -/
def Qform (Ae : Matrix ιe ιe ℂ) (Ad : Matrix ιd ιd ℂ) (Ee : ιe → ℝ) (Ed : ιd → ℝ) (c : ℝ)
    (f : Matrix ιe ιd ℂ) : ℝ :=
  ((Ae + Ediag (fun i => c * Ee i)) * Re f).trace.re + ((Ad + Ediag (fun j => c * Ed j)) * Rd f).trace.re

lemma Ediag_isHermitian {ι : Type*} [Fintype ι] [DecidableEq ι] (E : ι → ℝ) :
    (Ediag E).IsHermitian := by
  rw [Ediag]; refine isHermitian_diagonal_of_self_adjoint _ ?_
  funext i; simp

lemma Mmat_isHermitian (Ae : Matrix ιe ιe ℂ) (Ad : Matrix ιd ιd ℂ) (hAe : Ae.IsHermitian)
    (hAd : Ad.IsHermitian) (Ee : ιe → ℝ) (Ed : ιd → ℝ) (c : ℝ) :
    (Mmat Ae Ad Ee Ed c).IsHermitian := by
  refine IsHermitian.fromBlocks ?_ (by simp) ?_
  · exact hAe.add (Ediag_isHermitian _)
  · exact hAd.add (Ediag_isHermitian _)

/-- tr(diag(E) γ) is Σ Eᵢ γᵢᵢ. -/
lemma trace_Ediag {ι : Type*} [Fintype ι] [DecidableEq ι] (E : ι → ℝ) (γ : Matrix ι ι ℂ) :
    (Ediag E * γ).trace.re = ∑ i, E i * (γ i i).re := by
  simp [Ediag, Matrix.trace, Complex.re_sum]

lemma gammaE_psd : (S.gammaE ρ).PosSemidef := (S.gamma_posSemidef ρ).submatrix Sum.inl
lemma gammaD_psd : (S.gammaD ρ).PosSemidef := (S.gamma_posSemidef ρ).submatrix Sum.inr

/-- ⟨H⟩ for H = dΓ(E). -/
lemma H_re (Ee : ιe → ℝ) (Ed : ιd → ℝ) :
    (ρ.ω (S.dGammaPow Ee Ed 1)).re
      = ∑ i, Ee i * (S.gammaE ρ i i).re + ∑ j, Ed j * (S.gammaD ρ j j).re := by
  rw [dGammaPow_re]; simp [Real.rpow_one]

/-- Shorthand: the low part a₀ and high part a₁ of the pair matrix. -/
def a0 (Ee : ιe → ℝ) (Ed : ιd → ℝ) (L : ℝ) : Matrix ιe ιd ℂ :=
  lowProj Ee L * S.alpha ρ * (lowProj Ed L)ᵀ

/-- **Input `hT`** (identity): ⟨T⟩ + c⟨H⟩ = Re tr(M γ) + pair mean on a₀ + pair mean on a₁. -/
theorem hT_identity (Ae : Matrix ιe ιe ℂ) (Ad : Matrix ιd ιd ℂ) (B : Matrix ιe ιd ℂ)
    (Ee : ιe → ℝ) (Ed : ιd → ℝ) (c L : ℝ) :
    (ρ.ω (S.stress Ae Ad B)).re + c * (ρ.ω (S.dGammaPow Ee Ed 1)).re
      = ((Ae + Ediag (fun i => c * Ee i)) * S.gammaE ρ).trace.re
        + ((Ad + Ediag (fun j => c * Ed j)) * S.gammaD ρ).trace.re
        + 2 * (∑ i, ∑ j, B i j * star (S.a0 ρ Ee Ed L i j)).re
        + 2 * (∑ i, ∑ j, B i j * star ((S.alpha ρ - S.a0 ρ Ee Ed L) i j)).re := by
  have e1 : ((Ae + Ediag (fun i => c * Ee i)) * S.gammaE ρ).trace.re
      = (Ae * S.gammaE ρ).trace.re + c * ∑ i, Ee i * (S.gammaE ρ i i).re := by
    rw [Matrix.add_mul, trace_add, Complex.add_re, trace_Ediag, Finset.mul_sum]
    congr 1; refine Finset.sum_congr rfl fun i _ => ?_; ring
  have e2 : ((Ad + Ediag (fun j => c * Ed j)) * S.gammaD ρ).trace.re
      = (Ad * S.gammaD ρ).trace.re + c * ∑ j, Ed j * (S.gammaD ρ j j).re := by
    rw [Matrix.add_mul, trace_add, Complex.add_re, trace_Ediag, Finset.mul_sum]
    congr 1; refine Finset.sum_congr rfl fun i _ => ?_; ring
  have e3 : (∑ i, ∑ j, B i j * star (S.alpha ρ i j)).re
      = (∑ i, ∑ j, B i j * star (S.a0 ρ Ee Ed L i j)).re
        + (∑ i, ∑ j, B i j * star ((S.alpha ρ - S.a0 ρ Ee Ed L) i j)).re := by
    rw [← Complex.add_re, ← Finset.sum_add_distrib]
    congr 1; refine Finset.sum_congr rfl fun i _ => ?_
    rw [← Finset.sum_add_distrib]; refine Finset.sum_congr rfl fun j _ => ?_
    rw [Matrix.sub_apply, star_sub]; ring
  rw [S.stress_re, S.H_re, e1, e2, e3, Complex.add_re]; ring

/-- **Input `hZ`** (identity): Re tr(M Z) = Re tr(Mγ) + Re tr(M PγP) - Q(a₁)/2. -/
theorem hZ_identity (Ae : Matrix ιe ιe ℂ) (Ad : Matrix ιd ιd ℂ) (Ee : ιe → ℝ) (Ed : ιd → ℝ)
    (c L : ℝ) :
    let Pe := lowProj Ee L
    let Pd := lowProj Ed L
    let Me := Ae + Ediag (fun i => c * Ee i)
    let Md := Ad + Ediag (fun j => c * Ed j)
    (Mmat Ae Ad Ee Ed c * S.Z ρ Pe Pd).trace.re
      = (Me * S.gammaE ρ).trace.re + (Md * S.gammaD ρ).trace.re
        + ((Me * (Pe * S.gammaE ρ * Pe)).trace.re + (Md * (Pd * S.gammaD ρ * Pd)).trace.re)
        - Qform Ae Ad Ee Ed c (S.alpha ρ - Pe * S.alpha ρ * Pdᵀ) / 2 := by
  intro Pe Pd Me Md
  simp only [Z, Mmat, Qform, Matrix.mul_smul, fromBlocks_multiply, Matrix.mul_zero,
    Matrix.zero_mul, add_zero, zero_add, trace_smul, trace_fromBlocks, Matrix.mul_sub,
    Matrix.mul_add, trace_sub, trace_add, Matrix.mul_smul, trace_smul, smul_eq_mul]
  simp only [Complex.mul_re, Complex.add_re, Complex.sub_re, nsmul_eq_mul]
  norm_num
  ring

/-- **Input `hpair`**: the high pair test at f = a₁ gives -2D - (D/2)‖a₁‖² ≤ Q(a₁)/2 + pair₁. -/
theorem hpair_of_test (Q n D : ℝ) (x : ℂ) (hD : 0 < D) (hn : 0 ≤ n)
    (htest : Complex.normSq x ≤ D * (Q + D * n)) :
    -(2 * D) - D / 2 * n ≤ Q / 2 + 2 * x.re := by
  have h1 : x.re ^ 2 ≤ Complex.normSq x := by
    rw [Complex.normSq_apply]; nlinarith [sq_nonneg x.im]
  have hy : 0 ≤ Q + D * n := by
    by_contra h; push_neg at h
    have : D * (Q + D * n) < 0 := mul_neg_of_pos_of_neg hD h
    linarith [Complex.normSq_nonneg x]
  nlinarith [sq_nonneg (2 * D - (Q + D * n) / 2), sq_nonneg (2 * x.re + 2 * D + (Q + D * n) / 2)]

/-- **Input `hn1`**: ‖a₁‖² ≤ ⟨H⟩/L (Eq. (4) at s = 1, a₁ lives where some energy exceeds L). -/
theorem hn1_bound (Ee : ιe → ℝ) (Ed : ιd → ℝ) (hEe : ∀ i, 0 ≤ Ee i) (hEd : ∀ j, 0 ≤ Ed j)
    (L : ℝ) (hL : 0 < L) :
    ∑ i, ∑ j, Complex.normSq ((S.alpha ρ - S.a0 ρ Ee Ed L) i j)
      ≤ (ρ.ω (S.dGammaPow Ee Ed 1)).re / L := by
  have hm := S.moment_ineq ρ Ee Ed hEe hEd (le_refl (1 : ℝ))
  simp only [Real.rpow_one, sub_self, Real.rpow_zero, one_mul] at hm
  have key : ∀ i j, Complex.normSq ((S.alpha ρ - S.a0 ρ Ee Ed L) i j)
      ≤ (Ee i + Ed j) * Complex.normSq (S.alpha ρ i j) / L := by
    intro i j
    rw [a0, a1_apply, Complex.normSq_mul, Complex.normSq_apply]
    simp only [Complex.sub_re, Complex.one_re, Complex.ofReal_re, Complex.sub_im,
      Complex.one_im, Complex.ofReal_im, sub_zero, mul_zero, add_zero]
    have hα := Complex.normSq_nonneg (S.alpha ρ i j)
    unfold lowInd
    split_ifs with h1 h2 h2
    · norm_num; exact div_nonneg (mul_nonneg (add_nonneg (hEe i) (hEd j)) hα) hL.le
    · have : L < Ee i + Ed j := by linarith [hEe i, lt_of_not_ge h2]
      rw [le_div_iff₀ hL]; norm_num; nlinarith
    · have : L < Ee i + Ed j := by linarith [hEd j, lt_of_not_ge h1]
      rw [le_div_iff₀ hL]; norm_num; nlinarith
    · have : L < Ee i + Ed j := by linarith [hEd j, lt_of_not_ge h1]
      rw [le_div_iff₀ hL]; norm_num; nlinarith
  calc ∑ i, ∑ j, Complex.normSq ((S.alpha ρ - S.a0 ρ Ee Ed L) i j)
      ≤ ∑ i, ∑ j, (Ee i + Ed j) * Complex.normSq (S.alpha ρ i j) / L :=
        Finset.sum_le_sum fun i _ => Finset.sum_le_sum fun j _ => key i j
    _ = (∑ i, ∑ j, (Ee i + Ed j) * Complex.normSq (S.alpha ρ i j)) / L := by
        rw [Finset.sum_div]; congr 1; funext i; rw [Finset.sum_div]
    _ ≤ _ := div_le_div_of_nonneg_right hm hL.le

/-- Re tr(Xγ) ≤ Re tr(Yγ) for X ≤ Y and γ ≥ 0. -/
lemma trace_mono {ι : Type*} [Fintype ι] [DecidableEq ι] {X Y γ : Matrix ι ι ℂ} (hXY : X ≤ Y)
    (hγ : γ.PosSemidef) : (X * γ).trace.re ≤ (Y * γ).trace.re := by
  have h := FNE.TraceStep.trace_mul_nonneg (le_iff.1 hXY) hγ
  rw [Matrix.sub_mul, trace_sub] at h
  have := (Complex.le_def.1 h).1
  simp only [Complex.zero_re, Complex.sub_re] at this
  linarith

/-- P diag(cE) P ≤ diag(cE) for the low projection, c ≥ 0, E ≥ 0. -/
lemma low_Ediag_le {ι : Type*} [Fintype ι] [DecidableEq ι] (E : ι → ℝ) (hE : ∀ i, 0 ≤ E i)
    (L c : ℝ) (hc : 0 ≤ c) :
    lowProj E L * Ediag (fun i => c * E i) * lowProj E L ≤ Ediag (fun i => c * E i) := by
  rw [le_iff, lowProj, Ediag, diagonal_mul_diagonal, diagonal_mul_diagonal, diagonal_sub]
  rw [posSemidef_diagonal_iff]
  intro i
  have h1 := lowInd_nonneg E L i
  have h2 := lowInd_le_one E L i
  have : 0 ≤ c * E i * (1 - lowInd E L i * lowInd E L i) := by
    rw [lowInd_sq]; exact mul_nonneg (mul_nonneg hc (hE i)) (by linarith)
  rw [Complex.le_def]
  constructor
  · simp only [Complex.zero_re, Complex.sub_re, Complex.mul_re, Complex.ofReal_re,
      Complex.ofReal_im, mul_zero, sub_zero, zero_mul]
    nlinarith
  · simp

/-- trace(A (P γ P)) = trace((P A P) γ). -/
lemma trace_conj {ι : Type*} [Fintype ι] (A P γ : Matrix ι ι ℂ) :
    (A * (P * γ * P)).trace = (P * A * P * γ).trace := by
  rw [show A * (P * γ * P) = (A * P * γ) * P by simp only [Matrix.mul_assoc],
    trace_mul_comm]
  simp only [Matrix.mul_assoc]

/-- **Input `hPgP`**: Re tr(M PγP) ≤ (C_L + c)⟨H⟩, given P Aᵉ P ≤ C_L E and P Aᵈ P ≤ C_L E. -/
theorem hPgP_bound (Ae : Matrix ιe ιe ℂ) (Ad : Matrix ιd ιd ℂ) (Ee : ιe → ℝ) (Ed : ιd → ℝ)
    (hEe : ∀ i, 0 ≤ Ee i) (hEd : ∀ j, 0 ≤ Ed j) (c CL L : ℝ) (hc : 0 ≤ c)
    (hCLe : lowProj Ee L * Ae * lowProj Ee L ≤ Ediag (fun i => CL * Ee i))
    (hCLd : lowProj Ed L * Ad * lowProj Ed L ≤ Ediag (fun j => CL * Ed j)) :
    ((Ae + Ediag (fun i => c * Ee i)) * (lowProj Ee L * S.gammaE ρ * lowProj Ee L)).trace.re
      + ((Ad + Ediag (fun j => c * Ed j)) * (lowProj Ed L * S.gammaD ρ * lowProj Ed L)).trace.re
      ≤ (CL + c) * (ρ.ω (S.dGammaPow Ee Ed 1)).re := by
  rw [trace_conj, trace_conj, S.H_re]
  have he : lowProj Ee L * (Ae + Ediag (fun i => c * Ee i)) * lowProj Ee L
      ≤ Ediag (fun i => (CL + c) * Ee i) := by
    have := add_le_add hCLe (low_Ediag_le Ee hEe L c hc)
    rw [Matrix.mul_add, Matrix.add_mul]
    convert this using 1
    simp only [Ediag, diagonal_add]; congr 1; funext i; push_cast; ring
  have hd : lowProj Ed L * (Ad + Ediag (fun j => c * Ed j)) * lowProj Ed L
      ≤ Ediag (fun j => (CL + c) * Ed j) := by
    have := add_le_add hCLd (low_Ediag_le Ed hEd L c hc)
    rw [Matrix.mul_add, Matrix.add_mul]
    convert this using 1
    simp only [Ediag, diagonal_add]; congr 1; funext i; push_cast; ring
  have h1 := trace_mono he (S.gammaE_psd ρ)
  have h2 := trace_mono hd (S.gammaD_psd ρ)
  rw [trace_Ediag] at h1 h2
  have e1 : ∑ i, (CL + c) * Ee i * (S.gammaE ρ i i).re
      = (CL + c) * ∑ i, Ee i * (S.gammaE ρ i i).re := by
    rw [Finset.mul_sum]; congr 1; funext i; ring
  have e2 : ∑ j, (CL + c) * Ed j * (S.gammaD ρ j j).re
      = (CL + c) * ∑ j, Ed j * (S.gammaD ρ j j).re := by
    rw [Finset.mul_sum]; congr 1; funext i; ring
  rw [e1] at h1; rw [e2] at h2
  linarith

/-- J_low = Σ over low-low pairs of |B|²/(Eᵢ + Eⱼ). -/
def Jlow (B : Matrix ιe ιd ℂ) (Ee : ιe → ℝ) (Ed : ιd → ℝ) (L : ℝ) : ℝ :=
  ∑ i, ∑ j, (lowInd Ee L i * lowInd Ed L j) * Complex.normSq (B i j) / (Ee i + Ed j)

/-- **Input `hlow`**: the low pair mean is at least -2√(⟨H⟩ J_low). -/
theorem hlow_bound (B : Matrix ιe ιd ℂ) (Ee : ιe → ℝ) (Ed : ιd → ℝ) (hEe : ∀ i, 0 < Ee i)
    (hEd : ∀ j, 0 < Ed j) (L : ℝ) :
    -(2 * √((ρ.ω (S.dGammaPow Ee Ed 1)).re * Jlow B Ee Ed L))
      ≤ 2 * (∑ i, ∑ j, B i j * star (S.a0 ρ Ee Ed L i j)).re := by
  set B' : Matrix ιe ιd ℂ := fun i j => star (B i j) * ((lowInd Ee L i * lowInd Ed L j : ℝ) : ℂ)
  have hz : ∑ i, ∑ j, B i j * star (S.a0 ρ Ee Ed L i j)
      = star (∑ i, ∑ j, B' i j * S.alpha ρ i j) := by
    rw [star_sum]; refine Finset.sum_congr rfl fun i _ => ?_
    rw [star_sum]; refine Finset.sum_congr rfl fun j _ => ?_
    rw [a0, a0_apply]
    simp only [B', star_mul, star_star, Complex.star_def, Complex.conj_ofReal, Complex.conj_conj]
    ring
  have hpm := S.pair_mean_le ρ Ee Ed hEe hEd (le_refl (1 : ℝ)) B'
  simp only [Real.rpow_one, sub_self, Real.rpow_zero, one_mul] at hpm
  have hJ : ∑ i, ∑ j, Complex.normSq (B' i j) / (Ee i + Ed j) = Jlow B Ee Ed L := by
    unfold Jlow; refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
    simp only [B', Complex.normSq_mul, Complex.normSq_ofReal, Complex.normSq_conj,
      Complex.star_def]
    have := lowInd_sq Ee L i; have := lowInd_sq Ed L j
    rw [show lowInd Ee L i * lowInd Ed L j * (lowInd Ee L i * lowInd Ed L j)
        = lowInd Ee L i * lowInd Ed L j by
      rw [show lowInd Ee L i * lowInd Ed L j * (lowInd Ee L i * lowInd Ed L j)
          = (lowInd Ee L i * lowInd Ee L i) * (lowInd Ed L j * lowInd Ed L j) by ring,
        lowInd_sq, lowInd_sq]]
    ring
  rw [hJ] at hpm
  set z := ∑ i, ∑ j, B' i j * S.alpha ρ i j
  have hn : ‖z‖ ≤ √((ρ.ω (S.dGammaPow Ee Ed 1)).re * Jlow B Ee Ed L) := by
    have := Real.abs_le_sqrt (x := ‖z‖) (y := (ρ.ω (S.dGammaPow Ee Ed 1)).re * Jlow B Ee Ed L)
      (by linarith)
    rwa [abs_of_nonneg (norm_nonneg _)] at this
  have hre : -‖z‖ ≤ (star z).re := by
    rw [Complex.star_def, Complex.conj_re]
    exact neg_le_of_abs_le (Complex.abs_re_le_norm z)
  rw [hz]; linarith

/-- **Paper IV, Theorem 2 (sufficiency), finite modes, no extra hypotheses on the state.**
For the concrete stress observable T = dΓ(A) + pair(B) + h.c., every state obeys
⟨T⟩ ≥ -4D - (2c + C_L + D/(2L))⟨H⟩ - 2√(⟨H⟩ J_low), given only the trace test on M,
the high-energy pair test and the low-energy bounds P A P ≤ C_L E. -/
theorem theorem2_finite (Ae : Matrix ιe ιe ℂ) (Ad : Matrix ιd ιd ℂ) (B : Matrix ιe ιd ℂ)
    (hAe : Ae.IsHermitian) (hAd : Ad.IsHermitian) (Ee : ιe → ℝ) (Ed : ιd → ℝ)
    (hEe : ∀ i, 0 < Ee i) (hEd : ∀ j, 0 < Ed j) (c CL L D : ℝ) (hc : 0 ≤ c) (hL : 0 < L)
    (hD : 0 < D)
    (hMD : ((Mmat Ae Ad Ee Ed c)⁻).trace.re ≤ D)
    (htest : ∀ f : Matrix ιe ιd ℂ, (∀ i j, Ee i ≤ L → Ed j ≤ L → f i j = 0) →
      Complex.normSq (∑ i, ∑ j, B i j * star (f i j))
        ≤ D * (Qform Ae Ad Ee Ed c f + D * ∑ i, ∑ j, Complex.normSq (f i j)))
    (hCLe : lowProj Ee L * Ae * lowProj Ee L ≤ Ediag (fun i => CL * Ee i))
    (hCLd : lowProj Ed L * Ad * lowProj Ed L ≤ Ediag (fun j => CL * Ed j)) :
    -(4 * D) - (2 * c + CL + D / (2 * L)) * (ρ.ω (S.dGammaPow Ee Ed 1)).re
      - 2 * √((ρ.ω (S.dGammaPow Ee Ed 1)).re * Jlow B Ee Ed L)
      ≤ (ρ.ω (S.stress Ae Ad B)).re := by
  have hEe0 : ∀ i, 0 ≤ Ee i := fun i => (hEe i).le
  have hEd0 : ∀ j, 0 ≤ Ed j := fun j => (hEd j).le
  have hhigh : ∀ i j, Ee i ≤ L → Ed j ≤ L → (S.alpha ρ - S.a0 ρ Ee Ed L) i j = 0 := by
    intro i j h1 h2
    rw [a0, a1_apply]; unfold lowInd; simp [h1, h2]
  have hn0 : 0 ≤ ∑ i, ∑ j, Complex.normSq ((S.alpha ρ - S.a0 ρ Ee Ed L) i j) :=
    Finset.sum_nonneg fun i _ => Finset.sum_nonneg fun j _ => Complex.normSq_nonneg _
  have hpair := hpair_of_test _ _ D _ hD hn0 (htest _ hhigh)
  exact S.theorem2_CAR ρ (lowProj Ee L) (lowProj Ed L) (lowProj_isProj Ee L)
    (lowProj_isProj Ed L) (Mmat Ae Ad Ee Ed c) (Mmat_isHermitian Ae Ad hAe hAd Ee Ed c)
    _ _ _ _ _ _ _ _ D c CL L (Jlow B Ee Ed L) hMD
    (S.hT_identity ρ Ae Ad B Ee Ed c L) (S.hZ_identity ρ Ae Ad Ee Ed c L) hpair
    (S.hn1_bound ρ Ee Ed hEe0 hEd0 L hL)
    (S.hPgP_bound ρ Ae Ad Ee Ed hEe0 hEd0 c CL L hc hCLe hCLd)
    (S.hlow_bound ρ B Ee Ed hEe hEd L) hD hL

end FNE.CAR.CARSystem
