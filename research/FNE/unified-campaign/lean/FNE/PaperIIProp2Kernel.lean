/-
# Paper II (draft 2.5), Prop 2 with the actual kernels (1)-(2)

Packet matrices of the Paper II kernels, their symmetries, and Prop 2 in every integer charge
sector with the spectator entries computed from kernel (1) for spectator packets translated by x.
This removes the hypotheses `hse`, `hsd` of `prop2_sector` (S017) for the kernels of draft 2.5.
-/
import FNE.PaperIIKernel
import FNE.PaperIIProp2

open MeasureTheory Filter Topology Real ComplexConjugate Matrix
open scoped InnerProductSpace RealInnerProductSpace

noncomputable section

set_option linter.unusedSectionVars false

namespace FNE.PaperIIKernel

variable (F : Measure (ℝ × V3)) [IsProbabilityMeasure F] (m : ℝ) (n : V3)

/-- Two-momentum Lebesgue measure. -/
abbrev μ2 : Measure (V3 × V3) := (volume : Measure V3).prod volume

/-- Number-block packet matrix Aᵢⱼ = ∫∫ A(p,q) conj(gᵢ p) gⱼ(q). -/
def Amat {ι : Type*} (g : ι → V3 → ℂ) : Matrix ι ι ℂ :=
  fun i j => ∫ z, Aker F m n z.1 z.2 * (conj (g i z.1) * g j z.2) ∂μ2

/-- Pair-block packet matrix Bᵢⱼ = ∫∫ B(p,q) conj(gᵢ p) conj(hⱼ q). -/
def Bmat {ιe ιd : Type*} (g : ιe → V3 → ℂ) (h : ιd → V3 → ℂ) : Matrix ιe ιd ℂ :=
  fun i j => ∫ z, Bker F m n z.1 z.2 * (conj (g i z.1) * conj (h j z.2)) ∂μ2

lemma Amat_isHermitian {ι : Type*} (g : ι → V3 → ℂ) : (Amat F m n g).IsHermitian := by
  unfold Matrix.IsHermitian
  refine Matrix.ext fun i j => ?_
  rw [conjTranspose_apply]
  change star (∫ z, Aker F m n z.1 z.2 * (conj (g j z.1) * g i z.2) ∂μ2)
    = ∫ z, Aker F m n z.1 z.2 * (conj (g i z.1) * g j z.2) ∂μ2
  rw [Complex.star_def, ← integral_conj, ← integral_prod_swap (μ := volume) (ν := volume)
    (fun z : V3 × V3 => Aker F m n z.1 z.2 * (conj (g i z.1) * g j z.2))]
  refine integral_congr_ae (Eventually.of_forall fun z => ?_)
  simp only [Prod.fst_swap, Prod.snd_swap, map_mul, Complex.conj_conj]
  rw [← Aker_swap]
  ring

lemma Bmat_antisymm {ι : Type*} (g : ι → V3 → ℂ) : (Bmat F m n g g)ᵀ = -Bmat F m n g g := by
  ext i j
  simp only [transpose_apply, Bmat, Matrix.neg_apply]
  rw [← integral_neg, ← integral_prod_swap]
  congr 1 with z
  simp only [Prod.fst_swap, Prod.snd_swap]
  rw [Bker_swap]
  ring

/-- Spatial translation of a packet by x: amplitude e^{-ip·x} g(p). -/
def shift (x : V3) (g : V3 → ℂ) : V3 → ℂ := fun p => Complex.exp (-(⟪p, x⟫ : ℂ) * Complex.I) * g p

lemma Amat_shift_diag {ι : Type*} (g : ι → V3 → ℂ) (x : V3) (i : ι) :
    Amat F m n (fun k => shift x (g k)) i i
      = ∫ z, Complex.exp (⟪z.1 - z.2, x⟫ * Complex.I)
          * (Aker F m n z.1 z.2 * (conj (g i z.1) * g i z.2)) ∂μ2 := by
  unfold Amat shift
  congr 1 with z
  rw [map_mul, ← Complex.exp_conj]
  simp only [map_mul, map_neg, Complex.conj_ofReal, Complex.conj_I]
  have : Complex.exp (-(⟪z.1, x⟫ : ℂ) * -Complex.I) * Complex.exp (-(⟪z.2, x⟫ : ℂ) * Complex.I)
      = Complex.exp (⟪z.1 - z.2, x⟫ * Complex.I) := by
    rw [← Complex.exp_add, inner_sub_left]; push_cast; ring_nf
  rw [← this]; ring

lemma shift_continuous {g : V3 → ℂ} (hg : Continuous g) (x : V3) : Continuous (shift x g) := by
  unfold shift; fun_prop

lemma shift_hasCompactSupport {g : V3 → ℂ} (hg : HasCompactSupport g) (x : V3) :
    HasCompactSupport (shift x g) := hg.mul_left

/-- With continuous kernel and continuous compactly supported packets, every packet-matrix integrand
is integrable: the entries are genuine integrals. -/
lemma kernel_integrand_integrable (K : V3 × V3 → ℂ) (hK : Continuous K) {g h : V3 → ℂ}
    (hg : Continuous g) (hgs : HasCompactSupport g) (hh : Continuous h) (hhs : HasCompactSupport h) :
    Integrable (fun z : V3 × V3 => K z * (conj (g z.1) * h z.2)) μ2 := by
  refine Continuous.integrable_of_hasCompactSupport (by fun_prop) ?_
  refine HasCompactSupport.intro (hgs.isCompact.prod hhs.isCompact) fun z hz => ?_
  rcases not_and_or.1 (Set.mem_prod.not.1 hz) with h1 | h2
  · rw [image_eq_zero_of_notMem_tsupport h1]; simp
  · rw [image_eq_zero_of_notMem_tsupport h2]; simp

/-- **Paper II (2.5) Prop 2 with kernels (1)-(2).** Neutral packets g, electron spectators gₛ and
positron spectators hₜ, all continuous with compact support. Translating the spectators by x, as
|x| → ∞ the charge-(|σ| - |τ|) sector has states whose stress mean is within any ε of the neutral
ground value tr A - tr S₋ (A = Amat g, B = Bmat g g), which by S016 is the unrestricted minimum. -/
theorem prop2_kernel {ι σ τ : Type*} [Fintype ι] [DecidableEq ι] [Fintype σ]
    [DecidableEq σ] [Fintype τ] [DecidableEq τ] (g : ι → V3 → ℂ) (gs : σ → V3 → ℂ)
    (hs : τ → V3 → ℂ) :
    ∀ ε > 0, ∀ᶠ x in cocompact V3, ∃ (X : Type) (_ : Fintype X) (_ : DecidableEq X)
      (S : FNE.CAR.CARSystem ((ι ⊕ σ) ⊕ (ι ⊕ τ)) (Matrix X X ℂ)) (ρ : FNE.CAR.State (Matrix X X ℂ)),
      S.HasCharge ρ ((Fintype.card σ : ℂ) - Fintype.card τ) ∧
      (ρ.ω (S.stress (Amat F m n (Sum.elim g fun s => shift x (gs s)))
          (Amat F m n (Sum.elim g fun t => shift x (hs t)))
          (Bmat F m n (Sum.elim g fun s => shift x (gs s)) (Sum.elim g fun t => shift x (hs t))))).re
        ≤ (Amat F m n g).trace.re
          - ((FNE.CAR.CARSystem.Sblock (Amat F m n g) (Amat F m n g) (Bmat F m n g g))⁻).trace.re
          + ε := by
  refine FNE.CAR.CARSystem.sector_limit (cocompact V3) (Amat F m n g) (Bmat F m n g g)
    (Amat_isHermitian F m n g) (Bmat_antisymm F m n g) _ _ _ (fun x => ?_) (fun x => ?_)
    (fun x => ?_) (fun s => ?_) (fun t => ?_)
  · ext i j; simp [toBlocks₁₁, Amat]
  · ext i j; simp [toBlocks₁₁, Amat]
  · ext i j; simp [toBlocks₁₁, Bmat]
  · have e : ∀ x : V3, Amat F m n (Sum.elim g fun s => shift x (gs s)) (.inr s) (.inr s)
        = Amat F m n (fun k => shift x (gs k)) s s := fun x => by simp [Amat]
    simp_rw [e, Amat_shift_diag]
    exact FNE.PaperIISpectator.packet_mean_tendsto volume _
  · have e : ∀ x : V3, Amat F m n (Sum.elim g fun t => shift x (hs t)) (.inr t) (.inr t)
        = Amat F m n (fun k => shift x (hs k)) t t := fun x => by simp [Amat]
    simp_rw [e, Amat_shift_diag]
    exact FNE.PaperIISpectator.packet_mean_tendsto volume _

/-- The entries in `prop2_kernel` are genuine (absolutely convergent) integrals: for m > 0 and
continuous compactly supported packets, every entry integrand of the number and pair matrices is
integrable, for every translation. (Without this, a Bochner integral of a non-integrable function
would be 0 by convention.) -/
theorem prop2_kernel_integrable (hm : 0 < m) {ι : Type*} (g : ι → V3 → ℂ)
    (hg : ∀ i, Continuous (g i)) (hgs : ∀ i, HasCompactSupport (g i)) (x : V3) (i j : ι) :
    Integrable (fun z : V3 × V3 => Aker F m n z.1 z.2
        * (conj (shift x (g i) z.1) * shift x (g j) z.2)) μ2 ∧
    Integrable (fun z : V3 × V3 => Bker F m n z.1 z.2
        * (conj (shift x (g i) z.1) * conj (shift x (g j) z.2))) μ2 := by
  refine ⟨kernel_integrand_integrable _ (continuous_Aker F m n hm) (shift_continuous (hg i) x)
    (shift_hasCompactSupport (hgs i) x) (shift_continuous (hg j) x)
    (shift_hasCompactSupport (hgs j) x), ?_⟩
  exact kernel_integrand_integrable (h := fun p => conj (shift x (g j) p)) _
    (continuous_Bker F m n hm) (shift_continuous (hg i) x) (shift_hasCompactSupport (hgs i) x)
    (Complex.continuous_conj.comp (shift_continuous (hg j) x))
    ((shift_hasCompactSupport (hgs j) x).comp_left (map_zero _))

end FNE.PaperIIKernel
