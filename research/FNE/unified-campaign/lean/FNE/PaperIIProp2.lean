/-
# Paper II (draft 2.5), Prop 2 in every integer charge sector

`sector_limit`: if the neutral block is held fixed and every spectator's own one-body mean tends to
zero, the charge-(|σ| - |τ|) sector contains states whose stress mean comes within any ε of the
neutral zero-charge ground value tr A - tr S₋.

`prop2_sector`: the same with the spectator means given as translated-packet integrals
∫∫ e^{i(p-q)·x} K(p,q) conj(g p) g(q), K bounded and g integrable, as the translation |x| → ∞.
Together with `ground_value_charge_zero` (the zero-charge minimum equals the unrestricted minimum)
this is the paper's chain: every sector reaches down to the unrestricted infimum.

Still assumed, not built: that the matrix entries come from Paper II's continuum kernel (1)-(2)
on packet amplitudes. That kernel is not yet in Lean.
-/
import FNE.PaperIISpectatorFinite
import FNE.PaperIISpectator

open scoped MatrixOrder ComplexOrder Matrix BigOperators InnerProductSpace RealInnerProductSpace
open Filter Topology MeasureTheory

noncomputable section

set_option linter.unusedSectionVars false

namespace FNE.CAR.CARSystem

open Matrix

variable {ι σ τ : Type*} [Fintype ι] [DecidableEq ι] [Fintype σ] [DecidableEq σ]
  [Fintype τ] [DecidableEq τ]

/-- Spectator means tending to zero bring the charge sector down to the neutral ground value. -/
theorem sector_limit {α : Type*} (l : Filter α) (A Bn : Matrix ι ι ℂ) (hA : A.IsHermitian)
    (hB : Bnᵀ = -Bn) (Ae : α → Matrix (ι ⊕ σ) (ι ⊕ σ) ℂ) (Ad : α → Matrix (ι ⊕ τ) (ι ⊕ τ) ℂ)
    (B : α → Matrix (ι ⊕ σ) (ι ⊕ τ) ℂ) (hAe : ∀ x, (Ae x).toBlocks₁₁ = A)
    (hAd : ∀ x, (Ad x).toBlocks₁₁ = A) (hBx : ∀ x, (B x).toBlocks₁₁ = Bn)
    (hse : ∀ s, Tendsto (fun x => Ae x (.inr s) (.inr s)) l (𝓝 0))
    (hsd : ∀ t, Tendsto (fun x => Ad x (.inr t) (.inr t)) l (𝓝 0)) :
    ∀ ε > 0, ∀ᶠ x in l, ∃ (X : Type) (_ : Fintype X) (_ : DecidableEq X)
      (S : CARSystem ((ι ⊕ σ) ⊕ (ι ⊕ τ)) (Matrix X X ℂ)) (ρ : State (Matrix X X ℂ)),
      S.HasCharge ρ ((Fintype.card σ : ℂ) - Fintype.card τ) ∧
      (ρ.ω (S.stress (Ae x) (Ad x) (B x))).re
        ≤ A.trace.re - ((Sblock A A Bn)⁻).trace.re + ε := by
  intro ε hε
  have hsum : Tendsto (fun x => ∑ s, Ae x (.inr s) (.inr s) + ∑ t, Ad x (.inr t) (.inr t)) l
      (𝓝 0) := by
    simpa using (tendsto_finsetSum _ fun s _ => hse s).add (tendsto_finsetSum _ fun t _ => hsd t)
  have hre := (Complex.continuous_re.tendsto 0).comp hsum
  simp only [Complex.zero_re] at hre
  filter_upwards [hre.eventually (gt_mem_nhds hε)] with x hx
  obtain ⟨X, h1, h2, S, ρ, hq, hmean⟩ := spectator_sector (Ae x) (Ad x) (B x)
    (by rw [hAd, hAe]) (by rw [hAe]; exact hA) (by rw [hBx]; exact hB)
  refine ⟨X, h1, h2, S, ρ, hq, ?_⟩
  rw [hmean, hAe, hBx]
  simp only [Function.comp_apply, Complex.add_re, Complex.sub_re] at hx ⊢
  linarith

variable {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V] [FiniteDimensional ℝ V]
  [MeasurableSpace V] [BorelSpace V]

/-- **Paper II (2.5) Prop 2, nonzero charge.** Spectator packets gₛ (electrons) and hₜ (positrons)
with bounded measurable kernels, translated by x: as |x| → ∞ the charge-(|σ| - |τ|) sector
contains states whose stress mean is within any ε of the neutral ground value. -/
theorem prop2_sector (μ : Measure V) [μ.IsAddHaarMeasure] (A Bn : Matrix ι ι ℂ)
    (hA : A.IsHermitian) (hB : Bnᵀ = -Bn)
    (Ae : V → Matrix (ι ⊕ σ) (ι ⊕ σ) ℂ) (Ad : V → Matrix (ι ⊕ τ) (ι ⊕ τ) ℂ)
    (B : V → Matrix (ι ⊕ σ) (ι ⊕ τ) ℂ) (hAe : ∀ x, (Ae x).toBlocks₁₁ = A)
    (hAd : ∀ x, (Ad x).toBlocks₁₁ = A) (hBx : ∀ x, (B x).toBlocks₁₁ = Bn)
    (Ke : σ → V × V → ℂ) (Kd : τ → V × V → ℂ) (C : ℝ)
    (hKe : ∀ s, AEStronglyMeasurable (Ke s) (μ.prod μ))
    (hKeC : ∀ s, ∀ᵐ z ∂(μ.prod μ), ‖Ke s z‖ ≤ C)
    (hKd : ∀ t, AEStronglyMeasurable (Kd t) (μ.prod μ))
    (hKdC : ∀ t, ∀ᵐ z ∂(μ.prod μ), ‖Kd t z‖ ≤ C)
    (g : σ → V → ℂ) (hg : ∀ s, Integrable (g s) μ) (h : τ → V → ℂ) (hh : ∀ t, Integrable (h t) μ)
    (hse : ∀ x s, Ae x (.inr s) (.inr s) = ∫ z, Complex.exp (⟪z.1 - z.2, x⟫ * Complex.I)
        * (Ke s z * (starRingEnd ℂ (g s z.1) * g s z.2)) ∂(μ.prod μ))
    (hsd : ∀ x t, Ad x (.inr t) (.inr t) = ∫ z, Complex.exp (⟪z.1 - z.2, x⟫ * Complex.I)
        * (Kd t z * (starRingEnd ℂ (h t z.1) * h t z.2)) ∂(μ.prod μ)) :
    ∀ ε > 0, ∀ᶠ x in cocompact V, ∃ (X : Type) (_ : Fintype X) (_ : DecidableEq X)
      (S : CARSystem ((ι ⊕ σ) ⊕ (ι ⊕ τ)) (Matrix X X ℂ)) (ρ : State (Matrix X X ℂ)),
      S.HasCharge ρ ((Fintype.card σ : ℂ) - Fintype.card τ) ∧
      (ρ.ω (S.stress (Ae x) (Ad x) (B x))).re
        ≤ A.trace.re - ((Sblock A A Bn)⁻).trace.re + ε :=
  sector_limit (cocompact V) A Bn hA hB Ae Ad B hAe hAd hBx
    (fun s => by
      simp_rw [hse]
      exact (FNE.PaperIISpectator.packet_kernel_mean_tendsto μ (Ke s) C (hKe s) (hKeC s)
        (g s) (hg s)).2)
    (fun t => by
      simp_rw [hsd]
      exact (FNE.PaperIISpectator.packet_kernel_mean_tendsto μ (Kd t) C (hKd t) (hKdC t)
        (h t) (hh t)).2)

end FNE.CAR.CARSystem
