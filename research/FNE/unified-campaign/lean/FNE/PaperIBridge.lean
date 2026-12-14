/-
# Paper I, Section 4, with the Slater rule proved from the CAR

`FNE.PaperI.DiracBridge` took two physics inputs: the kernel reduction and the Slater one-body rule.
Here the Slater rule is a theorem (`FNE.CAR.CARSystem.slater_oneBody`), so the Section 4 results
hold for the Slater state of *any* CAR system with a vacuum (for instance the Fock space of
`FNE.Fock`), assuming only the kernel reduction for the orbital expectations.
-/
import FNE.PaperI
import FNE.CAR

open scoped Matrix ComplexOrder BigOperators

noncomputable section

namespace FNE.PaperIBridge

open FNE.CAR FNE.CAR.CARSystem FNE.PaperI

variable {ι : Type*} [Fintype ι] [DecidableEq ι]
variable {𝒜 : Type*} [Ring 𝒜] [StarRing 𝒜] [Algebra ℂ 𝒜] [StarModule ℂ 𝒜]

/-- Eq. (12) bound: ⟨Ψ_N| S |Ψ_N⟩ ≤ -9.5e-8 N, for the Slater state of N orthonormal orbitals in
any CAR system, given only the kernel reduction ⟨fⱼ, K fⱼ⟩ = Q(B + j). -/
theorem slater_le_CAR (S : CARSystem ι 𝒜) (ρ₀ : State 𝒜) (hvac : S.IsVacuum ρ₀)
    (F : ℕ → ι → ℂ) (N : ℕ) (hF : IsON F N) (K : Matrix ι ι ℂ) (B : ℝ)
    (hker : ∀ j < N, (star (F j) ⬝ᵥ (K *ᵥ F j)).re = Q (B + j)) :
    ((slater ρ₀ hvac F N hF).ω (S.oneBody K)).re ≤ -(95 / 10 ^ 9) * N := by
  rw [slater_oneBody, Complex.re_sum]
  calc ∑ k ∈ Finset.range N, (star (F k) ⬝ᵥ (K *ᵥ F k)).re
      ≤ ∑ _k ∈ Finset.range N, -(95 / 10 ^ 9 : ℝ) :=
        Finset.sum_le_sum fun k hk => by
          rw [hker k (Finset.mem_range.1 hk)]; exact (Q_lt _).le
    _ = -(95 / 10 ^ 9) * N := by simp [mul_comm]

/-- **Eq. (12)**: no state-independent lower bound. For every C there is an N such that every
N-orbital Slater state satisfying the kernel reduction has ⟨S⟩ < C. -/
theorem slater_unbounded_CAR (C : ℝ) : ∃ N : ℕ, ∀ (S : CARSystem ι 𝒜) (ρ₀ : State 𝒜)
    (hvac : S.IsVacuum ρ₀) (F : ℕ → ι → ℂ) (hF : IsON F N) (K : Matrix ι ι ℂ) (B : ℝ),
    (∀ j < N, (star (F j) ⬝ᵥ (K *ᵥ F j)).re = Q (B + j)) →
    ((slater ρ₀ hvac F N hF).ω (S.oneBody K)).re < C := by
  obtain ⟨N, hN⟩ := exists_nat_gt (-C * 10 ^ 9 / 95)
  refine ⟨N, fun S ρ₀ hvac F hF K B hker => lt_of_le_of_lt
    (slater_le_CAR S ρ₀ hvac F N hF K B hker) ?_⟩
  have : -C < (95 / 10 ^ 9) * N := by
    have h := (div_lt_iff₀ (by norm_num : (0:ℝ) < 95)).1 hN; nlinarith
  linarith

/-- N = 8192 gives ⟨S⟩ < -7.78e-4 for any CAR system (text after Eq. (13)). -/
theorem N8192_CAR (S : CARSystem ι 𝒜) (ρ₀ : State 𝒜) (hvac : S.IsVacuum ρ₀)
    (F : ℕ → ι → ℂ) (N : ℕ) (hN : N = 8192) (hF : IsON F N) (K : Matrix ι ι ℂ) (B : ℝ)
    (hker : ∀ j < N, (star (F j) ⬝ᵥ (K *ᵥ F j)).re = Q (B + j)) :
    ((slater ρ₀ hvac F N hF).ω (S.oneBody K)).re < -7.78e-4 := by
  have h := slater_le_CAR S ρ₀ hvac F N hF K B hker
  have h2 : -(95 / 10 ^ 9) * (N : ℝ) < -7.78e-4 := by subst hN; norm_num
  exact lt_of_le_of_lt h h2

end FNE.PaperIBridge
