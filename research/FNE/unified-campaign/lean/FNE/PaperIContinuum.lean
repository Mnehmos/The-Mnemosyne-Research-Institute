/-
# Paper I on the infinite-dimensional Fock space

The Paper I stress form lives on the dense domain `Dom ⊆ L²(ℝ²)`. FNE/FockInfinite.lean builds a
CAR field with a vacuum over any complex inner-product space, so the Paper I theorems hold for an
actual field over the whole one-particle space, not only over finitely many modes.
-/
import FNE.FockInfinite
import FNE.PaperIStressForm

namespace FNE.PaperIContinuum

open FNE.PaperIStressForm FNE.FockInfinite FNE.PaperI FNE.PaperIKernel FNE.PaperIOrbital

/-- **Paper I, continuum form.** On the Fock space over the domain of the stress form, the
N-orbital Slater state has stress = Σ Q(B + j) ≤ -9.5e-8 · N. -/
theorem paperI_continuum (B : ℝ) (N : ℕ) :
    slaterStress fockField vacState fock_vacuum B N = ∑ j ∈ Finset.range N, (Q (B + j) : ℂ) ∧
      (slaterStress fockField vacState fock_vacuum B N).re ≤ -(95 / 10 ^ 9 : ℝ) * (N : ℝ) :=
  ⟨slaterStress_eq _ _ _ B N, slater_stress_le _ _ _ B N⟩

/-- **Paper I, continuum form: no lower bound.** -/
theorem paperI_continuum_unbounded (B C : ℝ) :
    ∃ N : ℕ, (slaterStress fockField vacState fock_vacuum B N).re < C :=
  slater_stress_unbounded _ _ _ B C

end FNE.PaperIContinuum
