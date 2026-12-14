import FNE.CARNorm
import FNE.PaperIContinuum
/-!
# Paper I on the Hilbert Fock space (S081)

S079 built the Hilbert Fock space (completion of `⋀E`) with a CAR field by bounded operators in the
C*-algebra `B(H)` and a vacuum vector state. The Paper I theorems of `PaperIContinuum` hold verbatim
for that field over the stress-form domain `Dom ⊆ L²(ℝ²)`.

* `paperI_hilbert` : the N-orbital Slater state of the Hilbert Fock field has stress
  `Σ Q(B + j) ≤ -9.5e-8 · N`.
* `paperI_hilbert_unbounded` : the stress has no lower bound on that field.

Not here: the stress as an unbounded self-adjoint operator on the Hilbert space.
-/

namespace FNE.PaperIHilbert

open FNE.PaperIStressForm FNE.FockHilbert FNE.PaperI FNE.PaperIKernel FNE.PaperIOrbital

/-- **Paper I on the Hilbert Fock space.** For the CAR field by bounded operators on the
completed Fock space over the stress-form domain, the N-orbital Slater state has
stress = Σ Q(B + j) ≤ -9.5e-8 · N. -/
theorem paperI_hilbert (B : ℝ) (N : ℕ) :
    slaterStress fockFieldH vacH fockH_vacuum B N = ∑ j ∈ Finset.range N, (Q (B + j) : ℂ) ∧
      (slaterStress fockFieldH vacH fockH_vacuum B N).re ≤ -(95 / 10 ^ 9 : ℝ) * (N : ℝ) :=
  ⟨slaterStress_eq _ _ _ B N, slater_stress_le _ _ _ B N⟩

/-- **Paper I on the Hilbert Fock space: no lower bound.** -/
theorem paperI_hilbert_unbounded (B C : ℝ) :
    ∃ N : ℕ, (slaterStress fockFieldH vacH fockH_vacuum B N).re < C :=
  slater_stress_unbounded _ _ _ B C

end FNE.PaperIHilbert
