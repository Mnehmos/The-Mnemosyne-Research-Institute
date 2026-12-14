/-
# Paper I on a concrete Fock space

For each N, the span E_N of the first N Paper I orbitals inside the stress-form domain carries a concrete
CAR field with vacuum (Jordan-Wigner Fock space, FNE/FockField.lean). In it, the Slater state of the N
orbitals has ⟨dΓ(S)⟩ = Σ_{j<N} Q(B+j) ≤ -9.5e-8 N, where S is the Paper I stress form restricted to E_N.
So the field-theory statement of `FNE.PaperIStressForm` is realized, not only stated for every field.
-/
import FNE.PaperIStressForm
import FNE.FockField

open scoped InnerProductSpace

noncomputable section

set_option linter.unusedSectionVars false

namespace FNE.PaperIFock

open FNE.CAR FNE.ContinuumCAR FNE.PaperI FNE.PaperIStressForm

/-- Span of the first N orbitals, a finite-dimensional subspace of the domain. -/
def EN (B : ℝ) (N : ℕ) : Submodule ℂ Dom := Submodule.span ℂ (Set.range fun i : Fin N => ψ B i)

instance (B : ℝ) (N : ℕ) : FiniteDimensional ℂ (EN B N) :=
  FiniteDimensional.span_of_finite ℂ (Set.finite_range _)

/-- The orbitals as vectors of E_N (zero beyond N). -/
def φ (B : ℝ) (N : ℕ) (j : ℕ) : EN B N :=
  if h : j < N then ⟨ψ B j, Submodule.subset_span ⟨⟨j, h⟩, rfl⟩⟩ else 0

lemma coe_φ {B : ℝ} {N j : ℕ} (h : j < N) : (φ B N j : Dom) = ψ B j := by
  simp [φ, h]

lemma φ_on (B : ℝ) (N : ℕ) : CARField.IsON (φ B N) N := by
  intro j k hj hk
  rw [Submodule.coe_inner, coe_φ hj, coe_φ hk]
  exact ψ_on B N j k hj hk

/-- The stress form restricted to E_N. -/
def SN (B : ℝ) (N : ℕ) : EN B N →ₗ⋆[ℂ] EN B N →ₗ[ℂ] ℂ :=
  LinearMap.mk₂'ₛₗ (starRingEnd ℂ) (RingHom.id ℂ) (fun f g => S (f : Dom) (g : Dom))
    (fun f₁ f₂ g => by simp) (fun c f g => by simp) (fun f g₁ g₂ => by simp)
    (fun c f g => by simp)

/-- **Paper I, Eq. (12), on a concrete Fock space.** -/
theorem paperI_fock (B : ℝ) (N : ℕ) :
    ∃ (X : Type) (_ : Fintype X) (_ : DecidableEq X) (F : CARField (EN B N) (Matrix X X ℂ))
      (ρ₀ : State (Matrix X X ℂ)) (hvac : F.IsVacuum ρ₀),
      (F.slater ρ₀ hvac (φ B N) N (φ_on B N)).ω (F.dGs (SN B N) fun i : Fin N => φ B N i)
        = ∑ j ∈ Finset.range N, (Q (B + j) : ℂ) ∧
      ((F.slater ρ₀ hvac (φ B N) N (φ_on B N)).ω (F.dGs (SN B N) fun i : Fin N => φ B N i)).re
        ≤ -(95 / 10 ^ 9 : ℝ) * N := by
  obtain ⟨X, i1, i2, F, ρ₀, hvac⟩ := FNE.FockField.exists_field (EN B N)
  have key : (F.slater ρ₀ hvac (φ B N) N (φ_on B N)).ω (F.dGs (SN B N) fun i : Fin N => φ B N i)
      = ∑ j ∈ Finset.range N, (Q (B + j) : ℂ) := by
    rw [F.slater_dGs ρ₀ hvac (φ B N) N (φ_on B N) (SN B N) _ fun k hk => by
      rw [Finset.sum_eq_single (⟨k, hk⟩ : Fin N)]
      · rw [φ_on B N k k hk hk, if_pos rfl, one_smul]
      · intro i _ hi
        rw [φ_on B N i k i.2 hk, if_neg (fun h => hi (Fin.ext h)), zero_smul]
      · simp]
    refine Finset.sum_congr rfl fun j hj => ?_
    have hj' := Finset.mem_range.1 hj
    show S (φ B N j : Dom) (φ B N j : Dom) = _
    rw [coe_φ hj', S_ψ]
  refine ⟨X, i1, i2, F, ρ₀, hvac, key, ?_⟩
  rw [key, Complex.re_sum]
  simp only [Complex.ofReal_re]
  calc ∑ j ∈ Finset.range N, Q (B + j) ≤ ∑ _j ∈ Finset.range N, -(95 / 10 ^ 9 : ℝ) :=
        Finset.sum_le_sum fun j _ => (Q_lt _).le
    _ = -(95 / 10 ^ 9 : ℝ) * N := by rw [Finset.sum_const, Finset.card_range, nsmul_eq_mul]; ring

end FNE.PaperIFock
