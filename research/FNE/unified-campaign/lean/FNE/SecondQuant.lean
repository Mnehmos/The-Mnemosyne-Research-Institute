/-
Second quantization of a one-body form on the continuum CAR field.

`s` is any sesquilinear form on the one-particle space E (conjugate linear in the first slot).
No boundedness is assumed: E may be a dense domain inside L², and `s` an unbounded stress form.
For a finite orthonormal family e, dΓ_e(s) = Σ_{i,j} s(e_i, e_j) a†(e_i) a(e_j) is the stress
operator cut off to span e. In a Slater state of orbitals v_0..v_{N-1} lying in span e,
  ⟨dΓ_e(s)⟩ = Σ_k s(v_k, v_k),
so the value does not depend on the cutoff, and pair terms play no role.
-/
import FNE.ContinuumCAR

open scoped ComplexOrder BigOperators InnerProductSpace ComplexConjugate
open FNE.CAR

set_option linter.unusedSectionVars false

namespace FNE.ContinuumCAR.CARField

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℂ E]
variable {𝒜 : Type*} [Ring 𝒜] [StarRing 𝒜] [Algebra ℂ 𝒜] [StarModule ℂ 𝒜]
variable (F : CARField E 𝒜)

/-- Cut-off second quantization dΓ_e(s) = Σ s(e_i, e_j) a†(e_i) a(e_j). -/
def dGs {ι : Type*} [Fintype ι] (s : E →ₗ⋆[ℂ] E →ₗ[ℂ] ℂ) (e : ι → E) : 𝒜 :=
  ∑ i, ∑ j, s (e i) (e j) • (F.ad (e i) * F.a (e j))

/-- In any state, ⟨dΓ_e(s)⟩ = Σ s(e_i, e_j) ⟨a†(e_i) a(e_j)⟩. -/
theorem dGs_state {ι : Type*} [Fintype ι] (ρ : State 𝒜) (s : E →ₗ⋆[ℂ] E →ₗ[ℂ] ℂ) (e : ι → E) :
    ρ.ω (F.dGs s e) = ∑ i, ∑ j, s (e i) (e j) * ρ.ω (F.ad (e i) * F.a (e j)) := by
  simp [dGs, map_sum, map_smul]

/-- A vector in span e, e orthonormal, is Σ ⟪e_i, v⟫ e_i; in particular each e_m is. -/
lemma expand_member {ι : Type*} [Fintype ι] [DecidableEq ι] {e : ι → E}
    (he : Orthonormal ℂ e) (m : ι) : ∑ i, ⟪e i, e m⟫_ℂ • e i = e m := by
  rw [Finset.sum_eq_single m]
  · rw [inner_self_eq_norm_sq_to_K, he.1 m]; simp
  · intro i _ hi; rw [he.2 hi, zero_smul]
  · simp

/-- **Slater rule for an arbitrary (possibly unbounded) one-body form.** -/
theorem slater_dGs (ρ₀ : State 𝒜) (hvac : F.IsVacuum ρ₀) (v : ℕ → E) (N : ℕ) (hF : IsON v N)
    {ι : Type*} [Fintype ι] (s : E →ₗ⋆[ℂ] E →ₗ[ℂ] ℂ) (e : ι → E)
    (hspan : ∀ k < N, ∑ i, ⟪e i, v k⟫_ℂ • e i = v k) :
    (slater ρ₀ hvac v N hF).ω (F.dGs s e) = ∑ k ∈ Finset.range N, s (v k) (v k) := by
  rw [F.dGs_state]
  simp_rw [F.slater_one_body ρ₀ hvac v N hF]
  have hk : ∀ k ∈ Finset.range N, s (v k) (v k)
      = ∑ i, ∑ j, s (e i) (e j) * (⟪v k, e i⟫_ℂ * ⟪e j, v k⟫_ℂ) := by
    intro k hk
    have h := hspan k (Finset.mem_range.1 hk)
    conv_lhs => rw [← h]
    simp only [map_sum, map_smulₛₗ, LinearMap.sum_apply, LinearMap.smul_apply, smul_eq_mul,
      Finset.mul_sum]
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
    rw [RingHom.id_apply, inner_conj_symm]
    ring
  rw [Finset.sum_congr rfl hk]
  simp_rw [Finset.mul_sum]
  symm
  rw [Finset.sum_comm]
  exact Finset.sum_congr rfl fun i _ => Finset.sum_comm

/-- The same with the orbitals among the cutoff vectors: v_k = e (σ k). -/
theorem slater_dGs_member (ρ₀ : State 𝒜) (hvac : F.IsVacuum ρ₀) (v : ℕ → E) (N : ℕ)
    (hF : IsON v N) {ι : Type*} [Fintype ι] [DecidableEq ι] (s : E →ₗ⋆[ℂ] E →ₗ[ℂ] ℂ)
    (e : ι → E) (he : Orthonormal ℂ e) (σ : ℕ → ι) (hσ : ∀ k < N, v k = e (σ k)) :
    (slater ρ₀ hvac v N hF).ω (F.dGs s e) = ∑ k ∈ Finset.range N, s (v k) (v k) :=
  F.slater_dGs ρ₀ hvac v N hF s e fun k hk => by rw [hσ k hk, expand_member he]

/-- Cutoff independence: any two cutoffs containing the orbitals give the same value. -/
theorem slater_dGs_indep (ρ₀ : State 𝒜) (hvac : F.IsVacuum ρ₀) (v : ℕ → E) (N : ℕ)
    (hF : IsON v N) {ι κ : Type*} [Fintype ι] [Fintype κ] (s : E →ₗ⋆[ℂ] E →ₗ[ℂ] ℂ)
    (e : ι → E) (e' : κ → E)
    (hspan : ∀ k < N, ∑ i, ⟪e i, v k⟫_ℂ • e i = v k)
    (hspan' : ∀ k < N, ∑ i, ⟪e' i, v k⟫_ℂ • e' i = v k) :
    (slater ρ₀ hvac v N hF).ω (F.dGs s e) = (slater ρ₀ hvac v N hF).ω (F.dGs s e') := by
  rw [F.slater_dGs ρ₀ hvac v N hF s e hspan, F.slater_dGs ρ₀ hvac v N hF s e' hspan']

end FNE.ContinuumCAR.CARField
