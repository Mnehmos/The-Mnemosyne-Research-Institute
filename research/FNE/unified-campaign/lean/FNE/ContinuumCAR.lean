/-
# Continuum CAR fields over a complex inner-product space

`E` is any complex inner-product space (for the FNE papers, L² of momentum space with spinor values).
A `CARField E 𝒜` is a linear creation map `a† : E → 𝒜` with `a(f) = a†(f)*` obeying
{a(f), a†(g)} = ⟪f, g⟫ and {a†(f), a†(g)} = 0. No basis, no Fock space and no quasi-free assumption.

Contents.
* `restrict`: an orthonormal family in `E` gives a finite `CARSystem` (FNE/CAR.lean), with the smeared
  fields matching (`restrict_a`, `restrict_ad`), and a vacuum restricts to a vacuum. Every finite-mode
  theorem (Slater rule, Paper IV bounds, particle-hole ground bound) therefore applies to the continuum field.
* `occ_nonneg`, `occ_le`, `pair_le`, `gamma_bound`: 0 ≤ γ ≤ 1, |⟨a(g)a(f)⟩|² ≤ ⟨a†(f)a(f)⟩‖g‖²,
  |γ(f,g)|² ≤ γ(f,f) γ(g,g) in any state.
* Continuum Slater states of orthonormal orbitals `v k ∈ E` from any vacuum, with
  ⟨a†(g) a(h)⟩ = Σₖ ⟪v k, g⟫⟪h, v k⟫ for all g, h ∈ E (not only in the span) and ⟨a(g)a(h)⟩ = 0.
* `densityOp`: in a Hilbert space, the one-particle density operator Γ of any state, with
  ⟪Γ f, g⟫ = ⟨a†(g) a(f)⟩, Γ symmetric and 0 ≤ ⟪Γ f, f⟫ ≤ ‖f‖².
-/
import Mathlib.Analysis.InnerProductSpace.Orthonormal
import Mathlib.Analysis.InnerProductSpace.Dual
import FNE.CAR

open scoped ComplexOrder BigOperators InnerProductSpace

noncomputable section

set_option linter.unusedSectionVars false

namespace FNE.ContinuumCAR

open FNE.CAR

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℂ E]
variable {𝒜 : Type*} [Ring 𝒜] [StarRing 𝒜] [Algebra ℂ 𝒜] [StarModule ℂ 𝒜]

/-- A CAR field over `E`: linear creation map with the canonical anticommutation relations. -/
structure CARField (E 𝒜 : Type*) [NormedAddCommGroup E] [InnerProductSpace ℂ E]
    [Ring 𝒜] [StarRing 𝒜] [Algebra ℂ 𝒜] where
  ad : E →ₗ[ℂ] 𝒜
  car_mixed : ∀ f g, star (ad f) * ad g + ad g * star (ad f) = ⟪f, g⟫_ℂ • (1 : 𝒜)
  car_cc : ∀ f g, ad f * ad g + ad g * ad f = 0

namespace CARField

variable (F : CARField E 𝒜)

/-- Annihilator a(f) = a†(f)*, antilinear in f. -/
def a (f : E) : 𝒜 := star (F.ad f)

lemma star_a (f : E) : star (F.a f) = F.ad f := by simp [a]
lemma star_ad (f : E) : star (F.ad f) = F.a f := rfl

theorem car_smeared (f g : E) : F.a f * F.ad g + F.ad g * F.a f = ⟪f, g⟫_ℂ • (1 : 𝒜) :=
  F.car_mixed f g

theorem car_aa (f g : E) : F.a f * F.a g + F.a g * F.a f = 0 := by
  have := congrArg star (F.car_cc g f)
  simpa [a, star_add, star_mul] using this

lemma a_ad_eq (f g : E) : F.a f * F.ad g = ⟪f, g⟫_ℂ • (1 : 𝒜) - F.ad g * F.a f := by
  rw [← F.car_smeared f g]; abel

lemma aa_swap (f g : E) : F.a f * F.a g = -(F.a g * F.a f) := by
  rw [eq_neg_iff_add_eq_zero]; exact F.car_aa f g

lemma a_add (f g : E) : F.a (f + g) = F.a f + F.a g := by simp [a, star_add]
lemma a_smul (c : ℂ) (f : E) : F.a (c • f) = star c • F.a f := by simp [a, star_smul]
lemma a_sum {ι : Type*} (s : Finset ι) (f : ι → E) : F.a (∑ i ∈ s, f i) = ∑ i ∈ s, F.a (f i) := by
  simp [a, map_sum, star_sum]

/-! ## Restriction to an orthonormal family -/

section restrict
variable {ι : Type*} [Fintype ι] [DecidableEq ι]

/-- The finite CAR system c i = a(v i) of an orthonormal family. -/
def restrict (v : ι → E) (hv : Orthonormal ℂ v) : CARSystem ι 𝒜 where
  c i := F.a (v i)
  car_mixed i j := by
    rw [F.star_a, F.car_smeared, orthonormal_iff_ite.1 hv i j, ite_smul, one_smul, zero_smul]
  car_aa i j := F.car_aa _ _

variable (v : ι → E) (hv : Orthonormal ℂ v)

/-- The finite smeared annihilator is the field at Σ φᵢ vᵢ. -/
theorem restrict_a (φ : ι → ℂ) : (F.restrict v hv).a φ = F.a (∑ i, φ i • v i) := by
  simp [CARSystem.a, restrict, F.a_sum, F.a_smul]

theorem restrict_ad (φ : ι → ℂ) : (F.restrict v hv).ad φ = F.ad (∑ i, φ i • v i) := by
  rw [CARSystem.ad, restrict_a, F.star_a]

include hv in
/-- The finite inner product is the field inner product of the synthesized vectors. -/
theorem restrict_ip (φ ψ : ι → ℂ) : ip φ ψ = ⟪∑ i, φ i • v i, ∑ j, ψ j • v j⟫_ℂ := by
  simp only [sum_inner, inner_sum, inner_smul_left, inner_smul_right,
    orthonormal_iff_ite.1 hv, mul_ite, mul_one, mul_zero, ip]
  refine Finset.sum_congr rfl fun i _ => ?_
  simp [mul_comm]

end restrict

/-- A vacuum for the field: every annihilator kills it on the right. -/
def IsVacuum (ρ₀ : State 𝒜) : Prop := ∀ X g, ρ₀.ω (X * F.a g) = 0

theorem restrict_isVacuum {ι : Type*} [Fintype ι] [DecidableEq ι] (v : ι → E)
    (hv : Orthonormal ℂ v) (ρ₀ : State 𝒜) (h : F.IsVacuum ρ₀) :
    (F.restrict v hv).IsVacuum ρ₀ := by
  intro X g; rw [restrict_a]; exact h X _

/-! ## Bounds in any state -/

variable (ρ : State 𝒜)

/-- γ(f) = ⟨a†(f) a(f)⟩. -/
def occ (f : E) : ℝ := (ρ.ω (F.ad f * F.a f)).re

theorem occ_nonneg (f : E) : 0 ≤ F.occ ρ f := by
  have := ρ.re_nonneg (F.a f); rwa [F.star_a] at this

lemma hole_eq (f : E) : (ρ.ω (F.a f * F.ad f)).re = ‖f‖ ^ 2 - F.occ ρ f := by
  rw [F.a_ad_eq, map_sub, map_smul, ρ.map_one, inner_self_eq_norm_sq_to_K]
  simp [occ]; norm_cast

/-- γ ≤ 1. -/
theorem occ_le (f : E) : F.occ ρ f ≤ ‖f‖ ^ 2 := by
  have h := ρ.re_nonneg (F.ad f)
  rw [F.star_ad, F.hole_eq] at h; linarith

/-- |⟨a(g) a(f)⟩|² ≤ ⟨a†(f) a(f)⟩ ‖g‖² in any state (the pair bound R ≤ γ). -/
theorem pair_le (f g : E) : ‖ρ.ω (F.a g * F.a f)‖ ^ 2 ≤ F.occ ρ f * ‖g‖ ^ 2 := by
  have h := ρ.cauchy_schwarz (F.ad g) (F.a f)
  rw [F.star_ad, F.hole_eq] at h
  have h1 : (ρ.ω (star (F.a f) * F.a f)).re = F.occ ρ f := by rw [F.star_a]; rfl
  rw [h1] at h
  have h0 := F.occ_nonneg ρ f
  have hg := F.occ_nonneg ρ g
  calc ‖ρ.ω (F.a g * F.a f)‖ ^ 2 ≤ (‖g‖ ^ 2 - F.occ ρ g) * F.occ ρ f := h
    _ ≤ ‖g‖ ^ 2 * F.occ ρ f := by nlinarith
    _ = F.occ ρ f * ‖g‖ ^ 2 := mul_comm _ _

/-- The one-particle density γ(f, g) = ⟨a†(g) a(f)⟩. -/
def gamma (f g : E) : ℂ := ρ.ω (F.ad g * F.a f)

theorem gamma_bound (f g : E) : ‖F.gamma ρ f g‖ ^ 2 ≤ F.occ ρ f * F.occ ρ g := by
  have h := ρ.cauchy_schwarz (F.a g) (F.a f)
  simp only [F.star_a] at h
  change ‖F.gamma ρ f g‖ ^ 2 ≤ F.occ ρ g * F.occ ρ f at h
  linarith [mul_comm (F.occ ρ g) (F.occ ρ f)]

theorem gamma_norm_le (f g : E) : ‖F.gamma ρ f g‖ ≤ ‖f‖ * ‖g‖ := by
  have h := F.gamma_bound ρ f g
  have h1 := F.occ_nonneg ρ f; have h2 := F.occ_nonneg ρ g
  have h3 := F.occ_le ρ f; have h4 := F.occ_le ρ g
  have hp : ‖F.gamma ρ f g‖ ^ 2 ≤ (‖f‖ * ‖g‖) ^ 2 := by
    calc _ ≤ F.occ ρ f * F.occ ρ g := h
      _ ≤ ‖f‖ ^ 2 * ‖g‖ ^ 2 := mul_le_mul h3 h4 h2 (by positivity)
      _ = _ := by ring
  exact (pow_le_pow_iff_left₀ (norm_nonneg _) (by positivity) two_ne_zero).1 hp

theorem gamma_conj (f g : E) : F.gamma ρ g f = star (F.gamma ρ f g) := by
  unfold gamma; rw [← ρ.map_star, star_mul, F.star_a, F.star_ad]

lemma gamma_add_left (f f' g : E) : F.gamma ρ (f + f') g = F.gamma ρ f g + F.gamma ρ f' g := by
  simp [gamma, F.a_add, mul_add]
lemma gamma_smul_left (c : ℂ) (f g : E) : F.gamma ρ (c • f) g = star c * F.gamma ρ f g := by
  simp [gamma, F.a_smul]
lemma gamma_add_right (f g g' : E) : F.gamma ρ f (g + g') = F.gamma ρ f g + F.gamma ρ f g' := by
  simp [gamma, add_mul]
lemma gamma_smul_right (c : ℂ) (f g : E) : F.gamma ρ f (c • g) = c * F.gamma ρ f g := by
  simp [gamma]

/-! ## Continuum Slater states

ω_{n+1}(X) = ω_n(a(vₙ) X a†(vₙ)) from a vacuum, for orbitals vₖ ∈ E orthonormal for k < N. -/

/-- X ↦ a(f) X a†(f). -/
def conjBy (f : E) : 𝒜 →ₗ[ℂ] 𝒜 :=
  (LinearMap.mulLeft ℂ (F.a f)).comp (LinearMap.mulRight ℂ (F.ad f))

def slaterFun (ω₀ : 𝒜 →ₗ[ℂ] ℂ) (v : ℕ → E) : ℕ → 𝒜 →ₗ[ℂ] ℂ
  | 0 => ω₀
  | n + 1 => (slaterFun ω₀ v n).comp (F.conjBy (v n))

/-- The first `N` orbitals are orthonormal in `E`. -/
def IsON (v : ℕ → E) (N : ℕ) : Prop :=
  ∀ j k, j < N → k < N → ⟪v j, v k⟫_ℂ = if j = k then 1 else 0

structure SlaterInv (ω : 𝒜 →ₗ[ℂ] ℂ) (v : ℕ → E) (N n : ℕ) : Prop where
  herm : ∀ X, ω (star X) = star (ω X)
  pos : ∀ X, 0 ≤ ω (star X * X)
  one : ω 1 = 1
  vac : ∀ X k, n ≤ k → k < N → ω (X * F.a (v k)) = 0
  pair : ∀ g h, ω (F.a g * F.a h) = 0
  dens : ∀ g h, ω (F.ad g * F.a h) = ∑ k ∈ Finset.range n, ⟪v k, g⟫_ℂ * ⟪h, v k⟫_ℂ

variable {F}

lemma SlaterInv.vacL {ω : 𝒜 →ₗ[ℂ] ℂ} {v : ℕ → E} {N n : ℕ} (I : F.SlaterInv ω v N n)
    (X : 𝒜) (k : ℕ) (hk : n ≤ k) (hkN : k < N) : ω (F.ad (v k) * X) = 0 := by
  have h := I.vac (star X) k hk hkN
  have : F.ad (v k) * X = star (star X * F.a (v k)) := by simp [F.star_a, star_mul]
  rw [this, I.herm, h, star_zero]

theorem slater_base (ρ₀ : State 𝒜) (hvac : F.IsVacuum ρ₀) (v : ℕ → E) (N : ℕ) :
    F.SlaterInv ρ₀.ω v N 0 where
  herm := ρ₀.map_star
  pos := ρ₀.pos
  one := ρ₀.map_one
  vac X k _ _ := hvac X _
  pair g h := hvac _ h
  dens g h := by simpa using hvac (F.ad g) h

theorem slater_step {ω : 𝒜 →ₗ[ℂ] ℂ} {v : ℕ → E} {N : ℕ} (hF : IsON v N) {n : ℕ}
    (hn : n < N) (I : F.SlaterInv ω v N n) :
    F.SlaterInv (ω.comp (F.conjBy (v n))) v N (n + 1) := by
  set A := F.a (v n) with hA
  set B := F.ad (v n) with hB
  have hstarB : star B = A := F.star_ad _
  have hstarA : star A = B := F.star_a _
  have hnn : ⟪v n, v n⟫_ℂ = 1 := by rw [hF n n hn hn]; simp
  have hAB : A * B = 1 - B * A := by rw [hA, hB, F.a_ad_eq, hnn, one_smul]
  have hAa : ∀ g, A * F.a g = -(F.a g * A) := fun g => F.aa_swap _ _
  have ev : ∀ Y, (ω.comp (F.conjBy (v n))) Y = ω (A * (Y * B)) := fun _ => rfl
  have vR : ∀ X, ω (X * A) = 0 := fun X => I.vac X n le_rfl hn
  have vL : ∀ X, ω (B * X) = 0 := fun X => I.vacL X n le_rfl hn
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_⟩
  · intro X
    rw [ev, ev, ← I.herm, star_mul, star_mul, hstarB, hstarA, mul_assoc]
  · intro X
    rw [ev, show A * ((star X * X) * B) = star (X * B) * (X * B) by
      rw [star_mul, hstarB]; simp only [mul_assoc]]
    exact I.pos _
  · rw [ev, one_mul, hAB, map_sub, I.one, vR, sub_zero]
  · intro X k hk hkN
    have hk' : n < k := hk
    have hkn : ⟪v k, v n⟫_ℂ = 0 := by simp [hF k n hkN hn, hk'.ne']
    have e : A * ((X * F.a (v k)) * B) = -((A * X * B) * F.a (v k)) := by
      rw [mul_assoc X, hB, F.a_ad_eq, hkn, zero_smul, zero_sub]; noncomm_ring
    rw [ev, e, map_neg, I.vac _ k hk'.le hkN, neg_zero]
  · intro g h
    have e : A * ((F.a g * F.a h) * B) =
        ⟪h, v n⟫_ℂ • (A * F.a g) - ⟪g, v n⟫_ℂ • (A * F.a h) + F.a g * F.a h
          - B * (A * (F.a g * F.a h)) := by
      calc A * ((F.a g * F.a h) * B) = A * F.a g * (F.a h * B) := by simp only [mul_assoc]
        _ = A * F.a g * (⟪h, v n⟫_ℂ • 1 - B * F.a h) := by rw [hB, F.a_ad_eq]
        _ = ⟪h, v n⟫_ℂ • (A * F.a g) - A * (F.a g * B) * F.a h := by
          simp only [mul_sub, mul_smul_comm, mul_one, mul_assoc]
        _ = ⟪h, v n⟫_ℂ • (A * F.a g) - A * (⟪g, v n⟫_ℂ • 1 - B * F.a g) * F.a h := by
          rw [hB, F.a_ad_eq]
        _ = ⟪h, v n⟫_ℂ • (A * F.a g) - ⟪g, v n⟫_ℂ • (A * F.a h) + (A * B) * (F.a g * F.a h) := by
          simp only [mul_sub, sub_mul, mul_smul_comm, smul_mul_assoc, mul_one, mul_assoc]; abel
        _ = _ := by rw [hAB]; simp only [sub_mul, one_mul, mul_assoc]; abel
    rw [ev, e, map_sub, map_add, map_sub, map_smul, map_smul, hAa, hAa, map_neg, map_neg,
      vR, vR, I.pair, vL]
    simp
  · intro g h
    have e : A * ((F.ad g * F.a h) * B) =
        (⟪v n, g⟫_ℂ * ⟪h, v n⟫_ℂ) • (1 : 𝒜) - ⟪v n, g⟫_ℂ • (B * F.a h)
          - ⟪h, v n⟫_ℂ • (F.ad g * A) + F.ad g * F.a h + (F.ad g * B * F.a h) * A := by
      calc A * ((F.ad g * F.a h) * B) = (A * F.ad g) * (F.a h * B) := by simp only [mul_assoc]
        _ = (⟪v n, g⟫_ℂ • 1 - F.ad g * A) * (⟪h, v n⟫_ℂ • 1 - B * F.a h) := by
          rw [hA, hB, F.a_ad_eq, F.a_ad_eq]
        _ = (⟪v n, g⟫_ℂ * ⟪h, v n⟫_ℂ) • (1 : 𝒜) - ⟪v n, g⟫_ℂ • (B * F.a h)
              - ⟪h, v n⟫_ℂ • (F.ad g * A) + F.ad g * (A * B) * F.a h := by
          simp only [mul_sub, sub_mul, mul_smul_comm, smul_mul_assoc, mul_one, one_mul,
            mul_assoc]; module
        _ = _ := by
          rw [hAB]; simp only [mul_sub, sub_mul, mul_one, mul_assoc, hAa, mul_neg]; abel
    rw [ev, e, map_add, map_add, map_sub, map_sub, map_smul, map_smul, map_smul, I.one, vL, vR,
      vR, I.dens, Finset.sum_range_succ]
    simp; ring

theorem slater_inv (ρ₀ : State 𝒜) (hvac : F.IsVacuum ρ₀) (v : ℕ → E) {N : ℕ}
    (hF : IsON v N) : ∀ n, n ≤ N → F.SlaterInv (F.slaterFun ρ₀.ω v n) v N n
  | 0, _ => slater_base ρ₀ hvac v N
  | n + 1, h => slater_step hF h (slater_inv ρ₀ hvac v hF n (Nat.le_of_succ_le h))

/-- The continuum Slater state of orthonormal orbitals v₀, …, v_{N-1} ∈ E. -/
def slater (ρ₀ : State 𝒜) (hvac : F.IsVacuum ρ₀) (v : ℕ → E) (N : ℕ) (hF : IsON v N) :
    State 𝒜 where
  ω := F.slaterFun ρ₀.ω v N
  map_one := (slater_inv ρ₀ hvac v hF N le_rfl).one
  map_star := (slater_inv ρ₀ hvac v hF N le_rfl).herm
  pos := (slater_inv ρ₀ hvac v hF N le_rfl).pos

/-- **Continuum Slater rule**: ⟨a†(g) a(h)⟩ = Σₖ ⟪vₖ, g⟫⟪h, vₖ⟫ for all g, h ∈ E. -/
theorem slater_one_body (ρ₀ : State 𝒜) (hvac : F.IsVacuum ρ₀) (v : ℕ → E) (N : ℕ)
    (hF : IsON v N) (g h : E) :
    (slater ρ₀ hvac v N hF).ω (F.ad g * F.a h) = ∑ k ∈ Finset.range N, ⟪v k, g⟫_ℂ * ⟪h, v k⟫_ℂ :=
  (slater_inv ρ₀ hvac v hF N le_rfl).dens g h

theorem slater_pair (ρ₀ : State 𝒜) (hvac : F.IsVacuum ρ₀) (v : ℕ → E) (N : ℕ)
    (hF : IsON v N) (g h : E) : (slater ρ₀ hvac v N hF).ω (F.a g * F.a h) = 0 :=
  (slater_inv ρ₀ hvac v hF N le_rfl).pair g h

/-- The Slater state of N orbitals holds N particles in their span: Σ_{j<N} γ(vⱼ) = N. -/
theorem slater_occ_orbital (ρ₀ : State 𝒜) (hvac : F.IsVacuum ρ₀) (v : ℕ → E) (N : ℕ)
    (hF : IsON v N) (j : ℕ) (hj : j < N) : F.occ (slater ρ₀ hvac v N hF) (v j) = 1 := by
  rw [occ, slater_one_body]
  rw [Finset.sum_eq_single j]
  · rw [hF j j hj hj]; simp
  · intro k hk hkj
    have hk' := Finset.mem_range.1 hk
    rw [hF k j hk' hj]; simp [hkj]
  · intro hj'; exact absurd (Finset.mem_range.2 hj) hj'

variable (F)

/-! ## The one-particle density operator of a state -/

/-- γ as a bounded sesquilinear form, ‖γ‖ ≤ 1. -/
def gammaForm : E →L⋆[ℂ] E →L[ℂ] ℂ :=
  (LinearMap.mk₂'ₛₗ (starRingEnd ℂ) (RingHom.id ℂ) (fun f g => F.gamma ρ f g)
    (F.gamma_add_left ρ) (fun c f g => by simp [F.gamma_smul_left ρ])
    (F.gamma_add_right ρ) (fun c f g => by simp [F.gamma_smul_right ρ])).mkContinuous₂ 1
    (fun f g => by simpa [one_mul] using F.gamma_norm_le ρ f g)

lemma gammaForm_apply (f g : E) : F.gammaForm ρ f g = F.gamma ρ f g := rfl

variable [CompleteSpace E]

/-- The one-particle density operator Γ of the state ρ: ⟪Γ f, g⟫ = ⟨a†(g) a(f)⟩. -/
def densityOp : E →L[ℂ] E := InnerProductSpace.continuousLinearMapOfBilin (F.gammaForm ρ)

theorem densityOp_inner (f g : E) : ⟪F.densityOp ρ f, g⟫_ℂ = ρ.ω (F.ad g * F.a f) := by
  rw [densityOp, InnerProductSpace.continuousLinearMapOfBilin_apply]; rfl

theorem densityOp_isSymmetric : (F.densityOp ρ : E →ₗ[ℂ] E).IsSymmetric := by
  intro f g
  simp only [ContinuousLinearMap.coe_coe]
  rw [← inner_conj_symm f, densityOp_inner, densityOp_inner]
  have := F.gamma_conj ρ g f
  unfold gamma at this; rw [this]; simp

theorem densityOp_isSelfAdjoint : IsSelfAdjoint (F.densityOp ρ) :=
  (ContinuousLinearMap.isSelfAdjoint_iff_isSymmetric).2 (F.densityOp_isSymmetric ρ)

/-- 0 ≤ Γ ≤ 1 as quadratic forms. -/
theorem densityOp_bounds (f : E) :
    0 ≤ (⟪F.densityOp ρ f, f⟫_ℂ).re ∧ (⟪F.densityOp ρ f, f⟫_ℂ).re ≤ ‖f‖ ^ 2 := by
  rw [densityOp_inner]; exact ⟨F.occ_nonneg ρ f, F.occ_le ρ f⟩

theorem densityOp_norm_le : ‖F.densityOp ρ‖ ≤ 1 := by
  refine ContinuousLinearMap.opNorm_le_bound _ zero_le_one fun f => ?_
  rcases eq_or_ne (F.densityOp ρ f) 0 with h | h
  · rw [h, norm_zero]; positivity
  have key := F.gamma_norm_le ρ f (F.densityOp ρ f)
  have e : F.gamma ρ f (F.densityOp ρ f) = ⟪F.densityOp ρ f, F.densityOp ρ f⟫_ℂ := by
    rw [densityOp_inner]; rfl
  rw [e, inner_self_eq_norm_sq_to_K, norm_pow] at key
  simp only [RCLike.norm_ofReal, abs_norm] at key
  have hp : 0 < ‖F.densityOp ρ f‖ := norm_pos_iff.2 h
  nlinarith

/-- The density operator of the continuum Slater state is the projection Σₖ |vₖ⟩⟨vₖ|. -/
theorem slater_densityOp (ρ₀ : State 𝒜) (hvac : F.IsVacuum ρ₀) (v : ℕ → E) (N : ℕ)
    (hF : IsON v N) (f g : E) :
    ⟪F.densityOp (slater ρ₀ hvac v N hF) f, g⟫_ℂ
      = ∑ k ∈ Finset.range N, ⟪v k, g⟫_ℂ * ⟪f, v k⟫_ℂ := by
  rw [densityOp_inner, slater_one_body]

end CARField

end FNE.ContinuumCAR
