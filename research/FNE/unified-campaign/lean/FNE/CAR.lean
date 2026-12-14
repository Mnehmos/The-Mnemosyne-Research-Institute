/-
# The CAR algebra and its states, from scratch on Mathlib

Abstract layer. `𝒜` is any unital complex *-algebra (Mathlib classes). A `CARSystem` is a family of
mode annihilators `c i` satisfying the canonical anticommutation relations. A `State` is a normalized,
Hermitian, positive linear functional. Everything about Slater determinants and the CAR bounds used in
Papers I and IV is proved from these axioms alone (no quasi-free assumption). A concrete Fock
representation (Jordan–Wigner on `Finset ι`) is in `FNE/Fock.lean`.
-/
import Mathlib.Analysis.Matrix.Order

open scoped ComplexOrder BigOperators Matrix

noncomputable section

namespace FNE.CAR

variable {ι : Type*} [Fintype ι] [DecidableEq ι]
variable {𝒜 : Type*} [Ring 𝒜] [StarRing 𝒜] [Algebra ℂ 𝒜] [StarModule ℂ 𝒜]

/-- Canonical anticommutation relations for finitely many modes. -/
structure CARSystem (ι 𝒜 : Type*) [DecidableEq ι] [Ring 𝒜] [StarRing 𝒜] [Algebra ℂ 𝒜] where
  c : ι → 𝒜
  car_mixed : ∀ i j, c i * star (c j) + star (c j) * c i = if i = j then 1 else 0
  car_aa : ∀ i j, c i * c j + c j * c i = 0

/-- A state: normalized, Hermitian, positive linear functional. -/
structure State (𝒜 : Type*) [Ring 𝒜] [StarRing 𝒜] [Algebra ℂ 𝒜] where
  ω : 𝒜 →ₗ[ℂ] ℂ
  map_one : ω 1 = 1
  map_star : ∀ X, ω (star X) = star (ω X)
  pos : ∀ X, 0 ≤ ω (star X * X)

/-- ⟪f, g⟫ = Σ conj(fᵢ) gᵢ. -/
def ip (f g : ι → ℂ) : ℂ := ∑ i, star (f i) * g i

namespace CARSystem

variable (S : CARSystem ι 𝒜)

/-- Smeared annihilator a(f) = Σ conj(fᵢ) cᵢ (antilinear in f). -/
def a (f : ι → ℂ) : 𝒜 := ∑ i, star (f i) • S.c i
/-- Smeared creator a†(f) = star a(f) = Σ fᵢ c†ᵢ (linear in f). -/
def ad (f : ι → ℂ) : 𝒜 := star (S.a f)

lemma ad_eq (f : ι → ℂ) : S.ad f = ∑ i, f i • star (S.c i) := by
  simp [ad, a, star_sum, star_smul]

/-- {a(f), a†(g)} = ⟪f, g⟫. -/
theorem car_smeared (f g : ι → ℂ) : S.a f * S.ad g + S.ad g * S.a f = ip f g • (1 : 𝒜) := by
  rw [ad_eq]; unfold a ip
  simp only [Finset.sum_mul, Finset.mul_sum, smul_mul_smul_comm]
  rw [Finset.sum_comm, ← Finset.sum_add_distrib]
  simp only [← Finset.sum_add_distrib]
  have : ∀ i j, (star (f i) * g j) • (S.c i * star (S.c j)) + (g j * star (f i)) • (star (S.c j) * S.c i)
      = (star (f i) * g j) • (if i = j then (1:𝒜) else 0) := by
    intro i j; rw [mul_comm (g j), ← smul_add, S.car_mixed]
  simp only [this, smul_ite, smul_zero, Finset.sum_ite_eq, Finset.mem_univ, ite_true, Finset.sum_smul]

/-- {a(f), a(g)} = 0. -/
theorem car_aa_smeared (f g : ι → ℂ) : S.a f * S.a g + S.a g * S.a f = 0 := by
  unfold a
  simp only [Finset.sum_mul, Finset.mul_sum, smul_mul_smul_comm]
  have h2 : ∑ x, ∑ y, (star (g y) * star (f x)) • (S.c y * S.c x)
      = ∑ x, ∑ y, (star (g x) * star (f y)) • (S.c x * S.c y) := Finset.sum_comm
  rw [h2, ← Finset.sum_add_distrib]
  refine Finset.sum_eq_zero fun x _ => ?_
  rw [← Finset.sum_add_distrib]
  refine Finset.sum_eq_zero fun y _ => ?_
  rw [mul_comm (star (g x)), ← smul_add, S.car_aa, smul_zero]

/-- {a†(f), a†(g)} = 0. -/
theorem car_cc_smeared (f g : ι → ℂ) : S.ad f * S.ad g + S.ad g * S.ad f = 0 := by
  have := congrArg star (S.car_aa_smeared g f)
  simpa [ad, star_add, star_mul] using this

lemma star_ad (f : ι → ℂ) : star (S.ad f) = S.a f := by simp [ad]

lemma a_ad_eq (f g : ι → ℂ) : S.a f * S.ad g = ip f g • (1 : 𝒜) - S.ad g * S.a f := by
  rw [← S.car_smeared f g]; abel

lemma aa_swap (f g : ι → ℂ) : S.a f * S.a g = -(S.a g * S.a f) := by
  rw [eq_neg_iff_add_eq_zero]; exact S.car_aa_smeared f g

/-! ## Cauchy–Schwarz for states, from Mathlib's pre-inner-product core -/

end CARSystem

namespace State

variable (ρ : State 𝒜)

/-- The GNS sesquilinear form ⟪X, Y⟫ = ω(X* Y) as a Mathlib pre-inner-product core. -/
def core : PreInnerProductSpace.Core ℂ 𝒜 where
  inner X Y := ρ.ω (star X * Y)
  conj_inner_symm X Y := by
    show star (ρ.ω (star Y * X)) = ρ.ω (star X * Y)
    rw [← ρ.map_star, star_mul, star_star]
  re_inner_nonneg X := (Complex.le_def.1 (ρ.pos X)).1
  add_left X Y Z := by
    show ρ.ω (star (X + Y) * Z) = ρ.ω (star X * Z) + ρ.ω (star Y * Z)
    rw [star_add, add_mul, map_add]
  smul_left X Y r := by
    show ρ.ω (star (r • X) * Y) = star r * ρ.ω (star X * Y)
    rw [star_smul, smul_mul_assoc, map_smul, smul_eq_mul]

/-- Cauchy–Schwarz: |ω(X*Y)|² ≤ ω(X*X) ω(Y*Y) (real parts). -/
theorem cauchy_schwarz (X Y : 𝒜) :
    ‖ρ.ω (star X * Y)‖ ^ 2 ≤ (ρ.ω (star X * X)).re * (ρ.ω (star Y * Y)).re := by
  letI := ρ.core
  have h := InnerProductSpace.Core.inner_mul_inner_self_le (𝕜 := ℂ) X Y
  have e : ‖ρ.ω (star Y * X)‖ = ‖ρ.ω (star X * Y)‖ := by
    have : ρ.ω (star Y * X) = star (ρ.ω (star X * Y)) := by
      rw [← ρ.map_star, star_mul, star_star]
    rw [this, norm_star]
  change ‖ρ.ω (star X * Y)‖ * ‖ρ.ω (star Y * X)‖ ≤ _ at h
  rw [e, ← sq] at h; exact h

lemma re_nonneg (X : 𝒜) : 0 ≤ (ρ.ω (star X * X)).re := (Complex.le_def.1 (ρ.pos X)).1

end State

namespace CARSystem

variable (S : CARSystem ι 𝒜) (ρ : State 𝒜)

/-- ‖f‖² as a real number. -/
def nsq (f : ι → ℂ) : ℝ := (ip f f).re

/-! ## The CAR bounds used in Paper IV (no quasi-free assumption)

`occ f = ⟨a†(f) a(f)⟩` is the one-body density γ in direction f. -/

def occ (f : ι → ℂ) : ℝ := (ρ.ω (S.ad f * S.a f)).re

/-- 0 ≤ γ. -/
theorem occ_nonneg (f : ι → ℂ) : 0 ≤ S.occ ρ f := by
  have := ρ.re_nonneg (S.a f); simpa [occ, ad] using this

/-- ⟨a(f) a†(f)⟩ = ‖f‖² - γ(f) (real parts). -/
lemma hole_eq (f : ι → ℂ) : (ρ.ω (S.a f * S.ad f)).re = nsq f - S.occ ρ f := by
  rw [S.a_ad_eq, map_sub, map_smul, ρ.map_one]; simp [nsq, occ]

/-- γ ≤ I. -/
theorem occ_le (f : ι → ℂ) : S.occ ρ f ≤ nsq f := by
  have h := ρ.re_nonneg (S.ad f)
  rw [S.star_ad, S.hole_eq] at h; linarith

/-- **R(a) ≤ γ, pair form.** For any f (e.g. electron modes) and g (e.g. positron modes),
|⟨a(g) a(f)⟩|² ≤ ⟨a†(f) a(f)⟩ ‖g‖². With f, g on the two species this is the paper's
R(a) ≤ γ on either leg, in any state. -/
theorem pair_le (f g : ι → ℂ) : ‖ρ.ω (S.a g * S.a f)‖ ^ 2 ≤ S.occ ρ f * nsq g := by
  have h := ρ.cauchy_schwarz (S.ad g) (S.a f)
  rw [S.star_ad, S.hole_eq] at h
  have h1 : (ρ.ω (star (S.a f) * S.a f)).re = S.occ ρ f := rfl
  rw [h1] at h
  have h0 := S.occ_nonneg ρ f
  have hg := S.occ_nonneg ρ g
  calc ‖ρ.ω (S.a g * S.a f)‖ ^ 2 ≤ (nsq g - S.occ ρ g) * S.occ ρ f := h
    _ ≤ nsq g * S.occ ρ f := by nlinarith
    _ = S.occ ρ f * nsq g := mul_comm _ _

/-! ## Slater determinants

ω_{n+1}(X) = ω_n(a(fₙ) X a†(fₙ)) builds the Slater state of orthonormal orbitals f₀, …, f_{n-1}
from a vacuum. The recursion is defined on linear maps; the state axioms and all expectation
values are then proved by induction. -/

/-- X ↦ a(f) X a†(f). -/
def conjBy (f : ι → ℂ) : 𝒜 →ₗ[ℂ] 𝒜 :=
  (LinearMap.mulLeft ℂ (S.a f)).comp (LinearMap.mulRight ℂ (S.ad f))

lemma conjBy_apply (f : ι → ℂ) (X : 𝒜) : S.conjBy f X = S.a f * (X * S.ad f) := rfl

/-- The Slater recursion, as linear functionals. -/
def slaterFun (ω₀ : 𝒜 →ₗ[ℂ] ℂ) (F : ℕ → ι → ℂ) : ℕ → 𝒜 →ₗ[ℂ] ℂ
  | 0 => ω₀
  | n + 1 => (slaterFun ω₀ F n).comp (S.conjBy (F n))

/-- The first `N` orbitals are orthonormal. -/
def IsON (F : ℕ → ι → ℂ) (N : ℕ) : Prop :=
  ∀ j k, j < N → k < N → ip (F j) (F k) = if j = k then 1 else 0

/-- A vacuum state: every annihilator kills it, ω₀(X a(g)) = 0. -/
def IsVacuum (ρ₀ : State 𝒜) : Prop := ∀ X g, ρ₀.ω (X * S.a g) = 0

/-- The invariant carried by the Slater recursion. -/
structure SlaterInv (ω : 𝒜 →ₗ[ℂ] ℂ) (F : ℕ → ι → ℂ) (N n : ℕ) : Prop where
  herm : ∀ X, ω (star X) = star (ω X)
  pos : ∀ X, 0 ≤ ω (star X * X)
  one : ω 1 = 1
  vac : ∀ X k, n ≤ k → k < N → ω (X * S.a (F k)) = 0
  pair : ∀ g h, ω (S.a g * S.a h) = 0
  dens : ∀ g h, ω (S.ad g * S.a h) = ∑ k ∈ Finset.range n, ip (F k) g * ip h (F k)

variable {S}

lemma SlaterInv.vacL {ω : 𝒜 →ₗ[ℂ] ℂ} {F : ℕ → ι → ℂ} {N n : ℕ} (I : S.SlaterInv ω F N n)
    (X : 𝒜) (k : ℕ) (hk : n ≤ k) (hkN : k < N) : ω (S.ad (F k) * X) = 0 := by
  have h := I.vac (star X) k hk hkN
  have : S.ad (F k) * X = star (star X * S.a (F k)) := by simp [ad, star_mul]
  rw [this, I.herm, h, star_zero]

theorem slater_base (ρ₀ : State 𝒜) (hvac : S.IsVacuum ρ₀) (F : ℕ → ι → ℂ) (N : ℕ) :
    S.SlaterInv ρ₀.ω F N 0 where
  herm := ρ₀.map_star
  pos := ρ₀.pos
  one := ρ₀.map_one
  vac X k _ _ := hvac X _
  pair g h := hvac _ h
  dens g h := by simpa using hvac (S.ad g) h

theorem slater_step {ω : 𝒜 →ₗ[ℂ] ℂ} {F : ℕ → ι → ℂ} {N : ℕ} (hF : IsON F N) {n : ℕ}
    (hn : n < N) (I : S.SlaterInv ω F N n) :
    S.SlaterInv (ω.comp (S.conjBy (F n))) F N (n + 1) := by
  set A := S.a (F n) with hA
  set B := S.ad (F n) with hB
  have hstarB : star B = A := S.star_ad _
  have hstarA : star A = B := rfl
  have hnn : ip (F n) (F n) = 1 := by simp [hF n n hn hn]
  have hAB : A * B = 1 - B * A := by rw [hA, hB, S.a_ad_eq, hnn, one_smul]
  have hAa : ∀ g, A * S.a g = -(S.a g * A) := fun g => S.aa_swap _ _
  have ev : ∀ Y, (ω.comp (S.conjBy (F n))) Y = ω (A * (Y * B)) := fun _ => rfl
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
    have hkn : ip (F k) (F n) = 0 := by simp [hF k n hkN hn, hk'.ne']
    have e : A * ((X * S.a (F k)) * B) = -((A * X * B) * S.a (F k)) := by
      rw [mul_assoc X, hB, S.a_ad_eq, hkn, zero_smul, zero_sub]; noncomm_ring
    rw [ev, e, map_neg, I.vac _ k hk'.le hkN, neg_zero]
  · intro g h
    have e : A * ((S.a g * S.a h) * B) =
        ip h (F n) • (A * S.a g) - ip g (F n) • (A * S.a h) + S.a g * S.a h
          - B * (A * (S.a g * S.a h)) := by
      calc A * ((S.a g * S.a h) * B) = A * S.a g * (S.a h * B) := by simp only [mul_assoc]
        _ = A * S.a g * (ip h (F n) • 1 - B * S.a h) := by rw [hB, S.a_ad_eq]
        _ = ip h (F n) • (A * S.a g) - A * (S.a g * B) * S.a h := by
          simp only [mul_sub, mul_smul_comm, mul_one, mul_assoc]
        _ = ip h (F n) • (A * S.a g) - A * (ip g (F n) • 1 - B * S.a g) * S.a h := by
          rw [hB, S.a_ad_eq]
        _ = ip h (F n) • (A * S.a g) - ip g (F n) • (A * S.a h) + (A * B) * (S.a g * S.a h) := by
          simp only [mul_sub, sub_mul, mul_smul_comm, smul_mul_assoc, mul_one, mul_assoc]; abel
        _ = _ := by rw [hAB]; simp only [sub_mul, one_mul, mul_assoc]; abel
    rw [ev, e, map_sub, map_add, map_sub, map_smul, map_smul, hAa, hAa, map_neg, map_neg,
      vR, vR, I.pair, vL]
    simp
  · intro g h
    have e : A * ((S.ad g * S.a h) * B) =
        (ip (F n) g * ip h (F n)) • (1 : 𝒜) - ip (F n) g • (B * S.a h)
          - ip h (F n) • (S.ad g * A) + S.ad g * S.a h + (S.ad g * B * S.a h) * A := by
      calc A * ((S.ad g * S.a h) * B) = (A * S.ad g) * (S.a h * B) := by simp only [mul_assoc]
        _ = (ip (F n) g • 1 - S.ad g * A) * (ip h (F n) • 1 - B * S.a h) := by
          rw [hA, hB, S.a_ad_eq, S.a_ad_eq]
        _ = (ip (F n) g * ip h (F n)) • (1 : 𝒜) - ip (F n) g • (B * S.a h)
              - ip h (F n) • (S.ad g * A) + S.ad g * (A * B) * S.a h := by
          simp only [mul_sub, sub_mul, mul_smul_comm, smul_mul_assoc, mul_one, one_mul,
            mul_assoc]; module
        _ = _ := by
          rw [hAB]; simp only [mul_sub, sub_mul, mul_one, mul_assoc, hAa, mul_neg]; abel
    rw [ev, e, map_add, map_add, map_sub, map_sub, map_smul, map_smul, map_smul, I.one, vL, vR,
      vR, I.dens, Finset.sum_range_succ]
    simp; ring

theorem slater_inv (ρ₀ : State 𝒜) (hvac : S.IsVacuum ρ₀) (F : ℕ → ι → ℂ) {N : ℕ}
    (hF : IsON F N) : ∀ n, n ≤ N → S.SlaterInv (S.slaterFun ρ₀.ω F n) F N n
  | 0, _ => slater_base ρ₀ hvac F N
  | n + 1, h => slater_step hF h (slater_inv ρ₀ hvac F hF n (Nat.le_of_succ_le h))

/-- The Slater state of the orthonormal orbitals f₀, …, f_{N-1}, as a `State`. -/
def slater (ρ₀ : State 𝒜) (hvac : S.IsVacuum ρ₀) (F : ℕ → ι → ℂ) (N : ℕ) (hF : IsON F N) :
    State 𝒜 where
  ω := S.slaterFun ρ₀.ω F N
  map_one := (slater_inv ρ₀ hvac F hF N le_rfl).one
  map_star := (slater_inv ρ₀ hvac F hF N le_rfl).herm
  pos := (slater_inv ρ₀ hvac F hF N le_rfl).pos

/-- **Slater one-body rule** (proved from the CAR): ⟨a†(g) a(h)⟩ = Σₖ ⟨fₖ,g⟩⟨h,fₖ⟩. -/
theorem slater_one_body (ρ₀ : State 𝒜) (hvac : S.IsVacuum ρ₀) (F : ℕ → ι → ℂ) (N : ℕ)
    (hF : IsON F N) (g h : ι → ℂ) :
    (slater ρ₀ hvac F N hF).ω (S.ad g * S.a h)
      = ∑ k ∈ Finset.range N, ip (F k) g * ip h (F k) :=
  (slater_inv ρ₀ hvac F hF N le_rfl).dens g h

/-- Slater states have no anomalous (pair) expectation: ⟨a(g) a(h)⟩ = 0. -/
theorem slater_pair (ρ₀ : State 𝒜) (hvac : S.IsVacuum ρ₀) (F : ℕ → ι → ℂ) (N : ℕ)
    (hF : IsON F N) (g h : ι → ℂ) :
    (slater ρ₀ hvac F N hF).ω (S.a g * S.a h) = 0 :=
  (slater_inv ρ₀ hvac F hF N le_rfl).pair g h

variable (S)

/-- A one-body operator Σᵢⱼ Kᵢⱼ cᵢ† cⱼ (normal ordered). -/
def oneBody (K : Matrix ι ι ℂ) : 𝒜 := ∑ i, ∑ j, K i j • (star (S.c i) * S.c j)

lemma single_ad (i : ι) : S.ad (Pi.single i 1) = star (S.c i) := by
  rw [ad_eq]; simp [Pi.single_apply]

lemma single_a (i : ι) : S.a (Pi.single i 1) = S.c i := by
  simp [a, Pi.single_apply]

variable {S}

/-- **Slater rule for one-body operators** (the Paper I bridge `slater_rule`, now a theorem):
⟨Ψ_N| Σ Kᵢⱼ cᵢ†cⱼ |Ψ_N⟩ = Σ_{k<N} ⟨fₖ, K fₖ⟩. -/
theorem slater_oneBody (ρ₀ : State 𝒜) (hvac : S.IsVacuum ρ₀) (F : ℕ → ι → ℂ) (N : ℕ)
    (hF : IsON F N) (K : Matrix ι ι ℂ) :
    (slater ρ₀ hvac F N hF).ω (S.oneBody K)
      = ∑ k ∈ Finset.range N, star (F k) ⬝ᵥ (K *ᵥ F k) := by
  unfold oneBody
  simp only [map_sum, map_smul, smul_eq_mul]
  have e : ∀ i j, (slater ρ₀ hvac F N hF).ω (star (S.c i) * S.c j)
      = ∑ k ∈ Finset.range N, star (F k i) * F k j := by
    intro i j
    rw [← S.single_ad, ← S.single_a, slater_one_body]
    refine Finset.sum_congr rfl fun k _ => ?_
    simp [ip, Pi.single_apply]
  simp only [e, Finset.mul_sum, dotProduct, Matrix.mulVec, Pi.star_apply]
  conv_lhs => enter [2, x]; rw [Finset.sum_comm]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun k _ => Finset.sum_congr rfl fun i _ =>
    Finset.sum_congr rfl fun j _ => ?_
  ring

end CARSystem

end FNE.CAR
