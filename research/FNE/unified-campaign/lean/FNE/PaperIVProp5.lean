import FNE.PaperIVThm2
import FNE.PaperIVClaim
/-
# Paper IV, Proposition 5 on finitely many modes

Paper IV (draft 2.5) Prop 5 says the standard deviation of the mollified stress T = dΓ(A) + P + P†
stays within C(√⟨H²⟩ + √⟨H⟩) of the vacuum value √V. Its proof has an algebraic core and analytic
inputs. This file proves the core for any CAR system and any state.

* `pair_comm` : the CAR commutator of the pair annihilator P = star (pairOp B) with its adjoint,
  PP† − P†P = V·1 − dΓ(R), with V = Σ|Bᵢⱼ|² and R = BBᴴ ⊕ BᵀBᵀᴴ (the two reduced pair densities,
  "contract one leg at a time").
* `pair_mean_identity`, `pair_upper`, `pair_lower` : ‖P†Ψ‖² ≤ V + ‖PΨ‖², and if R ≤ κH then
  ‖P†Ψ‖² ≥ V − κ⟨dΓ(H)⟩.
* `sd_triangle` : centering plus the triangle inequality, |sd(T) − ‖P†Ψ‖| ≤ 2‖dΓ(A)Ψ‖ + 3‖PΨ‖
  (the mean of the pair term is bounded by 2‖PΨ‖).
* `prop5_core`, `prop5_finite` : |sd_Ψ(T) − √V| ≤ 2‖dΓ(A)Ψ‖ + 3‖PΨ‖ + √(κ⟨dΓ(H)⟩ + ‖PΨ‖²) for every
  unit vector of a matrix CAR representation.

Not here: the continuum bounds ‖PΨ‖ ≤ C√⟨H⟩, ‖dΓ(A)Ψ‖ ≤ C‖HΨ‖ and R ≤ C·E (Schur tests and
weighted integrals over momenta), uniformity in ε, core approximation and mixed states. On finite
modes those terms stay as they are in the statement.
-/


open scoped Matrix BigOperators ComplexOrder
noncomputable section
set_option linter.unusedSectionVars false

namespace FNE.CAR.CARSystem
open Matrix

variable {𝒜 : Type*} [Ring 𝒜] [StarRing 𝒜] [Algebra ℂ 𝒜] [StarModule ℂ 𝒜]
variable {ιe ιd : Type*} [Fintype ιe] [DecidableEq ιe] [Fintype ιd] [DecidableEq ιd]
variable (S : CARSystem (ιe ⊕ ιd) 𝒜)

lemma comm4 (A B C D : 𝒜) : A*B*(C*D) - C*D*(A*B)
    = A*(B*C+C*B)*D - A*C*(B*D+D*B) + (A*C+C*A)*D*B - C*(A*D+D*A)*B := by noncomm_ring

lemma pair_elem (i k : ιe) (j l : ιd) :
    S.c (.inr j) * S.c (.inl i) * (star (S.c (.inl k)) * star (S.c (.inr l)))
      - star (S.c (.inl k)) * star (S.c (.inr l)) * (S.c (.inr j) * S.c (.inl i))
    = (if i = k then (if j = l then (1:𝒜) else 0) else 0)
      - (if i = k then star (S.c (.inr l)) * S.c (.inr j) else 0)
      - (if j = l then star (S.c (.inl k)) * S.c (.inl i) else 0) := by
  rw [comm4, S.car_mixed, S.car_mixed, S.car_mixed, S.car_mixed]
  have h' : S.c (.inr j) * star (S.c (.inr l))
      = (if j = l then 1 else 0) - star (S.c (.inr l)) * S.c (.inr j) := by
    have h := S.car_mixed (.inr j) (.inr l)
    simp only [Sum.inr.injEq] at h
    rw [← h]; abel
  by_cases hik : i = k <;> by_cases hjl : j = l <;>
    simp [hik, hjl, h'] at h' ⊢ <;> exact h'

lemma swap4 {α β γ δ M : Type*} [Fintype α] [Fintype β] [Fintype γ] [Fintype δ]
    [AddCommMonoid M] (f : α → β → γ → δ → M) :
    ∑ a, ∑ b, ∑ c, ∑ d, f a b c d = ∑ c, ∑ d, ∑ a, ∑ b, f a b c d := by
  have h1 : ∀ a, ∑ b, ∑ c, ∑ d, f a b c d = ∑ c, ∑ d, ∑ b, f a b c d := fun a => by
    rw [Finset.sum_comm]; exact Finset.sum_congr rfl fun c _ => Finset.sum_comm
  rw [Finset.sum_congr rfl fun a _ => h1 a, Finset.sum_comm]
  exact Finset.sum_congr rfl fun c _ => Finset.sum_comm

lemma prod1 (B : Matrix ιe ιd ℂ) :
    star (S.pairOp B) * S.pairOp B = ∑ i, ∑ j, ∑ k, ∑ l, (star (B i j) * B k l) •
      (S.c (.inr j) * S.c (.inl i) * (star (S.c (.inl k)) * star (S.c (.inr l)))) := by
  rw [star_pairOp]; unfold pairOp
  simp only [Finset.sum_mul, Finset.mul_sum, smul_mul_smul_comm]
  rw [swap4]

lemma prod2 (B : Matrix ιe ιd ℂ) :
    S.pairOp B * star (S.pairOp B) = ∑ i, ∑ j, ∑ k, ∑ l, (star (B i j) * B k l) •
      (star (S.c (.inl k)) * star (S.c (.inr l)) * (S.c (.inr j) * S.c (.inl i))) := by
  rw [star_pairOp]; unfold pairOp
  simp only [Finset.sum_mul, Finset.mul_sum, smul_mul_smul_comm]
  simp only [mul_comm (B _ _) (star _)]

theorem pair_comm (B : Matrix ιe ιd ℂ) :
    star (S.pairOp B) * S.pairOp B - S.pairOp B * star (S.pairOp B)
      = (∑ i, ∑ j, star (B i j) * B i j) • (1 : 𝒜)
        - S.oneBody (fromBlocks (B * Bᴴ) 0 0 (Bᵀ * Bᵀᴴ)) := by
  have e : star (S.pairOp B) * S.pairOp B - S.pairOp B * star (S.pairOp B)
      = ∑ i, ∑ j, ∑ k, ∑ l, (star (B i j) * B k l) •
        (S.c (.inr j) * S.c (.inl i) * (star (S.c (.inl k)) * star (S.c (.inr l)))
          - star (S.c (.inl k)) * star (S.c (.inr l)) * (S.c (.inr j) * S.c (.inl i))) := by
    rw [prod1, prod2]; simp only [← Finset.sum_sub_distrib, ← smul_sub]
  rw [e]
  simp only [pair_elem, smul_sub, Finset.sum_sub_distrib]
  have hA : ∑ i, ∑ j, ∑ k, ∑ l, (star (B i j) * B k l) •
      (if i = k then (if j = l then (1:𝒜) else 0) else 0)
      = (∑ i, ∑ j, star (B i j) * B i j) • (1 : 𝒜) := by
    rw [Finset.sum_smul]; refine Finset.sum_congr rfl fun i _ => ?_
    rw [Finset.sum_smul]; refine Finset.sum_congr rfl fun j _ => ?_
    simp [smul_ite, Finset.sum_ite_eq]
  have hB : ∑ i, ∑ j, ∑ k, ∑ l, (star (B i j) * B k l) •
      (if i = k then star (S.c (.inr l)) * S.c (.inr j) else 0)
      = ∑ a, ∑ b, (Bᵀ * Bᵀᴴ) a b • (star (S.c (.inr a)) * S.c (.inr b)) := by
    have h1 : ∀ i j, ∑ k, ∑ l, (star (B i j) * B k l) •
        (if i = k then star (S.c (.inr l)) * S.c (.inr j) else 0)
        = ∑ l, (star (B i j) * B i l) • (star (S.c (.inr l)) * S.c (.inr j)) := by
      intro i j; rw [Finset.sum_comm]; simp [smul_ite, Finset.sum_ite_eq]
    simp only [h1]
    rw [Finset.sum_comm]
    rw [Finset.sum_congr rfl fun j _ => Finset.sum_comm]
    rw [Finset.sum_comm]
    simp only [Matrix.mul_apply, Matrix.transpose_apply, Matrix.conjTranspose_apply,
      Finset.sum_smul, mul_comm (star (B _ _)) (B _ _)]
  have hC : ∑ i, ∑ j, ∑ k, ∑ l, (star (B i j) * B k l) •
      (if j = l then star (S.c (.inl k)) * S.c (.inl i) else 0)
      = ∑ a, ∑ b, (B * Bᴴ) a b • (star (S.c (.inl a)) * S.c (.inl b)) := by
    have h1 : ∀ i j k, ∑ l, (star (B i j) * B k l) •
        (if j = l then star (S.c (.inl k)) * S.c (.inl i) else 0)
        = (star (B i j) * B k j) • (star (S.c (.inl k)) * S.c (.inl i)) := by
      intro i j k; simp [smul_ite, Finset.sum_ite_eq]
    simp only [h1]
    rw [Finset.sum_congr rfl fun i _ => Finset.sum_comm]
    rw [Finset.sum_comm]
    simp only [Matrix.mul_apply, Matrix.conjTranspose_apply,
      Finset.sum_smul, mul_comm (star (B _ _)) (B _ _)]
  rw [hA, hB, hC]
  unfold oneBody
  simp only [Fintype.sum_sum_type, fromBlocks_apply₁₁, fromBlocks_apply₁₂, fromBlocks_apply₂₁,
    fromBlocks_apply₂₂, Matrix.zero_apply, zero_smul, Finset.sum_const_zero, add_zero, zero_add]
  abel

/-- The two reduced pair densities, as one block matrix: R = BBᴴ ⊕ BᵀBᵀᴴ. -/
def Rmat (B : Matrix ιe ιd ℂ) : Matrix (ιe ⊕ ιd) (ιe ⊕ ιd) ℂ := fromBlocks (B * Bᴴ) 0 0 (Bᵀ * Bᵀᴴ)

lemma Rmat_posSemidef (B : Matrix ιe ιd ℂ) : (Rmat B).PosSemidef := by
  have e : Rmat B = fromBlocks B 0 0 Bᵀ * (fromBlocks B 0 0 Bᵀ)ᴴ := by
    rw [fromBlocks_conjTranspose, fromBlocks_multiply]; simp [Rmat]
  rw [e]; exact Matrix.posSemidef_self_mul_conjTranspose _

variable (ρ : State 𝒜)

lemma oneBody_mean_nonneg {K : Matrix (ιe ⊕ ιd) (ιe ⊕ ιd) ℂ} (hK : K.PosSemidef) :
    0 ≤ ρ.ω (S.oneBody K) := by
  rw [oneBody_trace]; exact FNE.TraceStep.trace_mul_nonneg hK (S.gamma_posSemidef ρ)

lemma oneBody_mean_mono {K H : Matrix (ιe ⊕ ιd) (ιe ⊕ ιd) ℂ} {κ : ℝ}
    (hKH : ((κ : ℂ) • H - K).PosSemidef) :
    (ρ.ω (S.oneBody K)).re ≤ κ * (ρ.ω (S.oneBody H)).re := by
  have h := FNE.TraceStep.trace_mul_nonneg hKH (S.gamma_posSemidef ρ)
  rw [Matrix.sub_mul, Matrix.trace_sub, Matrix.smul_mul, Matrix.trace_smul,
    ← oneBody_trace, ← oneBody_trace] at h
  have := (Complex.le_def.1 h).1
  simp only [Complex.zero_re, Complex.sub_re, smul_eq_mul, Complex.re_ofReal_mul] at this
  linarith

/-- The CAR commutator identity in mean: ⟨PP†⟩ = ⟨P†P⟩ + V − ⟨dΓ(R)⟩. -/
theorem pair_mean_identity (B : Matrix ιe ιd ℂ) :
    ρ.ω (star (S.pairOp B) * S.pairOp B)
      = ρ.ω (S.pairOp B * star (S.pairOp B)) + (∑ i, ∑ j, star (B i j) * B i j)
        - ρ.ω (S.oneBody (Rmat B)) := by
  have h := S.pair_comm B
  rw [sub_eq_iff_eq_add'] at h
  rw [h, map_add, map_sub, map_smul, ρ.map_one, smul_eq_mul, mul_one, Rmat]
  ring

/-- The vacuum variance V = Σ |Bᵢⱼ|². -/
lemma vac_variance_re (B : Matrix ιe ιd ℂ) :
    (∑ i, ∑ j, star (B i j) * B i j).re = ∑ i, ∑ j, Complex.normSq (B i j) := by
  simp only [Complex.re_sum, re_star_mul_self]

theorem pair_upper (B : Matrix ιe ιd ℂ) :
    (ρ.ω (star (S.pairOp B) * S.pairOp B)).re
      ≤ (∑ i, ∑ j, Complex.normSq (B i j)) + (ρ.ω (S.pairOp B * star (S.pairOp B))).re := by
  rw [S.pair_mean_identity ρ B, Complex.sub_re, Complex.add_re, vac_variance_re]
  have := (Complex.le_def.1 (S.oneBody_mean_nonneg ρ (Rmat_posSemidef B))).1
  simp only [Complex.zero_re] at this
  linarith

theorem pair_lower (B : Matrix ιe ιd ℂ) {H : Matrix (ιe ⊕ ιd) (ιe ⊕ ιd) ℂ} {κ : ℝ}
    (hRH : ((κ : ℂ) • H - Rmat B).PosSemidef) :
    (∑ i, ∑ j, Complex.normSq (B i j)) - κ * (ρ.ω (S.oneBody H)).re
      ≤ (ρ.ω (star (S.pairOp B) * S.pairOp B)).re := by
  rw [S.pair_mean_identity ρ B, Complex.sub_re, Complex.add_re, vac_variance_re]
  have h1 := S.oneBody_mean_mono ρ hRH
  have h2 := ρ.pos (star (S.pairOp B))
  rw [star_star] at h2
  have := (Complex.le_def.1 h2).1
  simp only [Complex.zero_re] at this
  linarith

end FNE.CAR.CARSystem

namespace FNE.PaperIV.Prop5

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℂ E]
local notation "⟪" x ", " y "⟫" => @inner ℂ _ _ x y

/-- Centering and triangle step: with Tψ = d + p + q and |⟪ψ, q⟫| ≤ ‖p‖,
| ‖(T − ⟨T⟩)ψ‖ − ‖q‖ | ≤ 2‖d‖ + 3‖p‖. -/
theorem sd_triangle (ψ d p q : E) (hψ : ‖ψ‖ = 1) (hadj : ‖⟪ψ, q⟫‖ ≤ ‖p‖) :
    |‖d + p + q - ⟪ψ, d + p + q⟫ • ψ‖ - ‖q‖| ≤ 2 * ‖d‖ + 3 * ‖p‖ := by
  have hd : ‖⟪ψ, d⟫‖ ≤ ‖d‖ := by
    have := norm_inner_le_norm (𝕜 := ℂ) ψ d; rw [hψ, one_mul] at this; exact this
  have hp : ‖⟪ψ, p⟫‖ ≤ ‖p‖ := by
    have := norm_inner_le_norm (𝕜 := ℂ) ψ p; rw [hψ, one_mul] at this; exact this
  have hm : ‖⟪ψ, d + p + q⟫‖ ≤ ‖d‖ + 2 * ‖p‖ := by
    rw [inner_add_right, inner_add_right]
    calc _ ≤ ‖⟪ψ, d⟫‖ + ‖⟪ψ, p⟫‖ + ‖⟪ψ, q⟫‖ := norm_add₃_le
      _ ≤ _ := by linarith
  have e : d + p + q - ⟪ψ, d + p + q⟫ • ψ = (d + p - ⟪ψ, d + p + q⟫ • ψ) + q := by abel
  rw [e]
  have h1 := abs_norm_sub_norm_le (d + p - ⟪ψ, d + p + q⟫ • ψ + q) q
  rw [add_sub_cancel_right] at h1
  have h2 : ‖d + p - ⟪ψ, d + p + q⟫ • ψ‖ ≤ ‖d‖ + ‖p‖ + ‖⟪ψ, d + p + q⟫‖ := by
    calc _ ≤ ‖d + p‖ + ‖⟪ψ, d + p + q⟫ • ψ‖ := norm_sub_le _ _
      _ ≤ ‖d‖ + ‖p‖ + ‖⟪ψ, d + p + q⟫‖ := by
        rw [norm_smul, hψ, mul_one]; linarith [norm_add_le d p]
  linarith

/-- |a − √V| ≤ √|a² − V| for a, V ≥ 0. -/
lemma abs_sub_sqrt_le (a V : ℝ) (ha : 0 ≤ a) (hV : 0 ≤ V) : |a - √V| ≤ √|a ^ 2 - V| := by
  set b := √V with hb
  have hb0 : 0 ≤ b := Real.sqrt_nonneg V
  have hVb : V = b ^ 2 := (Real.sq_sqrt hV).symm
  apply Real.abs_le_sqrt
  rw [hVb, show a ^ 2 - b ^ 2 = (a - b) * (a + b) by ring, abs_mul, abs_of_nonneg (by linarith : 0 ≤ a + b)]
  have h : |a - b| ≤ a + b := abs_sub_le_iff.2 ⟨by linarith, by linarith⟩
  rw [← sq_abs, sq]
  exact mul_le_mul_of_nonneg_left h (abs_nonneg _)

/-- **Proposition 5, finite core.** If ‖q‖² lies within V + ‖p‖² above and V − Δ below, then
the standard deviation of T = D + P + P† is √V up to 2‖DΨ‖ + 3‖PΨ‖ + √(Δ + ‖PΨ‖²). -/
theorem prop5_core (ψ d p q : E) (hψ : ‖ψ‖ = 1) (hadj : ‖⟪ψ, q⟫‖ ≤ ‖p‖) {V Δ : ℝ}
    (hV : 0 ≤ V) (hΔ : 0 ≤ Δ) (hup : ‖q‖ ^ 2 ≤ V + ‖p‖ ^ 2) (hlo : V - Δ ≤ ‖q‖ ^ 2) :
    |‖d + p + q - ⟪ψ, d + p + q⟫ • ψ‖ - √V| ≤ 2 * ‖d‖ + 3 * ‖p‖ + √(Δ + ‖p‖ ^ 2) := by
  have h1 := sd_triangle ψ d p q hψ hadj
  have h2 := abs_sub_sqrt_le ‖q‖ V (norm_nonneg _) hV
  have h3 : |‖q‖ ^ 2 - V| ≤ Δ + ‖p‖ ^ 2 := abs_le.2 ⟨by nlinarith [sq_nonneg ‖p‖], by linarith⟩
  have h4 := Real.sqrt_le_sqrt h3
  calc _ = |(‖d + p + q - ⟪ψ, d + p + q⟫ • ψ‖ - ‖q‖) + (‖q‖ - √V)| := by ring_nf
    _ ≤ _ := abs_add_le _ _
    _ ≤ _ := by linarith

end FNE.PaperIV.Prop5

namespace FNE.PaperIV.Prop5

open Matrix FNE.CAR FNE.CAR.Claim

local notation "⟪" x ", " y "⟫" => @inner ℂ _ _ x y

variable {X : Type*} [Fintype X] [DecidableEq X]

lemma inner_toLp (v w : X → ℂ) :
    ⟪WithLp.toLp 2 v, WithLp.toLp 2 w⟫ = star v ⬝ᵥ w := by
  simp [PiLp.inner_apply, dotProduct, mul_comm]

lemma norm_toLp_sq (v : X → ℂ) : ‖WithLp.toLp 2 v‖ ^ 2 = (star v ⬝ᵥ v).re := by
  have h := inner_self_eq_norm_sq_to_K (𝕜 := ℂ) (WithLp.toLp 2 v)
  rw [inner_toLp] at h
  rw [h]; norm_cast

variable {ιe ιd : Type*} [Fintype ιe] [DecidableEq ιe] [Fintype ιd] [DecidableEq ιd]
variable (S : CARSystem (ιe ⊕ ιd) (Matrix X X ℂ)) (Ψ : X → ℂ) (h1 : star Ψ ⬝ᵥ Ψ = 1)

lemma norm_mulVec_sq (M : Matrix X X ℂ) :
    ‖WithLp.toLp 2 (M *ᵥ Ψ)‖ ^ 2 = ((vecState Ψ h1).ω (star M * M)).re := by
  rw [norm_toLp_sq, quad]; rfl

/-- **Proposition 5 on finitely many modes.** For the stress observable
T = dΓ(A) + P† + P with pair amplitude B, vacuum variance V = Σ|Bᵢⱼ|², and any unit vector Ψ of a
CAR representation: if the pair densities obey R ≤ κ H, then
|sd_Ψ(T) − √V| ≤ 2‖dΓ(A)Ψ‖ + 3‖PΨ‖ + √(κ⟨dΓ(H)⟩ + ‖PΨ‖²). -/
theorem prop5_finite (A : Matrix (ιe ⊕ ιd) (ιe ⊕ ιd) ℂ) (B : Matrix ιe ιd ℂ)
    {H : Matrix (ιe ⊕ ιd) (ιe ⊕ ιd) ℂ} (hH : H.PosSemidef) {κ : ℝ} (hκ : 0 ≤ κ)
    (hRH : ((κ : ℂ) • H - CARSystem.Rmat B).PosSemidef) :
    let T := S.oneBody A + S.pairOp B + star (S.pairOp B)
    let ψ := WithLp.toLp 2 Ψ
    |‖WithLp.toLp 2 (T *ᵥ Ψ) - ⟪ψ, WithLp.toLp 2 (T *ᵥ Ψ)⟫ • ψ‖
        - √(∑ i, ∑ j, Complex.normSq (B i j))|
      ≤ 2 * ‖WithLp.toLp 2 (S.oneBody A *ᵥ Ψ)‖ + 3 * ‖WithLp.toLp 2 (star (S.pairOp B) *ᵥ Ψ)‖
        + √(κ * ((vecState Ψ h1).ω (S.oneBody H)).re
            + ‖WithLp.toLp 2 (star (S.pairOp B) *ᵥ Ψ)‖ ^ 2) := by
  intro T ψ
  set ρ := vecState Ψ h1
  set d := WithLp.toLp 2 (S.oneBody A *ᵥ Ψ)
  set p := WithLp.toLp 2 (star (S.pairOp B) *ᵥ Ψ)
  set q := WithLp.toLp 2 (S.pairOp B *ᵥ Ψ)
  have hT : WithLp.toLp 2 (T *ᵥ Ψ) = d + p + q := by
    simp only [T, add_mulVec, d, p, q, WithLp.toLp_add]; abel
  have hψ : ‖ψ‖ = 1 := by
    have h := norm_toLp_sq Ψ
    rw [h1, Complex.one_re] at h
    have h0 : 0 ≤ ‖ψ‖ := norm_nonneg _
    nlinarith [h]
  have hadj : ‖⟪ψ, q⟫‖ ≤ ‖p‖ := by
    have e : ⟪ψ, q⟫ = ⟪p, ψ⟫ := by
      simp only [ψ, p, q, inner_toLp]
      conv_lhs => rw [← star_star (S.pairOp B), star_eq_conjTranspose (star (S.pairOp B))]
      rw [star_dot_conjT]
    rw [e]
    have := norm_inner_le_norm (𝕜 := ℂ) p ψ
    rwa [hψ, mul_one] at this
  have hq : ‖q‖ ^ 2 = (ρ.ω (star (S.pairOp B) * S.pairOp B)).re := norm_mulVec_sq Ψ h1 _
  have hp : ‖p‖ ^ 2 = (ρ.ω (S.pairOp B * star (S.pairOp B))).re := by
    rw [norm_mulVec_sq Ψ h1, star_star]
  have hΔ : 0 ≤ κ * (ρ.ω (S.oneBody H)).re := by
    have := (Complex.le_def.1 (S.oneBody_mean_nonneg ρ hH)).1
    simp only [Complex.zero_re] at this
    exact mul_nonneg hκ this
  have hV : 0 ≤ ∑ i, ∑ j, Complex.normSq (B i j) :=
    Finset.sum_nonneg fun i _ => Finset.sum_nonneg fun j _ => Complex.normSq_nonneg _
  rw [hT]
  refine prop5_core ψ d p q hψ hadj hV hΔ ?_ ?_
  · rw [hq, hp]; exact S.pair_upper ρ B
  · rw [hq]; have := S.pair_lower ρ B hRH; linarith

end FNE.PaperIV.Prop5
