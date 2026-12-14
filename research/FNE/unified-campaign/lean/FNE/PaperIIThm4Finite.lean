/-
Paper II (2.5) Theorem 4, finite layer (S040).

Positive lower comparison (Nystrom): for P = R†R and a selected packet space X, L = R† Π R with Π the
orthogonal projection onto R X satisfies 0 ≤ L ≤ P, L = P on X, and every value of L lies in P X.
Second quantization dΓ(D) = Σ a†(b_i) a(D b_i) has dΓ(T†T) = Σ a†(T†c_j) a(T†c_j), so it is
monotone: ⟨dΓ(L)⟩ ≤ ⟨dΓ(P)⟩ in every state. With the explicit compression remainder of the
interaction, every state of T = dΓ(P) + V obeys ⟨T⟩ ≥ ℓ - δ for any lower bound ℓ of the finite
comparison problem dΓ(L) + V'.
-/
import FNE.PaperIIVBound
import Mathlib.Analysis.InnerProductSpace.Adjoint
import Mathlib.Analysis.InnerProductSpace.Projection.Basic
import Mathlib.Analysis.InnerProductSpace.PiL2

open scoped InnerProductSpace ComplexConjugate
open FNE.CAR

noncomputable section

namespace FNE.ContinuumCAR.CARField

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [FiniteDimensional ℂ E]
  [CompleteSpace E]
variable {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℂ H] [FiniteDimensional ℂ H]
  [CompleteSpace H]
variable {𝒜 : Type*} [Ring 𝒜] [StarRing 𝒜] [Algebra ℂ 𝒜] [StarModule ℂ 𝒜]

/-! ### The positive lower comparison (Nyström) -/

section Nystrom

variable (R : E →L[ℂ] H) (X : Submodule ℂ E)

/-- `P = R†R`. -/
def Pop : E →L[ℂ] E := ContinuousLinearMap.adjoint R ∘L R

/-- Range of the selected packets under `R`. -/
def Wsp : Submodule ℂ H := X.map (R : E →ₗ[ℂ] H)

/-- The lower comparison `L = R† Π R`, `Π` the orthogonal projection onto `R X`. -/
def Lop : E →L[ℂ] E :=
  ContinuousLinearMap.adjoint R ∘L (Wsp R X).starProjection ∘L R

lemma inner_Pop (x y : E) : ⟪y, Pop R x⟫_ℂ = ⟪R y, R x⟫_ℂ := by
  simp [Pop, ContinuousLinearMap.adjoint_inner_right]

lemma inner_Lop (x y : E) : ⟪y, Lop R X x⟫_ℂ = ⟪R y, (Wsp R X).starProjection (R x)⟫_ℂ := by
  simp [Lop, ContinuousLinearMap.adjoint_inner_right]

/-- `⟪x, L x⟫ = ‖Π R x‖²`. -/
lemma inner_Lop_self (x : E) :
    ⟪x, Lop R X x⟫_ℂ = (‖(Wsp R X).starProjection (R x)‖ ^ 2 : ℝ) := by
  rw [inner_Lop]
  set K := Wsp R X
  have h := K.inner_starProjection_left_eq_right (R x) (K.starProjection (R x))
  rw [show K.starProjection (K.starProjection (R x)) = K.starProjection (R x) from
    K.starProjection_eq_self_iff.2 (K.starProjection_apply_mem _)] at h
  rw [← h, inner_self_eq_norm_sq_to_K]; push_cast; rfl

lemma inner_Pop_self (x : E) : ⟪x, Pop R x⟫_ℂ = (‖R x‖ ^ 2 : ℝ) := by
  rw [inner_Pop, inner_self_eq_norm_sq_to_K]; push_cast; rfl

/-- **`0 ≤ L`.** -/
theorem Lop_nonneg (x : E) : 0 ≤ (⟪x, Lop R X x⟫_ℂ).re := by
  rw [inner_Lop_self, Complex.ofReal_re]; positivity

/-- **`L ≤ P`.** -/
theorem Lop_le_Pop (x : E) : (⟪x, Lop R X x⟫_ℂ).re ≤ (⟪x, Pop R x⟫_ℂ).re := by
  rw [inner_Lop_self, inner_Pop_self, Complex.ofReal_re, Complex.ofReal_re]
  exact pow_le_pow_left₀ (norm_nonneg _) ((Wsp R X).norm_starProjection_apply_le _) 2

/-- **`L = P` on the selected packets** (also on null directions). -/
theorem Lop_eq_on (v : E) (hv : v ∈ X) : Lop R X v = Pop R v := by
  have hm : R v ∈ Wsp R X := Submodule.mem_map_of_mem hv
  simp [Lop, Pop, (Wsp R X).starProjection_eq_self_iff.2 hm]

/-- **Only `P X` is active:** every value of `L` is `P v` for some selected `v`. -/
theorem Lop_range (x : E) : ∃ v ∈ X, Lop R X x = Pop R v := by
  obtain ⟨v, hv, hv'⟩ := Submodule.mem_map.1 ((Wsp R X).starProjection_apply_mem (R x))
  refine ⟨v, hv, ?_⟩
  simp only [Lop, Pop, ContinuousLinearMap.comp_apply]
  rw [← hv']; rfl

/-- `L = (Π R)†(Π R)`. -/
lemma Lop_eq_TT : Lop R X =
    ContinuousLinearMap.adjoint ((Wsp R X).starProjection ∘L R) ∘L ((Wsp R X).starProjection ∘L R) := by
  ext1 x
  refine ext_inner_left ℂ fun y => ?_
  rw [inner_Lop, ContinuousLinearMap.comp_apply, ContinuousLinearMap.adjoint_inner_right]
  set K := Wsp R X
  simp only [ContinuousLinearMap.comp_apply]
  rw [K.inner_starProjection_left_eq_right, K.starProjection_eq_self_iff.2 (K.starProjection_apply_mem _)]

/-- `P - L = (Π⊥ R)†(Π⊥ R)`. -/
lemma Pop_sub_Lop : Pop R - Lop R X =
    ContinuousLinearMap.adjoint ((Wsp R X)ᗮ.starProjection ∘L R) ∘L ((Wsp R X)ᗮ.starProjection ∘L R) := by
  ext1 x
  refine ext_inner_left ℂ fun y => ?_
  rw [show (Pop R - Lop R X) x = Pop R x - Lop R X x from rfl, inner_sub_right, inner_Pop, inner_Lop,
    ContinuousLinearMap.comp_apply, ContinuousLinearMap.adjoint_inner_right]
  set K := Wsp R X
  simp only [ContinuousLinearMap.comp_apply]
  rw [Kᗮ.inner_starProjection_left_eq_right,
    Kᗮ.starProjection_eq_self_iff.2 (Kᗮ.starProjection_apply_mem _),
    K.starProjection_orthogonal_val, inner_sub_right]

end Nystrom

/-! ### Second quantization of a one-particle operator -/

section dGamma

variable (F : CARField E 𝒜) {ι : Type*} [Fintype ι] (b : OrthonormalBasis ι ℂ E)

/-- `dΓ(D) = Σ_i a†(b_i) a(D b_i)` for an orthonormal basis `b`. -/
def dGop (D : E →L[ℂ] E) : 𝒜 := ∑ i, F.ad (b i) * F.a (D (b i))

lemma a_sub (f g : E) : F.a (f - g) = F.a f - F.a g := by
  have := F.a_add (f - g) g
  rw [sub_add_cancel] at this
  exact eq_sub_of_add_eq this.symm

lemma dGop_sub (D1 D2 : E →L[ℂ] E) : F.dGop b (D1 - D2) = F.dGop b D1 - F.dGop b D2 := by
  have hs : ∀ x, (D1 - D2) x = D1 x - D2 x := fun x => rfl
  simp only [dGop, hs, F.a_sub, mul_sub, Finset.sum_sub_distrib]

/-- `dΓ(T†T) = Σ_j a†(T† c_j) a(T† c_j)` for any orthonormal basis `c` of the target. -/
theorem dGop_TT {κ : Type*} [Fintype κ] (c : OrthonormalBasis κ ℂ H) (T : E →L[ℂ] H) :
    F.dGop b (ContinuousLinearMap.adjoint T ∘L T)
      = ∑ j, F.ad (ContinuousLinearMap.adjoint T (c j)) * F.a (ContinuousLinearMap.adjoint T (c j)) := by
  set Td := ContinuousLinearMap.adjoint T
  have h1 : ∀ i, Td (T (b i)) = ∑ j, ⟪c j, T (b i)⟫_ℂ • Td (c j) := fun i => by
    conv_lhs => rw [← c.sum_repr' (T (b i))]
    rw [map_sum]; simp only [map_smul]
  have h2 : ∀ i j, star ⟪c j, T (b i)⟫_ℂ = ⟪b i, Td (c j)⟫_ℂ := fun i j => by
    rw [ContinuousLinearMap.adjoint_inner_right]
    exact (inner_conj_symm _ _)
  simp only [dGop, ContinuousLinearMap.comp_apply, h1, F.a_sum, F.a_smul, h2, Finset.mul_sum,
    mul_smul_comm]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun j _ => ?_
  simp only [← smul_mul_assoc]
  rw [← Finset.sum_mul]
  congr 1
  conv_rhs => rw [← b.sum_repr' (Td (c j))]
  rw [map_sum]; simp only [map_smul]

/-- `0 ≤ ⟨dΓ(T†T)⟩`. -/
theorem dGop_TT_nonneg (ρ : State 𝒜) (T : E →L[ℂ] H) :
    0 ≤ (ρ.ω (F.dGop b (ContinuousLinearMap.adjoint T ∘L T))).re := by
  rw [F.dGop_TT b (stdOrthonormalBasis ℂ H) T, map_sum, Complex.re_sum]
  exact Finset.sum_nonneg fun j _ => F.occ_nonneg ρ _

end dGamma

/-! ### Paper II Theorem 4, finite layer -/

section Thm4

variable (F : CARField E 𝒜) {ι : Type*} [Fintype ι] (b : OrthonormalBasis ι ℂ E)
variable (R : E →L[ℂ] H) (X : Submodule ℂ E)

/-- **Monotone second quantization.** In every state `⟨dΓ(L)⟩ ≤ ⟨dΓ(P)⟩`, and `0 ≤ ⟨dΓ(L)⟩`. -/
theorem dG_Lop_le (ρ : State 𝒜) :
    0 ≤ (ρ.ω (F.dGop b (Lop R X))).re ∧
      (ρ.ω (F.dGop b (Lop R X))).re ≤ (ρ.ω (F.dGop b (Pop R))).re := by
  refine ⟨?_, ?_⟩
  · rw [Lop_eq_TT]; exact F.dGop_TT_nonneg b ρ _
  · have h := F.dGop_TT_nonneg b ρ ((Wsp R X)ᗮ.starProjection ∘L R)
    rw [← Pop_sub_Lop, F.dGop_sub, map_sub, Complex.sub_re] at h
    linarith

/-- **Theorem 4 lower bracket, finite layer.** With `T = dΓ(P) + V` and a comparison problem
`dΓ(L) + V'` whose interaction differs by at most `δ` in every state, every state satisfies
`⟨T⟩ ≥ ⟨dΓ(L) + V'⟩ - δ`. Hence `inf ⟨T⟩ ≥ inf ⟨dΓ(L) + V'⟩ - δ`. -/
theorem thm4_lower (V V' : 𝒜) (δ : ℝ) (hδ : ∀ ρ : State 𝒜, |(ρ.ω (V - V')).re| ≤ δ)
    (ρ : State 𝒜) :
    (ρ.ω (F.dGop b (Lop R X) + V')).re - δ ≤ (ρ.ω (F.dGop b (Pop R) + V)).re := by
  have h1 := (F.dG_Lop_le b R X ρ).2
  have h2 := hδ ρ
  rw [map_sub, Complex.sub_re] at h2
  rw [map_add, map_add, Complex.add_re, Complex.add_re]
  linarith [(abs_le.1 h2).1]

/-- The infimum form of the lower bracket. -/
theorem thm4_lower_inf (V V' : 𝒜) (δ ℓ : ℝ) (hδ : ∀ ρ : State 𝒜, |(ρ.ω (V - V')).re| ≤ δ)
    (hℓ : ∀ ρ : State 𝒜, ℓ ≤ (ρ.ω (F.dGop b (Lop R X) + V')).re) (ρ : State 𝒜) :
    ℓ - δ ≤ (ρ.ω (F.dGop b (Pop R) + V)).re := by
  linarith [F.thm4_lower b R X V V' δ hδ ρ, hℓ ρ]

end Thm4

/-! ### The compression remainder `δ` -/

section Remainder
variable (F : CARField E 𝒜) (ρ : State 𝒜)

/-- Interaction in rank-one form, `V = -dΓ(Σ|u⟩⟨u|) + Σ (a†(x)a†(y) + a(y)a(x))`. -/
def Vrank {ι κ : Type*} (s : Finset ι) (u : ι → E) (t : Finset κ) (x y : κ → E) : 𝒜 :=
  -F.dG s u + ∑ k ∈ t, F.pairOp (x k) (y k)

omit [FiniteDimensional ℂ E] [CompleteSpace E] in
/-- **The paper's usable remainder estimate.** Replacing every packet by its compression changes the
interaction mean by at most `Σ (‖u-u'‖‖u‖ + ‖u'‖‖u-u'‖) + 2 Σ (‖x-x'‖‖y‖ + ‖x'‖‖y-y'‖)`. -/
theorem Vrank_compress {ι κ : Type*} (s : Finset ι) (u u' : ι → E) (t : Finset κ) (x y x' y' : κ → E) :
    |(ρ.ω (F.Vrank s u t x y - F.Vrank s u' t x' y')).re|
      ≤ ∑ k ∈ s, (‖u k - u' k‖ * ‖u k‖ + ‖u' k‖ * ‖u k - u' k‖)
        + ∑ k ∈ t, 2 * (‖x k - x' k‖ * ‖y k‖ + ‖x' k‖ * ‖y k - y' k‖) := by
  refine (Complex.abs_re_le_norm _).trans ?_
  have e : ρ.ω (F.Vrank s u t x y - F.Vrank s u' t x' y')
      = -(∑ k ∈ s, (ρ.ω (F.ad (u k) * F.a (u k)) - ρ.ω (F.ad (u' k) * F.a (u' k))))
        + ∑ k ∈ t, (ρ.ω (F.pairOp (x k) (y k)) - ρ.ω (F.pairOp (x' k) (y' k))) := by
    simp only [Vrank, dG, map_sub, map_add, map_neg, map_sum, Finset.sum_sub_distrib]; abel
  rw [e]
  refine (norm_add_le _ _).trans (add_le_add ?_ ?_)
  · rw [norm_neg]
    exact (norm_sum_le _ _).trans (Finset.sum_le_sum fun k _ => F.number_compress ρ _ _)
  · exact (norm_sum_le _ _).trans (Finset.sum_le_sum fun k _ => F.pairOp_compress ρ _ _ _ _)

end Remainder

/-! ### Theorem 4 bracket with the explicit remainder -/

section Bracket
variable (F : CARField E 𝒜) {ι : Type*} [Fintype ι] (b : OrthonormalBasis ι ℂ E)
variable (R : E →L[ℂ] H) (X : Submodule ℂ E)

/-- **Paper II Theorem 4, finite layer.** `T = dΓ(P) + V`; the comparison problem uses the
Nyström operator `L ≤ P` (equal to `P` on the selected packets) and the compressed interaction.
Every state obeys `⟨T⟩ ≥ ⟨dΓ(L) + V'⟩ - δ` with `δ` the explicit compression remainder; so
`inf T ≥ ℓ - δ` whenever `ℓ` is a lower bound of the finite comparison problem. -/
theorem thm4_bracket {κ1 κ2 : Type*} (s : Finset κ1) (u u' : κ1 → E) (t : Finset κ2)
    (x y x' y' : κ2 → E) (ℓ : ℝ)
    (hℓ : ∀ ρ : State 𝒜, ℓ ≤ (ρ.ω (F.dGop b (Lop R X) + F.Vrank s u' t x' y')).re)
    (ρ : State 𝒜) :
    ℓ - (∑ k ∈ s, (‖u k - u' k‖ * ‖u k‖ + ‖u' k‖ * ‖u k - u' k‖)
        + ∑ k ∈ t, 2 * (‖x k - x' k‖ * ‖y k‖ + ‖x' k‖ * ‖y k - y' k‖))
      ≤ (ρ.ω (F.dGop b (Pop R) + F.Vrank s u t x y)).re :=
  F.thm4_lower_inf b R X _ _ _ ℓ (fun ρ => F.Vrank_compress ρ s u u' t x y x' y') hℓ ρ

end Bracket

end FNE.ContinuumCAR.CARField
