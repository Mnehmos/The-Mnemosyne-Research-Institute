/-
# Paper II (draft 2.5), Theorem 2: positive normal width, tools

`widen F₀ N ℓ` adds an independent centred Gaussian of standard deviation ℓ along the spacetime
vector N to a probability measure F₀ (the push-forward of F₀ ⊗ 𝒩(0, ℓ²) under (x, y) ↦ x + y N).

* `Fhat_widen`: F̂ = F̂₀ · exp(-ℓ² (P·N)²/2), with P·N = P⁰N⁰ - ⟪P, N⟫ (Minkowski pairing).
* `Hmod_widen_le`: the modulus of continuity grows by at most ℓ |D·N|, uniformly in ℓ.
-/
import FNE.PaperIIThm2TangentTL
import Mathlib.Probability.Distributions.Gaussian.Real
import Mathlib.Probability.Moments.Variance

open MeasureTheory Filter Topology Real ComplexConjugate ProbabilityTheory
open scoped InnerProductSpace RealInnerProductSpace NNReal

noncomputable section

set_option linter.unusedSectionVars false

namespace FNE.PaperIIKernel

/-- Minkowski pairing (+ - - -). -/
def mink (P N : ℝ × V3) : ℝ := P.1 * N.1 - ⟪P.2, N.2⟫

/-- Gaussian variance ℓ². -/
def gvar (ℓ : ℝ) : ℝ≥0 := (ℓ ^ 2).toNNReal

lemma gvar_coe (ℓ : ℝ) : ((gvar ℓ : ℝ≥0) : ℝ) = ℓ ^ 2 := Real.coe_toNNReal _ (sq_nonneg ℓ)

/-- Independent Gaussian widening of F₀ along N with standard deviation ℓ. -/
def widen (F0 : Measure (ℝ × V3)) (N : ℝ × V3) (ℓ : ℝ) : Measure (ℝ × V3) :=
  (F0.prod (gaussianReal 0 (gvar ℓ))).map (fun z => z.1 + z.2 • N)

lemma measurable_widen_map (N : ℝ × V3) :
    Measurable (fun z : (ℝ × V3) × ℝ => z.1 + z.2 • N) := by
  have : Continuous (fun z : (ℝ × V3) × ℝ => z.1 + z.2 • N) := by fun_prop
  exact this.measurable

instance widen_isProb (F0 : Measure (ℝ × V3)) [IsProbabilityMeasure F0] (N : ℝ × V3) (ℓ : ℝ) :
    IsProbabilityMeasure (widen F0 N ℓ) := by
  unfold widen
  infer_instance

variable (F0 : Measure (ℝ × V3)) [IsProbabilityMeasure F0]

lemma phase_widen (P x : ℝ × V3) (y : ℝ) (N : ℝ × V3) :
    ((P.1 * (x + y • N).1 - ⟪P.2, (x + y • N).2⟫ : ℝ) : ℂ)
      = ((P.1 * x.1 - ⟪P.2, x.2⟫ : ℝ) : ℂ) + (y * mink P N : ℝ) := by
  simp only [Prod.fst_add, Prod.snd_add, Prod.smul_fst, Prod.smul_snd, smul_eq_mul,
    inner_add_right, real_inner_smul_right, mink]
  push_cast; ring

/-- Characteristic function of the widened measure. -/
lemma Fhat_widen (N : ℝ × V3) (ℓ : ℝ) (P : ℝ × V3) :
    Fhat (widen F0 N ℓ) P
      = Fhat F0 P * Complex.exp (-(((ℓ ^ 2 * mink P N ^ 2 / 2 : ℝ)) : ℂ)) := by
  unfold Fhat widen
  rw [integral_map (measurable_widen_map N).aemeasurable
    (by fun_prop : Continuous fun x : ℝ × V3 =>
      Complex.exp (((P.1 * x.1 - ⟪P.2, x.2⟫ : ℝ) : ℂ) * Complex.I)).aestronglyMeasurable]
  have e : ∀ z : (ℝ × V3) × ℝ,
      Complex.exp (((P.1 * (z.1 + z.2 • N).1 - ⟪P.2, (z.1 + z.2 • N).2⟫ : ℝ) : ℂ) * Complex.I)
        = Complex.exp (((P.1 * z.1.1 - ⟪P.2, z.1.2⟫ : ℝ) : ℂ) * Complex.I)
          * Complex.exp (((mink P N : ℝ) : ℂ) * (z.2 : ℂ) * Complex.I) := by
    intro z
    rw [phase_widen, ← Complex.exp_add]
    congr 1; push_cast; ring
  simp_rw [e]
  rw [integral_prod_mul (fun x : ℝ × V3 => Complex.exp (((P.1 * x.1 - ⟪P.2, x.2⟫ : ℝ) : ℂ)
    * Complex.I)) (fun y : ℝ => Complex.exp (((mink P N : ℝ) : ℂ) * (y : ℂ) * Complex.I))]
  congr 1
  have h := charFun_gaussianReal (μ := 0) (v := (gvar ℓ)) (mink P N)
  rw [charFun_apply_real] at h
  rw [h, gvar_coe]
  congr 1
  push_cast
  ring

lemma norm_Fhat_widen (N : ℝ × V3) (ℓ : ℝ) (P : ℝ × V3) :
    ‖Fhat (widen F0 N ℓ) P‖ = ‖Fhat F0 P‖ * Real.exp (-(ℓ ^ 2 * mink P N ^ 2 / 2)) := by
  rw [Fhat_widen, norm_mul, ← Complex.ofReal_neg, Complex.norm_exp_ofReal]

lemma integral_abs_gaussian_le {ℓ : ℝ} (hℓ : 0 < ℓ) :
    ∫ y, |y| ∂(gaussianReal 0 (gvar ℓ)) ≤ ℓ := by
  set G := gaussianReal 0 (gvar ℓ)
  have hsq : Integrable (fun y : ℝ => y ^ 2) G := by
    have := (memLp_id_gaussianReal (μ := 0) (v := (gvar ℓ)) 2).integrable_sq
    simpa using this
  have hm2 : ∫ y, y ^ 2 ∂G = ℓ ^ 2 := by
    have hv := variance_fun_id_gaussianReal (μ := 0) (v := (gvar ℓ))
    have h0 : ∫ x, (fun x : ℝ => x) x ∂(gaussianReal 0 (gvar ℓ)) = 0 :=
      integral_id_gaussianReal (μ := 0) (v := (gvar ℓ))
    rw [variance_of_integral_eq_zero (by fun_prop) h0, gvar_coe] at hv
    exact hv
  have hb : ∀ y : ℝ, |y| ≤ y ^ 2 / (2 * ℓ) + ℓ / 2 := by
    intro y
    rw [div_add_div _ _ (by positivity) (by norm_num), le_div_iff₀ (by positivity)]
    nlinarith [sq_nonneg (|y| - ℓ), sq_abs y]
  calc ∫ y, |y| ∂G ≤ ∫ y, (y ^ 2 / (2 * ℓ) + ℓ / 2) ∂G :=
        integral_mono_of_nonneg (Eventually.of_forall fun y => abs_nonneg y)
          ((hsq.div_const _).add (integrable_const _)) (Eventually.of_forall hb)
    _ = ℓ := by
        rw [integral_add (hsq.div_const _) (integrable_const _), integral_div, hm2,
          integral_const]
        simp only [probReal_univ, smul_eq_mul, one_mul]
        field_simp; ring

/-- Modulus of continuity of the widened measure. -/
lemma Hmod_widen_le (N : ℝ × V3) {ℓ : ℝ} (hℓ : 0 < ℓ) (D : ℝ × V3) :
    Hmod (widen F0 N ℓ) D ≤ Hmod F0 D + ℓ * |mink D N| := by
  set G := gaussianReal 0 (gvar ℓ)
  unfold Hmod widen
  rw [integral_map (measurable_widen_map N).aemeasurable
    (by fun_prop : Continuous fun x : ℝ × V3 =>
      ‖Complex.exp (((D.1 * x.1 - ⟪D.2, x.2⟫ : ℝ) : ℂ) * Complex.I) - 1‖).aestronglyMeasurable]
  have hpt : ∀ z : (ℝ × V3) × ℝ,
      ‖Complex.exp (((D.1 * (z.1 + z.2 • N).1 - ⟪D.2, (z.1 + z.2 • N).2⟫ : ℝ) : ℂ)
        * Complex.I) - 1‖
        ≤ ‖Complex.exp (((D.1 * z.1.1 - ⟪D.2, z.1.2⟫ : ℝ) : ℂ) * Complex.I) - 1‖
          + |mink D N| * |z.2| := by
    intro z
    rw [phase_widen]
    set a : ℝ := D.1 * z.1.1 - ⟪D.2, z.1.2⟫
    set b : ℝ := z.2 * mink D N
    have e : Complex.exp (((a : ℂ) + (b : ℂ)) * Complex.I) - 1
        = Complex.exp ((a : ℂ) * Complex.I) * (Complex.exp (Complex.I * (b : ℂ)) - 1)
          + (Complex.exp ((a : ℂ) * Complex.I) - 1) := by
      rw [mul_sub, ← Complex.exp_add, mul_one]; ring_nf
    rw [e]
    refine (norm_add_le _ _).trans ?_
    rw [norm_mul, Complex.norm_exp_ofReal_mul_I, one_mul, add_comm]
    gcongr
    refine norm_exp_I_mul_ofReal_sub_one_le.trans (le_of_eq ?_)
    simp only [b, Real.norm_eq_abs, abs_mul]; ring
  have i1 : Integrable (fun z : (ℝ × V3) × ℝ =>
      ‖Complex.exp (((D.1 * z.1.1 - ⟪D.2, z.1.2⟫ : ℝ) : ℂ) * Complex.I) - 1‖) (F0.prod G) := by
    refine (integrable_const (2 : ℝ)).mono' (by fun_prop) (Eventually.of_forall fun z => ?_)
    rw [norm_norm]
    refine (norm_sub_le _ _).trans ?_
    rw [Complex.norm_exp_ofReal_mul_I, norm_one]; norm_num
  have hG1 : Integrable (fun y : ℝ => |y|) G := by
    have := memLp_one_iff_integrable.1 (memLp_id_gaussianReal (μ := 0) (v := (gvar ℓ)) 1)
    exact this.abs
  have i2 : Integrable (fun z : (ℝ × V3) × ℝ => |mink D N| * |z.2|) (F0.prod G) :=
    (hG1.comp_snd F0).const_mul _
  refine (integral_mono_of_nonneg (Eventually.of_forall fun z => norm_nonneg _) (i1.add i2)
    (Eventually.of_forall hpt)).trans ?_
  simp only [Pi.add_apply]
  rw [integral_add i1 i2]
  rw [integral_fun_fst (μ := F0) (ν := G)
    (fun x : ℝ × V3 => ‖Complex.exp (((D.1 * x.1 - ⟪D.2, x.2⟫ : ℝ) : ℂ) * Complex.I) - 1‖)]
  rw [integral_const_mul, integral_fun_snd (μ := F0) (ν := G) (fun y : ℝ => |y|)]
  simp only [probReal_univ, one_smul]
  have := integral_abs_gaussian_le hℓ
  have h0 : 0 ≤ |mink D N| := abs_nonneg _
  nlinarith

section Pack

variable (F : Measure (ℝ × V3)) [IsProbabilityMeasure F] (m : ℝ) (n : V3)

/-- **Slater packing.** Finitely many continuous compactly supported orbitals with pairwise disjoint
supports and means ⟨φ_s, A φ_s⟩ ≤ -κ_s ‖φ_s‖² give orthonormal orbitals and a CAR state of charge
equal to their number whose stress mean is at most -Σ κ_s. -/
lemma slater_pack {σ : Type} [Fintype σ] [DecidableEq σ] (φ : σ → V3 → ℂ)
    (hφc : ∀ s, Continuous (φ s) ∧ HasCompactSupport (φ s)) (hφN : ∀ s, 0 < ∫ p, ‖φ s p‖ ^ 2)
    (κs : σ → ℝ) (hφM : ∀ s, (omean F m n (φ s)).re ≤ -κs s * ∫ p, ‖φ s p‖ ^ 2)
    (hdisj : ∀ s t p, s ≠ t → φ s p = 0 ∨ φ t p = 0) :
    ∃ ψ : σ → V3 → ℂ,
      (∀ s, Continuous (ψ s) ∧ HasCompactSupport (ψ s)) ∧
      (∀ s t, ∫ p, conj (ψ s p) * ψ t p = if s = t then 1 else 0) ∧
      ∃ (X : Type) (_ : Fintype X) (_ : DecidableEq X)
        (S : FNE.CAR.CARSystem ((Empty ⊕ σ) ⊕ (Empty ⊕ Empty)) (Matrix X X ℂ))
        (ρ : FNE.CAR.State (Matrix X X ℂ)),
        S.HasCharge ρ (Fintype.card σ) ∧
        (ρ.ω (S.stress (Amat F m n (Sum.elim Empty.elim ψ))
            (Amat F m n (Sum.elim Empty.elim Empty.elim : Empty ⊕ Empty → V3 → ℂ))
            (Bmat F m n (Sum.elim Empty.elim ψ)
              (Sum.elim Empty.elim Empty.elim : Empty ⊕ Empty → V3 → ℂ)))).re
          ≤ -∑ s, κs s := by
  obtain ⟨tt, htt⟩ : ∃ tt : σ → ℝ, tt = fun s => 1 / √(∫ p, ‖φ s p‖ ^ 2) := ⟨_, rfl⟩
  have htt2 : ∀ s, tt s ^ 2 = 1 / ∫ p, ‖φ s p‖ ^ 2 := fun s => by
    rw [htt]; simp only; rw [div_pow, Real.sq_sqrt (hφN s).le, one_pow]
  obtain ⟨ψ, hψ⟩ : ∃ ψ : σ → V3 → ℂ, ψ = fun s p => (tt s : ℂ) * φ s p := ⟨_, rfl⟩
  refine ⟨ψ, ?_, ?_, ?_⟩
  · intro s
    rw [hψ]
    exact ⟨continuous_const.mul (hφc s).1, (hφc s).2.mul_left⟩
  · intro s t
    split_ifs with hst
    · subst hst
      have hpt : ∀ p, conj (ψ s p) * ψ s p = ((‖ψ s p‖ ^ 2 : ℝ) : ℂ) := fun p => by
        rw [Complex.conj_mul']; push_cast; ring
      rw [show (fun p => conj (ψ s p) * ψ s p) = fun p => ((‖ψ s p‖ ^ 2 : ℝ) : ℂ) from
        funext hpt, integral_complex_ofReal]
      have : ∫ p, ‖ψ s p‖ ^ 2 = 1 := by
        rw [hψ]; simp only
        rw [norm_sq_smul_integral, htt2, one_div_mul_cancel (hφN s).ne']
      rw [this]; norm_num
    · have hpt : ∀ p, conj (ψ s p) * ψ t p = 0 := fun p => by
        rw [hψ]; simp only
        rcases hdisj s t p hst with h | h <;> simp [h]
      simp [hpt]
  obtain ⟨X, h1, h2, S, ρ, hq, hmean⟩ := FNE.CAR.CARSystem.spectator_sector
    (Amat F m n (Sum.elim Empty.elim ψ))
    (Amat F m n (Sum.elim Empty.elim Empty.elim : Empty ⊕ Empty → V3 → ℂ))
    (Bmat F m n (Sum.elim Empty.elim ψ) (Sum.elim Empty.elim Empty.elim : Empty ⊕ Empty → V3 → ℂ))
    (by ext i; exact i.elim) (by ext i; exact i.elim) (by ext i; exact i.elim)
  refine ⟨X, h1, h2, S, ρ, by simpa using hq, ?_⟩
  rw [hmean]
  have e0 : (Amat F m n (Sum.elim Empty.elim ψ)).toBlocks₁₁.trace = 0 :=
    Matrix.trace_eq_zero_of_isEmpty _
  have e1 : ((FNE.CAR.CARSystem.Sblock (Amat F m n (Sum.elim Empty.elim ψ)).toBlocks₁₁
      (Amat F m n (Sum.elim Empty.elim ψ)).toBlocks₁₁
      (Bmat F m n (Sum.elim Empty.elim ψ)
        (Sum.elim Empty.elim Empty.elim : Empty ⊕ Empty → V3 → ℂ)).toBlocks₁₁)⁻).trace = 0 :=
    Matrix.trace_eq_zero_of_isEmpty _
  have e2 : ∑ s : σ, Amat F m n (Sum.elim Empty.elim ψ) (.inr s) (.inr s)
      = ∑ s, omean F m n (ψ s) := by
    simp [Amat, omean]
  have e3 : ∑ s : Empty, Amat F m n (Sum.elim Empty.elim Empty.elim : Empty ⊕ Empty → V3 → ℂ)
      (.inr s) (.inr s) = 0 := Fintype.sum_empty _
  rw [e0, e1, e2, e3, zero_sub, neg_zero, zero_add, add_zero, Complex.re_sum,
    ← Finset.sum_neg_distrib]
  refine Finset.sum_le_sum fun s _ => ?_
  have : ψ s = fun p => (tt s : ℂ) * φ s p := by rw [hψ]
  rw [this, omean_smul, Complex.re_ofReal_mul, htt2]
  calc 1 / (∫ p, ‖φ s p‖ ^ 2) * (omean F m n (φ s)).re
      ≤ 1 / (∫ p, ‖φ s p‖ ^ 2) * (-κs s * ∫ p, ‖φ s p‖ ^ 2) :=
        mul_le_mul_of_nonneg_left (hφM s) (by have := hφN s; positivity)
    _ = -κs s := by have := (hφN s).ne'; field_simp

end Pack

section RateNum

lemma num_rate_det {E C Lp Lm Y κ G ℓ : ℝ} (hE : 0 < E) (hC : 0 < C) (hLp1 : E / 4 ≤ Lp)
    (hLp2 : Lp ≤ 2 * E) (hLm1 : E / 4 ≤ Lm) (hLm2 : Lm ≤ 2 * E)
    (hdiff : (Lp - Lm) ^ 2 = 4 * Y ^ 2 * κ ^ 2) (hY : E ^ 2 ≤ 16 * Y ^ 2)
    (hG : 1 - 4 * ℓ ^ 2 * Y ^ 2 ≤ G ^ 2) (hℓ : 32 * E ^ 2 * ℓ ^ 2 ≤ κ ^ 2) :
    2 * Lp ^ 2 / (E * C) * (2 * Lp ^ 2 / (E * C) * (2 * Lm ^ 2 / (E * C))
      - (Lp + Lm) ^ 2 * (Lp / E * (Lm / E)) / C ^ 2 * G ^ 2) ≤ -(E ^ 3 * κ ^ 2 / (1024 * C ^ 3)) := by
  have hLp0 : 0 < Lp := by linarith
  have hLm0 : 0 < Lm := by linarith
  obtain ⟨Q, hQ⟩ : ∃ Q, Q = 4 * Lp * Lm - (Lp + Lm) ^ 2 * G ^ 2 := ⟨_, rfl⟩
  have hQb : Q ≤ -(2 * Y ^ 2 * κ ^ 2) := by
    have hs : (Lp + Lm) ^ 2 ≤ 16 * E ^ 2 := by nlinarith
    have h1 : (Lp + Lm) ^ 2 * (1 - G ^ 2) ≤ 16 * E ^ 2 * (4 * ℓ ^ 2 * Y ^ 2) := by
      have : 1 - G ^ 2 ≤ 4 * ℓ ^ 2 * Y ^ 2 := by linarith
      have h0 : 0 ≤ (Lp + Lm) ^ 2 := sq_nonneg _
      calc (Lp + Lm) ^ 2 * (1 - G ^ 2) ≤ (Lp + Lm) ^ 2 * (4 * ℓ ^ 2 * Y ^ 2) :=
            mul_le_mul_of_nonneg_left this h0
        _ ≤ 16 * E ^ 2 * (4 * ℓ ^ 2 * Y ^ 2) :=
            mul_le_mul_of_nonneg_right hs (by positivity)
    have h2 : 16 * E ^ 2 * (4 * ℓ ^ 2 * Y ^ 2) ≤ 2 * κ ^ 2 * Y ^ 2 := by
      have := mul_le_mul_of_nonneg_right hℓ (by positivity : (0 : ℝ) ≤ 2 * Y ^ 2)
      nlinarith
    have e : Q = -(Lp - Lm) ^ 2 + (Lp + Lm) ^ 2 * (1 - G ^ 2) := by rw [hQ]; ring
    rw [e, hdiff]; linarith
  have e : 2 * Lp ^ 2 / (E * C) * (2 * Lp ^ 2 / (E * C) * (2 * Lm ^ 2 / (E * C))
      - (Lp + Lm) ^ 2 * (Lp / E * (Lm / E)) / C ^ 2 * G ^ 2) = 2 * Lp ^ 3 * Lm * Q / (E ^ 3 * C ^ 3) := by
    rw [hQ]; field_simp; ring
  rw [e]
  have hP : E ^ 6 / 4096 ≤ Lp ^ 3 * Lm * Y ^ 2 := by
    have h1 : (E / 4) ^ 3 ≤ Lp ^ 3 := pow_le_pow_left₀ (by positivity) hLp1 3
    have h2 : (E / 4) ^ 3 * (E / 4) ≤ Lp ^ 3 * Lm :=
      mul_le_mul h1 hLm1 (by positivity) (by positivity)
    have h3 : (E / 4) ^ 3 * (E / 4) * (E ^ 2 / 16) ≤ Lp ^ 3 * Lm * Y ^ 2 :=
      mul_le_mul h2 (by linarith) (by positivity) (by positivity)
    calc E ^ 6 / 4096 = (E / 4) ^ 3 * (E / 4) * (E ^ 2 / 16) := by ring
      _ ≤ _ := h3
  have hnum : 2 * Lp ^ 3 * Lm * Q ≤ -(E ^ 6 * κ ^ 2 / 1024) := by
    have h0 : 0 ≤ 2 * Lp ^ 3 * Lm := by positivity
    have h1 : 2 * Lp ^ 3 * Lm * Q ≤ 2 * Lp ^ 3 * Lm * (-(2 * Y ^ 2 * κ ^ 2)) :=
      mul_le_mul_of_nonneg_left hQb h0
    have h2 : E ^ 6 / 4096 * κ ^ 2 ≤ Lp ^ 3 * Lm * Y ^ 2 * κ ^ 2 :=
      mul_le_mul_of_nonneg_right hP (sq_nonneg κ)
    nlinarith
  have hD : 0 < E ^ 3 * C ^ 3 := by positivity
  calc 2 * Lp ^ 3 * Lm * Q / (E ^ 3 * C ^ 3) ≤ -(E ^ 6 * κ ^ 2 / 1024) / (E ^ 3 * C ^ 3) :=
        div_le_div_of_nonneg_right hnum hD.le
    _ = -(E ^ 3 * κ ^ 2 / (1024 * C ^ 3)) := by field_simp

lemma num_rate_eps {E C δ κ η nb a : ℝ} (hE : 0 < E) (hC : 0 < C) (hδ : 0 ≤ δ)
    (hnb0 : 0 ≤ nb) (hnb : nb ≤ 8 * E / C) (ha0 : 0 ≤ a) (ha : a ≤ 8 * E / C)
    (hη0 : 0 ≤ η) (hη : η ≤ κ ^ 2 / 8388608) (hEδ : 142606336 * δ ≤ E * κ ^ 2) :
    (136 * δ + 8 * E * η) / C * (nb + a) ^ 2 ≤ E ^ 3 * κ ^ 2 / (1024 * C ^ 3) / 2 := by
  have hs : nb + a ≤ 16 * E / C := by
    calc nb + a ≤ 8 * E / C + 8 * E / C := add_le_add hnb ha
      _ = 16 * E / C := by ring
  have hs2 : (nb + a) ^ 2 ≤ (16 * E / C) ^ 2 := pow_le_pow_left₀ (by positivity) hs 2
  have hnum : (136 * δ + 8 * E * η) * (256 * E ^ 2) ≤ E ^ 3 * κ ^ 2 / 2048 := by
    have h1 : 8 * E * η ≤ 8 * E * (κ ^ 2 / 8388608) := mul_le_mul_of_nonneg_left hη (by positivity)
    have h2 : (136 * δ + 8 * E * η) ≤ E * κ ^ 2 / 524288 := by nlinarith
    calc (136 * δ + 8 * E * η) * (256 * E ^ 2) ≤ E * κ ^ 2 / 524288 * (256 * E ^ 2) :=
          mul_le_mul_of_nonneg_right h2 (by positivity)
      _ = E ^ 3 * κ ^ 2 / 2048 := by ring
  calc (136 * δ + 8 * E * η) / C * (nb + a) ^ 2
      ≤ (136 * δ + 8 * E * η) / C * (16 * E / C) ^ 2 :=
        mul_le_mul_of_nonneg_left hs2 (by positivity)
    _ = (136 * δ + 8 * E * η) * (256 * E ^ 2) / C ^ 3 := by field_simp; ring
    _ ≤ E ^ 3 * κ ^ 2 / 2048 / C ^ 3 := div_le_div_of_nonneg_right hnum (by positivity)
    _ = E ^ 3 * κ ^ 2 / (1024 * C ^ 3) / 2 := by field_simp; ring

end RateNum

section RateFinal

variable (F : Measure (ℝ × V3)) [IsProbabilityMeasure F] (m : ℝ) (n : V3)

/-- One oblique pair at positive width, plain variables: deficit per unit norm ∝ E. -/
lemma final_rate (hm : 0 < m) (hn1 : ‖n‖ ≤ 1) (cp cm : V3) {E Lp Lm Y κ ℓ δ η r : ℝ}
    (hEp : En m cp = E) (hEm : En m cm = E) (hLpd : lam m n cp = Lp) (hLmd : lam m n cm = Lm)
    (hE : 0 < E) (hLp1 : E / 4 ≤ Lp) (hLp2 : Lp ≤ 2 * E) (hLm1 : E / 4 ≤ Lm) (hLm2 : Lm ≤ 2 * E)
    (hdiff : (Lp - Lm) ^ 2 = 4 * Y ^ 2 * κ ^ 2) (hY : E ^ 2 ≤ 16 * Y ^ 2)
    (hG : 1 - 4 * ℓ ^ 2 * Y ^ 2 ≤ ‖Fhat F (P4 m cp - P4 m cm)‖ ^ 2)
    (hℓ : 32 * E ^ 2 * ℓ ^ 2 ≤ κ ^ 2) (hκ : 0 < κ ^ 2) (hδ : 0 < δ)
    (hrH : ∀ D : ℝ × V3, ‖D‖ < r → Hmod F D < η) (hη : η ≤ κ ^ 2 / 8388608) (hδr : 2 * δ < r)
    (hEδ : 142606336 * δ ≤ E * κ ^ 2) (hsep : 2 * δ ≤ ‖cp - cm‖) :
    ∃ v : Fin 2 → ℂ, 0 < ∫ p, ‖orb δ ![cp, cm] v p‖ ^ 2 ∧
      (omean F m n (orb δ ![cp, cm] v)).re
        ≤ -((∫ p, tent δ p) * (∫ p, tent δ p) / (∫ p, tent δ p ^ 2)
            * (κ ^ 2 / (262144 * (2 * (2 * π) ^ 3))) * E) * ∫ p, ‖orb δ ![cp, cm] v p‖ ^ 2 := by
  obtain ⟨C, hC⟩ : ∃ C : ℝ, C = 2 * (2 * π) ^ 3 := ⟨_, rfl⟩
  have hCp : 0 < C := by rw [hC]; positivity
  obtain ⟨I, hI⟩ : ∃ I : ℝ, I = ∫ p, tent δ p := ⟨_, rfl⟩
  obtain ⟨J, hJ⟩ : ∃ J : ℝ, J = ∫ p, tent δ p ^ 2 := ⟨_, rfl⟩
  have hIp : 0 < I := hI ▸ integral_tent_pos hδ
  have hJp : 0 < J := hJ ▸ integral_tent_sq_pos hδ
  rw [← hC, ← hI, ← hJ]
  have hLp0 : 0 < Lp := by linarith
  have hLm0 : 0 < Lm := by linarith
  have h11 : Aker F m n cp cp = ((2 * Lp ^ 2 / (E * C) : ℝ) : ℂ) := by
    rw [Aker_self F m n hm hn1 cp, hLpd, hEp, ← hC]
  have h22 : Aker F m n cm cm = ((2 * Lm ^ 2 / (E * C) : ℝ) : ℂ) := by
    rw [Aker_self F m n hm hn1 cm, hLmd, hEm, ← hC]
  have h21 : Aker F m n cm cp = conj (Aker F m n cp cm) := Aker_swap F m n cp cm
  obtain ⟨G, hGd⟩ : ∃ G, ‖Fhat F (P4 m cp - P4 m cm)‖ = G := ⟨_, rfl⟩
  rw [hGd] at hG
  have hG0 : 0 ≤ G := hGd ▸ norm_nonneg _
  have hG1 : G ≤ 1 := hGd ▸ norm_Fhat_le F _
  have hnb : Complex.normSq (Aker F m n cp cm)
      = (Lp + Lm) ^ 2 * (Lp / E * (Lm / E)) / C ^ 2 * G ^ 2 := by
    rw [Complex.normSq_eq_norm_sq, norm_Aker_sq F m n hm hn1, hGd, ← hC]
    simp only [xr, hLpd, hLmd, hEp, hEm]
  have hnb2 : Complex.normSq (Aker F m n cp cm) ≤ 64 * E ^ 2 / C ^ 2 := by
    rw [hnb]
    have hG2 : G ^ 2 ≤ 1 := pow_le_one₀ hG0 hG1
    have hs : (Lp + Lm) ^ 2 ≤ 16 * E ^ 2 := by nlinarith
    have hx : Lp / E * (Lm / E) ≤ 4 := by
      rw [div_mul_div_comm, div_le_iff₀ (by positivity)]; nlinarith
    have hx0 : 0 ≤ Lp / E * (Lm / E) := by positivity
    calc (Lp + Lm) ^ 2 * (Lp / E * (Lm / E)) / C ^ 2 * G ^ 2
        ≤ (16 * E ^ 2) * 4 / C ^ 2 * 1 := by
          gcongr
      _ = 64 * E ^ 2 / C ^ 2 := by ring
  have hnbn : ‖Aker F m n cp cm‖ ≤ 8 * E / C := by
    have h1 : ‖Aker F m n cp cm‖ ^ 2 ≤ (8 * E / C) ^ 2 := by
      rw [← Complex.normSq_eq_norm_sq]; convert hnb2 using 1; ring
    exact (pow_le_pow_iff_left₀ (norm_nonneg _) (by positivity) two_ne_zero).1 h1
  have ha8 : 2 * Lp ^ 2 / (E * C) ≤ 8 * E / C := by
    rw [div_le_div_iff₀ (by positivity) hCp]
    have : Lp ^ 2 ≤ 4 * E ^ 2 := by nlinarith
    nlinarith [mul_le_mul_of_nonneg_right this hCp.le]
  have ha : 0 < 2 * Lp ^ 2 / (E * C) := by positivity
  -- box error
  have hctr : ∀ i : Fin 2, xr m n (![cp, cm] i) = lam m n (![cp, cm] i) / E ∧
      En m (![cp, cm] i) = E ∧ E / 4 ≤ lam m n (![cp, cm] i) ∧ lam m n (![cp, cm] i) ≤ 2 * E := by
    intro i; fin_cases i
    · show xr m n cp = lam m n cp / E ∧ En m cp = E ∧ E / 4 ≤ lam m n cp ∧ lam m n cp ≤ 2 * E
      rw [hLpd]; exact ⟨by unfold xr; rw [hLpd, hEp], hEp, hLp1, hLp2⟩
    · show xr m n cm = lam m n cm / E ∧ En m cm = E ∧ E / 4 ≤ lam m n cm ∧ lam m n cm ≤ 2 * E
      rw [hLmd]; exact ⟨by unfold xr; rw [hLmd, hEm], hEm, hLm1, hLm2⟩
  have hb : ∀ i j p q, ‖p - ![cp, cm] i‖ < δ → ‖q - ![cp, cm] j‖ < δ →
      ‖Aker F m n p q - Aker F m n (![cp, cm] i) (![cp, cm] j)‖
        ≤ (136 * δ + 8 * E * η) / C := by
    intro i j p q hp hq
    obtain ⟨hxi, hEi, hLi1, hLi2⟩ := hctr i
    obtain ⟨hxj, hEj, hLj1, hLj2⟩ := hctr j
    have hβi : (1 / 4 : ℝ) ≤ xr m n (![cp, cm] i) := by
      rw [hxi, le_div_iff₀ hE]; linarith
    have hβj : (1 / 4 : ℝ) ≤ xr m n (![cp, cm] j) := by
      rw [hxj, le_div_iff₀ hE]; linarith
    have h := Aker_pert F hm hn1 (by norm_num : (0 : ℝ) < 1 / 4) p q _ _ hp.le hq.le hβi hβj
    have hD := norm_P4_diff_le (m := m) p q (![cp, cm] i) (![cp, cm] j) hp.le hq.le
    have hH : Hmod F ((P4 m p - P4 m q) - (P4 m (![cp, cm] i) - P4 m (![cp, cm] j))) < η :=
      hrH _ (by linarith)
    have hH0 : 0 ≤ Hmod F ((P4 m p - P4 m q) - (P4 m (![cp, cm] i) - P4 m (![cp, cm] j))) :=
      integral_nonneg fun _ => norm_nonneg _
    rw [hEi, hEj, ← hC] at h
    refine h.trans (div_le_div_of_nonneg_right ?_ hCp.le)
    exact num_box hδ.le hE (by linarith) hLi2 (by linarith) hLj2 hH0 hH.le
  have hη0 : 0 ≤ η := by
    have := hrH 0 (by have := hδr; rw [norm_zero]; linarith)
    rw [Hmod_zero] at this; exact this.le
  refine two_centre_orb F m n hm hδ cp cm h11 h22 rfl h21 ha
    (X := E ^ 3 * κ ^ 2 / (1024 * C ^ 3)) (ε := (136 * δ + 8 * E * η) / C) ?_ hb hsep ?_
    (by positivity) _ ?_
  · rw [hnb]; exact num_rate_det hE hCp hLp1 hLp2 hLm1 hLm2 hdiff hY hG hℓ
  · exact num_rate_eps hE hCp hδ.le (norm_nonneg _) hnbn ha.le ha8 hη0 hη hEδ
  · have hM0 : 0 ≤ I * I / J * (κ ^ 2 / (262144 * C)) * E := by positivity
    simp only [← hI, ← hJ]
    rw [abs_of_nonneg hM0]
    have ha2 : (2 * Lp ^ 2 / (E * C)) ^ 2 ≤ 64 * E ^ 2 / C ^ 2 := by
      have := pow_le_pow_left₀ ha.le ha8 2
      calc _ ≤ (8 * E / C) ^ 2 := this
        _ = _ := by ring
    have hN : Complex.normSq (Aker F m n cp cm) + (2 * Lp ^ 2 / (E * C)) ^ 2 ≤ 128 * E ^ 2 / C ^ 2 := by
      have : 64 * E ^ 2 / C ^ 2 + 64 * E ^ 2 / C ^ 2 = 128 * E ^ 2 / C ^ 2 := by ring
      linarith
    calc I * I / J * (κ ^ 2 / (262144 * C)) * E
          * ((Complex.normSq (Aker F m n cp cm) + (2 * Lp ^ 2 / (E * C)) ^ 2) * J)
        ≤ I * I / J * (κ ^ 2 / (262144 * C)) * E * (128 * E ^ 2 / C ^ 2 * J) :=
          mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_right hN hJp.le) hM0
      _ = I * I * (E ^ 3 * κ ^ 2 / (1024 * C ^ 3) / 2) := by field_simp; ring

end RateFinal

section RateGeo

/-- Lattice centre a z + b w + Y ν. -/
def cR (z w ν : V3) (a b Y : ℝ) : V3 := a • z + b • w + Y • ν

variable {z w ν : V3} (hz : ‖z‖ = 1) (hw : ‖w‖ = 1) (hν : ‖ν‖ = 1) (hzw : ⟪z, w⟫ = 0)
  (hzν : ⟪z, ν⟫ = 0) (hwν : ⟪w, ν⟫ = 0)
include hz hw hν hzw hzν hwν

lemma norm_sq_cR (a b Y : ℝ) : ‖cR z w ν a b Y‖ ^ 2 = a ^ 2 + b ^ 2 + Y ^ 2 := by
  have hzz : ⟪z, z⟫ = 1 := by rw [real_inner_self_eq_norm_sq, hz]; norm_num
  have hww : ⟪w, w⟫ = 1 := by rw [real_inner_self_eq_norm_sq, hw]; norm_num
  have hνν : ⟪ν, ν⟫ = 1 := by rw [real_inner_self_eq_norm_sq, hν]; norm_num
  have hwz : ⟪w, z⟫ = 0 := by rw [real_inner_comm]; exact hzw
  have hνz : ⟪ν, z⟫ = 0 := by rw [real_inner_comm]; exact hzν
  have hνw : ⟪ν, w⟫ = 0 := by rw [real_inner_comm]; exact hwν
  rw [← real_inner_self_eq_norm_sq]
  unfold cR
  simp only [inner_add_left, inner_add_right, real_inner_smul_left, real_inner_smul_right,
    hzz, hww, hνν, hzw, hzν, hwν, hwz, hνz, hνw]
  ring

lemma norm_sq_bw (b Y : ℝ) : ‖b • w + Y • ν‖ ^ 2 = b ^ 2 + Y ^ 2 := by
  have h := norm_sq_cR hz hw hν hzw hzν hwν 0 b Y
  unfold cR at h; rw [zero_smul, zero_add] at h; rw [h]; ring

lemma inner_cR (a b Y : ℝ) :
    ⟪z, cR z w ν a b Y⟫ = a ∧ ⟪w, cR z w ν a b Y⟫ = b ∧ ⟪ν, cR z w ν a b Y⟫ = Y := by
  have hzz : ⟪z, z⟫ = 1 := by rw [real_inner_self_eq_norm_sq, hz]; norm_num
  have hww : ⟪w, w⟫ = 1 := by rw [real_inner_self_eq_norm_sq, hw]; norm_num
  have hνν : ⟪ν, ν⟫ = 1 := by rw [real_inner_self_eq_norm_sq, hν]; norm_num
  have hwz : ⟪w, z⟫ = 0 := by rw [real_inner_comm]; exact hzw
  have hνz : ⟪ν, z⟫ = 0 := by rw [real_inner_comm]; exact hzν
  have hνw : ⟪ν, w⟫ = 0 := by rw [real_inner_comm]; exact hwν
  unfold cR
  simp only [inner_add_right, real_inner_smul_right, hzz, hww, hνν, hzw, hzν, hwν, hwz, hνz, hνw]
  refine ⟨by ring, by ring, by ring⟩

/-- Distinct lattice orbitals have centres at least 1 apart along z, w or ν. -/
lemma sep_cR {T : ℝ} (hT : 1 ≤ T) {i j k i' j' k' : ℕ} (h : (i, j, k) ≠ (i', j', k'))
    (e e' : Fin 2) : ∃ u : V3, ‖u‖ = 1 ∧
      1 ≤ |⟪u, cR z w ν (2 * T + i) j ((![T + k, -(T + k)] : Fin 2 → ℝ) e)
        - cR z w ν (2 * T + i') j' ((![T + k', -(T + k')] : Fin 2 → ℝ) e')⟫| := by
  have hk0 : (0 : ℝ) ≤ k := Nat.cast_nonneg k
  have hk0' : (0 : ℝ) ≤ k' := Nat.cast_nonneg k'
  have key : ∀ (Y1 Y1' : ℝ), (Y1 = T + k ∧ Y1' = T + k' ∨ Y1 = -(T + k) ∧ Y1' = -(T + k')) →
      ∃ u : V3, ‖u‖ = 1 ∧ 1 ≤ |⟪u, cR z w ν (2 * T + i) j Y1 - cR z w ν (2 * T + i') j' Y1'⟫| := by
    intro Y1 Y1' hY
    by_cases hi : i = i'
    · by_cases hj : j = j'
      · have hk : k ≠ k' := fun hk => h (by rw [hi, hj, hk])
        refine ⟨ν, hν, ?_⟩
        rw [inner_sub_right, (inner_cR hz hw hν hzw hzν hwν _ _ _).2.2,
          (inner_cR hz hw hν hzw hzν hwν _ _ _).2.2]
        have := nat_sep hk
        rcases hY with ⟨h1, h2⟩ | ⟨h1, h2⟩
        · rw [h1, h2, show T + (k : ℝ) - (T + k') = k - k' by ring]; exact this
        · rw [h1, h2, show -(T + (k : ℝ)) - -(T + k') = -(k - k') by ring, abs_neg]; exact this
      · refine ⟨w, hw, ?_⟩
        rw [inner_sub_right, (inner_cR hz hw hν hzw hzν hwν _ _ _).2.1,
          (inner_cR hz hw hν hzw hzν hwν _ _ _).2.1]
        exact nat_sep hj
    · refine ⟨z, hz, ?_⟩
      rw [inner_sub_right, (inner_cR hz hw hν hzw hzν hwν _ _ _).1,
        (inner_cR hz hw hν hzw hzν hwν _ _ _).1, show 2 * T + (i : ℝ) - (2 * T + i') = i - i' by ring]
      exact nat_sep hi
  have cross : ∀ (Y1 Y1' : ℝ), (Y1 = T + k ∧ Y1' = -(T + k') ∨ Y1 = -(T + k) ∧ Y1' = T + k') →
      ∃ u : V3, ‖u‖ = 1 ∧ 1 ≤ |⟪u, cR z w ν (2 * T + i) j Y1 - cR z w ν (2 * T + i') j' Y1'⟫| := by
    intro Y1 Y1' hY
    refine ⟨ν, hν, ?_⟩
    rw [inner_sub_right, (inner_cR hz hw hν hzw hzν hwν _ _ _).2.2,
      (inner_cR hz hw hν hzw hzν hwν _ _ _).2.2]
    rcases hY with ⟨h1, h2⟩ | ⟨h1, h2⟩
    · rw [h1, h2, abs_of_nonneg (by linarith)]; linarith
    · rw [h1, h2, abs_of_nonpos (by linarith)]; linarith
  fin_cases e <;> fin_cases e'
  · exact key _ _ (Or.inl ⟨rfl, rfl⟩)
  · exact cross _ _ (Or.inl ⟨rfl, rfl⟩)
  · exact cross _ _ (Or.inr ⟨rfl, rfl⟩)
  · exact key _ _ (Or.inr ⟨rfl, rfl⟩)

omit hz hw hν hzw hzν hwν in
lemma cR_sub (a b Y : ℝ) : cR z w ν a b Y - cR z w ν a b (-Y) = (2 * Y) • ν := by
  unfold cR; module

variable (F0 : Measure (ℝ × V3)) [IsProbabilityMeasure F0] (m : ℝ)

/-- **One oblique pair at positive normal width.** Centres a z + b w ± Y ν with
a ∈ [2T, 3T], b ∈ [0, T], Y ∈ [T, 2T]; deficit per unit norm at least a fixed multiple of T. -/
lemma pair_rate (hm : 0 < m) {n : V3} (hn : ‖n‖ = 1) (hnz : ⟪n, z⟫ = 0) (c : ℝ)
    (hF0 : ∀ᵐ x ∂F0, ⟪ν, x.2⟫ = c) {ℓ T a b Y δ η r : ℝ}
    (ha1 : 2 * T ≤ a) (ha2 : a ≤ 3 * T) (hb1 : 0 ≤ b) (hb2 : b ≤ T) (hY1 : T ≤ Y) (hY2 : Y ≤ 2 * T)
    (hmT : m ≤ T) (hℓ : 480 * T ^ 2 * ℓ ^ 2 ≤ ⟪n, ν⟫ ^ 2) (hκ : 0 < ⟪n, ν⟫ ^ 2) (hδ : 0 < δ)
    (hrH : ∀ D : ℝ × V3, ‖D‖ < r → Hmod (widen F0 (0, ν) ℓ) D < η)
    (hη : η ≤ ⟪n, ν⟫ ^ 2 / 8388608) (hδr : 2 * δ < r)
    (hδT : 142606336 * δ ≤ 2 * T * ⟪n, ν⟫ ^ 2) (hδT' : δ ≤ T) :
    ∃ v : Fin 2 → ℂ,
      0 < ∫ p, ‖orb δ ![cR z w ν a b Y, cR z w ν a b (-Y)] v p‖ ^ 2 ∧
      (omean (widen F0 (0, ν) ℓ) m n (orb δ ![cR z w ν a b Y, cR z w ν a b (-Y)] v)).re
        ≤ -((∫ p, tent δ p) * (∫ p, tent δ p) / (∫ p, tent δ p ^ 2)
            * (⟪n, ν⟫ ^ 2 / (262144 * (2 * (2 * π) ^ 3))) * (2 * T))
          * ∫ p, ‖orb δ ![cR z w ν a b Y, cR z w ν a b (-Y)] v p‖ ^ 2 := by
  have hT : 0 < T := lt_of_lt_of_le hm hmT
  set κ := ⟪n, ν⟫ with hκd
  clear_value κ
  obtain ⟨E, hEd⟩ : ∃ E, E = √(m ^ 2 + (a ^ 2 + b ^ 2 + Y ^ 2)) := ⟨_, rfl⟩
  have hE2 : E ^ 2 = m ^ 2 + (a ^ 2 + b ^ 2 + Y ^ 2) := by rw [hEd, Real.sq_sqrt (by positivity)]
  have hE0 : 0 ≤ E := by rw [hEd]; exact Real.sqrt_nonneg _
  have hEp : En m (cR z w ν a b Y) = E := by
    unfold En; rw [norm_sq_cR hz hw hν hzw hzν hwν, hEd]
  have hEm : En m (cR z w ν a b (-Y)) = E := by
    unfold En; rw [norm_sq_cR hz hw hν hzw hzν hwν, hEd, neg_sq]
  have hE2T : 2 * T ≤ E := by nlinarith
  have hE : 0 < E := by linarith
  -- inner products with n
  have hin : ∀ Y' : ℝ, ⟪n, cR z w ν a b Y'⟫ = ⟪n, b • w + Y' • ν⟫ := by
    intro Y'; unfold cR
    rw [add_assoc, inner_add_right, real_inner_smul_right, hnz, mul_zero, zero_add]
  have hin2 : ∀ Y' : ℝ, Y' ^ 2 = Y ^ 2 → ⟪n, cR z w ν a b Y'⟫ ^ 2 ≤ 9 * E ^ 2 / 16 := by
    intro Y' hY'
    rw [hin]
    have h1 := abs_real_inner_le_norm n (b • w + Y' • ν)
    rw [hn, one_mul] at h1
    have h2 : ⟪n, b • w + Y' • ν⟫ ^ 2 ≤ ‖b • w + Y' • ν‖ ^ 2 := by
      rw [← sq_abs]; exact pow_le_pow_left₀ (abs_nonneg _) h1 2
    rw [norm_sq_bw hz hw hν hzw hzν hwν, hY'] at h2
    have hb3 : b ^ 2 ≤ T ^ 2 := by nlinarith
    have hY3 : Y ^ 2 ≤ 4 * T ^ 2 := by nlinarith
    have ha3 : 4 * T ^ 2 ≤ a ^ 2 := by nlinarith
    nlinarith [sq_nonneg m]
  have hlam : ∀ Y' : ℝ, Y' ^ 2 = Y ^ 2 →
      E / 4 ≤ lam m n (cR z w ν a b Y') ∧ lam m n (cR z w ν a b Y') ≤ 2 * E := by
    intro Y' hY'
    have h := hin2 Y' hY'
    have hEY : En m (cR z w ν a b Y') = E := by
      unfold En; rw [norm_sq_cR hz hw hν hzw hzν hwν, hEd, hY']
    unfold lam; rw [hEY]
    constructor
    · by_contra hc; push Not at hc; nlinarith
    · by_contra hc; push Not at hc; nlinarith
  obtain ⟨hLp1, hLp2⟩ := hlam Y rfl
  obtain ⟨hLm1, hLm2⟩ := hlam (-Y) (neg_sq Y)
  have hdiff : (lam m n (cR z w ν a b Y) - lam m n (cR z w ν a b (-Y))) ^ 2
      = 4 * Y ^ 2 * κ ^ 2 := by
    unfold lam
    rw [hEp, hEm, hin, hin]
    simp only [inner_add_right, real_inner_smul_right]
    rw [← hκd]; ring
  have fm : m ^ 2 ≤ T ^ 2 := pow_le_pow_left₀ hm.le hmT 2
  have fa : a ^ 2 ≤ 9 * T ^ 2 :=
    (pow_le_pow_left₀ (by linarith) ha2 2).trans (le_of_eq (by ring))
  have fb : b ^ 2 ≤ T ^ 2 := pow_le_pow_left₀ hb1 hb2 2
  have fY : T ^ 2 ≤ Y ^ 2 := pow_le_pow_left₀ hT.le hY1 2
  have fY2 : Y ^ 2 ≤ 4 * T ^ 2 :=
    (pow_le_pow_left₀ (by linarith) hY2 2).trans (le_of_eq (by ring))
  have hYE : E ^ 2 ≤ 16 * Y ^ 2 := by rw [hE2]; linarith
  have hE15 : E ^ 2 ≤ 15 * T ^ 2 := by rw [hE2]; linarith
  have hℓE : 32 * E ^ 2 * ℓ ^ 2 ≤ κ ^ 2 := by
    have := mul_le_mul_of_nonneg_right hE15 (sq_nonneg ℓ)
    linarith
  have hEδ : 142606336 * δ ≤ E * κ ^ 2 := by
    have := mul_le_mul_of_nonneg_right hE2T hκ.le
    linarith
  have hsep : 2 * δ ≤ ‖cR z w ν a b Y - cR z w ν a b (-Y)‖ := by
    rw [cR_sub, norm_smul, hν, mul_one, Real.norm_eq_abs, abs_of_pos (by linarith)]
    linarith
  have hG : 1 - 4 * ℓ ^ 2 * Y ^ 2
      ≤ ‖Fhat (widen F0 (0, ν) ℓ) (P4 m (cR z w ν a b Y) - P4 m (cR z w ν a b (-Y)))‖ ^ 2 := by
    have hP : P4 m (cR z w ν a b Y) - P4 m (cR z w ν a b (-Y)) = (0, (2 * Y) • ν) := by
      simp only [P4, Prod.mk_sub_mk, hEp, hEm, sub_self, cR_sub]
    rw [hP, norm_Fhat_widen, norm_Fhat_plane F0 ν c (2 * Y) hF0, one_mul]
    have hmk : mink ((0 : ℝ), (2 * Y) • ν) ((0 : ℝ), ν) = -(2 * Y) := by
      unfold mink
      simp only [mul_zero, zero_sub, real_inner_smul_left]
      rw [real_inner_self_eq_norm_sq, hν]; ring
    rw [hmk, show ∀ x : ℝ, Real.exp x ^ 2 = Real.exp (x + x) from
      fun x => by rw [sq, Real.exp_add]]
    have e : -(ℓ ^ 2 * (-(2 * Y)) ^ 2 / 2) + -(ℓ ^ 2 * (-(2 * Y)) ^ 2 / 2)
        = -(4 * ℓ ^ 2 * Y ^ 2) := by ring
    rw [e]
    have := Real.add_one_le_exp (-(4 * ℓ ^ 2 * Y ^ 2))
    linarith
  obtain ⟨v, hv1, hv2⟩ := final_rate (widen F0 (0, ν) ℓ) m n hm hn.le _ _ hEp hEm rfl rfl hE
    hLp1 hLp2 hLm1 hLm2 hdiff hYE hG hℓE hκ hδ hrH hη hδr hEδ hsep
  refine ⟨v, hv1, hv2.trans ?_⟩
  have hK : 0 ≤ (∫ p, tent δ p) * (∫ p, tent δ p) / (∫ p, tent δ p ^ 2)
      * (κ ^ 2 / (262144 * (2 * (2 * π) ^ 3))) := by
    have := integral_tent_pos hδ; have := integral_tent_sq_pos hδ; positivity
  have h1 := mul_le_mul_of_nonneg_left hE2T hK
  exact mul_le_mul_of_nonneg_right (by linarith) hv1.le

end RateGeo

section RateMain

variable (F0 : Measure (ℝ × V3)) [IsProbabilityMeasure F0] (m : ℝ)

/-- **Paper II (2.5) Theorem 2, rates table, timelike plane with oblique null direction: the
lower bound D ≳ ℓ⁻⁴.** Let F₀ be any probability measure carried by the timelike plane
⟪ν, x⟫ = c, and k = (1, n) a null direction with ⟪n, ν⟫ ≠ 0. Widen F₀ by an independent centred
Gaussian of standard deviation ℓ along the spatial normal (0, ν). Then there are K > 0 and ℓ₀ > 0
such that for every 0 < ℓ ≤ ℓ₀ there is a CAR state, built from finitely many orthonormal
continuous compactly supported orbitals, whose stress mean is ≤ -K/ℓ⁴. (The matching upper
bound needs Theorem 1 and is not part of this statement.) -/
theorem thm2_rate_timelike_oblique (hm : 0 < m) (n : V3) (hn : ‖n‖ = 1) (ν : V3) (hν : ‖ν‖ = 1)
    (hκ : ⟪n, ν⟫ ≠ 0) (c : ℝ) (hF0 : ∀ᵐ x ∂F0, ⟪ν, x.2⟫ = c) :
    ∃ K > 0, ∃ ℓ0 > 0, ∀ ℓ : ℝ, 0 < ℓ → ℓ ≤ ℓ0 →
      ∃ (σ : Type) (_ : Fintype σ) (_ : DecidableEq σ) (ψ : σ → V3 → ℂ),
        (∀ s, Continuous (ψ s) ∧ HasCompactSupport (ψ s)) ∧
        (∀ s t, ∫ p, conj (ψ s p) * ψ t p = if s = t then 1 else 0) ∧
        ∃ (X : Type) (_ : Fintype X) (_ : DecidableEq X)
          (S : FNE.CAR.CARSystem ((Empty ⊕ σ) ⊕ (Empty ⊕ Empty)) (Matrix X X ℂ))
          (ρ : FNE.CAR.State (Matrix X X ℂ)),
          S.HasCharge ρ (Fintype.card σ) ∧
          (ρ.ω (S.stress (Amat (widen F0 (0, ν) ℓ) m n (Sum.elim Empty.elim ψ))
              (Amat (widen F0 (0, ν) ℓ) m n
                (Sum.elim Empty.elim Empty.elim : Empty ⊕ Empty → V3 → ℂ))
              (Bmat (widen F0 (0, ν) ℓ) m n (Sum.elim Empty.elim ψ)
                (Sum.elim Empty.elim Empty.elim : Empty ⊕ Empty → V3 → ℂ)))).re
            ≤ -(K / ℓ ^ 4) := by
  obtain ⟨κ, hκd⟩ : ∃ κ, κ = ⟪n, ν⟫ := ⟨_, rfl⟩
  have hκ2 : 0 < κ ^ 2 := by rw [hκd]; positivity
  have hκa : 0 < |κ| := abs_pos.2 (by rw [hκd]; exact hκ)
  have hκsq : |κ| ^ 2 = κ ^ 2 := sq_abs κ
  obtain ⟨η, hηd⟩ : ∃ η : ℝ, η = κ ^ 2 / 8388608 := ⟨_, rfl⟩
  have hη : 0 < η := by rw [hηd]; positivity
  -- uniform modulus for all widths ℓ ≤ 1
  obtain ⟨r0, hr0, hr0H⟩ : ∃ r > 0, ∀ D : ℝ × V3, ‖D‖ < r → Hmod F0 D < η / 2 := by
    obtain ⟨r, hr, h⟩ := Metric.continuous_iff.1 (continuous_Hmod F0) 0 (η / 2) (by positivity)
    refine ⟨r, hr, fun D hD => ?_⟩
    have h' := h D (by rwa [dist_zero_right])
    rw [Real.dist_eq, Hmod_zero, sub_zero] at h'
    exact (le_abs_self _).trans_lt h'
  obtain ⟨r, hrd⟩ : ∃ r : ℝ, r = min r0 (η / 2) := ⟨_, rfl⟩
  have hr : 0 < r := by rw [hrd]; exact lt_min hr0 (by positivity)
  have hrH : ∀ ℓ : ℝ, 0 < ℓ → ℓ ≤ 1 → ∀ D : ℝ × V3, ‖D‖ < r → Hmod (widen F0 (0, ν) ℓ) D < η := by
    intro ℓ hℓ hℓ1 D hD
    have h1 := Hmod_widen_le F0 (0, ν) hℓ D
    have h2 := hr0H D (lt_of_lt_of_le hD (by rw [hrd]; exact min_le_left _ _))
    have h3 : |mink D (0, ν)| ≤ ‖D‖ := by
      unfold mink
      simp only [mul_zero, zero_sub, abs_neg]
      have := abs_real_inner_le_norm D.2 ν
      rw [hν, mul_one] at this
      exact this.trans (norm_snd_le D)
    have h4 : ‖D‖ < η / 2 := lt_of_lt_of_le hD (by rw [hrd]; exact min_le_right _ _)
    have h5 : ℓ * |mink D (0, ν)| ≤ |mink D (0, ν)| := by
      have := abs_nonneg (mink D (0, ν)); nlinarith
    linarith
  obtain ⟨δ, hδd⟩ : ∃ δ : ℝ, δ = min (r / 4) (1 / 4) := ⟨_, rfl⟩
  have hδ : 0 < δ := by rw [hδd]; exact lt_min (by positivity) (by norm_num)
  have hδr : 2 * δ < r := by
    have : δ ≤ r / 4 := by rw [hδd]; exact min_le_left _ _
    linarith
  have hδq : δ ≤ 1 / 4 := by rw [hδd]; exact min_le_right _ _
  -- frame
  obtain ⟨z, hz, hzν, hnz⟩ := exists_perp ν n
  obtain ⟨w, hw, hwν, hzw⟩ := exists_perp ν z
  -- thresholds
  obtain ⟨B, hBd⟩ : ∃ B : ℝ, B = max m (max 1 (142606336 * δ / (2 * κ ^ 2))) := ⟨_, rfl⟩
  have hBm : m ≤ B := by rw [hBd]; exact le_max_left _ _
  have hB1 : 1 ≤ B := by rw [hBd]; exact (le_max_left _ _).trans (le_max_right _ _)
  have hBδ : 142606336 * δ / (2 * κ ^ 2) ≤ B := by
    rw [hBd]; exact (le_max_right _ _).trans (le_max_right _ _)
  obtain ⟨κ', hκ'd⟩ : ∃ κ' : ℝ, κ' = (∫ p, tent δ p) * (∫ p, tent δ p) / (∫ p, tent δ p ^ 2)
      * (κ ^ 2 / (262144 * (2 * (2 * π) ^ 3))) := ⟨_, rfl⟩
  have hκ' : 0 < κ' := by
    rw [hκ'd]; have := integral_tent_pos hδ; have := integral_tent_sq_pos hδ; positivity
  refine ⟨2 * κ' * (|κ| / 44) ^ 4, by positivity, min 1 (|κ| / (44 * (B + 1))),
    lt_min one_pos (by positivity), ?_⟩
  intro ℓ hℓ hℓ0
  have hℓ1 : ℓ ≤ 1 := hℓ0.trans (min_le_left _ _)
  have hℓB : ℓ ≤ |κ| / (44 * (B + 1)) := hℓ0.trans (min_le_right _ _)
  -- the lattice size
  obtain ⟨T, hTd⟩ : ∃ T : ℕ, T = ⌊|κ| / (22 * ℓ)⌋₊ := ⟨_, rfl⟩
  have hTle : (T : ℝ) ≤ |κ| / (22 * ℓ) := by rw [hTd]; exact Nat.floor_le (by positivity)
  have hTge : |κ| / (22 * ℓ) - 1 ≤ T := by
    rw [hTd]; have := Nat.lt_floor_add_one (|κ| / (22 * ℓ)); linarith
  have hBℓ : 44 * (B + 1) * ℓ ≤ |κ| := by
    have := (le_div_iff₀ (by positivity : (0 : ℝ) < 44 * (B + 1))).1 hℓB; linarith
  have hT2 : |κ| / (22 * ℓ) ≥ 2 * (B + 1) := by
    rw [ge_iff_le, le_div_iff₀ (by positivity)]; linarith
  have hTB : B ≤ T := by linarith
  have hT44 : |κ| / (44 * ℓ) ≤ T := by
    have : |κ| / (22 * ℓ) = 2 * (|κ| / (44 * ℓ)) := by field_simp; ring
    have h2 : 1 ≤ |κ| / (44 * ℓ) := by
      rw [le_div_iff₀ (by positivity)]; nlinarith
    linarith
  have hT1 : (1 : ℝ) ≤ T := hB1.trans hTB
  have hTpos : (0 : ℝ) < T := by linarith
  have hmT : m ≤ T := hBm.trans hTB
  have hℓT : 480 * (T : ℝ) ^ 2 * ℓ ^ 2 ≤ κ ^ 2 := by
    have h1 : (T : ℝ) * (22 * ℓ) ≤ |κ| := by
      have := (le_div_iff₀ (by positivity : (0 : ℝ) < 22 * ℓ)).1 hTle; linarith
    have h2 : ((T : ℝ) * (22 * ℓ)) ^ 2 ≤ |κ| ^ 2 := pow_le_pow_left₀ (by positivity) h1 2
    rw [hκsq] at h2; nlinarith [sq_nonneg ((T : ℝ) * ℓ)]
  have hδT : 142606336 * δ ≤ 2 * (T : ℝ) * κ ^ 2 := by
    have := (div_le_iff₀ (by positivity : (0 : ℝ) < 2 * κ ^ 2)).1 (hBδ.trans hTB); linarith
  have hδT' : δ ≤ T := by linarith
  have hrHℓ := hrH ℓ hℓ hℓ1
  have hη' : η ≤ ⟪n, ν⟫ ^ 2 / 8388608 := by rw [← hκd, hηd]
  have hκ2' : 0 < ⟪n, ν⟫ ^ 2 := by rw [← hκd]; exact hκ2
  have hℓT' : 480 * (T : ℝ) ^ 2 * ℓ ^ 2 ≤ ⟪n, ν⟫ ^ 2 := by rw [← hκd]; exact hℓT
  have hδT2 : 142606336 * δ ≤ 2 * (T : ℝ) * ⟪n, ν⟫ ^ 2 := by rw [← hκd]; exact hδT
  -- the pairs
  have hpair : ∀ s : Fin T × Fin T × Fin T, ∃ v : Fin 2 → ℂ,
      0 < ∫ p, ‖orb δ ![cR z w ν (2 * T + (s.1 : ℕ)) (s.2.1 : ℕ) (T + (s.2.2 : ℕ)),
        cR z w ν (2 * T + (s.1 : ℕ)) (s.2.1 : ℕ) (-(T + (s.2.2 : ℕ)))] v p‖ ^ 2 ∧
      (omean (widen F0 (0, ν) ℓ) m n (orb δ ![cR z w ν (2 * T + (s.1 : ℕ)) (s.2.1 : ℕ)
        (T + (s.2.2 : ℕ)), cR z w ν (2 * T + (s.1 : ℕ)) (s.2.1 : ℕ) (-(T + (s.2.2 : ℕ)))] v)).re
        ≤ -(κ' * (2 * T)) * ∫ p, ‖orb δ ![cR z w ν (2 * T + (s.1 : ℕ)) (s.2.1 : ℕ)
          (T + (s.2.2 : ℕ)), cR z w ν (2 * T + (s.1 : ℕ)) (s.2.1 : ℕ) (-(T + (s.2.2 : ℕ)))] v p‖ ^ 2 := by
    intro s
    have hi : ((s.1 : ℕ) : ℝ) ≤ T := by exact_mod_cast s.1.isLt.le
    have hj : ((s.2.1 : ℕ) : ℝ) ≤ T := by exact_mod_cast s.2.1.isLt.le
    have hk : ((s.2.2 : ℕ) : ℝ) ≤ T := by exact_mod_cast s.2.2.isLt.le
    have hi0 : (0 : ℝ) ≤ ((s.1 : ℕ) : ℝ) := Nat.cast_nonneg _
    have hj0 : (0 : ℝ) ≤ ((s.2.1 : ℕ) : ℝ) := Nat.cast_nonneg _
    have hk0 : (0 : ℝ) ≤ ((s.2.2 : ℕ) : ℝ) := Nat.cast_nonneg _
    have h := pair_rate hz hw hν hzw hzν hwν F0 m hm hn hnz c hF0 (T := T)
      (a := 2 * T + (s.1 : ℕ)) (b := (s.2.1 : ℕ)) (Y := T + (s.2.2 : ℕ))
      (by linarith) (by linarith) hj0 hj (by linarith) (by linarith) hmT hℓT' hκ2' hδ hrHℓ hη'
      hδr hδT2 hδT'
    rw [← hκd, ← hκ'd] at h
    exact h
  choose v hv using hpair
  obtain ⟨φ, hφ⟩ : ∃ φ : Fin T × Fin T × Fin T → V3 → ℂ,
      φ = fun s => orb δ ![cR z w ν (2 * T + (s.1 : ℕ)) (s.2.1 : ℕ) (T + (s.2.2 : ℕ)),
        cR z w ν (2 * T + (s.1 : ℕ)) (s.2.1 : ℕ) (-(T + (s.2.2 : ℕ)))] (v s) := ⟨_, rfl⟩
  have hdisj : ∀ s t p, s ≠ t → φ s p = 0 ∨ φ t p = 0 := by
    intro s t p hst
    by_contra hcon
    rw [not_or] at hcon
    have hne : ((s.1 : ℕ), (s.2.1 : ℕ), (s.2.2 : ℕ)) ≠ ((t.1 : ℕ), (t.2.1 : ℕ), (t.2.2 : ℕ)) := by
      intro he
      simp only [Prod.mk.injEq] at he
      exact hst (Prod.ext (Fin.ext he.1) (Prod.ext (Fin.ext he.2.1) (Fin.ext he.2.2)))
    have hs := hcon.1; have ht := hcon.2
    rw [hφ] at hs ht
    obtain ⟨e, he⟩ : ∃ e : Fin 2, ‖p - cR z w ν (2 * T + (s.1 : ℕ)) (s.2.1 : ℕ)
        ((![T + ((s.2.2 : ℕ) : ℝ), -(T + ((s.2.2 : ℕ) : ℝ))] : Fin 2 → ℝ) e)‖ < δ := by
      rcases orb_ne_zero hs with h | h
      · exact ⟨0, by simpa using h⟩
      · exact ⟨1, by simpa using h⟩
    obtain ⟨e', he'⟩ : ∃ e' : Fin 2, ‖p - cR z w ν (2 * T + (t.1 : ℕ)) (t.2.1 : ℕ)
        ((![T + ((t.2.2 : ℕ) : ℝ), -(T + ((t.2.2 : ℕ) : ℝ))] : Fin 2 → ℝ) e')‖ < δ := by
      rcases orb_ne_zero ht with h | h
      · exact ⟨0, by simpa using h⟩
      · exact ⟨1, by simpa using h⟩
    obtain ⟨u, hu, hsep⟩ := sep_cR hz hw hν hzw hzν hwν hT1 hne e e'
    exact far_apart hu hsep hδq he he'
  obtain ⟨ψ, hψc, hψo, X, h1, h2, S, ρ, hq, hmean⟩ :=
    slater_pack (widen F0 (0, ν) ℓ) m n φ
      (fun s => by rw [hφ]; exact ⟨continuous_orb _ _ _, hasCompactSupport_orb _ _ _⟩)
      (fun s => by rw [hφ]; exact (hv s).1) (fun _ => κ' * (2 * T))
      (fun s => by rw [hφ]; exact (hv s).2) hdisj
  refine ⟨Fin T × Fin T × Fin T, inferInstance, inferInstance, ψ, hψc, hψo, X, h1, h2, S, ρ, hq,
    hmean.trans ?_⟩
  rw [Finset.sum_const, Finset.card_univ, Fintype.card_prod, Fintype.card_prod, Fintype.card_fin,
    nsmul_eq_mul, neg_le_neg_iff]
  push_cast
  have hT4 : (|κ| / 44) ^ 4 / ℓ ^ 4 ≤ (T : ℝ) ^ 4 := by
    rw [← div_pow, show |κ| / 44 / ℓ = |κ| / (44 * ℓ) by field_simp]
    exact pow_le_pow_left₀ (by positivity) hT44 4
  calc 2 * κ' * (|κ| / 44) ^ 4 / ℓ ^ 4 = 2 * κ' * ((|κ| / 44) ^ 4 / ℓ ^ 4) := by ring
    _ ≤ 2 * κ' * (T : ℝ) ^ 4 := mul_le_mul_of_nonneg_left hT4 (by positivity)
    _ = (T : ℝ) * (T * T) * (κ' * (2 * T)) := by ring

end RateMain

end FNE.PaperIIKernel
