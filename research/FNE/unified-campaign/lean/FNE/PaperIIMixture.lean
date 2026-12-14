/-
# Paper II (draft 2.5), Theorem 2: mixtures of translates

The upper rates of Theorem 2 pass from a window measure `F0` to every mixture of its translates
`mix F0 ν` (the law of x + b, x ~ F0, b ~ ν). A translate multiplies the Fourier transform by a
plane-wave phase, which the kernels (1)-(2) only see through `Fhat`; the phase factorises over the
two momenta and is absorbed into the orbitals (`tw`), which keeps them orthonormal and keeps their
moments. The stress mean is the real part of a complex-linear function of finitely many packet
entries (`stress_re_Lf`), so the mixture's stress mean is the ν-average of stress means for twisted
orbitals, and any lower bound `-K` survives (`mixture_lower`).
-/
import FNE.PaperIIProp2Kernel
import FNE.PaperIVThm2

open MeasureTheory Filter Topology Real ComplexConjugate Matrix
open scoped InnerProductSpace RealInnerProductSpace

noncomputable section

set_option linter.unusedSectionVars false

namespace FNE.PaperIIKernel

/-- The mixture ∫ τ_b F0 dν(b): law of x + b with x ~ F0, b ~ ν. -/
def mix (F0 ν : Measure (ℝ × V3)) : Measure (ℝ × V3) :=
  Measure.map (fun x : (ℝ × V3) × (ℝ × V3) => x.1 + x.2) (F0.prod ν)

instance mix_prob (F0 ν : Measure (ℝ × V3)) [IsProbabilityMeasure F0] [IsProbabilityMeasure ν] :
    IsProbabilityMeasure (mix F0 ν) :=
  (Measure.isProbabilityMeasure_map_iff (by fun_prop)).2 inferInstance

lemma phase_add (P x y : ℝ × V3) :
    Complex.exp (((P.1 * (x + y).1 - ⟪P.2, (x + y).2⟫ : ℝ) : ℂ) * Complex.I)
      = Complex.exp (((P.1 * x.1 - ⟪P.2, x.2⟫ : ℝ) : ℂ) * Complex.I)
        * Complex.exp (((P.1 * y.1 - ⟪P.2, y.2⟫ : ℝ) : ℂ) * Complex.I) := by
  rw [← Complex.exp_add]; congr 1
  simp only [Prod.fst_add, Prod.snd_add, inner_add_right]; push_cast; ring

/-- The Fourier transform of a mixture is the product of the transforms. -/
theorem Fhat_mix (F0 ν : Measure (ℝ × V3)) [SFinite F0] [IsProbabilityMeasure ν]
    (P : ℝ × V3) : Fhat (mix F0 ν) P = Fhat F0 P * Fhat ν P := by
  unfold Fhat mix
  rw [integral_map (by fun_prop) (continuous_phase' P).aestronglyMeasurable]
  simp_rw [phase_add]
  exact integral_prod_mul (μ := F0) (ν := ν)
    (fun x => Complex.exp (((P.1 * x.1 - ⟪P.2, x.2⟫ : ℝ) : ℂ) * Complex.I))
    (fun y => Complex.exp (((P.1 * y.1 - ⟪P.2, y.2⟫ : ℝ) : ℂ) * Complex.I))

variable (m : ℝ) (n : V3)

/-- The plane-wave phase e^{i P_p · b}. -/
def ph (b : ℝ × V3) (p : V3) : ℂ :=
  Complex.exp (((En m p * b.1 - ⟪p, b.2⟫ : ℝ) : ℂ) * Complex.I)

lemma norm_ph (b : ℝ × V3) (p : V3) : ‖ph m b p‖ = 1 := Complex.norm_exp_ofReal_mul_I _

lemma ph_mul_conj (b : ℝ × V3) (p : V3) : ph m b p * conj (ph m b p) = 1 := by
  rw [Complex.mul_conj, Complex.normSq_eq_norm_sq, norm_ph]; simp

lemma continuous_ph : Continuous fun x : (ℝ × V3) × V3 => ph m x.1 x.2 := by
  unfold ph; have := continuous_En m; fun_prop

lemma ph_sub (b : ℝ × V3) (p q : V3) :
    Complex.exp ((((P4 m p - P4 m q).1 * b.1 - ⟪(P4 m p - P4 m q).2, b.2⟫ : ℝ) : ℂ) * Complex.I)
      = ph m b p * conj (ph m b q) := by
  unfold ph P4
  rw [← Complex.exp_conj, ← Complex.exp_add]; congr 1
  simp only [Prod.fst_sub, Prod.snd_sub, inner_sub_left, map_mul, Complex.conj_ofReal,
    Complex.conj_I]
  push_cast; ring

lemma ph_add (b : ℝ × V3) (p q : V3) :
    Complex.exp ((((P4 m p + P4 m q).1 * b.1 - ⟪(P4 m p + P4 m q).2, b.2⟫ : ℝ) : ℂ) * Complex.I)
      = ph m b p * ph m b q := by
  unfold ph P4
  rw [← Complex.exp_add]; congr 1
  simp only [Prod.fst_add, Prod.snd_add, inner_add_left]
  push_cast; ring

/-- Orbital twisted by the conjugate phase. -/
def tw (b : ℝ × V3) (ψ : V3 → ℂ) : V3 → ℂ := fun p => conj (ph m b p) * ψ p

lemma norm_tw (b : ℝ × V3) (ψ : V3 → ℂ) (p : V3) : ‖tw m b ψ p‖ = ‖ψ p‖ := by
  simp [tw, norm_ph]

lemma tw_memLp (b : ℝ × V3) {ψ : V3 → ℂ} (h : MemLp ψ 2) : MemLp (tw m b ψ) 2 := by
  refine h.of_le ?_ (Eventually.of_forall fun p => (norm_tw m b ψ p).le)
  have hc : Continuous fun p => conj (ph m b p) := by
    unfold ph; have := continuous_En m; fun_prop
  exact hc.aestronglyMeasurable.mul h.aestronglyMeasurable

lemma tw_inner (b : ℝ × V3) (ψ φ : V3 → ℂ) (p : V3) :
    conj (tw m b ψ p) * tw m b φ p = conj (ψ p) * φ p := by
  simp only [tw, map_mul, Complex.conj_conj]
  have := ph_mul_conj m b p
  calc ph m b p * conj (ψ p) * (conj (ph m b p) * φ p)
      = (ph m b p * conj (ph m b p)) * (conj (ψ p) * φ p) := by ring
    _ = _ := by rw [this, one_mul]


/-- Averaging a bounded continuous phase against an integrable kernel commutes with the
mixture integral. -/
lemma swap_gen (ν : Measure (ℝ × V3)) [IsProbabilityMeasure ν] (h : V3 × V3 → ℂ)
    (hh : Integrable h μ2) (Φ : (ℝ × V3) → V3 × V3 → ℂ)
    (hΦ : Continuous fun x : (V3 × V3) × (ℝ × V3) => Φ x.2 x.1) (h1 : ∀ b z, ‖Φ b z‖ = 1) :
    (∫ z, h z * (∫ b, Φ b z ∂ν) ∂μ2 = ∫ b, ∫ z, h z * Φ b z ∂μ2 ∂ν) ∧
      Integrable (fun b => ∫ z, h z * Φ b z ∂μ2) ν := by
  have hi : Integrable (Function.uncurry fun z b => h z * Φ b z) (μ2.prod ν) := by
    refine (hh.comp_fst ν).norm.mono' ?_ (Eventually.of_forall fun x => ?_)
    · exact (hh.comp_fst ν).aestronglyMeasurable.mul hΦ.aestronglyMeasurable
    · simp [Function.uncurry, h1]
  refine ⟨?_, hi.integral_prod_right⟩
  simp_rw [← integral_const_mul]
  exact integral_integral_swap hi

lemma Aker_mix (F0 ν : Measure (ℝ × V3)) [SFinite F0] [IsProbabilityMeasure ν]
    (p q : V3) : Aker (mix F0 ν) m n p q = Aker F0 m n p q * ∫ b, ph m b p * conj (ph m b q) ∂ν := by
  unfold Aker
  rw [Fhat_mix]
  have : Fhat ν (P4 m p - P4 m q) = ∫ b, ph m b p * conj (ph m b q) ∂ν := by
    unfold Fhat; simp_rw [ph_sub]
  rw [this]; ring

lemma Bker_mix (F0 ν : Measure (ℝ × V3)) [SFinite F0] [IsProbabilityMeasure ν]
    (p q : V3) : Bker (mix F0 ν) m n p q = Bker F0 m n p q * ∫ b, ph m b p * ph m b q ∂ν := by
  unfold Bker
  rw [Fhat_mix]
  have : Fhat ν (P4 m p + P4 m q) = ∫ b, ph m b p * ph m b q ∂ν := by
    unfold Fhat; simp_rw [ph_add]
  rw [this]; ring

lemma cont_A : Continuous fun x : (V3 × V3) × (ℝ × V3) => ph m x.2 x.1.1 * conj (ph m x.2 x.1.2) := by
  unfold ph; have := continuous_En m; fun_prop

lemma cont_B : Continuous fun x : (V3 × V3) × (ℝ × V3) => ph m x.2 x.1.1 * ph m x.2 x.1.2 := by
  unfold ph; have := continuous_En m; fun_prop

/-- Number-block entries of a mixture are averages of entries with twisted orbitals. -/
theorem Amat_mix (F0 ν : Measure (ℝ × V3)) [SFinite F0] [IsProbabilityMeasure ν]
    {ι : Type*} (ψ : ι → V3 → ℂ) (i j : ι)
    (hI : Integrable (fun z => Aker F0 m n z.1 z.2 * (conj (ψ i z.1) * ψ j z.2)) μ2) :
    Amat (mix F0 ν) m n ψ i j = ∫ b, Amat F0 m n (fun k => tw m b (ψ k)) i j ∂ν ∧
      Integrable (fun b => Amat F0 m n (fun k => tw m b (ψ k)) i j) ν := by
  obtain ⟨e1, e2⟩ := swap_gen ν _ hI (fun b z => ph m b z.1 * conj (ph m b z.2)) (cont_A m)
    (fun b z => by simp [norm_ph])
  have hpt : ∀ (b : ℝ × V3) (z : V3 × V3), Aker F0 m n z.1 z.2 * (conj (ψ i z.1) * ψ j z.2)
      * (ph m b z.1 * conj (ph m b z.2))
      = Aker F0 m n z.1 z.2 * (conj (tw m b (ψ i) z.1) * tw m b (ψ j) z.2) := by
    intro b z; simp only [tw, map_mul, Complex.conj_conj]; ring
  simp_rw [hpt] at e1 e2
  refine ⟨?_, by simpa only [Amat] using e2⟩
  simp only [Amat]; rw [← e1]
  refine integral_congr_ae (Eventually.of_forall fun z => ?_)
  dsimp only; rw [Aker_mix]; ring

/-- Pair-block entries of a mixture are averages of entries with twisted orbitals. -/
theorem Bmat_mix (F0 ν : Measure (ℝ × V3)) [SFinite F0] [IsProbabilityMeasure ν]
    {ιe ιd : Type*} (ψe : ιe → V3 → ℂ) (ψd : ιd → V3 → ℂ) (i : ιe) (j : ιd)
    (hI : Integrable (fun z => Bker F0 m n z.1 z.2 * (conj (ψe i z.1) * conj (ψd j z.2))) μ2) :
    Bmat (mix F0 ν) m n ψe ψd i j
        = ∫ b, Bmat F0 m n (fun k => tw m b (ψe k)) (fun k => tw m b (ψd k)) i j ∂ν ∧
      Integrable (fun b => Bmat F0 m n (fun k => tw m b (ψe k)) (fun k => tw m b (ψd k)) i j) ν := by
  obtain ⟨e1, e2⟩ := swap_gen ν _ hI (fun b z => ph m b z.1 * ph m b z.2) (cont_B m)
    (fun b z => by simp [norm_ph])
  have hpt : ∀ (b : ℝ × V3) (z : V3 × V3), Bker F0 m n z.1 z.2 * (conj (ψe i z.1) * conj (ψd j z.2))
      * (ph m b z.1 * ph m b z.2)
      = Bker F0 m n z.1 z.2 * (conj (tw m b (ψe i) z.1) * conj (tw m b (ψd j) z.2)) := by
    intro b z; simp only [tw, map_mul, Complex.conj_conj]; ring
  simp_rw [hpt] at e1 e2
  refine ⟨?_, by simpa only [Bmat] using e2⟩
  simp only [Bmat]; rw [← e1]
  refine integral_congr_ae (Eventually.of_forall fun z => ?_)
  dsimp only; rw [Bker_mix]; ring

section Lin
variable {ιe ιd : Type*} [Fintype ιe] [Fintype ιd]

/-- The complex-linear functional whose real part is the stress mean. -/
def Lf (γE : Matrix ιe ιe ℂ) (γD : Matrix ιd ιd ℂ) (α : Matrix ιe ιd ℂ)
    (Ae : Matrix ιe ιe ℂ) (Ad : Matrix ιd ιd ℂ) (B : Matrix ιe ιd ℂ) : ℂ :=
  ∑ i, ∑ k, Ae i k * γE k i + ∑ i, ∑ k, Ad i k * γD k i + 2 * ∑ i, ∑ j, B i j * star (α i j)

lemma int_dsum {β ι κ : Type*} [MeasurableSpace β] {ν : Measure β} [Fintype ι] [Fintype κ]
    (f : β → ι → κ → ℂ) (c : ι → κ → ℂ) (hf : ∀ i k, Integrable (fun b => f b i k) ν) :
    Integrable (fun b => ∑ i, ∑ k, f b i k * c i k) ν ∧
      ∫ b, ∑ i, ∑ k, f b i k * c i k ∂ν = ∑ i, ∑ k, (∫ b, f b i k ∂ν) * c i k := by
  have h1 : ∀ i, Integrable (fun b => ∑ k, f b i k * c i k) ν := fun i =>
    integrable_finsetSum _ fun k _ => (hf i k).mul_const _
  refine ⟨integrable_finsetSum _ fun i _ => h1 i, ?_⟩
  rw [integral_finsetSum _ fun i _ => h1 i]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [integral_finsetSum _ fun k _ => (hf i k).mul_const _]
  exact Finset.sum_congr rfl fun k _ => integral_mul_const _ _

lemma Lf_integral {β : Type*} [MeasurableSpace β] (ν : Measure β)
    (γE : Matrix ιe ιe ℂ) (γD : Matrix ιd ιd ℂ) (α : Matrix ιe ιd ℂ)
    (Ae : β → Matrix ιe ιe ℂ) (Ad : β → Matrix ιd ιd ℂ) (B : β → Matrix ιe ιd ℂ)
    (hAe : ∀ i k, Integrable (fun b => Ae b i k) ν) (hAd : ∀ i k, Integrable (fun b => Ad b i k) ν)
    (hB : ∀ i j, Integrable (fun b => B b i j) ν) :
    Integrable (fun b => Lf γE γD α (Ae b) (Ad b) (B b)) ν ∧
      Lf γE γD α (fun i k => ∫ b, Ae b i k ∂ν) (fun i k => ∫ b, Ad b i k ∂ν)
        (fun i j => ∫ b, B b i j ∂ν) = ∫ b, Lf γE γD α (Ae b) (Ad b) (B b) ∂ν := by
  obtain ⟨i1, e1⟩ := int_dsum (fun b i k => Ae b i k) (fun i k => γE k i) hAe
  obtain ⟨i2, e2⟩ := int_dsum (fun b i k => Ad b i k) (fun i k => γD k i) hAd
  obtain ⟨i3, e3⟩ := int_dsum (fun b i j => B b i j) (fun i j => star (α i j)) hB
  refine ⟨(i1.add i2).add (i3.const_mul 2), ?_⟩
  unfold Lf
  rw [integral_add (f := fun b => ∑ i, ∑ k, Ae b i k * γE k i + ∑ i, ∑ k, Ad b i k * γD k i)
    (g := fun b => 2 * ∑ i, ∑ j, B b i j * star (α i j)) (i1.add i2) (i3.const_mul 2),
    integral_add (f := fun b => ∑ i, ∑ k, Ae b i k * γE k i)
    (g := fun b => ∑ i, ∑ k, Ad b i k * γD k i) i1 i2, integral_const_mul, e1, e2, e3]

end Lin

open FNE.CAR FNE.CAR.CARSystem

lemma stress_re_Lf {𝒜 : Type*} [Ring 𝒜] [StarRing 𝒜] [Algebra ℂ 𝒜] [StarModule ℂ 𝒜]
    {ιe ιd : Type*} [Fintype ιe] [DecidableEq ιe] [Fintype ιd] [DecidableEq ιd]
    (S : CARSystem (ιe ⊕ ιd) 𝒜) (ρ : State 𝒜)
    (Ae : Matrix ιe ιe ℂ) (Ad : Matrix ιd ιd ℂ) (B : Matrix ιe ιd ℂ) :
    (ρ.ω (S.stress Ae Ad B)).re = (Lf (S.gammaE ρ) (S.gammaD ρ) (S.alpha ρ) Ae Ad B).re := by
  rw [stress_re]
  simp only [Lf, Matrix.trace, Matrix.diag, Matrix.mul_apply, Complex.add_re]
  rw [show (2 : ℂ) = ((2 : ℝ) : ℂ) by norm_num, Complex.re_ofReal_mul]

/-- **Mixtures of translates.** If the stress mean for the window measure `F0` is at least `-K`
for every admissible pair of orbital families, and admissibility survives multiplication by
plane-wave phases, then the same lower bound holds for every mixture of translates of `F0`. -/
theorem mixture_lower {𝒜 : Type*} [Ring 𝒜] [StarRing 𝒜] [Algebra ℂ 𝒜] [StarModule ℂ 𝒜]
    {ιe ιd : Type*} [Fintype ιe] [DecidableEq ιe] [Fintype ιd] [DecidableEq ιd]
    (S : CARSystem (ιe ⊕ ιd) 𝒜) (ρ : State 𝒜)
    (F0 ν : Measure (ℝ × V3)) [SFinite F0] [IsProbabilityMeasure ν] (K : ℝ)
    (Pred : (ιe → V3 → ℂ) → (ιd → V3 → ℂ) → Prop)
    (hK : ∀ φe φd, Pred φe φd →
      -K ≤ (ρ.ω (S.stress (Amat F0 m n φe) (Amat F0 m n φd) (Bmat F0 m n φe φd))).re)
    (ψe : ιe → V3 → ℂ) (ψd : ιd → V3 → ℂ)
    (htw : ∀ b, Pred (fun i => tw m b (ψe i)) (fun j => tw m b (ψd j)))
    (iAe : ∀ i j, Integrable (fun z => Aker F0 m n z.1 z.2 * (conj (ψe i z.1) * ψe j z.2)) μ2)
    (iAd : ∀ i j, Integrable (fun z => Aker F0 m n z.1 z.2 * (conj (ψd i z.1) * ψd j z.2)) μ2)
    (iB : ∀ i j, Integrable
      (fun z => Bker F0 m n z.1 z.2 * (conj (ψe i z.1) * conj (ψd j z.2))) μ2) :
    -K ≤ (ρ.ω (S.stress (Amat (mix F0 ν) m n ψe) (Amat (mix F0 ν) m n ψd)
      (Bmat (mix F0 ν) m n ψe ψd))).re := by
  have hAe : Amat (mix F0 ν) m n ψe = fun i k => ∫ b, Amat F0 m n (fun k => tw m b (ψe k)) i k ∂ν :=
    funext fun i => funext fun k => (Amat_mix m n F0 ν ψe i k (iAe i k)).1
  have hAd : Amat (mix F0 ν) m n ψd = fun i k => ∫ b, Amat F0 m n (fun k => tw m b (ψd k)) i k ∂ν :=
    funext fun i => funext fun k => (Amat_mix m n F0 ν ψd i k (iAd i k)).1
  have hB : Bmat (mix F0 ν) m n ψe ψd = fun i j =>
      ∫ b, Bmat F0 m n (fun k => tw m b (ψe k)) (fun k => tw m b (ψd k)) i j ∂ν :=
    funext fun i => funext fun j => (Bmat_mix m n F0 ν ψe ψd i j (iB i j)).1
  obtain ⟨hint, heq⟩ := Lf_integral ν (S.gammaE ρ) (S.gammaD ρ) (S.alpha ρ)
    (fun b => Amat F0 m n (fun k => tw m b (ψe k)))
    (fun b => Amat F0 m n (fun k => tw m b (ψd k)))
    (fun b => Bmat F0 m n (fun k => tw m b (ψe k)) (fun k => tw m b (ψd k)))
    (fun i k => (Amat_mix m n F0 ν ψe i k (iAe i k)).2)
    (fun i k => (Amat_mix m n F0 ν ψd i k (iAd i k)).2)
    (fun i j => (Bmat_mix m n F0 ν ψe ψd i j (iB i j)).2)
  rw [stress_re_Lf, hAe, hAd, hB, heq]
  have hre := integral_re hint
  simp only [RCLike.re_to_complex] at hre
  rw [← hre]
  calc -K = ∫ _b, -K ∂ν := by simp
    _ ≤ _ := integral_mono (integrable_const _) hint.re fun b => by
      simp only [RCLike.re_to_complex]; rw [← stress_re_Lf]; exact hK _ _ (htw b)

/-- The packet matrices see a window measure only through its Fourier transform. -/
lemma Amat_congr_Fhat {F F' : Measure (ℝ × V3)} (h : ∀ P, Fhat F P = Fhat F' P) {ι : Type*}
    (ψ : ι → V3 → ℂ) : Amat F m n ψ = Amat F' m n ψ := by
  have e : Fhat F = Fhat F' := funext h
  unfold Amat Aker; rw [e]

lemma Bmat_congr_Fhat {F F' : Measure (ℝ × V3)} (h : ∀ P, Fhat F P = Fhat F' P) {ιe ιd : Type*}
    (ψe : ιe → V3 → ℂ) (ψd : ιd → V3 → ℂ) : Bmat F m n ψe ψd = Bmat F' m n ψe ψd := by
  have e : Fhat F = Fhat F' := funext h
  unfold Bmat Bker; rw [e]

/-- **Mixtures, Fourier form.** The bound of `mixture_lower` holds for every window measure `F`
whose Fourier transform factors as `F̂₀ · ν̂` for a probability measure ν. -/
theorem mixture_lower_fhat {𝒜 : Type*} [Ring 𝒜] [StarRing 𝒜] [Algebra ℂ 𝒜] [StarModule ℂ 𝒜]
    {ιe ιd : Type*} [Fintype ιe] [DecidableEq ιe] [Fintype ιd] [DecidableEq ιd]
    (S : CARSystem (ιe ⊕ ιd) 𝒜) (ρ : State 𝒜)
    (F F0 ν : Measure (ℝ × V3)) [SFinite F0] [IsProbabilityMeasure ν]
    (hF : ∀ P, Fhat F P = Fhat F0 P * Fhat ν P) (K : ℝ)
    (Pred : (ιe → V3 → ℂ) → (ιd → V3 → ℂ) → Prop)
    (hK : ∀ φe φd, Pred φe φd →
      -K ≤ (ρ.ω (S.stress (Amat F0 m n φe) (Amat F0 m n φd) (Bmat F0 m n φe φd))).re)
    (ψe : ιe → V3 → ℂ) (ψd : ιd → V3 → ℂ)
    (htw : ∀ b, Pred (fun i => tw m b (ψe i)) (fun j => tw m b (ψd j)))
    (iAe : ∀ i j, Integrable (fun z => Aker F0 m n z.1 z.2 * (conj (ψe i z.1) * ψe j z.2)) μ2)
    (iAd : ∀ i j, Integrable (fun z => Aker F0 m n z.1 z.2 * (conj (ψd i z.1) * ψd j z.2)) μ2)
    (iB : ∀ i j, Integrable
      (fun z => Bker F0 m n z.1 z.2 * (conj (ψe i z.1) * conj (ψd j z.2))) μ2) :
    -K ≤ (ρ.ω (S.stress (Amat F m n ψe) (Amat F m n ψd) (Bmat F m n ψe ψd))).re := by
  have h : ∀ P, Fhat F P = Fhat (mix F0 ν) P := fun P => by rw [hF, Fhat_mix]
  rw [Amat_congr_Fhat m n h, Amat_congr_Fhat m n h, Bmat_congr_Fhat m n h]
  exact mixture_lower m n S ρ F0 ν K Pred hK ψe ψd htw iAe iAd iB

end FNE.PaperIIKernel
