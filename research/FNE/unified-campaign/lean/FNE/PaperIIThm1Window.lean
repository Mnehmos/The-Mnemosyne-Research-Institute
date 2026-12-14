/-
Paper II (FNE-II 2.5), Theorem 1: the window measure.

F is the law of Xs(X + Y), X and Y independent with density |g|^2 on light-cone space, where
Xs(X) = 2 pi (X0 + X1/2, (X1/2) n - X2 t1 - X3 t2). Its Minkowski Fourier transform is the square
of the window overlap (Fhat_Fw), so the hypothesis hF of `thm1_kernels` is discharged and Theorem 1
holds for the paper's window measure with only the convergence hypotheses left (thm1_window). With
the window normalised it is a probability measure (Fw_prob).
-/
import FNE.PaperIIThm1Link

open MeasureTheory Real ComplexConjugate
open scoped FourierTransform RealInnerProductSpace

noncomputable section
set_option linter.unusedSectionVars false

namespace FNE.PaperIIThm1Link
open FNE.PaperIIKernel FNE.PaperIIThm1Fourier

section WindowMeasure
variable (n t1 t2 : V3)

/-- Light-cone position map: X ↦ 2π (X0 + X1/2, (X1/2) n − X2 t1 − X3 t2). -/
def Xs (w : V4) : ℝ × V3 :=
  (2 * π * (w 0 + w 1 / 2), (2 * π) • ((w 1 / 2) • n - w 2 • t1 - w 3 • t2))

lemma Xs_continuous : Continuous (Xs n t1 t2) := by
  unfold Xs; fun_prop

lemma phase_Xs (D : ℝ × V3) (w : V4) :
    D.1 * (Xs n t1 t2 w).1 - ⟪D.2, (Xs n t1 t2 w).2⟫ = 2 * π * ⟪w, Pt n t1 t2 D⟫ := by
  simp only [Xs, Pt, PiLp.inner_apply, Fin.sum_univ_four, inner_smul_right, inner_sub_right,
    RCLike.inner_apply, conj_trivial]
  simp
  simp only [mul_comm (D.2.ofLp _) _]
  ring

variable (g : SchwartzMap V4 ℂ)

/-- The paper's window measure: the law of Xs(X + Y) for X, Y independent with density |g|². -/
def Fw : Measure (ℝ × V3) :=
  Measure.map (fun z : V4 × V4 => Xs n t1 t2 (z.1 + z.2))
    ((volume.prod volume).withDensity (fun z => ((‖g z.1‖₊ ^ 2 * ‖g z.2‖₊ ^ 2 : NNReal) : ENNReal)))

/-- **The window measure has the overlap square as its Fourier transform.** -/
theorem Fhat_Fw (hg : ∀ x, conj (g x) = g x) (D : ℝ × V3) :
    Fhat (Fw n t1 t2 g) D = (∫ x, g x * g x * (𝐞 ⟪x, Pt n t1 t2 D⟫ : ℂ)) ^ 2 := by
  have hmeas : Measurable (fun z : V4 × V4 => ‖g z.1‖₊ ^ 2 * ‖g z.2‖₊ ^ 2) := by
    have : Continuous (fun z : V4 × V4 => ‖g z.1‖₊ ^ 2 * ‖g z.2‖₊ ^ 2) := by
      have hc := g.continuous; fun_prop
    exact this.measurable
  have hsq : ∀ x, g x * g x = ((‖g x‖ ^ 2 : ℝ) : ℂ) := fun x => by
    rw [show g x * g x = conj (g x) * g x by rw [hg x], Complex.conj_mul']
    push_cast; ring
  unfold Fhat Fw
  rw [integral_map (by exact ((Xs_continuous n t1 t2).comp (by fun_prop)).aemeasurable)
    (by exact (by fun_prop : Continuous fun x : ℝ × V3 =>
      Complex.exp (((D.1 * x.1 - ⟪D.2, x.2⟫ : ℝ) : ℂ) * Complex.I)).aestronglyMeasurable),
    integral_withDensity_eq_integral_smul hmeas, sq, ← integral_prod_mul]
  refine integral_congr_ae (Filter.Eventually.of_forall fun z => ?_)
  simp only [phase_Xs, NNReal.smul_def, NNReal.coe_mul, NNReal.coe_pow, coe_nnNorm, Complex.real_smul,
    hsq, inner_add_left, Real.fourierChar_apply]
  push_cast
  rw [show (2 * π * (⟪z.1, Pt n t1 t2 D⟫ + ⟪z.2, Pt n t1 t2 D⟫) : ℂ) * Complex.I
      = (2 * π * ⟪z.1, Pt n t1 t2 D⟫ : ℂ) * Complex.I + (2 * π * ⟪z.2, Pt n t1 t2 D⟫ : ℂ) * Complex.I
      by ring, Complex.exp_add]
  ring

/-- With the window normalised, ∫ |g|² = 1, the window measure is a probability measure. -/
theorem Fw_prob (h1 : ∫⁻ x, ((‖g x‖₊ ^ 2 : NNReal) : ENNReal) = 1) :
    IsProbabilityMeasure (Fw n t1 t2 g) := by
  have hc : Continuous (fun x => ((‖g x‖₊ ^ 2 : NNReal) : ENNReal)) := by
    have := g.continuous; fun_prop
  constructor
  unfold Fw
  rw [Measure.map_apply (by exact ((Xs_continuous n t1 t2).comp (by fun_prop)).measurable)
    MeasurableSet.univ, Set.preimage_univ, withDensity_apply _ MeasurableSet.univ,
    Measure.restrict_univ]
  simp only [ENNReal.coe_mul]
  rw [lintegral_prod_mul hc.aemeasurable hc.aemeasurable, h1, one_mul]

end WindowMeasure

variable (g : SchwartzMap V4 ℂ) (m : ℝ) (n t1 t2 : V3)

open FNE.CAR FNE.CAR.CARSystem in
/-- **Paper II (2.5) Theorem 1, window measure built in.** As `thm1_kernels`, with F the law of
Xs(X + Y) for X, Y independent with density |g|^2 (`Fw`), so the only remaining hypotheses are
the convergence ones. -/
theorem thm1_window {𝒜 : Type*} [Ring 𝒜] [StarRing 𝒜] [Algebra ℂ 𝒜] [StarModule ℂ 𝒜]
    {ιe ιd : Type*} [Fintype ιe] [DecidableEq ιe] [Fintype ιd] [DecidableEq ιd]
    (S : CARSystem (ιe ⊕ ιd) 𝒜) (ρ : State 𝒜)
    (hg : ∀ x, conj (g x) = g x) (hm : 0 < m) (hn : ‖n‖ = 1)
    (hframe : ∀ p : V3, ‖p‖ ^ 2 = ⟪n, p⟫ ^ 2 + ⟪t1, p⟫ ^ 2 + ⟪t2, p⟫ ^ 2)
    (ψe : ιe → V3 → ℂ) (ψd : ιd → V3 → ℂ)
    (hψe : ∀ i, MemLp (ψe i) 2) (hψd : ∀ j, MemLp (ψd j) 2)
    (hone : ∀ i i', ∫ p, conj (ψe i p) * ψe i' p = if i = i' then 1 else 0)
    (hond : ∀ j j', ∫ p, conj (ψd j p) * ψd j' p = if j = j' then 1 else 0)
    (hVe : ∀ θ, MemLp (Ve g m n t1 t2 θ) 2) (hVd : ∀ θ, MemLp (Vd g m n t1 t2 θ) 2)
    (jA : ∀ i j, Integrable (fun w : (V4 × V4) × (V3 × V3) => (sw g m w.1 : ℂ)
      * (Ve g m n t1 t2 w.1 w.2.1 * conj (Ve g m n t1 t2 w.1 w.2.2))
      * (conj (ψe i w.2.1) * ψe j w.2.2)) ((volume.prod volume).prod μ2))
    (jD : ∀ i j, Integrable (fun w : (V4 × V4) × (V3 × V3) => (sw g m w.1 : ℂ)
      * (Vd g m n t1 t2 w.1 w.2.1 * conj (Vd g m n t1 t2 w.1 w.2.2))
      * (conj (ψd i w.2.1) * ψd j w.2.2)) ((volume.prod volume).prod μ2))
    (jB : ∀ i j, Integrable (fun w : (V4 × V4) × (V3 × V3) => (sw g m w.1 : ℂ)
      * (Ve g m n t1 t2 w.1 w.2.1 * Vd g m n t1 t2 w.1 w.2.2)
      * (conj (ψe i w.2.1) * conj (ψd j w.2.2))) ((volume.prod volume).prod μ2))
    (iAe : ∀ i j, Integrable (fun θ => (sw g m θ : ℂ)
      * rk1E (fun i => ∫ p, conj (ψe i p) * Ve g m n t1 t2 θ p) i j) (volume.prod volume))
    (iAd : ∀ i j, Integrable (fun θ => (sw g m θ : ℂ)
      * rk1D (fun j => ∫ p, conj (ψd j p) * Vd g m n t1 t2 θ p) i j) (volume.prod volume))
    (iB : ∀ i j, Integrable (fun θ => (sw g m θ : ℂ)
      * rk1B (fun i => ∫ p, conj (ψe i p) * Ve g m n t1 t2 θ p)
        (fun j => ∫ p, conj (ψd j p) * Vd g m n t1 t2 θ p) i j) (volume.prod volume))
    (iC : Integrable (fun θ => max (sw g m θ) 0
        * FNE.CAR.CARSystem.vn (fun j => ∫ p, conj (ψd j p) * Vd g m n t1 t2 θ p)
      + max (-sw g m θ) 0
        * FNE.CAR.CARSystem.vn (fun i => ∫ p, conj (ψe i p) * Ve g m n t1 t2 θ p))
      (volume.prod volume))
    (iCV : Integrable (fun θ => max (sw g m θ) 0 * (∫ p, ‖Vd g m n t1 t2 θ p‖ ^ 2)
      + max (-sw g m θ) 0 * (∫ p, ‖Ve g m n t1 t2 θ p‖ ^ 2)) (volume.prod volume)) :
    -∫ θ, (max (sw g m θ) 0 * (∫ p, ‖Vd g m n t1 t2 θ p‖ ^ 2)
        + max (-sw g m θ) 0 * (∫ p, ‖Ve g m n t1 t2 θ p‖ ^ 2)) ∂(volume.prod volume)
      ≤ (ρ.ω (S.stress (Amat (Fw n t1 t2 g) m n ψe) (Amat (Fw n t1 t2 g) m n ψd) (Bmat (Fw n t1 t2 g) m n ψe ψd))).re := by
  exact thm1_kernels g m n t1 t2 S ρ hg hm hn hframe (Fw n t1 t2 g) (Fhat_Fw n t1 t2 g hg) ψe ψd hψe hψd
    hone hond hVe hVd jA jD jB iAe iAd iB iC iCV


end FNE.PaperIIThm1Link
