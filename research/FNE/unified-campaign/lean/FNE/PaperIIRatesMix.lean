import FNE.PaperIIMixture
import FNE.PaperIIRatesUpper

/-!
# Paper II, Theorem 2: the fourth-power upper rate for mixtures of translates

Paper II covers windows whose covariance dominates r²I by writing them as mixtures of translates of
the isotropic width-r window. Here the window measure is any mixture `mix (Fw (gr r g)) ν`, ν an
arbitrary probability measure of translations. Kernel integrability for orbitals with a third
moment comes from the Theorem 1 majorants (`intA_Fw`, `intB_Fw`), and `mixture_lower` transfers the
isotropic bound `rate_upper_dilate`.
-/

open MeasureTheory Real ComplexConjugate SchwartzMap
open scoped FourierTransform RealInnerProductSpace

namespace FNE.PaperIIThm1Link
open FNE.PaperIIKernel FNE.PaperIIThm1Fourier FNE.PaperIIThm1C

section MixWin
variable (g : SchwartzMap V4 ℂ) (m : ℝ) (n t1 t2 : V3)

instance Fw_sfinite : SFinite (Fw n t1 t2 g) := by unfold Fw; infer_instance

/-- Number-block kernel integrability for the window measure and orbitals with a third moment. -/
theorem intA_Fw (hg : ∀ x, conj (g x) = g x) (hm : 0 < m) (hn : ‖n‖ = 1)
    (hframe : ∀ p : V3, ‖p‖ ^ 2 = ⟪n, p⟫ ^ 2 + ⟪t1, p⟫ ^ 2 + ⟪t2, p⟫ ^ 2)
    (a b : V3 → ℂ) (ha : MemLp a 2) (hb : MemLp b 2)
    (hma : Integrable (fun p => ‖a p‖ ^ 2 * (1 + ‖p‖) ^ 3))
    (hmb : Integrable (fun p => ‖b p‖ ^ 2 * (1 + ‖p‖) ^ 3)) :
    Integrable (fun z => Aker (Fw n t1 t2 g) m n z.1 z.2 * (conj (a z.1) * b z.2)) μ2 := by
  have hVe : ∀ θ, MemLp (Ve g m n t1 t2 θ) 2 := memLp_Ve g m n t1 t2 hm hn
  set μθ : Measure (V4 × V4) := volume.prod volume
  have hs : AEStronglyMeasurable (sw g m) μθ := (sw_cont g m).aestronglyMeasurable
  have hWe : AEStronglyMeasurable (Function.uncurry (Ve g m n t1 t2)) (μθ.prod volume) :=
    (Ve_meas g m n t1 t2).aestronglyMeasurable
  have hWec : AEStronglyMeasurable (Function.uncurry fun θ q => conj (Ve g m n t1 t2 θ q))
      (μθ.prod volume) :=
    (Complex.continuous_conj.measurable.comp (Ve_meas g m n t1 t2)).aestronglyMeasurable
  have mE : Integrable (fun θ => |sw g m θ| * (ovl (fun p => conj (a p))
      (Ve g m n t1 t2) θ * ovl b (fun θ q => conj (Ve g m n t1 t2 θ q)) θ)) μθ := by
    simp only [ovl_conj_a, ovl_conj_W]
    exact maj_of_diag μθ (sw g m) hs a b (Ve g m n t1 t2) (Ve g m n t1 t2)
      ha.aestronglyMeasurable hb.aestronglyMeasurable hWe hWe
      (hK_Ve g m n t1 t2 hm hn hframe a ha.aestronglyMeasurable hma)
      (hK_Ve g m n t1 t2 hm hn hframe b hb.aestronglyMeasurable hmb)
  have hP := prod_integrable μθ (sw g m) hs (fun p => conj (a p)) b (Ve g m n t1 t2)
    (fun θ q => conj (Ve g m n t1 t2 θ q)) (memLp_conj ha).aestronglyMeasurable
    hb.aestronglyMeasurable hWe hWec (fun θ => (memLp_conj ha).integrable_mul (hVe θ))
    (fun θ => hb.integrable_mul (memLp_conj (hVe θ))) mE
  refine hP.integral_prod_right.congr (Filter.Eventually.of_forall fun z => ?_)
  simp only
  rw [integral_mul_const, kernel_A g m n t1 t2 hg hm hn hframe _ (Fhat_Fw n t1 t2 g hg)]

/-- Pair-block kernel integrability. -/
theorem intB_Fw (hg : ∀ x, conj (g x) = g x) (hm : 0 < m) (hn : ‖n‖ = 1)
    (hframe : ∀ p : V3, ‖p‖ ^ 2 = ⟪n, p⟫ ^ 2 + ⟪t1, p⟫ ^ 2 + ⟪t2, p⟫ ^ 2)
    (a b : V3 → ℂ) (ha : MemLp a 2) (hb : MemLp b 2)
    (hma : Integrable (fun p => ‖a p‖ ^ 2 * (1 + ‖p‖) ^ 3))
    (hmb : Integrable (fun p => ‖b p‖ ^ 2 * (1 + ‖p‖) ^ 3)) :
    Integrable (fun z => Bker (Fw n t1 t2 g) m n z.1 z.2 * (conj (a z.1) * conj (b z.2))) μ2 := by
  have hVe : ∀ θ, MemLp (Ve g m n t1 t2 θ) 2 := memLp_Ve g m n t1 t2 hm hn
  have hVd : ∀ θ, MemLp (Vd g m n t1 t2 θ) 2 := memLp_Vd g m n t1 t2 hm hn
  set μθ : Measure (V4 × V4) := volume.prod volume
  have hs : AEStronglyMeasurable (sw g m) μθ := (sw_cont g m).aestronglyMeasurable
  have hWe : AEStronglyMeasurable (Function.uncurry (Ve g m n t1 t2)) (μθ.prod volume) :=
    (Ve_meas g m n t1 t2).aestronglyMeasurable
  have hWd : AEStronglyMeasurable (Function.uncurry (Vd g m n t1 t2)) (μθ.prod volume) :=
    (Vd_meas g m n t1 t2).aestronglyMeasurable
  have mB : Integrable (fun θ => |sw g m θ| * (ovl (fun p => conj (a p))
      (Ve g m n t1 t2) θ * ovl (fun q => conj (b q)) (Vd g m n t1 t2) θ)) μθ := by
    simp only [ovl_conj_a]
    exact maj_of_diag μθ (sw g m) hs a b (Ve g m n t1 t2) (Vd g m n t1 t2)
      ha.aestronglyMeasurable hb.aestronglyMeasurable hWe hWd
      (hK_Ve g m n t1 t2 hm hn hframe a ha.aestronglyMeasurable hma)
      (hK_Vd g m n t1 t2 hm hn hframe b hb.aestronglyMeasurable hmb)
  have hP := prod_integrable μθ (sw g m) hs (fun p => conj (a p)) (fun q => conj (b q))
    (Ve g m n t1 t2) (Vd g m n t1 t2) (memLp_conj ha).aestronglyMeasurable
    (memLp_conj hb).aestronglyMeasurable hWe hWd
    (fun θ => (memLp_conj ha).integrable_mul (hVe θ))
    (fun θ => (memLp_conj hb).integrable_mul (hVd θ)) mB
  refine hP.integral_prod_right.congr (Filter.Eventually.of_forall fun z => ?_)
  simp only
  rw [integral_mul_const, kernel_B g m n t1 t2 hg hm hn hframe _ (Fhat_Fw n t1 t2 g hg)]

open FNE.CAR FNE.CAR.CARSystem in
/-- **Paper II, Theorem 2, upper rate for mixtures of translates.** If the window measure is any
mixture of translates of the width-`r` window measure (the law of x + b, x from the dilated
window, b from an arbitrary probability measure ν), the null-stress expectation is still at
least `-(r⁻⁴) K̄`, with the same `K̄` as for the isotropic window. -/
theorem rate_upper_mix {𝒜 : Type*} [Ring 𝒜] [StarRing 𝒜] [Algebra ℂ 𝒜] [StarModule ℂ 𝒜]
    {ιe ιd : Type*} [Fintype ιe] [DecidableEq ιe] [Fintype ιd] [DecidableEq ιd]
    (S : CARSystem (ιe ⊕ ιd) 𝒜) (ρ : State 𝒜)
    (hg : ∀ x, conj (g x) = g x) (hm : 0 < m) (r : ℝ) (hr : 0 < r) (hrm : r * m ≤ 1)
    (hn : ‖n‖ = 1)
    (hframe : ∀ p : V3, ‖p‖ ^ 2 = ⟪n, p⟫ ^ 2 + ⟪t1, p⟫ ^ 2 + ⟪t2, p⟫ ^ 2)
    (κ : V4 → ℝ) (hκ0 : ∀ X, 0 ≤ κ X)
    (hAB : ∀ᵐ X, ∀ i, ‖Acoef g i X‖ ≤ (g X * g X).re * κ X ∧
      ‖Bcoef g i X‖ ≤ (g X * g X).re * κ X)
    (hmom : Integrable (fun X => (g X * g X).re * (1 + κ X) ^ 10))
    (ν : Measure (ℝ × V3)) [IsProbabilityMeasure ν]
    (ψe : ιe → V3 → ℂ) (ψd : ιd → V3 → ℂ)
    (hψe : ∀ i, MemLp (ψe i) 2) (hψd : ∀ j, MemLp (ψd j) 2)
    (hone : ∀ i i', ∫ p, conj (ψe i p) * ψe i' p = if i = i' then 1 else 0)
    (hond : ∀ j j', ∫ p, conj (ψd j p) * ψd j' p = if j = j' then 1 else 0)
    (hme : ∀ i, Integrable (fun p => ‖ψe i p‖ ^ 2 * (1 + ‖p‖) ^ 3))
    (hmd : ∀ j, Integrable (fun p => ‖ψd j p‖ ^ 2 * (1 + ‖p‖) ^ 3)) :
    -((r ^ 4)⁻¹ * Kbar g n t1 t2 κ)
      ≤ (ρ.ω (S.stress (Amat (mix (Fw n t1 t2 (gr r hr g)) ν) m n ψe)
          (Amat (mix (Fw n t1 t2 (gr r hr g)) ν) m n ψd)
          (Bmat (mix (Fw n t1 t2 (gr r hr g)) ν) m n ψe ψd))).re := by
  have hgr := gr_real g r hr hg
  refine mixture_lower m n S ρ (Fw n t1 t2 (gr r hr g)) ν _
    (fun φe φd => (∀ i, MemLp (φe i) 2) ∧ (∀ j, MemLp (φd j) 2) ∧
      (∀ i i', ∫ p, conj (φe i p) * φe i' p = if i = i' then 1 else 0) ∧
      (∀ j j', ∫ p, conj (φd j p) * φd j' p = if j = j' then 1 else 0) ∧
      (∀ i, Integrable (fun p => ‖φe i p‖ ^ 2 * (1 + ‖p‖) ^ 3)) ∧
      (∀ j, Integrable (fun p => ‖φd j p‖ ^ 2 * (1 + ‖p‖) ^ 3)))
    ?_ ψe ψd ?_ (fun i j => ?_) (fun i j => ?_) (fun i j => ?_)
  · rintro φe φd ⟨h1, h2, h3, h4, h5, h6⟩
    exact rate_upper_dilate g m n t1 t2 S ρ hg hm r hr hrm hn hframe κ hκ0 hAB hmom φe φd
      h1 h2 h3 h4 h5 h6
  · intro b
    refine ⟨fun i => tw_memLp m b (hψe i), fun j => tw_memLp m b (hψd j),
      fun i i' => ?_, fun j j' => ?_, fun i => ?_, fun j => ?_⟩
    · simp only [tw_inner]; exact hone i i'
    · simp only [tw_inner]; exact hond j j'
    · simp only [norm_tw]; exact hme i
    · simp only [norm_tw]; exact hmd j
  · exact intA_Fw (gr r hr g) m n t1 t2 hgr hm hn hframe _ _ (hψe i) (hψe j) (hme i) (hme j)
  · exact intA_Fw (gr r hr g) m n t1 t2 hgr hm hn hframe _ _ (hψd i) (hψd j) (hmd i) (hmd j)
  · exact intB_Fw (gr r hr g) m n t1 t2 hgr hm hn hframe _ _ (hψe i) (hψd j) (hme i) (hmd j)

open FNE.CAR FNE.CAR.CARSystem in
/-- **Fourier form of `rate_upper_mix`.** The same bound for any window measure `F` whose
Fourier transform is that of the width-`r` window times the transform of a probability measure
(for example a Gaussian whose covariance dominates that of the width-`r` window). -/
theorem rate_upper_fhat {𝒜 : Type*} [Ring 𝒜] [StarRing 𝒜] [Algebra ℂ 𝒜] [StarModule ℂ 𝒜]
    {ιe ιd : Type*} [Fintype ιe] [DecidableEq ιe] [Fintype ιd] [DecidableEq ιd]
    (S : CARSystem (ιe ⊕ ιd) 𝒜) (ρ : State 𝒜)
    (hg : ∀ x, conj (g x) = g x) (hm : 0 < m) (r : ℝ) (hr : 0 < r) (hrm : r * m ≤ 1)
    (hn : ‖n‖ = 1)
    (hframe : ∀ p : V3, ‖p‖ ^ 2 = ⟪n, p⟫ ^ 2 + ⟪t1, p⟫ ^ 2 + ⟪t2, p⟫ ^ 2)
    (κ : V4 → ℝ) (hκ0 : ∀ X, 0 ≤ κ X)
    (hAB : ∀ᵐ X, ∀ i, ‖Acoef g i X‖ ≤ (g X * g X).re * κ X ∧
      ‖Bcoef g i X‖ ≤ (g X * g X).re * κ X)
    (hmom : Integrable (fun X => (g X * g X).re * (1 + κ X) ^ 10))
    (F ν : Measure (ℝ × V3)) [IsProbabilityMeasure ν]
    (hF : ∀ P, Fhat F P = Fhat (Fw n t1 t2 (gr r hr g)) P * Fhat ν P)
    (ψe : ιe → V3 → ℂ) (ψd : ιd → V3 → ℂ)
    (hψe : ∀ i, MemLp (ψe i) 2) (hψd : ∀ j, MemLp (ψd j) 2)
    (hone : ∀ i i', ∫ p, conj (ψe i p) * ψe i' p = if i = i' then 1 else 0)
    (hond : ∀ j j', ∫ p, conj (ψd j p) * ψd j' p = if j = j' then 1 else 0)
    (hme : ∀ i, Integrable (fun p => ‖ψe i p‖ ^ 2 * (1 + ‖p‖) ^ 3))
    (hmd : ∀ j, Integrable (fun p => ‖ψd j p‖ ^ 2 * (1 + ‖p‖) ^ 3)) :
    -((r ^ 4)⁻¹ * Kbar g n t1 t2 κ)
      ≤ (ρ.ω (S.stress (Amat F m n ψe) (Amat F m n ψd) (Bmat F m n ψe ψd))).re := by
  have h : ∀ P, Fhat F P = Fhat (mix (Fw n t1 t2 (gr r hr g)) ν) P := fun P => by
    rw [hF, Fhat_mix]
  rw [Amat_congr_Fhat m n h, Amat_congr_Fhat m n h, Bmat_congr_Fhat m n h]
  exact rate_upper_mix g m n t1 t2 S ρ hg hm r hr hrm hn hframe κ hκ0 hAB hmom ν ψe ψd hψe hψd
    hone hond hme hmd

end MixWin

end FNE.PaperIIThm1Link
