import FNE.PaperIIDilation

/-!
# Paper II, Theorem 2: the isotropic fourth-power upper rate

Dilation (`C_dilate`) and the mass-uniform bound (`C_le_uniform`) combine with Theorem 1
(`thm1_full`) applied to the dilated window: a window of width `r` (with `r m ≤ 1`) gives a
null-stress expectation at least `-(r⁻⁴) K̄`, where `K̄` depends only on the undilated window.
-/

open MeasureTheory Real ComplexConjugate SchwartzMap LineDeriv
open scoped FourierTransform RealInnerProductSpace

namespace FNE.PaperIIThm1Link
open FNE.PaperIIKernel FNE.PaperIIThm1Fourier FNE.PaperIIThm1C

section Rate
variable (g : SchwartzMap V4 ℂ) (m : ℝ) (n t1 t2 : V3)

/-- The mass-free bound of `C_le_uniform`. -/
noncomputable def Kbar (κ : V4 → ℝ) : ℝ :=
  2 * (((∫ X, (g X * g X).re * (1 + κ X) ^ 10) * (Ku / (2 * π) ^ 3))
    * (∫ Z, (1 + ‖Z‖) ^ 10 * ‖(𝓕 (g : V4 → ℂ)) Z‖ ^ 2)) * ∫ p, hu n t1 t2 p

lemma gr_real (r : ℝ) (hr : 0 < r) (hg : ∀ x, conj (g x) = g x) (x : V4) :
    conj (gr r hr g x) = gr r hr g x := by
  rw [gr_apply, map_mul, hg]; simp

open FNE.CAR FNE.CAR.CARSystem in
/-- **Paper II, Theorem 2, isotropic upper rate.** Dilating a window by `r` (with `r m ≤ 1`)
lowers the null-stress expectation by at most `r⁻⁴` times a constant that does not depend on
`r`, for every finite Slater state of orbitals with a third energy moment. -/
theorem rate_upper_dilate {𝒜 : Type*} [Ring 𝒜] [StarRing 𝒜] [Algebra ℂ 𝒜] [StarModule ℂ 𝒜]
    {ιe ιd : Type*} [Fintype ιe] [DecidableEq ιe] [Fintype ιd] [DecidableEq ιd]
    (S : CARSystem (ιe ⊕ ιd) 𝒜) (ρ : State 𝒜)
    (hg : ∀ x, conj (g x) = g x) (hm : 0 < m) (r : ℝ) (hr : 0 < r) (hrm : r * m ≤ 1)
    (hn : ‖n‖ = 1)
    (hframe : ∀ p : V3, ‖p‖ ^ 2 = ⟪n, p⟫ ^ 2 + ⟪t1, p⟫ ^ 2 + ⟪t2, p⟫ ^ 2)
    (κ : V4 → ℝ) (hκ0 : ∀ X, 0 ≤ κ X)
    (hAB : ∀ᵐ X, ∀ i, ‖Acoef g i X‖ ≤ (g X * g X).re * κ X ∧
      ‖Bcoef g i X‖ ≤ (g X * g X).re * κ X)
    (hmom : Integrable (fun X => (g X * g X).re * (1 + κ X) ^ 10))
    (ψe : ιe → V3 → ℂ) (ψd : ιd → V3 → ℂ)
    (hψe : ∀ i, MemLp (ψe i) 2) (hψd : ∀ j, MemLp (ψd j) 2)
    (hone : ∀ i i', ∫ p, conj (ψe i p) * ψe i' p = if i = i' then 1 else 0)
    (hond : ∀ j j', ∫ p, conj (ψd j p) * ψd j' p = if j = j' then 1 else 0)
    (hme : ∀ i, Integrable (fun p => ‖ψe i p‖ ^ 2 * (1 + ‖p‖) ^ 3))
    (hmd : ∀ j, Integrable (fun p => ‖ψd j p‖ ^ 2 * (1 + ‖p‖) ^ 3)) :
    -((r ^ 4)⁻¹ * Kbar g n t1 t2 κ)
      ≤ (ρ.ω (S.stress (Amat (Fw n t1 t2 (gr r hr g)) m n ψe)
          (Amat (Fw n t1 t2 (gr r hr g)) m n ψd)
          (Bmat (Fw n t1 t2 (gr r hr g)) m n ψe ψd))).re := by
  set c : ℝ := max 1 (r ^ 2)⁻¹ with hc
  have hc1 : 1 ≤ c := le_max_left _ _
  have hc2 : (r ^ 2)⁻¹ ≤ c := le_max_right _ _
  set κr : V4 → ℝ := fun X => c * (1 + κ (r⁻¹ • X)) - 1 with hκr
  have hκr0 : ∀ X, 0 ≤ κr X := by
    intro X; simp only [hκr]; nlinarith [hκ0 (r⁻¹ • X)]
  have hqmp := Measure.quasiMeasurePreserving_smul (μ := (volume : Measure V4))
    (inv_ne_zero hr.ne')
  have hAB' := hqmp.ae hAB
  have hABr : ∀ᵐ X, ∀ i, ‖Acoef (gr r hr g) i X‖ ≤ (gr r hr g X * gr r hr g X).re * κr X ∧
      ‖Bcoef (gr r hr g) i X‖ ≤ (gr r hr g X * gr r hr g X).re * κr X := by
    filter_upwards [hAB'] with X hX i
    have hw0 := w_nonneg g hg (r⁻¹ • X)
    have hk := hκ0 (r⁻¹ • X)
    have key : ∀ a : ℝ, a ≤ (g (r⁻¹ • X) * g (r⁻¹ • X)).re * κ (r⁻¹ • X) →
        (r ^ 6)⁻¹ * a ≤ (r ^ 4)⁻¹ * (g (r⁻¹ • X) * g (r⁻¹ • X)).re * κr X := by
      intro a ha
      have e6 : (r ^ 6)⁻¹ = (r ^ 4)⁻¹ * (r ^ 2)⁻¹ := by
        rw [← mul_inv, ← pow_add]
      have hk2 : (r ^ 2)⁻¹ * κ (r⁻¹ • X) ≤ κr X := by
        simp only [hκr]; nlinarith
      have h4 : 0 ≤ (r ^ 4)⁻¹ := by positivity
      have h2 : 0 ≤ (r ^ 2)⁻¹ := by positivity
      calc (r ^ 6)⁻¹ * a ≤ (r ^ 6)⁻¹ * ((g (r⁻¹ • X) * g (r⁻¹ • X)).re * κ (r⁻¹ • X)) :=
            mul_le_mul_of_nonneg_left ha (by positivity)
        _ = (r ^ 4)⁻¹ * (g (r⁻¹ • X) * g (r⁻¹ • X)).re * ((r ^ 2)⁻¹ * κ (r⁻¹ • X)) := by
            rw [e6]; ring
        _ ≤ _ := mul_le_mul_of_nonneg_left hk2 (mul_nonneg h4 hw0)
    have hn6 : ∀ z : ℂ, ‖(((r ^ 6)⁻¹ : ℝ) : ℂ) * z‖ = (r ^ 6)⁻¹ * ‖z‖ := by
      intro z
      rw [norm_mul, Complex.norm_real, Real.norm_of_nonneg (by positivity)]
    rw [Acoef_gr, Bcoef_gr, w_gr, hn6, hn6]
    exact ⟨key _ (hX i).1, key _ (hX i).2⟩
  have hmomr : Integrable (fun X => (gr r hr g X * gr r hr g X).re * (1 + κr X) ^ 10) := by
    have h := (hmom.comp_smul (inv_ne_zero hr.ne')).const_mul ((r ^ 4)⁻¹ * c ^ 10)
    refine h.congr (ae_of_all _ fun X => ?_)
    simp only [w_gr, hκr]
    ring
  have hth := thm1_full (gr r hr g) m n t1 t2 S ρ (gr_real g r hr hg) hm hn hframe κr hκr0
    hABr hmomr ψe ψd hψe hψd hone hond hme hmd
  have hC : Cint g (r * m) n t1 t2 ≤ Kbar g n t1 t2 κ :=
    C_le_uniform g (r * m) n t1 t2 hg (mul_pos hr hm) hrm hn hframe κ hκ0 hAB hmom
  have hD := C_dilate r hr g m n t1 t2
  have hCr : Cint (gr r hr g) m n t1 t2 ≤ (r ^ 4)⁻¹ * Kbar g n t1 t2 κ := by
    rw [hD]; exact mul_le_mul_of_nonneg_left hC (by positivity)
  have e : Cint (gr r hr g) m n t1 t2 = ∫ θ, (max (sw (gr r hr g) m θ) 0
      * (∫ p, ‖Vd (gr r hr g) m n t1 t2 θ p‖ ^ 2)
      + max (-sw (gr r hr g) m θ) 0 * (∫ p, ‖Ve (gr r hr g) m n t1 t2 θ p‖ ^ 2))
      ∂(volume.prod volume) := rfl
  rw [← e] at hth
  linarith

end Rate

end FNE.PaperIIThm1Link
