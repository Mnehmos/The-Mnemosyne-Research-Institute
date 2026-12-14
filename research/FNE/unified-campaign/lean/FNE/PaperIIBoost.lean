import Mathlib.MeasureTheory.Function.JacobianOneDim
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Analysis.SpecialFunctions.Pow.Deriv
import FNE.PaperIIKernel

/-! # Paper II: light-cone boosts on a mass-shell line

For transverse mass `μ > 0` let `E(x) = √(μ + x²)`. The boost `phi μ c` rescales the
light-cone coordinates `E + x ↦ c(E + x)` and `E - x ↦ (E - x)/c`. We prove that it is a
bijection with inverse `phi μ c⁻¹`, that its derivative is `E(phi x)/E(x)`, and that the
invariant measure `dx/E` is preserved (`lintegral_phi`). The 3D boost `Bc` along a unit
vector preserves `d³p/E_p` (`lintegral_Bc`) and maps `E_p` to `E_{Bc p}` = boosted energy. -/

open MeasureTheory Real

noncomputable section

namespace FNE.Boost

/-- Energy on the line of fixed transverse mass μ: √(μ + x²). -/
def Eμ (μ x : ℝ) : ℝ := √(μ + x ^ 2)

/-- Light-cone boost of the longitudinal momentum: E + x ↦ c(E + x), E - x ↦ (E - x)/c. -/
def phi (μ c x : ℝ) : ℝ := (c * (Eμ μ x + x) - (Eμ μ x - x) / c) / 2

/-- The boosted energy. -/
def Psi (μ c x : ℝ) : ℝ := (c * (Eμ μ x + x) + (Eμ μ x - x) / c) / 2

variable {μ c : ℝ}

lemma Eμ_sq (hμ : 0 < μ) (x : ℝ) : Eμ μ x ^ 2 = μ + x ^ 2 :=
  Real.sq_sqrt (by positivity)

lemma Eμ_pos (hμ : 0 < μ) (x : ℝ) : 0 < Eμ μ x := Real.sqrt_pos.2 (by positivity)

lemma Eμ_add_pos (hμ : 0 < μ) (x : ℝ) : 0 < Eμ μ x + x := by
  have h := Eμ_sq hμ x; have h0 := Eμ_pos hμ x
  nlinarith [sq_nonneg (Eμ μ x - x), sq_abs x, abs_nonneg x, neg_abs_le x]

lemma Eμ_sub_pos (hμ : 0 < μ) (x : ℝ) : 0 < Eμ μ x - x := by
  have h := Eμ_sq hμ x; have h0 := Eμ_pos hμ x
  nlinarith [sq_nonneg (Eμ μ x + x), le_abs_self x, abs_nonneg x]

lemma Psi_pos (hμ : 0 < μ) (hc : 0 < c) (x : ℝ) : 0 < Psi μ c x := by
  unfold Psi
  have := Eμ_add_pos hμ x; have := Eμ_sub_pos hμ x
  positivity

lemma Eμ_phi (hμ : 0 < μ) (hc : 0 < c) (x : ℝ) : Eμ μ (phi μ c x) = Psi μ c x := by
  have hP := Psi_pos hμ hc x
  have hprod : (Eμ μ x + x) * (Eμ μ x - x) = μ := by
    have := Eμ_sq hμ x; nlinarith
  have hsq : μ + phi μ c x ^ 2 = Psi μ c x ^ 2 := by
    unfold phi Psi
    have hc0 : c ≠ 0 := hc.ne'
    field_simp
    nlinarith [hprod]
  unfold Eμ; rw [hsq, Real.sqrt_sq hP.le]

lemma phi_add (hμ : 0 < μ) (hc : 0 < c) (x : ℝ) :
    Eμ μ (phi μ c x) + phi μ c x = c * (Eμ μ x + x) := by
  rw [Eμ_phi hμ hc]; unfold Psi phi; ring

lemma phi_sub (hμ : 0 < μ) (hc : 0 < c) (x : ℝ) :
    Eμ μ (phi μ c x) - phi μ c x = (Eμ μ x - x) / c := by
  rw [Eμ_phi hμ hc]; unfold Psi phi; ring

lemma phi_inv (hμ : 0 < μ) (hc : 0 < c) (x : ℝ) : phi μ c⁻¹ (phi μ c x) = x := by
  have h1 := phi_add hμ hc x
  have h2 := phi_sub hμ hc x
  unfold phi at *
  rw [h1, h2]
  field_simp
  ring

lemma hasDerivAt_Eμ (hμ : 0 < μ) (x : ℝ) : HasDerivAt (Eμ μ) (x / Eμ μ x) x := by
  have h : HasDerivAt (fun y => μ + y ^ 2) (2 * x) x := by
    simpa using (hasDerivAt_pow 2 x).const_add μ
  have := h.sqrt (by positivity : μ + x ^ 2 ≠ 0)
  unfold Eμ
  convert this using 1
  ring

lemma hasDerivAt_phi (hμ : 0 < μ) (hc : 0 < c) (x : ℝ) :
    HasDerivAt (phi μ c) (Psi μ c x / Eμ μ x) x := by
  have hE := hasDerivAt_Eμ hμ x
  have h0 := (Eμ_pos hμ x).ne'
  have h := ((((hE.add (hasDerivAt_id' x)).const_mul c).sub
    ((hE.sub (hasDerivAt_id' x)).div_const c)).div_const 2)
  refine h.congr_deriv ?_
  unfold Psi
  field_simp
  ring

/-- **The boost preserves dx/E on each line.** -/
theorem lintegral_phi (hμ : 0 < μ) (hc : 0 < c) (g : ℝ → ENNReal) :
    ∫⁻ x, g (phi μ c x) * ENNReal.ofReal (Eμ μ x)⁻¹ = ∫⁻ x, g x * ENNReal.ofReal (Eμ μ x)⁻¹ := by
  have himg : phi μ c '' Set.univ = Set.univ := by
    refine Set.eq_univ_of_forall fun y => ⟨phi μ c⁻¹ y, trivial, ?_⟩
    have := phi_inv hμ (inv_pos.2 hc) y
    rwa [inv_inv] at this
  have hinj : Set.InjOn (phi μ c) Set.univ := fun x _ y _ hxy => by
    have := congrArg (phi μ c⁻¹) hxy
    rwa [phi_inv hμ hc, phi_inv hμ hc] at this
  have key := lintegral_image_eq_lintegral_abs_deriv_mul MeasurableSet.univ
    (fun x _ => (hasDerivAt_phi hμ hc x).hasDerivWithinAt) hinj
    (fun y => g y * ENNReal.ofReal (Eμ μ y)⁻¹)
  rw [himg] at key
  simp only [Measure.restrict_univ] at key
  rw [key]
  refine lintegral_congr fun x => ?_
  have hP := Psi_pos hμ hc x
  have hE := Eμ_pos hμ x
  rw [Eμ_phi hμ hc, abs_of_pos (div_pos hP hE), mul_left_comm,
    ← ENNReal.ofReal_mul (div_pos hP hE).le]
  congr 2
  field_simp

/-! ## The three-dimensional boost

With an orthonormal basis `b` with `b 0 = e`, momentum splits as longitudinal `x` and
transverse `q`; the boost acts on `x` only, with transverse mass `m² + |q|²`. -/

open FNE.PaperIIKernel
open scoped InnerProductSpace RealInnerProductSpace

/-- Boost along the unit vector `e` with light-cone factor `c`, acting on momenta. -/
def Bc (m : ℝ) (e : V3) (c : ℝ) (p : V3) : V3 :=
  p + (phi (m ^ 2 + ‖p‖ ^ 2 - ⟪e, p⟫ ^ 2) c ⟪e, p⟫ - ⟪e, p⟫) • e

/-- Coordinates adapted to an orthonormal basis: longitudinal `x`, transverse `q`. -/
def Tc (b : OrthonormalBasis (Fin 3) ℝ V3) (z : ℝ × (Fin 2 → ℝ)) : V3 :=
  b.repr.symm (WithLp.toLp 2 ((MeasurableEquiv.piFinSuccAbove (fun _ => ℝ) 0).symm z))

lemma Tc_mp (b : OrthonormalBasis (Fin 3) ℝ V3) : MeasurePreserving (Tc b) := by
  have h1 := (volume_preserving_piFinSuccAbove (fun _ : Fin 3 => ℝ) 0).symm
  exact b.measurePreserving_repr_symm.comp ((PiLp.volume_preserving_toLp (Fin 3)).comp h1)

lemma Tc_coord (b : OrthonormalBasis (Fin 3) ℝ V3) (x : ℝ) (q : Fin 2 → ℝ) :
    b.repr (Tc b (x, q)) = WithLp.toLp 2 (Fin.cons x q : Fin 3 → ℝ) := by
  unfold Tc
  rw [LinearIsometryEquiv.apply_symm_apply]
  congr 1
  ext i
  refine Fin.cases ?_ (fun j => ?_) i <;> simp [MeasurableEquiv.piFinSuccAbove]

lemma inner_Tc (b : OrthonormalBasis (Fin 3) ℝ V3) (x : ℝ) (q : Fin 2 → ℝ) :
    ⟪b 0, Tc b (x, q)⟫ = x := by
  rw [← b.repr_apply_apply, Tc_coord]; rfl

lemma norm_Tc (b : OrthonormalBasis (Fin 3) ℝ V3) (x : ℝ) (q : Fin 2 → ℝ) :
    ‖Tc b (x, q)‖ ^ 2 = x ^ 2 + (q 0 ^ 2 + q 1 ^ 2) := by
  rw [← b.repr.norm_map, Tc_coord, EuclideanSpace.norm_sq_eq, Fin.sum_univ_three]
  have h1 : (Fin.cons x q : Fin 3 → ℝ) 1 = q 0 := rfl
  have h2 : (Fin.cons x q : Fin 3 → ℝ) 2 = q 1 := rfl
  have h0 : (Fin.cons x q : Fin 3 → ℝ) 0 = x := rfl
  simp only [Real.norm_eq_abs, sq_abs]
  rw [h0, h1, h2]; ring

lemma Tc_shift (b : OrthonormalBasis (Fin 3) ℝ V3) (x x' : ℝ) (q : Fin 2 → ℝ) :
    Tc b (x', q) = Tc b (x, q) + (x' - x) • b 0 := by
  apply b.repr.injective
  classical
  rw [map_add, map_smul, b.repr_self, Tc_coord, Tc_coord]
  ext i
  refine Fin.cases ?_ (fun j => ?_) i
  · simp
  · simp

lemma exists_basis (e : V3) (he : ‖e‖ = 1) :
    ∃ b : OrthonormalBasis (Fin 3) ℝ V3, b 0 = e := by
  have hv : Orthonormal ℝ (({0} : Set (Fin 3)).domRestrict (fun _ : Fin 3 => e)) :=
    ⟨fun _ => he, fun i j hij => absurd (Subsingleton.elim i j) hij⟩
  obtain ⟨b, hb⟩ := hv.exists_orthonormalBasis_extension_of_card_eq (by simp)
  exact ⟨b, hb 0 rfl⟩

lemma Bc_Tc (m c : ℝ) (b : OrthonormalBasis (Fin 3) ℝ V3) (x : ℝ) (q : Fin 2 → ℝ) :
    Bc m (b 0) c (Tc b (x, q)) = Tc b (phi (m ^ 2 + (q 0 ^ 2 + q 1 ^ 2)) c x, q) := by
  unfold Bc
  have h : m ^ 2 + (x ^ 2 + (q 0 ^ 2 + q 1 ^ 2)) - x ^ 2 = m ^ 2 + (q 0 ^ 2 + q 1 ^ 2) := by ring
  rw [inner_Tc, norm_Tc, h, Tc_shift b x (phi (m ^ 2 + (q 0 ^ 2 + q 1 ^ 2)) c x)]

lemma En_Tc (m : ℝ) (b : OrthonormalBasis (Fin 3) ℝ V3) (x : ℝ) (q : Fin 2 → ℝ) :
    En m (Tc b (x, q)) = Eμ (m ^ 2 + (q 0 ^ 2 + q 1 ^ 2)) x := by
  unfold En Eμ; rw [norm_Tc]; ring_nf

lemma continuous_Bc (m c : ℝ) (e : V3) : Continuous (Bc m e c) := by
  unfold Bc phi Eμ
  fun_prop

/-- **The boost preserves the invariant measure `d³p / E_p`.** -/
theorem lintegral_Bc (m c : ℝ) (e : V3) (hm : 0 < m) (hc : 0 < c) (he : ‖e‖ = 1)
    (f : V3 → ENNReal) (hf : Measurable f) :
    ∫⁻ p, f (Bc m e c p) * ENNReal.ofReal (En m p)⁻¹
      = ∫⁻ p, f p * ENNReal.ofReal (En m p)⁻¹ := by
  obtain ⟨b, rfl⟩ := exists_basis e he
  have hE : Measurable (fun p => ENNReal.ofReal (En m p)⁻¹) := by
    unfold En; fun_prop
  have hL : Measurable (fun p => f (Bc m (b 0) c p) * ENNReal.ofReal (En m p)⁻¹) :=
    (hf.comp (continuous_Bc m c _).measurable).mul hE
  have hR : Measurable (fun p => f p * ENNReal.ofReal (En m p)⁻¹) := hf.mul hE
  have hT := Tc_mp b
  rw [← hT.lintegral_comp hL, ← hT.lintegral_comp hR]
  have hTm : Measurable (Tc b) := hT.measurable
  rw [Measure.volume_eq_prod,
    lintegral_prod_symm (fun a => f (Bc m (b 0) c (Tc b a)) * ENNReal.ofReal (En m (Tc b a))⁻¹)
      ((hL.comp hTm).aemeasurable),
    lintegral_prod_symm (fun a => f (Tc b a) * ENNReal.ofReal (En m (Tc b a))⁻¹)
      ((hR.comp hTm).aemeasurable)]
  refine lintegral_congr fun q => ?_
  have hμ : 0 < m ^ 2 + (q 0 ^ 2 + q 1 ^ 2) := by positivity
  simp only [Bc_Tc, En_Tc]
  exact lintegral_phi hμ hc (fun x => f (Tc b (x, q)))

end FNE.Boost
