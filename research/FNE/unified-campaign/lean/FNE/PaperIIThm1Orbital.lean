import FNE.PaperIIThm1Conv

/-
FNE Paper II (2.5), Theorem 1: per-orbital convergence (session S033).

For orbitals with a finite third energy moment, ∫ |ψ(p)|² (1 + |p|)³ dp < ∞, the weighted overlap
integrals ∫ |w S(θ)| (∫ |ψ| |V_θ|)² dθ are finite for both the electron and the positron windows
(`hK_Ve`, `hK_Vd`). Ingredients: a pointwise envelope |w S(X, ξ)| ≤ (1 + |ξ|)³ G(X) with G
integrable (`sw_le`, `Genv_integrable`), a linear left inverse of the mass-shell map with
|p − L ξ| ≤ 5 |Pt(P4 p) − ξ| (`dist_Lmap`), a uniform Schwartz integral bound along such maps
(`unif_int`), weighted Cauchy–Schwarz (`wcs`) and a shifted moment bound (`shift_int`).
Consequence `thm1_moment`: Theorem 1 holds for such orbitals with the finiteness of the constant C
as the only remaining assumption.
-/

open MeasureTheory Real ComplexConjugate
open scoped FourierTransform RealInnerProductSpace

noncomputable section
set_option linter.unusedSectionVars false

namespace FNE.PaperIIThm1Link
open FNE.PaperIIKernel FNE.PaperIIThm1Fourier LineDeriv

section SwBound
variable {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V] [FiniteDimensional ℝ V]
  [MeasurableSpace V] [BorelSpace V] (g : SchwartzMap V ℂ)

lemma aux_poly {a b R A B C : ℝ} (e1 : a ≤ R) (e2 : b ≤ R) (ha : 0 ≤ a) (hb : 0 ≤ b) (hA : 0 ≤ A)
    (hB : 0 ≤ B) (hC : 0 ≤ C) (hR : 1 ≤ R) :
    a * b * b * A + a * B + b * C ≤ R ^ 3 * (A + B + C) := by
  have hR3 : R ≤ R ^ 3 := by
    nlinarith [mul_nonneg (mul_nonneg (by linarith : (0:ℝ) ≤ R) (by linarith : 0 ≤ R - 1))
      (by linarith : (0:ℝ) ≤ R + 1)]
  have t1 : a * b * b ≤ R ^ 3 := by
    have : a * b * b ≤ R * R * R :=
      mul_le_mul (mul_le_mul e1 e2 hb (by linarith)) e2 hb (by positivity)
    nlinarith
  nlinarith [mul_le_mul_of_nonneg_right t1 hA, mul_le_mul_of_nonneg_right (e1.trans hR3) hB,
    mul_le_mul_of_nonneg_right (e2.trans hR3) hC]

/-- X-side envelope of the windowed multiplier. -/
def Genv {ι : Type*} (s : Finset ι) (b : ι → V) (be : V) (μ0 : ℝ) (x : V) : ℝ :=
  μ0 * ‖g x * g x‖ + ∑ i ∈ s, (‖g x * g x‖
    + ‖(wD g (b i) (b i) x / 4 - wV g (b i) (b i) x) / (4 * π ^ 2 : ℂ)‖
    + ‖(wD g be (b i) x / 2 + 2 * wV g be (b i) x) / (4 * π ^ 2 : ℂ)‖)

lemma norm_wS_le {ι : Type*} (s : Finset ι) (c : ι → ℝ) (b : ι → V) (be : V) (μ0 : ℝ)
    (hμ : 0 ≤ μ0) (hc : ∀ i, |c i| ≤ 1) (hb : ∀ i, ‖b i‖ ≤ 1) (hbe : ‖be‖ ≤ 1) (x ξ : V) :
    ‖wS g s c b be μ0 x ξ‖ ≤ (1 + ‖ξ‖) ^ 3 * Genv g s b be μ0 x := by
  set R := 1 + ‖ξ‖ with hR
  have hR1 : 1 ≤ R := by simp [hR]
  have hip : ∀ v : V, ‖v‖ ≤ 1 → ‖((⟪ξ, v⟫ : ℝ) : ℂ)‖ ≤ R := fun v hv => by
    rw [Complex.norm_real, Real.norm_eq_abs]
    calc |⟪ξ, v⟫| ≤ ‖ξ‖ * ‖v‖ := abs_real_inner_le_norm ξ v
      _ ≤ ‖ξ‖ * 1 := mul_le_mul_of_nonneg_left hv (norm_nonneg _)
      _ ≤ R := by simp [hR]
  have hR3 : R ≤ R ^ 3 := by
    nlinarith [mul_nonneg (mul_nonneg (by linarith : (0:ℝ) ≤ R) (by linarith : 0 ≤ R - 1))
      (by linarith : (0:ℝ) ≤ R + 1)]
  unfold wS Genv
  rw [mul_add, Finset.mul_sum]
  refine (norm_add_le _ _).trans (add_le_add ?_ ((norm_sum_le _ _).trans
    (Finset.sum_le_sum fun i _ => ?_)))
  · rw [norm_mul, norm_mul, Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg hμ]
    have := hip be hbe
    have h0 : 0 ≤ ‖g x * g x‖ := norm_nonneg _
    nlinarith [mul_le_mul_of_nonneg_left this hμ, mul_nonneg hμ h0]
  · rw [norm_mul, Complex.norm_real, Real.norm_eq_abs]
    have hci := hc i
    have e1 := hip be hbe
    have e2 := hip (b i) (hb i)
    generalize ((⟪ξ, be⟫ : ℝ) : ℂ) = u at e1 ⊢
    generalize ((⟪ξ, b i⟫ : ℝ) : ℂ) = v at e2 ⊢
    generalize g x * g x = G0
    generalize (wD g (b i) (b i) x / 4 - wV g (b i) (b i) x) / (4 * π ^ 2 : ℂ) = G1
    generalize (wD g be (b i) x / 2 + 2 * wV g be (b i) x) / (4 * π ^ 2 : ℂ) = G2
    have key : ‖u * v * v * G0 + u * G1 - v * G2‖ ≤ R ^ 3 * (‖G0‖ + ‖G1‖ + ‖G2‖) := by
      refine (norm_sub_le _ _).trans ((add_le_add (norm_add_le _ _) le_rfl).trans ?_)
      simp only [norm_mul]
      exact aux_poly e1 e2 (norm_nonneg _) (norm_nonneg _) (norm_nonneg _) (norm_nonneg _)
        (norm_nonneg _) hR1
    calc |c i| * _ ≤ 1 * (R ^ 3 * (‖G0‖ + ‖G1‖ + ‖G2‖)) :=
          mul_le_mul hci key (norm_nonneg _) zero_le_one
      _ = R ^ 3 * (‖G0‖ + ‖G1‖ + ‖G2‖) := one_mul _

lemma int_d0 {f : V → ℂ} (h : Integrable fun x => f x * (𝐞 ⟪x, (0 : V)⟫ : ℂ)) :
    Integrable f := by simpa using h

lemma Genv_integrable {ι : Type*} (s : Finset ι) (b : ι → V) (be : V) (μ0 : ℝ) :
    Integrable (Genv g s b be μ0) := by
  have h0 : Integrable fun x => g x * g x := int_d0 (integrable_mul_char g g 0)
  unfold Genv
  refine (h0.norm.const_mul μ0).add (integrable_finsetSum _ fun i _ => ?_)
  exact (h0.norm.add (int_d0 (integrable_XA g (b i) 0)).norm).add
    (int_d0 (integrable_XB g (b i) be 0)).norm

lemma Genv_nonneg {ι : Type*} (s : Finset ι) (b : ι → V) (be : V) (μ0 : ℝ) (hμ : 0 ≤ μ0) (x : V) :
    0 ≤ Genv g s b be μ0 x := by
  unfold Genv; positivity

end SwBound

section SwV4
variable (g : SchwartzMap V4 ℂ) (m : ℝ)

/-- The windowed multiplier is bounded by an integrable X-envelope times (1 + |ξ|)³. -/
lemma sw_le (θ : V4 × V4) :
    |sw g m θ| ≤ (1 + ‖θ.2‖) ^ 3 * Genv g Finset.univ bs be (m ^ 2 / 4) θ.1 := by
  refine (Complex.abs_re_le_norm _).trans (norm_wS_le g _ _ _ _ _ (by positivity) (fun i => ?_)
    (fun i => ?_) (by simp [be]) θ.1 θ.2)
  · fin_cases i <;> simp [cs, abs_of_pos] <;> norm_num
  · fin_cases i <;> simp [bs]

end SwV4

section Lmap
variable (m : ℝ) (n t1 t2 : V3)

/-- Linear left inverse of the light-cone embedding: v ↦ (v0 − 2 v1) n + v2 t1 + v3 t2. -/
def Lmap (v : V4) : V3 := (v 0 - 2 * v 1) • n + v 2 • t1 + v 3 • t2

lemma Lmap_sub (v w : V4) : Lmap n t1 t2 (v - w) = Lmap n t1 t2 v - Lmap n t1 t2 w := by
  simp only [Lmap, PiLp.sub_apply, sub_smul, smul_sub]; module

lemma frame_expand (hframe : ∀ p : V3, ‖p‖ ^ 2 = ⟪n, p⟫ ^ 2 + ⟪t1, p⟫ ^ 2 + ⟪t2, p⟫ ^ 2) (p : V3) :
    ⟪n, p⟫ • n + ⟪t1, p⟫ • t1 + ⟪t2, p⟫ • t2 = p := by
  have hpol : ∀ q : V3, ⟪p, q⟫ = ⟪n, p⟫ * ⟪n, q⟫ + ⟪t1, p⟫ * ⟪t1, q⟫ + ⟪t2, p⟫ * ⟪t2, q⟫ := by
    intro q
    have h1 := hframe (p + q)
    have h2 := hframe p
    have h3 := hframe q
    rw [norm_add_sq_real, inner_add_right, inner_add_right, inner_add_right] at h1
    nlinarith
  set r := p - (⟪n, p⟫ • n + ⟪t1, p⟫ • t1 + ⟪t2, p⟫ • t2) with hr
  have hr0 : ⟪r, r⟫ = 0 := by
    have : ∀ q : V3, ⟪r, q⟫ = 0 := fun q => by
      rw [hr, inner_sub_left, inner_add_left, inner_add_left, real_inner_smul_left,
        real_inner_smul_left, real_inner_smul_left, hpol q]; ring
    exact this r
  have : r = 0 := inner_self_eq_zero.1 hr0
  rw [hr, sub_eq_zero] at this
  exact this.symm

lemma Lmap_Pt (hframe : ∀ p : V3, ‖p‖ ^ 2 = ⟪n, p⟫ ^ 2 + ⟪t1, p⟫ ^ 2 + ⟪t2, p⟫ ^ 2) (p : V3) :
    Lmap n t1 t2 (Pt n t1 t2 (P4 m p)) = p := by
  have e : (Pt n t1 t2 (P4 m p)) 0 - 2 * (Pt n t1 t2 (P4 m p)) 1 = ⟪n, p⟫ := by
    simp [Pt, P4]; ring
  rw [Lmap, e]
  simpa [Pt, P4] using frame_expand n t1 t2 hframe p

lemma frame_norm_le (hframe : ∀ p : V3, ‖p‖ ^ 2 = ⟪n, p⟫ ^ 2 + ⟪t1, p⟫ ^ 2 + ⟪t2, p⟫ ^ 2) :
    ‖t1‖ ≤ 1 ∧ ‖t2‖ ≤ 1 := by
  have a := hframe t1
  have b := hframe t2
  rw [real_inner_self_eq_norm_sq] at a b
  constructor
  · nlinarith [sq_nonneg ⟪n, t1⟫, sq_nonneg ⟪t2, t1⟫, norm_nonneg t1, sq_nonneg (‖t1‖ - 1)]
  · nlinarith [sq_nonneg ⟪n, t2⟫, sq_nonneg ⟪t1, t2⟫, norm_nonneg t2, sq_nonneg (‖t2‖ - 1)]

lemma norm_Lmap_le (hn : ‖n‖ = 1)
    (hframe : ∀ p : V3, ‖p‖ ^ 2 = ⟪n, p⟫ ^ 2 + ⟪t1, p⟫ ^ 2 + ⟪t2, p⟫ ^ 2) (v : V4) :
    ‖Lmap n t1 t2 v‖ ≤ 5 * ‖v‖ := by
  obtain ⟨h1, h2⟩ := frame_norm_le n t1 t2 hframe
  have c0 := PiLp.norm_apply_le v 0
  have c1 := PiLp.norm_apply_le v 1
  have c2 := PiLp.norm_apply_le v 2
  have c3 := PiLp.norm_apply_le v 3
  simp only [Real.norm_eq_abs] at c0 c1 c2 c3
  unfold Lmap
  refine (norm_add_le _ _).trans ((add_le_add (norm_add_le _ _) le_rfl).trans ?_)
  simp only [norm_smul, Real.norm_eq_abs, hn, mul_one]
  have d1 : |v 0 - 2 * v 1| ≤ |v 0| + 2 * |v 1| := by
    have := abs_sub (v 0) (2 * v 1); rw [abs_mul, abs_two] at this; exact this
  have e2 : |v 2| * ‖t1‖ ≤ |v 2| := mul_le_of_le_one_right (abs_nonneg _) h1
  have e3 : |v 3| * ‖t2‖ ≤ |v 3| := mul_le_of_le_one_right (abs_nonneg _) h2
  linarith

/-- The key distance bound: |p − L ξ| ≤ 5 |Pt(P4 p) − ξ|. -/
lemma dist_Lmap (hn : ‖n‖ = 1)
    (hframe : ∀ p : V3, ‖p‖ ^ 2 = ⟪n, p⟫ ^ 2 + ⟪t1, p⟫ ^ 2 + ⟪t2, p⟫ ^ 2) (p : V3) (ξ : V4) :
    ‖p - Lmap n t1 t2 ξ‖ ≤ 5 * ‖Pt n t1 t2 (P4 m p) - ξ‖ := by
  have := norm_Lmap_le n t1 t2 hn hframe (Pt n t1 t2 (P4 m p) - ξ)
  rwa [Lmap_sub, Lmap_Pt m n t1 t2 hframe] at this

end Lmap

section Analytic

lemma rpow_neg_eq (x : ℝ) (hx : 0 < x) (k : ℕ) : x ^ (-(k : ℝ)) = 1 / x ^ k := by
  rw [Real.rpow_neg hx.le, Real.rpow_natCast, one_div]

/-- Uniform bound for integrals of a Schwartz function along a map that controls distances. -/
lemma unif_int (f : SchwartzMap V4 ℂ) :
    ∃ B, ∀ (y : V3 → V4) (c : V3), AEStronglyMeasurable (fun p => f (y p)) →
      (∀ p, ‖p - c‖ ≤ 5 * ‖y p‖) →
      Integrable (fun p => ‖f (y p)‖) ∧ ∫ p, ‖f (y p)‖ ≤ B := by
  obtain ⟨C, hC, h⟩ := schwartz_decay f 4
  have hI : Integrable (fun p : V3 => (1 + ‖p‖) ^ (-((4 : ℕ) : ℝ))) :=
    integrable_one_add_norm (by simp; norm_num)
  refine ⟨625 * C * ∫ p : V3, (1 + ‖p‖) ^ (-((4 : ℕ) : ℝ)), fun y c hm hy => ?_⟩
  have hb : ∀ p, ‖f (y p)‖ ≤ 625 * C * (1 + ‖p - c‖) ^ (-((4 : ℕ) : ℝ)) := fun p => by
    have h1 : 0 < 1 + ‖p - c‖ := by positivity
    rw [rpow_neg_eq _ h1]
    have h2 : 1 + ‖p - c‖ ≤ 5 * (1 + ‖y p‖) := by linarith [hy p]
    have h3 : (1 + ‖p - c‖) ^ 4 ≤ 625 * (1 + ‖y p‖) ^ 4 := by
      calc (1 + ‖p - c‖) ^ 4 ≤ (5 * (1 + ‖y p‖)) ^ 4 := pow_le_pow_left₀ h1.le h2 4
        _ = 625 * (1 + ‖y p‖) ^ 4 := by ring
    have h4 := h (y p)
    rw [mul_one_div, le_div_iff₀ (by positivity)]
    nlinarith [norm_nonneg (f (y p)), pow_pos h1 4,
      mul_le_mul_of_nonneg_left h3 (norm_nonneg (f (y p)))]
  have hIc : Integrable (fun p : V3 => (1 + ‖p - c‖) ^ (-((4 : ℕ) : ℝ))) := hI.comp_sub_right c
  have hint : Integrable (fun p => ‖f (y p)‖) :=
    (hIc.const_mul (625 * C)).mono' hm.norm (Filter.Eventually.of_forall fun p => by
      rw [Real.norm_eq_abs, abs_of_nonneg (norm_nonneg _)]; exact hb p)
  refine ⟨hint, ?_⟩
  calc ∫ p, ‖f (y p)‖ ≤ ∫ p, 625 * C * (1 + ‖p - c‖) ^ (-((4 : ℕ) : ℝ)) :=
        integral_mono hint (hIc.const_mul _) hb
    _ = 625 * C * ∫ p : V3, (1 + ‖p‖) ^ (-((4 : ℕ) : ℝ)) := by
        rw [integral_const_mul,
          integral_sub_right_eq_self (μ := volume) (fun p : V3 => (1 + ‖p‖) ^ (-((4 : ℕ) : ℝ))) c]

/-- Weighted Cauchy–Schwarz: (∫ a b)² ≤ (∫ a² b)(∫ b) for a, b ≥ 0. -/
lemma wcs {α : Type*} [MeasurableSpace α] {μ : Measure α} (a b : α → ℝ) (ha : ∀ x, 0 ≤ a x)
    (hb : ∀ x, 0 ≤ b x) (h1 : Integrable (fun x => a x * b x) μ)
    (h2 : Integrable (fun x => a x ^ 2 * b x) μ) (h3 : Integrable b μ) :
    (∫ x, a x * b x ∂μ) ^ 2 ≤ (∫ x, a x ^ 2 * b x ∂μ) * ∫ x, b x ∂μ := by
  set I := ∫ x, a x * b x ∂μ
  set I1 := ∫ x, a x ^ 2 * b x ∂μ
  set I2 := ∫ x, b x ∂μ
  have hI : 0 ≤ I := integral_nonneg fun x => mul_nonneg (ha x) (hb x)
  have hI1 : 0 ≤ I1 := integral_nonneg fun x => mul_nonneg (sq_nonneg _) (hb x)
  have hI2 : 0 ≤ I2 := integral_nonneg hb
  have key : ∀ t : ℝ, 2 * t * I ≤ t ^ 2 * I1 + I2 := fun t => by
    have : ∫ x, 2 * t * (a x * b x) ∂μ ≤ ∫ x, (t ^ 2 * (a x ^ 2 * b x) + b x) ∂μ :=
      integral_mono (h1.const_mul _) ((h2.const_mul _).add h3) fun x => by
        nlinarith [mul_nonneg (sq_nonneg (t * a x - 1)) (hb x)]
    rwa [integral_const_mul, integral_add (h2.const_mul _) h3, integral_const_mul] at this
  rcases hI1.lt_or_eq with hpos | hzero
  · have := key (I / I1)
    have e : 2 * (I / I1) * I = I ^ 2 / I1 * 2 := by ring
    have e2 : (I / I1) ^ 2 * I1 = I ^ 2 / I1 := by field_simp
    rw [e, e2] at this
    have : I ^ 2 / I1 ≤ I2 := by linarith
    rwa [div_le_iff₀ hpos, mul_comm] at this
  · rw [← hzero, zero_mul]
    by_contra hneg
    push_neg at hneg
    have hIpos : 0 < I := by nlinarith
    have := key ((I2 + 1) / I)
    rw [← hzero] at this
    field_simp at this
    nlinarith

/-- Polynomially weighted integral of a translated Schwartz function. -/
lemma shift_int (f : SchwartzMap V4 ℂ) :
    ∃ K, 0 ≤ K ∧ ∀ y : V4, Integrable (fun ξ : V4 => (1 + ‖ξ‖) ^ 3 * ‖f (y - ξ)‖) ∧
      ∫ ξ, (1 + ‖ξ‖) ^ 3 * ‖f (y - ξ)‖ ≤ K * (1 + ‖y‖) ^ 3 := by
  obtain ⟨C, hC, h⟩ := schwartz_decay f 8
  have hI : Integrable (fun z : V4 => (1 + ‖z‖) ^ (-((5 : ℕ) : ℝ))) :=
    integrable_one_add_norm (by simp; norm_num)
  have hI0 : 0 ≤ ∫ z : V4, (1 + ‖z‖) ^ (-((5 : ℕ) : ℝ)) :=
    integral_nonneg fun z => by positivity
  refine ⟨C * ∫ z : V4, (1 + ‖z‖) ^ (-((5 : ℕ) : ℝ)), mul_nonneg hC hI0, fun y => ?_⟩
  have hb : ∀ ξ, (1 + ‖ξ‖) ^ 3 * ‖f (y - ξ)‖
      ≤ (1 + ‖y‖) ^ 3 * (C * (1 + ‖y - ξ‖) ^ (-((5 : ℕ) : ℝ))) := fun ξ => by
    have hz : 0 < 1 + ‖y - ξ‖ := by positivity
    rw [rpow_neg_eq _ hz]
    have e1 : 1 + ‖ξ‖ ≤ (1 + ‖y‖) * (1 + ‖y - ξ‖) := by
      have := norm_sub_norm_le ξ y
      have : ‖ξ‖ ≤ ‖y‖ + ‖y - ξ‖ := by
        have := norm_sub_le y (y - ξ); simp only [sub_sub_cancel] at this; linarith
      nlinarith [norm_nonneg y, norm_nonneg (y - ξ), mul_nonneg (norm_nonneg y) (norm_nonneg (y - ξ))]
    have e3 : (1 + ‖ξ‖) ^ 3 ≤ (1 + ‖y‖) ^ 3 * (1 + ‖y - ξ‖) ^ 3 := by
      rw [← mul_pow]; exact pow_le_pow_left₀ (by positivity) e1 3
    have hd := h (y - ξ)
    have e4 : (1 + ‖y - ξ‖) ^ 3 * ‖f (y - ξ)‖ ≤ C * (1 / (1 + ‖y - ξ‖) ^ 5) := by
      rw [mul_one_div, le_div_iff₀ (by positivity)]
      calc (1 + ‖y - ξ‖) ^ 3 * ‖f (y - ξ)‖ * (1 + ‖y - ξ‖) ^ 5
          = (1 + ‖y - ξ‖) ^ 8 * ‖f (y - ξ)‖ := by ring
        _ ≤ C := hd
    calc (1 + ‖ξ‖) ^ 3 * ‖f (y - ξ)‖ ≤ (1 + ‖y‖) ^ 3 * (1 + ‖y - ξ‖) ^ 3 * ‖f (y - ξ)‖ :=
          mul_le_mul_of_nonneg_right e3 (norm_nonneg _)
      _ = (1 + ‖y‖) ^ 3 * ((1 + ‖y - ξ‖) ^ 3 * ‖f (y - ξ)‖) := by ring
      _ ≤ (1 + ‖y‖) ^ 3 * (C * (1 / (1 + ‖y - ξ‖) ^ 5)) :=
          mul_le_mul_of_nonneg_left e4 (by positivity)
  have hIy : Integrable (fun ξ : V4 => (1 + ‖y - ξ‖) ^ (-((5 : ℕ) : ℝ))) := hI.comp_sub_left y
  have hmaj := (hIy.const_mul C).const_mul ((1 + ‖y‖) ^ 3)
  have hmeas : AEStronglyMeasurable (fun ξ : V4 => (1 + ‖ξ‖) ^ 3 * ‖f (y - ξ)‖) := by
    have := f.continuous; exact (by fun_prop : Continuous fun ξ : V4 => (1 + ‖ξ‖) ^ 3 * ‖f (y - ξ)‖).aestronglyMeasurable
  have hint : Integrable (fun ξ : V4 => (1 + ‖ξ‖) ^ 3 * ‖f (y - ξ)‖) :=
    hmaj.mono' hmeas (Filter.Eventually.of_forall fun ξ => by
      rw [Real.norm_eq_abs, abs_of_nonneg (by positivity)]; exact hb ξ)
  refine ⟨hint, ?_⟩
  calc ∫ ξ, (1 + ‖ξ‖) ^ 3 * ‖f (y - ξ)‖
      ≤ ∫ ξ, (1 + ‖y‖) ^ 3 * (C * (1 + ‖y - ξ‖) ^ (-((5 : ℕ) : ℝ))) := integral_mono hint hmaj hb
    _ = (1 + ‖y‖) ^ 3 * (C * ∫ z : V4, (1 + ‖z‖) ^ (-((5 : ℕ) : ℝ))) := by
        rw [integral_const_mul, integral_const_mul,
          integral_sub_left_eq_self (μ := volume) (fun z : V4 => (1 + ‖z‖) ^ (-((5 : ℕ) : ℝ))) y]
    _ = C * (∫ z : V4, (1 + ‖z‖) ^ (-((5 : ℕ) : ℝ))) * (1 + ‖y‖) ^ 3 := by ring

end Analytic

section Kbound
variable (g : SchwartzMap V4 ℂ) (m : ℝ)

/-- **Per-orbital overlap bound, generic form.** For a window W with |W θ p| ≤ √A |f(y p − ξ)|, where the
map y is continuous, grows at most linearly and controls distances through a left inverse c, every
orbital with finite third energy moment ∫ |ψ|² (1 + |p|)³ satisfies ∫ |w S| (∫ |ψ| |W_θ|)² dθ < ∞. -/
theorem K_generic (f : SchwartzMap V4 ℂ) (A D : ℝ) (hA : 0 ≤ A) (y : V3 → V4) (hy : Continuous y)
    (c : V4 → V3) (hc : ∀ p ξ, ‖p - c ξ‖ ≤ 5 * ‖y p - ξ‖) (hD : ∀ p, 1 + ‖y p‖ ≤ D * (1 + ‖p‖))
    (W : V4 × V4 → V3 → ℂ) (hWm : Measurable (fun x : (V4 × V4) × V3 => W x.1 x.2))
    (hW : ∀ θ p, ‖W θ p‖ ≤ √A * ‖f (y p - θ.2)‖)
    (ψ : V3 → ℂ) (hψm : AEStronglyMeasurable ψ)
    (hmom : Integrable (fun p => ‖ψ p‖ ^ 2 * (1 + ‖p‖) ^ 3)) :
    Integrable (fun θ => |sw g m θ| * ovl ψ W θ ^ 2) (volume.prod volume) := by
  obtain ⟨B0, hB0⟩ := unif_int f
  obtain ⟨K, hK0, hK⟩ := shift_int f
  obtain ⟨M0, hM00, hM0⟩ := schwartz_decay f 0
  simp only [pow_zero, one_mul] at hM0
  have hfc := f.continuous
  set F : V3 → V4 → ℝ := fun p ξ => ‖f (y p - ξ)‖ with hF
  have hFm : ∀ ξ, AEStronglyMeasurable (fun p => f (y p - ξ)) := fun ξ =>
    (by fun_prop : Continuous fun p => f (y p - ξ)).aestronglyMeasurable
  have hFint : ∀ ξ, Integrable (fun p => F p ξ) := fun ξ =>
    ((hB0 (fun p => y p - ξ) (c ξ) (hFm ξ) (fun p => hc p ξ)).1)
  have hFle : ∀ ξ, ∫ p, F p ξ ≤ B0 := fun ξ =>
    ((hB0 (fun p => y p - ξ) (c ξ) (hFm ξ) (fun p => hc p ξ)).2)
  have hψ2 : Integrable (fun p => ‖ψ p‖ ^ 2) :=
    hmom.mono' (hψm.norm.pow 2) (Filter.Eventually.of_forall fun p => by
      rw [Real.norm_eq_abs, abs_of_nonneg (by positivity)]
      exact le_mul_of_one_le_right (by positivity) (one_le_pow₀ (by simp)))
  have hψ2F : ∀ ξ, Integrable (fun p => ‖ψ p‖ ^ 2 * F p ξ) := fun ξ =>
    (hψ2.mul_const M0).mono' ((hψm.norm.pow 2).mul (hFm ξ).norm)
      (Filter.Eventually.of_forall fun p => by
        rw [Real.norm_eq_abs, abs_of_nonneg (by positivity)]
        exact mul_le_mul_of_nonneg_left (hM0 _) (by positivity))
  have hψF : ∀ ξ, Integrable (fun p => ‖ψ p‖ * F p ξ) := fun ξ =>
    ((hψ2F ξ).add (hFint ξ)).mono' (hψm.norm.mul (hFm ξ).norm)
      (Filter.Eventually.of_forall fun p => by
        have h0 : 0 ≤ F p ξ := norm_nonneg _
        rw [Real.norm_eq_abs, abs_of_nonneg (by positivity)]
        show ‖ψ p‖ * F p ξ ≤ ‖ψ p‖ ^ 2 * F p ξ + F p ξ
        nlinarith [mul_nonneg (sq_nonneg (‖ψ p‖ - 1)) h0, mul_nonneg (norm_nonneg (ψ p)) h0])
  -- pointwise chain
  have hpt : ∀ θ : V4 × V4, |sw g m θ| * ovl ψ W θ ^ 2
      ≤ Genv g Finset.univ bs be (m ^ 2 / 4) θ.1
        * (A * B0 * ∫ p, (1 + ‖θ.2‖) ^ 3 * (‖ψ p‖ ^ 2 * F p θ.2)) := by
    intro θ
    have o1 : ovl ψ W θ ≤ √A * ∫ p, ‖ψ p‖ * F p θ.2 := by
      rw [← integral_const_mul]
      refine integral_mono_of_nonneg (Filter.Eventually.of_forall fun p => by positivity)
        ((hψF θ.2).const_mul _) (Filter.Eventually.of_forall fun p => ?_)
      calc ‖ψ p‖ * ‖W θ p‖ ≤ ‖ψ p‖ * (√A * F p θ.2) :=
            mul_le_mul_of_nonneg_left (hW θ p) (norm_nonneg _)
        _ = √A * (‖ψ p‖ * F p θ.2) := by ring
    have o0 := ovl_nonneg ψ W θ
    have I0 : 0 ≤ ∫ p, ‖ψ p‖ * F p θ.2 :=
      integral_nonneg fun p => mul_nonneg (norm_nonneg _) (norm_nonneg _)
    have o2 : ovl ψ W θ ^ 2 ≤ A * (∫ p, ‖ψ p‖ * F p θ.2) ^ 2 := by
      calc ovl ψ W θ ^ 2 ≤ (√A * ∫ p, ‖ψ p‖ * F p θ.2) ^ 2 := pow_le_pow_left₀ o0 o1 2
        _ = A * (∫ p, ‖ψ p‖ * F p θ.2) ^ 2 := by rw [mul_pow, Real.sq_sqrt hA]
    have cs := wcs (μ := volume) (fun p => ‖ψ p‖) (fun p => F p θ.2) (fun p => norm_nonneg _)
      (fun p => norm_nonneg _) (hψF θ.2) (hψ2F θ.2) (hFint θ.2)
    have J0 : 0 ≤ ∫ p, ‖ψ p‖ ^ 2 * F p θ.2 :=
      integral_nonneg fun p => mul_nonneg (by positivity) (norm_nonneg _)
    have o3 : ovl ψ W θ ^ 2 ≤ A * B0 * ∫ p, ‖ψ p‖ ^ 2 * F p θ.2 := by
      calc ovl ψ W θ ^ 2 ≤ A * ((∫ p, ‖ψ p‖ ^ 2 * F p θ.2) * ∫ p, F p θ.2) :=
            o2.trans (mul_le_mul_of_nonneg_left cs hA)
        _ ≤ A * ((∫ p, ‖ψ p‖ ^ 2 * F p θ.2) * B0) :=
            mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left (hFle θ.2) J0) hA
        _ = A * B0 * ∫ p, ‖ψ p‖ ^ 2 * F p θ.2 := by ring
    have hs := sw_le g m θ
    have hG := Genv_nonneg g Finset.univ bs be (m ^ 2 / 4) (by positivity) θ.1
    rw [integral_const_mul]
    calc |sw g m θ| * ovl ψ W θ ^ 2
        ≤ ((1 + ‖θ.2‖) ^ 3 * Genv g Finset.univ bs be (m ^ 2 / 4) θ.1)
          * (A * B0 * ∫ p, ‖ψ p‖ ^ 2 * F p θ.2) :=
          mul_le_mul hs o3 (by positivity) (by positivity)
      _ = _ := by ring
  -- integrability of the ξ-factor
  set Φ : V4 × V3 → ℝ := fun z => (1 + ‖z.1‖) ^ 3 * (‖ψ z.2‖ ^ 2 * F z.2 z.1) with hΦ
  have hΦm : AEStronglyMeasurable Φ (volume.prod volume) := by
    have h1 : Continuous fun z : V4 × V3 => (1 + ‖z.1‖) ^ 3 := by fun_prop
    have h2 : AEStronglyMeasurable (fun z : V4 × V3 => ‖ψ z.2‖ ^ 2) (volume.prod volume) :=
      (hψm.norm.pow 2).comp_snd
    have h3 : Continuous fun z : V4 × V3 => F z.2 z.1 := by simp only [hF]; fun_prop
    exact h1.aestronglyMeasurable.mul (h2.mul h3.aestronglyMeasurable)
  have hΦi : Integrable Φ (volume.prod volume) := by
    rw [integrable_prod_iff' hΦm]
    constructor
    · refine Filter.Eventually.of_forall fun p => ?_
      have := ((hK (y p)).1).const_mul (‖ψ p‖ ^ 2)
      refine this.congr (Filter.Eventually.of_forall fun ξ => ?_)
      simp only [hΦ, hF]; ring
    · have hmaj := hmom.const_mul (K * D ^ 3)
      have hm2 : AEStronglyMeasurable (fun p => ∫ ξ, ‖Φ (ξ, p)‖) := by
        have := (hΦm.norm.prod_swap)
        exact this.integral_prod_right'
      refine hmaj.mono' hm2 (Filter.Eventually.of_forall fun p => ?_)
      have e : ∫ ξ, ‖Φ (ξ, p)‖ = ‖ψ p‖ ^ 2 * ∫ ξ, (1 + ‖ξ‖) ^ 3 * ‖f (y p - ξ)‖ := by
        rw [← integral_const_mul]
        congr 1; funext ξ
        simp only [hΦ, hF, Real.norm_eq_abs]
        rw [abs_of_nonneg (by positivity)]; ring
      have i0 : 0 ≤ ∫ ξ, ‖Φ (ξ, p)‖ := integral_nonneg fun _ => norm_nonneg _
      rw [Real.norm_eq_abs, abs_of_nonneg i0, e]
      have k1 := (hK (y p)).2
      have hd : (1 + ‖y p‖) ^ 3 ≤ D ^ 3 * (1 + ‖p‖) ^ 3 := by
        rw [← mul_pow]; exact pow_le_pow_left₀ (by positivity) (hD p) 3
      calc ‖ψ p‖ ^ 2 * ∫ ξ, (1 + ‖ξ‖) ^ 3 * ‖f (y p - ξ)‖
          ≤ ‖ψ p‖ ^ 2 * (K * (1 + ‖y p‖) ^ 3) := mul_le_mul_of_nonneg_left k1 (by positivity)
        _ ≤ ‖ψ p‖ ^ 2 * (K * (D ^ 3 * (1 + ‖p‖) ^ 3)) :=
            mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left hd hK0) (by positivity)
        _ = K * D ^ 3 * (‖ψ p‖ ^ 2 * (1 + ‖p‖) ^ 3) := by ring
  have hJ : Integrable (fun ξ : V4 => ∫ p, Φ (ξ, p)) := hΦi.integral_prod_left
  have hmaj : Integrable (fun θ : V4 × V4 => Genv g Finset.univ bs be (m ^ 2 / 4) θ.1
      * (A * B0 * ∫ p, (1 + ‖θ.2‖) ^ 3 * (‖ψ p‖ ^ 2 * F p θ.2))) (volume.prod volume) :=
    (Genv_integrable g Finset.univ bs be (m ^ 2 / 4)).mul_prod (hJ.const_mul (A * B0))
  have hmeas : AEStronglyMeasurable (fun θ => |sw g m θ| * ovl ψ W θ ^ 2) (volume.prod volume) :=
    ((sw_cont g m).aestronglyMeasurable.norm.mul
      ((ovl_meas (volume.prod volume) hψm hWm.aestronglyMeasurable).pow 2)).congr
      (Filter.Eventually.of_forall fun θ => by simp [Real.norm_eq_abs])
  refine hmaj.mono' hmeas (Filter.Eventually.of_forall fun θ => ?_)
  rw [Real.norm_eq_abs, abs_of_nonneg (mul_nonneg (abs_nonneg _) (sq_nonneg _))]
  exact hpt θ

end Kbound

section KOrbital
variable (g : SchwartzMap V4 ℂ) (m : ℝ) (n t1 t2 : V3)

/-- Linear growth of the shell map: |Pt(P4 p)| ≤ 2(|m| + |p|). -/
lemma Pt_P4_norm_le (hm : 0 < m) (hn : ‖n‖ = 1)
    (hframe : ∀ p : V3, ‖p‖ ^ 2 = ⟪n, p⟫ ^ 2 + ⟪t1, p⟫ ^ 2 + ⟪t2, p⟫ ^ 2) (p : V3) :
    ‖Pt n t1 t2 (P4 m p)‖ ≤ 2 * (m + ‖p‖) := by
  set R := m + ‖p‖ with hR
  have hR0 : 0 ≤ R := by positivity
  have hE : En m p ≤ R := by
    unfold En
    rw [Real.sqrt_le_left hR0]
    nlinarith [norm_nonneg p, hm]
  have hE0 := (En_pos m hm p).le
  have hl0 := lam_nonneg m n hn p
  have hl := lam_le m n hn p
  obtain ⟨h1, h2⟩ := frame_norm_le n t1 t2 hframe
  have c2 : |⟪t1, p⟫| ≤ R := (abs_real_inner_le_norm t1 p).trans
    (by nlinarith [norm_nonneg p, norm_nonneg t1, hm])
  have c3 : |⟪t2, p⟫| ≤ R := (abs_real_inner_le_norm t2 p).trans
    (by nlinarith [norm_nonneg p, norm_nonneg t2, hm])
  have hsq : ‖Pt n t1 t2 (P4 m p)‖ ^ 2 ≤ (2 * R) ^ 2 := by
    rw [EuclideanSpace.norm_eq, Real.sq_sqrt (by positivity), Fin.sum_univ_four]
    have e0 := Pt0 m n t1 t2 p
    have e1 := Pt1 m n t1 t2 p
    have e2 : Pt n t1 t2 (P4 m p) 2 = ⟪t1, p⟫ := by simp [Pt, P4]
    have e3 : Pt n t1 t2 (P4 m p) 3 = ⟪t2, p⟫ := by simp [Pt, P4]
    simp only [Real.norm_eq_abs, sq_abs, e0, e1, e2, e3]
    have a2 := (sq_le_sq₀ (abs_nonneg _) hR0).2 c2
    have a3 := (sq_le_sq₀ (abs_nonneg _) hR0).2 c3
    rw [sq_abs] at a2 a3
    nlinarith [mul_le_mul hE hE hE0 hR0]
  exact (sq_le_sq₀ (norm_nonneg _) (by positivity)).1 hsq

lemma Pt_P4_growth (hm : 0 < m) (hn : ‖n‖ = 1)
    (hframe : ∀ p : V3, ‖p‖ ^ 2 = ⟪n, p⟫ ^ 2 + ⟪t1, p⟫ ^ 2 + ⟪t2, p⟫ ^ 2) (p : V3) :
    1 + ‖Pt n t1 t2 (P4 m p)‖ ≤ 2 * (1 + m) * (1 + ‖p‖) := by
  have := Pt_P4_norm_le m n t1 t2 hm hn hframe p
  nlinarith [norm_nonneg p, hm]

lemma mf_le (hm : 0 < m) (hn : ‖n‖ = 1) (p : V3) :
    |mf m n p| ≤ √(4 / m ^ 2 / (2 * π) ^ 3) :=
  Real.abs_le_sqrt (mf_sq_le m n hm hn p)

/-- **Per-orbital bound, electron window.** -/
theorem hK_Ve (hm : 0 < m) (hn : ‖n‖ = 1)
    (hframe : ∀ p : V3, ‖p‖ ^ 2 = ⟪n, p⟫ ^ 2 + ⟪t1, p⟫ ^ 2 + ⟪t2, p⟫ ^ 2)
    (ψ : V3 → ℂ) (hψm : AEStronglyMeasurable ψ)
    (hmom : Integrable (fun p => ‖ψ p‖ ^ 2 * (1 + ‖p‖) ^ 3)) :
    Integrable (fun θ => |sw g m θ| * ovl ψ (Ve g m n t1 t2) θ ^ 2) (volume.prod volume) := by
  refine K_generic g m (𝓕 g) (4 / m ^ 2 / (2 * π) ^ 3) (2 * (1 + m)) (by positivity)
    (fun p => Pt n t1 t2 (P4 m p)) ((Pt_cont n t1 t2).comp (P4_cont m))
    (Lmap n t1 t2) (fun p ξ => dist_Lmap m n t1 t2 hn hframe p ξ)
    (Pt_P4_growth m n t1 t2 hm hn hframe) (Ve g m n t1 t2) (Ve_meas g m n t1 t2)
    (fun θ p => ?_) ψ hψm hmom
  simp only [Ve, norm_mul, Circle.norm_coe, mul_one, Complex.norm_real, RCLike.norm_conj,
    Real.norm_eq_abs, SchwartzMap.fourier_coe]
  exact mul_le_mul_of_nonneg_right (mf_le m n hm hn p) (norm_nonneg _)

/-- **Per-orbital bound, positron window.** -/
theorem hK_Vd (hm : 0 < m) (hn : ‖n‖ = 1)
    (hframe : ∀ p : V3, ‖p‖ ^ 2 = ⟪n, p⟫ ^ 2 + ⟪t1, p⟫ ^ 2 + ⟪t2, p⟫ ^ 2)
    (ψ : V3 → ℂ) (hψm : AEStronglyMeasurable ψ)
    (hmom : Integrable (fun p => ‖ψ p‖ ^ 2 * (1 + ‖p‖) ^ 3)) :
    Integrable (fun θ => |sw g m θ| * ovl ψ (Vd g m n t1 t2) θ ^ 2) (volume.prod volume) := by
  refine K_generic g m (𝓕 g) (4 / m ^ 2 / (2 * π) ^ 3) (2 * (1 + m)) (by positivity)
    (fun p => -Pt n t1 t2 (P4 m p)) ((Pt_cont n t1 t2).comp (P4_cont m)).neg
    (fun ξ => Lmap n t1 t2 (-ξ)) (fun p ξ => ?_)
    (fun p => by rw [norm_neg]; exact Pt_P4_growth m n t1 t2 hm hn hframe p)
    (Vd g m n t1 t2) (Vd_meas g m n t1 t2) (fun θ p => ?_) ψ hψm hmom
  · have := dist_Lmap m n t1 t2 hn hframe p (-ξ)
    rwa [show Pt n t1 t2 (P4 m p) - -ξ = -(-Pt n t1 t2 (P4 m p) - ξ) by abel, norm_neg] at this
  · simp only [Vd, norm_mul, norm_neg, Circle.norm_coe, mul_one, Complex.norm_real,
      Real.norm_eq_abs, SchwartzMap.fourier_coe]
    exact mul_le_mul_of_nonneg_right (mf_le m n hm hn p) (norm_nonneg _)

open FNE.CAR FNE.CAR.CARSystem in
/-- **Paper II (2.5) Theorem 1 for orbitals with a finite third energy moment.** Orthonormal L²
orbitals with ∫ |ψ|² (1 + |p|)³ < ∞; the only remaining assumption is that the constant C itself is
finite (iCV). -/
theorem thm1_moment {𝒜 : Type*} [Ring 𝒜] [StarRing 𝒜] [Algebra ℂ 𝒜] [StarModule ℂ 𝒜]
    {ιe ιd : Type*} [Fintype ιe] [DecidableEq ιe] [Fintype ιd] [DecidableEq ιd]
    (S : CARSystem (ιe ⊕ ιd) 𝒜) (ρ : State 𝒜)
    (hg : ∀ x, conj (g x) = g x) (hm : 0 < m) (hn : ‖n‖ = 1)
    (hframe : ∀ p : V3, ‖p‖ ^ 2 = ⟪n, p⟫ ^ 2 + ⟪t1, p⟫ ^ 2 + ⟪t2, p⟫ ^ 2)
    (ψe : ιe → V3 → ℂ) (ψd : ιd → V3 → ℂ)
    (hψe : ∀ i, MemLp (ψe i) 2) (hψd : ∀ j, MemLp (ψd j) 2)
    (hone : ∀ i i', ∫ p, conj (ψe i p) * ψe i' p = if i = i' then 1 else 0)
    (hond : ∀ j j', ∫ p, conj (ψd j p) * ψd j' p = if j = j' then 1 else 0)
    (hme : ∀ i, Integrable (fun p => ‖ψe i p‖ ^ 2 * (1 + ‖p‖) ^ 3))
    (hmd : ∀ j, Integrable (fun p => ‖ψd j p‖ ^ 2 * (1 + ‖p‖) ^ 3))
    (iCV : Integrable (fun θ => max (sw g m θ) 0 * (∫ p, ‖Vd g m n t1 t2 θ p‖ ^ 2)
      + max (-sw g m θ) 0 * (∫ p, ‖Ve g m n t1 t2 θ p‖ ^ 2)) (volume.prod volume)) :
    -∫ θ, (max (sw g m θ) 0 * (∫ p, ‖Vd g m n t1 t2 θ p‖ ^ 2)
        + max (-sw g m θ) 0 * (∫ p, ‖Ve g m n t1 t2 θ p‖ ^ 2)) ∂(volume.prod volume)
      ≤ (ρ.ω (S.stress (Amat (Fw n t1 t2 g) m n ψe) (Amat (Fw n t1 t2 g) m n ψd)
          (Bmat (Fw n t1 t2 g) m n ψe ψd))).re :=
  thm1_conv g m n t1 t2 S ρ hg hm hn hframe ψe ψd hψe hψd hone hond
    (fun i => hK_Ve g m n t1 t2 hm hn hframe (ψe i) (hψe i).aestronglyMeasurable (hme i))
    (fun j => hK_Vd g m n t1 t2 hm hn hframe (ψd j) (hψd j).aestronglyMeasurable (hmd j)) iCV

end KOrbital

end FNE.PaperIIThm1Link
