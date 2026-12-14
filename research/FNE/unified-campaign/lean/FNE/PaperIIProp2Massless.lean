import FNE.PaperIIProp2Kernel
/-!
# Paper II (draft 2.5) Prop 2: every mass, including the massless case (S084)

`prop2_kernel` (S018) holds for every `m`; only its companion `prop2_kernel_integrable` (that the
matrix entries are absolutely convergent integrals) assumed `m > 0`, through continuity of the
kernels. At `m = 0` the prefactor `√(λ_pλ_q/(E_pE_q))` is discontinuous at `p = 0` and `q = 0`,
but it stays bounded:

* `abs_lam_le`, `pref_le` : `|λ_p| ≤ (1+|n|)E_p`, so `pref ≤ (1+|n|)/(2(2π)³)` for every mass.
* `measurable_Aker`, `measurable_Bker`, `integrable_of_dom` : the kernels are measurable and
  dominated by `B(|λ_p| + |λ_q|)`, continuous.
* `prop2_kernel_integrable_all`, `prop2_kernel_integrable_massless` : the entries are genuine
  integrals for continuous compactly supported packets at every mass, `m = 0` included.

No cut away from the singular rays is needed for integrability.
-/


open MeasureTheory Filter Topology Real ComplexConjugate
open scoped InnerProductSpace RealInnerProductSpace

noncomputable section

namespace FNE.PaperIIKernel

variable (F : Measure (ℝ × V3)) [IsProbabilityMeasure F] (m : ℝ) (n : V3)

lemma norm_le_En (p : V3) : ‖p‖ ≤ En m p := by
  unfold En
  exact Real.le_sqrt_of_sq_le (by nlinarith [sq_nonneg m])

lemma En_nonneg (p : V3) : 0 ≤ En m p := Real.sqrt_nonneg _

/-- `|λ_p| ≤ (1 + |n|) E_p` for every mass, including `m = 0`. -/
lemma abs_lam_le (p : V3) : |lam m n p| ≤ (1 + ‖n‖) * En m p := by
  unfold lam
  have h1 : |⟪n, p⟫| ≤ ‖n‖ * En m p :=
    (abs_real_inner_le_norm n p).trans (mul_le_mul_of_nonneg_left (norm_le_En m p) (norm_nonneg n))
  have h2 := En_nonneg m p
  rw [abs_le] at h1 ⊢
  constructor <;> nlinarith [norm_nonneg n]

lemma abs_div_En_le (p : V3) : |lam m n p / En m p| ≤ 1 + ‖n‖ := by
  rcases (En_nonneg m p).eq_or_lt with h | h
  · rw [← h, div_zero, abs_zero]; positivity
  · rw [abs_div, abs_of_pos h, div_le_iff₀ h]; exact abs_lam_le m n p

/-- The prefactor is bounded for every mass, including `m = 0` (where it is discontinuous at the
origin). -/
lemma pref_le (p q : V3) : pref m n p q ≤ (1 + ‖n‖) / (2 * (2 * π) ^ 3) := by
  unfold pref
  gcongr
  rw [show lam m n p * lam m n q / (En m p * En m q) = (lam m n p / En m p) * (lam m n q / En m q) by
    rw [mul_div_mul_comm]]
  have h := abs_mul (lam m n p / En m p) (lam m n q / En m q)
  have hp := abs_div_En_le m n p
  have hq := abs_div_En_le m n q
  have hle : (lam m n p / En m p) * (lam m n q / En m q) ≤ (1 + ‖n‖) ^ 2 := by
    calc _ ≤ |(lam m n p / En m p) * (lam m n q / En m q)| := le_abs_self _
      _ = _ := h
      _ ≤ (1 + ‖n‖) * (1 + ‖n‖) := mul_le_mul hp hq (abs_nonneg _) (by positivity)
      _ = _ := by ring
  calc √(_) ≤ √((1 + ‖n‖) ^ 2) := Real.sqrt_le_sqrt hle
    _ = 1 + ‖n‖ := Real.sqrt_sq (by positivity)

lemma pref_nonneg (p q : V3) : 0 ≤ pref m n p q := by unfold pref; positivity

lemma measurable_pref : Measurable fun z : V3 × V3 => pref m n z.1 z.2 := by
  unfold pref
  have hE := (continuous_En m).measurable
  have hl := (continuous_lam m n).measurable
  refine (Measurable.sqrt ?_).div_const _
  exact ((hl.comp measurable_fst).mul (hl.comp measurable_snd)).div
    ((hE.comp measurable_fst).mul (hE.comp measurable_snd))

/-- The dominating kernel `B (|λ_p| + |λ_q|)`. -/
def domK (z : V3 × V3) : ℂ := (((1 + ‖n‖) / (2 * (2 * π) ^ 3) * (|lam m n z.1| + |lam m n z.2|) : ℝ) : ℂ)

lemma continuous_domK : Continuous (domK m n) := by
  unfold domK
  have := continuous_lam m n
  fun_prop

lemma norm_ker_le (s : ℝ) (P : ℝ × V3) (z : V3 × V3) (hs : |s| ≤ |lam m n z.1| + |lam m n z.2|) :
    ‖(((s * pref m n z.1 z.2 : ℝ)) : ℂ) * Fhat F P‖ ≤ ‖domK m n z‖ := by
  rw [norm_mul, Complex.norm_real, domK, Complex.norm_real, Real.norm_eq_abs, Real.norm_eq_abs,
    abs_mul, abs_of_nonneg (pref_nonneg m n _ _),
    abs_of_nonneg (by positivity : (0 : ℝ) ≤ (1 + ‖n‖) / (2 * (2 * π) ^ 3) * (|lam m n z.1| + |lam m n z.2|))]
  calc |s| * pref m n z.1 z.2 * ‖Fhat F P‖ ≤ (|lam m n z.1| + |lam m n z.2|) *
        ((1 + ‖n‖) / (2 * (2 * π) ^ 3)) * 1 :=
        mul_le_mul (mul_le_mul hs (pref_le m n _ _) (pref_nonneg m n _ _) (by positivity))
          (norm_Fhat_le F P) (norm_nonneg _) (by positivity)
    _ = _ := by ring

lemma integrable_of_dom (K : V3 × V3 → ℂ) (hKm : Measurable K) (hK : ∀ z, ‖K z‖ ≤ ‖domK m n z‖)
    {g h : V3 → ℂ} (hg : Continuous g) (hgs : HasCompactSupport g) (hh : Continuous h)
    (hhs : HasCompactSupport h) :
    Integrable (fun z : V3 × V3 => K z * (conj (g z.1) * h z.2)) μ2 := by
  refine Integrable.mono' (kernel_integrand_integrable _ (continuous_domK m n) hg hgs hh hhs).norm
    ?_ (Eventually.of_forall fun z => ?_)
  · exact (hKm.mul ((Complex.continuous_conj.measurable.comp (hg.measurable.comp measurable_fst)).mul
      (hh.measurable.comp measurable_snd))).aestronglyMeasurable
  · rw [norm_mul, norm_mul (domK m n z)]
    exact mul_le_mul_of_nonneg_right (hK z) (norm_nonneg _)

lemma measurable_Aker : Measurable fun z : V3 × V3 => Aker F m n z.1 z.2 := by
  unfold Aker P4
  have hl := (continuous_lam m n).measurable
  have hE := (continuous_En m).measurable
  have hp := measurable_pref m n
  have hF := (continuous_Fhat F).measurable
  refine (Complex.measurable_ofReal.comp
    (((hl.comp measurable_fst).add (hl.comp measurable_snd)).mul hp)).mul (hF.comp ?_)
  exact ((hE.comp measurable_fst).prodMk measurable_fst).sub ((hE.comp measurable_snd).prodMk measurable_snd)

lemma measurable_Bker : Measurable fun z : V3 × V3 => Bker F m n z.1 z.2 := by
  unfold Bker P4
  have hl := (continuous_lam m n).measurable
  have hE := (continuous_En m).measurable
  have hp := measurable_pref m n
  have hF := (continuous_Fhat F).measurable
  refine (Complex.measurable_ofReal.comp
    (((hl.comp measurable_fst).sub (hl.comp measurable_snd)).mul hp)).mul (hF.comp ?_)
  exact ((hE.comp measurable_fst).prodMk measurable_fst).add ((hE.comp measurable_snd).prodMk measurable_snd)

/-- **Paper II (2.5) Prop 2, every mass including the massless case `m = 0`**: the number and pair
matrix entries of `prop2_kernel` are absolutely convergent integrals for continuous compactly
supported packets and every translation. At `m = 0` the kernels are discontinuous on the singular
rays `p = 0`, `q = 0` but stay bounded on compact sets. -/
theorem prop2_kernel_integrable_all {ι : Type*} (g : ι → V3 → ℂ)
    (hg : ∀ i, Continuous (g i)) (hgs : ∀ i, HasCompactSupport (g i)) (x : V3) (i j : ι) :
    Integrable (fun z : V3 × V3 => Aker F m n z.1 z.2
        * (conj (shift x (g i) z.1) * shift x (g j) z.2)) μ2 ∧
    Integrable (fun z : V3 × V3 => Bker F m n z.1 z.2
        * (conj (shift x (g i) z.1) * conj (shift x (g j) z.2))) μ2 := by
  refine ⟨integrable_of_dom m n _ (measurable_Aker F m n)
    (fun z => norm_ker_le F m n _ _ z (abs_add_le _ _)) (shift_continuous (hg i) x)
    (shift_hasCompactSupport (hgs i) x) (shift_continuous (hg j) x)
    (shift_hasCompactSupport (hgs j) x), ?_⟩
  exact integrable_of_dom (h := fun p => conj (shift x (g j) p)) m n _ (measurable_Bker F m n)
    (fun z => norm_ker_le F m n _ _ z (abs_sub _ _)) (shift_continuous (hg i) x)
    (shift_hasCompactSupport (hgs i) x)
    (Complex.continuous_conj.comp (shift_continuous (hg j) x))
    ((shift_hasCompactSupport (hgs j) x).comp_left (map_zero _))

/-- The massless case explicitly. -/
theorem prop2_kernel_integrable_massless {ι : Type*} (g : ι → V3 → ℂ)
    (hg : ∀ i, Continuous (g i)) (hgs : ∀ i, HasCompactSupport (g i)) (x : V3) (i j : ι) :
    Integrable (fun z : V3 × V3 => Aker F 0 n z.1 z.2
        * (conj (shift x (g i) z.1) * shift x (g j) z.2)) μ2 ∧
    Integrable (fun z : V3 × V3 => Bker F 0 n z.1 z.2
        * (conj (shift x (g i) z.1) * conj (shift x (g j) z.2))) μ2 :=
  prop2_kernel_integrable_all F 0 n g hg hgs x i j

end FNE.PaperIIKernel
