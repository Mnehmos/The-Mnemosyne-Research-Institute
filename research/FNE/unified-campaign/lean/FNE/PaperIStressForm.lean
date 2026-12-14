/-
# Paper I: the continuum stress form on a dense domain of L²(ℝ², volume)

Momentum space is ℝ² with coordinates (a, b) (Paper I, light-front variables), one-particle space
L² = Lp ℂ 2 volume. The stress form of Eq. (6),
  s(φ, χ) = ∫∫ conj φ(a,b) K(a,b,a',b') χ(a',b'),
is unbounded on L² (K grows like (a+a')√(aa')), so it is defined on the domain `Dom` of classes that are
essentially bounded and vanish a.e. outside a ball. `Dom` contains every compactly supported bounded
function, so it is dense; density itself is not used below.
-/
import FNE.PaperIOrbital
import FNE.SecondQuant
import Mathlib.MeasureTheory.Function.L2Space

open MeasureTheory Set
open scoped ComplexConjugate InnerProductSpace

noncomputable section

set_option linter.unusedSectionVars false

namespace FNE.PaperIStressForm

open FNE.PaperI FNE.PaperIKernel FNE.PaperIOrbital

/-- One-particle space L²(ℝ², volume). -/
abbrev L2 := Lp ℂ 2 (volume : Measure (ℝ × ℝ))

/-- Bounded with support in a ball, a.e. -/
def Bdd (f : ℝ × ℝ → ℂ) : Prop :=
  ∃ R M : ℝ, ∀ᵐ p ∂(volume : Measure (ℝ × ℝ)), ‖f p‖ ≤ M ∧ (R < ‖p‖ → f p = 0)

lemma Bdd.congr {f g : ℝ × ℝ → ℂ} (hf : Bdd f) (h : f =ᵐ[volume] g) : Bdd g := by
  obtain ⟨R, M, hRM⟩ := hf
  exact ⟨R, M, by filter_upwards [hRM, h] with p hp hpe; rw [← hpe]; exact hp⟩

/-- The domain: classes with a bounded, ball-supported representative. -/
def Dom : Submodule ℂ L2 where
  carrier := {f | Bdd f}
  zero_mem' := ⟨0, 0, by
    filter_upwards [Lp.coeFn_zero ℂ 2 (volume : Measure (ℝ × ℝ))] with p hp
    simp⟩
  add_mem' := by
    rintro f g ⟨R, M, hf⟩ ⟨R', M', hg⟩
    refine ⟨max R R', M + M', ?_⟩
    filter_upwards [hf, hg, Lp.coeFn_add f g] with p hp hq hs
    rw [hs, Pi.add_apply]
    refine ⟨(norm_add_le _ _).trans (add_le_add hp.1 hq.1), fun h => ?_⟩
    rw [hp.2 (lt_of_le_of_lt (le_max_left _ _) h), hq.2 (lt_of_le_of_lt (le_max_right _ _) h),
      add_zero]
  smul_mem' := by
    rintro c f ⟨R, M, hf⟩
    refine ⟨R, ‖c‖ * M, ?_⟩
    filter_upwards [hf, Lp.coeFn_smul c f] with p hp hs
    rw [hs, Pi.smul_apply, smul_eq_mul, norm_mul]
    exact ⟨mul_le_mul_of_nonneg_left hp.1 (norm_nonneg _), fun h => by rw [hp.2 h, mul_zero]⟩

/-- Eq. (6) kernel as a function of P = ((a,b),(a',b')). -/
def KP (P : (ℝ × ℝ) × (ℝ × ℝ)) : ℝ := K P.1.1 P.1.2 P.2.1 P.2.2

lemma continuous_KP : Continuous KP := by
  unfold KP K
  fun_prop

/-- The integrand of s(f, g). -/
def ig (f g : ℝ × ℝ → ℂ) (P : (ℝ × ℝ) × (ℝ × ℝ)) : ℂ := conj (f P.1) * (KP P : ℂ) * g P.2

lemma integrable_ig {f g : ℝ × ℝ → ℂ} (hf : Bdd f) (hg : Bdd g)
    (hfm : AEStronglyMeasurable f volume) (hgm : AEStronglyMeasurable g volume) :
    Integrable (ig f g) (volume : Measure ((ℝ × ℝ) × (ℝ × ℝ))) := by
  obtain ⟨R, M, hf⟩ := hf
  obtain ⟨R', M', hg⟩ := hg
  set S : Set ((ℝ × ℝ) × (ℝ × ℝ)) := Metric.closedBall 0 R ×ˢ Metric.closedBall 0 R'
  have hS : IsCompact S := (isCompact_closedBall _ _).prod (isCompact_closedBall _ _)
  obtain ⟨C, hC⟩ := hS.exists_bound_of_continuousOn continuous_KP.continuousOn
  have h1 : ∀ᵐ P ∂(volume : Measure ((ℝ × ℝ) × (ℝ × ℝ))), ‖f P.1‖ ≤ M ∧ (R < ‖P.1‖ → f P.1 = 0) :=
    Measure.quasiMeasurePreserving_fst.ae hf
  have h2 : ∀ᵐ P ∂(volume : Measure ((ℝ × ℝ) × (ℝ × ℝ))), ‖g P.2‖ ≤ M' ∧ (R' < ‖P.2‖ → g P.2 = 0) :=
    Measure.quasiMeasurePreserving_snd.ae hg
  have hm : AEStronglyMeasurable (ig f g) (volume : Measure ((ℝ × ℝ) × (ℝ × ℝ))) := by
    unfold ig
    refine ((hfm.comp_fst.star).mul ?_).mul hgm.comp_snd
    exact (Complex.continuous_ofReal.comp continuous_KP).aestronglyMeasurable
  have hint : Integrable (S.indicator fun _ => M * C * M') (volume : Measure ((ℝ × ℝ) × (ℝ × ℝ))) :=
    (integrable_indicator_iff hS.measurableSet).2
      (integrableOn_const (hS.measure_lt_top.ne))
  refine hint.mono' hm ?_
  filter_upwards [h1, h2] with P hp hq
  by_cases hP : P ∈ S
  · rw [indicator_of_mem hP]
    have hM : 0 ≤ M := (norm_nonneg _).trans hp.1
    have hM' : 0 ≤ M' := (norm_nonneg _).trans hq.1
    have hK : ‖KP P‖ ≤ C := hC P hP
    unfold ig
    rw [norm_mul, norm_mul, Complex.norm_conj, Complex.norm_real]
    exact mul_le_mul (mul_le_mul hp.1 hK (norm_nonneg _) hM) hq.1 (norm_nonneg _)
      (mul_nonneg hM ((norm_nonneg _).trans hK))
  · rw [indicator_of_notMem hP]
    simp only [S, Set.mem_prod, Metric.mem_closedBall, dist_zero_right, not_and_or, not_le] at hP
    unfold ig
    rcases hP with h | h
    · rw [hp.2 h]; simp
    · rw [hq.2 h]; simp


/-! ## The sesquilinear stress form on `Dom` -/

lemma bdd (f : Dom) : Bdd ((f : L2) : ℝ × ℝ → ℂ) := f.2

lemma aesm (f : Dom) : AEStronglyMeasurable ((f : L2) : ℝ × ℝ → ℂ) volume :=
  Lp.aestronglyMeasurable _

lemma integrable_dom (f g : Dom) :
    Integrable (ig ((f : L2) : ℝ × ℝ → ℂ) ((g : L2) : ℝ × ℝ → ℂ))
      (volume : Measure ((ℝ × ℝ) × (ℝ × ℝ))) :=
  integrable_ig (bdd f) (bdd g) (aesm f) (aesm g)

/-- a.e. equality of the factors gives a.e. equality of the integrand. -/
lemma ig_congr {f₁ f₂ g₁ g₂ : ℝ × ℝ → ℂ} (hf : f₁ =ᵐ[volume] f₂) (hg : g₁ =ᵐ[volume] g₂) :
    ig f₁ g₁ =ᵐ[(volume : Measure ((ℝ × ℝ) × (ℝ × ℝ)))] ig f₂ g₂ := by
  have h1 : ∀ᵐ P ∂(volume : Measure ((ℝ × ℝ) × (ℝ × ℝ))), f₁ P.1 = f₂ P.1 :=
    Measure.quasiMeasurePreserving_fst.ae hf
  have h2 : ∀ᵐ P ∂(volume : Measure ((ℝ × ℝ) × (ℝ × ℝ))), g₁ P.2 = g₂ P.2 :=
    Measure.quasiMeasurePreserving_snd.ae hg
  filter_upwards [h1, h2] with P hp hq
  simp only [ig, hp, hq]

/-- s(f, g) = ∫∫ conj f(p) K(p, p') g(p'). -/
def sfun (f g : Dom) : ℂ := ∫ P, ig ((f : L2) : ℝ × ℝ → ℂ) ((g : L2) : ℝ × ℝ → ℂ) P

lemma sfun_add_left (f₁ f₂ g : Dom) : sfun (f₁ + f₂) g = sfun f₁ g + sfun f₂ g := by
  unfold sfun
  rw [← integral_add (integrable_dom f₁ g) (integrable_dom f₂ g)]
  refine integral_congr_ae ?_
  filter_upwards [ig_congr (Lp.coeFn_add (f₁ : L2) (f₂ : L2)) (Filter.EventuallyEq.refl _ _)]
    with P hP
  rw [Submodule.coe_add, hP]
  simp only [ig, Pi.add_apply, map_add]; ring

lemma sfun_add_right (f g₁ g₂ : Dom) : sfun f (g₁ + g₂) = sfun f g₁ + sfun f g₂ := by
  unfold sfun
  rw [← integral_add (integrable_dom f g₁) (integrable_dom f g₂)]
  refine integral_congr_ae ?_
  filter_upwards [ig_congr (Filter.EventuallyEq.refl _ _) (Lp.coeFn_add (g₁ : L2) (g₂ : L2))]
    with P hP
  rw [Submodule.coe_add, hP]
  simp only [ig, Pi.add_apply]; ring

lemma sfun_smul_left (c : ℂ) (f g : Dom) : sfun (c • f) g = conj c * sfun f g := by
  unfold sfun
  rw [← integral_const_mul]
  refine integral_congr_ae ?_
  filter_upwards [ig_congr (Lp.coeFn_smul c (f : L2)) (Filter.EventuallyEq.refl _ _)] with P hP
  rw [Submodule.coe_smul, hP]
  simp only [ig, Pi.smul_apply, smul_eq_mul, map_mul]; ring

lemma sfun_smul_right (c : ℂ) (f g : Dom) : sfun f (c • g) = c * sfun f g := by
  unfold sfun
  rw [← integral_const_mul]
  refine integral_congr_ae ?_
  filter_upwards [ig_congr (Filter.EventuallyEq.refl _ _) (Lp.coeFn_smul c (g : L2))] with P hP
  rw [Submodule.coe_smul, hP]
  simp only [ig, Pi.smul_apply, smul_eq_mul]; ring

/-- **The Paper I stress form**, sesquilinear on the domain `Dom` (unbounded on L²). -/
def S : Dom →ₗ⋆[ℂ] Dom →ₗ[ℂ] ℂ :=
  LinearMap.mk₂'ₛₗ (starRingEnd ℂ) (RingHom.id ℂ) sfun sfun_add_left
    (fun c f g => by rw [sfun_smul_left]; rfl) sfun_add_right
    (fun c f g => by rw [sfun_smul_right]; rfl)

lemma S_apply (f g : Dom) : S f g = sfun f g := rfl


/-! ## The Paper I orbitals as orthonormal vectors of `Dom` -/

/-- The box envelope as a complex function on momentum space. -/
def hC (c : ℝ) (p : ℝ × ℝ) : ℂ := (hBox c p : ℂ)

lemma I12_disj {a : ℝ} (h1 : a ∈ Icc a₁ (a₁ + d)) (h2 : a ∈ Icc a₂ (a₂ + d)) : False := by
  have := h1.2; have := h2.1; unfold a₁ a₂ d at *; linarith

lemma u_sq (a : ℝ) :
    u a ^ 2 = 9 * (Icc a₁ (a₁ + d)).indicator (1 : ℝ → ℝ) a
      + (Icc a₂ (a₂ + d)).indicator (1 : ℝ → ℝ) a := by
  by_cases h1 : a ∈ Icc a₁ (a₁ + d) <;> by_cases h2 : a ∈ Icc a₂ (a₂ + d)
  · exact (I12_disj h1 h2).elim
  all_goals simp [u, h1, h2]; try norm_num

lemma abs_u_le (a : ℝ) : |u a| ≤ 3 := by
  by_cases h1 : a ∈ Icc a₁ (a₁ + d) <;> by_cases h2 : a ∈ Icc a₂ (a₂ + d)
  · exact (I12_disj h1 h2).elim
  all_goals simp [u, h1, h2]; try norm_num

lemma χ_sq (c b : ℝ) : χ c b ^ 2 = χ c b := by
  by_cases h : b ∈ Icc c (c + 1) <;> simp [χ, h]

lemma integrable_ind (x y : ℝ) : Integrable ((Icc x y).indicator (1 : ℝ → ℝ)) :=
  (integrable_indicator_iff measurableSet_Icc).2 (integrableOn_const measure_Icc_lt_top.ne)

lemma integral_ind (x y : ℝ) : ∫ a, (Icc x y).indicator (1 : ℝ → ℝ) a = max (y - x) 0 := by
  rw [integral_indicator_one measurableSet_Icc, Real.volume_real_Icc]

lemma integrable_u_sq : Integrable fun a => u a ^ 2 := by
  simp_rw [u_sq]; exact ((integrable_ind _ _).const_mul 9).add (integrable_ind _ _)

lemma integral_u_sq : ∫ a, u a ^ 2 = 10 * d := by
  simp_rw [u_sq]
  rw [integral_add ((integrable_ind _ _).const_mul 9) (integrable_ind _ _), integral_const_mul,
    integral_ind, integral_ind]
  have hd := d_pos
  rw [max_eq_left (by linarith), max_eq_left (by linarith)]; ring

lemma integral_χχ (c c' : ℝ) :
    ∫ b, χ c b * χ c' b = max (min (c + 1) (c' + 1) - max c c') 0 := by
  have : (fun b => χ c b * χ c' b) = (Icc c (c + 1) ∩ Icc c' (c' + 1)).indicator 1 := by
    rw [inter_indicator_one]; rfl
  rw [this, Icc_inter_Icc, integral_ind]

lemma hBox_mul (c c' : ℝ) (p : ℝ × ℝ) :
    hBox c p * hBox c' p = (w ^ 2 * u p.1 ^ 2) * (χ c p.2 * χ c' p.2) := by
  unfold hBox; ring

lemma integral_hBox_mul (c c' : ℝ) :
    ∫ p : ℝ × ℝ, hBox c p * hBox c' p = max (min (c + 1) (c' + 1) - max c c') 0 := by
  simp_rw [hBox_mul]
  rw [show (volume : Measure (ℝ × ℝ)) = volume.prod volume from rfl,
    integral_prod_mul (fun a => w ^ 2 * u a ^ 2) (fun b => χ c b * χ c' b), integral_const_mul,
    integral_u_sq, integral_χχ, w_sq]
  have := d_pos; field_simp

lemma integrable_hBox_sq (c : ℝ) : Integrable fun p : ℝ × ℝ => hBox c p ^ 2 := by
  have : (fun p : ℝ × ℝ => hBox c p ^ 2) = fun p => (w ^ 2 * u p.1 ^ 2) * χ c p.2 := by
    funext p; rw [sq, hBox_mul, ← sq (χ c p.2), χ_sq]
  rw [this, show (volume : Measure (ℝ × ℝ)) = volume.prod volume from rfl]
  have hχ : Integrable (χ c) := integrable_ind _ _
  exact (integrable_u_sq.const_mul _).mul_prod hχ

lemma memLp_hC (c : ℝ) : MemLp (hC c) 2 (volume : Measure (ℝ × ℝ)) := by
  have hm : AEStronglyMeasurable (hC c) volume :=
    (Complex.measurable_ofReal.comp (measurable_hBox c)).aestronglyMeasurable
  rw [memLp_two_iff_integrable_sq_norm hm]
  refine (integrable_hBox_sq c).congr (Filter.Eventually.of_forall fun p => ?_)
  simp [hC, Complex.norm_real, sq_abs]

lemma bdd_hC (c : ℝ) : Bdd (hC c) := by
  refine ⟨max 1 (|c| + 1), 3 * w, Filter.Eventually.of_forall fun p => ⟨?_, fun hp => ?_⟩⟩
  · have hw : 0 ≤ w := by unfold w; positivity
    have hχ : |χ c p.2| ≤ 1 := by
      by_cases h : p.2 ∈ Icc c (c + 1) <;> simp [χ, h]
    rw [hC, Complex.norm_real, Real.norm_eq_abs, hBox, abs_mul, abs_mul, abs_of_nonneg hw]
    calc w * |u p.1| * |χ c p.2| ≤ w * 3 * 1 := by
          gcongr
          · exact abs_u_le _
    _ = 3 * w := by ring
  · rw [Prod.norm_def, lt_max_iff, max_lt_iff, max_lt_iff] at hp
    rw [hC, hBox]
    rcases hp with ⟨h1, -⟩ | ⟨-, h2⟩
    · have hu : u p.1 = 0 := by
        rw [Real.norm_eq_abs] at h1
        have n1 : p.1 ∉ Icc a₁ (a₁ + d) := fun h => by
          have := h.1; have := h.2; unfold a₁ d at *; rw [abs_of_nonneg (by linarith)] at h1; linarith
        have n2 : p.1 ∉ Icc a₂ (a₂ + d) := fun h => by
          have := h.1; have := h.2; unfold a₂ d at *; rw [abs_of_nonneg (by linarith)] at h1; linarith
        simp [u, n1, n2]
      simp [hu]
    · have hχ : χ c p.2 = 0 := by
        rw [Real.norm_eq_abs] at h2
        have : p.2 ∉ Icc c (c + 1) := fun h => by
          have := h.1; have := h.2
          have : |p.2| ≤ |c| + 1 := by
            rw [abs_le]; constructor <;> linarith [abs_le.1 (le_refl |c|)]
          linarith
        simp [χ, this]
      simp [hχ]

/-- The j-th Paper I orbital, the box envelope on b ∈ [B + j, B + j + 1], as a vector of `Dom`. -/
def ψ (B : ℝ) (j : ℕ) : Dom :=
  ⟨(memLp_hC (B + j)).toLp _, (bdd_hC (B + j)).congr (memLp_hC (B + j)).coeFn_toLp.symm⟩

lemma coe_ψ (B : ℝ) (j : ℕ) : ((ψ B j : L2) : ℝ × ℝ → ℂ) =ᵐ[volume] hC (B + j) :=
  (memLp_hC (B + j)).coeFn_toLp

theorem inner_ψ (B : ℝ) (j k : ℕ) :
    ⟪ψ B j, ψ B k⟫_ℂ = ((max (min (B + j + 1) (B + k + 1) - max (B + j) (B + k)) 0 : ℝ) : ℂ) := by
  rw [Submodule.coe_inner, MeasureTheory.L2.inner_def, ← integral_hBox_mul, ← integral_complex_ofReal]
  refine integral_congr_ae ?_
  filter_upwards [coe_ψ B j, coe_ψ B k] with p hj hk
  rw [hj, hk]
  simp [hC, mul_comm]

lemma overlap_ne {B : ℝ} {j k : ℕ} (h : j ≠ k) :
    max (min (B + j + 1) (B + k + 1) - max (B + j) (B + k)) 0 = 0 := by
  apply max_eq_right
  rcases lt_or_gt_of_ne h with h | h
  · have : (j : ℝ) + 1 ≤ k := by exact_mod_cast h
    rw [min_eq_left (by linarith), max_eq_right (by linarith)]; linarith
  · have : (k : ℝ) + 1 ≤ j := by exact_mod_cast h
    rw [min_eq_right (by linarith), max_eq_left (by linarith)]; linarith

/-- **The Paper I orbitals are orthonormal in L²(ℝ²).** -/
theorem ψ_on (B : ℝ) (N : ℕ) : FNE.ContinuumCAR.CARField.IsON (ψ B) N := by
  intro j k _ _
  rw [inner_ψ]
  split_ifs with h
  · subst h; simp
  · rw [overlap_ne h]; simp


/-! ## Diagonal values: s(ψ_j, ψ_j) = Q(B + j) -/

/-- **Each orbital's stress-form value is the kernel form of Paper I**: s(ψ_j, ψ_j) = Q(B + j). -/
theorem S_ψ (B : ℝ) (j : ℕ) : S (ψ B j) (ψ B j) = (Q (B + j) : ℂ) := by
  rw [S_apply, sfun, ← kernel_form_box, ← integral_complex_ofReal]
  refine integral_congr_ae ?_
  filter_upwards [ig_congr (coe_ψ B j) (coe_ψ B j)] with P hP
  rw [hP]
  simp only [ig, hC, KP, Complex.conj_ofReal]; push_cast; ring

/-- The same number is the smeared stress built from the light-front spinor wavefunction
(`FNE.PaperIKernel.Sexp`, via `orbital_expectation`): the two routes agree. -/
theorem S_ψ_eq_Sexp (B : ℝ) (j : ℕ) : S (ψ B j) (ψ B j) = (Sexp (hBox (B + j)) : ℂ) := by
  rw [S_ψ, orbital_expectation]

theorem S_ψ_neg (B : ℝ) (j : ℕ) : (S (ψ B j) (ψ B j)).re < -(95 / 10 ^ 9) := by
  rw [S_ψ, Complex.ofReal_re]; exact Q_lt _

/-! ## Second quantization: the Slater rule holds for the Paper I stress form -/

section bridge

open FNE.CAR FNE.ContinuumCAR

variable {𝒜 : Type*} [Ring 𝒜] [StarRing 𝒜] [Algebra ℂ 𝒜] [StarModule ℂ 𝒜]
variable (F : CARField Dom 𝒜) (ρ₀ : State 𝒜) (hvac : F.IsVacuum ρ₀)

/-- ⟨dΓ(s)⟩ in the Slater state of the first N Paper I orbitals, cutoff = those orbitals. -/
def slaterStress (B : ℝ) (N : ℕ) : ℂ :=
  (F.slater ρ₀ hvac (ψ B) N (ψ_on B N)).ω (F.dGs S fun i : Fin N => ψ B i)

theorem slaterStress_eq (B : ℝ) (N : ℕ) :
    slaterStress F ρ₀ hvac B N = ∑ j ∈ Finset.range N, (Q (B + j) : ℂ) := by
  have hon : Orthonormal ℂ fun i : Fin N => ψ B i := by
    rw [orthonormal_iff_ite]
    intro i i'
    have := ψ_on B N i i' i.2 i'.2
    rw [this]; simp [Fin.val_inj]
  rw [slaterStress, F.slater_dGs ρ₀ hvac (ψ B) N (ψ_on B N) S _ fun k hk => by
    simpa using CARField.expand_member hon ⟨k, hk⟩]
  exact Finset.sum_congr rfl fun j _ => S_ψ B j

/-- Any cutoff whose span contains the orbitals gives the same value. -/
theorem slaterStress_cutoff (B : ℝ) (N : ℕ) {ι : Type*} [Fintype ι] (e : ι → Dom)
    (hspan : ∀ k < N, ∑ i, ⟪e i, ψ B k⟫_ℂ • e i = ψ B k) :
    (F.slater ρ₀ hvac (ψ B) N (ψ_on B N)).ω (F.dGs S e) = ∑ j ∈ Finset.range N, (Q (B + j) : ℂ) := by
  rw [F.slater_dGs ρ₀ hvac (ψ B) N (ψ_on B N) S e hspan]
  exact Finset.sum_congr rfl fun j _ => S_ψ B j

/-- **The `DiracBridge` of Paper I, with both fields proved**: orbital j = Q(B + j) is the
stress-form value of the j-th orbital, and `slater N` is the real part of ⟨dΓ(s)⟩ in the Slater state of
any continuum CAR field over the domain. -/
def stressBridge (B : ℝ) : DiracBridge B where
  orbital j := (S (ψ B j) (ψ B j)).re
  slater N := (slaterStress F ρ₀ hvac B N).re
  kernel_reduction j := by rw [S_ψ, Complex.ofReal_re]
  slater_rule N := by
    rw [slaterStress_eq, Complex.re_sum]
    exact Finset.sum_congr rfl fun j _ => by rw [S_ψ]

/-- **Paper I, Eq. (12), for the field-theory Slater states**: in every continuum CAR field over the
domain with a vacuum, the mean smeared null stress of the Slater states of the Paper I orbitals is
≤ -9.5e-8 · N and is unbounded below. -/
theorem slater_stress_le (B : ℝ) (N : ℕ) :
    (slaterStress F ρ₀ hvac B N).re ≤ -(95 / 10 ^ 9 : ℝ) * (N : ℝ) :=
  slater_le (stressBridge F ρ₀ hvac B) N

theorem slater_stress_unbounded (B C : ℝ) : ∃ N : ℕ, (slaterStress F ρ₀ hvac B N).re < C :=
  slater_unbounded (stressBridge F ρ₀ hvac B) C

end bridge

end FNE.PaperIStressForm
