/-
# Paper II (draft 2.5), Theorem 2: analytic tools for the packet constructions

* `Fhat_plane`: a measure carried by the plane ⟪ν, x⟫ = c has F̂(0, s ν) = e^{-isc}, modulus one.
* `norm_Fhat_sub_le`, `Hmod`: F̂ is uniformly continuous, with modulus
  H(D) = ∫ |e^{iD·x} - 1| dF, continuous with H(0) = 0.
* `En_lip`: p ↦ E_p is 1-Lipschitz.
* `box_estimate`: for nonnegative packets u, w and a kernel within ε of K on their supports,
  |∫∫ k u w - K (∫u)(∫w)| ≤ ε (∫u)(∫w). This is the paper's "small fixed boxes preserve the
  strict test by uniform continuity after division by the squared profile integral".
* `tent`: a continuous compactly supported nonnegative profile with positive integrals.
-/
import FNE.PaperIIProp2Kernel
import FNE.PaperIIDetTest

open MeasureTheory Filter Topology Real ComplexConjugate
open scoped InnerProductSpace RealInnerProductSpace

noncomputable section

set_option linter.unusedSectionVars false

namespace FNE.PaperIIKernel

variable (F : Measure (ℝ × V3)) [IsProbabilityMeasure F]

/-- A measure carried by the timelike plane ⟪ν, x⟫ = c: F̂ along the normal is a pure phase. -/
lemma Fhat_plane (ν : V3) (c s : ℝ) (hF : ∀ᵐ x ∂F, ⟪ν, x.2⟫ = c) :
    Fhat F (0, s • ν) = Complex.exp (((-(s * c)) : ℝ) * Complex.I) := by
  unfold Fhat
  rw [integral_congr_ae (g := fun _ => Complex.exp (((-(s * c)) : ℝ) * Complex.I))]
  · simp
  · filter_upwards [hF] with x hx
    simp only [zero_mul, zero_sub, real_inner_smul_left, hx]

lemma norm_Fhat_plane (ν : V3) (c s : ℝ) (hF : ∀ᵐ x ∂F, ⟪ν, x.2⟫ = c) :
    ‖Fhat F (0, s • ν)‖ = 1 := by
  rw [Fhat_plane F ν c s hF]; exact Complex.norm_exp_ofReal_mul_I _

lemma Fhat_zero : Fhat F 0 = 1 := by
  unfold Fhat; simp

/-- Modulus of continuity of F̂. -/
def Hmod (D : ℝ × V3) : ℝ :=
  ∫ x, ‖Complex.exp (((D.1 * x.1 - ⟪D.2, x.2⟫ : ℝ) : ℂ) * Complex.I) - 1‖ ∂F

lemma continuous_Hmod : Continuous (Hmod F) := by
  refine continuous_of_dominated (bound := fun _ => 2) (fun D => ?_) (fun D => ?_)
    (integrable_const 2) (Eventually.of_forall fun x => by fun_prop)
  · exact (by fun_prop : Continuous fun x : ℝ × V3 =>
      ‖Complex.exp (((D.1 * x.1 - ⟪D.2, x.2⟫ : ℝ) : ℂ) * Complex.I) - 1‖).aestronglyMeasurable
  · refine Eventually.of_forall fun x => ?_
    rw [norm_norm]
    calc _ ≤ ‖Complex.exp (((D.1 * x.1 - ⟪D.2, x.2⟫ : ℝ) : ℂ) * Complex.I)‖ + ‖(1 : ℂ)‖ :=
          norm_sub_le _ _
      _ = 2 := by rw [norm_exp_phase]; norm_num

lemma Hmod_zero : Hmod F 0 = 0 := by simp [Hmod]

lemma phase_integrable (P : ℝ × V3) :
    Integrable (fun x : ℝ × V3 => Complex.exp (((P.1 * x.1 - ⟪P.2, x.2⟫ : ℝ) : ℂ) * Complex.I)) F :=
  (integrable_const (1 : ℝ)).mono' (continuous_phase' P).aestronglyMeasurable
    (Eventually.of_forall fun x => (norm_exp_phase P x).le)

/-- F̂ is uniformly continuous with modulus `Hmod`. -/
lemma norm_Fhat_sub_le (P P' : ℝ × V3) : ‖Fhat F P - Fhat F P'‖ ≤ Hmod F (P - P') := by
  unfold Fhat Hmod
  rw [← integral_sub (phase_integrable F P) (phase_integrable F P')]
  refine (norm_integral_le_integral_norm _).trans (le_of_eq (integral_congr_ae
    (Eventually.of_forall fun x => ?_)))
  have e : Complex.exp (((P.1 * x.1 - ⟪P.2, x.2⟫ : ℝ) : ℂ) * Complex.I)
      - Complex.exp (((P'.1 * x.1 - ⟪P'.2, x.2⟫ : ℝ) : ℂ) * Complex.I)
      = Complex.exp (((P'.1 * x.1 - ⟪P'.2, x.2⟫ : ℝ) : ℂ) * Complex.I)
        * (Complex.exp ((((P - P').1 * x.1 - ⟪(P - P').2, x.2⟫ : ℝ) : ℂ) * Complex.I) - 1) := by
    rw [mul_sub, ← Complex.exp_add, mul_one]
    congr 2
    simp only [Prod.fst_sub, Prod.snd_sub, inner_sub_left]
    push_cast; ring
  simp only [e, norm_mul, norm_exp_phase, one_mul]

variable (m : ℝ) (n : V3)

/-- p ↦ E_p is 1-Lipschitz. -/
lemma En_lip (p q : V3) : |En m p - En m q| ≤ ‖p - q‖ := by
  have key : ∀ a b : ℝ, 0 ≤ a → 0 ≤ b → √(m ^ 2 + a ^ 2) ≤ √(m ^ 2 + b ^ 2) + |a - b| := by
    intro a b ha hb
    have hS := Real.sqrt_nonneg (m ^ 2 + b ^ 2)
    have hS2 := Real.sq_sqrt (show 0 ≤ m ^ 2 + b ^ 2 by positivity)
    have hbS : b ≤ √(m ^ 2 + b ^ 2) := Real.le_sqrt_of_sq_le (by nlinarith [sq_nonneg m])
    rw [Real.sqrt_le_left (by positivity)]
    have ht := abs_nonneg (a - b)
    have hab : a - b ≤ |a - b| := le_abs_self _
    have hab' : a ^ 2 ≤ b ^ 2 + 2 * b * |a - b| + |a - b| ^ 2 := by
      have : a = b + (a - b) := by ring
      nlinarith [sq_abs (a - b), mul_le_mul_of_nonneg_left hab hb]
    nlinarith [mul_le_mul_of_nonneg_right hbS ht]
  have h1 := key ‖p‖ ‖q‖ (norm_nonneg _) (norm_nonneg _)
  have h2 := key ‖q‖ ‖p‖ (norm_nonneg _) (norm_nonneg _)
  have h3 : |‖p‖ - ‖q‖| ≤ ‖p - q‖ := abs_norm_sub_norm_le p q
  rw [abs_sub_comm ‖q‖] at h2
  unfold En
  rw [abs_sub_le_iff]
  constructor <;> linarith

/-- Box estimate for nonnegative packets. -/
lemma box_estimate (k : V3 → V3 → ℂ) (hk : Continuous fun z : V3 × V3 => k z.1 z.2) (K : ℂ)
    (ε : ℝ) (u w : V3 → ℝ) (hu : Continuous u) (hus : HasCompactSupport u) (hu0 : ∀ p, 0 ≤ u p)
    (hw : Continuous w) (hws : HasCompactSupport w) (hw0 : ∀ p, 0 ≤ w p)
    (hb : ∀ p q, u p ≠ 0 → w q ≠ 0 → ‖k p q - K‖ ≤ ε) :
    ‖(∫ z, k z.1 z.2 * (conj ((u z.1 : ℂ)) * (w z.2 : ℂ)) ∂μ2)
        - K * (((∫ p, u p) * ∫ q, w q : ℝ) : ℂ)‖ ≤ ε * ((∫ p, u p) * ∫ q, w q) := by
  have huc : Continuous fun p => (u p : ℂ) := Complex.continuous_ofReal.comp hu
  have hwc : Continuous fun p => (w p : ℂ) := Complex.continuous_ofReal.comp hw
  have husc : HasCompactSupport fun p => (u p : ℂ) := hus.comp_left Complex.ofReal_zero
  have hwsc : HasCompactSupport fun p => (w p : ℂ) := hws.comp_left Complex.ofReal_zero
  have i1 := kernel_integrand_integrable _ hk huc husc hwc hwsc
  have iu : Integrable u := hu.integrable_of_hasCompactSupport hus
  have iw : Integrable w := hw.integrable_of_hasCompactSupport hws
  have iuw : Integrable (fun z : V3 × V3 => u z.1 * w z.2) μ2 := iu.mul_prod iw
  have hprod : (∫ z, u z.1 * w z.2 ∂μ2) = (∫ p, u p) * ∫ q, w q := integral_prod_mul u w
  have i2 : Integrable (fun z : V3 × V3 => K * ((u z.1 * w z.2 : ℝ) : ℂ)) μ2 :=
    (iuw.ofReal).const_mul K
  have eK : K * (((∫ p, u p) * ∫ q, w q : ℝ) : ℂ) = ∫ z, K * ((u z.1 * w z.2 : ℝ) : ℂ) ∂μ2 := by
    rw [integral_const_mul, integral_complex_ofReal, hprod]
  rw [eK, ← integral_sub i1 i2, ← hprod, ← integral_const_mul]
  refine norm_integral_le_of_norm_le (iuw.const_mul ε) (Eventually.of_forall fun z => ?_)
  have e : k z.1 z.2 * (conj ((u z.1 : ℂ)) * (w z.2 : ℂ)) - K * ((u z.1 * w z.2 : ℝ) : ℂ)
      = (k z.1 z.2 - K) * ((u z.1 * w z.2 : ℝ) : ℂ) := by
    rw [Complex.conj_ofReal]; push_cast; ring
  rw [e, norm_mul, Complex.norm_real, Real.norm_eq_abs,
    abs_of_nonneg (mul_nonneg (hu0 _) (hw0 _))]
  by_cases h1 : u z.1 = 0
  · simp [h1]
  by_cases h2 : w z.2 = 0
  · simp [h2]
  exact mul_le_mul_of_nonneg_right (hb _ _ h1 h2) (mul_nonneg (hu0 _) (hw0 _))

/-- The tent profile max(0, δ - |p|). -/
def tent (δ : ℝ) (p : V3) : ℝ := max 0 (δ - ‖p‖)

lemma tent_nonneg (δ : ℝ) (p : V3) : 0 ≤ tent δ p := le_max_left _ _

lemma continuous_tent (δ : ℝ) : Continuous (tent δ) := by unfold tent; fun_prop

lemma tent_ne_zero {δ : ℝ} {p : V3} (h : tent δ p ≠ 0) : ‖p‖ < δ := by
  unfold tent at h
  by_contra h'
  exact h (max_eq_left (by linarith [not_lt.1 h']))

lemma tent_support (δ : ℝ) : Function.support (tent δ) = Metric.ball 0 δ := by
  ext p
  simp only [Function.mem_support, Metric.mem_ball, dist_zero_right]
  constructor
  · exact tent_ne_zero
  · intro h; unfold tent; rw [max_eq_right (by linarith)]; linarith

lemma hasCompactSupport_tent (δ : ℝ) : HasCompactSupport (tent δ) :=
  HasCompactSupport.intro (isCompact_closedBall (0 : V3) δ) fun p hp => by
    unfold tent
    rw [Metric.mem_closedBall, dist_zero_right, not_le] at hp
    exact max_eq_left (by linarith)

lemma integral_tent_pos {δ : ℝ} (hδ : 0 < δ) : 0 < ∫ p, tent δ p := by
  rw [integral_pos_iff_support_of_nonneg (tent_nonneg δ)
    ((continuous_tent δ).integrable_of_hasCompactSupport (hasCompactSupport_tent δ)),
    tent_support]
  exact Metric.measure_ball_pos _ _ hδ

lemma integral_tent_sq_pos {δ : ℝ} (hδ : 0 < δ) : 0 < ∫ p, tent δ p ^ 2 := by
  have hc : Continuous fun p => tent δ p ^ 2 := (continuous_tent δ).pow 2
  have hs : HasCompactSupport fun p => tent δ p ^ 2 :=
    by simpa [Function.comp_def] using
      (hasCompactSupport_tent δ).comp_left (g := fun t : ℝ => t ^ 2) (by norm_num)
  rw [integral_pos_iff_support_of_nonneg (fun p => sq_nonneg _)
    (hc.integrable_of_hasCompactSupport hs)]
  have : Function.support (fun p => tent δ p ^ 2) = Metric.ball 0 δ := by
    rw [← tent_support]; ext p; simp
  rw [this]
  exact Metric.measure_ball_pos _ _ hδ

section Pert

variable {m n}

lemma norm_lt_En (hm : 0 < m) (p : V3) : ‖p‖ < En m p := by
  unfold En
  exact (Real.lt_sqrt (norm_nonneg p)).2 (by nlinarith [sq_pos_of_pos hm])

lemma abs_inner_le (hn : ‖n‖ ≤ 1) (p : V3) : |⟪n, p⟫| ≤ ‖p‖ :=
  (abs_real_inner_le_norm n p).trans (by nlinarith [norm_nonneg p])

lemma lam_pos (hm : 0 < m) (hn : ‖n‖ ≤ 1) (p : V3) : 0 < lam m n p := by
  unfold lam
  have := abs_inner_le hn p; have := norm_lt_En hm p
  linarith [le_abs_self ⟪n, p⟫]

lemma lam_le (hm : 0 < m) (hn : ‖n‖ ≤ 1) (p : V3) : lam m n p ≤ 2 * En m p := by
  unfold lam
  have := abs_inner_le hn p; have := norm_lt_En hm p
  linarith [neg_abs_le ⟪n, p⟫]

lemma lam_lip (hn : ‖n‖ ≤ 1) (p q : V3) : |lam m n p - lam m n q| ≤ 2 * ‖p - q‖ := by
  unfold lam
  have h1 := En_lip m p q
  have h2 := abs_inner_le hn (p - q)
  rw [inner_sub_right] at h2
  rw [show En m p - ⟪n, p⟫ - (En m q - ⟪n, q⟫) = (En m p - En m q) - (⟪n, p⟫ - ⟪n, q⟫) by ring]
  calc _ ≤ |En m p - En m q| + |⟪n, p⟫ - ⟪n, q⟫| := abs_sub _ _
    _ ≤ _ := by linarith

/-- λ_p / E_p. -/
def xr (m : ℝ) (n p : V3) : ℝ := lam m n p / En m p

lemma xr_pos (hm : 0 < m) (hn : ‖n‖ ≤ 1) (p : V3) : 0 < xr m n p :=
  div_pos (lam_pos hm hn p) (En_pos m hm p)

lemma xr_le (hm : 0 < m) (hn : ‖n‖ ≤ 1) (p : V3) : xr m n p ≤ 2 := by
  unfold xr; rw [div_le_iff₀ (En_pos m hm p)]; exact lam_le hm hn p

lemma xr_lip (hm : 0 < m) (hn : ‖n‖ ≤ 1) (p q : V3) :
    |xr m n p - xr m n q| ≤ 2 * ‖p - q‖ / En m q := by
  have hEp := En_pos m hm p; have hEq := En_pos m hm q
  have e : xr m n p - xr m n q
      = (⟪n, q - p⟫ * En m p + ⟪n, p⟫ * (En m p - En m q)) / (En m p * En m q) := by
    unfold xr lam; rw [inner_sub_right]; field_simp; ring
  rw [e, abs_div, abs_of_pos (mul_pos hEp hEq), div_le_div_iff₀ (mul_pos hEp hEq) hEq]
  have h1 : |⟪n, q - p⟫| ≤ ‖p - q‖ := by rw [← norm_neg, neg_sub]; exact abs_inner_le hn _
  have h2 := abs_inner_le hn p
  have h3 := En_lip m p q
  have h4 := (norm_lt_En hm p).le
  calc |⟪n, q - p⟫ * En m p + ⟪n, p⟫ * (En m p - En m q)| * En m q
      ≤ (|⟪n, q - p⟫| * En m p + |⟪n, p⟫| * |En m p - En m q|) * En m q := by
        gcongr; exact (abs_add_le _ _).trans (by rw [abs_mul, abs_mul, abs_of_pos hEp])
    _ ≤ (‖p - q‖ * En m p + En m p * ‖p - q‖) * En m q := by
        gcongr
        all_goals first | exact h1 | exact h2.trans h4
    _ = 2 * ‖p - q‖ * (En m p * En m q) := by ring

lemma pref_eq (p q : V3) : pref m n p q = √(xr m n p * xr m n q) / (2 * (2 * π) ^ 3) := by
  unfold pref xr; rw [div_mul_div_comm]

lemma abs_sqrt_sub_le {u v : ℝ} (hu : 0 ≤ u) (hv : 0 < v) : |√u - √v| ≤ |u - v| / √v := by
  have hsv := Real.sqrt_pos.2 hv
  have hsu := Real.sqrt_nonneg u
  rw [le_div_iff₀ hsv]
  have e : (√u - √v) * (√u + √v) = u - v := by
    rw [show (√u - √v) * (√u + √v) = √u ^ 2 - √v ^ 2 by ring, Real.sq_sqrt hu, Real.sq_sqrt hv.le]
  calc |√u - √v| * √v ≤ |√u - √v| * (√u + √v) := by gcongr; linarith
    _ = |u - v| := by rw [← abs_of_nonneg (by linarith : 0 ≤ √u + √v), ← abs_mul, e]

/-- **Kernel perturbation.** For p, q within δ of centers p', q' where λ/E ≥ β > 0, the kernel
(1) moves by at most (8δ + (λp'+λq')(4δ(1/Ep' + 1/Eq')/β + 2 H(D))) / (2(2π)³), where D is the
change of the four-momentum difference. -/
lemma Aker_pert (hm : 0 < m) (hn : ‖n‖ ≤ 1) {β δ : ℝ} (hβ : 0 < β) (p q p' q' : V3)
    (hp : ‖p - p'‖ ≤ δ) (hq : ‖q - q'‖ ≤ δ) (hp' : β ≤ xr m n p') (hq' : β ≤ xr m n q') :
    ‖Aker F m n p q - Aker F m n p' q'‖
      ≤ (8 * δ + (lam m n p' + lam m n q') * (4 * δ * (1 / En m p' + 1 / En m q') / β
          + 2 * Hmod F ((P4 m p - P4 m q) - (P4 m p' - P4 m q')))) / (2 * (2 * π) ^ 3) := by
  set C := 2 * (2 * π) ^ 3 with hC
  have hCp : 0 < C := by positivity
  set a := xr m n p; set b := xr m n q; set a' := xr m n p'; set b' := xr m n q'
  have ha := xr_pos hm hn p; have hb := xr_pos hm hn q
  have ha' := xr_pos hm hn p'; have hb' := xr_pos hm hn q'
  have ha2 := xr_le hm hn p; have hb2 := xr_le hm hn q
  have ha2' := xr_le hm hn p'; have hb2' := xr_le hm hn q'
  set s := √(a * b); set s' := √(a' * b')
  have hs2 : s ≤ 2 := by
    rw [show (2 : ℝ) = √(2 ^ 2) by rw [Real.sqrt_sq]; norm_num]
    exact Real.sqrt_le_sqrt (by nlinarith)
  have hs0 : 0 ≤ s := Real.sqrt_nonneg _
  have hs'2 : s' ≤ 2 := by
    rw [show (2 : ℝ) = √(2 ^ 2) by rw [Real.sqrt_sq]; norm_num]
    exact Real.sqrt_le_sqrt (by nlinarith)
  have hs'β : β ≤ s' := by
    rw [show β = √(β ^ 2) from (Real.sqrt_sq hβ.le).symm]
    exact Real.sqrt_le_sqrt (by nlinarith)
  -- |s - s'|
  have hda : |a - a'| ≤ 2 * δ / En m p' :=
    (xr_lip hm hn p p').trans (by gcongr; exact (En_pos m hm p').le)
  have hdb : |b - b'| ≤ 2 * δ / En m q' :=
    (xr_lip hm hn q q').trans (by gcongr; exact (En_pos m hm q').le)
  have hab : |a * b - a' * b'| ≤ 2 * |a - a'| + 2 * |b - b'| := by
    rw [show a * b - a' * b' = (a - a') * b + a' * (b - b') by ring]
    refine (abs_add_le _ _).trans ?_
    rw [abs_mul, abs_mul, abs_of_pos hb, abs_of_pos ha']
    nlinarith [abs_nonneg (a - a'), abs_nonneg (b - b')]
  have hss : |s - s'| ≤ (4 * δ * (1 / En m p' + 1 / En m q')) / β := by
    refine (abs_sqrt_sub_le (by positivity) (by positivity)).trans ?_
    rw [div_le_div_iff₀ (by linarith) hβ]
    have hnum : |a * b - a' * b'| ≤ 4 * δ * (1 / En m p' + 1 / En m q') := by
      have : 2 * |a - a'| + 2 * |b - b'| ≤ 4 * δ * (1 / En m p' + 1 / En m q') := by
        have e1 : 2 * δ / En m p' = 2 * δ * (1 / En m p') := by ring
        have e2 : 2 * δ / En m q' = 2 * δ * (1 / En m q') := by ring
        rw [e1] at hda; rw [e2] at hdb; linarith
      linarith
    have hpos : 0 ≤ 4 * δ * (1 / En m p' + 1 / En m q') := (abs_nonneg _).trans hnum
    calc |a * b - a' * b'| * β ≤ (4 * δ * (1 / En m p' + 1 / En m q')) * β := by gcongr
      _ ≤ _ := by gcongr
  -- |Δλ|
  have hlp := lam_lip (m := m) hn p p'
  have hlq := lam_lip (m := m) hn q q'
  have hll : |(lam m n p + lam m n q) - (lam m n p' + lam m n q')| ≤ 4 * δ := by
    rw [show (lam m n p + lam m n q) - (lam m n p' + lam m n q')
      = (lam m n p - lam m n p') + (lam m n q - lam m n q') by ring]
    exact (abs_add_le _ _).trans (by linarith)
  have hl' : 0 ≤ lam m n p' + lam m n q' := by
    linarith [lam_pos hm hn p', lam_pos hm hn q']
  -- assemble
  have hH := norm_Fhat_sub_le F (P4 m p - P4 m q) (P4 m p' - P4 m q')
  have hF1 := norm_Fhat_le F (P4 m p - P4 m q)
  have hH0 : 0 ≤ Hmod F ((P4 m p - P4 m q) - (P4 m p' - P4 m q')) := (norm_nonneg _).trans hH
  unfold Aker
  rw [pref_eq, pref_eq]
  set L := (lam m n p + lam m n q) * (s / C)
  set L' := (lam m n p' + lam m n q') * (s' / C)
  set G := Fhat F (P4 m p - P4 m q); set G' := Fhat F (P4 m p' - P4 m q')
  have e : (L : ℂ) * G - (L' : ℂ) * G' = ((L - L' : ℝ) : ℂ) * G + (L' : ℂ) * (G - G') := by
    push_cast; ring
  have hL' : 0 ≤ L' := by positivity
  have hLL : |L - L'| ≤ (8 * δ + (lam m n p' + lam m n q') * (4 * δ * (1 / En m p' + 1 / En m q') / β)) / C := by
    rw [show L - L' = ((lam m n p + lam m n q) * s - (lam m n p' + lam m n q') * s') / C by
      simp only [L, L']; ring, abs_div, abs_of_pos hCp]
    gcongr
    rw [show (lam m n p + lam m n q) * s - (lam m n p' + lam m n q') * s'
      = ((lam m n p + lam m n q) - (lam m n p' + lam m n q')) * s
        + (lam m n p' + lam m n q') * (s - s') by ring]
    refine (abs_add_le _ _).trans ?_
    rw [abs_mul, abs_mul, abs_of_nonneg hs0, abs_of_nonneg hl']
    have h1 : |(lam m n p + lam m n q) - (lam m n p' + lam m n q')| * s ≤ 4 * δ * 2 :=
      mul_le_mul hll hs2 hs0 (by linarith [abs_nonneg ((lam m n p + lam m n q) - (lam m n p' + lam m n q'))])
    have h2 := mul_le_mul_of_nonneg_left hss hl'
    linarith
  have hL'b : L' ≤ (lam m n p' + lam m n q') * 2 / C := by
    simp only [L']; rw [mul_div_assoc]; gcongr
  rw [e]
  calc ‖((L - L' : ℝ) : ℂ) * G + (L' : ℂ) * (G - G')‖
      ≤ |L - L'| * 1 + L' * Hmod F ((P4 m p - P4 m q) - (P4 m p' - P4 m q')) := by
        refine (norm_add_le _ _).trans ?_
        rw [norm_mul, norm_mul, Complex.norm_real, Complex.norm_real, Real.norm_eq_abs,
          Real.norm_eq_abs, abs_of_nonneg hL']
        gcongr
    _ ≤ (8 * δ + (lam m n p' + lam m n q') * (4 * δ * (1 / En m p' + 1 / En m q') / β)) / C
          + (lam m n p' + lam m n q') * 2 / C * Hmod F ((P4 m p - P4 m q) - (P4 m p' - P4 m q')) := by
        gcongr; linarith
    _ = _ := by ring

/-- The change of the four-momentum difference has norm at most 2δ. -/
lemma norm_P4_diff_le {δ : ℝ} (p q p' q' : V3) (hp : ‖p - p'‖ ≤ δ) (hq : ‖q - q'‖ ≤ δ) :
    ‖(P4 m p - P4 m q) - (P4 m p' - P4 m q')‖ ≤ 2 * δ := by
  rw [norm_prod_le_iff]
  constructor
  · simp only [P4, Prod.fst_sub, Real.norm_eq_abs]
    have h1 := En_lip m p p'; have h2 := En_lip m q q'
    rw [show En m p - En m q - (En m p' - En m q') = (En m p - En m p') - (En m q - En m q') by ring]
    exact (abs_sub _ _).trans (by linarith)
  · simp only [P4, Prod.snd_sub]
    rw [show p - q - (p' - q') = (p - p') - (q - q') by abel]
    exact (norm_sub_le _ _).trans (by linarith)

end Pert

end FNE.PaperIIKernel
