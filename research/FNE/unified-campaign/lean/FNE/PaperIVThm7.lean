import FNE.PaperIVProp5
/-
# Paper IV, Theorem 7 (lower bound) on a finite space

Paper IV (draft 2.5) Thm 7: at mean budget ⟨H^s⟩ ≤ U (1 ≤ s < 2), a large deficit D = −⟨T⟩ forces
Var(T) ≥ c D^{(4−s)/(2−s)}. The proof has two parts: continuum estimates (‖V‖ ≤ C for
V = T − dΓ(A>), and the weighted Schur bound |⟨χ, dΓ(A>)ψ⟩| ≤ C‖H^{2−s/2}χ‖‖H^{s/2}ψ‖), and then an
abstract argument with the spectral cut P_R = 1_{H ≤ R}. This file proves the abstract argument in
full on any finite space with an energy basis, taking the two estimates as hypotheses.

* `tail_le` : Markov, ‖(1 − P_R)ψ‖² ≤ ⟨H^s⟩/R^s.
* `wt_cut`, `wt_half_sq` : ‖H^{2−s/2}P_Rψ‖ ≤ R^{2−s}‖H^{s/2}ψ‖ and ‖H^{s/2}ψ‖² = ⟨H^s⟩.
* `split_norm`, `cut_dot` : ‖P_Rψ‖² + ‖(1 − P_R)ψ‖² = 1 and ⟨P_Rψ, ψ⟩ = 1 − p.
* `cen_orth` : for Hermitian T the centered output (T − ⟨T⟩)ψ is orthogonal to ψ.
* `bound_R` : for every R > 0, √p · sd(T) ≥ D(1 − p) − C(1 + U R^{2−s}) and p ≤ U/R^s.
* `thm7_finite` : with R = (D/(4CU))^{1/(2−s)}, if D ≥ 8C and (D/(4CU))^{s/(2−s)} ≥ 8U, then
  Var(T) ≥ D²/(4U) · (D/(4CU))^{s/(2−s)}.
* `thm7_power` : the same as Var(T) ≥ D^{(4−s)/(2−s)} / (4U (4CU)^{s/(2−s)}).

The two thresholds are the paper's "for large D" made explicit (constants 8 and 1/2 chosen here).

Not here: the continuum estimates themselves (strip partition, trace-norm bounds, Schur test,
uniformity in the transverse law), the graph bound and weak-output legitimacy, and the sharpness
construction (the negative eigenvalue of the angular kernel and the packet limit).
-/


open scoped Matrix BigOperators ComplexOrder
noncomputable section
set_option linter.unusedSectionVars false

namespace FNE.PaperIV.Thm7

open Matrix

variable {X : Type*} [Fintype X] [DecidableEq X]
variable (e : X → ℝ)

/-- Spectral cut P_R ψ in the energy basis (H diagonal with entries e). -/
def cut (R : ℝ) (ψ : X → ℂ) : X → ℂ := fun x => if e x ≤ R then ψ x else 0
/-- Energy weight H^a v. -/
def wt (a : ℝ) (v : X → ℂ) : X → ℂ := fun x => ((e x ^ a : ℝ) : ℂ) * v x


lemma nsq_toLp (v : X → ℂ) : ‖WithLp.toLp 2 v‖ ^ 2 = ∑ x, Complex.normSq (v x) := by
  rw [Prop5.norm_toLp_sq]
  simp only [dotProduct, Pi.star_apply, Complex.re_sum]
  refine Finset.sum_congr rfl fun x _ => ?_
  rw [Complex.normSq_apply, Complex.mul_re, Complex.star_def, Complex.conj_re, Complex.conj_im]
  ring

/-- Markov: the part above R carries at most ⟨H^s⟩/R^s. -/
lemma tail_le (he : ∀ x, 0 ≤ e x) {R s : ℝ} (hR : 0 < R) (hs : 0 < s) (ψ : X → ℂ) :
    ‖WithLp.toLp 2 (ψ - cut e R ψ)‖ ^ 2 ≤ (∑ x, e x ^ s * Complex.normSq (ψ x)) / R ^ s := by
  rw [nsq_toLp, le_div_iff₀ (Real.rpow_pos_of_pos hR s), Finset.sum_mul]
  refine Finset.sum_le_sum fun x _ => ?_
  simp only [cut, Pi.sub_apply]
  split_ifs with h
  · simp only [sub_self, map_zero, zero_mul]
    exact mul_nonneg (Real.rpow_nonneg (he x) s) (Complex.normSq_nonneg _)
  · rw [sub_zero, mul_comm]
    exact mul_le_mul_of_nonneg_right (Real.rpow_le_rpow hR.le (not_le.1 h).le hs.le)
      (Complex.normSq_nonneg _)

lemma normSq_wt (a : ℝ) (v : X → ℂ) (x : X) :
    Complex.normSq (wt e a v x) = (e x ^ a) ^ 2 * Complex.normSq (v x) := by
  simp only [wt, Complex.normSq_mul, Complex.normSq_ofReal]; ring

lemma wt_half_sq (he : ∀ x, 0 ≤ e x) (s : ℝ) (ψ : X → ℂ) :
    ‖WithLp.toLp 2 (wt e (s / 2) ψ)‖ ^ 2 = ∑ x, e x ^ s * Complex.normSq (ψ x) := by
  rw [nsq_toLp]
  refine Finset.sum_congr rfl fun x _ => ?_
  rw [normSq_wt, ← Real.rpow_natCast, ← Real.rpow_mul (he x)]
  norm_num

/-- On the cut, the weight H^{2−s/2} costs at most R^{2−s} times H^{s/2}. -/
lemma wt_cut (he : ∀ x, 0 ≤ e x) {R s : ℝ} (hR : 0 < R) (hs2 : s < 2) (ψ : X → ℂ) :
    ‖WithLp.toLp 2 (wt e (2 - s / 2) (cut e R ψ))‖ ≤ R ^ (2 - s) * ‖WithLp.toLp 2 (wt e (s / 2) ψ)‖ := by
  have hRp : 0 ≤ R ^ (2 - s) := Real.rpow_nonneg hR.le _
  refine (pow_le_pow_iff_left₀ (norm_nonneg _) (mul_nonneg hRp (norm_nonneg _)) two_ne_zero).1 ?_
  rw [mul_pow, nsq_toLp, nsq_toLp, Finset.mul_sum]
  refine Finset.sum_le_sum fun x _ => ?_
  rw [normSq_wt, normSq_wt]
  simp only [cut]
  split_ifs with h
  · have e1 : e x ^ (2 - s / 2) = e x ^ (2 - s) * e x ^ (s / 2) := by
      rw [← Real.rpow_add' (he x) (by linarith)]; ring_nf
    have e2 : e x ^ (2 - s) ≤ R ^ (2 - s) := Real.rpow_le_rpow (he x) h (by linarith)
    have h0 : 0 ≤ e x ^ (2 - s) := Real.rpow_nonneg (he x) _
    have h0' : 0 ≤ e x ^ (s / 2) := Real.rpow_nonneg (he x) _
    have e3 : e x ^ (2 - s / 2) ≤ R ^ (2 - s) * e x ^ (s / 2) := by
      rw [e1]; exact mul_le_mul_of_nonneg_right e2 h0'
    have e4 := pow_le_pow_left₀ (Real.rpow_nonneg (he x) _) e3 2
    rw [mul_pow] at e4
    have := Complex.normSq_nonneg (ψ x)
    nlinarith
  · simp only [map_zero, mul_zero]
    exact mul_nonneg (sq_nonneg _) (mul_nonneg (sq_nonneg _) (Complex.normSq_nonneg _))

/-- The cut and its complement split the norm. -/
lemma split_norm (R : ℝ) (ψ : X → ℂ) :
    ‖WithLp.toLp 2 (cut e R ψ)‖ ^ 2 + ‖WithLp.toLp 2 (ψ - cut e R ψ)‖ ^ 2
      = ‖WithLp.toLp 2 ψ‖ ^ 2 := by
  rw [nsq_toLp, nsq_toLp, nsq_toLp, ← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun x _ => ?_
  simp only [cut, Pi.sub_apply]
  split_ifs <;> simp

lemma cut_dot (R : ℝ) (ψ : X → ℂ) :
    star (cut e R ψ) ⬝ᵥ ψ = ((‖WithLp.toLp 2 (cut e R ψ)‖ ^ 2 : ℝ) : ℂ) := by
  rw [nsq_toLp]
  simp only [dotProduct, Pi.star_apply, Complex.ofReal_sum]
  refine Finset.sum_congr rfl fun x _ => ?_
  simp only [cut]
  split_ifs
  · rw [Complex.normSq_eq_conj_mul_self]; rfl
  · simp

variable (T : Matrix X X ℂ) (ψ : X → ℂ)

/-- The deficit D = −⟨ψ, Tψ⟩ (real part). -/
def dfc : ℝ := -(star ψ ⬝ᵥ (T *ᵥ ψ)).re
/-- The centered output (T − ⟨T⟩)ψ = (T + D)ψ. -/
def cen : X → ℂ := (T + ((dfc T ψ : ℝ) : ℂ) • (1 : Matrix X X ℂ)) *ᵥ ψ

lemma cen_orth (hT : T.IsHermitian) (h1 : star ψ ⬝ᵥ ψ = 1) : star ψ ⬝ᵥ cen T ψ = 0 := by
  have hq : star (star ψ ⬝ᵥ (T *ᵥ ψ)) = star ψ ⬝ᵥ (T *ᵥ ψ) := by
    have h := FNE.CAR.Claim.star_dot_conjT T ψ ψ
    rw [hT.eq] at h
    have h2 : star (star ψ ⬝ᵥ (T *ᵥ ψ)) = star (T *ᵥ ψ) ⬝ᵥ ψ := by
      simp [dotProduct, star_sum, mul_comm]
    rw [h2, ← h]
  have him : (star ψ ⬝ᵥ (T *ᵥ ψ)).im = 0 := by
    have := congrArg Complex.im hq
    rw [Complex.star_def, Complex.conj_im] at this
    linarith
  rw [cen, add_mulVec, dotProduct_add, Matrix.smul_mulVec, one_mulVec, dotProduct_smul, h1,
    smul_eq_mul, mul_one, dfc]
  apply Complex.ext <;> simp [him]

/-- **Theorem 7, the estimate at each R.** Let T = V + W be Hermitian on a finite space with energy
basis e ≥ 0, ψ a unit vector, 0 < s < 2, and suppose |⟨χ, Vψ⟩| ≤ C‖χ‖ and
|⟨χ, Wψ⟩| ≤ C ‖H^{2−s/2}χ‖ ‖H^{s/2}ψ‖ for every χ, with ⟨H^s⟩ ≤ U. Then for every R > 0, with
p = ‖(1 − P_R)ψ‖² and D = −⟨T⟩,
√p · sd(T) ≥ D(1 − p) − C(1 + U R^{2−s}) and p ≤ U/R^s. -/
theorem bound_R (he : ∀ x, 0 ≤ e x) {s C U : ℝ} (hs : 0 < s) (hs2 : s < 2) (hC : 0 ≤ C)
    (V W : Matrix X X ℂ) (hTVW : T = V + W) (hT : T.IsHermitian) (h1 : star ψ ⬝ᵥ ψ = 1)
    (hV : ∀ χ : X → ℂ, ‖star χ ⬝ᵥ (V *ᵥ ψ)‖ ≤ C * ‖WithLp.toLp 2 χ‖)
    (hW : ∀ χ : X → ℂ, ‖star χ ⬝ᵥ (W *ᵥ ψ)‖
      ≤ C * (‖WithLp.toLp 2 (wt e (2 - s / 2) χ)‖ * ‖WithLp.toLp 2 (wt e (s / 2) ψ)‖))
    (hU : ∑ x, e x ^ s * Complex.normSq (ψ x) ≤ U) {R : ℝ} (hR : 0 < R) :
    dfc T ψ * (1 - ‖WithLp.toLp 2 (ψ - cut e R ψ)‖ ^ 2) - C * (1 + U * R ^ (2 - s))
        ≤ ‖WithLp.toLp 2 (ψ - cut e R ψ)‖ * ‖WithLp.toLp 2 (cen T ψ)‖ ∧
      ‖WithLp.toLp 2 (ψ - cut e R ψ)‖ ^ 2 ≤ U / R ^ s := by
  refine ⟨?_, (tail_le e he hR hs ψ).trans (div_le_div_of_nonneg_right hU (Real.rpow_nonneg hR.le _))⟩
  set χ := cut e R ψ
  set n := ‖WithLp.toLp 2 (ψ - χ)‖
  have hψ1 : ‖WithLp.toLp 2 ψ‖ ^ 2 = 1 := by rw [Prop5.norm_toLp_sq, h1]; simp
  have hsp := split_norm e R ψ
  rw [hψ1] at hsp
  have hχ1 : ‖WithLp.toLp 2 χ‖ ≤ 1 := by
    have : ‖WithLp.toLp 2 χ‖ ^ 2 ≤ 1 := by nlinarith [sq_nonneg n]
    nlinarith [norm_nonneg (WithLp.toLp 2 χ)]
  -- upper: Cauchy–Schwarz on the complement
  have hup : ‖star χ ⬝ᵥ cen T ψ‖ ≤ n * ‖WithLp.toLp 2 (cen T ψ)‖ := by
    have e0 : star χ ⬝ᵥ cen T ψ = -(star (ψ - χ) ⬝ᵥ cen T ψ) := by
      rw [star_sub, sub_dotProduct, cen_orth T ψ hT h1]; ring
    rw [e0, norm_neg, ← Prop5.inner_toLp]
    exact norm_inner_le_norm _ _
  -- the T term
  have hTt : ‖star χ ⬝ᵥ (T *ᵥ ψ)‖ ≤ C * (1 + U * R ^ (2 - s)) := by
    rw [hTVW, add_mulVec, dotProduct_add]
    refine (norm_add_le _ _).trans ?_
    have h1' := (hV χ).trans (mul_le_mul_of_nonneg_left hχ1 hC)
    have h2 := hW χ
    have hw := wt_cut e he hR hs2 ψ
    have hsq := wt_half_sq e he s ψ
    have hn0 := norm_nonneg (WithLp.toLp 2 (wt e (s / 2) ψ))
    have hRp : 0 ≤ R ^ (2 - s) := Real.rpow_nonneg hR.le _
    have h3 : ‖WithLp.toLp 2 (wt e (2 - s / 2) χ)‖ * ‖WithLp.toLp 2 (wt e (s / 2) ψ)‖
        ≤ R ^ (2 - s) * U := by
      calc _ ≤ R ^ (2 - s) * ‖WithLp.toLp 2 (wt e (s / 2) ψ)‖ * ‖WithLp.toLp 2 (wt e (s / 2) ψ)‖ :=
            mul_le_mul_of_nonneg_right hw hn0
        _ = R ^ (2 - s) * ‖WithLp.toLp 2 (wt e (s / 2) ψ)‖ ^ 2 := by ring
        _ ≤ R ^ (2 - s) * U := by rw [hsq]; exact mul_le_mul_of_nonneg_left hU hRp
    have h4 := h2.trans (mul_le_mul_of_nonneg_left h3 hC)
    nlinarith
  -- the identity
  have hid : star χ ⬝ᵥ cen T ψ
      = star χ ⬝ᵥ (T *ᵥ ψ) + ((dfc T ψ * (1 - n ^ 2) : ℝ) : ℂ) := by
    rw [cen, add_mulVec, dotProduct_add, Matrix.smul_mulVec, one_mulVec, dotProduct_smul,
      cut_dot, smul_eq_mul]
    have : ‖WithLp.toLp 2 χ‖ ^ 2 = 1 - n ^ 2 := by linarith
    rw [this]; push_cast; ring
  have hlow : dfc T ψ * (1 - n ^ 2) - ‖star χ ⬝ᵥ (T *ᵥ ψ)‖ ≤ ‖star χ ⬝ᵥ cen T ψ‖ := by
    rw [hid]
    have := norm_sub_norm_le (((dfc T ψ * (1 - n ^ 2) : ℝ) : ℂ)) (-(star χ ⬝ᵥ (T *ᵥ ψ)))
    rw [sub_neg_eq_add, norm_neg, Complex.norm_real, Real.norm_eq_abs, add_comm] at this
    linarith [le_abs_self (dfc T ψ * (1 - n ^ 2))]
  linarith

/-- **Theorem 7 on a finite space (lower bound).** Under the hypotheses of `bound_R` with C, U > 0,
if D = −⟨T⟩ satisfies D ≥ 8C and (D/(4CU))^{s/(2−s)} ≥ 8U, then
Var(T) = ‖(T − ⟨T⟩)ψ‖² ≥ D²/(4U) · (D/(4CU))^{s/(2−s)}, which is c·D^{(4−s)/(2−s)}.
The cut is R = (D/(4CU))^{1/(2−s)}, as in the paper. -/
theorem thm7_finite (he : ∀ x, 0 ≤ e x) {s C U : ℝ} (hs : 0 < s) (hs2 : s < 2) (hC : 0 < C)
    (hU0 : 0 < U) (V W : Matrix X X ℂ) (hTVW : T = V + W) (hT : T.IsHermitian)
    (h1 : star ψ ⬝ᵥ ψ = 1)
    (hV : ∀ χ : X → ℂ, ‖star χ ⬝ᵥ (V *ᵥ ψ)‖ ≤ C * ‖WithLp.toLp 2 χ‖)
    (hW : ∀ χ : X → ℂ, ‖star χ ⬝ᵥ (W *ᵥ ψ)‖
      ≤ C * (‖WithLp.toLp 2 (wt e (2 - s / 2) χ)‖ * ‖WithLp.toLp 2 (wt e (s / 2) ψ)‖))
    (hU : ∑ x, e x ^ s * Complex.normSq (ψ x) ≤ U)
    (hD8 : 8 * C ≤ dfc T ψ) (hDU : 8 * U ≤ (dfc T ψ / (4 * C * U)) ^ (s / (2 - s))) :
    dfc T ψ ^ 2 / (4 * U) * (dfc T ψ / (4 * C * U)) ^ (s / (2 - s))
      ≤ ‖WithLp.toLp 2 (cen T ψ)‖ ^ 2 := by
  set D := dfc T ψ
  have hD : 0 < D := by linarith
  set x := D / (4 * C * U)
  have hx : 0 < x := by positivity
  set R := x ^ (1 / (2 - s))
  have hR : 0 < R := Real.rpow_pos_of_pos hx _
  have hR2 : R ^ (2 - s) = x := by
    rw [← Real.rpow_mul hx.le, one_div_mul_cancel (by linarith : (2 - s) ≠ 0), Real.rpow_one]
  have hRs : R ^ s = x ^ (s / (2 - s)) := by
    rw [← Real.rpow_mul hx.le]; congr 1; ring
  obtain ⟨hb, hp⟩ := bound_R e T ψ he hs hs2 hC.le V W hTVW hT h1 hV hW hU hR
  set n := ‖WithLp.toLp 2 (ψ - cut e R ψ)‖
  set sd := ‖WithLp.toLp 2 (cen T ψ)‖
  rw [hR2, hRs] at *
  set y := x ^ (s / (2 - s))
  have hy : 0 < y := by linarith
  have hp8 : n ^ 2 ≤ 1 / 8 := by
    refine hp.trans ?_
    rw [div_le_div_iff₀ hy (by norm_num)]; linarith
  have hCx : C * (U * x) = D / 4 := by
    simp only [x]; field_simp
  have hnsd : D / 2 ≤ n * sd := by nlinarith
  have hn0 : 0 ≤ n := norm_nonneg _
  have hsd0 : 0 ≤ sd := norm_nonneg _
  have hsq : D ^ 2 / 4 ≤ n ^ 2 * sd ^ 2 := by nlinarith
  have hk : D ^ 2 / 4 ≤ U / y * sd ^ 2 :=
    hsq.trans (mul_le_mul_of_nonneg_right hp (sq_nonneg _))
  rw [div_mul_eq_mul_div, div_le_iff₀ (by positivity)]
  rw [div_mul_eq_mul_div, le_div_iff₀ hy] at hk
  nlinarith

/-- The same bound in the paper's exponent form: Var(T) ≥ D^{(4−s)/(2−s)} / (4U (4CU)^{s/(2−s)}). -/
theorem thm7_power (he : ∀ x, 0 ≤ e x) {s C U : ℝ} (hs : 0 < s) (hs2 : s < 2) (hC : 0 < C)
    (hU0 : 0 < U) (V W : Matrix X X ℂ) (hTVW : T = V + W) (hT : T.IsHermitian)
    (h1 : star ψ ⬝ᵥ ψ = 1)
    (hV : ∀ χ : X → ℂ, ‖star χ ⬝ᵥ (V *ᵥ ψ)‖ ≤ C * ‖WithLp.toLp 2 χ‖)
    (hW : ∀ χ : X → ℂ, ‖star χ ⬝ᵥ (W *ᵥ ψ)‖
      ≤ C * (‖WithLp.toLp 2 (wt e (2 - s / 2) χ)‖ * ‖WithLp.toLp 2 (wt e (s / 2) ψ)‖))
    (hU : ∑ x, e x ^ s * Complex.normSq (ψ x) ≤ U)
    (hD8 : 8 * C ≤ dfc T ψ) (hDU : 8 * U ≤ (dfc T ψ / (4 * C * U)) ^ (s / (2 - s))) :
    dfc T ψ ^ ((4 - s) / (2 - s)) / (4 * U * (4 * C * U) ^ (s / (2 - s)))
      ≤ ‖WithLp.toLp 2 (cen T ψ)‖ ^ 2 := by
  have h := thm7_finite e T ψ he hs hs2 hC hU0 V W hTVW hT h1 hV hW hU hD8 hDU
  have hD : 0 < dfc T ψ := by linarith
  have hk : 0 < 4 * C * U := by positivity
  have e1 : dfc T ψ ^ ((4 - s) / (2 - s)) = dfc T ψ ^ 2 * dfc T ψ ^ (s / (2 - s)) := by
    rw [← Real.rpow_natCast, ← Real.rpow_add hD]; congr 1; field_simp; ring
  rw [Real.div_rpow hD.le hk.le] at h
  convert h using 1
  rw [e1]; field_simp

end FNE.PaperIV.Thm7
