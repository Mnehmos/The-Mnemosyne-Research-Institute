/-
Paper II (FNE-II 2.5), Theorem 1: link from the window identity to the paper's kernels.

The windowed stress uses the light-cone coordinates Pt = (P0, (P0 - n.P)/2, t1.P, t2.P) of the
on-shell momentum, the mode factor mf with mf(p) mf(q) Ep Eq / 4 = pref, and the electron and
positron windows Ve, Vd. With F the measure whose Fourier transform is the square of the window
overlap, the weighted window products reproduce exactly the electron kernel Aker (kernel_A), the
positron kernel -Aker (kernel_D) and the pair kernel Bker (kernel_B). Swapping integrals
(fubini_rank) turns these into the packet matrices Amat, Bmat of Proposition 2, so the finite CAR
lower bound of PaperIIThm1CAR applies to the physical stress (thm1_kernels). Convergence of the
integrals (finiteness of the paper's constant C) is carried as explicit hypotheses.
-/
import FNE.PaperIIThm1Fourier
import FNE.PaperIIThm1CAR
import FNE.PaperIIProp2Kernel

open MeasureTheory Real ComplexConjugate
open scoped FourierTransform RealInnerProductSpace

noncomputable section
set_option linter.unusedSectionVars false

namespace FNE.PaperIIThm1Link
open FNE.PaperIIKernel FNE.PaperIIThm1Fourier LineDeriv

section Real
variable {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V]

/-- Directional derivatives of a real-valued Schwartz function are real. -/
theorem lineDeriv_real (f : SchwartzMap V ℂ) (hf : ∀ x, conj (f x) = f x) (m x : V) :
    conj ((∂_{m} f) x) = (∂_{m} f) x := by
  rw [SchwartzMap.lineDerivOp_apply_eq_fderiv]
  have hd : HasFDerivAt (fun y => conj (f y))
      ((Complex.conjCLE : ℂ →L[ℝ] ℂ).comp (fderiv ℝ (f : V → ℂ) x)) x :=
    Complex.conjCLE.hasFDerivAt.comp x f.differentiableAt.hasFDerivAt
  have he : (fun y => conj (f y)) = (f : V → ℂ) := funext hf
  rw [he] at hd
  have := congrArg (fun L : V →L[ℝ] ℂ => L m) hd.fderiv
  simp only [ContinuousLinearMap.comp_apply] at this
  exact this.symm

end Real

abbrev V4 := EuclideanSpace ℝ (Fin 4)

/-- Window directions: e-axis and (a, q1, q2) axes, with weights c = (1, 1/4, 1/4). -/
def be : V4 := EuclideanSpace.single 0 1
def bs : Fin 3 → V4 := ![EuclideanSpace.single 1 1, EuclideanSpace.single 2 1,
  EuclideanSpace.single 3 1]
def cs : Fin 3 → ℝ := ![1, 1 / 4, 1 / 4]

lemma inner_single (v : V4) (i : Fin 4) : ⟪v, EuclideanSpace.single i (1 : ℝ)⟫ = v i := by
  simp [EuclideanSpace.inner_single_right]

/-- On shell, the window multiplier is the null-stress multiplier e e' (a + a')/2. -/
theorem M_shell (m : ℝ) (P P' : V4)
    (hP : P 0 * P 1 = P 1 ^ 2 + (P 2 ^ 2 + P 3 ^ 2 + m ^ 2) / 4)
    (hP' : P' 0 * P' 1 = P' 1 ^ 2 + (P' 2 ^ 2 + P' 3 ^ 2 + m ^ 2) / 4) :
    ((m ^ 2 / 4 : ℝ) : ℂ) * ⟪(1 / 2 : ℝ) • (P + P'), be⟫
      + ∑ i ∈ Finset.univ, (cs i : ℂ) * ((⟪(1 / 2 : ℝ) • (P + P'), be⟫ : ℂ)
          * ⟪(1 / 2 : ℝ) • (P + P'), bs i⟫ * ⟪(1 / 2 : ℝ) • (P + P'), bs i⟫
        + 1 / 4 * ⟪(1 / 2 : ℝ) • (P + P'), be⟫ * ⟪P - P', bs i⟫ * ⟪P - P', bs i⟫
        - 1 / 2 * ⟪P - P', be⟫ * ⟪(1 / 2 : ℝ) • (P + P'), bs i⟫ * ⟪P - P', bs i⟫)
      = ((P 0 * P' 0 * ((P 1 + P' 1) / 2) : ℝ) : ℂ) := by
  have h := FNE.PaperIIThm1.shell_multiplier m (P 0) (P 1) (P 2) (P 3) (P' 0) (P' 1) (P' 2) (P' 3)
    hP hP'
  have hc := congrArg (fun x : ℝ => (x : ℂ)) h
  simp only [Fin.sum_univ_three, be, bs, cs, inner_single, Matrix.cons_val_zero,
    Matrix.cons_val_one, Matrix.cons_val_two, Matrix.vecHead, Matrix.vecTail, Function.comp_apply,
    Fin.succ_zero_eq_one, Fin.succ_one_eq_two, PiLp.smul_apply, PiLp.add_apply, PiLp.sub_apply,
    smul_eq_mul] at hc ⊢
  push_cast at hc ⊢
  linear_combination -hc

section Coords
variable (n t1 t2 : V3)

/-- Signed light-cone coordinates (e, a, q1, q2) of a four-momentum, with a = (P0 - n.P)/2. -/
def Pt (P : ℝ × V3) : V4 := !₂[P.1, (P.1 - ⟪n, P.2⟫) / 2, ⟪t1, P.2⟫, ⟪t2, P.2⟫]

lemma Pt_sub (P Q : ℝ × V3) : Pt n t1 t2 (P - Q) = Pt n t1 t2 P - Pt n t1 t2 Q := by
  ext i; fin_cases i <;> simp [Pt, inner_sub_right]; ring

lemma Pt_add (P Q : ℝ × V3) : Pt n t1 t2 (P + Q) = Pt n t1 t2 P + Pt n t1 t2 Q := by
  ext i; fin_cases i <;> simp [Pt, inner_add_right]; ring

lemma Pt_neg (P : ℝ × V3) : Pt n t1 t2 (-P) = -Pt n t1 t2 P := by
  ext i; fin_cases i <;> simp [Pt, inner_neg_right]; ring

/-- Every signed on-shell momentum ±Pt(P4 p) satisfies e a = L(a, q). -/
lemma Pt_shell (m : ℝ) (hframe : ∀ p : V3, ‖p‖ ^ 2 = ⟪n, p⟫ ^ 2 + ⟪t1, p⟫ ^ 2 + ⟪t2, p⟫ ^ 2)
    (σ : ℝ) (hσ : σ ^ 2 = 1) (p : V3) :
    (σ • Pt n t1 t2 (P4 m p)) 0 * (σ • Pt n t1 t2 (P4 m p)) 1
      = (σ • Pt n t1 t2 (P4 m p)) 1 ^ 2 + ((σ • Pt n t1 t2 (P4 m p)) 2 ^ 2
        + (σ • Pt n t1 t2 (P4 m p)) 3 ^ 2 + m ^ 2) / 4 := by
  have hE : En m p ^ 2 = m ^ 2 + ‖p‖ ^ 2 := Real.sq_sqrt (by positivity)
  simp only [Pt, P4, PiLp.smul_apply, smul_eq_mul]
  simp
  rw [hframe p] at hE
  linear_combination σ ^ 2 / 4 * hE + m ^ 2 / 4 * hσ

end Coords

section Kernels

lemma e_mul_conj (X a b : V4) :
    (𝐞 ⟪X, a⟫ : ℂ) * conj (𝐞 ⟪X, b⟫ : ℂ) = 𝐞 ⟪X, a - b⟫ := by
  rw [← Circle.coe_inv_eq_conj, ← AddChar.map_neg_eq_inv, ← Circle.coe_mul,
    ← AddChar.map_add_eq_mul, inner_sub_right, sub_eq_add_neg]

lemma e_mul (X a b : V4) : (𝐞 ⟪X, a⟫ : ℂ) * (𝐞 ⟪X, b⟫ : ℂ) = 𝐞 ⟪X, a + b⟫ := by
  rw [← Circle.coe_mul, ← AddChar.map_add_eq_mul, inner_add_right]

variable (g : SchwartzMap V4 ℂ)

theorem wS_real (hg : ∀ x, conj (g x) = g x) {ι : Type*} (s : Finset ι) (c : ι → ℝ) (b : ι → V4)
    (e : V4) (μ0 : ℝ) (x ξ : V4) : conj (wS g s c b e μ0 x ξ) = wS g s c b e μ0 x ξ := by
  have h1 : ∀ a : V4, conj ((∂_{a} g : SchwartzMap V4 ℂ) x) = (∂_{a} g : SchwartzMap V4 ℂ) x :=
    fun a => lineDeriv_real g hg a x
  have h2 : ∀ a b : V4, conj ((∂_{a} (∂_{b} g) : SchwartzMap V4 ℂ) x)
      = (∂_{a} (∂_{b} g) : SchwartzMap V4 ℂ) x := fun a b =>
    lineDeriv_real (∂_{b} g) (fun y => lineDeriv_real g hg b y) a x
  simp only [wS, wD, wV, map_add, map_sub, map_mul, map_sum, map_div₀, Complex.conj_ofReal, hg,
    h1, h2, map_ofNat, map_pow, map_neg]

variable (m : ℝ) (n t1 t2 : V3)

lemma lam_nonneg (hn : ‖n‖ = 1) (p : V3) : 0 ≤ lam m n p := by
  unfold lam En
  have h1 : ⟪n, p⟫ ≤ ‖p‖ := by
    have := real_inner_le_norm n p; rwa [hn, one_mul] at this
  have h2 : ‖p‖ ≤ √(m ^ 2 + ‖p‖ ^ 2) :=
    Real.le_sqrt_of_sq_le (by nlinarith [sq_nonneg m])
  linarith

/-- Mode factor √(2λ/(E³(2π)³)): η = h/e and the paper's packet normalisation. -/
def mf (p : V3) : ℝ := √(2 * lam m n p / En m p ^ 3 / (2 * π) ^ 3)

lemma mf_mul (hm : 0 < m) (hn : ‖n‖ = 1) (p q : V3) :
    mf m n p * mf m n q * (En m p * En m q / 4) = pref m n p q := by
  have hEp := En_pos m hm p
  have hEq := En_pos m hm q
  have hlp := lam_nonneg m n hn p
  have hlq := lam_nonneg m n hn q
  have hπ := Real.pi_pos
  have hAp : 0 ≤ 2 * lam m n p / En m p ^ 3 / (2 * π) ^ 3 := by positivity
  have hAq : 0 ≤ 2 * lam m n q / En m q ^ 3 / (2 * π) ^ 3 := by positivity
  have hc : 0 ≤ En m p * En m q / 4 := by positivity
  have hd : 0 ≤ 1 / (2 * (2 * π) ^ 3) := by positivity
  have key : 2 * lam m n p / En m p ^ 3 / (2 * π) ^ 3 * (2 * lam m n q / En m q ^ 3 / (2 * π) ^ 3)
      * (En m p * En m q / 4) ^ 2
      = lam m n p * lam m n q / (En m p * En m q) * (1 / (2 * (2 * π) ^ 3)) ^ 2 := by
    field_simp; ring
  calc mf m n p * mf m n q * (En m p * En m q / 4)
      = √(2 * lam m n p / En m p ^ 3 / (2 * π) ^ 3 * (2 * lam m n q / En m q ^ 3 / (2 * π) ^ 3)
          * (En m p * En m q / 4) ^ 2) := by
        rw [Real.sqrt_mul (mul_nonneg hAp hAq), Real.sqrt_mul hAp, Real.sqrt_sq hc]; rfl
    _ = √(lam m n p * lam m n q / (En m p * En m q) * (1 / (2 * (2 * π) ^ 3)) ^ 2) := by rw [key]
    _ = pref m n p q := by
        rw [Real.sqrt_mul (by positivity), Real.sqrt_sq hd]; unfold pref; ring

/-- Electron window: mode factor times conj ĝ(P̃ - ξ) times the plane wave at X. -/
def Ve (θ : V4 × V4) (p : V3) : ℂ :=
  (mf m n p : ℂ) * conj (𝓕 (g : V4 → ℂ) (Pt n t1 t2 (P4 m p) - θ.2))
    * (𝐞 ⟪θ.1, Pt n t1 t2 (P4 m p)⟫ : ℂ)

/-- Positron window (negative signed momentum, sign chosen for the pair block). -/
def Vd (θ : V4 × V4) (p : V3) : ℂ :=
  -(mf m n p : ℂ) * 𝓕 (g : V4 → ℂ) (-Pt n t1 t2 (P4 m p) - θ.2)
    * (𝐞 ⟪θ.1, Pt n t1 t2 (P4 m p)⟫ : ℂ)

/-- The weight s = w S (real). -/
def sw (θ : V4 × V4) : ℝ := (wS g Finset.univ cs bs be (m ^ 2 / 4) θ.1 θ.2).re

lemma sw_coe (hg : ∀ x, conj (g x) = g x) (θ : V4 × V4) :
    (sw g m θ : ℂ) = wS g Finset.univ cs bs be (m ^ 2 / 4) θ.1 θ.2 :=
  Complex.conj_eq_iff_re.mp (wS_real g hg _ _ _ _ _ _ _)

lemma shell1 (hframe : ∀ p : V3, ‖p‖ ^ 2 = ⟪n, p⟫ ^ 2 + ⟪t1, p⟫ ^ 2 + ⟪t2, p⟫ ^ 2) (p : V3) :
    Pt n t1 t2 (P4 m p) 0 * Pt n t1 t2 (P4 m p) 1 = Pt n t1 t2 (P4 m p) 1 ^ 2
      + (Pt n t1 t2 (P4 m p) 2 ^ 2 + Pt n t1 t2 (P4 m p) 3 ^ 2 + m ^ 2) / 4 := by
  have := Pt_shell n t1 t2 m hframe 1 (by norm_num) p
  simpa only [one_smul] using this

lemma shell_neg (hframe : ∀ p : V3, ‖p‖ ^ 2 = ⟪n, p⟫ ^ 2 + ⟪t1, p⟫ ^ 2 + ⟪t2, p⟫ ^ 2) (p : V3) :
    (-Pt n t1 t2 (P4 m p)) 0 * (-Pt n t1 t2 (P4 m p)) 1 = (-Pt n t1 t2 (P4 m p)) 1 ^ 2
      + ((-Pt n t1 t2 (P4 m p)) 2 ^ 2 + (-Pt n t1 t2 (P4 m p)) 3 ^ 2 + m ^ 2) / 4 := by
  have := Pt_shell n t1 t2 m hframe (-1) (by norm_num) p
  simpa only [neg_one_smul] using this

lemma Pt0 (p : V3) : Pt n t1 t2 (P4 m p) 0 = En m p := by simp [Pt, P4]
lemma Pt1 (p : V3) : Pt n t1 t2 (P4 m p) 1 = lam m n p / 2 := by simp [Pt, P4, lam]

/-- **Electron kernel**: ∫ w S Ve(p) conj Ve(q) = A(p, q). -/
theorem kernel_A (hg : ∀ x, conj (g x) = g x) (hm : 0 < m) (hn : ‖n‖ = 1)
    (hframe : ∀ p : V3, ‖p‖ ^ 2 = ⟪n, p⟫ ^ 2 + ⟪t1, p⟫ ^ 2 + ⟪t2, p⟫ ^ 2)
    (F : Measure (ℝ × V3))
    (hF : ∀ D, Fhat F D = (∫ x, g x * g x * (𝐞 ⟪x, Pt n t1 t2 D⟫ : ℂ)) ^ 2) (p q : V3) :
    ∫ θ : V4 × V4, (sw g m θ : ℂ) * (Ve g m n t1 t2 θ p * conj (Ve g m n t1 t2 θ q))
        ∂(volume.prod volume) = Aker F m n p q := by
  have hpt : ∀ θ : V4 × V4, (sw g m θ : ℂ) * (Ve g m n t1 t2 θ p * conj (Ve g m n t1 t2 θ q))
      = ((mf m n p * mf m n q : ℝ) : ℂ) * (wS g Finset.univ cs bs be (m ^ 2 / 4) θ.1 θ.2
        * (𝐞 ⟪θ.1, Pt n t1 t2 (P4 m p) - Pt n t1 t2 (P4 m q)⟫ : ℂ)
        * Wxi g (Pt n t1 t2 (P4 m p)) (Pt n t1 t2 (P4 m q)) θ.2) := by
    intro θ
    rw [sw_coe g m hg, ← e_mul_conj]
    simp only [Ve, Wxi, map_mul, Complex.conj_ofReal, Complex.conj_conj]
    push_cast; ring
  rw [integral_congr_ae (Filter.Eventually.of_forall hpt), integral_const_mul,
    window_identity g hg, M_shell m _ _ (shell1 m n t1 t2 hframe p) (shell1 m n t1 t2 hframe q),
    ← Pt_sub, ← hF, Aker, Pt0, Pt0, Pt1, Pt1, ← mf_mul m n hm hn p q]
  push_cast; ring

/-- **Positron kernel**: ∫ w S Vd(p) conj Vd(q) = -A(p, q). -/
theorem kernel_D (hg : ∀ x, conj (g x) = g x) (hm : 0 < m) (hn : ‖n‖ = 1)
    (hframe : ∀ p : V3, ‖p‖ ^ 2 = ⟪n, p⟫ ^ 2 + ⟪t1, p⟫ ^ 2 + ⟪t2, p⟫ ^ 2)
    (F : Measure (ℝ × V3))
    (hF : ∀ D, Fhat F D = (∫ x, g x * g x * (𝐞 ⟪x, Pt n t1 t2 D⟫ : ℂ)) ^ 2) (p q : V3) :
    ∫ θ : V4 × V4, (sw g m θ : ℂ) * (Vd g m n t1 t2 θ p * conj (Vd g m n t1 t2 θ q))
        ∂(volume.prod volume) = -Aker F m n p q := by
  have hsub : -Pt n t1 t2 (P4 m q) - -Pt n t1 t2 (P4 m p) = Pt n t1 t2 (P4 m p - P4 m q) := by
    rw [Pt_sub]; abel
  have hpt : ∀ θ : V4 × V4, (sw g m θ : ℂ) * (Vd g m n t1 t2 θ p * conj (Vd g m n t1 t2 θ q))
      = ((mf m n p * mf m n q : ℝ) : ℂ) * (wS g Finset.univ cs bs be (m ^ 2 / 4) θ.1 θ.2
        * (𝐞 ⟪θ.1, -Pt n t1 t2 (P4 m q) - -Pt n t1 t2 (P4 m p)⟫ : ℂ)
        * Wxi g (-Pt n t1 t2 (P4 m q)) (-Pt n t1 t2 (P4 m p)) θ.2) := by
    intro θ
    rw [sw_coe g m hg, hsub, Pt_sub, ← e_mul_conj]
    simp only [Vd, Wxi, map_mul, map_neg, Complex.conj_ofReal, Complex.conj_conj]
    push_cast; ring
  rw [integral_congr_ae (Filter.Eventually.of_forall hpt), integral_const_mul,
    window_identity g hg, M_shell m _ _ (shell_neg m n t1 t2 hframe q)
      (shell_neg m n t1 t2 hframe p), hsub, ← hF, Aker]
  simp only [PiLp.neg_apply, Pt0, Pt1]
  rw [← mf_mul m n hm hn p q]
  push_cast; ring

/-- **Pair kernel**: ∫ w S Ve(p) Vd(q) = B(p, q). -/
theorem kernel_B (hg : ∀ x, conj (g x) = g x) (hm : 0 < m) (hn : ‖n‖ = 1)
    (hframe : ∀ p : V3, ‖p‖ ^ 2 = ⟪n, p⟫ ^ 2 + ⟪t1, p⟫ ^ 2 + ⟪t2, p⟫ ^ 2)
    (F : Measure (ℝ × V3))
    (hF : ∀ D, Fhat F D = (∫ x, g x * g x * (𝐞 ⟪x, Pt n t1 t2 D⟫ : ℂ)) ^ 2) (p q : V3) :
    ∫ θ : V4 × V4, (sw g m θ : ℂ) * (Ve g m n t1 t2 θ p * Vd g m n t1 t2 θ q)
        ∂(volume.prod volume) = Bker F m n p q := by
  have hadd : Pt n t1 t2 (P4 m p) - -Pt n t1 t2 (P4 m q) = Pt n t1 t2 (P4 m p + P4 m q) := by
    rw [Pt_add, sub_neg_eq_add]
  have hpt : ∀ θ : V4 × V4, (sw g m θ : ℂ) * (Ve g m n t1 t2 θ p * Vd g m n t1 t2 θ q)
      = -((mf m n p * mf m n q : ℝ) : ℂ) * (wS g Finset.univ cs bs be (m ^ 2 / 4) θ.1 θ.2
        * (𝐞 ⟪θ.1, Pt n t1 t2 (P4 m p) - -Pt n t1 t2 (P4 m q)⟫ : ℂ)
        * Wxi g (Pt n t1 t2 (P4 m p)) (-Pt n t1 t2 (P4 m q)) θ.2) := by
    intro θ
    rw [sw_coe g m hg, sub_neg_eq_add, ← e_mul]
    simp only [Ve, Vd, Wxi]
    push_cast; ring
  rw [integral_congr_ae (Filter.Eventually.of_forall hpt), integral_const_mul,
    window_identity g hg, M_shell m _ _ (shell1 m n t1 t2 hframe p)
      (shell_neg m n t1 t2 hframe q), hadd, ← hF, Bker]
  simp only [PiLp.neg_apply, Pt0, Pt1]
  rw [← mf_mul m n hm hn p q]
  push_cast; ring

end Kernels

section Packets

/-- Fubini for a weighted product of two overlaps. -/
theorem fubini_rank {Θ : Type*} [MeasurableSpace Θ] (μ : Measure Θ) [SFinite μ] (s : Θ → ℂ)
    (a b : V3 → ℂ) (W U : Θ → V3 → ℂ)
    (h : Integrable (fun w : Θ × (V3 × V3) => s w.1 * (W w.1 w.2.1 * U w.1 w.2.2)
      * (a w.2.1 * b w.2.2)) (μ.prod μ2)) :
    ∫ θ, s θ * ((∫ p, a p * W θ p) * (∫ q, b q * U θ q)) ∂μ
      = ∫ z, (∫ θ, s θ * (W θ z.1 * U θ z.2) ∂μ) * (a z.1 * b z.2) ∂μ2 := by
  have e1 : ∀ θ, s θ * ((∫ p, a p * W θ p) * (∫ q, b q * U θ q))
      = ∫ z, s θ * (W θ z.1 * U θ z.2) * (a z.1 * b z.2) ∂μ2 := by
    intro θ
    rw [← integral_prod_mul (fun p => a p * W θ p) (fun q => b q * U θ q), ← integral_const_mul]
    congr 1; funext z; ring
  simp_rw [e1]
  rw [integral_integral_swap h]
  congr 1; funext z
  rw [integral_mul_const]

variable (g : SchwartzMap V4 ℂ) (m : ℝ) (n t1 t2 : V3)

open FNE.CAR FNE.CAR.CARSystem in
/-- **Paper II (2.5) Theorem 1 with the paper's kernels, given convergence.** For a real Schwartz
window g in light-cone coordinates, F the measure whose Fourier transform is the square of the
window overlap (density w * w), and any orthonormal electron and positron orbitals, the stress
mean with the packet matrices of kernels (1)-(2) is at least
  -∫ (s⁺ ‖Vd_θ‖² + s⁻ ‖Ve_θ‖²) dθ,  s = w S,
in every state of every finite CAR system. The integrability hypotheses are the convergence part
of the paper's proof (the finiteness of C), proved separately. -/
theorem thm1_kernels {𝒜 : Type*} [Ring 𝒜] [StarRing 𝒜] [Algebra ℂ 𝒜] [StarModule ℂ 𝒜]
    {ιe ιd : Type*} [Fintype ιe] [DecidableEq ιe] [Fintype ιd] [DecidableEq ιd]
    (S : CARSystem (ιe ⊕ ιd) 𝒜) (ρ : State 𝒜)
    (hg : ∀ x, conj (g x) = g x) (hm : 0 < m) (hn : ‖n‖ = 1)
    (hframe : ∀ p : V3, ‖p‖ ^ 2 = ⟪n, p⟫ ^ 2 + ⟪t1, p⟫ ^ 2 + ⟪t2, p⟫ ^ 2)
    (F : Measure (ℝ × V3))
    (hF : ∀ D, Fhat F D = (∫ x, g x * g x * (𝐞 ⟪x, Pt n t1 t2 D⟫ : ℂ)) ^ 2)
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
      ≤ (ρ.ω (S.stress (Amat F m n ψe) (Amat F m n ψd) (Bmat F m n ψe ψd))).re := by
  refine FNE.PaperIIThm1.thm1_of_window_rep S ρ (volume.prod volume) ψe ψd hψe hψd hone hond
    (sw g m) (Ve g m n t1 t2) (Vd g m n t1 t2) hVe hVd _ _ _ (fun i j => ?_) (fun i j => ?_)
    (fun i j => ?_) iAe iAd iB iC iCV
  · have hst : ∀ θ, star (∫ p, conj (ψe j p) * Ve g m n t1 t2 θ p)
        = ∫ q, ψe j q * conj (Ve g m n t1 t2 θ q) := fun θ => by
      rw [Complex.star_def, ← integral_conj]; simp only [map_mul, Complex.conj_conj]
    simp only [rk1E, hst]
    rw [fubini_rank (volume.prod volume) (fun θ => (sw g m θ : ℂ)) (fun p => conj (ψe i p))
      (fun q => ψe j q) (Ve g m n t1 t2) (fun θ q => conj (Ve g m n t1 t2 θ q)) (jA i j)]
    simp only [kernel_A g m n t1 t2 hg hm hn hframe F hF]
    rfl
  · have hst : ∀ θ, star (∫ p, conj (ψd j p) * Vd g m n t1 t2 θ p)
        = ∫ q, ψd j q * conj (Vd g m n t1 t2 θ q) := fun θ => by
      rw [Complex.star_def, ← integral_conj]; simp only [map_mul, Complex.conj_conj]
    simp only [rk1D, hst, mul_neg, integral_neg]
    rw [fubini_rank (volume.prod volume) (fun θ => (sw g m θ : ℂ)) (fun p => conj (ψd i p))
      (fun q => ψd j q) (Vd g m n t1 t2) (fun θ q => conj (Vd g m n t1 t2 θ q)) (jD i j)]
    simp only [kernel_D g m n t1 t2 hg hm hn hframe F hF, neg_mul, integral_neg, neg_neg]
    rfl
  · simp only [rk1B]
    rw [fubini_rank (volume.prod volume) (fun θ => (sw g m θ : ℂ)) (fun p => conj (ψe i p))
      (fun q => conj (ψd j q)) (Ve g m n t1 t2) (Vd g m n t1 t2) (jB i j)]
    simp only [kernel_B g m n t1 t2 hg hm hn hframe F hF]
    rfl

end Packets

end FNE.PaperIIThm1Link
