/-
# Paper I (revised manuscript): no state-independent lower bound at fixed transverse position

What is proved here, with no `sorry` and no axiom:
* `twoPoint_det_neg`   : Section 2, the 2×2 kernel matrix at a = 1/10, 3/10 has negative determinant.
* `Q_lt`               : Section 3, Eq. (10). For every unit b-interval [c, c+1] the explicit box
                         quadratic form Q(c) built from the kernel of Eq. (6) is < -9.5e-8.
* `slater_unbounded`   : Section 4, Eq. (12), *given* the two physics bridges in `DiracBridge`.
* `benchmark_eq`, `benchmark_bounds` : Section 4, Eq. (13): the normalized massless bound is -1/(96 π³)
                         and lies in (-3.3596e-4, -3.3595e-4).
* `N8192`              : the N = 8192 Slater state is below -7.78e-4.

Physics inputs (NOT formalized; stated as fields of `DiracBridge`, so every theorem that uses them
shows them as hypotheses):
* `kernel_reduction` : Eqs. (2)–(6): the smeared null stress of the normalized one-particle state with
                       box envelope (3h₁ - h₂)/√10 on [B+j, B+j+1] equals `Q (B + j)`.
* `slater_rule`      : the expectation of a normal-ordered one-body operator in a Slater determinant of
                       orthonormal orbitals is the sum of the orbital expectations (pair terms vanish in
                       a fixed-number state).
-/
import Mathlib.Analysis.Real.Pi.Bounds
import Mathlib.MeasureTheory.Integral.Prod

open Real MeasureTheory Set

noncomputable section

namespace FNE.PaperI

/-- Null-frequency factor of the kernel, Eq. (6), without the 1/(4π²): (a+a')√(aa') e^{-(a-a')²/2}. -/
noncomputable def Ka (p : ℝ × ℝ) : ℝ := (p.1 + p.2) * √(p.1 * p.2) * exp (-(p.1 - p.2) ^ 2 / 2)

/-- Complementary factor e^{-(b-b')²/2}. -/
noncomputable def Kb (p : ℝ × ℝ) : ℝ := exp (-(p.1 - p.2) ^ 2 / 2)

lemma continuous_Ka : Continuous Ka := by unfold Ka; fun_prop
lemma continuous_Kb : Continuous Kb := by unfold Kb; fun_prop

/-! ## Section 2: the two-point determinant -/

/-- At a₁ = 1/10, a₂ = 3/10 (any common b) the kernel's 2×2 matrix has K₁₂² > K₁₁ K₂₂. -/
theorem twoPoint_det_neg :
    Ka (1/10, 1/10) * Ka (3/10, 3/10) < Ka (1/10, 3/10) ^ 2 := by
  have h1 : Ka (1/10, 1/10) = 2 / 10 * (1/10) := by
    simp only [Ka]
    rw [show (1:ℝ)/10 * (1/10) = (1/10)^2 by ring, Real.sqrt_sq (by norm_num)]; norm_num
  have h2 : Ka (3/10, 3/10) = 6 / 10 * (3/10) := by
    simp only [Ka]
    rw [show (3:ℝ)/10 * (3/10) = (3/10)^2 by ring, Real.sqrt_sq (by norm_num)]; norm_num
  have hx : (0.98 : ℝ) ≤ exp (-(1/10 - 3/10 : ℝ) ^ 2 / 2) := by
    have := Real.add_one_le_exp (-(1/10 - 3/10 : ℝ) ^ 2 / 2); norm_num at this ⊢; linarith
  have h3 : Ka (1/10, 3/10) ^ 2 = (4/10) ^ 2 * (3/100) * exp (-(1/10 - 3/10 : ℝ) ^ 2 / 2) ^ 2 := by
    simp only [Ka]
    rw [mul_pow, mul_pow, Real.sq_sqrt (by norm_num)]; norm_num
  rw [h1, h2, h3]
  have : (0.98:ℝ)^2 ≤ exp (-(1/10 - 3/10 : ℝ) ^ 2 / 2) ^ 2 := pow_le_pow_left₀ (by norm_num) hx 2
  nlinarith

/-! ## Section 3: the box certificate -/

/-- The box `[x, x+w] × [y, y+w']`. -/
def box (x y w w' : ℝ) : Set (ℝ × ℝ) := Icc x (x + w) ×ˢ Icc y (y + w')

lemma measurableSet_box (x y w w' : ℝ) : MeasurableSet (box x y w w') :=
  measurableSet_Icc.prod measurableSet_Icc

lemma isCompact_box (x y w w' : ℝ) : IsCompact (box x y w w') :=
  isCompact_Icc.prod isCompact_Icc

lemma volume_real_box (x y w w' : ℝ) (hw : 0 ≤ w) (hw' : 0 ≤ w') :
    (volume : Measure (ℝ × ℝ)).real (box x y w w') = w * w' := by
  rw [measureReal_def, box, Measure.volume_eq_prod, Measure.prod_prod, Real.volume_Icc,
    Real.volume_Icc, ENNReal.toReal_mul, add_sub_cancel_left, add_sub_cancel_left,
    ENNReal.toReal_ofReal hw, ENNReal.toReal_ofReal hw']

lemma integral_box_le {f : ℝ × ℝ → ℝ} (hf : Continuous f) {x y w w' C : ℝ}
    (hw : 0 ≤ w) (hw' : 0 ≤ w') (h : ∀ p ∈ box x y w w', f p ≤ C) :
    ∫ p in box x y w w', f p ≤ C * (w * w') := by
  have hint : IntegrableOn f (box x y w w') := hf.continuousOn.integrableOn_compact (isCompact_box ..)
  have hc : IntegrableOn (fun _ : ℝ × ℝ => C) (box x y w w') :=
    continuous_const.continuousOn.integrableOn_compact (isCompact_box ..)
  calc ∫ p in box x y w w', f p ≤ ∫ _ in box x y w w', C :=
        setIntegral_mono_on hint hc (measurableSet_box ..) h
    _ = C * (w * w') := by rw [setIntegral_const, volume_real_box _ _ _ _ hw hw', smul_eq_mul, mul_comm]

lemma le_integral_box {f : ℝ × ℝ → ℝ} (hf : Continuous f) {x y w w' c : ℝ}
    (hw : 0 ≤ w) (hw' : 0 ≤ w') (h : ∀ p ∈ box x y w w', c ≤ f p) :
    c * (w * w') ≤ ∫ p in box x y w w', f p := by
  have hint : IntegrableOn f (box x y w w') := hf.continuousOn.integrableOn_compact (isCompact_box ..)
  have hc : IntegrableOn (fun _ : ℝ × ℝ => c) (box x y w w') :=
    continuous_const.continuousOn.integrableOn_compact (isCompact_box ..)
  calc c * (w * w') = ∫ _ in box x y w w', c := by
        rw [setIntegral_const, volume_real_box _ _ _ _ hw hw', smul_eq_mul, mul_comm]
    _ ≤ ∫ p in box x y w w', f p := setIntegral_mono_on hc hint (measurableSet_box ..) h

/-- Interval width d = 0.002 and left endpoints of I₁ = [0.099, 0.101], I₂ = [0.299, 0.301]. -/
noncomputable def d : ℝ := 1 / 500
noncomputable def a₁ : ℝ := 99 / 1000
noncomputable def a₂ : ℝ := 299 / 1000

/-- ∫_{Iᵢ × Iⱼ} Ka. -/
noncomputable def X (x y : ℝ) : ℝ := ∫ p in box x y d d, Ka p
/-- L(c) = ∫_{[c,c+1]²} e^{-(b-b')²/2}, Eq. (8) for the interval J = [c, c+1]. -/
noncomputable def L (c : ℝ) : ℝ := ∫ p in box c c 1 1, Kb p
/-- Mᵢⱼ = ⟨hᵢ, K hⱼ⟩ for hᵢ = d^{-1/2} 1_{Iᵢ}(a) 1_{[c,c+1]}(b) and K = Ka·Kb/(4π²). -/
noncomputable def M (x y c : ℝ) : ℝ := X x y * L c / (4 * π ^ 2 * d)
/-- Q(c) = ⟨h, K h⟩ for h = (3h₁ - h₂)/√10, both orders of the cross term kept. -/
noncomputable def Q (c : ℝ) : ℝ :=
  (9 * M a₁ a₁ c + M a₂ a₂ c - 3 * M a₁ a₂ c - 3 * M a₂ a₁ c) / 10

lemma Ka_le (r : ℝ) (hr : 0 ≤ r) (p : ℝ × ℝ) (h1 : 0 ≤ p.1) (h2 : 0 ≤ p.2)
    (h1' : p.1 ≤ r) (h2' : p.2 ≤ r) : Ka p ≤ 2 * r ^ 2 := by
  have hs : √(p.1 * p.2) ≤ r := by
    calc √(p.1 * p.2) ≤ √(r ^ 2) := Real.sqrt_le_sqrt (by nlinarith)
      _ = r := Real.sqrt_sq hr
  have he : exp (-(p.1 - p.2) ^ 2 / 2) ≤ 1 := by
    rw [Real.exp_le_one_iff]; nlinarith [sq_nonneg (p.1 - p.2)]
  have hs0 : 0 ≤ √(p.1 * p.2) := Real.sqrt_nonneg _
  have he0 : 0 ≤ exp (-(p.1 - p.2) ^ 2 / 2) := (Real.exp_pos _).le
  unfold Ka
  calc (p.1 + p.2) * √(p.1 * p.2) * exp (-(p.1 - p.2) ^ 2 / 2)
      ≤ (2 * r) * r * 1 := by
        apply mul_le_mul (mul_le_mul (by linarith) hs hs0 (by linarith)) he he0 (by positivity)
    _ = 2 * r ^ 2 := by ring

lemma Ka_ge_cross (p : ℝ × ℝ)
    (hp : (p.1 ∈ Icc a₁ (a₁ + d) ∧ p.2 ∈ Icc a₂ (a₂ + d)) ∨
          (p.1 ∈ Icc a₂ (a₂ + d) ∧ p.2 ∈ Icc a₁ (a₁ + d))) :
    (398/1000) * (172/1000) * (1 - (202/1000) ^ 2 / 2) ≤ Ka p := by
  simp only [a₁, a₂, d, mem_Icc] at hp
  have hsum : (398:ℝ)/1000 ≤ p.1 + p.2 := by rcases hp with h | h <;> linarith [h.1.1, h.2.1]
  have hprod : ((172:ℝ)/1000) ^ 2 ≤ p.1 * p.2 := by
    rcases hp with ⟨⟨h1, h1'⟩, ⟨h2, h2'⟩⟩ | ⟨⟨h1, h1'⟩, ⟨h2, h2'⟩⟩ <;> nlinarith
  have hdiff : (p.1 - p.2) ^ 2 ≤ ((202:ℝ)/1000) ^ 2 := by
    rcases hp with ⟨⟨h1, h1'⟩, ⟨h2, h2'⟩⟩ | ⟨⟨h1, h1'⟩, ⟨h2, h2'⟩⟩ <;>
      nlinarith
  have hs : (172:ℝ)/1000 ≤ √(p.1 * p.2) := Real.le_sqrt_of_sq_le hprod
  have he : 1 - ((202:ℝ)/1000) ^ 2 / 2 ≤ exp (-(p.1 - p.2) ^ 2 / 2) := by
    have := Real.add_one_le_exp (-(p.1 - p.2) ^ 2 / 2); linarith
  unfold Ka
  apply mul_le_mul (mul_le_mul hsum hs (by norm_num) (by linarith)) he (by norm_num)
    (mul_nonneg (by linarith) (Real.sqrt_nonneg _))

lemma Kb_ge (c : ℝ) (p : ℝ × ℝ) (hp : p ∈ box c c 1 1) : (1:ℝ) / 2 ≤ Kb p := by
  simp only [box, mem_prod, mem_Icc] at hp
  have hd : (p.1 - p.2) ^ 2 ≤ 1 := by nlinarith [hp.1.1, hp.1.2, hp.2.1, hp.2.2]
  have := Real.add_one_le_exp (-(p.1 - p.2) ^ 2 / 2)
  unfold Kb; linarith

lemma L_ge (c : ℝ) : (1:ℝ) / 2 ≤ L c := by
  have := le_integral_box continuous_Kb zero_le_one zero_le_one (Kb_ge c)
  simpa [L] using this

/-- The certificate constant D of Eq. (9). -/
noncomputable def Dcert : ℝ :=
  9 * (2 * (101/1000) ^ 2) + 2 * (301/1000) ^ 2 - 6 * ((398/1000) * (172/1000) * (1 - (202/1000) ^ 2 / 2))

lemma Dcert_eq : Dcert = -0.037536164128 := by unfold Dcert; norm_num

/-- **Eq. (10).** For every unit b-interval [c, c+1], Q(c) < -9.5 × 10⁻⁸. -/
theorem Q_lt (c : ℝ) : Q c < -(95 / 10 ^ 9) := by
  have hd : (0:ℝ) < d := by norm_num [d]
  have hL := L_ge c
  -- the four box integrals
  have hX11 : X a₁ a₁ ≤ 2 * (101/1000) ^ 2 * (d * d) := by
    apply integral_box_le continuous_Ka hd.le hd.le
    intro p hp; simp only [box, mem_prod, mem_Icc, a₁, d] at hp
    exact Ka_le _ (by norm_num) p (by linarith [hp.1.1]) (by linarith [hp.2.1])
      (by linarith [hp.1.2]) (by linarith [hp.2.2])
  have hX22 : X a₂ a₂ ≤ 2 * (301/1000) ^ 2 * (d * d) := by
    apply integral_box_le continuous_Ka hd.le hd.le
    intro p hp; simp only [box, mem_prod, mem_Icc, a₂, d] at hp
    exact Ka_le _ (by norm_num) p (by linarith [hp.1.1]) (by linarith [hp.2.1])
      (by linarith [hp.1.2]) (by linarith [hp.2.2])
  have hX12 : (398/1000) * (172/1000) * (1 - (202/1000) ^ 2 / 2) * (d * d) ≤ X a₁ a₂ := by
    apply le_integral_box continuous_Ka hd.le hd.le
    intro p hp; simp only [box, mem_prod] at hp; exact Ka_ge_cross p (Or.inl hp)
  have hX21 : (398/1000) * (172/1000) * (1 - (202/1000) ^ 2 / 2) * (d * d) ≤ X a₂ a₁ := by
    apply le_integral_box continuous_Ka hd.le hd.le
    intro p hp; simp only [box, mem_prod] at hp; exact Ka_ge_cross p (Or.inr hp)
  set S := 9 * X a₁ a₁ + X a₂ a₂ - 3 * X a₁ a₂ - 3 * X a₂ a₁ with hSdef
  have hS : S ≤ Dcert * (d * d) := by unfold Dcert; linarith
  have hD : Dcert < 0 := by rw [Dcert_eq]; norm_num
  have hP : 0 < 40 * π ^ 2 * d := by positivity
  have hQ : Q c * (40 * π ^ 2 * d) = L c * S := by
    simp only [Q, M, hSdef]; field_simp; ring
  -- L·S ≤ (1/2)·D·d²
  have hLS : L c * S ≤ (1/2) * (Dcert * (d * d)) := by
    have h1 : L c * S ≤ L c * (Dcert * (d * d)) := mul_le_mul_of_nonneg_left hS (by linarith)
    have h2 : L c * (Dcert * (d * d)) ≤ (1/2) * (Dcert * (d * d)) :=
      mul_le_mul_of_nonpos_right hL (by nlinarith)
    linarith
  have hpi : π ^ 2 < 3.1416 ^ 2 := by
    have := Real.pi_lt_d4; have := Real.pi_pos; nlinarith
  have hnum : (1/2) * (Dcert * (d * d)) < -(95 / 10 ^ 9) * (40 * π ^ 2 * d) := by
    rw [Dcert_eq]; simp only [d]; nlinarith
  have : Q c * (40 * π ^ 2 * d) < -(95 / 10 ^ 9) * (40 * π ^ 2 * d) := by linarith
  exact lt_of_mul_lt_mul_right this hP.le


/-! ## Simplified route (not in the paper): the small-scale moment identity

With the Gaussian factor in `a` set to 1 (its value at a = a'), the `a`-part of the kernel on a
discrete envelope φ at points aᵢ is Σᵢⱼ (aᵢ + aⱼ) φᵢ φⱼ = 2 (Σ aᵢφᵢ)(Σ φⱼ). This is negative as soon as
the first two moments of φ have opposite signs, which is the content of the box certificate with
the numbers removed. (The Gaussian correction is O(width²) relative, so it does not change the sign
for small envelopes; that step is in the simplified-proofs document, not here.) -/
theorem cross_moment_identity {n : ℕ} (a φ : Fin n → ℝ) :
    ∑ i, ∑ j, (a i + a j) * φ i * φ j = 2 * (∑ i, a i * φ i) * (∑ j, φ j) := by
  have e1 : ∑ i, ∑ j, a i * φ i * φ j = (∑ i, a i * φ i) * ∑ j, φ j := by
    rw [Finset.sum_mul_sum]
  have e2 : ∑ i, ∑ j, a j * φ i * φ j = (∑ i, a i * φ i) * ∑ j, φ j := by
    rw [mul_comm, Finset.sum_mul_sum]
    exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => by ring
  simp only [add_mul, Finset.sum_add_distrib, e1, e2]; ring

theorem cross_moment_neg {n : ℕ} (a φ : Fin n → ℝ)
    (h : (∑ i, a i * φ i) * (∑ j, φ j) < 0) :
    ∑ i, ∑ j, (a i + a j) * φ i * φ j < 0 := by
  rw [cross_moment_identity]; linarith

/-! ## Section 4: Slater sequence (conditional on the physics bridges) -/

/-- Physics inputs that are not formalized. `orbital j` is ⟨S⟩ in the j-th normalized orbital (box
envelope translated to b ∈ [B + j, B + j + 1]); `slater N` is ⟨Ψ_N|S|Ψ_N⟩. -/
structure DiracBridge (B : ℝ) where
  orbital : ℕ → ℝ
  slater : ℕ → ℝ
  /-- Eqs. (2)–(6): spinor algebra and the on-shell measure reduce ⟨S⟩ to the kernel form. -/
  kernel_reduction : ∀ j : ℕ, orbital j = Q (B + j)
  /-- One-body rule for Slater determinants of orthonormal orbitals (pair terms have zero mean). -/
  slater_rule : ∀ N : ℕ, slater N = ∑ j ∈ Finset.range N, orbital j

theorem slater_le {B : ℝ} (β : DiracBridge B) (N : ℕ) :
    β.slater N ≤ -(95 / 10 ^ 9) * N := by
  rw [β.slater_rule]
  calc ∑ j ∈ Finset.range N, β.orbital j ≤ ∑ _j ∈ Finset.range N, -(95 / 10 ^ 9 : ℝ) :=
        Finset.sum_le_sum fun j _ => by rw [β.kernel_reduction]; exact (Q_lt _).le
    _ = -(95 / 10 ^ 9) * N := by simp [mul_comm]

/-- **Eq. (12).** ⟨Ψ_N|S|Ψ_N⟩ → -∞. -/
theorem slater_unbounded {B : ℝ} (β : DiracBridge B) (C : ℝ) : ∃ N : ℕ, β.slater N < C := by
  obtain ⟨N, hN⟩ := exists_nat_gt (-C * 10 ^ 9 / 95)
  refine ⟨N, lt_of_le_of_lt (slater_le β N) ?_⟩
  have : -C < (95 / 10 ^ 9) * N := by
    have h := (div_lt_iff₀ (by norm_num : (0:ℝ) < 95)).1 hN; nlinarith
  linarith

/-- N = 8192 already gives ⟨S⟩ < -7.78e-4 (text after Eq. (13)). -/
theorem N8192 {B : ℝ} (β : DiracBridge B) : β.slater 8192 < -7.78e-4 := by
  have := slater_le β 8192; push_cast at this; linarith

/-! ## Eq. (13): the normalized massless benchmark -/

theorem benchmark_eq : -(4 * π) / (96 * π ^ 4 * (√2) ^ 4) = -1 / (96 * π ^ 3) := by
  have h2 : (√2 : ℝ) ^ 4 = 4 := by
    rw [show (4:ℕ) = 2 * 2 from rfl, pow_mul, Real.sq_sqrt (by norm_num)]; norm_num
  have hpi := Real.pi_pos.ne'
  rw [h2]; field_simp

theorem benchmark_bounds : -3.3596e-4 < -1 / (96 * π ^ 3) ∧ -1 / (96 * π ^ 3) < -3.3595e-4 := by
  have hlo := Real.pi_gt_d6; have hhi := Real.pi_lt_d6
  have hp : 0 < π := Real.pi_pos
  have h3lo : (3.141592:ℝ) ^ 3 < π ^ 3 := by gcongr
  have h3hi : π ^ 3 < (3.141593:ℝ) ^ 3 := by gcongr
  have hpos : 0 < 96 * π ^ 3 := by positivity
  constructor
  · rw [lt_div_iff₀ hpos]; nlinarith
  · rw [div_lt_iff₀ hpos]; nlinarith

/-- The Slater bound beats the benchmark once N ≥ 3537. -/
theorem slater_beats_benchmark {B : ℝ} (β : DiracBridge B) : β.slater 3537 < -1 / (96 * π ^ 3) := by
  have := slater_le β 3537; push_cast at this
  linarith [benchmark_bounds.1]

end FNE.PaperI
