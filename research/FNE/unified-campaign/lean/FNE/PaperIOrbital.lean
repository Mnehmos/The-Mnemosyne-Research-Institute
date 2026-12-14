/-
# Paper I: the orbital expectation is Q(c), unconditionally

`FNE.PaperI.DiracBridge.kernel_reduction` assumed that the smeared null stress of the one-particle state
with box envelope (3h₁ - h₂)/√10 on b ∈ [c, c+1] equals `Q c`. Here it is a theorem:

* `hBox c` is that envelope, h(a, b) = (10 d)^{-1/2} (3·1_{I₁}(a) - 1_{I₂}(a)) 1_{[c,c+1]}(b),
  Iᵢ = [aᵢ, aᵢ + d], d = 1/500, a₁ = 0.099, a₂ = 0.299 (the boxes of `Q`).
* `kernel_form_box` : ∫∫ h h K = Q c  (Fubini after the shuffle ((a,b),(a',b')) ↦ ((a,a'),(b,b'))).
* `orbital_expectation` : `Sexp (hBox c) = Q c`, combining it with `FNE.PaperIKernel.kernel_reduction`.
* `orbital_negative` : the smeared null stress of every such orbital is < -9.5e-8 (with `Q_lt`).
* `psiA_box` : the orbital's light-front wavefunction from the 3D momentum integral (Eq. 3 → 4,
  `FNE.PaperIMeasure`) is the `ph` of the kernel file, so the chain Eq. 3 → 4 → 5-6 → 10 is closed
  for these orbitals, for any mass m with the envelope supported in the mass shell domain.
-/
import FNE.PaperI
import FNE.PaperIKernel
import FNE.PaperIMeasure

open MeasureTheory Set Real

noncomputable section

set_option linter.unusedSectionVars false

namespace FNE.PaperIOrbital

open FNE.PaperI FNE.PaperIKernel

/-- a-profile 3·1_{I₁} - 1_{I₂}. -/
def u (a : ℝ) : ℝ :=
  3 * (Icc a₁ (a₁ + d)).indicator (1 : ℝ → ℝ) a - (Icc a₂ (a₂ + d)).indicator (1 : ℝ → ℝ) a

/-- b-profile 1_{[c, c+1]}. -/
def χ (c b : ℝ) : ℝ := (Icc c (c + 1)).indicator (1 : ℝ → ℝ) b

/-- Normalisation w = (10 d)^{-1/2}. -/
def w : ℝ := (√(10 * d))⁻¹

/-- The Paper I box envelope on [c, c+1]. -/
def hBox (c : ℝ) (p : ℝ × ℝ) : ℝ := w * u p.1 * χ c p.2

lemma d_pos : (0 : ℝ) < d := by unfold d; norm_num

lemma w_sq : w ^ 2 = 1 / (10 * d) := by
  unfold w; rw [inv_pow, Real.sq_sqrt (by have := d_pos; positivity)]; ring

lemma u_of_neg {a : ℝ} (ha : a < 0) : u a = 0 := by
  have h1 : a ∉ Icc a₁ (a₁ + d) := fun h => by have := h.1; unfold a₁ at this; linarith
  have h2 : a ∉ Icc a₂ (a₂ + d) := fun h => by have := h.1; unfold a₂ at this; linarith
  simp [u, h1, h2]

lemma ind_mul {α : Type*} (s : Set α) (f : α → ℝ) (x : α) :
    s.indicator (1 : α → ℝ) x * f x = s.indicator f x := by
  by_cases h : x ∈ s <;> simp [h]

/-! ## Shuffle ((a,b),(a',b')) ↦ ((a,a'),(b,b')), measure preserving -/

def sh : (ℝ × ℝ) × (ℝ × ℝ) ≃ᵐ (ℝ × ℝ) × (ℝ × ℝ) :=
  ((MeasurableEquiv.prodAssoc.trans
    ((MeasurableEquiv.refl ℝ).prodCongr MeasurableEquiv.prodAssoc.symm)).trans
    ((MeasurableEquiv.refl ℝ).prodCongr
      ((MeasurableEquiv.prodComm.prodCongr (MeasurableEquiv.refl ℝ)).trans
        MeasurableEquiv.prodAssoc))).trans MeasurableEquiv.prodAssoc.symm

lemma sh_apply (P : (ℝ × ℝ) × (ℝ × ℝ)) : sh P = ((P.1.1, P.2.1), (P.1.2, P.2.2)) := rfl

lemma sh_mp : MeasurePreserving sh volume volume := by
  have A : MeasurePreserving (MeasurableEquiv.prodAssoc : (ℝ × ℝ) × (ℝ × ℝ) ≃ᵐ ℝ × ℝ × (ℝ × ℝ))
      volume volume := volume_preserving_prodAssoc
  have B : MeasurePreserving (MeasurableEquiv.prodAssoc : (ℝ × ℝ) × ℝ ≃ᵐ ℝ × ℝ × ℝ)
      volume volume := volume_preserving_prodAssoc
  have C : MeasurePreserving (MeasurableEquiv.prodAssoc : (ℝ × ℝ) × (ℝ × ℝ) ≃ᵐ ℝ × ℝ × (ℝ × ℝ))
      volume volume := volume_preserving_prodAssoc
  have s1 : MeasurePreserving (Prod.map (id : ℝ → ℝ)
      (MeasurableEquiv.prodAssoc.symm : ℝ × ℝ × ℝ ≃ᵐ (ℝ × ℝ) × ℝ)) volume volume :=
    (MeasurePreserving.id volume).prod (B.symm _)
  have s2 : MeasurePreserving (Prod.map (id : ℝ → ℝ)
      (fun q : (ℝ × ℝ) × ℝ => MeasurableEquiv.prodAssoc (Prod.swap q.1, q.2))) volume volume :=
    (MeasurePreserving.id volume).prod
      (B.comp ((Measure.measurePreserving_swap (μ := volume) (ν := volume)).prod
        (MeasurePreserving.id volume)))
  exact (C.symm _).comp (s2.comp (s1.comp A))

/-! ## The two factor integrals -/

def gA (q : ℝ × ℝ) : ℝ := u q.1 * u q.2 * Ka q
def gB (c : ℝ) (q : ℝ × ℝ) : ℝ := χ c q.1 * χ c q.2 * Kb q

lemma box_ind (x y w w' : ℝ) (q : ℝ × ℝ) :
    (box x y w w').indicator (1 : ℝ × ℝ → ℝ) q
      = (Icc x (x + w)).indicator 1 q.1 * (Icc y (y + w')).indicator 1 q.2 := by
  rw [box, ← Prod.mk.eta (p := q), Set.indicator_prod_one]

lemma integrable_box (x y w w' : ℝ) {f : ℝ × ℝ → ℝ} (hf : Continuous f) :
    Integrable ((box x y w w').indicator f) :=
  (integrable_indicator_iff (measurableSet_box _ _ _ _)).2
    (hf.continuousOn.integrableOn_compact (isCompact_box _ _ _ _))

lemma int_box (x y w w' : ℝ) (f : ℝ × ℝ → ℝ) :
    ∫ q, (box x y w w').indicator f q = ∫ q in box x y w w', f q :=
  integral_indicator (measurableSet_box _ _ _ _)

lemma gA_eq : gA = fun q => 9 * (box a₁ a₁ d d).indicator Ka q - 3 * (box a₁ a₂ d d).indicator Ka q
    - 3 * (box a₂ a₁ d d).indicator Ka q + (box a₂ a₂ d d).indicator Ka q := by
  funext q
  by_cases h1 : q.1 ∈ Icc a₁ (a₁ + d) <;> by_cases h2 : q.1 ∈ Icc a₂ (a₂ + d) <;>
    by_cases h3 : q.2 ∈ Icc a₁ (a₁ + d) <;> by_cases h4 : q.2 ∈ Icc a₂ (a₂ + d) <;>
    simp only [gA, u, box, Set.indicator_apply, mem_prod, h1, h2, h3, h4, and_true, and_false,
      ite_true, ite_false, Pi.one_apply] <;> ring

theorem integral_gA : ∫ q, gA q = 9 * X a₁ a₁ - 3 * X a₁ a₂ - 3 * X a₂ a₁ + X a₂ a₂ := by
  have i := fun x y => integrable_box x y d d continuous_Ka
  rw [gA_eq, integral_add, integral_sub, integral_sub, integral_const_mul, integral_const_mul,
    integral_const_mul, int_box, int_box, int_box, int_box]
  · rfl
  all_goals first
    | exact (i _ _).const_mul _
    | exact i _ _
    | exact ((i _ _).const_mul _).sub ((i _ _).const_mul _)
    | exact (((i _ _).const_mul _).sub ((i _ _).const_mul _)).sub ((i _ _).const_mul _)

theorem integral_gB (c : ℝ) : ∫ q, gB c q = L c := by
  have e : gB c = (box c c 1 1).indicator Kb := by
    funext q
    by_cases h1 : q.1 ∈ Icc c (c + 1) <;> by_cases h2 : q.2 ∈ Icc c (c + 1) <;>
      simp only [gB, χ, box, Set.indicator_apply, mem_prod, h1, h2, and_true, and_false,
        ite_true, ite_false, Pi.one_apply] <;> ring
  rw [e, int_box]; rfl

/-! ## The kernel form of the box envelope is Q(c) -/

lemma integrand_eq (c : ℝ) (P : (ℝ × ℝ) × (ℝ × ℝ)) :
    hBox c P.1 * hBox c P.2 * K P.1.1 P.1.2 P.2.1 P.2.2
      = (w ^ 2 / (4 * π ^ 2)) * (gA (sh P).1 * gB c (sh P).2) := by
  rw [sh_apply]
  rcases lt_or_ge P.1.1 0 with h1 | h1
  · simp [hBox, gA, u_of_neg h1]
  rcases lt_or_ge P.2.1 0 with h2 | h2
  · simp [hBox, gA, u_of_neg h2]
  simp only [hBox, gA, gB, K, Ka, Kb]
  rw [Real.sqrt_mul h1]
  ring

theorem kernel_form_box (c : ℝ) :
    ∫ P : (ℝ × ℝ) × (ℝ × ℝ), hBox c P.1 * hBox c P.2 * K P.1.1 P.1.2 P.2.1 P.2.2 = Q c := by
  simp_rw [integrand_eq]
  rw [integral_const_mul,
    sh_mp.integral_comp' (g := fun y : (ℝ × ℝ) × (ℝ × ℝ) => gA y.1 * gB c y.2),
    Measure.volume_eq_prod, integral_prod_mul, integral_gA, integral_gB, w_sq]
  have hd := d_pos
  simp only [Q, M]
  field_simp
  ring

/-! ## Hypotheses of the kernel reduction hold for the box envelope -/

lemma hBox_eq (c : ℝ) (g : ℝ × ℝ → ℝ) (p : ℝ × ℝ) :
    g p * hBox c p = w * (3 * (box a₁ c d 1).indicator g p - (box a₂ c d 1).indicator g p) := by
  by_cases h1 : p.1 ∈ Icc a₁ (a₁ + d) <;> by_cases h2 : p.1 ∈ Icc a₂ (a₂ + d) <;>
    by_cases h3 : p.2 ∈ Icc c (c + 1) <;>
    simp only [hBox, u, χ, box, Set.indicator_apply, mem_prod, h1, h2, h3, and_true, and_false,
      ite_true, ite_false, Pi.one_apply] <;> ring

lemma measurable_hBox (c : ℝ) : Measurable (hBox c) := by
  have h : hBox c = fun p => w * (3 * (box a₁ c d 1).indicator 1 p - (box a₂ c d 1).indicator 1 p) := by
    funext p; have := hBox_eq c 1 p; simpa using this
  rw [h]
  exact ((((measurable_one.indicator (measurableSet_box _ _ _ _)).const_mul 3).sub
    (measurable_one.indicator (measurableSet_box _ _ _ _))).const_mul w)

lemma integrable_g (c : ℝ) {g : ℝ × ℝ → ℝ} (hg : Continuous g) :
    Integrable (fun p => g p * hBox c p) := by
  simp_rw [hBox_eq]
  exact (((integrable_box _ _ _ _ hg).const_mul 3).sub (integrable_box _ _ _ _ hg)).const_mul w

lemma integrable_Af (c : ℝ) : Integrable (Af (hBox c)) :=
  integrable_g c (g := fun p => √p.1) (by fun_prop)

lemma integrable_Bf (c : ℝ) : Integrable (Bf (hBox c)) := by
  have : Bf (hBox c) = fun p => (p.1 * √p.1) * hBox c p := by funext p; simp [Bf]
  rw [this]; exact integrable_g c (g := fun p => p.1 * √p.1) (by fun_prop)

/-- **Kernel reduction for the Paper I orbitals, proved**: Sexp(h_c) = Q(c). -/
theorem orbital_expectation (c : ℝ) : Sexp (hBox c) = Q c := by
  rw [kernel_reduction (measurable_hBox c) (integrable_Af c) (integrable_Bf c), kernel_form_box]

/-- Every Paper I orbital has smeared null stress below -9.5e-8. -/
theorem orbital_negative (c : ℝ) : Sexp (hBox c) < -(95 / 10 ^ 9) := by
  rw [orbital_expectation]; exact Q_lt c

/-- The `DiracBridge` kernel-reduction field, now discharged: orbitals translated to [B+j, B+j+1]. -/
def bridge (B : ℝ) (slater : ℕ → ℝ)
    (hs : ∀ N, slater N = ∑ j ∈ Finset.range N, Sexp (hBox (B + j))) : DiracBridge B where
  orbital j := Sexp (hBox (B + j))
  slater := slater
  kernel_reduction _ := orbital_expectation _
  slater_rule := hs

/-- Outside the mass-shell domain the box envelope vanishes, when c > 0 and m² < 4 a₁ c. -/
lemma hBox_zero_off (m c : ℝ) (hc : 0 < c) (hm : m ^ 2 < 4 * a₁ * c) (q : ℝ × ℝ)
    (hq : q ∉ FNE.PaperIMeasure.D m) : hBox c q = 0 := by
  by_contra hne
  have hu : u q.1 ≠ 0 := fun h0 => hne (by simp [hBox, h0])
  have hχ : χ c q.2 ≠ 0 := fun h0 => hne (by simp [hBox, h0])
  have ha : a₁ ≤ q.1 := by
    by_contra hlt; rw [not_le] at hlt
    have h1 : q.1 ∉ Icc a₁ (a₁ + d) := fun h => by linarith [h.1]
    have h2 : q.1 ∉ Icc a₂ (a₂ + d) := fun h => by have := h.1; unfold a₂ a₁ at *; linarith
    exact hu (by simp [u, h1, h2])
  have hb : c ≤ q.2 := by
    by_contra hlt; rw [not_le] at hlt
    have h1 : q.2 ∉ Icc c (c + 1) := fun h => by linarith [h.1]
    exact hχ (by simp [χ, h1])
  have ha1 : (0 : ℝ) < a₁ := by unfold a₁; norm_num
  apply hq
  refine ⟨by linarith, by linarith, ?_⟩
  have : 4 * a₁ * c ≤ 4 * q.1 * q.2 := by nlinarith
  linarith

/-- **Eq. 3 → 4 for the Paper I orbitals**: the light-front wavefunction computed from the 3D
momentum-space integral (any mass m with m² < 4 a₁ c) is the `ph` whose smeared stress is Q(c). -/
theorem psiA_box (m c : ℝ) (hc : 0 < c) (hm : m ^ 2 < 4 * a₁ * c) (v w' : ℝ) :
    FNE.PaperIMeasure.psiA m (hBox c) v w' = ph (hBox c) (v, w') :=
  FNE.PaperIMeasure.psiA_eq_ph m (hBox c) (hBox_zero_off m c hc hm)
    (integrable_g c (g := fun p => √p.1) (by fun_prop)).integrableOn v w'

end FNE.PaperIOrbital
