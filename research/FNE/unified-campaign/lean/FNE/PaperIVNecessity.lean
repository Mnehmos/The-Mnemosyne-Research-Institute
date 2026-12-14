import FNE.PaperIIAttain

/-
# Paper IV, Theorem 2: necessity on finite modes

* `State.mix`, `State.dilution`: vacuum dilution turns a budget floor at ⟨H⟩ ≤ U into
  ⟨T⟩ + (D/U)⟨H⟩ ≥ -D for every state.
* `slater_negative`: filling the negative modes of M with a Slater determinant gives -tr M₋.
* `trace_test_of_floor`: the trace test tr M₋ ≤ D (Slater states carry no pair amplitude).
* `pair_floor`, `pair_test`: the vacuum plus one pair, then a 2×2 determinant, gives
  |⟨B,f⟩|² ≤ D(Q(f) + D‖f‖²).
* `theorem2_necessary`: both tests with c = D/U from a budget floor on a system with a vacuum.
* `theorem2_of_budget`: chained with `theorem2_finite`, a budget floor gives the global floor.
-/

open scoped MatrixOrder ComplexOrder Matrix BigOperators
open Matrix

namespace FNE.CAR

variable {𝒜 : Type*} [Ring 𝒜] [StarRing 𝒜] [Algebra ℂ 𝒜] [StarModule ℂ 𝒜]

namespace State

/-- Statistical mixture p ρ + (1 - p) σ of two states. -/
def mix (p : ℝ) (hp0 : 0 ≤ p) (hp1 : p ≤ 1) (ρ σ : State 𝒜) : State 𝒜 where
  ω := (p : ℂ) • ρ.ω + ((1 - p : ℝ) : ℂ) • σ.ω
  map_one := by
    simp only [LinearMap.add_apply, LinearMap.smul_apply, smul_eq_mul, ρ.map_one, σ.map_one]
    push_cast; ring
  map_star X := by
    simp only [LinearMap.add_apply, LinearMap.smul_apply, smul_eq_mul, ρ.map_star, σ.map_star,
      star_add, star_mul', Complex.star_def, Complex.conj_ofReal]
  pos X := by
    simp only [LinearMap.add_apply, LinearMap.smul_apply, smul_eq_mul]
    have hp : (0 : ℂ) ≤ (p : ℂ) := by exact_mod_cast hp0
    have hq : (0 : ℂ) ≤ ((1 - p : ℝ) : ℂ) := by exact_mod_cast sub_nonneg.2 hp1
    exact add_nonneg (mul_nonneg hp (ρ.pos X)) (mul_nonneg hq (σ.pos X))

lemma mix_re (p : ℝ) (hp0 : 0 ≤ p) (hp1 : p ≤ 1) (ρ σ : State 𝒜) (X : 𝒜) :
    ((mix p hp0 hp1 ρ σ).ω X).re = p * (ρ.ω X).re + (1 - p) * (σ.ω X).re := by
  change (((p : ℂ) • ρ.ω + ((1 - p : ℝ) : ℂ) • σ.ω) X).re = _
  simp only [LinearMap.add_apply, LinearMap.smul_apply, smul_eq_mul, Complex.add_re,
    Complex.re_ofReal_mul]

/-- **Vacuum dilution.** If every state under the budget ⟨H⟩ ≤ U has ⟨T⟩ ≥ -D, and some state σ₀
has ⟨T⟩ = ⟨H⟩ = 0, then every state has ⟨T⟩ + (D/U)⟨H⟩ ≥ -D. -/
theorem dilution (σ₀ : State 𝒜) (T H : 𝒜) (hT0 : σ₀.ω T = 0) (hH0 : σ₀.ω H = 0)
    (hH : ∀ ρ : State 𝒜, 0 ≤ (ρ.ω H).re) (U D : ℝ) (hU : 0 < U) (hD : 0 ≤ D)
    (hfloor : ∀ ρ : State 𝒜, (ρ.ω H).re ≤ U → -D ≤ (ρ.ω T).re) (ρ : State 𝒜) :
    -D ≤ (ρ.ω T).re + D / U * (ρ.ω H).re := by
  by_cases h : (ρ.ω H).re ≤ U
  · have h1 := hfloor ρ h
    have h2 : 0 ≤ D / U * (ρ.ω H).re := mul_nonneg (div_nonneg hD hU.le) (hH ρ)
    linarith
  · push_neg at h
    set x := (ρ.ω H).re with hx
    set t := (ρ.ω T).re with ht
    have hpos : 0 < x := hU.trans h
    have hp0 : 0 ≤ U / x := (div_pos hU hpos).le
    have hp1 : U / x ≤ 1 := (div_le_one hpos).2 h.le
    have hm := hfloor (mix (U / x) hp0 hp1 ρ σ₀) (by
      rw [mix_re, hH0, Complex.zero_re, mul_zero, add_zero, ← hx, div_mul_cancel₀ _ hpos.ne'])
    rw [mix_re, hT0, Complex.zero_re, mul_zero, add_zero, ← ht, div_mul_eq_mul_div,
      le_div_iff₀ hpos] at hm
    have e : t + D / U * x = (U * t + D * x) / U := by field_simp
    rw [e]
    have := div_nonneg (show 0 ≤ U * t + D * x by linarith) hU.le
    linarith

end State

namespace CARSystem

section nec

variable {ιe ιd : Type*} [Fintype ιe] [DecidableEq ιe] [Fintype ιd] [DecidableEq ιd]
variable (S : CARSystem (ιe ⊕ ιd) 𝒜)

lemma vac_oneBody {ρ₀ : State 𝒜} (hvac : S.IsVacuum ρ₀) (K : Matrix (ιe ⊕ ιd) (ιe ⊕ ιd) ℂ) :
    ρ₀.ω (S.oneBody K) = 0 := by
  simp [oneBody, map_sum, map_smul, vac_c hvac]

lemma vac_stress {ρ₀ : State 𝒜} (hvac : S.IsVacuum ρ₀) (Ae : Matrix ιe ιe ℂ)
    (Ad : Matrix ιd ιd ℂ) (B : Matrix ιe ιd ℂ) : ρ₀.ω (S.stress Ae Ad B) = 0 := by
  rw [stress, map_add, map_add, S.vac_oneBody hvac, vac_pairOp1 hvac, vac_starPairOp1 hvac]
  simp

lemma vac_dGamma {ρ₀ : State 𝒜} (hvac : S.IsVacuum ρ₀) (Ee : ιe → ℝ) (Ed : ιd → ℝ) (s : ℝ) :
    ρ₀.ω (S.dGammaPow Ee Ed s) = 0 := S.vac_oneBody hvac _

lemma H_nonneg (Ee : ιe → ℝ) (Ed : ιd → ℝ) (hEe : ∀ i, 0 ≤ Ee i) (hEd : ∀ j, 0 ≤ Ed j)
    (ρ : State 𝒜) : 0 ≤ (ρ.ω (S.dGammaPow Ee Ed 1)).re := by
  rw [S.H_re ρ]
  refine add_nonneg (Finset.sum_nonneg fun i _ => mul_nonneg (hEe i) ?_)
    (Finset.sum_nonneg fun j _ => mul_nonneg (hEd j) ?_)
  · exact (Complex.nonneg_iff.1 ((S.gammaE_psd ρ).diag_nonneg)).1
  · exact (Complex.nonneg_iff.1 ((S.gammaD_psd ρ).diag_nonneg)).1

/-- ⟨T⟩ + c⟨H⟩ is the stress of the shifted blocks Aᵉ + cE, Aᵈ + cE. -/
lemma shift_re (ρ : State 𝒜) (Ae : Matrix ιe ιe ℂ) (Ad : Matrix ιd ιd ℂ) (B : Matrix ιe ιd ℂ)
    (Ee : ιe → ℝ) (Ed : ιd → ℝ) (c : ℝ) :
    (ρ.ω (S.stress Ae Ad B)).re + c * (ρ.ω (S.dGammaPow Ee Ed 1)).re
      = (ρ.ω (S.stress (Ae + Ediag fun i => c * Ee i) (Ad + Ediag fun j => c * Ed j) B)).re := by
  rw [stress_re, stress_re, S.H_re ρ, Matrix.add_mul, Matrix.add_mul, trace_add, trace_add]
  simp only [Complex.add_re]
  rw [trace_Ediag, trace_Ediag]
  have e1 : c * ∑ i, Ee i * (S.gammaE ρ i i).re = ∑ i, c * Ee i * (S.gammaE ρ i i).re := by
    rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun i _ => by ring
  have e2 : c * ∑ j, Ed j * (S.gammaD ρ j j).re = ∑ j, c * Ed j * (S.gammaD ρ j j).re := by
    rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun j _ => by ring
  rw [mul_add, e1, e2]
  ring

/-- The quadratic form Q(f) = Re tr(A₁ f fᴴ) + Re tr(A₂ fᵀ (fᵀ)ᴴ). -/
def Qf (A1 : Matrix ιe ιe ℂ) (A2 : Matrix ιd ιd ℂ) (f : Matrix ιe ιd ℂ) : ℝ :=
  (A1 * Re f).trace.re + (A2 * Rd f).trace.re

lemma Re_smul (z : ℂ) (f : Matrix ιe ιd ℂ) : Re (z • f) = (Complex.normSq z : ℂ) • Re f := by
  simp only [Re, conjTranspose_smul, Matrix.smul_mul, Matrix.mul_smul, smul_smul,
    Complex.star_def, ← Complex.normSq_eq_conj_mul_self]

lemma Rd_smul (z : ℂ) (f : Matrix ιe ιd ℂ) : Rd (z • f) = (Complex.normSq z : ℂ) • Rd f := by
  simp only [Rd, transpose_smul, conjTranspose_smul, Matrix.smul_mul, Matrix.mul_smul, smul_smul,
    Complex.star_def, ← Complex.normSq_eq_conj_mul_self]

lemma Qf_smul (A1 : Matrix ιe ιe ℂ) (A2 : Matrix ιd ιd ℂ) (z : ℂ) (f : Matrix ιe ιd ℂ) :
    Qf A1 A2 (z • f) = Complex.normSq z * Qf A1 A2 f := by
  simp only [Qf, Re_smul, Rd_smul, Matrix.mul_smul, trace_smul, smul_eq_mul, Complex.re_ofReal_mul]
  ring

lemma nsq_smul (z : ℂ) (f : Matrix ιe ιd ℂ) :
    ∑ i, ∑ j, Complex.normSq ((z • f) i j) = Complex.normSq z * ∑ i, ∑ j, Complex.normSq (f i j) := by
  simp only [Matrix.smul_apply, smul_eq_mul, Complex.normSq_mul, Finset.mul_sum]

lemma pair_smul (B : Matrix ιe ιd ℂ) (z : ℂ) (f : Matrix ιe ιd ℂ) :
    ∑ i, ∑ j, B i j * star ((z • f) i j) = star z * ∑ i, ∑ j, B i j * star (f i j) := by
  simp only [Matrix.smul_apply, smul_eq_mul, star_mul', Finset.mul_sum]
  refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
  ring

variable {S}

lemma star_ofReal' (r : ℝ) : star (r : ℂ) = r := Complex.conj_ofReal r

lemma gammaE_pairState {ρ₀ : State 𝒜} (hvac : S.IsVacuum ρ₀) (t : ℝ) (F : Matrix ιe ιd ℂ)
    (ht : t ^ 2 + ∑ i, ∑ j, Complex.normSq (F i j) = 1) :
    S.gammaE (pairState hvac t F ht) = Re F := by
  ext i i'
  rw [pairState_gammaE]
  simp only [Re, Matrix.mul_apply, conjTranspose_apply]
  exact Finset.sum_congr rfl fun j _ => mul_comm _ _

lemma gammaD_pairState {ρ₀ : State 𝒜} (hvac : S.IsVacuum ρ₀) (t : ℝ) (F : Matrix ιe ιd ℂ)
    (ht : t ^ 2 + ∑ i, ∑ j, Complex.normSq (F i j) = 1) :
    S.gammaD (pairState hvac t F ht) = Rd F := by
  ext j j'
  rw [pairState_gammaD]
  simp only [Rd, Matrix.mul_apply, conjTranspose_apply, transpose_apply]
  exact Finset.sum_congr rfl fun i _ => mul_comm _ _

/-- ⟨T⟩ in the pair state t|0⟩ + F: Q(F) + 2t Re⟨B, F⟩. -/
lemma stress_pairState {ρ₀ : State 𝒜} (hvac : S.IsVacuum ρ₀) (A1 : Matrix ιe ιe ℂ)
    (A2 : Matrix ιd ιd ℂ) (B : Matrix ιe ιd ℂ) (t : ℝ) (F : Matrix ιe ιd ℂ)
    (ht : t ^ 2 + ∑ i, ∑ j, Complex.normSq (F i j) = 1) :
    ((pairState hvac t F ht).ω (S.stress A1 A2 B)).re
      = Qf A1 A2 F + 2 * t * (∑ i, ∑ j, B i j * star (F i j)).re := by
  rw [stress_re, gammaE_pairState, gammaD_pairState, Complex.add_re]
  simp only [pairState_alpha, star_mul', Complex.star_def, Complex.conj_ofReal]
  have e : ∀ i j, B i j * ((t : ℂ) * (starRingEnd ℂ) (F i j))
      = (t : ℂ) * (B i j * (starRingEnd ℂ) (F i j)) := fun i j => by ring
  simp only [e, ← Finset.mul_sum, Complex.re_ofReal_mul, Qf]
  ring

/-- **Pair floor.** A floor ⟨T⟩ ≥ -D over all states of a system with a vacuum gives, for every
real t and pair amplitude g, D(t² + ‖g‖²) + Q(g) + 2t Re⟨B, g⟩ ≥ 0. -/
theorem pair_floor {ρ₀ : State 𝒜} (hvac : S.IsVacuum ρ₀) (A1 : Matrix ιe ιe ℂ)
    (A2 : Matrix ιd ιd ℂ) (B : Matrix ιe ιd ℂ) (D : ℝ)
    (hfloor : ∀ ρ : State 𝒜, -D ≤ (ρ.ω (S.stress A1 A2 B)).re) (t : ℝ) (g : Matrix ιe ιd ℂ) :
    0 ≤ D * (t ^ 2 + ∑ i, ∑ j, Complex.normSq (g i j)) + Qf A1 A2 g
      + 2 * t * (∑ i, ∑ j, B i j * star (g i j)).re := by
  set n := ∑ i, ∑ j, Complex.normSq (g i j) with hn_def
  have hn : 0 ≤ n := Finset.sum_nonneg fun i _ => Finset.sum_nonneg fun j _ =>
    Complex.normSq_nonneg _
  rcases (add_nonneg (sq_nonneg t) hn).eq_or_lt with h0 | hpos
  · have ht2 : t ^ 2 = 0 := by linarith [sq_nonneg t]
    have ht0 : t = 0 := (pow_eq_zero_iff two_ne_zero).1 ht2
    have hn0 : n = 0 := by linarith
    have hg : g = 0 := by
      ext i j
      have h1 := (Finset.sum_eq_zero_iff_of_nonneg (fun i _ => Finset.sum_nonneg
        fun j _ => Complex.normSq_nonneg (g i j))).1 hn0 i (Finset.mem_univ _)
      have h2 := (Finset.sum_eq_zero_iff_of_nonneg (fun j _ =>
        Complex.normSq_nonneg (g i j))).1 h1 j (Finset.mem_univ _)
      exact Complex.normSq_eq_zero.1 h2
    subst ht0 hg
    rw [hn0]
    simp [Qf, Re, Rd]
  · set l := √(t ^ 2 + n) with hl_def
    have hl : 0 < l := Real.sqrt_pos.2 hpos
    have hl2 : l ^ 2 = t ^ 2 + n := Real.sq_sqrt hpos.le
    set r : ℝ := l⁻¹ with hr_def
    have hrl : r * r * l ^ 2 = 1 := by rw [hr_def]; field_simp
    have hF : (t * r) ^ 2 + ∑ i, ∑ j, Complex.normSq (((r : ℂ) • g) i j) = 1 := by
      rw [nsq_smul, Complex.normSq_ofReal, ← hn_def]
      linear_combination hrl - r * r * hl2
    have h := hfloor (pairState hvac (t * r) ((r : ℂ) • g) hF)
    rw [stress_pairState, Qf_smul, pair_smul, Complex.normSq_ofReal, star_ofReal',
      Complex.re_ofReal_mul] at h
    have key := mul_le_mul_of_nonneg_right h (sq_nonneg l)
    have e : (r * r * Qf A1 A2 g + 2 * (t * r) * (r * (∑ i, ∑ j, B i j * star (g i j)).re)) * l ^ 2
        = (r * r * l ^ 2) * (Qf A1 A2 g + 2 * t * (∑ i, ∑ j, B i j * star (g i j)).re) := by ring
    rw [e, hrl, one_mul, hl2] at key
    linarith

/-- **High pair test** (2×2 determinant): |⟨B, f⟩|² ≤ D (Q(f) + D‖f‖²). -/
theorem pair_test {ρ₀ : State 𝒜} (hvac : S.IsVacuum ρ₀) (A1 : Matrix ιe ιe ℂ)
    (A2 : Matrix ιd ιd ℂ) (B : Matrix ιe ιd ℂ) (D : ℝ) (hD : 0 < D)
    (hfloor : ∀ ρ : State 𝒜, -D ≤ (ρ.ω (S.stress A1 A2 B)).re) (f : Matrix ιe ιd ℂ) :
    Complex.normSq (∑ i, ∑ j, B i j * star (f i j))
      ≤ D * (Qf A1 A2 f + D * ∑ i, ∑ j, Complex.normSq (f i j)) := by
  set X := ∑ i, ∑ j, B i j * star (f i j) with hX
  set n := ∑ i, ∑ j, Complex.normSq (f i j) with hn
  set Q := Qf A1 A2 f with hQ
  set N := Complex.normSq X with hN
  have h1 := pair_floor hvac A1 A2 B D hfloor 0 f
  rw [← hn, ← hQ] at h1
  have h2 := pair_floor hvac A1 A2 B D hfloor (-N / D) (X • f)
  rw [nsq_smul, Qf_smul, pair_smul, ← hX, ← hn, ← hQ, re_star_mul_self, ← hN] at h2
  rcases (Complex.normSq_nonneg X).eq_or_lt with h0 | hpos
  · rw [← hN] at h0; rw [← h0]; exact mul_nonneg hD.le (by linarith)
  · have h3 : 0 ≤ N * (D * (Q + D * n) - N) := by
      have := mul_nonneg hD.le h2
      convert this using 1
      field_simp
      ring
    have := (mul_nonneg_iff_of_pos_left hpos).1 h3
    linarith

end nec

section slaterneg

variable {ι : Type*} [Fintype ι] [DecidableEq ι]

lemma trace_negPart_eq {M : Matrix ι ι ℂ} (hM : M.IsHermitian) :
    (M⁻).trace = ∑ k, (((hM.eigenvalues k)⁻ : ℝ) : ℂ) := by
  set U := (hM.eigenvectorUnitary : Matrix ι ι ℂ) with hUdef
  have hUU : Uᴴ * U = 1 := by
    rw [← Matrix.star_eq_conjTranspose]
    exact Matrix.mem_unitaryGroup_iff'.1 hM.eigenvectorUnitary.2
  have hN : M⁻ = U * diagonal (RCLike.ofReal ∘ (fun x : ℝ => x⁻) ∘ hM.eigenvalues) * Uᴴ := by
    rw [CFC.negPart_def, cfcₙ_eq_cfc, hM.cfc_eq]
    simp [Matrix.IsHermitian.cfc, Unitary.conjStarAlgAut_apply, U, Matrix.star_eq_conjTranspose]
  rw [hN, trace_conj_unitary hUU, trace_diagonal]
  rfl

/-- **Filling the negative modes.** For a system with a vacuum, the Slater state of the eigenvectors
of M with negative eigenvalue has ⟨dΓ(M)⟩ = -tr M₋. -/
theorem slater_negative (S : CARSystem ι 𝒜) {ρ₀ : State 𝒜} (hvac : S.IsVacuum ρ₀)
    {M : Matrix ι ι ℂ} (hM : M.IsHermitian) :
    ∃ (N : ℕ) (F : ℕ → ι → ℂ) (hF : IsON F N),
      (slater ρ₀ hvac F N hF).ω (S.oneBody M) = -(M⁻).trace := by
  classical
  set s := Finset.univ.filter (fun k => hM.eigenvalues k < 0) with hs
  set e := s.equivFin with he
  let v : ι → ι → ℂ := fun k => ⇑(hM.eigenvectorBasis k)
  let F : ℕ → ι → ℂ := fun n => if h : n < s.card then v (e.symm ⟨n, h⟩) else 0
  have hv : ∀ j k, ip (v j) (v k) = if j = k then 1 else 0 := by
    intro j k
    have h := (orthonormal_iff_ite.1 hM.eigenvectorBasis.orthonormal) j k
    rw [EuclideanSpace.inner_eq_star_dotProduct] at h
    rw [← h]
    simp only [ip, dotProduct, v, Pi.star_apply]
    exact Finset.sum_congr rfl fun i _ => mul_comm _ _
  have hF : IsON F s.card := by
    intro j k hj hk
    simp only [F, dif_pos hj, dif_pos hk]
    rw [hv]
    by_cases hjk : j = k
    · subst hjk; simp
    · have : ((e.symm ⟨j, hj⟩ : s) : ι) ≠ ((e.symm ⟨k, hk⟩ : s) : ι) := by
        intro h
        have := e.symm.injective (Subtype.val_injective h)
        simp at this
        exact hjk this
      simp [this, hjk]
  have hk : ∀ k, star (v k) ⬝ᵥ (M *ᵥ v k) = (hM.eigenvalues k : ℂ) := by
    intro k
    simp only [v]
    rw [hM.mulVec_eigenvectorBasis, dotProduct_smul]
    have h1 : star (⇑(hM.eigenvectorBasis k)) ⬝ᵥ ⇑(hM.eigenvectorBasis k) = 1 := by
      have := hv k k
      rw [if_pos rfl] at this
      simpa [ip, dotProduct, v, Pi.star_apply] using this
    rw [h1, Complex.real_smul, mul_one]
  refine ⟨s.card, F, hF, ?_⟩
  rw [slater_oneBody, Finset.sum_range]
  have e1 : ∀ i : Fin s.card, star (F i) ⬝ᵥ (M *ᵥ F i)
      = (hM.eigenvalues ((e.symm i : s) : ι) : ℂ) := by
    intro i
    simp only [F, dif_pos i.isLt, Fin.eta]
    exact hk _
  simp only [e1]
  rw [Equiv.sum_comp e.symm (fun x : s => (hM.eigenvalues (x : ι) : ℂ)),
    Finset.sum_coe_sort s (fun k => (hM.eigenvalues k : ℂ)), hs, Finset.sum_filter,
    trace_negPart_eq hM, ← Finset.sum_neg_distrib]
  refine Finset.sum_congr rfl fun k _ => ?_
  split_ifs with h
  · rw [negPart_eq_neg.2 h.le]; push_cast; ring
  · rw [negPart_eq_zero.2 (not_lt.1 h)]; simp

end slaterneg

section nec2

variable {ιe ιd : Type*} [Fintype ιe] [DecidableEq ιe] [Fintype ιd] [DecidableEq ιd]
variable (S : CARSystem (ιe ⊕ ιd) 𝒜)

/-- **Trace test**: a floor ⟨T⟩ ≥ -D on a system with a vacuum gives tr(A₁ ⊕ A₂)₋ ≤ D
(fill the negative modes with a Slater determinant, which has no pair amplitude). -/
theorem trace_test_of_floor {ρ₀ : State 𝒜} (hvac : S.IsVacuum ρ₀) (A1 : Matrix ιe ιe ℂ)
    (A2 : Matrix ιd ιd ℂ) (B : Matrix ιe ιd ℂ) (hA1 : A1.IsHermitian) (hA2 : A2.IsHermitian)
    (D : ℝ) (hfloor : ∀ ρ : State 𝒜, -D ≤ (ρ.ω (S.stress A1 A2 B)).re) :
    ((fromBlocks A1 0 0 A2)⁻).trace.re ≤ D := by
  have hM : (fromBlocks A1 0 0 A2).IsHermitian := IsHermitian.fromBlocks hA1 (by simp) hA2
  obtain ⟨N, F, hF, h⟩ := slater_negative S hvac hM
  set ρ := slater ρ₀ hvac F N hF
  have hα : S.alpha ρ = 0 := by
    ext i j
    simp only [alpha]
    rw [← S.single_a, ← S.single_a, slater_pair]
    rfl
  have h0 := hfloor ρ
  rw [stress, map_add, map_add, ρ.map_star, pairOp_mean, hα, h] at h0
  simp at h0
  linarith

/-- **Paper IV, Theorem 2, necessity (finite modes).** For a CAR system with a vacuum, if every
state with ⟨H⟩ ≤ U has ⟨T⟩ ≥ -D, then with c = D/U the trace test tr M₋ ≤ D and the high pair
test |⟨B,f⟩|² ≤ D(Q(f) + D‖f‖²) hold (for every pair amplitude f). -/
theorem theorem2_necessary {ρ₀ : State 𝒜} (hvac : S.IsVacuum ρ₀) (Ae : Matrix ιe ιe ℂ)
    (Ad : Matrix ιd ιd ℂ) (B : Matrix ιe ιd ℂ) (hAe : Ae.IsHermitian) (hAd : Ad.IsHermitian)
    (Ee : ιe → ℝ) (Ed : ιd → ℝ) (hEe : ∀ i, 0 ≤ Ee i) (hEd : ∀ j, 0 ≤ Ed j) (U D : ℝ)
    (hU : 0 < U) (hD : 0 < D)
    (hbudget : ∀ ρ : State 𝒜, (ρ.ω (S.dGammaPow Ee Ed 1)).re ≤ U → -D ≤ (ρ.ω (S.stress Ae Ad B)).re) :
    ((Mmat Ae Ad Ee Ed (D / U))⁻).trace.re ≤ D ∧
      ∀ f : Matrix ιe ιd ℂ, Complex.normSq (∑ i, ∑ j, B i j * star (f i j))
        ≤ D * (Qform Ae Ad Ee Ed (D / U) f + D * ∑ i, ∑ j, Complex.normSq (f i j)) := by
  have hc : ∀ ρ : State 𝒜, -D ≤ (ρ.ω (S.stress Ae Ad B)).re + D / U * (ρ.ω (S.dGammaPow Ee Ed 1)).re :=
    State.dilution ρ₀ _ _ (S.vac_stress hvac Ae Ad B) (S.vac_dGamma hvac Ee Ed 1)
      (S.H_nonneg Ee Ed hEe hEd) U D hU hD.le hbudget
  have hs : ∀ ρ : State 𝒜, -D ≤ (ρ.ω (S.stress (Ae + Ediag fun i => D / U * Ee i)
      (Ad + Ediag fun j => D / U * Ed j) B)).re := fun ρ => by
    rw [← S.shift_re]; exact hc ρ
  refine ⟨S.trace_test_of_floor hvac _ _ B ((hAe.add (Ediag_isHermitian _)))
    (hAd.add (Ediag_isHermitian _)) D hs, fun f => ?_⟩
  exact pair_test hvac _ _ B D hD hs f

/-- **Paper IV, Theorem 2 on finite modes, both directions chained.** A budget floor ⟨T⟩ ≥ -D at
⟨H⟩ ≤ U on a system with a vacuum already gives the global floor of `theorem2_finite`
with c = D/U, for every state. -/
theorem theorem2_of_budget {ρ₀ : State 𝒜} (hvac : S.IsVacuum ρ₀) (Ae : Matrix ιe ιe ℂ)
    (Ad : Matrix ιd ιd ℂ) (B : Matrix ιe ιd ℂ) (hAe : Ae.IsHermitian) (hAd : Ad.IsHermitian)
    (Ee : ιe → ℝ) (Ed : ιd → ℝ) (hEe : ∀ i, 0 < Ee i) (hEd : ∀ j, 0 < Ed j) (U D CL L : ℝ)
    (hU : 0 < U) (hD : 0 < D) (hL : 0 < L)
    (hbudget : ∀ ρ : State 𝒜, (ρ.ω (S.dGammaPow Ee Ed 1)).re ≤ U → -D ≤ (ρ.ω (S.stress Ae Ad B)).re)
    (hCLe : lowProj Ee L * Ae * lowProj Ee L ≤ Ediag (fun i => CL * Ee i))
    (hCLd : lowProj Ed L * Ad * lowProj Ed L ≤ Ediag (fun j => CL * Ed j)) (ρ : State 𝒜) :
    -(4 * D) - (2 * (D / U) + CL + D / (2 * L)) * (ρ.ω (S.dGammaPow Ee Ed 1)).re
      - 2 * √((ρ.ω (S.dGammaPow Ee Ed 1)).re * Jlow B Ee Ed L)
      ≤ (ρ.ω (S.stress Ae Ad B)).re := by
  obtain ⟨hMD, htest⟩ := S.theorem2_necessary hvac Ae Ad B hAe hAd Ee Ed (fun i => (hEe i).le)
    (fun j => (hEd j).le) U D hU hD hbudget
  exact S.theorem2_finite ρ Ae Ad B hAe hAd Ee Ed hEe hEd (D / U) CL L D (div_nonneg hD.le hU.le)
    hL hD hMD (fun f _ => htest f) hCLe hCLd

end nec2

end CARSystem

end FNE.CAR
