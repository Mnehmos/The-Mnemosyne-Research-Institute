import FNE.PaperIVNecessity

/-!
# Paper IV, Proposition 2 (finite modes)

If the one-body blocks obey A ≥ -c₀E, the trace test of Theorem 2 is automatic for every
c ≥ c₀ (`prop2_trace`), and the high-energy pair test follows from
J_high ≤ D(c - c₀) (`prop2_pair_of_J`). Conversely, if also A ≤ CE, the high pair test
forces J_high ≤ D(C + c + D/L) (`prop2_J_of_pair`). So under two-sided bounds the
criterion is exactly a bound on J_high. `prop2_floor` chains this with `theorem2_finite`.
-/

open scoped MatrixOrder ComplexOrder Matrix BigOperators
open Matrix FNE.PaperIVBridge

namespace FNE.CAR.CARSystem

section prop2

variable {ιe ιd : Type*} [Fintype ιe] [DecidableEq ιe] [Fintype ιd] [DecidableEq ιd]

/-- High indicator h = 1 - 1[Eᵉ ≤ L] 1[Eᵈ ≤ L] (some leg above L). -/
noncomputable def hiInd (Ee : ιe → ℝ) (Ed : ιd → ℝ) (L : ℝ) (i : ιe) (j : ιd) : ℝ :=
  1 - lowInd Ee L i * lowInd Ed L j

/-- J_high = Σ over high pairs of |Bᵢⱼ|²/(Eᵢ + Eⱼ). -/
noncomputable def Jhigh (B : Matrix ιe ιd ℂ) (Ee : ιe → ℝ) (Ed : ιd → ℝ) (L : ℝ) : ℝ :=
  ∑ i, ∑ j, hiInd Ee Ed L i j * Complex.normSq (B i j) / (Ee i + Ed j)

/-- The energy-weighted norm W(f) = Σ (Eᵢ + Eⱼ)|fᵢⱼ|² = ⟨f, ω f⟩. -/
noncomputable def Wpair (Ee : ιe → ℝ) (Ed : ιd → ℝ) (f : Matrix ιe ιd ℂ) : ℝ :=
  ∑ i, ∑ j, (Ee i + Ed j) * Complex.normSq (f i j)

lemma hiInd_cases (Ee : ιe → ℝ) (Ed : ιd → ℝ) (L : ℝ) (i : ιe) (j : ιd) :
    (Ee i ≤ L ∧ Ed j ≤ L ∧ hiInd Ee Ed L i j = 0) ∨ ((L < Ee i ∨ L < Ed j) ∧ hiInd Ee Ed L i j = 1) := by
  unfold hiInd lowInd
  by_cases h1 : Ee i ≤ L <;> by_cases h2 : Ed j ≤ L
  · left; simp [h1, h2]
  · right; exact ⟨Or.inr (not_le.1 h2), by simp [h1, h2]⟩
  · right; exact ⟨Or.inl (not_le.1 h1), by simp [h1, h2]⟩
  · right; exact ⟨Or.inl (not_le.1 h1), by simp [h1, h2]⟩

lemma hiInd_sq (Ee : ιe → ℝ) (Ed : ιd → ℝ) (L : ℝ) (i : ιe) (j : ιd) :
    hiInd Ee Ed L i j * hiInd Ee Ed L i j = hiInd Ee Ed L i j := by
  rcases hiInd_cases Ee Ed L i j with ⟨_, _, h⟩ | ⟨_, h⟩ <;> rw [h] <;> norm_num

lemma diag_Re (f : Matrix ιe ιd ℂ) (i : ιe) : ((Re f) i i).re = ∑ j, Complex.normSq (f i j) := by
  rw [Re, Matrix.mul_apply, Complex.re_sum]
  refine Finset.sum_congr rfl fun j _ => ?_
  rw [Matrix.conjTranspose_apply, mul_comm]; exact re_star_mul_self _

lemma diag_Rd (f : Matrix ιe ιd ℂ) (j : ιd) : ((Rd f) j j).re = ∑ i, Complex.normSq (f i j) := by
  rw [Rd, Matrix.mul_apply, Complex.re_sum]
  refine Finset.sum_congr rfl fun i _ => ?_
  simp only [Matrix.conjTranspose_apply, Matrix.transpose_apply]
  rw [mul_comm]; exact re_star_mul_self _

/-- Re tr(cEᵉ f fᴴ) + Re tr(cEᵈ fᵀ(fᵀ)ᴴ) = c W(f). -/
lemma trace_E_RR (Ee : ιe → ℝ) (Ed : ιd → ℝ) (c : ℝ) (f : Matrix ιe ιd ℂ) :
    (Ediag (fun i => c * Ee i) * Re f).trace.re + (Ediag (fun j => c * Ed j) * Rd f).trace.re
      = c * Wpair Ee Ed f := by
  rw [trace_Ediag, trace_Ediag]
  simp only [diag_Re, diag_Rd, Wpair, Finset.mul_sum]
  rw [Finset.sum_comm (f := fun j i => c * Ed j * Complex.normSq (f i j)), ← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun j _ => ?_
  ring

lemma Re_psd (f : Matrix ιe ιd ℂ) : (Re f).PosSemidef := posSemidef_self_mul_conjTranspose f
lemma Rd_psd (f : Matrix ιe ιd ℂ) : (Rd f).PosSemidef := posSemidef_self_mul_conjTranspose fᵀ

lemma shift_le {ι : Type*} [Fintype ι] [DecidableEq ι] (A : Matrix ι ι ℂ) (E : ι → ℝ)
    (c0 c : ℝ) (hlo : Ediag (fun i => -(c0 * E i)) ≤ A) :
    Ediag (fun i => (c - c0) * E i) ≤ A + Ediag (fun i => c * E i) := by
  rw [Matrix.le_iff] at hlo ⊢
  have e : A + Ediag (fun i => c * E i) - Ediag (fun i => (c - c0) * E i)
      = A - Ediag (fun i => -(c0 * E i)) := by
    ext i j; simp only [Ediag, Matrix.sub_apply, Matrix.add_apply, Matrix.diagonal_apply]
    split_ifs <;> push_cast <;> ring
  rwa [e]

lemma shift_ge {ι : Type*} [Fintype ι] [DecidableEq ι] (A : Matrix ι ι ℂ) (E : ι → ℝ)
    (C c : ℝ) (hup : A ≤ Ediag (fun i => C * E i)) :
    A + Ediag (fun i => c * E i) ≤ Ediag (fun i => (C + c) * E i) := by
  rw [Matrix.le_iff] at hup ⊢
  have e : Ediag (fun i => (C + c) * E i) - (A + Ediag (fun i => c * E i))
      = Ediag (fun i => C * E i) - A := by
    ext i j; simp only [Ediag, Matrix.sub_apply, Matrix.add_apply, Matrix.diagonal_apply]
    split_ifs <;> push_cast <;> ring
  rwa [e]

/-- Lower estimate: A ≥ -c₀E gives Q(f) ≥ (c - c₀) W(f). -/
lemma Q_lower (Ae : Matrix ιe ιe ℂ) (Ad : Matrix ιd ιd ℂ) (Ee : ιe → ℝ) (Ed : ιd → ℝ) (c0 c : ℝ)
    (hloe : Ediag (fun i => -(c0 * Ee i)) ≤ Ae) (hlod : Ediag (fun j => -(c0 * Ed j)) ≤ Ad)
    (f : Matrix ιe ιd ℂ) : (c - c0) * Wpair Ee Ed f ≤ Qform Ae Ad Ee Ed c f := by
  rw [← trace_E_RR]
  exact add_le_add (trace_mono (shift_le Ae Ee c0 c hloe) (Re_psd f))
    (trace_mono (shift_le Ad Ed c0 c hlod) (Rd_psd f))

/-- Upper estimate: A ≤ CE gives Q(f) ≤ (C + c) W(f). -/
lemma Q_upper (Ae : Matrix ιe ιe ℂ) (Ad : Matrix ιd ιd ℂ) (Ee : ιe → ℝ) (Ed : ιd → ℝ) (C c : ℝ)
    (hupe : Ae ≤ Ediag (fun i => C * Ee i)) (hupd : Ad ≤ Ediag (fun j => C * Ed j))
    (f : Matrix ιe ιd ℂ) : Qform Ae Ad Ee Ed c f ≤ (C + c) * Wpair Ee Ed f := by
  rw [← trace_E_RR]
  exact add_le_add (trace_mono (shift_ge Ae Ee C c hupe) (Re_psd f))
    (trace_mono (shift_ge Ad Ed C c hupd) (Rd_psd f))

lemma Ediag_scaled_psd {ι : Type*} [Fintype ι] [DecidableEq ι] (E : ι → ℝ) (hE : ∀ i, 0 ≤ E i)
    (k : ℝ) (hk : 0 ≤ k) : (Ediag fun i => k * E i).PosSemidef := by
  rw [Ediag, posSemidef_diagonal_iff]
  intro i
  have : 0 ≤ k * E i := mul_nonneg hk (hE i)
  exact_mod_cast this

/-- **Prop 2, first half**: A ≥ -c₀E makes the trace test automatic for c ≥ c₀. -/
theorem prop2_trace (Ae : Matrix ιe ιe ℂ) (Ad : Matrix ιd ιd ℂ) (Ee : ιe → ℝ) (Ed : ιd → ℝ)
    (hEe : ∀ i, 0 ≤ Ee i) (hEd : ∀ j, 0 ≤ Ed j) (c0 c : ℝ) (hc : c0 ≤ c)
    (hloe : Ediag (fun i => -(c0 * Ee i)) ≤ Ae) (hlod : Ediag (fun j => -(c0 * Ed j)) ≤ Ad) :
    ((Mmat Ae Ad Ee Ed c)⁻).trace.re = 0 := by
  have h1 : (Ae + Ediag fun i => c * Ee i).PosSemidef := by
    have := Matrix.le_iff.1 (shift_le Ae Ee c0 c hloe)
    have e : Ae + Ediag (fun i => c * Ee i) = (Ae + Ediag (fun i => c * Ee i)
        - Ediag (fun i => (c - c0) * Ee i)) + Ediag (fun i => (c - c0) * Ee i) := by abel
    rw [e]; exact this.add (Ediag_scaled_psd Ee hEe _ (sub_nonneg.2 hc))
  have h2 : (Ad + Ediag fun j => c * Ed j).PosSemidef := by
    have := Matrix.le_iff.1 (shift_le Ad Ed c0 c hlod)
    have e : Ad + Ediag (fun j => c * Ed j) = (Ad + Ediag (fun j => c * Ed j)
        - Ediag (fun j => (c - c0) * Ed j)) + Ediag (fun j => (c - c0) * Ed j) := by abel
    rw [e]; exact this.add (Ediag_scaled_psd Ed hEd _ (sub_nonneg.2 hc))
  have hM : (Mmat Ae Ad Ee Ed c).PosSemidef := fromBlocks_psd h1 h2
  rw [trace_negPart_eq hM.1]
  simp [negPart_eq_zero.2 (hM.eigenvalues_nonneg _)]

/-- Weighted Cauchy-Schwarz on high amplitudes: |⟨B, f⟩|² ≤ J_high W(f). -/
lemma cs_high (B : Matrix ιe ιd ℂ) (Ee : ιe → ℝ) (Ed : ιd → ℝ) (hEe : ∀ i, 0 < Ee i)
    (hEd : ∀ j, 0 < Ed j) (L : ℝ) (f : Matrix ιe ιd ℂ)
    (hf : ∀ i j, Ee i ≤ L → Ed j ≤ L → f i j = 0) :
    Complex.normSq (∑ i, ∑ j, B i j * star (f i j)) ≤ Jhigh B Ee Ed L * Wpair Ee Ed f := by
  have hw : ∀ i j, 0 < Ee i + Ed j := fun i j => add_pos (hEe i) (hEd j)
  set a : ιe × ιd → ℝ := fun p => √(hiInd Ee Ed L p.1 p.2) * ‖B p.1 p.2‖ / √(Ee p.1 + Ed p.2)
  set b : ιe × ιd → ℝ := fun p => √(Ee p.1 + Ed p.2) * ‖f p.1 p.2‖
  have hab : ∀ i j, ‖B i j * star (f i j)‖ = a (i, j) * b (i, j) := by
    intro i j
    have hs := Real.sqrt_pos.2 (hw i j)
    rcases hiInd_cases Ee Ed L i j with ⟨h1, h2, h⟩ | ⟨_, h⟩
    · simp [a, b, hf i j h1 h2, h]
    · simp only [a, b, h, Real.sqrt_one, one_mul, norm_mul, norm_star]
      field_simp
  have hsum : ‖∑ i, ∑ j, B i j * star (f i j)‖ ≤ ∑ p : ιe × ιd, a p * b p := by
    rw [Fintype.sum_prod_type]
    refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun i _ => ?_)
    refine (norm_sum_le _ _).trans (le_of_eq (Finset.sum_congr rfl fun j _ => hab i j))
  have hcs := Finset.sum_mul_sq_le_sq_mul_sq Finset.univ a b
  have ha2 : ∑ p, a p ^ 2 = Jhigh B Ee Ed L := by
    rw [Jhigh, Fintype.sum_prod_type]
    refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
    have hh : 0 ≤ hiInd Ee Ed L i j := by
      rcases hiInd_cases Ee Ed L i j with ⟨_, _, h⟩ | ⟨_, h⟩ <;> rw [h] <;> norm_num
    simp only [a, div_pow, mul_pow, Real.sq_sqrt hh, Real.sq_sqrt (hw i j).le,
      Complex.sq_norm]
  have hb2 : ∑ p, b p ^ 2 = Wpair Ee Ed f := by
    rw [Wpair, Fintype.sum_prod_type]
    refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
    simp only [b, mul_pow, Real.sq_sqrt (hw i j).le, Complex.sq_norm]
  rw [ha2, hb2] at hcs
  rw [Complex.normSq_eq_norm_sq]
  have h0 : 0 ≤ ‖∑ i, ∑ j, B i j * star (f i j)‖ := norm_nonneg _
  nlinarith [hsum, sq_nonneg (∑ p, a p * b p)]

/-- **Prop 2, sufficiency**: under A ≥ -c₀E, J_high ≤ D(c - c₀) gives the high pair test. -/
theorem prop2_pair_of_J (Ae : Matrix ιe ιe ℂ) (Ad : Matrix ιd ιd ℂ) (B : Matrix ιe ιd ℂ)
    (Ee : ιe → ℝ) (Ed : ιd → ℝ) (hEe : ∀ i, 0 < Ee i) (hEd : ∀ j, 0 < Ed j) (c0 c L D : ℝ)
    (hD : 0 < D) (hc : c0 ≤ c)
    (hloe : Ediag (fun i => -(c0 * Ee i)) ≤ Ae) (hlod : Ediag (fun j => -(c0 * Ed j)) ≤ Ad)
    (hJ : Jhigh B Ee Ed L ≤ D * (c - c0)) (f : Matrix ιe ιd ℂ)
    (hf : ∀ i j, Ee i ≤ L → Ed j ≤ L → f i j = 0) :
    Complex.normSq (∑ i, ∑ j, B i j * star (f i j))
      ≤ D * (Qform Ae Ad Ee Ed c f + D * ∑ i, ∑ j, Complex.normSq (f i j)) := by
  have hW : 0 ≤ Wpair Ee Ed f := Finset.sum_nonneg fun i _ => Finset.sum_nonneg fun j _ =>
    mul_nonneg (add_pos (hEe i) (hEd j)).le (Complex.normSq_nonneg _)
  have hn : 0 ≤ ∑ i, ∑ j, Complex.normSq (f i j) := Finset.sum_nonneg fun i _ =>
    Finset.sum_nonneg fun j _ => Complex.normSq_nonneg _
  have h1 := cs_high B Ee Ed hEe hEd L f hf
  have h2 := Q_lower Ae Ad Ee Ed c0 c hloe hlod f
  have h3 : Jhigh B Ee Ed L * Wpair Ee Ed f ≤ D * (c - c0) * Wpair Ee Ed f :=
    mul_le_mul_of_nonneg_right hJ hW
  nlinarith [mul_le_mul_of_nonneg_left h2 hD.le, mul_nonneg hD.le (mul_nonneg hD.le hn)]

/-- **Prop 2, necessity**: under A ≤ CE, the high pair test forces J_high ≤ D(C + c + D/L). -/
theorem prop2_J_of_pair (Ae : Matrix ιe ιe ℂ) (Ad : Matrix ιd ιd ℂ) (B : Matrix ιe ιd ℂ)
    (Ee : ιe → ℝ) (Ed : ιd → ℝ) (hEe : ∀ i, 0 ≤ Ee i) (hEd : ∀ j, 0 ≤ Ed j) (C c L D : ℝ)
    (hL : 0 < L) (hD : 0 < D) (hC : 0 ≤ C + c)
    (hupe : Ae ≤ Ediag (fun i => C * Ee i)) (hupd : Ad ≤ Ediag (fun j => C * Ed j))
    (htest : ∀ f : Matrix ιe ιd ℂ, (∀ i j, Ee i ≤ L → Ed j ≤ L → f i j = 0) →
      Complex.normSq (∑ i, ∑ j, B i j * star (f i j))
        ≤ D * (Qform Ae Ad Ee Ed c f + D * ∑ i, ∑ j, Complex.normSq (f i j))) :
    Jhigh B Ee Ed L ≤ D * (C + c + D / L) := by
  set J := Jhigh B Ee Ed L with hJdef
  set f : Matrix ιe ιd ℂ := fun i j => ((hiInd Ee Ed L i j / (Ee i + Ed j) : ℝ) : ℂ) * B i j
  have hf : ∀ i j, Ee i ≤ L → Ed j ≤ L → f i j = 0 := by
    intro i j h1 h2
    rcases hiInd_cases Ee Ed L i j with ⟨_, _, h⟩ | ⟨h, _⟩
    · simp [f, h]
    · rcases h with h | h <;> linarith
  -- on high pairs the weight exceeds L
  have hhigh : ∀ i j, hiInd Ee Ed L i j = 1 → L < Ee i + Ed j := by
    intro i j h
    rcases hiInd_cases Ee Ed L i j with ⟨_, _, h'⟩ | ⟨h', _⟩
    · rw [h'] at h; norm_num at h
    · rcases h' with h' | h' <;> linarith [hEe i, hEd j]
  have hX : ∑ i, ∑ j, B i j * star (f i j) = (J : ℂ) := by
    rw [hJdef, Jhigh]; push_cast
    refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
    simp only [f, star_mul', Complex.star_def, Complex.conj_ofReal]
    rw [mul_left_comm, Complex.mul_conj]
    push_cast; ring
  have hterm : ∀ i j, (Ee i + Ed j) * Complex.normSq (f i j)
      = hiInd Ee Ed L i j * Complex.normSq (B i j) / (Ee i + Ed j) := by
    intro i j
    rcases hiInd_cases Ee Ed L i j with ⟨_, _, h⟩ | ⟨h1, h⟩
    · simp [f, h]
    · have hw : 0 < Ee i + Ed j := by rcases h1 with h1 | h1 <;> linarith [hEe i, hEd j]
      simp only [f, h, Complex.normSq_mul, Complex.normSq_ofReal]
      field_simp
  have hW : Wpair Ee Ed f = J := by
    rw [Wpair, hJdef, Jhigh]
    exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => hterm i j
  have hnle : ∑ i, ∑ j, Complex.normSq (f i j) ≤ J / L := by
    rw [hJdef, Jhigh, Finset.sum_div]
    refine Finset.sum_le_sum fun i _ => ?_
    rw [Finset.sum_div]
    refine Finset.sum_le_sum fun j _ => ?_
    rw [← hterm]
    rcases hiInd_cases Ee Ed L i j with ⟨_, _, h⟩ | ⟨h1, h⟩
    · simp [f, h]
    · have hw : L < Ee i + Ed j := hhigh i j h
      rw [le_div_iff₀ hL]
      have := Complex.normSq_nonneg (f i j)
      nlinarith
  have hJ0 : 0 ≤ J := by
    rw [hJdef, Jhigh]
    refine Finset.sum_nonneg fun i _ => Finset.sum_nonneg fun j _ => ?_
    rcases hiInd_cases Ee Ed L i j with ⟨_, _, h⟩ | ⟨h1, h⟩
    · rw [h]; simp
    · rw [h, one_mul]
      exact div_nonneg (Complex.normSq_nonneg _) (by rcases h1 with h1 | h1 <;> linarith [hEe i, hEd j])
  have ht := htest f hf
  rw [hX, Complex.normSq_ofReal] at ht
  have hQ := Q_upper Ae Ad Ee Ed C c hupe hupd f
  rw [hW] at hQ
  -- J² ≤ D (Q + D n) ≤ D ((C+c) J + D J/L)
  have h4 : J * J ≤ J * (D * (C + c + D / L)) := by
    have : D * (Qform Ae Ad Ee Ed c f + D * ∑ i, ∑ j, Complex.normSq (f i j))
        ≤ D * ((C + c) * J + D * (J / L)) := by
      apply mul_le_mul_of_nonneg_left _ hD.le
      exact add_le_add hQ (mul_le_mul_of_nonneg_left hnle hD.le)
    have e : D * ((C + c) * J + D * (J / L)) = J * (D * (C + c + D / L)) := by ring
    linarith
  rcases hJ0.eq_or_lt with h0 | hpos
  · rw [← h0]; exact mul_nonneg hD.le (add_nonneg hC (div_pos hD hL).le)
  · exact le_of_mul_le_mul_left h4 hpos

/-- **Paper IV, Proposition 2 (finite modes).** Under -c₀E ≤ A, with J_high ≤ D(c - c₀) the
trace test is automatic and the pair test holds, so every state obeys the floor of
`theorem2_finite` (with C_L = C when also A ≤ CE, C ≥ 0). -/
theorem prop2_floor {𝒜 : Type*} [Ring 𝒜] [StarRing 𝒜] [Algebra ℂ 𝒜] [StarModule ℂ 𝒜]
    (S : CARSystem (ιe ⊕ ιd) 𝒜) (ρ : State 𝒜) (Ae : Matrix ιe ιe ℂ) (Ad : Matrix ιd ιd ℂ) (B : Matrix ιe ιd ℂ)
    (hAe : Ae.IsHermitian) (hAd : Ad.IsHermitian) (Ee : ιe → ℝ) (Ed : ιd → ℝ)
    (hEe : ∀ i, 0 < Ee i) (hEd : ∀ j, 0 < Ed j) (c0 c C L D : ℝ) (hc0 : 0 ≤ c0) (hc : c0 ≤ c)
    (hC : 0 ≤ C) (hL : 0 < L) (hD : 0 < D)
    (hloe : Ediag (fun i => -(c0 * Ee i)) ≤ Ae) (hlod : Ediag (fun j => -(c0 * Ed j)) ≤ Ad)
    (hupe : Ae ≤ Ediag (fun i => C * Ee i)) (hupd : Ad ≤ Ediag (fun j => C * Ed j))
    (hJ : Jhigh B Ee Ed L ≤ D * (c - c0)) :
    -(4 * D) - (2 * c + C + D / (2 * L)) * (ρ.ω (S.dGammaPow Ee Ed 1)).re
      - 2 * √((ρ.ω (S.dGammaPow Ee Ed 1)).re * Jlow B Ee Ed L)
      ≤ (ρ.ω (S.stress Ae Ad B)).re := by
  have hEe0 : ∀ i, 0 ≤ Ee i := fun i => (hEe i).le
  have hEd0 : ∀ j, 0 ≤ Ed j := fun j => (hEd j).le
  have hMD : ((Mmat Ae Ad Ee Ed c)⁻).trace.re ≤ D := by
    rw [prop2_trace Ae Ad Ee Ed hEe0 hEd0 c0 c hc hloe hlod]; exact hD.le
  have hCLe : lowProj Ee L * Ae * lowProj Ee L ≤ Ediag (fun i => C * Ee i) :=
    ((lowProj_isProj Ee L).conj_mono hupe).trans (low_Ediag_le Ee hEe0 L C hC)
  have hCLd : lowProj Ed L * Ad * lowProj Ed L ≤ Ediag (fun j => C * Ed j) :=
    ((lowProj_isProj Ed L).conj_mono hupd).trans (low_Ediag_le Ed hEd0 L C hC)
  exact S.theorem2_finite ρ Ae Ad B hAe hAd Ee Ed hEe hEd c C L D (hc0.trans hc) hL hD hMD
    (fun f hf => prop2_pair_of_J Ae Ad B Ee Ed hEe hEd c0 c L D hD hc hloe hlod hJ f hf) hCLe hCLd

end prop2

end FNE.CAR.CARSystem
