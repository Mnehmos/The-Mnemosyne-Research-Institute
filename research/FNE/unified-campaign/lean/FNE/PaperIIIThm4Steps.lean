import FNE.PaperIIIProp4Fill
/-!
# Paper III, Theorem 4: finite steps of the converging bounds (S067)

The Gram split: `(x + y)/2 - √(xy) = (√x - √y)²/2`, `(√x - √y)² ≤ |x - y|`, the mass-shell
energy is 1-Lipschitz, the null weight `λ_p = E_p - n·p` is nonnegative and 2-Lipschitz for
`‖n‖ ≤ 1`, so the derivative-factor difference is at most `‖p - q‖`. The positive Nyström step:
`G V (VᴴGV)⁻¹ VᴴG = G^{1/2} P G^{1/2}` with `P` the projection onto `G^{1/2} ran V`, hence
`0 ≤ G_i ≤ G`. Recovery: within a dyadic band the weighted maps are bounded by 2, vacuum mixing
to cost `U`, and nested constraints give increasing minima. The covariance inequalities
`aa* ≤ γ_e`, `a*a ≤ γ_dᵀ` are in `PaperIIIThm4`; finite realizability is in `PaperIIICovariance`.

Not formalized: compactness of `R`, the Schwartz-kernel decay bound, strong convergence
`G_i ↑ G`, weak-operator limits, the Hilbert–Schmidt extension and the recovery convergence.
-/

open Matrix ComplexOrder

namespace FNE.PaperIII.Thm4Steps

/-- Arithmetic–geometric gap: `(x + y)/2 - √(xy) = (√x - √y)²/2`. -/
theorem am_gm_gap {x y : ℝ} (hx : 0 ≤ x) (hy : 0 ≤ y) :
    (x + y) / 2 - Real.sqrt (x * y) = (Real.sqrt x - Real.sqrt y) ^ 2 / 2 := by
  rw [Real.sqrt_mul hx, sub_sq, Real.sq_sqrt hx, Real.sq_sqrt hy]; ring

/-- `(√x - √y)² ≤ |x - y|` for `x, y ≥ 0`. -/
theorem sqrt_sub_sq_le {x y : ℝ} (hx : 0 ≤ x) (hy : 0 ≤ y) :
    (Real.sqrt x - Real.sqrt y) ^ 2 ≤ |x - y| := by
  have ha := Real.sqrt_nonneg x
  have hb := Real.sqrt_nonneg y
  have e : x - y = (Real.sqrt x - Real.sqrt y) * (Real.sqrt x + Real.sqrt y) := by
    have := Real.sq_sqrt hx; have := Real.sq_sqrt hy; nlinarith
  rw [e, abs_mul, abs_of_nonneg (by positivity : 0 ≤ Real.sqrt x + Real.sqrt y), sq]
  rw [← abs_mul_abs_self]
  apply mul_le_mul_of_nonneg_left _ (abs_nonneg _)
  rw [abs_le]; constructor <;> linarith

variable {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V]

/-- The mass-shell energy `E_p = √(‖p‖² + m²)`. -/
noncomputable def energy (m : ℝ) (p : V) : ℝ := Real.sqrt (‖p‖ ^ 2 + m ^ 2)

omit [InnerProductSpace ℝ V] in
lemma norm_le_energy (m : ℝ) (p : V) : ‖p‖ ≤ energy m p := by
  unfold energy
  calc ‖p‖ = Real.sqrt (‖p‖ ^ 2) := (Real.sqrt_sq (norm_nonneg p)).symm
    _ ≤ _ := Real.sqrt_le_sqrt (by nlinarith [sq_nonneg m])

omit [InnerProductSpace ℝ V] in
/-- The energy is 1-Lipschitz in the momentum: `|E_p - E_q| ≤ ‖p - q‖`. -/
theorem energy_lipschitz (m : ℝ) (p q : V) : |energy m p - energy m q| ≤ ‖p - q‖ := by
  set a := energy m p; set b := energy m q
  have ha : 0 ≤ a := Real.sqrt_nonneg _
  have hb : 0 ≤ b := Real.sqrt_nonneg _
  have ha2 : a ^ 2 = ‖p‖ ^ 2 + m ^ 2 := Real.sq_sqrt (by positivity)
  have hb2 : b ^ 2 = ‖q‖ ^ 2 + m ^ 2 := Real.sq_sqrt (by positivity)
  have hpa := norm_le_energy m p
  have hqb := norm_le_energy m q
  have hrev : |‖p‖ - ‖q‖| ≤ ‖p - q‖ := abs_norm_sub_norm_le p q
  rcases eq_or_lt_of_le (add_nonneg ha hb) with h0 | hpos
  · have hA : a = 0 := by linarith
    have hB : b = 0 := by linarith
    rw [hA, hB, sub_zero, abs_zero]; exact norm_nonneg _
  · have key : |a - b| * (a + b) ≤ ‖p - q‖ * (a + b) := by
      calc |a - b| * (a + b) = |a ^ 2 - b ^ 2| := by
            rw [show a ^ 2 - b ^ 2 = (a - b) * (a + b) by ring, abs_mul, abs_of_pos hpos]
        _ = |‖p‖ - ‖q‖| * (‖p‖ + ‖q‖) := by
            rw [ha2, hb2, show ‖p‖ ^ 2 + m ^ 2 - (‖q‖ ^ 2 + m ^ 2) = (‖p‖ - ‖q‖) * (‖p‖ + ‖q‖) by ring,
              abs_mul, abs_of_nonneg (by positivity : 0 ≤ ‖p‖ + ‖q‖)]
        _ ≤ ‖p - q‖ * (a + b) := by
            apply mul_le_mul hrev (by linarith) (by positivity) (norm_nonneg _)
    exact le_of_mul_le_mul_right key hpos

/-- The null weight `λ_p = E_p - n·p` for a unit (or shorter) spatial direction `n`. -/
noncomputable def nullWeight (m : ℝ) (n p : V) : ℝ := energy m p - inner ℝ n p

lemma nullWeight_nonneg (m : ℝ) {n : V} (hn : ‖n‖ ≤ 1) (p : V) : 0 ≤ nullWeight m n p := by
  unfold nullWeight
  have h1 := real_inner_le_norm n p
  have h2 : ‖n‖ * ‖p‖ ≤ ‖p‖ := by nlinarith [norm_nonneg p, norm_nonneg n]
  linarith [norm_le_energy m p]

/-- `|λ_p - λ_q| ≤ 2‖p - q‖`. -/
theorem nullWeight_lipschitz (m : ℝ) {n : V} (hn : ‖n‖ ≤ 1) (p q : V) :
    |nullWeight m n p - nullWeight m n q| ≤ 2 * ‖p - q‖ := by
  unfold nullWeight
  have h1 := energy_lipschitz m p q
  have h2 : |inner ℝ n (p - q)| ≤ ‖p - q‖ := by
    calc |inner ℝ n (p - q)| ≤ ‖n‖ * ‖p - q‖ := abs_real_inner_le_norm _ _
      _ ≤ ‖p - q‖ := by nlinarith [norm_nonneg (p - q)]
  rw [inner_sub_right] at h2
  calc |energy m p - inner ℝ n p - (energy m q - inner ℝ n q)|
      = |(energy m p - energy m q) - (inner ℝ n p - inner ℝ n q)| := by ring_nf
    _ ≤ |energy m p - energy m q| + |inner ℝ n p - inner ℝ n q| := abs_sub _ _
    _ ≤ 2 * ‖p - q‖ := by linarith

/-- Paper III Thm 4: the derivative-factor difference
`(λ_p + λ_q)/2 - √(λ_p λ_q) = (√λ_p - √λ_q)²/2 ≤ ‖p - q‖`. -/
theorem derivative_gap (m : ℝ) {n : V} (hn : ‖n‖ ≤ 1) (p q : V) :
    (nullWeight m n p + nullWeight m n q) / 2 -
        Real.sqrt (nullWeight m n p * nullWeight m n q) ≤ ‖p - q‖ := by
  have hp := nullWeight_nonneg m hn p
  have hq := nullWeight_nonneg m hn q
  rw [am_gm_gap hp hq]
  have := sqrt_sub_sq_le hp hq
  have := nullWeight_lipschitz m hn p q
  linarith

section Nystrom

variable {n k : Type*} [Fintype n] [Fintype k] [DecidableEq n] [DecidableEq k]

/-- The orthogonal projection `W (WᴴW)⁻¹ Wᴴ` onto the range of `W`. -/
noncomputable def rangeProj (W : Matrix n k ℂ) : Matrix n n ℂ := W * (Wᴴ * W)⁻¹ * Wᴴ

omit [DecidableEq n] in
lemma rangeProj_idem (W : Matrix n k ℂ) (hW : IsUnit (Wᴴ * W).det) :
    rangeProj W * rangeProj W = rangeProj W := by
  unfold rangeProj
  calc W * (Wᴴ * W)⁻¹ * Wᴴ * (W * (Wᴴ * W)⁻¹ * Wᴴ)
      = W * (Wᴴ * W)⁻¹ * ((Wᴴ * W) * (Wᴴ * W)⁻¹) * Wᴴ := by simp only [Matrix.mul_assoc]
    _ = W * (Wᴴ * W)⁻¹ * Wᴴ := by rw [mul_nonsing_inv _ hW, Matrix.mul_one]

omit [DecidableEq n] in
lemma rangeProj_herm (W : Matrix n k ℂ) : (rangeProj W)ᴴ = rangeProj W := by
  unfold rangeProj
  rw [conjTranspose_mul, conjTranspose_mul, conjTranspose_conjTranspose,
    conjTranspose_nonsing_inv, conjTranspose_mul, conjTranspose_conjTranspose, Matrix.mul_assoc]

/-- `0 ≤ P ≤ 1` for the range projection. -/
lemma rangeProj_le_one (W : Matrix n k ℂ) (hW : IsUnit (Wᴴ * W).det) :
    (rangeProj W).PosSemidef ∧ (1 - rangeProj W).PosSemidef := by
  have hP := rangeProj_herm W
  have hPP := rangeProj_idem W hW
  constructor
  · have := posSemidef_conjTranspose_mul_self (rangeProj W)
    rwa [hP, hPP] at this
  · have := posSemidef_conjTranspose_mul_self (1 - rangeProj W)
    convert this using 1
    rw [conjTranspose_sub, conjTranspose_one, hP, Matrix.sub_mul, Matrix.mul_sub, Matrix.mul_sub,
      Matrix.one_mul, Matrix.mul_one, Matrix.one_mul, hPP]
    abel

omit [DecidableEq n] in
/-- Paper III Thm 4, positive Nyström step: with `G = S S`, `S` Hermitian and `W = S V`,
the compression `G V (Vᴴ G V)⁻¹ Vᴴ G` equals `S P S` for the projection `P` onto `S ran V`. -/
theorem nystrom_identity (S : Matrix n n ℂ) (hS : Sᴴ = S) (V : Matrix n k ℂ) :
    S * rangeProj (S * V) * S = (S * S) * V * (Vᴴ * (S * S) * V)⁻¹ * Vᴴ * (S * S) := by
  unfold rangeProj
  rw [conjTranspose_mul, hS]
  simp only [Matrix.mul_assoc]

/-- Hence `0 ≤ G_i ≤ G`. -/
theorem nystrom_order (S : Matrix n n ℂ) (hS : Sᴴ = S) (V : Matrix n k ℂ)
    (hW : IsUnit ((S * V)ᴴ * (S * V)).det) :
    (S * rangeProj (S * V) * S).PosSemidef ∧ (S * S - S * rangeProj (S * V) * S).PosSemidef := by
  obtain ⟨h0, h1⟩ := rangeProj_le_one (S * V) hW
  constructor
  · have := h0.conjTranspose_mul_mul_same S
    rwa [hS] at this
  · have := h1.conjTranspose_mul_mul_same S
    rw [hS] at this
    convert this using 1
    rw [Matrix.mul_sub, Matrix.sub_mul, Matrix.mul_one]

end Nystrom

/-- Paper III Thm 4, recovery: within one dyadic band `[2^l, 2^(l+1))`, `√(E/E') ≤ √2 ≤ 2`, so the
weighted maps `√E Y E^{-1/2}` are bounded by 2. -/
theorem band_ratio (l : ℕ) {E E' : ℝ} (_h1 : 2 ^ l ≤ E) (h2 : E < 2 ^ (l + 1))
    (h1' : 2 ^ l ≤ E') : Real.sqrt (E / E') ≤ 2 := by
  have hE' : 0 < E' := lt_of_lt_of_le (by positivity) h1'
  have : E / E' ≤ 2 := by
    rw [div_le_iff₀ hE']
    have : (2:ℝ) ^ (l + 1) = 2 * 2 ^ l := by ring
    nlinarith
  calc Real.sqrt (E / E') ≤ Real.sqrt 4 := Real.sqrt_le_sqrt (by linarith)
    _ = 2 := by rw [show (4:ℝ) = 2 ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]

/-- Paper III Thm 4, recovery: if a recovered covariance has cost `c > U > 0`, mixing it with
the vacuum in proportion `U/c` gives cost exactly `U`, scales the stress by `U/c`, and the lost
fraction `1 - U/c ≤ (c - U)/U` tends to zero as `c → U`. -/
theorem vacuum_mix {U c t : ℝ} (hU : 0 < U) (hc : U < c) :
    (U / c) * c = U ∧ 0 < U / c ∧ U / c < 1 ∧ 1 - U / c ≤ (c - U) / U ∧ (U / c) * t = t - (1 - U / c) * t := by
  have hc0 : 0 < c := hU.trans hc
  refine ⟨div_mul_cancel₀ U hc0.ne', div_pos hU hc0, (div_lt_one hc0).mpr hc, ?_, by ring⟩
  rw [one_sub_div hc0.ne', div_le_div_iff₀ hc0 hU]
  nlinarith

/-- Paper III Thm 4, lower problem: keeping all earlier linear tests makes the minima increase.
If every candidate of level `j+1` is a candidate of level `j`, the level-`j` value bounds the
level-`j+1` value from below. -/
theorem nested_minima {α : Type*} (f : α → ℝ) (A B : Set α) (hAB : B ⊆ A) (hB : B.Nonempty)
    (hbdd : BddBelow (f '' A)) : sInf (f '' A) ≤ sInf (f '' B) :=
  csInf_le_csInf hbdd (hB.image f) (Set.image_mono hAB)

end FNE.PaperIII.Thm4Steps
