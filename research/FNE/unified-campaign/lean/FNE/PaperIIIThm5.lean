import FNE.PaperIIILines

/-!
# Paper III, Theorem 5 (zero-blur coefficient and elementary steps, S061)

Circle moments of `f = A - B cos φ` (`∫f = 2πA`, `∫f² = 2π(A²+B²/2)`,
`∫f³ = 2π(A³+3AB²/2)`), the bottom of a symmetric rank-two form
`2⟨x,u⟩⟨x,v⟩ ≥ ⟨u,v⟩ - ‖u‖‖v‖` on unit vectors with its attainment, the
negative magnitude `A√(A²+3B²/2) - A² - B²/2` of the zero-blur kernel
`(f+f')√(ff')`, its positivity for `B² < 2A²` (in particular at `z = 1/2` whenever
the transverse direction is nonzero), the two-sheet numerator bound
`|F√(F²+3D²) - F² - D²| ≤ D²`, and the mass-shell radius `4a(E-a) - m² = |p_⊥|²`.

Not formalized: the localisation and freezing estimates, the Schur bounds, the
one-width fold estimate, the limits `ℓ → 0`, `P → ∞`, and the sharpness packets.
-/

open Real intervalIntegral

namespace FNE.PaperIII.Thm5

lemma cont_ii {f : ℝ → ℝ} (hf : Continuous f) (a b : ℝ) : IntervalIntegrable f MeasureTheory.volume a b :=
  hf.intervalIntegrable a b

theorem cos_int : ∫ x in (0 : ℝ)..(2 * π), cos x = 0 := by
  simp [integral_cos]

theorem cos_sq_int : ∫ x in (0 : ℝ)..(2 * π), cos x ^ 2 = π := by
  rw [integral_cos_sq]; simp

theorem cos_cube_int : ∫ x in (0 : ℝ)..(2 * π), cos x ^ 3 = 0 := by
  have h := integral_cos_pow (a := 0) (b := 2 * π) (n := 1)
  rw [show (1 : ℕ) + 2 = 3 by norm_num] at h
  rw [h]
  simp [integral_cos]

/-- Circle moments of `f = A - B cos φ`: `∫ f = 2πA`. -/
theorem moment1 (A B : ℝ) : ∫ x in (0 : ℝ)..(2 * π), (A - B * cos x) = 2 * π * A := by
  rw [integral_sub (cont_ii (by fun_prop) _ _) (cont_ii (by fun_prop) _ _), integral_const_mul, cos_int]
  simp

/-- `∫ f² = 2π(A² + B²/2)`. -/
theorem moment2 (A B : ℝ) :
    ∫ x in (0 : ℝ)..(2 * π), (A - B * cos x) ^ 2 = 2 * π * (A ^ 2 + B ^ 2 / 2) := by
  have e : (fun x => (A - B * cos x) ^ 2)
      = fun x => (A ^ 2 - 2 * A * B * cos x) + B ^ 2 * cos x ^ 2 := by
    funext x; ring
  rw [e, integral_add (cont_ii (by fun_prop) _ _) (cont_ii (by fun_prop) _ _),
    integral_sub (cont_ii (by fun_prop) _ _) (cont_ii (by fun_prop) _ _),
    integral_const_mul, integral_const_mul, cos_int, cos_sq_int]
  simp; ring

/-- `∫ f³ = 2π(A³ + 3AB²/2)`. -/
theorem moment3 (A B : ℝ) :
    ∫ x in (0 : ℝ)..(2 * π), (A - B * cos x) ^ 3 = 2 * π * (A ^ 3 + 3 * A * B ^ 2 / 2) := by
  have e : (fun x => (A - B * cos x) ^ 3)
      = fun x => ((A ^ 3 - 3 * A ^ 2 * B * cos x) + 3 * A * B ^ 2 * cos x ^ 2)
          - B ^ 3 * cos x ^ 3 := by
    funext x; ring
  rw [e, integral_sub (cont_ii (by fun_prop) _ _) (cont_ii (by fun_prop) _ _),
    integral_add (cont_ii (by fun_prop) _ _) (cont_ii (by fun_prop) _ _),
    integral_sub (cont_ii (by fun_prop) _ _) (cont_ii (by fun_prop) _ _),
    integral_const_mul, integral_const_mul, integral_const_mul, cos_int, cos_sq_int,
    cos_cube_int]
  simp; ring

/-- Bottom of a symmetric rank-two form: for every unit `x`,
`2⟨x,u⟩⟨x,v⟩ ≥ ⟨u,v⟩ - ‖u‖‖v‖`. -/
theorem rank_two_lower {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    (u v x : E) (hx : ‖x‖ = 1) :
    inner ℝ u v - ‖u‖ * ‖v‖ ≤ 2 * inner ℝ x u * inner ℝ x v := by
  -- with p = ‖v‖ u - ‖u‖ v and q = ‖v‖ u + ‖u‖ v
  set a := ‖u‖; set b := ‖v‖
  have hq : inner ℝ x (b • u - a • v) ^ 2 ≤ ‖b • u - a • v‖ ^ 2 := by
    have h := abs_real_inner_le_norm x (b • u - a • v)
    rw [hx, one_mul] at h
    have := sq_le_sq' (abs_le.mp h).1 (abs_le.mp h).2
    exact this
  have hn : ‖b • u - a • v‖ ^ 2 = 2 * a ^ 2 * b ^ 2 - 2 * a * b * inner ℝ u v := by
    rw [@norm_sub_sq_real, norm_smul, norm_smul, inner_smul_left, inner_smul_right]
    simp only [Real.norm_eq_abs, conj_trivial]
    rw [abs_of_nonneg (norm_nonneg v), abs_of_nonneg (norm_nonneg u)]
    ring
  have hexp : inner ℝ x (b • u - a • v) ^ 2 + inner ℝ x (b • u + a • v) ^ 2
      = 2 * (b ^ 2 * inner ℝ x u ^ 2 + a ^ 2 * inner ℝ x v ^ 2) := by
    rw [inner_sub_right, inner_add_right, inner_smul_right, inner_smul_right]; ring
  have hcs : inner ℝ x u ^ 2 ≤ a ^ 2 := by
    have h := abs_real_inner_le_norm x u
    rw [hx, one_mul] at h
    exact sq_le_sq' (abs_le.mp h).1 (abs_le.mp h).2
  have hcs2 : inner ℝ x v ^ 2 ≤ b ^ 2 := by
    have h := abs_real_inner_le_norm x v
    rw [hx, one_mul] at h
    exact sq_le_sq' (abs_le.mp h).1 (abs_le.mp h).2
  -- (b⟨x,u⟩ - a⟨x,v⟩)² ≤ 2a²b² - 2ab⟨u,v⟩, so 2ab⟨x,u⟩⟨x,v⟩ ≥ b²⟨x,u⟩² + a²⟨x,v⟩² - 2a²b² + 2ab⟨u,v⟩
  have h1 : (b * inner ℝ x u - a * inner ℝ x v) ^ 2 ≤ 2 * a ^ 2 * b ^ 2 - 2 * a * b * inner ℝ u v := by
    rw [← hn]
    have : inner ℝ x (b • u - a • v) = b * inner ℝ x u - a * inner ℝ x v := by
      rw [inner_sub_right, inner_smul_right, inner_smul_right]
    rw [← this]; exact hq
  have ha : 0 ≤ a := norm_nonneg u
  have hb : 0 ≤ b := norm_nonneg v
  rcases eq_or_lt_of_le ha with ha0 | ha0
  · have : u = 0 := norm_eq_zero.mp ha0.symm
    subst this; simp; exact mul_nonneg ha hb
  rcases eq_or_lt_of_le hb with hb0 | hb0
  · have : v = 0 := norm_eq_zero.mp hb0.symm
    subst this; simp; exact mul_nonneg ha hb
  -- divide: show a*b*(⟨u,v⟩ - ab) ≤ a*b*(2⟨x,u⟩⟨x,v⟩)
  have hab : 0 < a * b := mul_pos ha0 hb0
  have key : a * b * (inner ℝ u v - a * b) ≤ a * b * (2 * inner ℝ x u * inner ℝ x v) := by
    nlinarith [sq_nonneg (b * inner ℝ x u + a * inner ℝ x v)]
  exact le_of_mul_le_mul_left key hab

/-- The bottom is attained at `x = w/‖w‖`, `w = ‖v‖u - ‖u‖v` (when `w ≠ 0`). -/
theorem rank_two_attained {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    (u v : E) (hw : ‖‖v‖ • u - ‖u‖ • v‖ ≠ 0) :
    2 * inner ℝ ((‖‖v‖ • u - ‖u‖ • v‖)⁻¹ • (‖v‖ • u - ‖u‖ • v)) u
      * inner ℝ ((‖‖v‖ • u - ‖u‖ • v‖)⁻¹ • (‖v‖ • u - ‖u‖ • v)) v
      = inner ℝ u v - ‖u‖ * ‖v‖ := by
  set a := ‖u‖ with ha_def
  set b := ‖v‖ with hb_def
  set c := inner ℝ u v
  set N := ‖b • u - a • v‖
  have hn : N ^ 2 = 2 * a * b * (a * b - c) := by
    simp only [N]
    rw [@norm_sub_sq_real, norm_smul, norm_smul, inner_smul_left, inner_smul_right]
    simp only [Real.norm_eq_abs, conj_trivial]
    rw [abs_of_nonneg (norm_nonneg v), abs_of_nonneg (norm_nonneg u)]
    ring
  have hu : inner ℝ (b • u - a • v) u = a * (a * b - c) := by
    rw [inner_sub_left, inner_smul_left, inner_smul_left, real_inner_self_eq_norm_sq,
      real_inner_comm]
    simp only [conj_trivial, c]; ring
  have hv : inner ℝ (b • u - a • v) v = -(b * (a * b - c)) := by
    rw [inner_sub_left, inner_smul_left, inner_smul_left, real_inner_self_eq_norm_sq]
    simp only [conj_trivial, c]; ring
  rw [inner_smul_left, inner_smul_left, hu, hv]
  simp only [conj_trivial]
  have hN : N ≠ 0 := hw
  have hk : a * b - c ≠ 0 := by
    intro h0; apply hN; have : N ^ 2 = 0 := by rw [hn, h0]; ring
    exact pow_eq_zero_iff (n := 2) (by norm_num) |>.mp this
  field_simp
  rw [hn]; ring

/-- Negative magnitude from the moments: with `∫f = A`, `∫f² = A² + B²/2`,
`∫f³ = A³ + 3AB²/2` (circle means), `‖f^{3/2}‖‖f^{1/2}‖ - ⟨f^{3/2}, f^{1/2}⟩`
equals `A√(A² + 3B²/2) - A² - B²/2` for `A ≥ 0`. -/
theorem neg_magnitude {A B : ℝ} (hA : 0 ≤ A) :
    sqrt (A ^ 3 + 3 * A * B ^ 2 / 2) * sqrt A - (A ^ 2 + B ^ 2 / 2)
      = A * sqrt (A ^ 2 + 3 * B ^ 2 / 2) - A ^ 2 - B ^ 2 / 2 := by
  rw [← sqrt_mul (by positivity)]
  have e : (A ^ 3 + 3 * A * B ^ 2 / 2) * A = A ^ 2 * (A ^ 2 + 3 * B ^ 2 / 2) := by ring
  rw [e, sqrt_mul (by positivity), sqrt_sq hA]
  ring

/-- The zero-blur coefficient is positive iff `B² < 2A²` (for `A > 0`, `B ≠ 0`). -/
theorem coeff_pos {A B : ℝ} (hA : 0 < A) (hB : B ≠ 0) (h : B ^ 2 < 2 * A ^ 2) :
    0 < A * sqrt (A ^ 2 + 3 * B ^ 2 / 2) - A ^ 2 - B ^ 2 / 2 := by
  have hB2 : 0 < B ^ 2 := by positivity
  have hlt : (A ^ 2 + B ^ 2 / 2) ^ 2 < (A * sqrt (A ^ 2 + 3 * B ^ 2 / 2)) ^ 2 := by
    rw [mul_pow, sq_sqrt (by positivity)]
    nlinarith [mul_pos hB2 (by linarith : (0:ℝ) < 2 * A ^ 2 - B ^ 2)]
  have := lt_of_pow_lt_pow_left₀ 2 (by positivity) hlt
  linarith

/-- At `z = 1/2` (`A = 1`, `B = √(n₁²+n₂²)` with `|n| = 1`) the coefficient is positive
whenever the transverse part is nonzero, so the maximum over `z` is positive. -/
theorem coeff_pos_half {n1 n2 nz : ℝ} (hn : n1 ^ 2 + n2 ^ 2 + nz ^ 2 = 1)
    (ht : 0 < n1 ^ 2 + n2 ^ 2) :
    0 < 1 * sqrt (1 ^ 2 + 3 * sqrt (n1 ^ 2 + n2 ^ 2) ^ 2 / 2) - 1 ^ 2
      - sqrt (n1 ^ 2 + n2 ^ 2) ^ 2 / 2 := by
  apply coeff_pos one_pos (by positivity)
  rw [sq_sqrt ht.le]; nlinarith [sq_nonneg nz]

/-- Two-sheet numerator bound: for `F ≥ 0`,
`|F√(F² + 3D²) - F² - D²| ≤ D²`, so `J(z,u)` vanishes continuously at `t = 0`. -/
theorem two_sheet_bound {F D : ℝ} (hF : 0 ≤ F) :
    |F * sqrt (F ^ 2 + 3 * D ^ 2) - F ^ 2 - D ^ 2| ≤ D ^ 2 := by
  have hs : F ≤ sqrt (F ^ 2 + 3 * D ^ 2) :=
    Real.le_sqrt_of_sq_le (by nlinarith [sq_nonneg D])
  have hup : F * sqrt (F ^ 2 + 3 * D ^ 2) ≤ F ^ 2 + 2 * D ^ 2 := by
    have h0 : 0 ≤ sqrt (F ^ 2 + 3 * D ^ 2) := sqrt_nonneg _
    have hsq : (F * sqrt (F ^ 2 + 3 * D ^ 2)) ^ 2 ≤ (F ^ 2 + 2 * D ^ 2) ^ 2 := by
      rw [mul_pow, sq_sqrt (by positivity)]; nlinarith [sq_nonneg (F * D), sq_nonneg D]
    exact (abs_le_of_sq_le_sq' hsq (by positivity)).2
  rw [abs_le]; constructor
  · nlinarith [mul_le_mul_of_nonneg_left hs hF]
  · linarith

/-- Mass-shell transverse radius: with `a = (E - p_z)/2` and `E² = m² + |p_⊥|² + p_z²`,
`4a(E - a) - m² = |p_⊥|²`. -/
theorem shell_radius {E pz m pperp2 : ℝ} (hE : E ^ 2 = m ^ 2 + pperp2 + pz ^ 2) :
    4 * ((E - pz) / 2) * (E - (E - pz) / 2) - m ^ 2 = pperp2 := by
  nlinarith [hE]

end FNE.PaperIII.Thm5
