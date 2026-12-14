import FNE.PaperIVThm6
/-
# Paper IV, Theorem 5: the kinematic steps

Paper IV (draft 2.5) Thm 5 builds a sampler from spacelike Fourier copies, centered at
±(Ω_j, z_j e) with z_j = Ω_j + δ, D = L∗ + √(L∗² − m²), δ = D + √2 R, each supported on a
Euclidean four-ball of radius R. This file proves the exact kinematic claims of the proof, in any
real normed space of momenta.

* `transition_bound` : for a normal transition q → p, |p − q| − |E_p − E_q| ≤ E_q + |q|.
* `cap_bound` : if E_q ≤ L∗ then E_q + |q| ≤ D.
* `copy_spacelike` : strictly inside a copy ball, |K| − |ν| > δ − √2 R (= D).
* `no_transition` : hence no capped input (E_q ≤ L∗) reaches either copy ball: "the extra copies
  annihilate every such input".
* `pair_timelike` : pair points ±(E_p + E_q, p + q) satisfy |K| ≤ |ν|, so the copies never touch
  the pair kernel.
* `q0_solve`, `q0_energy` : the input packet q₀ = −a e with E + a = s has the closed form
  a = (s² − m²)/(2s), E = (s² + m²)/(2s); at s = D its energy is exactly L∗, and at s = D + ε it is at
  most L∗ + ε/2, so E_{q₀} < L once ε < 2(L − L∗).
* `copy_hit` : with x = (δ − D − ε)/2 and p = (Ω + E_{q₀} + x)e, if 0 < ε < 2√2 R then for all large
  Ω the displacement of (E_p − E_{q₀}, p − q₀) from (Ω, (Ω + δ)e) lies strictly inside radius R.
  The window 0 < ε < 2√2 R is exactly the condition |R − ε/√2| < R, so the paper's constraint is
  the right one (with δ = D + √2 R).

Not here: the Fourier construction of the sampler, the boundedness of the base from capped
subspaces, the lower bound of the number amplitude on the output balls and the divergence of the
summed norm, the neutral-sector threshold, and the Gaussian time-smoothing limit.
-/


noncomputable section

namespace FNE.PaperIV.Thm5

section Kin
variable {V : Type*} [NormedAddCommGroup V] [NormedSpace ℝ V]

/-- Free energy E(p) = √(m² + |p|²). -/
def En (m : ℝ) (p : V) : ℝ := √(m ^ 2 + ‖p‖ ^ 2)

lemma norm_le_En (m : ℝ) (p : V) : ‖p‖ ≤ En m p :=
  Real.le_sqrt_of_sq_le (by nlinarith [sq_nonneg m])

lemma En_sq (m : ℝ) (p : V) : En m p ^ 2 = m ^ 2 + ‖p‖ ^ 2 :=
  Real.sq_sqrt (by positivity)

/-- **Kinematic bound for a normal transition q → p:** |p − q| − |E_p − E_q| ≤ E_q + |q|. -/
lemma transition_bound (m : ℝ) (p q : V) :
    ‖p - q‖ - |En m p - En m q| ≤ En m q + ‖q‖ := by
  have h1 := norm_sub_le p q
  have hp := norm_le_En m p
  have hq0 : 0 ≤ ‖q‖ := norm_nonneg q
  rcases le_total (En m q) (En m p) with h | h
  · rw [abs_of_nonneg (by linarith)]; linarith
  · rw [abs_of_nonpos (by linarith)]; linarith

/-- Under the cap E_q ≤ L∗: E_q + |q| ≤ D = L∗ + √(L∗² − m²). -/
lemma cap_bound {m Ls : ℝ} (q : V) (hq : En m q ≤ Ls) :
    En m q + ‖q‖ ≤ Ls + √(Ls ^ 2 - m ^ 2) := by
  have hE0 : 0 ≤ En m q := Real.sqrt_nonneg _
  have hq2 : ‖q‖ ^ 2 ≤ Ls ^ 2 - m ^ 2 := by
    have := En_sq m q
    nlinarith
  have : ‖q‖ ≤ √(Ls ^ 2 - m ^ 2) := Real.le_sqrt_of_sq_le hq2
  linarith

/-- Points strictly inside a copy ball of radius R about (Ω, (Ω+δ)e) are spacelike by more than
δ − √2 R: |K| − |ν| > δ − √2 R. -/
lemma copy_spacelike {Ω δ R ν : ℝ} {K e : V} (hΩ : 0 ≤ Ω) (hδ : 0 ≤ δ) (hR : 0 ≤ R) (he : ‖e‖ = 1)
    (hin : (ν - Ω) ^ 2 + ‖K - (Ω + δ) • e‖ ^ 2 < R ^ 2) :
    δ - √2 * R < ‖K‖ - |ν| := by
  set a := |ν - Ω|
  set b := ‖K - (Ω + δ) • e‖
  have ha0 : 0 ≤ a := abs_nonneg _
  have hb0 : 0 ≤ b := norm_nonneg _
  have hab : a + b < √2 * R := by
    have h2 : (a + b) ^ 2 < (√2 * R) ^ 2 := by
      rw [mul_pow, Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 2)]
      have : a ^ 2 = (ν - Ω) ^ 2 := sq_abs _
      nlinarith [sq_nonneg (a - b)]
    exact lt_of_pow_lt_pow_left₀ 2 (by positivity) h2
  have hK : (Ω + δ) - b ≤ ‖K‖ := by
    have h := norm_sub_norm_le ((Ω + δ) • e) ((Ω + δ) • e - K)
    rw [norm_smul, he, Real.norm_eq_abs, abs_of_nonneg (by linarith), mul_one, sub_sub_cancel,
      norm_sub_rev] at h
    linarith
  have hν : |ν| ≤ Ω + a := by
    have := abs_sub_abs_le_abs_sub ν Ω
    rw [abs_of_nonneg hΩ] at this
    linarith
  linarith

variable (m Ls Ω R : ℝ) (e : V)

/-- **The extra copies annihilate every capped input.** With D = L∗ + √(L∗² − m²) and
δ = D + √2 R, no normal transition q → p with E_q ≤ L∗ has (E_p − E_q, p − q) strictly inside a
copy ball about ±(Ω, (Ω + δ)e). -/
theorem no_transition (hΩ : 0 ≤ Ω) (hR : 0 ≤ R) (he : ‖e‖ = 1) (hLs : 0 ≤ Ls)
    (p q : V) (hq : En m q ≤ Ls) :
    let δ := Ls + √(Ls ^ 2 - m ^ 2) + √2 * R
    ¬ ((En m p - En m q - Ω) ^ 2 + ‖(p - q) - (Ω + δ) • e‖ ^ 2 < R ^ 2) ∧
    ¬ ((En m p - En m q + Ω) ^ 2 + ‖(p - q) + (Ω + δ) • e‖ ^ 2 < R ^ 2) := by
  intro δ
  have hδ : 0 ≤ δ := by positivity
  have hA := transition_bound m p q
  have hB := cap_bound q hq
  constructor
  · intro hin
    have := copy_spacelike hΩ hδ hR he hin
    simp only [δ] at this
    linarith
  · intro hin
    have hin' : (-(En m p - En m q) - Ω) ^ 2 + ‖-(p - q) - (Ω + δ) • e‖ ^ 2 < R ^ 2 := by
      have e1 : (-(En m p - En m q) - Ω) ^ 2 = (En m p - En m q + Ω) ^ 2 := by ring
      have e2 : -(p - q) - (Ω + δ) • e = -((p - q) + (Ω + δ) • e) := by abel
      rw [e1, e2, norm_neg]; exact hin
    have := copy_spacelike hΩ hδ hR he hin'
    rw [norm_neg, abs_neg] at this
    simp only [δ] at this
    linarith

/-- Pair creation and annihilation points (±(E_p + E_q), ±(p + q)) are never spacelike, so the
copies do not touch the pair kernel. -/
lemma pair_timelike (p q : V) : ‖p + q‖ - |En m p + En m q| ≤ 0 := by
  have := norm_add_le p q
  have hp := norm_le_En m p
  have hq := norm_le_En m q
  rw [abs_of_nonneg (by linarith [norm_nonneg p, norm_nonneg q])]
  linarith

end Kin

section Lower

/-- Closed form for the input packet: for s > 0, a = (s² − m²)/(2s) and E = (s² + m²)/(2s)
satisfy E + a = s and E² = m² + a². -/
lemma q0_solve {m s : ℝ} (hs : 0 < s) :
    (s ^ 2 + m ^ 2) / (2 * s) + (s ^ 2 - m ^ 2) / (2 * s) = s ∧
      ((s ^ 2 + m ^ 2) / (2 * s)) ^ 2 = m ^ 2 + ((s ^ 2 - m ^ 2) / (2 * s)) ^ 2 := by
  constructor <;> field_simp <;> ring

/-- At s = D the packet energy is exactly L∗, and it grows at most like ε/2 above D. -/
lemma q0_energy {m Ls ε : ℝ} (hm : 0 ≤ m) (hmL : m < Ls) (hε : 0 ≤ ε) :
    let D := Ls + √(Ls ^ 2 - m ^ 2)
    (D ^ 2 + m ^ 2) / (2 * D) = Ls ∧
      ((D + ε) ^ 2 + m ^ 2) / (2 * (D + ε)) ≤ Ls + ε / 2 := by
  intro D
  have hk := Real.sq_sqrt (by nlinarith : (0 : ℝ) ≤ Ls ^ 2 - m ^ 2)
  have hk0 := Real.sqrt_nonneg (Ls ^ 2 - m ^ 2)
  have hD : 0 < D := by simp only [D]; linarith
  have h1 : (D ^ 2 + m ^ 2) / (2 * D) = Ls := by
    rw [div_eq_iff (by positivity)]
    simp only [D]; nlinarith
  refine ⟨h1, ?_⟩
  have hDe : 0 < D + ε := by linarith
  rw [div_le_iff₀ (by positivity)]
  have h1' : D ^ 2 + m ^ 2 = Ls * (2 * D) := by rw [div_eq_iff (by positivity)] at h1; exact h1
  nlinarith [sq_nonneg ε, mul_nonneg hε hm, mul_nonneg hε (sq_nonneg m)]

/-- **The output ball is hit for large Ω.** Let q₀ = −a e with E_{q₀} + a = D + ε,
δ = D + √2 R, x = (δ − D − ε)/2 and p = (Ω + E_{q₀} + x) e. If 0 < ε < 2√2 R then for all large Ω
the displacement of (E_p − E_{q₀}, p − q₀) from the copy center (Ω, (Ω + δ) e) lies strictly inside
radius R. Along e everything is scalar: the displacement is (E_p − |p| + x, −x). -/
theorem copy_hit {m a Eq D R ε : ℝ} (hm : 0 ≤ m) (hEq : 0 ≤ Eq) (hsum : Eq + a = D + ε)
    (hε : 0 < ε) (hεR : ε < 2 * √2 * R) :
    ∃ Ω₀ : ℝ, ∀ Ω ≥ Ω₀,
      let x := (D + √2 * R - D - ε) / 2
      let P := Ω + Eq + x
      (√(m ^ 2 + P ^ 2) - Eq - Ω) ^ 2 + (P + a - (Ω + (D + √2 * R))) ^ 2 < R ^ 2 := by
  set x := (D + √2 * R - D - ε) / 2 with hx
  have hs2 := Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 2)
  have hs0 : 0 < √2 := by positivity
  have hR : 0 < R := by
    by_contra h; push Not at h
    nlinarith [mul_nonneg hs0.le (neg_nonneg.2 h)]
  -- 2x² < R²
  have hx2 : 2 * x ^ 2 < R ^ 2 := by
    have : 2 * x ^ 2 = (R - ε / √2) ^ 2 := by
      simp only [hx]; field_simp; nlinarith [hs2]
    rw [this]
    have h1 : 0 < ε / √2 := div_pos hε hs0
    have h2 : ε / √2 < 2 * R := by
      rw [div_lt_iff₀ hs0]; nlinarith [hs2]
    nlinarith
  set η := √(R ^ 2 - x ^ 2) - |x|
  have hη : 0 < η := by
    have hax : |x| ^ 2 = x ^ 2 := sq_abs x
    have : |x| < √(R ^ 2 - x ^ 2) := by
      rw [Real.lt_sqrt (abs_nonneg x)]; nlinarith
    simp only [η]; linarith
  refine ⟨2 * m ^ 2 / η + 1 + |x|, fun Ω hΩ => ?_⟩
  intro x' P
  have hxx : x' = x := rfl
  set P := Ω + Eq + x
  have hP : 2 * m ^ 2 / η + 1 ≤ P := by
    have := neg_abs_le x
    simp only [P]; linarith
  have hP0 : 0 < P := by
    have : 0 ≤ 2 * m ^ 2 / η := by positivity
    linarith
  set t := √(m ^ 2 + P ^ 2) - P
  have hS := Real.sq_sqrt (by positivity : (0 : ℝ) ≤ m ^ 2 + P ^ 2)
  have hSP : P ≤ √(m ^ 2 + P ^ 2) := Real.le_sqrt_of_sq_le (by nlinarith [sq_nonneg m])
  have ht0 : 0 ≤ t := by simp only [t]; linarith
  have htm : t * (√(m ^ 2 + P ^ 2) + P) = m ^ 2 := by
    simp only [t]; linear_combination hS
  have ht : t < η := by
    have h1 : t * P ≤ m ^ 2 := by nlinarith
    have h2 : m ^ 2 / P ≤ m ^ 2 / (2 * m ^ 2 / η + 1) :=
      div_le_div_of_nonneg_left (sq_nonneg m) (by positivity) hP
    have h3 : m ^ 2 / (2 * m ^ 2 / η + 1) < η := by
      rw [div_lt_iff₀ (by positivity)]
      have : η * (2 * m ^ 2 / η) = 2 * m ^ 2 := by field_simp
      nlinarith
    have h4 : t ≤ m ^ 2 / P := by rw [le_div_iff₀ hP0]; linarith
    linarith
  have e1 : √(m ^ 2 + P ^ 2) - Eq - Ω = t + x := by simp only [t, P]; ring
  have e2 : P + a - (Ω + (D + √2 * R)) = -x := by
    simp only [P, hx]; linarith
  rw [e1, e2]
  have hR2 : x ^ 2 + (|x| + η) ^ 2 = R ^ 2 := by
    have hq := Real.sq_sqrt (by nlinarith : (0 : ℝ) ≤ R ^ 2 - x ^ 2)
    have h' : |x| + η = √(R ^ 2 - x ^ 2) := by simp only [η]; ring
    rw [h', hq]; ring
  have hb : (t + x) ^ 2 ≤ (|x| + t) ^ 2 := by
    nlinarith [abs_nonneg x, le_abs_self x, neg_abs_le x, sq_abs x]
  have hc : (|x| + t) ^ 2 < (|x| + η) ^ 2 := by
    have := abs_nonneg x
    nlinarith
  nlinarith

end Lower

end FNE.PaperIV.Thm5
