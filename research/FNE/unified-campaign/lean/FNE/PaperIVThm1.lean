import FNE.PaperIVProp8

/-!
# Paper IV, Theorem 1 (elementary steps, S059)

For the free energy `E_p = √(m² + |p|²)` and the derivative multiplier
`λ_p = E_p - n·p` with `|n| = 1`: `E` is 1-Lipschitz, `|E_p - E_q| ≤ |p + q|`,
the segment between `p` and `q` stays at energy `≥ (E_p+E_q)/4` when
`|p - q| ≤ (E_p+E_q)/4`, `λ ≥ 0`, `|λ_p - λ_q| ≤ 2|p - q|`, the gradient identity
`|p/E - n|² = 2λ/E - m²/E²` and its consequence `|∇√λ|² ≤ 1/(2E)`, and the far
region of the remainder `½(√λ_p - √λ_q)² ≤ 4|p-q|²/(E_p+E_q)`.

Not formalized: the near-region mean-value step (needs the regularised square
root), the surface-measure density `2πPQ/|z|`, the Hilbert–Schmidt and Young
estimates, the spatial Gram matrix limit, and the neutral pair packet.
-/

open FNE.PaperIV.Thm5

namespace FNE.PaperIV.Thm1

section Normed
variable {V : Type*} [NormedAddCommGroup V] [NormedSpace ℝ V]



/-- The free energy is 1-Lipschitz in momentum: `|E_p - E_q| ≤ |p - q|`. -/
theorem En_lip (m : ℝ) (p q : V) : |En m p - En m q| ≤ ‖p - q‖ := by
  set a := ‖p‖; set b := ‖q‖
  have ha : 0 ≤ a := norm_nonneg _
  have hb : 0 ≤ b := norm_nonneg _
  set s := En m p; set t := En m q
  have hs : 0 ≤ s := Real.sqrt_nonneg _
  have ht : 0 ≤ t := Real.sqrt_nonneg _
  have hs2 : s ^ 2 = m ^ 2 + a ^ 2 := En_sq m p
  have ht2 : t ^ 2 = m ^ 2 + b ^ 2 := En_sq m q
  have hst : m ^ 2 + a * b ≤ s * t := by
    have h1 : (m ^ 2 + a * b) ^ 2 ≤ (s * t) ^ 2 := by
      rw [mul_pow, hs2, ht2]; nlinarith [sq_nonneg (m * (a - b))]
    exact le_trans (le_abs_self _) (by
      have h2 : |m ^ 2 + a * b| ≤ |s * t| := sq_le_sq.mp h1
      rwa [abs_of_nonneg (mul_nonneg hs ht)] at h2)
  have hsq : (s - t) ^ 2 ≤ (a - b) ^ 2 := by nlinarith
  have h3 : |s - t| ≤ |a - b| := sq_le_sq.mp hsq
  exact h3.trans (abs_norm_sub_norm_le p q)

/-- `|E_p - E_q| ≤ |p + q|` (used for the active transfer in the necessity step). -/
theorem En_diff_le_sum (m : ℝ) (p q : V) : |En m p - En m q| ≤ ‖p + q‖ := by
  have h : En m q = En m (-q) := by simp [En]
  rw [h]
  simpa using En_lip m p (-q)

/-- Segment energies: if `|p - q| ≤ (E_p + E_q)/4`, every point of the segment has
energy at least `(E_p + E_q)/4`. -/
theorem segment_energy (m : ℝ) (p q : V) (hd : ‖p - q‖ ≤ (En m p + En m q) / 4)
    {t : ℝ} (ht0 : 0 ≤ t) (ht1 : t ≤ 1) :
    (En m p + En m q) / 4 ≤ En m (q + t • (p - q)) := by
  set r := q + t • (p - q)
  have hrp : ‖r - p‖ ≤ ‖p - q‖ := by
    have : r - p = (1 - t) • (q - p) := by simp only [r]; module
    rw [this, norm_smul, Real.norm_eq_abs, abs_of_nonneg (by linarith), norm_sub_rev]
    nlinarith [norm_nonneg (p - q)]
  have hrq : ‖r - q‖ ≤ ‖p - q‖ := by
    have : r - q = t • (p - q) := by simp only [r]; abel
    rw [this, norm_smul, Real.norm_eq_abs, abs_of_nonneg ht0]
    nlinarith [norm_nonneg (p - q)]
  have h1 := (abs_le.mp (En_lip m r p)).1
  have h2 := (abs_le.mp (En_lip m r q)).1
  linarith

/-- `(√a - √b)² ≤ |a - b|` for `a, b ≥ 0`. -/
theorem sqrt_sub_sq_le {a b : ℝ} (ha : 0 ≤ a) (hb : 0 ≤ b) :
    (Real.sqrt a - Real.sqrt b) ^ 2 ≤ |a - b| := by
  have hsa := Real.sq_sqrt ha
  have hsb := Real.sq_sqrt hb
  have h0a := Real.sqrt_nonneg a
  have h0b := Real.sqrt_nonneg b
  have e : a - b = (Real.sqrt a - Real.sqrt b) * (Real.sqrt a + Real.sqrt b) := by
    nlinarith
  rw [e, abs_mul, abs_of_nonneg (by positivity : 0 ≤ Real.sqrt a + Real.sqrt b), sq]
  have hx : Real.sqrt a - Real.sqrt b ≤ |Real.sqrt a - Real.sqrt b| := le_abs_self _
  have hy : |Real.sqrt a - Real.sqrt b| ≤ Real.sqrt a + Real.sqrt b := by
    rw [abs_le]; constructor <;> linarith
  have hz : 0 ≤ |Real.sqrt a - Real.sqrt b| := abs_nonneg _
  nlinarith [abs_mul_abs_self (Real.sqrt a - Real.sqrt b)]

end Normed

section Inner
variable {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V]

/-- The derivative multiplier `λ_p = E_p - n·p`. -/
noncomputable def lam (m : ℝ) (n p : V) : ℝ := En m p - inner ℝ n p

theorem lam_nonneg (m : ℝ) {n : V} (hn : ‖n‖ = 1) (p : V) : 0 ≤ lam m n p := by
  unfold lam
  have h1 := real_inner_le_norm n p
  rw [hn, one_mul] at h1
  have := norm_le_En m p
  linarith

/-- `|λ_p - λ_q| ≤ 2|p - q|`. -/
theorem lam_lip (m : ℝ) {n : V} (hn : ‖n‖ = 1) (p q : V) :
    |lam m n p - lam m n q| ≤ 2 * ‖p - q‖ := by
  unfold lam
  have h1 := En_lip m p q
  have h2 := abs_real_inner_le_norm n (p - q)
  rw [hn, one_mul, inner_sub_right] at h2
  have e : En m p - inner ℝ n p - (En m q - inner ℝ n q)
      = (En m p - En m q) - (inner ℝ n p - inner ℝ n q) := by ring
  rw [e]
  calc _ ≤ |En m p - En m q| + |inner ℝ n p - inner ℝ n q| := abs_sub _ _
    _ ≤ ‖p - q‖ + ‖p - q‖ := add_le_add h1 h2
    _ = 2 * ‖p - q‖ := by ring

/-- Gradient identity: `|p/E - n|² = 2λ/E - m²/E²` for unit `n`. -/
theorem grad_identity (m : ℝ) {n : V} (hn : ‖n‖ = 1) (p : V) (hE : 0 < En m p) :
    ‖(1 / En m p) • p - n‖ ^ 2 = 2 * lam m n p / En m p - m ^ 2 / En m p ^ 2 := by
  have hsq := En_sq m p
  rw [@norm_sub_sq_real, norm_smul, inner_smul_left, hn, real_inner_comm]
  simp only [Real.norm_eq_abs, conj_trivial]
  rw [abs_of_pos (by positivity : 0 < 1 / En m p)]
  unfold lam
  field_simp
  linear_combination (-1 : ℝ) * hsq

/-- Hence `|∇√λ|² = |p/E - n|²/(4λ) ≤ 1/(2E)` wherever `λ > 0`. -/
theorem grad_sqrt_bound (m : ℝ) {n : V} (hn : ‖n‖ = 1) (p : V) (hE : 0 < En m p)
    (hl : 0 < lam m n p) :
    ‖(1 / En m p) • p - n‖ ^ 2 / (4 * lam m n p) ≤ 1 / (2 * En m p) := by
  rw [grad_identity m hn p hE, div_le_div_iff₀ (by positivity) (by positivity)]
  have : 0 ≤ m ^ 2 / En m p ^ 2 := by positivity
  have e : (2 * lam m n p / En m p) * (2 * En m p) = 4 * lam m n p := by
    field_simp; norm_num
  nlinarith [mul_nonneg this (by positivity : (0 : ℝ) ≤ 2 * En m p)]

/-- Far region of the remainder: if `|p - q| > (E_p + E_q)/4` then
`R = ½(√λ_p - √λ_q)² ≤ 4|p - q|²/(E_p + E_q)`. -/
theorem far_remainder (m : ℝ) {n : V} (hn : ‖n‖ = 1) (p q : V)
    (hS : 0 < En m p + En m q) (hfar : (En m p + En m q) / 4 < ‖p - q‖) :
    (Real.sqrt (lam m n p) - Real.sqrt (lam m n q)) ^ 2 / 2
      ≤ 4 * ‖p - q‖ ^ 2 / (En m p + En m q) := by
  have h1 := sqrt_sub_sq_le (lam_nonneg m hn p) (lam_nonneg m hn q)
  have h2 := lam_lip m hn p q
  rw [le_div_iff₀ hS]
  have hd : 0 ≤ ‖p - q‖ := norm_nonneg _
  nlinarith

end Inner

end FNE.PaperIV.Thm1
