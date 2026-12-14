import FNE.PaperIVThm6Steps
/-!
# Paper IV, Theorem 7: the sharpness construction, exact steps (S074)

The lower estimate of Thm 7 is in `PaperIVThm7`. This file proves the exact steps of its
sharpness argument.

* `prof`, `prof_nonneg`, `prof_pos`, `prof_nonconst` : the limiting angular profile
  `f = 1 − n_z(1−2z₀) − 2√(z₀(1−z₀))(n₁ cos ϕ + n₂ sin ϕ)` is nonnegative for a unit direction,
  strictly positive whenever `n_z ≠ 1 − 2z₀`, and nonconstant when the direction has a nonzero
  transverse component and `0 < z₀ < 1` ("choose `z₀` so `f` is positive and nonconstant").
* `sym_kernel_form`, `exists_neg_direction` : the angular kernel `(f + f′)√(f f′)` is the symmetric
  product of `f^{1/2}` and `f^{3/2}`, with quadratic form `2⟨f^{1/2},φ⟩⟨f^{3/2},φ⟩`, which is
  strictly negative for a suitable `φ` once `f` is positive and nonconstant (on a finite set of
  angles; the continuum eigenvector is not formalized).
* `sharp_exponent`, `mix_scaling` : mixing with vacuum at probability `U Q^{-s}` gives deficit
  `U Q^{2-s}` and second moment `U Q^{4-s}`, and `(Q^{2-s})^{(4-s)/(2-s)} = Q^{4-s}`.

Not here: the Fourier concentration of the packet mean, the uniform convergence of the rescaled
kernel, and the graph bound on the second moment.
-/

noncomputable section

namespace FNE.PaperIV.Thm7Sharp

open Finset Real

/-- The angular kernel `a(x) b(y) + b(x) a(y)` has quadratic form `2 ⟨a,φ⟩⟨b,φ⟩`. -/
theorem sym_kernel_form {X : Type*} [Fintype X] (a b φ : X → ℝ) :
    ∑ x, ∑ y, φ x * (a x * b y + b x * a y) * φ y =
      2 * (∑ x, a x * φ x) * (∑ y, b y * φ y) := by
  have : ∀ x y, φ x * (a x * b y + b x * a y) * φ y =
      (a x * φ x) * (b y * φ y) + (b x * φ x) * (a y * φ y) := fun x y => by ring
  simp_rw [this, sum_add_distrib, ← mul_sum, ← sum_mul]
  ring

/-- For a positive nonconstant `f`, the vectors `f^{1/2}` and `f^{3/2}` give a direction with
`⟨f^{1/2},φ⟩ ⟨f^{3/2},φ⟩ < 0`, so the kernel `(f + f')√(f f')` has a strictly negative eigenvalue. -/
theorem exists_neg_direction {X : Type*} [Fintype X] [DecidableEq X] (f : X → ℝ)
    (hf : ∀ x, 0 < f x) {x y : X} (hxy : f x < f y) :
    ∃ φ : X → ℝ, (∑ z, √(f z) * φ z) * (∑ z, (f z * √(f z)) * φ z) < 0 := by
  have hx := hf x
  have hy := hf y
  have hne : x ≠ y := fun h => by rw [h] at hxy; exact lt_irrefl _ hxy
  set t := (f x / f y + 1) / 2 with ht
  have hr : f x / f y < 1 := (div_lt_one hy).2 hxy
  have ht1 : t < 1 := by rw [ht]; linarith
  have ht2 : f x < t * f y := by
    have : f x / f y < t := by rw [ht]; linarith
    rwa [div_lt_iff₀ hy] at this
  have sx : 0 < √(f x) := sqrt_pos.2 hx
  have sy : 0 < √(f y) := sqrt_pos.2 hy
  refine ⟨fun z => if z = x then (√(f x))⁻¹ else if z = y then -t * (√(f y))⁻¹ else 0, ?_⟩
  have e1 : ∑ z, √(f z) * (if z = x then (√(f x))⁻¹ else if z = y then -t * (√(f y))⁻¹ else 0)
      = 1 - t := by
    rw [Fintype.sum_eq_add x y hne]
    · simp [hne.symm, sx.ne']; field_simp; ring
    · intro z hz; simp [hz.1, hz.2]
  have e2 : ∑ z, (f z * √(f z)) * (if z = x then (√(f x))⁻¹ else if z = y then -t * (√(f y))⁻¹
      else 0) = f x - t * f y := by
    rw [Fintype.sum_eq_add x y hne]
    · simp [hne.symm, sx.ne']; field_simp; ring
    · intro z hz; simp [hz.1, hz.2]
  rw [e1, e2]
  exact mul_neg_of_pos_of_neg (by linarith) (by linarith)

/-- The limiting angular profile `f(ϕ) = 1 − n_z(1−2z₀) − 2√(z₀(1−z₀))(n₁ cos ϕ + n₂ sin ϕ)`. -/
def prof (nz n1 n2 z0 ϕ : ℝ) : ℝ :=
  1 - nz * (1 - 2 * z0) - 2 * √(z0 * (1 - z0)) * (n1 * cos ϕ + n2 * sin ϕ)

private lemma uv_unit {z0 : ℝ} (h0 : 0 ≤ z0) (h1 : z0 ≤ 1) :
    (1 - 2 * z0) ^ 2 + (2 * √(z0 * (1 - z0))) ^ 2 = 1 := by
  rw [mul_pow, sq_sqrt (by nlinarith)]; ring

private lemma w_sq (n1 n2 ϕ : ℝ) : (n1 * cos ϕ + n2 * sin ϕ) ^ 2 ≤ n1 ^ 2 + n2 ^ 2 := by
  nlinarith [sq_nonneg (n1 * sin ϕ - n2 * cos ϕ), sin_sq_add_cos_sq ϕ]

/-- For a unit direction the profile is nonnegative. -/
theorem prof_nonneg {nz n1 n2 z0 : ℝ} (hn : nz ^ 2 + n1 ^ 2 + n2 ^ 2 = 1) (h0 : 0 ≤ z0)
    (h1 : z0 ≤ 1) (ϕ : ℝ) : 0 ≤ prof nz n1 n2 z0 ϕ := by
  unfold prof
  have huv := uv_unit h0 h1
  have hw := w_sq n1 n2 ϕ
  set u := 1 - 2 * z0
  set v := 2 * √(z0 * (1 - z0))
  set w := n1 * cos ϕ + n2 * sin ϕ
  nlinarith [sq_nonneg (nz - u), sq_nonneg (w - v)]

/-- It is strictly positive unless `n_z = 1 − 2 z₀`: "choose `z₀` so `f` is positive". -/
theorem prof_pos {nz n1 n2 z0 : ℝ} (hn : nz ^ 2 + n1 ^ 2 + n2 ^ 2 = 1) (h0 : 0 ≤ z0)
    (h1 : z0 ≤ 1) (hz : nz ≠ 1 - 2 * z0) (ϕ : ℝ) : 0 < prof nz n1 n2 z0 ϕ := by
  rcases (prof_nonneg hn h0 h1 ϕ).lt_or_eq with h | h
  · exact h
  · exfalso
    unfold prof at h
    have huv := uv_unit h0 h1
    have hw := w_sq n1 n2 ϕ
    set u := 1 - 2 * z0
    set v := 2 * √(z0 * (1 - z0))
    set w := n1 * cos ϕ + n2 * sin ϕ
    have : (nz - u) ^ 2 + (w - v) ^ 2 ≤ 0 := by nlinarith
    have : (nz - u) ^ 2 = 0 := by nlinarith [sq_nonneg (nz - u), sq_nonneg (w - v)]
    exact hz (by nlinarith [sq_nonneg (nz - u)])

/-- With a nonzero transverse component and `0 < z₀ < 1` the profile is nonconstant. -/
theorem prof_nonconst {nz n1 n2 z0 : ℝ} (hperp : n1 ≠ 0 ∨ n2 ≠ 0) (h0 : 0 < z0) (h1 : z0 < 1) :
    ∃ ϕ ψ, prof nz n1 n2 z0 ϕ ≠ prof nz n1 n2 z0 ψ := by
  have hv : 0 < √(z0 * (1 - z0)) := sqrt_pos.2 (by nlinarith)
  rcases hperp with h | h
  · refine ⟨0, π, ?_⟩
    unfold prof; simp; intro hc
    have : 4 * √(z0 * (1 - z0)) * n1 = 0 := by linarith
    rcases mul_eq_zero.1 this with h' | h'
    · nlinarith
    · exact h h'
  · refine ⟨π / 2, -(π / 2), ?_⟩
    unfold prof; simp; intro hc
    have : 4 * √(z0 * (1 - z0)) * n2 = 0 := by linarith
    rcases mul_eq_zero.1 this with h' | h'
    · nlinarith
    · exact h h'

/-- Sharpness exponents: a deficit of order `Q^{2-s}` and variance of order `Q^{4-s}` give
`Var ∼ D^{(4-s)/(2-s)}`. -/
theorem sharp_exponent {Q s : ℝ} (hQ : 0 < Q) (hs : s < 2) :
    (Q ^ (2 - s)) ^ ((4 - s) / (2 - s)) = Q ^ (4 - s) := by
  rw [← rpow_mul hQ.le]
  congr 1
  field_simp [show (2 - s) ≠ 0 by linarith]

/-- Mixing with vacuum at probability `U Q^{-s}`: `U Q^{-s} Q² = U Q^{2-s}` and
`U Q^{-s} Q⁴ = U Q^{4-s}`. -/
theorem mix_scaling {Q s U : ℝ} (hQ : 0 < Q) :
    U * Q ^ (-s) * Q ^ (2 : ℝ) = U * Q ^ (2 - s) ∧
      U * Q ^ (-s) * Q ^ (4 : ℝ) = U * Q ^ (4 - s) := by
  constructor <;>
  · rw [mul_assoc, ← rpow_add hQ]; ring_nf

end FNE.PaperIV.Thm7Sharp
