import FNE.PaperIIIThm4Steps
import FNE.PaperIIIThm5
/-!
# Paper III, Theorem 5: finite steps of the transverse-resolution proof (S068)

The one-width identity `t² = 4z(1-z) - m²/E² - v²/x²` and its massless form `t² = r² - u²`;
the Gram split at `b = ∞`, `0 ≤ (λ+λ')√(λλ') - 2λλ' ≤ (λ-λ')²/4`; the IMS localization
identity `1 - ∑ χₖ(x)χₖ(y) = ½ ∑ (χₖ(x) - χₖ(y))²` and its `O(|y - y'|²/Q²)` bound for Lipschitz
cutoffs; `λ ≤ 2E`; the continuous vanishing `|J| ≤ 2n₂²t/√(2π)` at `t = 0`; and the cosine
preimage bound `(ψ - φ)² ≤ (π²/2)(cos φ - cos ψ)` on `[0, π]`. The circle moments, rank-two
bottom, zero-blur coefficient and shell radius are in `PaperIIIThm5`.

Not formalized: Schur tests, freezing and uniform-continuity errors, the sheet change of variables,
the limits `ℓ → 0`, `P → ∞`, `x → ∞`, and the sharpness packets.
-/

open Real

namespace FNE.PaperIII.Thm5Steps

/-- The one-width tail identity `t² = 4z(1-z) - m²/E² - v²/x²`, with `z = a/E`,
`a = (E - p_z)/2`, `t = |p₂|/E`, `v = ℓ p₁`, `x = ℓE`. -/
theorem t_sq_identity {E pz p1 p2 m l : ℝ} (hE : 0 < E) (hl : 0 < l)
    (hshell : E ^ 2 = m ^ 2 + p1 ^ 2 + p2 ^ 2 + pz ^ 2) :
    (p2 / E) ^ 2 = 4 * (((E - pz) / 2) / E) * (1 - ((E - pz) / 2) / E) - m ^ 2 / E ^ 2
      - (l * p1) ^ 2 / (l * E) ^ 2 := by
  field_simp
  nlinarith [hshell]

/-- Massless case, `v/x = u`: `t² = r² - u²` with `r² = 4z(1-z)`. -/
theorem massless_t_sq {E pz p1 p2 : ℝ} (hE : 0 < E) (hshell : E ^ 2 = p1 ^ 2 + p2 ^ 2 + pz ^ 2) :
    (p2 / E) ^ 2 = 4 * (((E - pz) / 2) / E) * (1 - ((E - pz) / 2) / E) - (p1 / E) ^ 2 := by
  field_simp
  nlinarith [hshell]

/-- The Gram split at `b = ∞`: `0 ≤ (λ+λ')√(λλ') - 2λλ' ≤ (λ - λ')²/4`. -/
theorem gram_remainder {lam lam' : ℝ} (h : 0 ≤ lam) (h' : 0 ≤ lam') :
    0 ≤ (lam + lam') * sqrt (lam * lam') - 2 * (lam * lam') ∧
      (lam + lam') * sqrt (lam * lam') - 2 * (lam * lam') ≤ (lam - lam') ^ 2 / 4 := by
  set a := sqrt lam; set b := sqrt lam'
  have ha : 0 ≤ a := sqrt_nonneg _
  have hb : 0 ≤ b := sqrt_nonneg _
  have e1 : lam = a ^ 2 := (sq_sqrt h).symm
  have e2 : lam' = b ^ 2 := (sq_sqrt h').symm
  have e3 : sqrt (lam * lam') = a * b := by rw [sqrt_mul h]
  rw [e3, e1, e2]
  constructor
  · nlinarith [sq_nonneg (a - b), mul_nonneg ha hb]
  · nlinarith [sq_nonneg (a - b), mul_nonneg ha hb, sq_nonneg (a + b), mul_nonneg (sq_nonneg (a - b)) (sq_nonneg (a - b))]

/-- IMS localization identity: for cutoffs with `∑ χₖ(x)² = 1`,
`1 - ∑ χₖ(x)χₖ(y) = ½ ∑ (χₖ(x) - χₖ(y))²`, the defect multiplier. -/
theorem ims_identity {ι α : Type*} (s : Finset ι) (χ : ι → α → ℝ)
    (hχ : ∀ x, ∑ k ∈ s, χ k x ^ 2 = 1) (x y : α) :
    1 - ∑ k ∈ s, χ k x * χ k y = (∑ k ∈ s, (χ k x - χ k y) ^ 2) / 2 := by
  have h : ∑ k ∈ s, (χ k x - χ k y) ^ 2 =
      ∑ k ∈ s, χ k x ^ 2 + ∑ k ∈ s, χ k y ^ 2 - 2 * ∑ k ∈ s, χ k x * χ k y := by
    rw [Finset.mul_sum, ← Finset.sum_add_distrib, ← Finset.sum_sub_distrib]
    exact Finset.sum_congr rfl fun k _ => by ring
  rw [h, hχ x, hχ y]; ring

/-- With `K` cutoffs each `L/Q`-Lipschitz, the defect multiplier is at most
`K L² |y - y'|² / (2Q²)`. -/
theorem ims_defect_bound {ι : Type*} (s : Finset ι) (χ : ι → ℝ → ℝ) {L Q : ℝ} (hQ : 0 < Q)
    (hlip : ∀ k ∈ s, ∀ x y, |χ k x - χ k y| ≤ L / Q * |x - y|) (x y : ℝ) :
    (∑ k ∈ s, (χ k x - χ k y) ^ 2) / 2 ≤ s.card * L ^ 2 * (x - y) ^ 2 / (2 * Q ^ 2) := by
  have hb : ∀ k ∈ s, (χ k x - χ k y) ^ 2 ≤ L ^ 2 * (x - y) ^ 2 / Q ^ 2 := by
    intro k hk
    have h1 := hlip k hk x y
    have h0 : 0 ≤ |χ k x - χ k y| := abs_nonneg _
    calc (χ k x - χ k y) ^ 2 = |χ k x - χ k y| ^ 2 := (sq_abs _).symm
      _ ≤ (L / Q * |x - y|) ^ 2 := pow_le_pow_left₀ h0 h1 2
      _ = L ^ 2 * (x - y) ^ 2 / Q ^ 2 := by rw [mul_pow, div_pow, sq_abs]; ring
  have := Finset.sum_le_sum hb
  rw [Finset.sum_const, nsmul_eq_mul] at this
  rw [div_le_div_iff₀ (by norm_num) (by positivity)]
  have hQ2 : 0 < Q ^ 2 := by positivity
  calc (∑ k ∈ s, (χ k x - χ k y) ^ 2) * (2 * Q ^ 2)
      ≤ (s.card * (L ^ 2 * (x - y) ^ 2 / Q ^ 2)) * (2 * Q ^ 2) :=
        mul_le_mul_of_nonneg_right this (by positivity)
    _ = s.card * L ^ 2 * (x - y) ^ 2 * 2 := by field_simp

/-- `λ ≤ 2E` for the null weight, used to bound the conjugated number kernel. -/
theorem nullWeight_le_two_energy {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V]
    (m : ℝ) {n : V} (hn : ‖n‖ ≤ 1) (p : V) :
    FNE.PaperIII.Thm4Steps.nullWeight m n p ≤ 2 * FNE.PaperIII.Thm4Steps.energy m p := by
  unfold FNE.PaperIII.Thm4Steps.nullWeight
  have h1 := neg_le_abs (inner ℝ n p)
  have h2 := abs_real_inner_le_norm n p
  have h3 : ‖n‖ * ‖p‖ ≤ ‖p‖ := by nlinarith [norm_nonneg p, norm_nonneg n]
  linarith [FNE.PaperIII.Thm4Steps.norm_le_energy m p]

/-- `J(z,u)` vanishes continuously at `t = 0`: with `D₀ = n₂ t`, `F ≥ 0`, `t > 0`,
`|2[F√(F²+3D₀²) - F² - D₀²]/(√(2π) t)| ≤ 2 n₂² t / √(2π)`. -/
theorem J_small {F n2 t : ℝ} (hF : 0 ≤ F) (ht : 0 < t) :
    |2 * (F * sqrt (F ^ 2 + 3 * (n2 * t) ^ 2) - F ^ 2 - (n2 * t) ^ 2) / (sqrt (2 * π) * t)|
      ≤ 2 * n2 ^ 2 * t / sqrt (2 * π) := by
  have hb := FNE.PaperIII.Thm5.two_sheet_bound (D := n2 * t) hF
  have hs : 0 < sqrt (2 * π) := sqrt_pos.mpr (by positivity)
  rw [abs_div, abs_mul, abs_of_pos (by positivity : (0:ℝ) < sqrt (2 * π) * t),
    abs_of_pos (by norm_num : (0:ℝ) < 2), div_le_div_iff₀ (by positivity) hs]
  have : 2 * |F * sqrt (F ^ 2 + 3 * (n2 * t) ^ 2) - F ^ 2 - (n2 * t) ^ 2| * sqrt (2 * π)
      ≤ 2 * (n2 * t) ^ 2 * sqrt (2 * π) := by
    have := mul_le_mul_of_nonneg_right hb hs.le; nlinarith
  nlinarith

/-- Cosine preimage bound: for `0 ≤ φ ≤ ψ ≤ π`, `(ψ - φ)² ≤ (π²/2)(cos φ - cos ψ)`. So an
interval of length `h` in cosine has angular preimage of length at most `π √(h/2)` per sheet. -/
theorem cos_preimage {φ ψ : ℝ} (h0 : 0 ≤ φ) (hle : φ ≤ ψ) (hpi : ψ ≤ π) :
    (ψ - φ) ^ 2 ≤ π ^ 2 / 2 * (cos φ - cos ψ) := by
  set d := (ψ - φ) / 2
  set c := (φ + ψ) / 2
  have hd0 : 0 ≤ d := by simp only [d]; linarith
  have hdpi : d ≤ π / 2 := by simp only [d]; linarith
  have e : cos φ - cos ψ = 2 * sin c * sin d := by
    rw [cos_sub_cos]
    have : (φ - ψ) / 2 = -d := by simp only [d]; ring
    rw [this, sin_neg]; ring
  have hsd : 2 / π * d ≤ sin d := mul_le_sin hd0 hdpi
  have hsd0 : 0 ≤ sin d := le_trans (by positivity) hsd
  have hsc : sin d ≤ sin c := by
    rcases le_or_gt c (π / 2) with hc | hc
    · exact sin_le_sin_of_le_of_le_pi_div_two (by linarith [pi_pos]) hc (by simp only [c, d]; linarith)
    · rw [← sin_pi_sub c]
      exact sin_le_sin_of_le_of_le_pi_div_two (by linarith [pi_pos]) (by linarith)
        (by simp only [c, d]; linarith)
  have hpi0 : 0 < π := pi_pos
  have key : 2 * (2 / π * d) ^ 2 ≤ cos φ - cos ψ := by
    rw [e]
    have h1 : (2 / π * d) ^ 2 ≤ sin d ^ 2 := pow_le_pow_left₀ (by positivity) hsd 2
    have h2 : sin d ^ 2 ≤ sin c * sin d := by nlinarith
    nlinarith
  have : (ψ - φ) ^ 2 = π ^ 2 / 2 * (2 * (2 / π * d) ^ 2) := by
    simp only [d]; field_simp
  rw [this]
  exact mul_le_mul_of_nonneg_left key (by positivity)

end FNE.PaperIII.Thm5Steps
