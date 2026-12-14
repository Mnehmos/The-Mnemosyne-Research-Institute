import FNE.PaperIIThm4Finite
import Mathlib.Analysis.Matrix.Order
import Mathlib.Analysis.InnerProductSpace.GramMatrix
/-!
# Paper II, Theorem 4: remaining finite steps (S063)

Draft 2.5, Section 7. Complements `PaperIIThm4Finite` (Nyström comparison, monotone second
quantization, compression remainder and the bracket).

* `diag_after_K`, `pos_add_neg`: adding `K = 4(S₋|u⟩⟨u| ⊕ S₊|v⟩⟨v|)` turns the diagonal
  coefficients `4S, −4S` into `4S₊, 4S₋ ≥ 0`, and `S₊ + S₋ = |S|`.
* `reg_identity`: `1 − M(MᴴM+η)⁻¹Mᴴ = η(MMᴴ+η)⁻¹`, positive semidefinite for `η > 0`.
* `reg_nystrom_order`: with `P = RᴴR`, the regularised comparison
  `Rᴴ M(MᴴM+η)⁻¹Mᴴ R` lies between `0` and `P` (the paper's "this preserves order").
* `geometric_bin`, `bin_ratio_le`: every energy `≥ s` lies in a bin `[s(1+ε)^k, s(1+ε)^{k+1})`,
  and rounding down loses at most a factor `1+ε`.
* `rounding_cost`: rounding lowers the kinetic sum, and the original exceeds the rounded sum by
  at most `N a + ε W` (the paper's `r a + ε‖W_D‖`).
* `gram_root`, `packets_in_Cr`: any `r` packets have the Gram matrix of the columns of `√G`
  in `ℂʳ`, also when ranks drop.
-/

open Matrix ComplexOrder MatrixOrder

namespace FNE.PaperII.Thm4Steps

/-! ### Extracting a positive one-particle operator -/

/-- The two diagonal coefficients `4S` and `-4S` become `4S₊` and `4S₋` after adding
`K = 4(S₋|u⟩⟨u| ⊕ S₊|v⟩⟨v|)`; both are nonnegative. -/
theorem diag_after_K (S : ℝ) :
    4 * S + 4 * max (-S) 0 = 4 * max S 0 ∧ -4 * S + 4 * max S 0 = 4 * max (-S) 0 ∧
      0 ≤ 4 * max S 0 ∧ 0 ≤ 4 * max (-S) 0 := by
  refine ⟨?_, ?_, by positivity, by positivity⟩ <;>
  rcases le_total 0 S with h | h <;> simp [max_eq_left, max_eq_right, h] <;> linarith

/-- `S₊ + S₋ = |S|`: the trace of `K` is the subtraction `4C` built from `|S|`-weighted rows. -/
theorem pos_add_neg (S : ℝ) : max S 0 + max (-S) 0 = |S| := by
  rcases le_total 0 S with h | h
  · rw [max_eq_left h, max_eq_right (by linarith), abs_of_nonneg h]; ring
  · rw [max_eq_right h, max_eq_left (by linarith), abs_of_nonpos h]; ring

/-! ### Regularised Nyström operator -/

/-- **Regularised Moore–Penrose step.** For any `M` and `η > 0`,
`1 - M (MᴴM + η)⁻¹ Mᴴ = η (MMᴴ + η)⁻¹`, which is positive semidefinite. -/
theorem reg_identity {m n : Type*} [Fintype m] [Fintype n] [DecidableEq m] [DecidableEq n]
    (M : Matrix m n ℂ) {η : ℝ} (hη : 0 < η) :
    1 - M * (Mᴴ * M + (η : ℂ) • 1)⁻¹ * Mᴴ = (η : ℂ) • (M * Mᴴ + (η : ℂ) • 1)⁻¹ ∧
      (1 - M * (Mᴴ * M + (η : ℂ) • 1)⁻¹ * Mᴴ).PosSemidef := by
  have hηc : (0 : ℂ) < (η : ℂ) := Complex.zero_lt_real.mpr hη
  have hA : (Mᴴ * M + (η : ℂ) • 1).PosDef :=
    PosDef.posSemidef_add (posSemidef_conjTranspose_mul_self M) (PosDef.one.smul hηc)
  have hB : (M * Mᴴ + (η : ℂ) • 1).PosDef :=
    PosDef.posSemidef_add (posSemidef_self_mul_conjTranspose M) (PosDef.one.smul hηc)
  set A := Mᴴ * M + (η : ℂ) • 1
  set B := M * Mᴴ + (η : ℂ) • 1
  have hAd : IsUnit A.det := (isUnit_iff_isUnit_det A).mp hA.isUnit
  have hBd : IsUnit B.det := (isUnit_iff_isUnit_det B).mp hB.isUnit
  have push : B * M = M * A := by
    simp only [A, B, Matrix.add_mul, Matrix.mul_add, Matrix.mul_assoc, Matrix.smul_mul,
      Matrix.mul_smul, Matrix.one_mul, Matrix.mul_one]
  have push' : M * A⁻¹ = B⁻¹ * M := by
    calc M * A⁻¹ = B⁻¹ * B * M * A⁻¹ := by rw [nonsing_inv_mul B hBd, Matrix.one_mul]
      _ = B⁻¹ * (M * A) * A⁻¹ := by rw [← push, Matrix.mul_assoc B⁻¹]
      _ = B⁻¹ * M := by rw [Matrix.mul_assoc, Matrix.mul_assoc, mul_nonsing_inv A hAd,
            Matrix.mul_one]
  have key : 1 - M * A⁻¹ * Mᴴ = (η : ℂ) • B⁻¹ := by
    rw [push', Matrix.mul_assoc]
    have : M * Mᴴ = B - (η : ℂ) • 1 := by simp [B]
    rw [this, Matrix.mul_sub, nonsing_inv_mul B hBd, Matrix.mul_smul, Matrix.mul_one]
    abel
  refine ⟨key, ?_⟩
  rw [key]
  exact hB.inv.posSemidef.smul hηc.le

/-- **Order is preserved.** With `P = RᴴR` and the regularised comparison
`L_η = Rᴴ M (MᴴM + η)⁻¹ Mᴴ R`, one has `0 ≤ L_η ≤ P`. -/
theorem reg_nystrom_order {k m n : Type*} [Fintype k] [Fintype m] [Fintype n] [DecidableEq m]
    [DecidableEq n] (R : Matrix m k ℂ) (M : Matrix m n ℂ) {η : ℝ} (hη : 0 < η) :
    (Rᴴ * (M * (Mᴴ * M + (η : ℂ) • 1)⁻¹ * Mᴴ) * R).PosSemidef ∧
      (Rᴴ * R - Rᴴ * (M * (Mᴴ * M + (η : ℂ) • 1)⁻¹ * Mᴴ) * R).PosSemidef := by
  have hηc : (0 : ℂ) < (η : ℂ) := Complex.zero_lt_real.mpr hη
  have hA : (Mᴴ * M + (η : ℂ) • 1).PosDef :=
    PosDef.posSemidef_add (posSemidef_conjTranspose_mul_self M) (PosDef.one.smul hηc)
  have h0 : (M * (Mᴴ * M + (η : ℂ) • 1)⁻¹ * Mᴴ).PosSemidef :=
    hA.inv.posSemidef.mul_mul_conjTranspose_same M
  refine ⟨h0.conjTranspose_mul_mul_same R, ?_⟩
  have e : Rᴴ * R - Rᴴ * (M * (Mᴴ * M + (η : ℂ) • 1)⁻¹ * Mᴴ) * R
      = Rᴴ * (1 - M * (Mᴴ * M + (η : ℂ) • 1)⁻¹ * Mᴴ) * R := by
    rw [Matrix.mul_sub, Matrix.sub_mul, Matrix.mul_one]
  rw [e]
  exact (reg_identity M hη).2.conjTranspose_mul_mul_same R

/-! ### Rounding energies into geometric bins -/

/-- Every energy `e ≥ s > 0` lies in a geometric bin `[s(1+ε)^k, s(1+ε)^(k+1))`. -/
theorem geometric_bin {s ε e : ℝ} (hs : 0 < s) (hε : 0 < ε) (he : s ≤ e) :
    ∃ k : ℕ, s * (1 + ε) ^ k ≤ e ∧ e < s * (1 + ε) ^ (k + 1) := by
  obtain ⟨k, h1, h2⟩ := exists_nat_pow_near (x := e / s) (y := 1 + ε)
    (by rw [le_div_iff₀ hs]; linarith) (by linarith)
  refine ⟨k, ?_, ?_⟩
  · rw [le_div_iff₀ hs] at h1; linarith
  · rw [div_lt_iff₀ hs] at h2; linarith

/-- Within one bin the rounded-down energy `s(1+ε)^k` loses at most a factor `1+ε`. -/
theorem bin_ratio_le {s ε e : ℝ} (_hs : 0 < s) (_hε : 0 ≤ ε) (k : ℕ)
    (h2 : e < s * (1 + ε) ^ (k + 1)) : e ≤ (1 + ε) * (s * (1 + ε) ^ k) := by
  rw [pow_succ] at h2; nlinarith

/-- **Rounding costs.** Energies `e_i` rounded to `r_i ≤ e_i`, with `e_i ≤ (1+ε) r_i` above the
cutoff `a` and `r_i = 0` below it. For occupations `n_i ∈ [0, 1]`, rounding lowers the kinetic sum,
and if at most `N` occupation sits below the cutoff and the rounded kinetic sum is at most `W`,
the original sum exceeds the rounded one by at most `N a + ε W`. -/
theorem rounding_cost {ι : Type*} (I : Finset ι) (e r n : ι → ℝ) {a ε W N : ℝ} (ha : 0 ≤ a) (hε : 0 ≤ ε)
    (hn0 : ∀ i ∈ I, 0 ≤ n i) (hr0 : ∀ i ∈ I, 0 ≤ r i) (hre : ∀ i ∈ I, r i ≤ e i)
    (hlow : ∀ i ∈ I, e i < a → r i = 0)
    (hhigh : ∀ i ∈ I, a ≤ e i → e i ≤ (1 + ε) * r i)
    (hN : ∑ i ∈ I with e i < a, n i ≤ N) (hW : ∑ i ∈ I, n i * r i ≤ W) :
    ∑ i ∈ I, n i * r i ≤ ∑ i ∈ I, n i * e i ∧
      ∑ i ∈ I, n i * e i ≤ ∑ i ∈ I, n i * r i + (N * a + ε * W) := by
  constructor
  · exact Finset.sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (hre i hi) (hn0 i hi)
  · -- pointwise: n e ≤ n r + ε n r + a n [e < a]
    have pt : ∀ i ∈ I, n i * e i ≤ n i * r i + ε * (n i * r i) +
        (if e i < a then a * n i else 0) := by
      intro i hi
      have hn := hn0 i hi; have hr := hr0 i hi
      by_cases h : e i < a
      · rw [if_pos h, hlow i hi h]; nlinarith
      · rw [if_neg h]; have := hhigh i hi (not_lt.mp h); nlinarith
    have hs := Finset.sum_le_sum pt
    rw [Finset.sum_add_distrib, Finset.sum_add_distrib, ← Finset.mul_sum,
      ← Finset.sum_filter, ← Finset.mul_sum] at hs
    have hεW : ε * ∑ i ∈ I, n i * r i ≤ ε * W := mul_le_mul_of_nonneg_left hW hε
    have : a * ∑ i ∈ I with e i < a, n i ≤ a * N := mul_le_mul_of_nonneg_left hN ha
    nlinarith

/-! ### Realising projected packets in ℂʳ -/

/-- **Gram realisation.** A positive semidefinite `r × r` matrix is the Gram matrix of the
columns of its square root: `Sᴴ S = G`. -/
theorem gram_root {r : Type*} [Fintype r] [DecidableEq r] (G : Matrix r r ℂ)
    (hG : G.PosSemidef) : ∃ S : Matrix r r ℂ, Sᴴ * S = G := by
  have h0 : 0 ≤ G := (nonneg_iff_posSemidef).mpr hG
  refine ⟨CFC.sqrt G, ?_⟩
  have hsa : IsSelfAdjoint (CFC.sqrt G) := (CFC.sqrt_nonneg G).isSelfAdjoint
  rw [show (CFC.sqrt G)ᴴ = CFC.sqrt G from hsa]
  exact CFC.sqrt_mul_sqrt_self G h0

/-- **Projected packets in `ℂʳ`.** Any `r` vectors of a complex inner product space have the
same Gram matrix as `r` columns in `ℂʳ`, also when their rank drops. -/
theorem packets_in_Cr {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℂ E]
    {r : Type*} [Fintype r] [DecidableEq r] (v : r → E) :
    ∃ S : Matrix r r ℂ, ∀ i j, ∑ k, star (S k i) * S k j = (gram ℂ v) i j := by
  obtain ⟨S, hS⟩ := gram_root (gram ℂ v) (posSemidef_gram ℂ v)
  refine ⟨S, fun i j => ?_⟩
  rw [← hS, Matrix.mul_apply]
  simp [conjTranspose_apply]

end FNE.PaperII.Thm4Steps
