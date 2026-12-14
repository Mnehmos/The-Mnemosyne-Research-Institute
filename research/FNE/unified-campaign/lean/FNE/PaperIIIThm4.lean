import FNE.PaperIIIThm5

/-!
# Paper III, Theorem 4 (covariance block step, S061)

For a finite covariance `D = [[γ_e, a], [a*, δ]]` with Hermitian diagonal blocks,
`D² ≤ D` (i.e. `D - D² ⪰ 0`) gives `a a* ≤ γ_e` and `a* a ≤ δ` (here `δ = I - γ_dᵀ`),
the inequalities the lower problem uses to bound `‖√ω a‖₂² ≤ U`.

Not formalized: the Gram/remainder split, compactness of `R`, the Nyström projections,
weak limits of the minimising covariances, and the recovery argument.
-/

open Matrix ComplexOrder

namespace FNE.PaperIII.Thm4

variable {m n : Type*} [Fintype m] [Fintype n] [DecidableEq m] [DecidableEq n]

/-- Paper III Thm 4, lower problem: for the covariance `D = [[γ_e, a], [a*, δ]]`,
`D² ≤ D` gives `a a* ≤ γ_e`. -/
theorem anomalous_le_left (g : Matrix m m ℂ) (a : Matrix m n ℂ) (d : Matrix n n ℂ)
    (hg : g.IsHermitian)
    (hD : (fromBlocks g a aᴴ d - fromBlocks g a aᴴ d * fromBlocks g a aᴴ d).PosSemidef) :
    (g - a * aᴴ).PosSemidef := by
  have h1 := hD.submatrix (Sum.inl : m → m ⊕ n)
  have e : (fromBlocks g a aᴴ d - fromBlocks g a aᴴ d * fromBlocks g a aᴴ d).submatrix
      Sum.inl Sum.inl = g - (g * g + a * aᴴ) := by
    rw [fromBlocks_multiply]
    ext i j; simp [Matrix.sub_apply]
  rw [e] at h1
  have h2 : (g * g).PosSemidef := by
    have := posSemidef_conjTranspose_mul_self g
    rwa [hg.eq] at this
  have := h1.add h2
  convert this using 1
  abel

/-- Symmetrically `a* a ≤ δ` (here `δ = I - γ_dᵀ`). -/
theorem anomalous_le_right (g : Matrix m m ℂ) (a : Matrix m n ℂ) (d : Matrix n n ℂ)
    (hd : d.IsHermitian)
    (hD : (fromBlocks g a aᴴ d - fromBlocks g a aᴴ d * fromBlocks g a aᴴ d).PosSemidef) :
    (d - aᴴ * a).PosSemidef := by
  have h1 := hD.submatrix (Sum.inr : n → m ⊕ n)
  have e : (fromBlocks g a aᴴ d - fromBlocks g a aᴴ d * fromBlocks g a aᴴ d).submatrix
      Sum.inr Sum.inr = d - (aᴴ * a + d * d) := by
    rw [fromBlocks_multiply]
    ext i j; simp [Matrix.sub_apply]
  rw [e] at h1
  have h2 : (d * d).PosSemidef := by
    have := posSemidef_conjTranspose_mul_self d
    rwa [hd.eq] at this
  have := h1.add h2
  convert this using 1
  abel

end FNE.PaperIII.Thm4
