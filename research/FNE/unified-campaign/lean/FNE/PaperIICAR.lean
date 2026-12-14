/-
# Paper II, Theorem 2: the determinant test as a statement about CAR states

`FNE.PaperII.det_neg_iff` is the scalar criterion. Here it is connected to states:

* `form_two_identity` : f₁·q(x,y) = |f₁x + cy|² + (f₁f₂ - |c|²)|y|² for the 2×2 Hermitian form
  q = ⟨(x,y), [[f₁, c],[c̄, f₂]] (x,y)⟩ (completing the square).
* `det_test` : for f₁ > 0 the form takes a negative value iff |c|² > f₁f₂.
* `det_test_interference` : with c = (f₁+f₂)z/2 the condition is |z|² > 4f₁f₂/(f₁+f₂)², which is 8/9
  at ratio two.
* `deficits_add` : Slater additivity: N orthonormal orbitals, each with ⟨fₖ, K fₖ⟩ ≤ -δ, give a CAR
  state with ⟨dΓ(K)⟩ ≤ -Nδ, in any CAR system with a vacuum.
* `exists_negative_state` : a single negative direction of the one-body kernel gives a state of the
  Fock space of `FNE.Fock` with negative expectation (the orbital step of every necessity proof).
* `unbounded_of_packing` : if orthonormal families with a fixed negative margin exist in every size,
  the expectation is unbounded below over CAR states (the "pack and add" step of Theorems 2 and 3).
-/
import FNE.CAR
import FNE.Fock
import FNE.PaperII

open scoped Matrix ComplexOrder BigOperators

noncomputable section

set_option linter.unusedSectionVars false

namespace FNE.PaperIICAR

open FNE.CAR FNE.CAR.CARSystem

/-- The 2×2 Hermitian kernel [[f₁, c],[c̄, f₂]]. -/
def kernel2 (f₁ f₂ : ℝ) (c : ℂ) : Matrix (Fin 2) (Fin 2) ℂ := !![(f₁ : ℂ), c; star c, (f₂ : ℂ)]

lemma form2_eq (f₁ f₂ : ℝ) (c : ℂ) (v : Fin 2 → ℂ) :
    star v ⬝ᵥ (kernel2 f₁ f₂ c *ᵥ v)
      = star (v 0) * (f₁ * v 0 + c * v 1) + star (v 1) * (star c * v 0 + f₂ * v 1) := by
  simp [kernel2, dotProduct, Matrix.mulVec, Fin.sum_univ_two]

/-- Completing the square. -/
theorem form_two_identity (f₁ f₂ : ℝ) (c x y : ℂ) :
    f₁ * (star x * (f₁ * x + c * y) + star y * (star c * x + f₂ * y)).re
      = Complex.normSq (f₁ * x + c * y) + (f₁ * f₂ - Complex.normSq c) * Complex.normSq y := by
  simp only [Complex.normSq_apply, Complex.add_re, Complex.mul_re, Complex.mul_im, Complex.add_im,
    Complex.star_def, Complex.conj_re, Complex.conj_im, Complex.ofReal_re, Complex.ofReal_im]
  ring

/-- **Determinant test**: for f₁ > 0 the form is negative somewhere iff |c|² > f₁f₂. -/
theorem det_test (f₁ f₂ : ℝ) (c : ℂ) (h₁ : 0 < f₁) :
    (∃ v : Fin 2 → ℂ, (star v ⬝ᵥ (kernel2 f₁ f₂ c *ᵥ v)).re < 0) ↔ f₁ * f₂ < Complex.normSq c := by
  constructor
  · rintro ⟨v, hv⟩
    by_contra hc
    push Not at hc
    rw [form2_eq] at hv
    have hid := form_two_identity f₁ f₂ c (v 0) (v 1)
    have : 0 ≤ f₁ * (star (v 0) * (f₁ * v 0 + c * v 1) + star (v 1) * (star c * v 0 + f₂ * v 1)).re := by
      rw [hid]
      exact add_nonneg (Complex.normSq_nonneg _)
        (mul_nonneg (by linarith) (Complex.normSq_nonneg _))
    nlinarith
  · intro hc
    refine ⟨![-c / f₁, 1], ?_⟩
    rw [form2_eq]
    simp only [Matrix.cons_val_zero, Matrix.cons_val_one]
    have hid := form_two_identity f₁ f₂ c (-c / f₁) 1
    have hz : (f₁ : ℂ) * (-c / f₁) + c * 1 = 0 := by
      have : (f₁ : ℂ) ≠ 0 := by exact_mod_cast h₁.ne'
      field_simp; ring
    have hz' : Complex.normSq ((f₁ : ℂ) * (-c / f₁) + c * 1) = 0 := by rw [hz]; simp
    rw [hz', Complex.normSq_one] at hid
    by_contra hneg
    push Not at hneg
    nlinarith

/-- With off-diagonal c = (f₁+f₂)z/2 the test reads |z|² > 4f₁f₂/(f₁+f₂)². -/
theorem det_test_interference (f₁ f₂ : ℝ) (z : ℂ) (h₁ : 0 < f₁) (h₂ : 0 < f₂) :
    (∃ v : Fin 2 → ℂ, (star v ⬝ᵥ (kernel2 f₁ f₂ (((f₁ + f₂ : ℝ) : ℂ) * z / 2) *ᵥ v)).re < 0)
      ↔ 4 * f₁ * f₂ / (f₁ + f₂) ^ 2 < Complex.normSq z := by
  rw [det_test _ _ _ h₁]
  have hs : 0 < (f₁ + f₂) ^ 2 := by positivity
  have : Complex.normSq (((f₁ + f₂ : ℝ) : ℂ) * z / 2) = (f₁ + f₂) ^ 2 * Complex.normSq z / 4 := by
    rw [Complex.normSq_div, Complex.normSq_mul]
    have h2 : Complex.normSq (2 : ℂ) = 4 := by norm_num [Complex.normSq_apply]
    have h3 : Complex.normSq ((f₁ + f₂ : ℝ) : ℂ) = (f₁ + f₂) ^ 2 := by
      rw [Complex.normSq_ofReal]; ring
    rw [h2, h3]
  rw [this, div_lt_iff₀ hs]
  constructor <;> intro h <;> nlinarith

/-- At ratio two the threshold is 8/9. -/
theorem threshold_ratio_two (f : ℝ) (hf : 0 < f) (z : ℂ) :
    (∃ v : Fin 2 → ℂ, (star v ⬝ᵥ (kernel2 f (2 * f) (((f + 2 * f : ℝ) : ℂ) * z / 2) *ᵥ v)).re < 0)
      ↔ 8 / 9 < Complex.normSq z := by
  rw [det_test_interference f (2 * f) z hf (by linarith), FNE.PaperII.det_threshold_ratio_two f hf]

variable {ι : Type*} [Fintype ι] [DecidableEq ι]
variable {𝒜 : Type*} [Ring 𝒜] [StarRing 𝒜] [Algebra ℂ 𝒜] [StarModule ℂ 𝒜]

/-- **Slater additivity**: deficits of orthonormal orbitals add, in any CAR system with a vacuum. -/
theorem deficits_add (S : CARSystem ι 𝒜) (ρ₀ : State 𝒜) (hvac : S.IsVacuum ρ₀)
    (F : ℕ → ι → ℂ) (N : ℕ) (hF : IsON F N) (K : Matrix ι ι ℂ) (δ : ℝ)
    (hneg : ∀ k < N, (star (F k) ⬝ᵥ (K *ᵥ F k)).re ≤ -δ) :
    ((slater ρ₀ hvac F N hF).ω (S.oneBody K)).re ≤ -(N * δ) := by
  rw [slater_oneBody, Complex.re_sum]
  calc ∑ k ∈ Finset.range N, (star (F k) ⬝ᵥ (K *ᵥ F k)).re
      ≤ ∑ _k ∈ Finset.range N, -δ := Finset.sum_le_sum fun k hk => hneg k (Finset.mem_range.1 hk)
    _ = -(N * δ) := by simp

/-- Normalizing a nonzero vector keeps the sign of the form. -/
lemma normalize_neg (K : Matrix ι ι ℂ) (v : ι → ℂ) (hv : v ≠ 0)
    (hneg : (star v ⬝ᵥ (K *ᵥ v)).re < 0) :
    ∃ u : ι → ℂ, ip u u = 1 ∧ (star u ⬝ᵥ (K *ᵥ u)).re < 0 := by
  set n : ℝ := (star v ⬝ᵥ v).re with hn
  have hn' : star v ⬝ᵥ v = (n : ℂ) := by
    rw [hn]; apply Complex.ext
    · simp
    · simp only [Complex.ofReal_im]
      simp [dotProduct, Complex.im_sum, Complex.mul_im, mul_comm]
  have npos : 0 < n := by
    obtain ⟨i, hi⟩ : ∃ i, v i ≠ 0 := by by_contra h; push Not at h; exact hv (funext h)
    have : (star v ⬝ᵥ v).re = ∑ j, Complex.normSq (v j) := by
      simp [dotProduct, Complex.re_sum, Complex.mul_re, Complex.normSq_apply]
    rw [hn, this]
    exact lt_of_lt_of_le (Complex.normSq_pos.2 hi)
      (Finset.single_le_sum (fun j _ => Complex.normSq_nonneg (v j)) (Finset.mem_univ i))
  set r : ℝ := (Real.sqrt n)⁻¹
  have rpos : 0 < r := inv_pos.2 (Real.sqrt_pos.2 npos)
  refine ⟨(r : ℂ) • v, ?_, ?_⟩
  · have : ip ((r : ℂ) • v) ((r : ℂ) • v) = (r : ℂ) * r * (star v ⬝ᵥ v) := by
      simp [ip, dotProduct, Finset.mul_sum, Pi.smul_apply, smul_eq_mul]
      refine Finset.sum_congr rfl fun j _ => ?_; ring
    rw [this, hn']
    have : r * r * n = 1 := by
      simp only [r]; rw [← sq, inv_pow, Real.sq_sqrt npos.le, inv_mul_cancel₀ npos.ne']
    exact_mod_cast this
  · have : star ((r : ℂ) • v) ⬝ᵥ (K *ᵥ ((r : ℂ) • v)) = ((r * r : ℝ) : ℂ) * (star v ⬝ᵥ (K *ᵥ v)) := by
      rw [Matrix.mulVec_smul, star_smul, smul_dotProduct, dotProduct_smul]
      simp [smul_eq_mul]; ring
    rw [this, Complex.re_ofReal_mul]
    exact mul_neg_of_pos_of_neg (mul_pos rpos rpos) hneg

/-- One negative direction of the kernel gives a Fock-space state with negative expectation. -/
theorem exists_negative_state (K : Matrix ι ι ℂ) (v : ι → ℂ) (hv : v ≠ 0)
    (hneg : (star v ⬝ᵥ (K *ᵥ v)).re < 0) :
    ∃ (X : Type) (_ : Fintype X) (_ : DecidableEq X) (S : CARSystem ι (Matrix X X ℂ))
      (ρ : State (Matrix X X ℂ)), (ρ.ω (S.oneBody K)).re < 0 := by
  obtain ⟨u, hu1, hu⟩ := normalize_neg K v hv hneg
  obtain ⟨X, _, _, S, ρ₀, hvac⟩ := FNE.Fock.fock_exists ι
  have hF : IsON (fun _ => u) 1 := by
    intro j k hj hk
    have : j = 0 := by omega
    have : k = 0 := by omega
    subst_vars; simpa using hu1
  refine ⟨X, inferInstance, inferInstance, S, slater ρ₀ hvac (fun _ => u) 1 hF, ?_⟩
  rw [slater_oneBody]
  simpa using hu

/-- **Packing**: if orthonormal families of every size have a uniform negative margin δ > 0, the
expectation is unbounded below over Slater states of the given CAR system. -/
theorem unbounded_of_packing (S : CARSystem ι 𝒜) (ρ₀ : State 𝒜) (hvac : S.IsVacuum ρ₀)
    (K : Matrix ι ι ℂ) (δ : ℝ) (hδ : 0 < δ)
    (hpack : ∀ N : ℕ, ∃ F : ℕ → ι → ℂ, ∃ _hF : IsON F N,
      ∀ k < N, (star (F k) ⬝ᵥ (K *ᵥ F k)).re ≤ -δ) (C : ℝ) :
    ∃ ρ : State 𝒜, (ρ.ω (S.oneBody K)).re < C := by
  obtain ⟨N, hN⟩ := exists_nat_gt (-C / δ)
  obtain ⟨F, hF, h⟩ := hpack N
  refine ⟨slater ρ₀ hvac F N hF, lt_of_le_of_lt (deficits_add S ρ₀ hvac F N hF K δ h) ?_⟩
  have := (div_lt_iff₀ hδ).1 hN
  linarith

end FNE.PaperIICAR
