import FNE.FockHilbert
/-!
# The CAR norm theorem (S080)

In any nontrivial C*-algebra, the CAR force `‖a†(f)‖ = ‖a(f)‖ = ‖f‖`; in particular on the
Hilbert Fock space of S079.

* `sq_zero_of`, `P_sq_of` : from `a² + a² = 0` and `a*a + aa* = r`, `a² = 0` and `P = a*a`
  satisfies `P² = rP` (so `P/r` is a projection).
* `norm_sq_of` : with the C*-identity `‖x*x‖ = ‖x‖²`, `‖a‖² = r` (both when `P = 0` and when
  `P ≠ 0`).
* `norm_ad`, `norm_a` : every CAR field in a nontrivial C*-algebra has `‖a†(f)‖ = ‖a(f)‖ = ‖f‖`.
* `Ω_ne_zero`, `norm_creH`, `norm_annH` : the Hilbert Fock space is nontrivial, and there
  `‖a†(f)‖ = ‖a(f)‖ = ‖f‖`.

Not here: uniqueness of the CAR C*-algebra.
-/

open scoped InnerProductSpace ComplexConjugate ComplexOrder

namespace FNE.CARNorm

open FNE.ContinuumCAR FNE.CAR

variable {E 𝒜 : Type*} [NormedAddCommGroup E] [InnerProductSpace ℂ E]
  [NormedRing 𝒜] [StarRing 𝒜] [CStarRing 𝒜] [NormedAlgebra ℂ 𝒜]

section Element

variable {a : 𝒜} {r : ℝ}

omit [StarRing 𝒜] [CStarRing 𝒜] in
lemma sq_zero_of (hcc : a * a + a * a = 0) : a * a = 0 := by
  have h2 : (2 : ℂ) • (a * a) = 0 := by rw [two_smul]; exact hcc
  exact (smul_eq_zero.mp h2).resolve_left two_ne_zero

omit [CStarRing 𝒜] in
/-- `P = a* a` satisfies `P² = r P`, so `P/r` is a projection. -/
lemma P_sq_of (hcc : a * a + a * a = 0) (hmix : star a * a + a * star a = (r : ℂ) • (1 : 𝒜)) :
    (star a * a) * (star a * a) = (r : ℂ) • (star a * a) := by
  have h1 : a * star a = (r : ℂ) • (1 : 𝒜) - star a * a := by
    rw [eq_sub_iff_add_eq, add_comm]; exact hmix
  calc (star a * a) * (star a * a) = star a * (a * star a) * a := by simp only [mul_assoc]
    _ = star a * ((r : ℂ) • (1 : 𝒜) - star a * a) * a := by rw [h1]
    _ = (r : ℂ) • (star a * a) - star a * star a * (a * a) := by
        simp only [mul_sub, sub_mul, mul_smul_comm, smul_mul_assoc, mul_one, mul_assoc]
    _ = (r : ℂ) • (star a * a) := by rw [sq_zero_of hcc]; simp

/-- **CAR norm theorem, element form.** In a nontrivial C*-algebra, if `a² + a² = 0` and
`a*a + aa* = r` with `r ≥ 0`, then `‖a‖² = r`. -/
theorem norm_sq_of [Nontrivial 𝒜] (hr : 0 ≤ r) (hcc : a * a + a * a = 0)
    (hmix : star a * a + a * star a = (r : ℂ) • (1 : 𝒜)) : ‖a‖ ^ 2 = r := by
  have hP : ‖star a * a‖ = ‖a‖ ^ 2 := by rw [CStarRing.norm_star_mul_self, sq]
  have hPP : ‖(star a * a) * (star a * a)‖ = ‖star a * a‖ * ‖star a * a‖ := by
    have hs : star (star a * a) = star a * a := by simp [star_mul]
    have := CStarRing.norm_star_mul_self (x := star a * a)
    rwa [hs] at this
  have hrr : ‖(r : ℂ)‖ = r := by simp [abs_of_nonneg hr]
  have h2 : ‖(star a * a) * (star a * a)‖ = r * ‖star a * a‖ := by
    rw [P_sq_of hcc hmix, norm_smul, hrr]
  by_cases hp : ‖star a * a‖ = 0
  · have ha0 : a = 0 := by
      rw [hP] at hp; exact norm_eq_zero.mp (pow_eq_zero_iff two_ne_zero |>.mp hp)
    rw [ha0] at hmix
    simp only [star_zero, mul_zero, add_zero] at hmix
    have h3 := congrArg norm hmix
    rw [norm_zero, norm_smul, hrr, CStarRing.norm_one, mul_one] at h3
    rw [ha0, norm_zero, ← h3]; ring
  · rw [← hP]
    exact mul_right_cancel₀ hp (hPP.symm.trans h2)

end Element

variable (F : CARField E 𝒜)

/-- **CAR norm theorem.** In any nontrivial C*-algebra, a CAR field has `‖a†(f)‖ = ‖f‖`. -/
theorem norm_ad [Nontrivial 𝒜] (f : E) : ‖F.ad f‖ = ‖f‖ := by
  have hff : ⟪f, f⟫_ℂ = ((‖f‖ ^ 2 : ℝ) : ℂ) := by rw [inner_self_eq_norm_sq_to_K]; push_cast; rfl
  have key := norm_sq_of (r := ‖f‖ ^ 2) (by positivity) (F.car_cc f f) (by rw [F.car_mixed f f, hff])
  exact (pow_left_inj₀ (norm_nonneg _) (norm_nonneg _) two_ne_zero).mp key

/-- `‖a(f)‖ = ‖f‖`. -/
theorem norm_a [Nontrivial 𝒜] (f : E) : ‖F.a f‖ = ‖f‖ := by
  rw [CARField.a, norm_star, norm_ad]

end FNE.CARNorm

namespace FNE.FockHilbert

open FNE.CARNorm

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℂ E]

lemma Ω_ne_zero : (Ω : H E) ≠ 0 := by
  intro h
  have := inner_Ω (E := E)
  rw [h, inner_zero_left] at this
  exact zero_ne_one this

instance : Nontrivial (H E) := ⟨⟨Ω, 0, Ω_ne_zero⟩⟩

instance : Nontrivial (H E →L[ℂ] H E) :=
  ⟨⟨1, 0, fun h => Ω_ne_zero (E := E) (by
    have := congrArg (fun T : H E →L[ℂ] H E => T Ω) h
    simpa using this)⟩⟩

/-- On the Hilbert Fock space, `‖a†(f)‖ = ‖f‖`. -/
theorem norm_creH (f : E) : ‖creH f‖ = ‖f‖ := by
  have hff : ⟪f, f⟫_ℂ = ((‖f‖ ^ 2 : ℝ) : ℂ) := by rw [inner_self_eq_norm_sq_to_K]; push_cast; rfl
  have hmix : star (creH f) * creH f + creH f * star (creH f) =
      ((‖f‖ ^ 2 : ℝ) : ℂ) • (1 : H E →L[ℂ] H E) := by
    rw [ContinuousLinearMap.star_eq_adjoint, ← annH_eq_adjoint, car_mixed_H, hff]
  have key := norm_sq_of (𝒜 := H E →L[ℂ] H E) (r := ‖f‖ ^ 2) (by positivity) (car_cc_H f f) hmix
  exact (pow_left_inj₀ (norm_nonneg (creH f)) (norm_nonneg f) two_ne_zero).mp key

/-- On the Hilbert Fock space, `‖a(f)‖ = ‖f‖`. -/
theorem norm_annH (f : E) : ‖annH f‖ = ‖f‖ := by
  rw [annH_eq_adjoint, LinearIsometryEquiv.norm_map, norm_creH]

end FNE.FockHilbert
