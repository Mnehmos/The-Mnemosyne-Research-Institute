import FNE.PaperIVNecessity
import FNE.ContinuumCAR

/-!
# Paper III necessity mechanism: two-packet determinant and vacuum mixing

Paper III (2.5), Section 3.1, proves failure below the admissible order on a timelike line or an
oblique timelike two-plane: the two-packet stress matrix divided by Q^(4-d) tends to a positive
constant times (uᵢvⱼ + vᵢuⱼ)/2, whose determinant is -(u₁v₂ - u₂v₁)²/4 < 0; the negative orbital,
mixed with the vacuum with probability proportional to Q^(-s), gives a deficit that diverges if
s < 4 - d. This file proves that mechanism:
- `State.no_floor_of_scaling`: states with ⟨H⟩ ≤ b Qˢ and ⟨T⟩ ≤ -a Q^β, s < β, rule out a floor
  at every positive budget (vacuum mixing).
- `symForm_det`, `symForm_wit`: the determinant, and an explicit direction where the form is
  -(u₁v₂ - u₂v₁)².
- `eventually_form_le`: the negative sign survives the limit K(Q)/Q^β → K₀.
- `no_floor_two_packet`: the assembled statement on any CAR field with a vacuum, with the kernel
  asymptotics and the one-orbital energy bound as hypotheses.
-/

open scoped ComplexOrder BigOperators InnerProductSpace Topology
open Filter

namespace FNE.CAR.State

variable {𝒜 : Type*} [Ring 𝒜] [StarRing 𝒜] [Algebra ℂ 𝒜] [StarModule ℂ 𝒜]

/-- **Scaling necessity.** Suppose a vacuum-like state has ⟨T⟩ = ⟨H⟩ = 0 and for every large Q some
state has ⟨H⟩ ≤ b Qˢ and ⟨T⟩ ≤ -a Q^β with s < β. Then at every positive budget U there is no finite
floor: mixing that state with the vacuum at weight U/(b Qˢ) keeps ⟨H⟩ ≤ U and gives
⟨T⟩ ≤ -(aU/b) Q^(β-s). -/
theorem no_floor_of_scaling (σ₀ : State 𝒜) (T H : 𝒜) (hT0 : σ₀.ω T = 0) (hH0 : σ₀.ω H = 0)
    (a b s β Q0 : ℝ) (ha : 0 < a) (hb : 0 < b) (hs : 0 < s) (hsβ : s < β)
    (hfam : ∀ Q, Q0 ≤ Q → ∃ ρ : State 𝒜, (ρ.ω H).re ≤ b * Q ^ s ∧ (ρ.ω T).re ≤ -(a * Q ^ β))
    (U : ℝ) (hU : 0 < U) (D : ℝ) :
    ∃ ρ : State 𝒜, (ρ.ω H).re ≤ U ∧ (ρ.ω T).re < -D := by
  have h1 : Tendsto (fun Q : ℝ => Q ^ s) atTop atTop := tendsto_rpow_atTop hs
  have h2 : Tendsto (fun Q : ℝ => Q ^ (β - s)) atTop atTop := tendsto_rpow_atTop (sub_pos.2 hsβ)
  obtain ⟨Q, hQ0, hQ1, hQs, hQd⟩ := ((eventually_ge_atTop Q0).and ((eventually_ge_atTop 1).and
    ((h1.eventually_ge_atTop (U / b)).and (h2.eventually_gt_atTop (D * b / (a * U)))))).exists
  have hQp : 0 < Q := by linarith
  have hQsp : 0 < Q ^ s := Real.rpow_pos_of_pos hQp s
  have hbQ : U ≤ b * Q ^ s := by rw [div_le_iff₀ hb] at hQs; linarith
  set p := U / (b * Q ^ s) with hp
  have hp0 : 0 ≤ p := div_nonneg hU.le (by positivity)
  have hp1 : p ≤ 1 := (div_le_one (by positivity)).2 hbQ
  obtain ⟨ρ, hH, hT⟩ := hfam Q hQ0
  refine ⟨mix p hp0 hp1 ρ σ₀, ?_, ?_⟩
  · rw [mix_re, hH0, Complex.zero_re, mul_zero, add_zero]
    calc p * (ρ.ω H).re ≤ p * (b * Q ^ s) := mul_le_mul_of_nonneg_left hH hp0
      _ = U := by rw [hp]; field_simp
  · rw [mix_re, hT0, Complex.zero_re, mul_zero, add_zero]
    have hsplit : Q ^ β = Q ^ s * Q ^ (β - s) := by
      rw [← Real.rpow_add hQp]; ring_nf
    have hkey : p * (a * Q ^ β) = a * U / b * Q ^ (β - s) := by
      rw [hp, hsplit]; field_simp
    have hD : D < a * U / b * Q ^ (β - s) := by
      rw [div_lt_iff₀ (by positivity)] at hQd
      have : D * b < a * U * Q ^ (β - s) := by linarith
      rw [div_mul_eq_mul_div, lt_div_iff₀ hb]; linarith
    calc p * (ρ.ω T).re ≤ p * (-(a * Q ^ β)) := mul_le_mul_of_nonneg_left hT hp0
      _ = -(a * U / b * Q ^ (β - s)) := by rw [mul_neg, hkey]
      _ < -D := neg_lt_neg hD

end FNE.CAR.State

namespace FNE.PaperIII

/-! ## The two-packet test matrix -/

/-- The quadratic form of the symmetrized rank-two matrix (u vᵀ + v uᵀ)/2. -/
noncomputable def symForm (u v x : Fin 2 → ℝ) : ℝ := ∑ i, ∑ j, x i * x j * ((u i * v j + v i * u j) / 2)

lemma symForm_eq (u v x : Fin 2 → ℝ) :
    symForm u v x = (∑ i, u i * x i) * (∑ i, v i * x i) := by
  simp only [symForm, Fin.sum_univ_two]; ring

/-- Its determinant is -(u₁v₂ - u₂v₁)²/4. -/
lemma symForm_det (u v : Fin 2 → ℝ) :
    (u 0 * v 0) * (u 1 * v 1) - ((u 0 * v 1 + v 0 * u 1) / 2) ^ 2
      = -(u 0 * v 1 - u 1 * v 0) ^ 2 / 4 := by ring

/-- An explicit negative direction: the form equals -(u₁v₂ - u₂v₁)². -/
def wit (u v : Fin 2 → ℝ) : Fin 2 → ℝ := ![v 1 + u 1, -(v 0 + u 0)]

lemma symForm_wit (u v : Fin 2 → ℝ) : symForm u v (wit u v) = -(u 0 * v 1 - u 1 * v 0) ^ 2 := by
  rw [symForm_eq]; simp [wit, Fin.sum_univ_two]; ring

/-- Stability: if K(Q)/Q^β → K₀ entrywise and the K₀-form is negative at x, then eventually the
K(Q)-form at x is at most half that value times Q^β. -/
lemma eventually_form_le (K : ℝ → Fin 2 → Fin 2 → ℝ) (K0 : Fin 2 → Fin 2 → ℝ) (β : ℝ)
    (hK : ∀ i j, Tendsto (fun Q => K Q i j / Q ^ β) atTop (𝓝 (K0 i j))) (x : Fin 2 → ℝ)
    (hx : ∑ i, ∑ j, x i * x j * K0 i j < 0) :
    ∀ᶠ Q in atTop, ∑ i, ∑ j, x i * x j * K Q i j
      ≤ (∑ i, ∑ j, x i * x j * K0 i j) / 2 * Q ^ β := by
  set c := ∑ i, ∑ j, x i * x j * K0 i j
  have ht : Tendsto (fun Q => ∑ i, ∑ j, x i * x j * (K Q i j / Q ^ β)) atTop (𝓝 c) :=
    tendsto_finsetSum _ fun i _ => tendsto_finsetSum _ fun j _ => (hK i j).const_mul _
  filter_upwards [ht.eventually (gt_mem_nhds (show c < c / 2 by linarith)), eventually_gt_atTop 0]
    with Q hQ hQ0
  have hQb : 0 < Q ^ β := Real.rpow_pos_of_pos hQ0 β
  have e : ∑ i, ∑ j, x i * x j * (K Q i j / Q ^ β) = (∑ i, ∑ j, x i * x j * K Q i j) / Q ^ β := by
    rw [Finset.sum_div]; refine Finset.sum_congr rfl fun i _ => ?_
    rw [Finset.sum_div]; refine Finset.sum_congr rfl fun j _ => ?_
    ring
  rw [e, div_lt_iff₀ hQb] at hQ
  linarith

lemma symForm_smul (u v w : Fin 2 → ℝ) (r : ℝ) :
    symForm u v (fun i => r * w i) = r ^ 2 * symForm u v w := by
  rw [symForm_eq, symForm_eq]; simp only [Fin.sum_univ_two]; ring

lemma symForm_wit_neg (u v : Fin 2 → ℝ) (hΔ : u 0 * v 1 - u 1 * v 0 ≠ 0) :
    symForm u v (wit u v) < 0 := by
  rw [symForm_wit]; have := pow_pos (abs_pos.2 hΔ) 2; rw [sq_abs] at this; linarith

lemma wit_ne (u v : Fin 2 → ℝ) (hΔ : u 0 * v 1 - u 1 * v 0 ≠ 0) : 0 < ∑ i, wit u v i ^ 2 := by
  rcases (Finset.sum_nonneg fun i (_ : i ∈ Finset.univ) => sq_nonneg (wit u v i)).eq_or_lt with h | h
  · exfalso
    have h0 : ∀ i, wit u v i = 0 := fun i => by
      have := (Finset.sum_eq_zero_iff_of_nonneg fun i _ => sq_nonneg (wit u v i)).1 h.symm i
        (Finset.mem_univ _)
      exact pow_eq_zero_iff (n := 2) (by norm_num) |>.1 this
    have := symForm_wit_neg u v hΔ
    have e : wit u v = fun _ => 0 := funext h0
    rw [e, symForm] at this; simp at this
  · exact h

section field

open FNE.CAR FNE.ContinuumCAR

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℂ E]
variable {𝒜 : Type*} [Ring 𝒜] [StarRing 𝒜] [Algebra ℂ 𝒜] [StarModule ℂ 𝒜]

/-- The packet Σ xᵢ φᵢ with real coefficients. -/
noncomputable def comb (φ : Fin 2 → E) (x : Fin 2 → ℝ) : E := ∑ i, (x i : ℂ) • φ i

lemma inner_comb (φ : Fin 2 → E) (hφ : Orthonormal ℂ φ) (x : Fin 2 → ℝ) :
    ⟪comb φ x, comb φ x⟫_ℂ = ((∑ i, x i ^ 2 : ℝ) : ℂ) := by
  have h := orthonormal_iff_ite.1 hφ
  simp only [comb, Fin.sum_univ_two, inner_add_left, inner_add_right, inner_smul_left,
    inner_smul_right, h, Complex.conj_ofReal]
  simp; push_cast; ring

/-- **Paper III two-packet necessity (abstract form).** Two orthonormal packets per scale Q, a real
two-packet stress matrix K(Q) with K(Q)/Q^β → κ(u vᵀ + v uᵀ)/2, u, v independent, and one-orbital
energies ⟨H⟩ ≤ b Qˢ with s < β: then no finite floor exists at any positive budget. -/
theorem no_floor_two_packet (F : CARField E 𝒜) (ρ₀ : State 𝒜) (hvac : F.IsVacuum ρ₀) (T H : 𝒜)
    (hT0 : ρ₀.ω T = 0) (hH0 : ρ₀.ω H = 0)
    (φ : ℝ → Fin 2 → E) (hφ : ∀ Q, Orthonormal ℂ (φ Q))
    (K : ℝ → Fin 2 → Fin 2 → ℝ) (u v : Fin 2 → ℝ) (κ β b s Q0 : ℝ)
    (hκ : 0 < κ) (hb : 0 < b) (hs : 0 < s) (hsβ : s < β) (hΔ : u 0 * v 1 - u 1 * v 0 ≠ 0)
    (hK : ∀ i j, Tendsto (fun Q => K Q i j / Q ^ β) atTop (𝓝 (κ * ((u i * v j + v i * u j) / 2))))
    (hT : ∀ Q, Q0 ≤ Q → ∀ x (hx : CARField.IsON (fun _ : ℕ => comb (φ Q) x) 1),
      ((CARField.slater ρ₀ hvac _ 1 hx).ω T).re = ∑ i, ∑ j, x i * x j * K Q i j)
    (hH : ∀ Q, Q0 ≤ Q → ∀ x (hx : CARField.IsON (fun _ : ℕ => comb (φ Q) x) 1),
      ((CARField.slater ρ₀ hvac _ 1 hx).ω H).re ≤ b * Q ^ s)
    (U : ℝ) (hU : 0 < U) (D : ℝ) : ∃ ρ : State 𝒜, (ρ.ω H).re ≤ U ∧ (ρ.ω T).re < -D := by
  set w := wit u v
  set n2 := ∑ i, w i ^ 2 with hn2
  have hn2p : 0 < n2 := wit_ne u v hΔ
  set r := 1 / √n2 with hr
  set x : Fin 2 → ℝ := fun i => r * w i with hx
  have hr2 : r ^ 2 = 1 / n2 := by rw [hr, div_pow, Real.sq_sqrt hn2p.le, one_pow]
  have hxu : ∑ i, x i ^ 2 = 1 := by
    simp only [hx, mul_pow, ← Finset.mul_sum, hr2]; rw [← hn2]; field_simp
  set c := ∑ i, ∑ j, x i * x j * (κ * ((u i * v j + v i * u j) / 2)) with hc
  have hc_eq : c = κ * (r ^ 2 * symForm u v w) := by
    rw [hc, ← symForm_smul, symForm, Finset.mul_sum]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [Finset.mul_sum]; refine Finset.sum_congr rfl fun j _ => ?_
    ring
  have hcneg : c < 0 := by
    rw [hc_eq]
    have := symForm_wit_neg u v hΔ
    have hr2p : 0 < r ^ 2 := by rw [hr2]; positivity
    nlinarith [mul_neg_of_pos_of_neg hr2p this]
  obtain ⟨Q1, hQ1⟩ := eventually_atTop.1 (eventually_form_le K _ β hK x hcneg)
  have hON : ∀ Q, CARField.IsON (fun _ : ℕ => comb (φ Q) x) 1 := by
    intro Q j k hj hk
    have hj0 : j = 0 := by omega
    have hk0 : k = 0 := by omega
    subst hj0; subst hk0
    simp only [ite_true]; rw [inner_comb _ (hφ Q), hxu]; simp
  refine State.no_floor_of_scaling ρ₀ T H hT0 hH0 (-(c / 2)) b s β (max Q0 Q1) (by linarith) hb hs hsβ
    ?_ U hU D
  intro Q hQ
  refine ⟨CARField.slater ρ₀ hvac _ 1 (hON Q), hH Q (le_of_max_le_left hQ) x (hON Q), ?_⟩
  rw [hT Q (le_of_max_le_left hQ) x (hON Q)]
  have := hQ1 Q (le_of_max_le_right hQ)
  linarith

end field

end FNE.PaperIII
