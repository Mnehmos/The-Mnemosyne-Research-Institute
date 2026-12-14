import FNE.PaperIVProp5
/-
# Paper IV, Proposition 4 (necessity) on finitely many modes

Paper IV (draft 2.5) Prop 4: under a spectral cap, modes above the cap start in vacuum, and "the
two-high output of the centered observable is exactly the high-high pair creation vector tensored
with the preparation", whose squared norm diverges when g is not in H². This file proves the
finite-mode content of that sentence for any matrix CAR representation.

* `Nh`, `Nh_create`, `Nh_ann`, `eig_create`, `eig_ann` : the number of high particles and how
  creators and annihilators shift its eigenvalues.
* `Capped` : every high mode is empty in Φ (cₕΦ = 0).
* `Zh`, `Zh_kill`, `t_one`, `t_pair`, `t_ann`, `w_kill` : Z = N_h(N_h − 1) kills every part of
  (T − m)Φ except the high-high pair creation, since those parts carry zero or one high particle.
* `u_eig`, `orth` : the high-high pair vector has exactly two high particles, so it is orthogonal
  to the remainder.
* `starPh_kill`, `oneBody_Rh_kill`, `norm_u`, `two_high_norm` : its squared norm is exactly
  Σ_{i,j high} |Bᵢⱼ|², from the Prop 5 commutator identity (`pair_comm`) on a capped vector.
* `prop4_two_high` : for every capped unit vector and every centering m,
  ‖(T − m)Φ‖² ≥ Σ_{i,j high} |Bᵢⱼ|². With m the mean this is Var_Φ(T) ≥ V_high.

Not here: the continuum statement that V_high diverges when g ∉ H² (a pair integral on a fixed ball
of total momenta, Theorem 1's computation), and the sufficiency direction (bounded low-low operator,
Hilbert–Schmidt mixed blocks).
-/


open scoped Matrix BigOperators ComplexOrder
noncomputable section
set_option linter.unusedSectionVars false

namespace FNE.PaperIV.Prop4

open Matrix FNE.CAR FNE.CAR.Claim

variable {X : Type*} [Fintype X] [DecidableEq X]
variable {ιe ιd : Type*} [Fintype ιe] [DecidableEq ιe] [Fintype ιd] [DecidableEq ιd]
variable (S : CARSystem (ιe ⊕ ιd) (Matrix X X ℂ)) (hiE : Finset ιe) (hiD : Finset ιd)

/-- Indicator of the high modes. -/
def nh : ιe ⊕ ιd → ℝ := Sum.elim (fun i => if i ∈ hiE then 1 else 0) (fun j => if j ∈ hiD then 1 else 0)

/-- Number of high particles. -/
def Nh : Matrix X X ℂ := Hop S (nh hiE hiD)

lemma Nh_star : star (Nh S hiE hiD) = Nh S hiE hiD := by
  rw [Matrix.star_eq_conjTranspose]; exact (Hop_herm S _).eq

lemma Nh_create (a : ιe ⊕ ιd) :
    Nh S hiE hiD * star (S.c a) = star (S.c a) * Nh S hiE hiD + (nh hiE hiD a : ℂ) • star (S.c a) := by
  have h := congrArg star (Hop_shift S (nh hiE hiD) a)
  rw [star_mul, star_sub, star_mul, star_smul, ← Nh, Nh_star, Complex.star_def,
    Complex.conj_ofReal] at h
  rw [h]; abel

lemma Nh_ann (b : ιe ⊕ ιd) :
    Nh S hiE hiD * S.c b = S.c b * Nh S hiE hiD - (nh hiE hiD b : ℂ) • S.c b :=
  Hop_shift S (nh hiE hiD) b

lemma eig_create {v : X → ℂ} {μ : ℂ} (hv : Nh S hiE hiD *ᵥ v = μ • v) (a : ιe ⊕ ιd) :
    Nh S hiE hiD *ᵥ (star (S.c a) *ᵥ v) = (μ + nh hiE hiD a) • (star (S.c a) *ᵥ v) := by
  rw [mulVec_mulVec, Nh_create, add_mulVec, ← mulVec_mulVec, hv, Matrix.mulVec_smul,
    Matrix.smul_mulVec, add_smul]

lemma eig_ann {v : X → ℂ} {μ : ℂ} (hv : Nh S hiE hiD *ᵥ v = μ • v) (b : ιe ⊕ ιd) :
    Nh S hiE hiD *ᵥ (S.c b *ᵥ v) = (μ - nh hiE hiD b) • (S.c b *ᵥ v) := by
  rw [mulVec_mulVec, Nh_ann, sub_mulVec, ← mulVec_mulVec, hv, Matrix.mulVec_smul,
    Matrix.smul_mulVec, sub_smul]

variable {S hiE hiD}
variable (Φ : X → ℂ)

/-- High modes in vacuum. -/
def Capped : Prop := ∀ a, nh hiE hiD a ≠ 0 → S.c a *ᵥ Φ = 0

lemma nh_cases (a : ιe ⊕ ιd) : nh hiE hiD a = 0 ∨ nh hiE hiD a = 1 := by
  rcases a with i | j <;> simp only [nh, Sum.elim_inl, Sum.elim_inr] <;> split_ifs <;> simp

lemma Nh_capped (hΦ : Capped (S := S) (hiE := hiE) (hiD := hiD) Φ) :
    Nh S hiE hiD *ᵥ Φ = (0 : ℂ) • Φ := by
  rw [zero_smul, Nh, Hop, Matrix.sum_mulVec]
  refine Finset.sum_eq_zero fun k _ => ?_
  rw [Matrix.smul_mulVec, ← mulVec_mulVec]
  by_cases hk : nh hiE hiD k = 0
  · simp [hk]
  · rw [hΦ k hk, mulVec_zero, smul_zero]

variable (S hiE hiD) in
/-- Z = N_h (N_h − 1) kills the sectors with zero or one high particle. -/
def Zh : Matrix X X ℂ := Nh S hiE hiD * Nh S hiE hiD - Nh S hiE hiD

lemma Zh_kill {v : X → ℂ} {μ : ℂ} (hv : Nh S hiE hiD *ᵥ v = μ • v) (hμ : μ = 0 ∨ μ = 1) :
    Zh S hiE hiD *ᵥ v = 0 := by
  rw [Zh, sub_mulVec, ← mulVec_mulVec, hv, Matrix.mulVec_smul, hv, smul_smul, ← sub_smul]
  rcases hμ with h | h <;> simp [h]

variable {Φ}
variable (hΦ : Capped (S := S) (hiE := hiE) (hiD := hiD) Φ)
include hΦ

lemma t_one (a b : ιe ⊕ ιd) : Zh S hiE hiD *ᵥ (star (S.c a) *ᵥ (S.c b *ᵥ Φ)) = 0 := by
  by_cases hb : nh hiE hiD b = 0
  · have h1 := eig_ann S hiE hiD (Nh_capped Φ hΦ) b
    have h2 := eig_create S hiE hiD h1 a
    refine Zh_kill h2 ?_
    rw [hb]; rcases nh_cases (hiE := hiE) (hiD := hiD) a with h | h <;> simp [h]
  · rw [hΦ b hb, mulVec_zero, mulVec_zero]

lemma t_pair (i : ιe) (j : ιd) (hn : ¬ (nh hiE hiD (.inl i) = 1 ∧ nh hiE hiD (.inr j) = 1)) :
    Zh S hiE hiD *ᵥ (star (S.c (.inl i)) *ᵥ (star (S.c (.inr j)) *ᵥ Φ)) = 0 := by
  have h1 := eig_create S hiE hiD (Nh_capped Φ hΦ) (.inr j)
  have h2 := eig_create S hiE hiD h1 (.inl i)
  refine Zh_kill h2 ?_
  rcases nh_cases (hiE := hiE) (hiD := hiD) (.inl i) with h | h <;>
    rcases nh_cases (hiE := hiE) (hiD := hiD) (.inr j) with h' | h' <;> simp_all

lemma t_ann (i : ιe) (j : ιd) : Zh S hiE hiD *ᵥ (S.c (.inr j) *ᵥ (S.c (.inl i) *ᵥ Φ)) = 0 := by
  by_cases hi : nh hiE hiD (.inl i) = 0
  · by_cases hj : nh hiE hiD (.inr j) = 0
    · have h1 := eig_ann S hiE hiD (Nh_capped Φ hΦ) (.inl i)
      have h2 := eig_ann S hiE hiD h1 (.inr j)
      exact Zh_kill h2 (Or.inl (by rw [hi, hj]; simp))
    · have e : S.c (.inr j) *ᵥ (S.c (.inl i) *ᵥ Φ) = -(S.c (.inl i) *ᵥ (S.c (.inr j) *ᵥ Φ)) := by
        rw [mulVec_mulVec, mulVec_mulVec, ← neg_mulVec,
          eq_neg_of_add_eq_zero_left (S.car_aa (.inr j) (.inl i))]
      rw [e, hΦ _ hj, mulVec_zero, neg_zero, mulVec_zero]
  · rw [hΦ _ hi, mulVec_zero, mulVec_zero]

omit hΦ

variable (hiE hiD) in
/-- The high-high block of the pair amplitude. -/
def Bh (B : Matrix ιe ιd ℂ) : Matrix ιe ιd ℂ := fun i j => if i ∈ hiE ∧ j ∈ hiD then B i j else 0

lemma pairOp_sub (B C : Matrix ιe ιd ℂ) : S.pairOp (B - C) = S.pairOp B - S.pairOp C := by
  simp [CARSystem.pairOp, sub_smul, Finset.sum_sub_distrib]

lemma nh_inl (i : ιe) : nh hiE hiD (.inl i) = if i ∈ hiE then 1 else 0 := rfl
lemma nh_inr (j : ιd) : nh hiE hiD (.inr j) = if j ∈ hiD then 1 else 0 := rfl

include hΦ

lemma u_eig (B : Matrix ιe ιd ℂ) :
    Nh S hiE hiD *ᵥ (S.pairOp (Bh hiE hiD B) *ᵥ Φ) = (2 : ℂ) • (S.pairOp (Bh hiE hiD B) *ᵥ Φ) := by
  simp only [CARSystem.pairOp, Matrix.sum_mulVec, Matrix.mulVec_sum, Matrix.smul_mulVec,
    Matrix.mulVec_smul, Finset.smul_sum]
  refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
  by_cases h : i ∈ hiE ∧ j ∈ hiD
  · rw [smul_comm]
    congr 1
    have h1 := eig_create S hiE hiD (Nh_capped Φ hΦ) (.inr j)
    have h2 := eig_create S hiE hiD h1 (.inl i)
    rw [← mulVec_mulVec, h2, nh_inl, nh_inr, if_pos h.1, if_pos h.2]; norm_num
  · have : Bh hiE hiD B i j = 0 := if_neg h
    simp [this]

lemma w_kill (A : Matrix (ιe ⊕ ιd) (ιe ⊕ ιd) ℂ) (B : Matrix ιe ιd ℂ) (m : ℂ) :
    Zh S hiE hiD *ᵥ ((S.oneBody A + S.pairOp (B - Bh hiE hiD B) + star (S.pairOp B)
      - m • (1 : Matrix X X ℂ)) *ᵥ Φ) = 0 := by
  have hA : Zh S hiE hiD *ᵥ (S.oneBody A *ᵥ Φ) = 0 := by
    simp only [CARSystem.oneBody, Matrix.sum_mulVec, Matrix.mulVec_sum, Matrix.smul_mulVec,
      Matrix.mulVec_smul, ← mulVec_mulVec, t_one hΦ, smul_zero, Finset.sum_const_zero]
  have hP : Zh S hiE hiD *ᵥ (S.pairOp (B - Bh hiE hiD B) *ᵥ Φ) = 0 := by
    simp only [CARSystem.pairOp, Matrix.sum_mulVec, Matrix.mulVec_sum, Matrix.smul_mulVec,
      Matrix.mulVec_smul, ← mulVec_mulVec]
    refine Finset.sum_eq_zero fun i _ => Finset.sum_eq_zero fun j _ => ?_
    by_cases h : i ∈ hiE ∧ j ∈ hiD
    · simp [Bh, h]
    · rw [t_pair hΦ i j (by rw [nh_inl, nh_inr]; split_ifs <;> simp_all), smul_zero]
  have hS : Zh S hiE hiD *ᵥ (star (S.pairOp B) *ᵥ Φ) = 0 := by
    simp only [CARSystem.star_pairOp, Matrix.sum_mulVec, Matrix.mulVec_sum, Matrix.smul_mulVec,
      Matrix.mulVec_smul, ← mulVec_mulVec, t_ann hΦ, smul_zero, Finset.sum_const_zero]
  have hm : Zh S hiE hiD *ᵥ ((m • (1 : Matrix X X ℂ)) *ᵥ Φ) = 0 := by
    rw [Matrix.smul_mulVec, one_mulVec, Matrix.mulVec_smul,
      Zh_kill (Nh_capped Φ hΦ) (Or.inl rfl), smul_zero]
  rw [sub_mulVec, add_mulVec, add_mulVec, Matrix.mulVec_sub, Matrix.mulVec_add, Matrix.mulVec_add,
    hA, hP, hS, hm]; simp

omit hΦ

lemma orth {u w : X → ℂ} (hu : Nh S hiE hiD *ᵥ u = (2 : ℂ) • u) (hw : Zh S hiE hiD *ᵥ w = 0) :
    star u ⬝ᵥ w = 0 := by
  have key : ∀ x, star u ⬝ᵥ (Nh S hiE hiD *ᵥ x) = 2 * (star u ⬝ᵥ x) := by
    intro x
    have := star_dot_conjT (Nh S hiE hiD) u x
    rw [← Matrix.star_eq_conjTranspose, Nh_star] at this
    rw [this, hu, star_smul, smul_dotProduct, smul_eq_mul]
    norm_num
  have h0 : star u ⬝ᵥ (Zh S hiE hiD *ᵥ w) = 0 := by rw [hw, dotProduct_zero]
  rw [Zh, sub_mulVec, ← mulVec_mulVec, dotProduct_sub, key, key] at h0
  linear_combination h0 / 2

include hΦ

lemma starPh_kill (B : Matrix ιe ιd ℂ) : star (S.pairOp (Bh hiE hiD B)) *ᵥ Φ = 0 := by
  simp only [CARSystem.star_pairOp, Matrix.sum_mulVec, Matrix.smul_mulVec, ← mulVec_mulVec]
  refine Finset.sum_eq_zero fun i _ => Finset.sum_eq_zero fun j _ => ?_
  by_cases h : i ∈ hiE ∧ j ∈ hiD
  · rw [hΦ (.inl i) (by rw [nh_inl, if_pos h.1]; norm_num), mulVec_zero, smul_zero]
  · have : Bh hiE hiD B i j = 0 := if_neg h
    simp [this]

omit hΦ in
lemma Rh_zero (B : Matrix ιe ιd ℂ) (a b : ιe ⊕ ιd) (hb : nh hiE hiD b = 0) :
    CARSystem.Rmat (Bh hiE hiD B) a b = 0 := by
  rcases a with k | l <;> rcases b with i | j <;>
    simp only [CARSystem.Rmat, fromBlocks_apply₁₁, fromBlocks_apply₁₂, fromBlocks_apply₂₁,
      fromBlocks_apply₂₂, Matrix.zero_apply, Matrix.mul_apply, Matrix.conjTranspose_apply,
      Matrix.transpose_apply]
  · rw [nh_inl] at hb
    have hi : i ∉ hiE := by intro h; simp [h] at hb
    refine Finset.sum_eq_zero fun j _ => ?_
    simp [Bh, hi]
  · rw [nh_inr] at hb
    have hj : j ∉ hiD := by intro h; simp [h] at hb
    refine Finset.sum_eq_zero fun i _ => ?_
    simp [Bh, hj]

lemma oneBody_Rh_kill (B : Matrix ιe ιd ℂ) :
    S.oneBody (CARSystem.Rmat (Bh hiE hiD B)) *ᵥ Φ = 0 := by
  simp only [CARSystem.oneBody, Matrix.sum_mulVec, Matrix.smul_mulVec, ← mulVec_mulVec]
  refine Finset.sum_eq_zero fun a _ => Finset.sum_eq_zero fun b _ => ?_
  by_cases hb : nh hiE hiD b = 0
  · rw [Rh_zero B a b hb, zero_smul]
  · simp [hΦ b hb]

/-- The two-high output has squared norm exactly V_hh = Σ_high |Bᵢⱼ|². -/
lemma norm_u (h1 : star Φ ⬝ᵥ Φ = 1) (B : Matrix ιe ιd ℂ) :
    star (S.pairOp (Bh hiE hiD B) *ᵥ Φ) ⬝ᵥ (S.pairOp (Bh hiE hiD B) *ᵥ Φ)
      = ∑ i, ∑ j, star (Bh hiE hiD B i j) * Bh hiE hiD B i j := by
  have hc : star (S.pairOp (Bh hiE hiD B)) * S.pairOp (Bh hiE hiD B)
      - S.pairOp (Bh hiE hiD B) * star (S.pairOp (Bh hiE hiD B))
      = (∑ i, ∑ j, star (Bh hiE hiD B i j) * Bh hiE hiD B i j) • (1 : Matrix X X ℂ)
        - S.oneBody (CARSystem.Rmat (Bh hiE hiD B)) := S.pair_comm _
  rw [sub_eq_iff_eq_add'] at hc
  rw [quad, hc, add_mulVec, sub_mulVec, ← mulVec_mulVec, starPh_kill hΦ, mulVec_zero, zero_add,
    oneBody_Rh_kill hΦ, sub_zero, Matrix.smul_mulVec, one_mulVec, dotProduct_smul, h1,
    smul_eq_mul, mul_one]

omit hΦ in
lemma Vh_eq (B : Matrix ιe ιd ℂ) :
    (∑ i, ∑ j, star (Bh hiE hiD B i j) * Bh hiE hiD B i j).re
      = ∑ i ∈ hiE, ∑ j ∈ hiD, Complex.normSq (B i j) := by
  rw [CARSystem.vac_variance_re]
  have e : ∀ i j, Complex.normSq (Bh hiE hiD B i j)
      = if i ∈ hiE then (if j ∈ hiD then Complex.normSq (B i j) else 0) else 0 := by
    intro i j; simp only [Bh]; split_ifs <;> simp_all
  have e2 : ∀ i, ∑ j, Complex.normSq (Bh hiE hiD B i j)
      = if i ∈ hiE then ∑ j ∈ hiD, Complex.normSq (B i j) else 0 := by
    intro i
    by_cases hi : i ∈ hiE
    · simp only [e, if_pos hi]
      rw [← Finset.sum_filter, Finset.filter_mem_eq_inter, Finset.univ_inter]
    · simp [e, hi]
  simp only [e2]
  rw [← Finset.sum_filter, Finset.filter_mem_eq_inter, Finset.univ_inter]

include hΦ

/-- **Proposition 4, necessity, on finitely many modes.** If the high modes start in vacuum, the
output of T − m (any centering m, in particular the mean) splits into the two-high pair-creation
vector and a remainder with at most one high particle; they are orthogonal, and the first has
squared norm Σ_high |Bᵢⱼ|². Hence the variance is at least the high-high vacuum variance. -/
theorem prop4_two_high (h1 : star Φ ⬝ᵥ Φ = 1) (A : Matrix (ιe ⊕ ιd) (ιe ⊕ ιd) ℂ)
    (B : Matrix ιe ιd ℂ) (m : ℂ) :
    let v := (S.oneBody A + S.pairOp B + star (S.pairOp B) - m • (1 : Matrix X X ℂ)) *ᵥ Φ
    ∑ i ∈ hiE, ∑ j ∈ hiD, Complex.normSq (B i j) ≤ (star v ⬝ᵥ v).re := by
  intro v
  set u := S.pairOp (Bh hiE hiD B) *ᵥ Φ
  set w := (S.oneBody A + S.pairOp (B - Bh hiE hiD B) + star (S.pairOp B)
      - m • (1 : Matrix X X ℂ)) *ᵥ Φ
  have hv : v = u + w := by
    simp only [v, u, w, pairOp_sub, ← add_mulVec]
    congr 1; abel
  have huw : star u ⬝ᵥ w = 0 := orth (u_eig hΦ B) (w_kill hΦ A B m)
  have hwu : star w ⬝ᵥ u = 0 := by
    have : star w ⬝ᵥ u = star (star u ⬝ᵥ w) := by
      simp [dotProduct, star_sum, mul_comm]
    rw [this, huw, star_zero]
  have hww := (Complex.le_def.1 (dotProduct_star_self_nonneg w)).1
  simp only [Complex.zero_re] at hww
  rw [hv, star_add, add_dotProduct, dotProduct_add, dotProduct_add, huw, hwu, norm_u hΦ h1,
    ← Vh_eq B]
  simp only [add_zero, zero_add, Complex.add_re]
  linarith

/-- The two-high output alone: its squared norm is exactly Σ_high |Bᵢⱼ|². -/
theorem two_high_norm (h1 : star Φ ⬝ᵥ Φ = 1) (B : Matrix ιe ιd ℂ) :
    (star (S.pairOp (Bh hiE hiD B) *ᵥ Φ) ⬝ᵥ (S.pairOp (Bh hiE hiD B) *ᵥ Φ)).re
      = ∑ i ∈ hiE, ∑ j ∈ hiD, Complex.normSq (B i j) := by
  rw [norm_u hΦ h1, Vh_eq]

end FNE.PaperIV.Prop4
