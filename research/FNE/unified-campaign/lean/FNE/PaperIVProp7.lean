import FNE.PaperIVProp4
/-
# Paper IV, Proposition 7 and Proposition 4 (sufficiency) on finitely many modes

Paper IV (draft 2.5) Prop 7 proof: "Split the output by the number of particles above L. The low
operator is bounded ... Each one-high contribution has squared norm bounded by a constant times the
mixed squared kernel norm, by orthogonality on the high leg and the CAR bound on the remaining low
leg. Thus the only possible divergence comes from the two-high pair vector. Its squared norm is
exactly the high-high part of J0 ... Centering leaves this component unchanged." This file proves
the finite-mode content of that paragraph for any matrix CAR representation; the same split is the
sufficiency half of Prop 4.

* `one_high_pythag` : outputs c_a† F_a with every high annihilator killing each F_a are orthogonal
  across the high leg, ‖Σ_{a high} c_a† F_a‖² = Σ ‖F_a‖².
* `Yop`, `c_Yop`, `Yop_kill`, `Yop_norm` : the low-leg operator Y = a(f) + a†(g) attached to one high
  mode keeps the high modes empty and has ‖YΦ‖ ≤ ‖f‖ + ‖g‖ (CAR bound, no quasi-free assumption).
* `dec_one`, `dec_pair`, `dec_star`, `mid_eq`, `decomp` : on a capped vector (high modes empty),
  (T − m)Φ = (two-high pair vector) + (T_LL − m)Φ + Σ_{a high} c_a† Y_a Φ.
* `Oh_sq`, `Oh_norm` : the one-high output has squared norm Σ ‖Y_a Φ‖² ≤ 2M, where by `Mf_eq` and
  `Mg_eq` M is the squared Hilbert–Schmidt norm of the high-low block of A plus that of the two
  mixed blocks of B.
* `split_exact` : ‖(T − m)Φ‖² = Σ_high |Bᵢⱼ|² + ‖(T_LL − m)Φ + one-high output‖², exactly, for any m.
* `prop7_finite` : V_high ≤ ‖(T − m)Φ‖² ≤ V_high + (‖(T_LL − m)Φ‖ + √(2M))².

Not here: the continuum estimates (the mixed kernels are Hilbert–Schmidt under the strip
hypothesis, the low-low operator is bounded under the cap), the identification of V_high with the
high-high part of J0, the Plancherel/Sobolev step, and the sharpness counterexample. The constant 2
in 2M is from (x + y)² ≤ 2x² + 2y²; the paper only claims "a constant".
-/


open scoped Matrix BigOperators ComplexOrder
noncomputable section
set_option linter.unusedSectionVars false

namespace FNE.PaperIV.Prop7

open Matrix FNE.CAR FNE.CAR.Claim

variable {X : Type*} [Fintype X] [DecidableEq X]
variable {ι : Type*} [Fintype ι] [DecidableEq ι]
variable (S : CARSystem ι (Matrix X X ℂ))

/-- One-high outputs are orthogonal across the high leg: if every high annihilator kills each Fₐ,
‖Σ_{a∈Hs} cₐ† Fₐ‖² = Σ_{a∈Hs} ‖Fₐ‖². -/
lemma one_high_pythag (Hs : Finset ι) (F : ι → X → ℂ)
    (hF : ∀ h ∈ Hs, ∀ a, S.c h *ᵥ F a = 0) :
    star (∑ a ∈ Hs, star (S.c a) *ᵥ F a) ⬝ᵥ (∑ a ∈ Hs, star (S.c a) *ᵥ F a)
      = ∑ a ∈ Hs, star (F a) ⬝ᵥ F a := by
  have term : ∀ a ∈ Hs, ∀ a' ∈ Hs, star (star (S.c a) *ᵥ F a) ⬝ᵥ (star (S.c a') *ᵥ F a')
      = if a = a' then star (F a) ⬝ᵥ F a' else 0 := by
    intro a ha a' ha'
    have e1 : star (star (S.c a) *ᵥ F a) ⬝ᵥ (star (S.c a') *ᵥ F a')
        = star (F a) ⬝ᵥ (S.c a *ᵥ (star (S.c a') *ᵥ F a')) := by
      rw [← star_dot_conjT, Matrix.star_eq_conjTranspose, conjTranspose_conjTranspose]
    have e2 : S.c a *ᵥ (star (S.c a') *ᵥ F a')
        = (if a = a' then (1 : ℂ) else 0) • F a' - star (S.c a') *ᵥ (S.c a *ᵥ F a') := by
      have hm : S.c a * star (S.c a') = (if a = a' then 1 else 0) - star (S.c a') * S.c a := by
        rw [← S.car_mixed a a']; abel
      rw [mulVec_mulVec, mulVec_mulVec, hm, sub_mulVec]
      split_ifs <;> simp
    rw [e1, e2, hF a ha a', mulVec_zero, sub_zero, dotProduct_smul]
    split_ifs <;> simp
  rw [dotProduct_sum]
  simp only [star_sum, sum_dotProduct]
  refine Finset.sum_congr rfl fun a ha => ?_
  rw [Finset.sum_congr rfl fun a' ha' => term a' ha' a ha, Finset.sum_ite_eq']
  simp [ha]

/-- The low-leg operator attached to a high mode: Y = a(f) + a†(g). -/
def Yop (f g : ι → ℂ) : Matrix X X ℂ := S.a f + S.ad g

lemma c_Yop (h : ι) (f g : ι → ℂ) (hg : g h = 0) :
    S.c h * Yop S f g = -(Yop S f g * S.c h) := by
  have h1 := S.car_aa_smeared (Pi.single h 1) f
  have h2 := S.car_smeared (Pi.single h 1) g
  rw [S.single_a] at h1 h2
  have hip : ip (Pi.single h 1) g = 0 := by simp [ip, Pi.single_apply, hg]
  rw [hip, zero_smul] at h2
  rw [Yop, mul_add, add_mul, neg_add, eq_neg_of_add_eq_zero_left h1,
    eq_neg_of_add_eq_zero_left h2]

variable {S} in
lemma Yop_kill {Φ : X → ℂ} {h : ι} (hΦ : S.c h *ᵥ Φ = 0) (f g : ι → ℂ) (hg : g h = 0) :
    S.c h *ᵥ (Yop S f g *ᵥ Φ) = 0 := by
  rw [mulVec_mulVec, c_Yop S h f g hg, neg_mulVec, ← mulVec_mulVec, hΦ, mulVec_zero, neg_zero]

variable (Φ : X → ℂ)

lemma Yop_norm (h1 : star Φ ⬝ᵥ Φ = 1) (f g : ι → ℂ) :
    ‖WithLp.toLp 2 (Yop S f g *ᵥ Φ)‖ ≤ √(CARSystem.nsq f) + √(CARSystem.nsq g) := by
  set ρ := vecState Φ h1
  have ha : ‖WithLp.toLp 2 (S.a f *ᵥ Φ)‖ ≤ √(CARSystem.nsq f) := by
    have e := Prop5.norm_mulVec_sq Φ h1 (S.a f)
    have hle := S.occ_le ρ f
    have : ‖WithLp.toLp 2 (S.a f *ᵥ Φ)‖ ^ 2 ≤ CARSystem.nsq f := by
      rw [e]; exact hle
    have := Real.abs_le_sqrt this
    rwa [abs_of_nonneg (norm_nonneg _)] at this
  have hd : ‖WithLp.toLp 2 (S.ad g *ᵥ Φ)‖ ≤ √(CARSystem.nsq g) := by
    have e := Prop5.norm_mulVec_sq Φ h1 (S.ad g)
    have h0 := S.occ_nonneg ρ g
    have hh := S.hole_eq ρ g
    have : ‖WithLp.toLp 2 (S.ad g *ᵥ Φ)‖ ^ 2 ≤ CARSystem.nsq g := by
      rw [e, S.star_ad]; linarith
    have := Real.abs_le_sqrt this
    rwa [abs_of_nonneg (norm_nonneg _)] at this
  calc _ = ‖WithLp.toLp 2 (S.a f *ᵥ Φ) + WithLp.toLp 2 (S.ad g *ᵥ Φ)‖ := by
        rw [Yop, add_mulVec, WithLp.toLp_add]
    _ ≤ _ := norm_add_le _ _
    _ ≤ _ := add_le_add ha hd

section TwoSpecies

open FNE.PaperIV.Prop4

variable {ιe ιd : Type*} [Fintype ιe] [DecidableEq ιe] [Fintype ιd] [DecidableEq ιd]
variable (S : CARSystem (ιe ⊕ ιd) (Matrix X X ℂ)) (hiE : Finset ιe) (hiD : Finset ιd)

/-- High modes. -/
def Hs : Finset (ιe ⊕ ιd) := Finset.univ.filter fun a => nh hiE hiD a ≠ 0

/-- Low-low blocks. -/
def ALL (A : Matrix (ιe ⊕ ιd) (ιe ⊕ ιd) ℂ) : Matrix (ιe ⊕ ιd) (ιe ⊕ ιd) ℂ :=
  fun a b => if nh hiE hiD a = 0 ∧ nh hiE hiD b = 0 then A a b else 0
def BLL (B : Matrix ιe ιd ℂ) : Matrix ιe ιd ℂ := fun i j => if i ∉ hiE ∧ j ∉ hiD then B i j else 0

/-- Mixed rows: the low annihilation leg of the number term attached to high mode a. -/
def fY (A : Matrix (ιe ⊕ ιd) (ιe ⊕ ιd) ℂ) (a : ιe ⊕ ιd) : ιe ⊕ ιd → ℂ :=
  fun b => if nh hiE hiD b = 0 then star (A a b) else 0
/-- Mixed rows: the low creation leg of a pair with one high leg. -/
def gY (B : Matrix ιe ιd ℂ) (a : ιe ⊕ ιd) : ιe ⊕ ιd → ℂ :=
  Sum.elim (fun i => Sum.elim (fun _ => 0) (fun j => if j ∈ hiD then 0 else B i j))
    (fun j => Sum.elim (fun i => if i ∈ hiE then 0 else -B i j) (fun _ => 0)) a

lemma gY_high (B : Matrix ιe ιd ℂ) (a h : ιe ⊕ ιd) (hh : nh hiE hiD h ≠ 0) : gY hiE hiD B a h = 0 := by
  rcases a with i | j <;> rcases h with i' | j' <;> simp_all [gY, nh_inl, nh_inr]

variable {S hiE hiD} {Φ : X → ℂ}
variable (hΦ : Capped (S := S) (hiE := hiE) (hiD := hiD) Φ)
include hΦ

lemma dec_star (B : Matrix ιe ιd ℂ) :
    star (S.pairOp B) *ᵥ Φ = star (S.pairOp (BLL hiE hiD B)) *ᵥ Φ := by
  simp only [CARSystem.star_pairOp, Matrix.sum_mulVec, Matrix.smul_mulVec, ← mulVec_mulVec]
  refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
  by_cases hi : i ∈ hiE
  · rw [hΦ (.inl i) (by simp [nh_inl, hi])]; simp
  · by_cases hj : j ∈ hiD
    · have e : S.c (.inr j) *ᵥ (S.c (.inl i) *ᵥ Φ) = -(S.c (.inl i) *ᵥ (S.c (.inr j) *ᵥ Φ)) := by
        rw [mulVec_mulVec, mulVec_mulVec, ← neg_mulVec,
          eq_neg_of_add_eq_zero_left (S.car_aa (.inr j) (.inl i))]
      rw [e, hΦ (.inr j) (by simp [nh_inr, hj])]; simp
    · simp [BLL, hi, hj]

lemma dec_one (A : Matrix (ιe ⊕ ιd) (ιe ⊕ ιd) ℂ) :
    S.oneBody A *ᵥ Φ = S.oneBody (ALL hiE hiD A) *ᵥ Φ
      + ∑ a ∈ Hs hiE hiD, star (S.c a) *ᵥ (S.a (fY hiE hiD A a) *ᵥ Φ) := by
  simp only [CARSystem.oneBody, Matrix.sum_mulVec, Matrix.smul_mulVec, ← mulVec_mulVec, Hs,
    Finset.sum_filter, a_mulVec, Matrix.mulVec_sum, Matrix.mulVec_smul]
  rw [← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun a _ => ?_
  by_cases ha : nh hiE hiD a = 0
  · simp only [ha, ne_eq, not_true_eq_false, if_false, add_zero]
    refine Finset.sum_congr rfl fun b _ => ?_
    by_cases hb : nh hiE hiD b = 0
    · simp [ALL, ha, hb]
    · rw [hΦ b hb]; simp
  · simp only [ha, ne_eq, not_false_eq_true, if_true]
    rw [← Finset.sum_add_distrib]
    refine Finset.sum_congr rfl fun b _ => ?_
    by_cases hb : nh hiE hiD b = 0
    · simp [ALL, fY, ha, hb]
    · rw [hΦ b hb]; simp

omit hΦ in
lemma cc_swap (i : ιe) (j : ιd) (v : X → ℂ) :
    star (S.c (.inr j)) *ᵥ (star (S.c (.inl i)) *ᵥ v) = -(star (S.c (.inl i)) *ᵥ (star (S.c (.inr j)) *ᵥ v)) := by
  have h := congrArg star (S.car_aa (.inl i) (.inr j))
  rw [star_add, star_mul, star_mul, star_zero] at h
  rw [mulVec_mulVec, mulVec_mulVec, ← neg_mulVec, eq_neg_of_add_eq_zero_left h]

omit hΦ in
lemma mid_eq (B : Matrix ιe ιd ℂ) :
    ∑ a ∈ Hs hiE hiD, star (S.c a) *ᵥ (S.ad (gY hiE hiD B a) *ᵥ Φ)
      = ∑ i, ∑ j, (if (i ∈ hiE ∧ j ∉ hiD) ∨ (i ∉ hiE ∧ j ∈ hiD) then B i j else 0) •
          (star (S.c (.inl i)) *ᵥ (star (S.c (.inr j)) *ᵥ Φ)) := by
  rw [Hs, Finset.sum_filter, Fintype.sum_sum_type]
  simp only [CARSystem.ad_eq, Matrix.sum_mulVec, Matrix.smul_mulVec, Matrix.mulVec_sum,
    Matrix.mulVec_smul, Fintype.sum_sum_type, gY, Sum.elim_inl, Sum.elim_inr, nh_inl, nh_inr,
    zero_smul, Finset.sum_const_zero, zero_add, add_zero, cc_swap]
  set Xv := fun (i : ιe) (j : ιd) => star (S.c (.inl i)) *ᵥ (star (S.c (.inr j)) *ᵥ Φ)
  have e1 : ∀ i : ιe, (if (if i ∈ hiE then (1:ℝ) else 0) ≠ 0 then
      ∑ j, (if j ∈ hiD then 0 else B i j) • Xv i j else 0)
      = ∑ j, (if i ∈ hiE ∧ j ∉ hiD then B i j else 0) • Xv i j := by
    intro i
    by_cases hi : i ∈ hiE
    · simp only [hi, if_true, ne_eq, one_ne_zero, not_false_eq_true, true_and]
      refine Finset.sum_congr rfl fun j _ => ?_
      split_ifs <;> simp_all
    · simp [hi]
  have e2 : ∀ j : ιd, (if (if j ∈ hiD then (1:ℝ) else 0) ≠ 0 then
      ∑ i, (if i ∈ hiE then 0 else -B i j) • -Xv i j else 0)
      = ∑ i, (if i ∉ hiE ∧ j ∈ hiD then B i j else 0) • Xv i j := by
    intro j
    by_cases hj : j ∈ hiD
    · simp only [hj, if_true, ne_eq, one_ne_zero, not_false_eq_true, and_true]
      refine Finset.sum_congr rfl fun i _ => ?_
      split_ifs <;> simp_all
    · simp [hj]
  simp only [Xv] at e1 e2
  simp only [e1, e2]
  rw [Finset.sum_comm (f := fun j i => (if i ∉ hiE ∧ j ∈ hiD then B i j else 0) •
    (star (S.c (.inl i)) *ᵥ (star (S.c (.inr j)) *ᵥ Φ))), ← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun j _ => ?_
  rw [← add_smul]
  congr 1
  by_cases hi : i ∈ hiE <;> by_cases hj : j ∈ hiD <;> simp [hi, hj]

omit hΦ in
lemma dec_pair (B : Matrix ιe ιd ℂ) :
    S.pairOp B *ᵥ Φ = S.pairOp (BLL hiE hiD B) *ᵥ Φ
      + ∑ a ∈ Hs hiE hiD, star (S.c a) *ᵥ (S.ad (gY hiE hiD B a) *ᵥ Φ)
      + S.pairOp (Bh hiE hiD B) *ᵥ Φ := by
  rw [mid_eq]
  simp only [CARSystem.pairOp, Matrix.sum_mulVec, Matrix.smul_mulVec, ← mulVec_mulVec,
    ← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
  rw [← add_smul, ← add_smul]
  congr 1
  by_cases hi : i ∈ hiE <;> by_cases hj : j ∈ hiD <;> simp [BLL, Bh, hi, hj]

omit hΦ in
lemma nsq_nonneg' (f : ιe ⊕ ιd → ℂ) : 0 ≤ CARSystem.nsq f := by
  simp only [CARSystem.nsq, ip, Complex.re_sum]
  refine Finset.sum_nonneg fun i _ => ?_
  rw [mul_comm, Complex.mul_re, Complex.star_def, Complex.conj_re, Complex.conj_im]
  nlinarith [sq_nonneg (f i).re, sq_nonneg (f i).im]

omit hΦ in
lemma nsq_eq (f : ιe ⊕ ιd → ℂ) : CARSystem.nsq f = ∑ a, Complex.normSq (f a) := by
  simp only [CARSystem.nsq, ip, Complex.re_sum]
  refine Finset.sum_congr rfl fun a _ => ?_
  rw [Complex.normSq_apply, Complex.mul_re, Complex.star_def, Complex.conj_re, Complex.conj_im]
  ring

omit hΦ in
/-- The number-term part of M is the squared Hilbert–Schmidt norm of the high-low block of A. -/
lemma Mf_eq (A : Matrix (ιe ⊕ ιd) (ιe ⊕ ιd) ℂ) :
    ∑ a ∈ Hs hiE hiD, CARSystem.nsq (fY hiE hiD A a)
      = ∑ a ∈ Hs hiE hiD, ∑ b ∈ Finset.univ.filter (fun b => nh hiE hiD b = 0),
          Complex.normSq (A a b) := by
  refine Finset.sum_congr rfl fun a _ => ?_
  rw [nsq_eq, Finset.sum_filter]
  refine Finset.sum_congr rfl fun b _ => ?_
  by_cases hb : nh hiE hiD b = 0 <;> simp [fY, hb]

omit hΦ in
/-- The pair part of M is the squared Hilbert–Schmidt norm of the two mixed blocks of B. -/
lemma Mg_eq (B : Matrix ιe ιd ℂ) :
    ∑ a ∈ Hs hiE hiD, CARSystem.nsq (gY hiE hiD B a)
      = ∑ i, ∑ j, if (i ∈ hiE ∧ j ∉ hiD) ∨ (i ∉ hiE ∧ j ∈ hiD) then Complex.normSq (B i j) else 0 := by
  rw [Hs, Finset.sum_filter, Fintype.sum_sum_type]
  simp only [nsq_eq, Fintype.sum_sum_type, gY, Sum.elim_inl, Sum.elim_inr, nh_inl, nh_inr,
    map_zero, Finset.sum_const_zero, zero_add, add_zero]
  have e1 : ∀ i : ιe, (if (if i ∈ hiE then (1:ℝ) else 0) ≠ 0 then
      ∑ j, Complex.normSq (if j ∈ hiD then 0 else B i j) else 0)
      = ∑ j, (if i ∈ hiE ∧ j ∉ hiD then Complex.normSq (B i j) else 0) := by
    intro i
    by_cases hi : i ∈ hiE
    · simp only [hi, if_true, ne_eq, one_ne_zero, not_false_eq_true, true_and]
      refine Finset.sum_congr rfl fun j _ => ?_
      split_ifs <;> simp_all
    · simp [hi]
  have e2 : ∀ j : ιd, (if (if j ∈ hiD then (1:ℝ) else 0) ≠ 0 then
      ∑ i, Complex.normSq (if i ∈ hiE then 0 else -B i j) else 0)
      = ∑ i, (if i ∉ hiE ∧ j ∈ hiD then Complex.normSq (B i j) else 0) := by
    intro j
    by_cases hj : j ∈ hiD
    · simp only [hj, if_true, ne_eq, one_ne_zero, not_false_eq_true, and_true]
      refine Finset.sum_congr rfl fun i _ => ?_
      split_ifs <;> simp_all
    · simp [hj]
  simp only [e1, e2]
  rw [Finset.sum_comm (f := fun j i => if i ∉ hiE ∧ j ∈ hiD then Complex.normSq (B i j) else 0),
    ← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun j _ => ?_
  by_cases hi : i ∈ hiE <;> by_cases hj : j ∈ hiD <;> simp [hi, hj]

/-- The low-low part of T − m. -/
def TLL (A : Matrix (ιe ⊕ ιd) (ιe ⊕ ιd) ℂ) (B : Matrix ιe ιd ℂ) (m : ℂ) : Matrix X X ℂ :=
  S.oneBody (ALL hiE hiD A) + S.pairOp (BLL hiE hiD B) + star (S.pairOp (BLL hiE hiD B))
    - m • (1 : Matrix X X ℂ)

/-- The one-high output. -/
def Oh (A : Matrix (ιe ⊕ ιd) (ιe ⊕ ιd) ℂ) (B : Matrix ιe ιd ℂ) (Φ : X → ℂ) : X → ℂ :=
  ∑ a ∈ Hs hiE hiD, star (S.c a) *ᵥ (Yop S (fY hiE hiD A a) (gY hiE hiD B a) *ᵥ Φ)

/-- Output decomposition by the number of high particles: zero, one, two. -/
lemma decomp (A : Matrix (ιe ⊕ ιd) (ιe ⊕ ιd) ℂ) (B : Matrix ιe ιd ℂ) (m : ℂ) :
    (S.oneBody A + S.pairOp B + star (S.pairOp B) - m • (1 : Matrix X X ℂ)) *ᵥ Φ
      = S.pairOp (Bh hiE hiD B) *ᵥ Φ + (TLL (S := S) (hiE := hiE) (hiD := hiD) A B m *ᵥ Φ
        + Oh (S := S) (hiE := hiE) (hiD := hiD) A B Φ) := by
  rw [sub_mulVec, add_mulVec, add_mulVec, dec_one hΦ, dec_pair, dec_star hΦ, TLL, Oh,
    sub_mulVec, add_mulVec, add_mulVec]
  simp only [Yop, add_mulVec, Matrix.mulVec_add, Finset.sum_add_distrib]
  abel

/-- The one-high output has squared norm Σ_{a high} ‖Yₐ Φ‖². -/
lemma Oh_sq (A : Matrix (ιe ⊕ ιd) (ιe ⊕ ιd) ℂ) (B : Matrix ιe ιd ℂ) :
    star (Oh (S := S) (hiE := hiE) (hiD := hiD) A B Φ) ⬝ᵥ Oh (S := S) (hiE := hiE) (hiD := hiD) A B Φ
      = ∑ a ∈ Hs hiE hiD, star (Yop S (fY hiE hiD A a) (gY hiE hiD B a) *ᵥ Φ)
          ⬝ᵥ (Yop S (fY hiE hiD A a) (gY hiE hiD B a) *ᵥ Φ) := by
  refine one_high_pythag S (Hs hiE hiD) (fun a => Yop S (fY hiE hiD A a) (gY hiE hiD B a) *ᵥ Φ) ?_
  intro h hh a
  have hh' : nh hiE hiD h ≠ 0 := (Finset.mem_filter.1 hh).2
  exact Yop_kill (hΦ h hh') _ _ (gY_high hiE hiD B a h hh')

lemma Oh_norm (h1 : star Φ ⬝ᵥ Φ = 1) (A : Matrix (ιe ⊕ ιd) (ιe ⊕ ιd) ℂ) (B : Matrix ιe ιd ℂ) :
    ‖WithLp.toLp 2 (Oh (S := S) (hiE := hiE) (hiD := hiD) A B Φ)‖
      ≤ √(2 * ∑ a ∈ Hs hiE hiD, (CARSystem.nsq (fY hiE hiD A a) + CARSystem.nsq (gY hiE hiD B a))) := by
  apply Real.le_sqrt_of_sq_le
  rw [Prop5.norm_toLp_sq, Oh_sq hΦ, Complex.re_sum, Finset.mul_sum]
  refine Finset.sum_le_sum fun a _ => ?_
  have hY := Yop_norm S Φ h1 (fY hiE hiD A a) (gY hiE hiD B a)
  rw [← Prop5.norm_toLp_sq]
  have hf := nsq_nonneg' (fY hiE hiD A a)
  have hg := nsq_nonneg' (gY hiE hiD B a)
  have sf := Real.sq_sqrt hf
  have sg := Real.sq_sqrt hg
  have n0 := norm_nonneg (WithLp.toLp 2 (Yop S (fY hiE hiD A a) (gY hiE hiD B a) *ᵥ Φ))
  have := pow_le_pow_left₀ n0 hY 2
  nlinarith [sq_nonneg (√(CARSystem.nsq (fY hiE hiD A a)) - √(CARSystem.nsq (gY hiE hiD B a))),
    Real.sqrt_nonneg (CARSystem.nsq (fY hiE hiD A a)), Real.sqrt_nonneg (CARSystem.nsq (gY hiE hiD B a))]

/-- **Exact split.** The squared output norm is the high-high vacuum variance plus the squared
norm of the zero- and one-high remainder. -/
theorem split_exact (h1 : star Φ ⬝ᵥ Φ = 1) (A : Matrix (ιe ⊕ ιd) (ιe ⊕ ιd) ℂ)
    (B : Matrix ιe ιd ℂ) (m : ℂ) :
    ‖WithLp.toLp 2 ((S.oneBody A + S.pairOp B + star (S.pairOp B) - m • (1 : Matrix X X ℂ)) *ᵥ Φ)‖ ^ 2
      = ∑ i ∈ hiE, ∑ j ∈ hiD, Complex.normSq (B i j)
        + ‖WithLp.toLp 2 (TLL (S := S) (hiE := hiE) (hiD := hiD) A B m *ᵥ Φ
            + Oh (S := S) (hiE := hiE) (hiD := hiD) A B Φ)‖ ^ 2 := by
  set u := S.pairOp (Bh hiE hiD B) *ᵥ Φ
  set w := TLL (S := S) (hiE := hiE) (hiD := hiD) A B m *ᵥ Φ + Oh (S := S) (hiE := hiE) (hiD := hiD) A B Φ
  have hv := decomp hΦ A B m
  have hw' : w = (S.oneBody A + S.pairOp (B - Bh hiE hiD B) + star (S.pairOp B)
      - m • (1 : Matrix X X ℂ)) *ᵥ Φ := by
    have : (S.oneBody A + S.pairOp (B - Bh hiE hiD B) + star (S.pairOp B)
        - m • (1 : Matrix X X ℂ)) *ᵥ Φ
        = (S.oneBody A + S.pairOp B + star (S.pairOp B) - m • (1 : Matrix X X ℂ)) *ᵥ Φ - u := by
      simp only [u, pairOp_sub, ← sub_mulVec]
      congr 1; abel
    rw [this, hv, add_sub_cancel_left]
  have huw : star u ⬝ᵥ w = 0 := by rw [hw']; exact Prop4.orth (u_eig hΦ B) (w_kill hΦ A B m)
  have hwu : star w ⬝ᵥ u = 0 := by
    have : star w ⬝ᵥ u = star (star u ⬝ᵥ w) := by simp [dotProduct, star_sum, mul_comm]
    rw [this, huw, star_zero]
  have hv' : (S.oneBody A + S.pairOp B + star (S.pairOp B) - m • (1 : Matrix X X ℂ)) *ᵥ Φ
      = u + w := hv
  have hu2 : star u ⬝ᵥ u = ∑ i, ∑ j, star (Bh hiE hiD B i j) * Bh hiE hiD B i j :=
    norm_u hΦ h1 B
  clear_value u w
  rw [hv', Prop5.norm_toLp_sq, Prop5.norm_toLp_sq, star_add, add_dotProduct, dotProduct_add,
    dotProduct_add, huw, hwu, hu2, ← Vh_eq B]
  simp

/-- **Proposition 7 / Proposition 4 sufficiency, finite core.** For a unit vector whose high modes
start in vacuum, any centering m:
Σ_high |Bᵢⱼ|² ≤ ‖(T − m)Φ‖² ≤ Σ_high |Bᵢⱼ|² + (‖(T_LL − m)Φ‖ + √(2 M))²,
where M = Σ_{a high} (‖high-low row of A at a‖² + ‖mixed pair row of B at a‖²). So the only
possible divergence is the two-high vacuum variance. -/
theorem prop7_finite (h1 : star Φ ⬝ᵥ Φ = 1) (A : Matrix (ιe ⊕ ιd) (ιe ⊕ ιd) ℂ)
    (B : Matrix ιe ιd ℂ) (m : ℂ) :
    ∑ i ∈ hiE, ∑ j ∈ hiD, Complex.normSq (B i j)
        ≤ ‖WithLp.toLp 2 ((S.oneBody A + S.pairOp B + star (S.pairOp B)
            - m • (1 : Matrix X X ℂ)) *ᵥ Φ)‖ ^ 2 ∧
    ‖WithLp.toLp 2 ((S.oneBody A + S.pairOp B + star (S.pairOp B)
        - m • (1 : Matrix X X ℂ)) *ᵥ Φ)‖ ^ 2
      ≤ ∑ i ∈ hiE, ∑ j ∈ hiD, Complex.normSq (B i j)
        + (‖WithLp.toLp 2 (TLL (S := S) (hiE := hiE) (hiD := hiD) A B m *ᵥ Φ)‖
          + √(2 * ∑ a ∈ Hs hiE hiD,
              (CARSystem.nsq (fY hiE hiD A a) + CARSystem.nsq (gY hiE hiD B a)))) ^ 2 := by
  rw [split_exact hΦ h1 A B m]
  refine ⟨le_add_of_nonneg_right (sq_nonneg _), add_le_add le_rfl ?_⟩
  refine pow_le_pow_left₀ (norm_nonneg _) ?_ 2
  rw [WithLp.toLp_add]
  exact (norm_add_le _ _).trans (add_le_add le_rfl (Oh_norm hΦ h1 A B))

end TwoSpecies

end FNE.PaperIV.Prop7
