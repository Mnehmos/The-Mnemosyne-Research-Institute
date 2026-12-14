import FNE.CAR
import FNE.SpectralCut

/-!
# Paper IV Theorem 3: the Slater one-row claim (S047)

The necessity half of Paper IV (2.5) Theorem 3 rests on a claim: every orthonormal low list
f₀, …, f_{N-1} of total mean cost ≤ L has Σₖ ‖C fₖ‖² ≤ 2K², where K bounds the crossing map on
inputs with all modes low and total energy ≤ 3L. S042 used this as the hypothesis `claim` of
`PaperIVCrossing.trace_test`. Here it is proved in any matrix representation of the CAR with a
vacuum vector, with no Wick theorem:

* `vecState`, `vecState_vacuum`, `slVec`, `slaterFun_vec`: the Slater vector a†(f_{N-1})⋯a†(f₀)Ω
  realises the CAR Slater state of `FNE.CAR`.
* `Hop`, `Hop_shift`: H = Σ eₖ cₖ†cₖ obeys H cₗ = cₗ H - eₗ cₗ (proved from the CAR).
* `nsq_a_slater`, `a_slater_proj`: ‖a(u)Ψ‖² = Σₖ |⟨fₖ,u⟩|² and a(u)Ψ = a(Pu)Ψ.
* `energy_a_slater`: ⟨a(u)Ψ, H a(u)Ψ⟩ ≤ ⟨Ψ,HΨ⟩ ‖a(u)Ψ‖² (the removed orbital adds no energy),
  from ‖a(Pu) w‖² ≤ ‖Pu‖² ‖w‖² and cₖ a(Pu) = -a(Pu) cₖ.
* `markov_half`: at least half of ‖a(u)Ψ‖² lies at energy ≤ 2L.
* `cut_a_low`: 1_{H≤2L} a(u) = 1_{H≤2L} a(u) 1_{H≤3L} for low u (each removed leg costs ≤ L).
* `nsq_cross`: on a vector with no high particles ‖Σₕ cₕ† a(gₕ) Φ‖² = Σₕ ‖a(gₕ)Φ‖².
* `slater_claim`, `slater_claim_matrix`: the claim Σₖ ‖C fₖ‖² ≤ 2K².
-/

open scoped BigOperators ComplexOrder
open Matrix

namespace FNE.CAR.Claim

variable {ι X : Type*} [Fintype ι] [DecidableEq ι] [Fintype X] [DecidableEq X]

lemma star_dot_conjT (M : Matrix X X ℂ) (v w : X → ℂ) :
    star v ⬝ᵥ (Mᴴ *ᵥ w) = star (M *ᵥ v) ⬝ᵥ w := by
  rw [dotProduct_mulVec, star_mulVec]

lemma quad (M : Matrix X X ℂ) (w : X → ℂ) :
    star (M *ᵥ w) ⬝ᵥ (M *ᵥ w) = star w ⬝ᵥ ((star M * M) *ᵥ w) := by
  rw [← mulVec_mulVec, star_eq_conjTranspose, star_dot_conjT]

/-- The vector state of a unit vector. -/
noncomputable def vecState (Ω : X → ℂ) (h1 : star Ω ⬝ᵥ Ω = 1) : State (Matrix X X ℂ) where
  ω := { toFun := fun A => star Ω ⬝ᵥ (A *ᵥ Ω)
         map_add' := fun A B => by simp [add_mulVec, dotProduct_add]
         map_smul' := fun c A => by simp [Matrix.smul_mulVec, dotProduct_smul] }
  map_one := by simp [h1]
  map_star A := by
    show star Ω ⬝ᵥ (star A *ᵥ Ω) = star (star Ω ⬝ᵥ (A *ᵥ Ω))
    rw [star_eq_conjTranspose, star_dot_conjT, Matrix.star_dotProduct]
  pos A := by
    show 0 ≤ star Ω ⬝ᵥ ((star A * A) *ᵥ Ω)
    rw [← quad]; exact dotProduct_star_self_nonneg _

variable (S : CARSystem ι (Matrix X X ℂ))

lemma a_mulVec (g : ι → ℂ) (v : X → ℂ) : S.a g *ᵥ v = ∑ i, star (g i) • (S.c i *ᵥ v) := by
  simp [CARSystem.a, Matrix.sum_mulVec, Matrix.smul_mulVec]

lemma vecState_vacuum (Ω : X → ℂ) (h1 : star Ω ⬝ᵥ Ω = 1) (hΩ : ∀ k, S.c k *ᵥ Ω = 0) :
    S.IsVacuum (vecState Ω h1) := by
  intro Y g
  show star Ω ⬝ᵥ ((Y * S.a g) *ᵥ Ω) = 0
  rw [← mulVec_mulVec, a_mulVec]; simp [hΩ]

/-- The Slater vector a†(f_{n-1}) ⋯ a†(f₀) Ω. -/
def slVec (Ω : X → ℂ) (F : ℕ → ι → ℂ) : ℕ → X → ℂ
  | 0 => Ω
  | n + 1 => S.ad (F n) *ᵥ slVec Ω F n

theorem slaterFun_vec (Ω : X → ℂ) (h1 : star Ω ⬝ᵥ Ω = 1) (F : ℕ → ι → ℂ) (n : ℕ)
    (A : Matrix X X ℂ) :
    S.slaterFun (vecState Ω h1).ω F n A = star (slVec S Ω F n) ⬝ᵥ (A *ᵥ slVec S Ω F n) := by
  induction n generalizing A with
  | zero => rfl
  | succ n ih =>
    show S.slaterFun (vecState Ω h1).ω F n (S.conjBy (F n) A) = _
    rw [ih, CARSystem.conjBy_apply, ← mulVec_mulVec, ← mulVec_mulVec, ← S.star_ad,
      star_eq_conjTranspose, star_dot_conjT]
    rfl

lemma ip_im_self (u : ι → ℂ) : (ip u u).im = 0 := by
  simp only [ip, Complex.im_sum, Complex.mul_im, Complex.star_def, Complex.conj_re, Complex.conj_im]
  simp [mul_comm]

/-- ‖a(u) w‖² + ‖a†(u) w‖² = ‖u‖² ‖w‖². -/
lemma a_nsq_add (u : ι → ℂ) (w : X → ℂ) :
    Spectral.nsq (S.a u *ᵥ w) + Spectral.nsq (S.ad u *ᵥ w) = (ip u u).re * Spectral.nsq w := by
  unfold Spectral.nsq
  have hs : star (S.ad u) = S.a u := S.star_ad u
  rw [quad, quad, ← Complex.add_re, ← dotProduct_add, ← add_mulVec, hs]
  change (star w ⬝ᵥ (star (S.a u) * S.a u + S.a u * S.ad u) *ᵥ w).re = _
  rw [show star (S.a u) = S.ad u from rfl, add_comm, S.car_smeared, Matrix.smul_mulVec, one_mulVec,
    dotProduct_smul, smul_eq_mul, Complex.mul_re, ip_im_self, zero_mul, sub_zero]


/-- The one-body energy Σₖ eₖ cₖ† cₖ. -/
noncomputable def Hop (e : ι → ℝ) : Matrix X X ℂ := ∑ k, (e k : ℂ) • (star (S.c k) * S.c k)

lemma Hop_eq_oneBody (e : ι → ℝ) : Hop S e = S.oneBody (Matrix.diagonal fun k => (e k : ℂ)) := by
  simp only [Hop, CARSystem.oneBody, Matrix.diagonal_apply, ite_smul, zero_smul]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [Finset.sum_ite_eq]; simp

lemma Hop_herm (e : ι → ℝ) : (Hop S e).IsHermitian := by
  show star (Hop S e) = Hop S e
  simp [Hop, star_sum, star_smul, star_mul, Complex.star_def, Complex.conj_ofReal]

lemma Hop_quad (e : ι → ℝ) (v : X → ℂ) :
    star v ⬝ᵥ (Hop S e *ᵥ v) = ∑ k, (e k : ℂ) * (star (S.c k *ᵥ v) ⬝ᵥ (S.c k *ᵥ v)) := by
  simp only [Hop, Matrix.sum_mulVec, Matrix.smul_mulVec, dotProduct_sum, dotProduct_smul,
    smul_eq_mul, quad]

lemma Hop_re (e : ι → ℝ) (v : X → ℂ) :
    (star v ⬝ᵥ (Hop S e *ᵥ v)).re = ∑ k, e k * Spectral.nsq (S.c k *ᵥ v) := by
  rw [Hop_quad, Complex.re_sum]
  refine Finset.sum_congr rfl fun k _ => ?_
  rw [Complex.re_ofReal_mul]; rfl

lemma nsq_nonneg' (v : X → ℂ) : 0 ≤ Spectral.nsq v :=
  (Complex.le_def.1 (dotProduct_star_self_nonneg v)).1

lemma Hop_re_nonneg {e : ι → ℝ} (he : ∀ k, 0 ≤ e k) (v : X → ℂ) :
    0 ≤ (star v ⬝ᵥ (Hop S e *ᵥ v)).re := by
  rw [Hop_re]; exact Finset.sum_nonneg fun k _ => mul_nonneg (he k) (nsq_nonneg' _)

lemma term_shift (k l : ι) :
    star (S.c k) * S.c k * S.c l = S.c l * (star (S.c k) * S.c k) - if k = l then S.c l else 0 := by
  have e1 : S.c k * S.c l = -(S.c l * S.c k) := eq_neg_of_add_eq_zero_left (S.car_aa k l)
  have e2 : star (S.c k) * S.c l = (if l = k then 1 else 0) - S.c l * star (S.c k) := by
    rw [← S.car_mixed l k]; abel
  calc star (S.c k) * S.c k * S.c l = -(star (S.c k) * S.c l) * S.c k := by
        rw [mul_assoc, e1]; noncomm_ring
    _ = S.c l * (star (S.c k) * S.c k) - (if l = k then 1 else 0) * S.c k := by
        rw [e2]; noncomm_ring
    _ = _ := by
        by_cases h : k = l
        · subst h; simp
        · simp [h, Ne.symm h]

/-- **Energy shift**: H cₗ = cₗ H - eₗ cₗ. -/
theorem Hop_shift (e : ι → ℝ) (l : ι) :
    Hop S e * S.c l = S.c l * Hop S e - (e l : ℂ) • S.c l := by
  simp only [Hop, Finset.sum_mul, Finset.mul_sum, smul_mul_assoc, mul_smul_comm, term_shift,
    smul_sub, Finset.sum_sub_distrib, smul_ite, smul_zero, Finset.sum_ite_eq']
  simp

lemma Hop_eig_nonneg {e : ι → ℝ} (he : ∀ k, 0 ≤ e k) (i : X) :
    0 ≤ (Hop_herm S e).eigenvalues i := by
  have h := Hop_re_nonneg S he (Spectral.ev (Hop_herm S e) i)
  rwa [Spectral.H_ev, dotProduct_smul, Spectral.ev_on, if_pos rfl, smul_eq_mul, mul_one,
    Complex.ofReal_re] at h

lemma cut_idem {H : Matrix X X ℂ} (hH : H.IsHermitian) (T : Set ℝ) (ψ : X → ℂ) :
    Spectral.cut hH T (Spectral.cut hH T ψ) = Spectral.cut hH T ψ :=
  Spectral.co_ext hH fun j => by rw [Spectral.co_cut, Spectral.co_cut]; split_ifs <;> rfl


/-! ### Inner-product and annihilator algebra -/

lemma ip_swap (f g : ι → ℂ) : ip f g = star (ip g f) := by
  simp [ip, star_sum, mul_comm]

lemma ip_add_right (f g h : ι → ℂ) : ip f (g + h) = ip f g + ip f h := by
  simp [ip, mul_add, Finset.sum_add_distrib]

lemma ip_sub_right (f g h : ι → ℂ) : ip f (g - h) = ip f g - ip f h := by
  simp [ip, mul_sub, Finset.sum_sub_distrib]

lemma ip_sum_right {κ : Type*} (t : Finset κ) (f : ι → ℂ) (c : κ → ℂ) (G : κ → ι → ℂ) :
    ip f (∑ j ∈ t, c j • G j) = ∑ j ∈ t, c j * ip f (G j) := by
  simp only [ip, Finset.sum_apply, Pi.smul_apply, smul_eq_mul, Finset.mul_sum]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun j _ => Finset.sum_congr rfl fun i _ => by ring

lemma ip_sum_left {κ : Type*} (t : Finset κ) (g : ι → ℂ) (c : κ → ℂ) (G : κ → ι → ℂ) :
    ip (∑ j ∈ t, c j • G j) g = ∑ j ∈ t, star (c j) * ip (G j) g := by
  rw [ip_swap, ip_sum_right, star_sum]
  refine Finset.sum_congr rfl fun j _ => ?_
  rw [star_mul', ip_swap (G j) g]

lemma a_add (f g : ι → ℂ) : S.a (f + g) = S.a f + S.a g := by
  simp [CARSystem.a, add_smul, Finset.sum_add_distrib]

lemma nsq_eq_zero {v : X → ℂ} (h : Spectral.nsq v = 0) : v = 0 := by
  have hp := Complex.le_def.1 (dotProduct_star_self_nonneg v)
  have hz : star v ⬝ᵥ v = 0 := Complex.ext (by rw [Complex.zero_re]; exact h) (by simpa using hp.2.symm)
  exact dotProduct_star_self_eq_zero.1 hz

lemma nsq_neg (v : X → ℂ) : Spectral.nsq (-v) = Spectral.nsq v := by
  simp [Spectral.nsq]

lemma c_a_swap (k : ι) (u : ι → ℂ) : S.c k * S.a u = -(S.a u * S.c k) := by
  rw [← S.single_a]; exact S.aa_swap _ _

/-! ### The Slater vector -/

section Slater

variable (Ω : X → ℂ) (h1 : star Ω ⬝ᵥ Ω = 1) (hΩ : ∀ k, S.c k *ᵥ Ω = 0)
  (F : ℕ → ι → ℂ) (N : ℕ) (hF : CARSystem.IsON F N)

/-- Projection of u on the span of the first N orbitals. -/
noncomputable def Pg (u : ι → ℂ) : ι → ℂ := ∑ k ∈ Finset.range N, ip (F k) u • F k

include hF in
lemma ip_F_Pg (u : ι → ℂ) {k : ℕ} (hk : k < N) : ip (F k) (Pg F N u) = ip (F k) u := by
  rw [Pg, ip_sum_right]
  rw [Finset.sum_eq_single_of_mem k (Finset.mem_range.2 hk)]
  · rw [hF k k hk hk, if_pos rfl, mul_one]
  · intro j hj hjk
    rw [hF k j hk (Finset.mem_range.1 hj), if_neg (Ne.symm hjk), mul_zero]

include hF in
lemma ip_Pg_Pg (u : ι → ℂ) :
    (ip (Pg F N u) (Pg F N u)).re = ∑ k ∈ Finset.range N, Complex.normSq (ip (F k) u) := by
  have e : ip (Pg F N u) (Pg F N u) = ∑ k ∈ Finset.range N, star (ip (F k) u) * ip (F k) u := by
    have h := ip_sum_left (Finset.range N) (Pg F N u) (fun k => ip (F k) u) F
    rw [← Pg] at h
    rw [h]
    refine Finset.sum_congr rfl fun k hk => ?_
    rw [ip_F_Pg F N hF u (Finset.mem_range.1 hk)]
  rw [e, Complex.re_sum]
  refine Finset.sum_congr rfl fun k _ => ?_
  rw [mul_comm, Complex.star_def, Complex.mul_conj, Complex.ofReal_re]

include hΩ hF in
theorem ex_slater (A : Matrix X X ℂ) :
    star (slVec S Ω F N) ⬝ᵥ (A *ᵥ slVec S Ω F N)
      = (S.slater (vecState Ω h1) (vecState_vacuum S Ω h1 hΩ) F N hF).ω A :=
  (slaterFun_vec S Ω h1 F N A).symm

include h1 hΩ hF in
lemma slVec_unit : star (slVec S Ω F N) ⬝ᵥ slVec S Ω F N = 1 := by
  have := ex_slater S Ω h1 hΩ F N hF 1
  rw [one_mulVec] at this; rw [this, State.map_one]

include h1 hΩ hF in
/-- ‖a(u) Ψ‖² = Σₖ |⟨fₖ, u⟩|². -/
theorem nsq_a_slater (u : ι → ℂ) :
    Spectral.nsq (S.a u *ᵥ slVec S Ω F N)
      = ∑ k ∈ Finset.range N, Complex.normSq (ip (F k) u) := by
  unfold Spectral.nsq
  rw [quad, show star (S.a u) = S.ad u from rfl, ex_slater S Ω h1 hΩ F N hF, CARSystem.slater_one_body,
    Complex.re_sum]
  refine Finset.sum_congr rfl fun k _ => ?_
  rw [ip_swap u (F k), Complex.star_def, Complex.mul_conj, Complex.ofReal_re]

include h1 hΩ hF in
/-- Orbitals with no high component: every high annihilator kills Ψ. -/
theorem c_slater_zero {h : ι} (hlow : ∀ k < N, F k h = 0) : S.c h *ᵥ slVec S Ω F N = 0 := by
  apply nsq_eq_zero
  rw [← S.single_a, nsq_a_slater S Ω h1 hΩ F N hF]
  refine Finset.sum_eq_zero fun k hk => ?_
  have : ip (F k) (Pi.single h 1) = star (F k h) := by simp [ip, Pi.single_apply]
  rw [this, hlow k (Finset.mem_range.1 hk)]; simp

include h1 hΩ hF in
/-- a(u) Ψ = a(P u) Ψ. -/
theorem a_slater_proj (u : ι → ℂ) :
    S.a u *ᵥ slVec S Ω F N = S.a (Pg F N u) *ᵥ slVec S Ω F N := by
  have hz : S.a (u - Pg F N u) *ᵥ slVec S Ω F N = 0 := by
    apply nsq_eq_zero
    rw [nsq_a_slater S Ω h1 hΩ F N hF]
    refine Finset.sum_eq_zero fun k hk => ?_
    rw [ip_sub_right, ip_F_Pg F N hF u (Finset.mem_range.1 hk), sub_self]; simp
  conv_lhs => rw [show u = Pg F N u + (u - Pg F N u) by abel]
  rw [a_add, add_mulVec, hz, add_zero]

include h1 hΩ hF in
/-- **Removed orbital costs nothing extra**: ⟨a(u)Ψ, H a(u)Ψ⟩ ≤ ⟨Ψ, HΨ⟩ ‖a(u)Ψ‖². -/
theorem energy_a_slater {e : ι → ℝ} (he : ∀ k, 0 ≤ e k) (u : ι → ℂ) :
    (star (S.a u *ᵥ slVec S Ω F N) ⬝ᵥ (Hop S e *ᵥ (S.a u *ᵥ slVec S Ω F N))).re
      ≤ Spectral.nsq (S.a u *ᵥ slVec S Ω F N)
        * (star (slVec S Ω F N) ⬝ᵥ (Hop S e *ᵥ slVec S Ω F N)).re := by
  rw [a_slater_proj S Ω h1 hΩ F N hF u]
  have hn : Spectral.nsq (S.a (Pg F N u) *ᵥ slVec S Ω F N) = (ip (Pg F N u) (Pg F N u)).re := by
    rw [nsq_a_slater S Ω h1 hΩ F N hF, ip_Pg_Pg F N hF]
    exact Finset.sum_congr rfl fun k hk => by rw [ip_F_Pg F N hF u (Finset.mem_range.1 hk)]
  rw [Hop_re, Hop_re, Finset.mul_sum]
  refine Finset.sum_le_sum fun k _ => ?_
  rw [mulVec_mulVec, c_a_swap, neg_mulVec, nsq_neg, ← mulVec_mulVec]
  have h2 := a_nsq_add S (Pg F N u) (S.c k *ᵥ slVec S Ω F N)
  have h3 := nsq_nonneg' (S.ad (Pg F N u) *ᵥ (S.c k *ᵥ slVec S Ω F N))
  rw [hn, mul_left_comm]
  exact mul_le_mul_of_nonneg_left (by linarith) (he k)

include h1 hΩ hF in
/-- **Markov on the removed-orbital vector**: at least half of ‖a(u)Ψ‖² sits at energy ≤ 2L. -/
theorem markov_half {e : ι → ℝ} (he : ∀ k, 0 ≤ e k) {L : ℝ} (hL : 0 < L)
    (hcost : (∑ k ∈ Finset.range N,
      star (F k) ⬝ᵥ (Matrix.diagonal (fun l => (e l : ℂ)) *ᵥ F k)).re ≤ L) (u : ι → ℂ) :
    Spectral.nsq (S.a u *ᵥ slVec S Ω F N)
      ≤ 2 * Spectral.nsq (Spectral.cut (Hop_herm S e) (Set.Iic (2 * L))
          (S.a u *ᵥ slVec S Ω F N)) := by
  have hE : (star (slVec S Ω F N) ⬝ᵥ (Hop S e *ᵥ slVec S Ω F N)).re ≤ L := by
    rw [ex_slater S Ω h1 hΩ F N hF, Hop_eq_oneBody, CARSystem.slater_oneBody]; exact hcost
  have h1' := energy_a_slater S Ω h1 hΩ F N hF he u
  obtain ⟨v, hv⟩ : ∃ v, v = S.a u *ᵥ slVec S Ω F N := ⟨_, rfl⟩
  rw [← hv] at h1' ⊢
  have hm := Spectral.markov (Hop_herm S e) (Hop_eig_nonneg S he) (2 * L) v
  have hsplit := Spectral.nsq_split (Hop_herm S e) (Set.Iic (2 * L)) v
  rw [Set.compl_Iic] at hsplit
  have hn0 := nsq_nonneg' v
  have h4 : Spectral.nsq v * (star (slVec S Ω F N) ⬝ᵥ (Hop S e *ᵥ slVec S Ω F N)).re
      ≤ Spectral.nsq v * L := mul_le_mul_of_nonneg_left hE hn0
  have h5 : L * (2 * Spectral.nsq (Spectral.cut (Hop_herm S e) (Set.Ioi (2 * L)) v))
      ≤ L * Spectral.nsq v := by nlinarith
  have h6 := le_of_mul_le_mul_left h5 hL
  linarith

end Slater

/-- **The removed leg costs at most L**: projecting the input to energy ≤ 3L before a low
annihilation does not change the part of the output at energy ≤ 2L. -/
theorem cut_a_low {e : ι → ℝ} {L : ℝ} (hi : Finset ι) (heL : ∀ l, l ∉ hi → e l ≤ L)
    (u : ι → ℂ) (hu : ∀ l ∈ hi, u l = 0) (ψ : X → ℂ) :
    Spectral.cut (Hop_herm S e) (Set.Iic (2 * L)) (S.a u *ᵥ ψ)
      = Spectral.cut (Hop_herm S e) (Set.Iic (2 * L))
          (S.a u *ᵥ Spectral.cut (Hop_herm S e) (Set.Iic (3 * L)) ψ) := by
  have hψ := Spectral.cut_compl (Hop_herm S e) (Set.Iic (3 * L)) ψ
  rw [Set.compl_Iic] at hψ
  conv_lhs => rw [← hψ]
  rw [mulVec_add, Spectral.cut_add]
  suffices h : Spectral.cut (Hop_herm S e) (Set.Iic (2 * L))
      (S.a u *ᵥ Spectral.cut (Hop_herm S e) (Set.Ioi (3 * L)) ψ) = 0 by rw [h, add_zero]
  rw [a_mulVec, Spectral.cut_sum]
  refine Finset.sum_eq_zero fun l _ => ?_
  rw [Spectral.cut_smul]
  by_cases hl : l ∈ hi
  · rw [hu l hl]; simp
  · rw [Spectral.cut_Y_cut (Hop_herm S e) (Hop_shift S e l) (2 * L) (3 * L)
      (by linarith [heL l hl]), smul_zero]

/-- **No-high decomposition**: on a vector with no high particles, the crossing
X = Σₕ cₕ† a(gₕ) has ‖XΦ‖² = Σₕ ‖a(gₕ)Φ‖². -/
theorem nsq_cross (hi : Finset ι) (g : ι → ι → ℂ) (Φ : X → ℂ) (hΦ : ∀ h ∈ hi, S.c h *ᵥ Φ = 0) :
    Spectral.nsq ((∑ h ∈ hi, star (S.c h) * S.a (g h)) *ᵥ Φ)
      = ∑ h ∈ hi, Spectral.nsq (S.a (g h) *ᵥ Φ) := by
  have pt : ∀ h ∈ hi, ∀ h' ∈ hi,
      star (star (S.c h) *ᵥ (S.a (g h) *ᵥ Φ)) ⬝ᵥ (star (S.c h') *ᵥ (S.a (g h') *ᵥ Φ))
        = if h = h' then star (S.a (g h) *ᵥ Φ) ⬝ᵥ (S.a (g h') *ᵥ Φ) else 0 := by
    intro h hh h' _
    have hx : S.c h *ᵥ (S.a (g h') *ᵥ Φ) = 0 := by
      rw [mulVec_mulVec, c_a_swap, neg_mulVec, ← mulVec_mulVec, hΦ h hh, mulVec_zero, neg_zero]
    have hm : S.c h * star (S.c h') = (if h = h' then 1 else 0) - star (S.c h') * S.c h := by
      rw [← S.car_mixed h h']; abel
    rw [← star_dot_conjT, star_eq_conjTranspose, conjTranspose_conjTranspose, mulVec_mulVec, hm,
      sub_mulVec, ← mulVec_mulVec _ (star (S.c h')) (S.c h), hx, mulVec_zero, sub_zero]
    split_ifs with hhh
    · subst hhh; simp
    · simp
  have e1 : (∑ h ∈ hi, star (S.c h) * S.a (g h)) *ᵥ Φ
      = ∑ h ∈ hi, star (S.c h) *ᵥ (S.a (g h) *ᵥ Φ) := by
    rw [Matrix.sum_mulVec]; simp only [mulVec_mulVec]
  rw [e1]; unfold Spectral.nsq
  rw [star_sum, sum_dotProduct, Complex.re_sum]
  refine Finset.sum_congr rfl fun h hh => ?_
  rw [dotProduct_sum, Finset.sum_congr rfl fun h' hh' => pt h hh h' hh', Finset.sum_ite_eq,
    if_pos hh]

/-- **Paper IV Theorem 3, the Slater one-row claim.** Modes split into low and high (`hi`), all
one-particle energies are ≥ 0 and the low ones are ≤ L. Let f₀, …, f_{N-1} be orthonormal low
orbitals of total mean cost ≤ L, and let the crossing X = Σₕ cₕ† a(gₕ) (rows gₕ supported on low
modes) have norm at most K on every vector with no high particles and energy ≤ 3L. Then
Σₕ Σₖ |⟨fₖ, gₕ⟩|² ≤ 2K², i.e. Σₖ ‖C fₖ‖² ≤ 2K². The proof runs on the Slater vector of the list
in any matrix representation of the CAR with a vacuum vector. -/
theorem slater_claim (Ω : X → ℂ) (h1 : star Ω ⬝ᵥ Ω = 1) (hΩ : ∀ k, S.c k *ᵥ Ω = 0)
    (F : ℕ → ι → ℂ) (N : ℕ) (hF : CARSystem.IsON F N)
    {e : ι → ℝ} (he : ∀ k, 0 ≤ e k) {L : ℝ} (hL : 0 < L)
    (hcost : (∑ k ∈ Finset.range N,
      star (F k) ⬝ᵥ (Matrix.diagonal (fun l => (e l : ℂ)) *ᵥ F k)).re ≤ L)
    (hi : Finset ι) (hlow : ∀ k < N, ∀ h ∈ hi, F k h = 0) (heL : ∀ l, l ∉ hi → e l ≤ L)
    (g : ι → ι → ℂ) (hg : ∀ h l, l ∈ hi → g h l = 0) (K : ℝ)
    (hK : ∀ Φ : X → ℂ, (∀ h ∈ hi, S.c h *ᵥ Φ = 0) →
      Spectral.cut (Hop_herm S e) (Set.Iic (3 * L)) Φ = Φ →
      Spectral.nsq ((∑ h ∈ hi, star (S.c h) * S.a (g h)) *ᵥ Φ) ≤ K ^ 2 * Spectral.nsq Φ) :
    ∑ h ∈ hi, ∑ k ∈ Finset.range N, Complex.normSq (ip (F k) (g h)) ≤ 2 * K ^ 2 := by
  obtain ⟨Φ, hΦ⟩ : ∃ Φ, Φ = Spectral.cut (Hop_herm S e) (Set.Iic (3 * L)) (slVec S Ω F N) :=
    ⟨_, rfl⟩
  have hΦhigh : ∀ h ∈ hi, S.c h *ᵥ Φ = 0 := fun h hh => by
    rw [hΦ]
    exact Spectral.Y_cut_eq_zero (Hop_herm S e) (Hop_shift S e h)
      (c_slater_zero S Ω h1 hΩ F N hF (fun k hk => hlow k hk h hh)) _
  have hΦn : Spectral.nsq Φ ≤ 1 := by
    have := Spectral.nsq_cut_le (Hop_herm S e) (Set.Iic (3 * L)) (slVec S Ω F N)
    have hu : Spectral.nsq (slVec S Ω F N) = 1 := by
      rw [Spectral.nsq, slVec_unit S Ω h1 hΩ F N hF, Complex.one_re]
    rw [hΦ]; linarith
  have hKΦ := hK Φ hΦhigh (by rw [hΦ, cut_idem])
  calc ∑ h ∈ hi, ∑ k ∈ Finset.range N, Complex.normSq (ip (F k) (g h))
      = ∑ h ∈ hi, Spectral.nsq (S.a (g h) *ᵥ slVec S Ω F N) :=
        Finset.sum_congr rfl fun h _ => (nsq_a_slater S Ω h1 hΩ F N hF (g h)).symm
    _ ≤ ∑ h ∈ hi, 2 * Spectral.nsq (Spectral.cut (Hop_herm S e) (Set.Iic (2 * L))
          (S.a (g h) *ᵥ slVec S Ω F N)) :=
        Finset.sum_le_sum fun h _ => markov_half S Ω h1 hΩ F N hF he hL hcost (g h)
    _ = ∑ h ∈ hi, 2 * Spectral.nsq (Spectral.cut (Hop_herm S e) (Set.Iic (2 * L))
          (S.a (g h) *ᵥ Φ)) :=
        Finset.sum_congr rfl fun h _ => by
          rw [hΦ, cut_a_low S hi heL (g h) (fun l hl => hg h l hl)]
    _ ≤ ∑ h ∈ hi, 2 * Spectral.nsq (S.a (g h) *ᵥ Φ) :=
        Finset.sum_le_sum fun h _ => by
          have := Spectral.nsq_cut_le (Hop_herm S e) (Set.Iic (2 * L)) (S.a (g h) *ᵥ Φ)
          linarith
    _ = 2 * Spectral.nsq ((∑ h ∈ hi, star (S.c h) * S.a (g h)) *ᵥ Φ) := by
        rw [nsq_cross S hi g Φ hΦhigh, Finset.mul_sum]
    _ ≤ 2 * K ^ 2 := by nlinarith [sq_nonneg K, nsq_nonneg' Φ]

/-- The claim with a crossing matrix C (rows high, columns low): Σₖ ‖C fₖ‖² ≤ 2K², where the
crossing operator is X = Σₕ cₕ† a(C̄ₕ) = Σₕ Σₗ Cₕₗ cₕ† cₗ. -/
theorem slater_claim_matrix (Ω : X → ℂ) (h1 : star Ω ⬝ᵥ Ω = 1) (hΩ : ∀ k, S.c k *ᵥ Ω = 0)
    (F : ℕ → ι → ℂ) (N : ℕ) (hF : CARSystem.IsON F N)
    {e : ι → ℝ} (he : ∀ k, 0 ≤ e k) {L : ℝ} (hL : 0 < L)
    (hcost : (∑ k ∈ Finset.range N,
      star (F k) ⬝ᵥ (Matrix.diagonal (fun l => (e l : ℂ)) *ᵥ F k)).re ≤ L)
    (hi : Finset ι) (hlow : ∀ k < N, ∀ h ∈ hi, F k h = 0) (heL : ∀ l, l ∉ hi → e l ≤ L)
    (C : Matrix ι ι ℂ) (hC : ∀ h l, l ∈ hi → C h l = 0) (K : ℝ)
    (hK : ∀ Φ : X → ℂ, (∀ h ∈ hi, S.c h *ᵥ Φ = 0) →
      Spectral.cut (Hop_herm S e) (Set.Iic (3 * L)) Φ = Φ →
      Spectral.nsq ((∑ h ∈ hi, star (S.c h) * S.a (fun l => star (C h l))) *ᵥ Φ)
        ≤ K ^ 2 * Spectral.nsq Φ) :
    ∑ k ∈ Finset.range N, ∑ h ∈ hi, Complex.normSq ((C *ᵥ F k) h) ≤ 2 * K ^ 2 := by
  have h := slater_claim S Ω h1 hΩ F N hF he hL hcost hi hlow heL (fun h l => star (C h l))
    (fun h l hl => by simp [hC h l hl]) K hK
  rw [Finset.sum_comm] at h
  convert h using 3 with k _ hh
  have : ip (F k) (fun l => star (C hh l)) = star ((C *ᵥ F k) hh) := by
    simp [ip, mulVec, dotProduct, star_sum, mul_comm]
  rw [this, Complex.star_def, Complex.normSq_conj]

end FNE.CAR.Claim
