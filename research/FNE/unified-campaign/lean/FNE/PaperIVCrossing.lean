/-
# Paper IV (draft 2.5), Theorem 3: the trace test on a finite compression

Necessity of the trace test. The paper's claim: every orthonormal low list of total mean cost ≤ L
has crossing squared norm Σ‖C_{L,R} fᵢ‖² ≤ 2K_L². Greedy grouping turns this into a bound for
every list, and the positive eigenspace of a compression then gives the trace test with
c_L = 4K_L²/L. Formalized (no sorry):
* `Greedy.greedy_bound` : greedy grouping. If every subfamily of cost ≤ L carries mass ≤ B and each
   cost lies in [0, L], the whole family carries ≤ B + (2B/L)·(total cost).
* `Crossing.trace_test` : on a finite space where every unit vector costs ≤ L, the claim gives
   Σ max(λᵢ, 0) ≤ B for the eigenvalues of C†C - (2B/L)H.
* `Crossing.re_inner_le_posTrace`, `Crossing.norm_bound_of_trace` : the converse one-dimensional
   tests, ‖Cf‖² ≤ R‖f‖² + c⟨f, Hf⟩ when the positive trace of C†C - cH is ≤ R.
* `Crossing.crossing_bound` : both directions combined.
The claim itself (Slater determinant, one-row annihilation, Markov on spectator energy), the
uniform boundedness step and the continuum limits R → ∞ are not formalized here.
-/
import Mathlib.Analysis.InnerProductSpace.Spectrum
import Mathlib.Analysis.InnerProductSpace.Adjoint

open scoped BigOperators

noncomputable section

namespace FNE.PaperIV.Greedy

/-- x-sum and q-sum of a list of (q, x) pairs. -/
def Sx (l : List (ℝ × ℝ)) : ℝ := (l.map Prod.snd).sum
def Sq (l : List (ℝ × ℝ)) : ℝ := (l.map Prod.fst).sum

@[simp] lemma Sx_nil : Sx [] = 0 := rfl
@[simp] lemma Sq_nil : Sq [] = 0 := rfl
@[simp] lemma Sx_cons (a : ℝ × ℝ) (l) : Sx (a :: l) = a.2 + Sx l := by simp [Sx]
@[simp] lemma Sq_cons (a : ℝ × ℝ) (l) : Sq (a :: l) = a.1 + Sq l := by simp [Sq]
@[simp] lemma Sx_append (l m : List (ℝ × ℝ)) : Sx (l ++ m) = Sx l + Sx m := by simp [Sx]
@[simp] lemma Sq_append (l m : List (ℝ × ℝ)) : Sq (l ++ m) = Sq l + Sq m := by simp [Sq]

lemma Sx_nonneg (l : List (ℝ × ℝ)) (h : ∀ p ∈ l, 0 ≤ p.2) : 0 ≤ Sx l := by
  induction l with
  | nil => simp
  | cons a t ih =>
    simp only [Sx_cons]
    exact add_nonneg (h a (by simp)) (ih fun p hp => h p (by simp [hp]))

/-- Maximal prefix below a threshold. -/
lemma split_prefix (l : List (ℝ × ℝ)) (h : ∀ p ∈ l, 0 ≤ p.2) (T : ℝ) (hT : 0 ≤ T) :
    ∃ l1 l2, l = l1 ++ l2 ∧ Sx l1 ≤ T ∧ ∀ a t, l2 = a :: t → T < Sx l1 + a.2 := by
  induction l generalizing T with
  | nil => exact ⟨[], [], rfl, by simpa using hT, fun a t h => by simp at h⟩
  | cons a t ih =>
    by_cases ha : T < a.2
    · exact ⟨[], a :: t, rfl, by simpa using hT, fun b s hb => by
        simp only [List.cons.injEq] at hb; rw [← hb.1]; simpa using ha⟩
    · push_neg at ha
      obtain ⟨l1, l2, e, h1, h2⟩ := ih (fun p hp => h p (by simp [hp])) (T - a.2) (by linarith)
      refine ⟨a :: l1, l2, by simp [e], by simp only [Sx_cons]; linarith, fun b s hb => ?_⟩
      have := h2 b s hb
      simp only [Sx_cons]; linarith

/-- **Paper IV Thm 3 (necessity), greedy grouping.** If every subfamily of cost at most L carries
q-mass at most B, and each single cost lies in [0, L], then the whole family carries at most
B + (2B/L) × (total cost): consecutive greedy groups pair up to cost more than L. -/
theorem greedy_aux (B L : ℝ) (hB : 0 ≤ B) (hL : 0 < L) (N : ℕ) :
    ∀ l : List (ℝ × ℝ), l.length ≤ N → (∀ p ∈ l, 0 ≤ p.2 ∧ p.2 ≤ L) →
      (∀ l', l'.Sublist l → Sx l' ≤ L → Sq l' ≤ B) → Sq l ≤ B + 2 * B / L * Sx l := by
  have hc : 0 ≤ 2 * B / L := by positivity
  induction N with
  | zero =>
    intro l hl _ _
    have : l = [] := List.eq_nil_of_length_eq_zero (by omega)
    subst this; simp [hB]
  | succ N ih =>
    intro l hlen hx hsub
    have hx0 : ∀ p ∈ l, 0 ≤ p.2 := fun p hp => (hx p hp).1
    obtain ⟨l1, l2, e, h1, h2⟩ := split_prefix l hx0 L hL.le
    subst e
    have hq1 : Sq l1 ≤ B := hsub l1 (List.sublist_append_left _ _) h1
    have hS1 : 0 ≤ Sx l1 := Sx_nonneg l1 fun p hp => hx0 p (by simp [hp])
    rcases l2 with _ | ⟨a, t⟩
    · simp only [List.append_nil] at *
      nlinarith [mul_nonneg hc hS1]
    · have ha : L < Sx l1 + a.2 := h2 a t rfl
      have hxt : ∀ p ∈ a :: t, 0 ≤ p.2 := fun p hp => hx0 p (by simp [hp])
      obtain ⟨m1, m2, e2, hm1, hm2⟩ := split_prefix (a :: t) hxt L hL.le
      have hm1ne : ∃ s, m1 = a :: s := by
        rcases m1 with _ | ⟨b, s⟩
        · simp only [List.nil_append] at e2
          have h3 := hm2 a t e2.symm
          have h4 := (hx a (by simp)).2
          simp only [Sx_nil, zero_add] at h3; linarith
        · simp only [List.cons_append, List.cons.injEq] at e2
          exact ⟨s, by rw [e2.1]⟩
      obtain ⟨s, rfl⟩ := hm1ne
      have hss : 0 ≤ Sx s := Sx_nonneg s fun p hp => hxt p (by rw [e2]; simp [hp])
      have hq2 : Sq (a :: s) ≤ B :=
        hsub _ (by rw [e2]; exact (List.sublist_append_left _ _).trans (List.sublist_append_right _ _)) hm1
      have hlen2 : m2.length ≤ N := by
        have := congrArg List.length e2
        simp only [List.length_cons, List.length_append] at this hlen
        omega
      have hq3 : Sq m2 ≤ B + 2 * B / L * Sx m2 :=
        ih m2 hlen2 (fun p hp => hx p (by rw [e2]; simp [hp]))
          (fun l' hl' h' => hsub l' (by rw [e2]; exact hl'.trans ((List.sublist_append_right _ _).trans
            (List.sublist_append_right _ _))) h')
      rw [e2]
      simp only [Sq_append, Sx_append, Sq_cons, Sx_cons] at *
      have key : 2 * B ≤ 2 * B / L * (Sx l1 + (a.2 + Sx s)) := by
        rw [div_mul_eq_mul_div, le_div_iff₀ hL]
        nlinarith
      nlinarith

/-- **Paper IV Thm 3 (necessity), greedy grouping.** If every subfamily of cost at most L carries
q-mass at most B, and each single cost lies in [0, L], then the whole family carries at most
B + (2B/L) × (total cost): consecutive greedy groups pair up to cost more than L. -/
theorem greedy_bound (B L : ℝ) (hB : 0 ≤ B) (hL : 0 < L) (l : List (ℝ × ℝ))
    (hx : ∀ p ∈ l, 0 ≤ p.2 ∧ p.2 ≤ L) (hsub : ∀ l', l'.Sublist l → Sx l' ≤ L → Sq l' ≤ B) :
    Sq l ≤ B + 2 * B / L * Sx l :=
  greedy_aux B L hB hL l.length l le_rfl hx hsub

end FNE.PaperIV.Greedy

namespace FNE.PaperIV.Crossing

open Greedy

variable {E F : Type*} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [FiniteDimensional ℂ E]
  [NormedAddCommGroup F] [InnerProductSpace ℂ F] [FiniteDimensional ℂ F]

local notation "⟪" x ", " y "⟫" => @inner ℂ _ _ x y

/-- Mean one-particle energy ⟨f, H f⟩. -/
def cost (H : E →ₗ[ℂ] E) (f : E) : ℝ := (⟪f, H f⟫).re

/-- The trace-test operator C†C - c H. -/
def Mop (C : E →ₗ[ℂ] F) (H : E →ₗ[ℂ] E) (c : ℝ) : E →ₗ[ℂ] E :=
  LinearMap.adjoint C ∘ₗ C - (c : ℂ) • H

lemma Mop_symm (C : E →ₗ[ℂ] F) {H : E →ₗ[ℂ] E} (hH : H.IsSymmetric) (c : ℝ) :
    (Mop C H c).IsSymmetric := by
  have h1 : (LinearMap.adjoint C ∘ₗ C).IsSymmetric := by
    intro x y
    simp only [LinearMap.coe_comp, Function.comp_apply]
    rw [LinearMap.adjoint_inner_left, LinearMap.adjoint_inner_right]
  exact h1.sub (hH.smul (by simp))

lemma re_inner_Mop (C : E →ₗ[ℂ] F) (H : E →ₗ[ℂ] E) (c : ℝ) (v : E) :
    (⟪v, Mop C H c v⟫).re = ‖C v‖ ^ 2 - c * cost H v := by
  simp only [Mop, LinearMap.sub_apply, LinearMap.coe_comp, Function.comp_apply,
    LinearMap.smul_apply, inner_sub_right, inner_smul_right, LinearMap.adjoint_inner_right,
    inner_self_eq_norm_sq_to_K, cost, Complex.sub_re, Complex.re_ofReal_mul]
  norm_cast

/-- **Paper IV Theorem 3, necessity (finite compression).** Let every unit vector of the low space
cost at most L, and suppose the crossing map C sends every orthonormal list of total cost ≤ L to
squared norm ≤ B (the paper's claim, B = 2K_L²). Then with c = 2B/L the positive trace of
C†C - c H is at most B: the paper's c_L = 4K_L²/L and trace bound. -/
theorem trace_test (C : E →ₗ[ℂ] F) {H : E →ₗ[ℂ] E} (hH : H.IsSymmetric) {B L : ℝ} (hB : 0 ≤ B)
    (hL : 0 < L) (hc0 : ∀ f, 0 ≤ cost H f) (hcap : ∀ f, cost H f ≤ L * ‖f‖ ^ 2) {n : ℕ}
    (hn : Module.finrank ℂ E = n)
    (claim : ∀ (b : OrthonormalBasis (Fin n) ℂ E) (t : Finset (Fin n)),
      ∑ i ∈ t, cost H (b i) ≤ L → ∑ i ∈ t, ‖C (b i)‖ ^ 2 ≤ B) :
    ∑ i, max ((Mop_symm C hH (2 * B / L)).eigenvalues hn i) 0 ≤ B := by
  set hM := Mop_symm C hH (2 * B / L)
  set b := hM.eigenvectorBasis hn
  set lam := hM.eigenvalues hn
  have hlam : ∀ i, lam i = ‖C (b i)‖ ^ 2 - 2 * B / L * cost H (b i) := by
    intro i
    rw [← re_inner_Mop, hM.apply_eigenvectorBasis, inner_smul_right, inner_self_eq_norm_sq_to_K,
      b.orthonormal.1 i]
    simp [lam]
  set t := Finset.univ.filter fun i => 0 < lam i
  have hsplit : ∑ i, max (lam i) 0 = ∑ i ∈ t, lam i := by
    rw [Finset.sum_filter]
    refine Finset.sum_congr rfl fun i _ => ?_
    split_ifs with h
    · exact max_eq_left h.le
    · exact max_eq_right (not_lt.1 h)
  rw [hsplit]
  let g : Fin n → ℝ × ℝ := fun i => (‖C (b i)‖ ^ 2, cost H (b i))
  have hg : ∀ l' : List (Fin n), l'.Nodup → Sq (l'.map g) = ∑ i ∈ l'.toFinset, ‖C (b i)‖ ^ 2 ∧
      Sx (l'.map g) = ∑ i ∈ l'.toFinset, cost H (b i) := by
    intro l' hl'
    simp only [Sq, Sx, List.map_map, List.sum_toFinset _ hl']
    exact ⟨rfl, rfl⟩
  have hunit : ∀ i, cost H (b i) ≤ L := fun i => by
    have := hcap (b i); rwa [b.orthonormal.1 i, one_pow, mul_one] at this
  have key := greedy_bound B L hB hL (t.toList.map g)
    (fun p hp => by
      obtain ⟨i, _, rfl⟩ := List.mem_map.1 hp
      exact ⟨hc0 _, hunit i⟩)
    (fun l' hl' hx => by
      obtain ⟨l'', hsub, rfl⟩ := List.sublist_map_iff.1 hl'
      have hnd : l''.Nodup := hsub.nodup (Finset.nodup_toList t)
      rw [(hg l'' hnd).1]
      rw [(hg l'' hnd).2] at hx
      exact claim b _ hx)
  rw [(hg _ (Finset.nodup_toList t)).1, (hg _ (Finset.nodup_toList t)).2, Finset.toList_toFinset] at key
  simp_rw [hlam]
  rw [Finset.sum_sub_distrib, ← Finset.mul_sum]
  linarith

/-- A symmetric operator's form is at most its positive trace times ‖f‖². -/
lemma re_inner_le_posTrace {T : E →ₗ[ℂ] E} (hT : T.IsSymmetric) {n : ℕ} (hn : Module.finrank ℂ E = n)
    (f : E) : (⟪f, T f⟫).re ≤ (∑ i, max (hT.eigenvalues hn i) 0) * ‖f‖ ^ 2 := by
  set b := hT.eigenvectorBasis hn
  set lam := hT.eigenvalues hn
  have hf : f = ∑ i, ⟪b i, f⟫ • b i := (b.sum_repr' f).symm
  have hTf : T f = ∑ i, (⟪b i, f⟫ * lam i) • b i := by
    conv_lhs => rw [hf]
    rw [map_sum]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [map_smul, hT.apply_eigenvectorBasis, smul_smul]
    rfl
  have hform : (⟪f, T f⟫).re = ∑ i, lam i * ‖⟪b i, f⟫‖ ^ 2 := by
    rw [hTf, inner_sum, Complex.re_sum]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [inner_smul_right, ← inner_conj_symm f (b i)]
    rw [show ⟪b i, f⟫ * (lam i : ℂ) * (starRingEnd ℂ) ⟪b i, f⟫
        = (lam i : ℂ) * (⟪b i, f⟫ * (starRingEnd ℂ) ⟪b i, f⟫) by ring, Complex.mul_conj,
      Complex.normSq_eq_norm_sq]
    norm_cast
  rw [hform, Finset.sum_mul]
  refine Finset.sum_le_sum fun i _ => ?_
  have hc : ‖⟪b i, f⟫‖ ^ 2 ≤ ‖f‖ ^ 2 := by
    have := norm_inner_le_norm (𝕜 := ℂ) (b i) f
    rw [b.orthonormal.1 i, one_mul] at this
    exact pow_le_pow_left₀ (norm_nonneg _) this 2
  calc lam i * ‖⟪b i, f⟫‖ ^ 2 ≤ max (lam i) 0 * ‖⟪b i, f⟫‖ ^ 2 :=
        mul_le_mul_of_nonneg_right (le_max_left _ _) (by positivity)
    _ ≤ max (lam i) 0 * ‖f‖ ^ 2 := mul_le_mul_of_nonneg_left hc (le_max_right _ _)

/-- **Paper IV Theorem 3, the trace test gives the norm bound (one-dimensional tests).** If the
positive trace of C†C - c H is at most R, then ‖C f‖² ≤ R‖f‖² + c⟨f, H f⟩ for every f. -/
theorem norm_bound_of_trace (C : E →ₗ[ℂ] F) {H : E →ₗ[ℂ] E} (hH : H.IsSymmetric) (c R : ℝ) {n : ℕ}
    (hn : Module.finrank ℂ E = n) (hR : ∑ i, max ((Mop_symm C hH c).eigenvalues hn i) 0 ≤ R)
    (f : E) : ‖C f‖ ^ 2 ≤ R * ‖f‖ ^ 2 + c * cost H f := by
  have h := re_inner_le_posTrace (Mop_symm C hH c) hn f
  rw [re_inner_Mop] at h
  have := mul_le_mul_of_nonneg_right hR (sq_nonneg ‖f‖)
  linarith

/-- **Paper IV Theorem 3, the two directions combined on a finite compression.** Under the claim's
hypothesis, every vector obeys ‖C f‖² ≤ B‖f‖² + (2B/L)⟨f, H f⟩. -/
theorem crossing_bound (C : E →ₗ[ℂ] F) {H : E →ₗ[ℂ] E} (hH : H.IsSymmetric) {B L : ℝ} (hB : 0 ≤ B)
    (hL : 0 < L) (hc0 : ∀ f, 0 ≤ cost H f) (hcap : ∀ f, cost H f ≤ L * ‖f‖ ^ 2) {n : ℕ}
    (hn : Module.finrank ℂ E = n)
    (claim : ∀ (b : OrthonormalBasis (Fin n) ℂ E) (t : Finset (Fin n)),
      ∑ i ∈ t, cost H (b i) ≤ L → ∑ i ∈ t, ‖C (b i)‖ ^ 2 ≤ B) (f : E) :
    ‖C f‖ ^ 2 ≤ B * ‖f‖ ^ 2 + 2 * B / L * cost H f :=
  norm_bound_of_trace C hH _ B hn (trace_test C hH hB hL hc0 hcap hn claim) f

end FNE.PaperIV.Crossing
