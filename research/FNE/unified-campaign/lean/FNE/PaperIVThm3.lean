import FNE.PaperIVClaim
import FNE.PaperIVCrossing

/-!
# Paper IV Theorem 3 necessity, assembled (S048)

Bridges the S047 Slater claim (`FNE.CAR.Claim.slater_claim_matrix`, stated for orbitals in the
full mode space) into the S042 trace test (`FNE.PaperIV.Crossing.trace_test`, stated on an abstract
low inner-product space with orthonormal bases). The low space is `EuclideanSpace ℂ (Lo hi)`,
extended by zero to all modes; the crossing `Clo` maps it to the high modes.

* `ip_ext`, `cost_ext`, `norm_Clo`, `reindex`: the dictionary between the two settings.
* `claim_holds`: the `claim` hypothesis of S042 holds, with B = 2K².
* `theorem3_bound`: ‖C f‖² ≤ 2K²‖f‖² + (4K²/L)⟨f, E f⟩ for every low f.
* `theorem3_trace`: tr [C†C - (4K²/L) E]₊ ≤ 2K² on the low space.

The remaining hypothesis is K itself: a norm bound for the many-body crossing on vectors with no
high particles and energy ≤ 3L.
-/

open scoped BigOperators ComplexOrder
open Matrix

namespace FNE.CAR.ClaimBridge

open FNE.CAR FNE.CAR.Claim FNE.PaperIV.Crossing

variable {ι X : Type*} [Fintype ι] [DecidableEq ι] [Fintype X] [DecidableEq X]
variable (hi : Finset ι)

/-- Low modes. -/
abbrev Lo := {l : ι // l ∉ hi}
/-- High modes. -/
abbrev Hi := {h : ι // h ∈ hi}

/-- Extension of a low vector by zero on the high modes. -/
def ext (x : EuclideanSpace ℂ (Lo hi)) : ι → ℂ :=
  fun l => if h : l ∈ hi then 0 else x.ofLp ⟨l, h⟩

lemma ext_high (x : EuclideanSpace ℂ (Lo hi)) {l : ι} (hl : l ∈ hi) : ext hi x l = 0 := by
  simp [ext, hl]

lemma ext_low (x : EuclideanSpace ℂ (Lo hi)) (l : Lo hi) : ext hi x l = x.ofLp l := by
  simp [ext, l.2]

lemma sum_low {M : Type*} [AddCommMonoid M] (φ : ι → M) (hφ : ∀ l ∈ hi, φ l = 0) :
    ∑ l, φ l = ∑ l : Lo hi, φ l := by
  rw [← Fintype.sum_subtype_add_sum_subtype (· ∈ hi) φ]
  rw [Finset.sum_eq_zero (fun (l : {x // x ∈ hi}) _ => hφ l l.2), zero_add]

lemma ip_ext (x y : EuclideanSpace ℂ (Lo hi)) :
    ip (ext hi x) (ext hi y) = inner ℂ x y := by
  rw [EuclideanSpace.inner_eq_star_dotProduct, ip,
    sum_low hi _ (fun l hl => by simp [ext_high hi _ hl])]
  simp only [ext_low, dotProduct, Pi.star_apply]
  exact Finset.sum_congr rfl fun l _ => mul_comm _ _

/-- The one-particle energy on low modes. -/
noncomputable def Hlo (e : ι → ℝ) : EuclideanSpace ℂ (Lo hi) →ₗ[ℂ] EuclideanSpace ℂ (Lo hi) :=
  (Matrix.diagonal fun l : Lo hi => (e l : ℂ)).toEuclideanLin

lemma Hlo_symm (e : ι → ℝ) : (Hlo hi e).IsSymmetric := by
  apply Matrix.isSymmetric_toEuclideanLin_iff.2
  ext i j
  simp only [conjTranspose_apply, diagonal_apply]
  split_ifs with h1 h2 h2
  · subst h1; simp [Complex.conj_ofReal]
  · exact absurd h1.symm h2
  · exact absurd h2.symm h1
  · simp

lemma cost_eq (e : ι → ℝ) (x : EuclideanSpace ℂ (Lo hi)) :
    cost (Hlo hi e) x = ∑ l : Lo hi, e l * Complex.normSq (x.ofLp l) := by
  rw [cost, EuclideanSpace.inner_eq_star_dotProduct]
  have hx : ((Hlo hi e) x).ofLp = (diagonal fun l : Lo hi => (e l : ℂ)) *ᵥ x.ofLp := rfl
  rw [hx, dotProduct, Complex.re_sum]
  refine Finset.sum_congr rfl fun l _ => ?_
  rw [mulVec_diagonal, Pi.star_apply, mul_assoc, Complex.re_ofReal_mul, Complex.star_def,
    Complex.mul_conj, Complex.ofReal_re]

lemma cost_ext (e : ι → ℝ) (x : EuclideanSpace ℂ (Lo hi)) :
    (star (ext hi x) ⬝ᵥ (Matrix.diagonal (fun l => (e l : ℂ)) *ᵥ ext hi x)).re
      = cost (Hlo hi e) x := by
  rw [cost_eq, dotProduct, sum_low hi _ (fun l hl => by simp [ext_high hi _ hl]), Complex.re_sum]
  refine Finset.sum_congr rfl fun l _ => ?_
  rw [mulVec_diagonal, Pi.star_apply, ext_low, mul_left_comm, Complex.re_ofReal_mul,
    Complex.star_def, ← Complex.normSq_eq_conj_mul_self, Complex.ofReal_re]

/-- The crossing from low modes to high modes. -/
noncomputable def Clo (C : Matrix ι ι ℂ) :
    EuclideanSpace ℂ (Lo hi) →ₗ[ℂ] EuclideanSpace ℂ (Hi hi) :=
  (Matrix.of fun (h : Hi hi) (l : Lo hi) => C h l).toEuclideanLin

lemma norm_Clo (C : Matrix ι ι ℂ) (x : EuclideanSpace ℂ (Lo hi)) :
    ‖Clo hi C x‖ ^ 2 = ∑ h ∈ hi, Complex.normSq ((C *ᵥ ext hi x) h) := by
  rw [EuclideanSpace.norm_sq_eq, ← Finset.sum_coe_sort hi]
  refine Finset.sum_congr rfl fun h _ => ?_
  have e1 : (Clo hi C x).ofLp h = ∑ l : Lo hi, C h l * x.ofLp l := rfl
  have e2 : (C *ᵥ ext hi x) h = ∑ l : Lo hi, C h l * x.ofLp l := by
    rw [mulVec, dotProduct, sum_low hi _ (fun l hl => by simp [ext_high hi _ hl])]
    simp only [ext_low]
  rw [e1, e2, Complex.normSq_eq_norm_sq]

lemma reindex {n : ℕ} {M : Type*} [AddCommMonoid M] (t : Finset (Fin n)) (ψ : Fin n → M) :
    ∑ k ∈ Finset.range t.card,
        (if hk : k < t.card then ψ (t.equivFin.symm ⟨k, hk⟩) else 0) = ∑ i ∈ t, ψ i := by
  rw [Finset.sum_range (fun k => if hk : k < t.card then ψ (t.equivFin.symm ⟨k, hk⟩) else 0)]
  simp only [Fin.is_lt, ↓reduceDIte, Fin.eta]
  rw [Equiv.sum_comp t.equivFin.symm (fun i => ψ i), Finset.sum_coe_sort]

section Claim

variable (S : CARSystem ι (Matrix X X ℂ)) (Ω : X → ℂ) (h1 : star Ω ⬝ᵥ Ω = 1)
  (hΩ : ∀ k, S.c k *ᵥ Ω = 0) {e : ι → ℝ} (he : ∀ k, 0 ≤ e k) {L : ℝ} (hL : 0 < L)
  (heL : ∀ l, l ∉ hi → e l ≤ L) (C : Matrix ι ι ℂ) (hC : ∀ h l, l ∈ hi → C h l = 0) (K : ℝ)
  (hK : ∀ Φ : X → ℂ, (∀ h ∈ hi, S.c h *ᵥ Φ = 0) →
      Spectral.cut (Hop_herm S e) (Set.Iic (3 * L)) Φ = Φ →
      Spectral.nsq ((∑ h ∈ hi, star (S.c h) * S.a (fun l => star (C h l))) *ᵥ Φ)
        ≤ K ^ 2 * Spectral.nsq Φ)

include h1 hΩ he hL heL hC hK in
/-- **The S042 `claim` hypothesis holds.** For every orthonormal basis of the low space and every
subfamily of total cost ≤ L, the crossing squared norms sum to at most 2K². -/
theorem claim_holds {n : ℕ} (b : OrthonormalBasis (Fin n) ℂ (EuclideanSpace ℂ (Lo hi)))
    (t : Finset (Fin n)) (ht : ∑ i ∈ t, cost (Hlo hi e) (b i) ≤ L) :
    ∑ i ∈ t, ‖Clo hi C (b i)‖ ^ 2 ≤ 2 * K ^ 2 := by
  set G : ℕ → ι → ℂ := fun k =>
    if hk : k < t.card then ext hi (b (t.equivFin.symm ⟨k, hk⟩)) else 0 with hG
  have hON : CARSystem.IsON G t.card := by
    intro j k hj hk
    simp only [hG, dif_pos hj, dif_pos hk, ip_ext]
    rw [orthonormal_iff_ite.1 b.orthonormal]
    have hiff : (↑(t.equivFin.symm ⟨j, hj⟩) : Fin n) = ↑(t.equivFin.symm ⟨k, hk⟩) ↔ j = k := by
      rw [Subtype.coe_inj, Equiv.apply_eq_iff_eq, Fin.mk.injEq]
    simp only [hiff]
  have hlow : ∀ k < t.card, ∀ h ∈ hi, G k h = 0 := by
    intro k hk h hh
    simp only [hG, dif_pos hk]; exact ext_high hi _ hh
  have hsum : ∀ (φ : (ι → ℂ) → ℂ),
      ∑ k ∈ Finset.range t.card, φ (G k) = ∑ i ∈ t, φ (ext hi (b i)) - 0 * φ 0 := by
    intro φ
    rw [zero_mul, sub_zero, ← reindex t (fun i => φ (ext hi (b i)))]
    refine Finset.sum_congr rfl fun k hk => ?_
    simp only [hG, dif_pos (Finset.mem_range.1 hk)]
  have hcost : (∑ k ∈ Finset.range t.card,
      star (G k) ⬝ᵥ (Matrix.diagonal (fun l => (e l : ℂ)) *ᵥ G k)).re ≤ L := by
    rw [hsum (fun v => star v ⬝ᵥ (Matrix.diagonal (fun l => (e l : ℂ)) *ᵥ v)), zero_mul, sub_zero,
      Complex.re_sum]
    simp only [cost_ext]; exact ht
  have key := slater_claim_matrix S Ω h1 hΩ G t.card hON he hL hcost hi hlow heL C hC K hK
  have e2 : ∑ i ∈ t, ‖Clo hi C (b i)‖ ^ 2
      = ∑ k ∈ Finset.range t.card, ∑ h ∈ hi, Complex.normSq ((C *ᵥ G k) h) := by
    simp only [norm_Clo]
    have := hsum (fun v => ((∑ h ∈ hi, Complex.normSq ((C *ᵥ v) h) : ℝ) : ℂ))
    rw [zero_mul, sub_zero] at this
    exact_mod_cast this.symm
  rw [e2]; exact key

include h1 hΩ he hL heL hC hK in
/-- **Paper IV Theorem 3, necessity on a finite compression, with the claim proved.** Every low
vector obeys ‖C f‖² ≤ 2K²‖f‖² + (4K²/L)⟨f, E f⟩. -/
theorem theorem3_bound (f : EuclideanSpace ℂ (Lo hi)) :
    ‖Clo hi C f‖ ^ 2 ≤ 2 * K ^ 2 * ‖f‖ ^ 2 + 2 * (2 * K ^ 2) / L * cost (Hlo hi e) f := by
  have hc0 : ∀ x, 0 ≤ cost (Hlo hi e) x := fun x => by
    rw [cost_eq]; exact Finset.sum_nonneg fun l _ => mul_nonneg (he l) (Complex.normSq_nonneg _)
  have hcap : ∀ x, cost (Hlo hi e) x ≤ L * ‖x‖ ^ 2 := fun x => by
    rw [cost_eq, EuclideanSpace.norm_sq_eq, Finset.mul_sum]
    refine Finset.sum_le_sum fun l _ => ?_
    rw [← Complex.normSq_eq_norm_sq]
    exact mul_le_mul_of_nonneg_right (heL l l.2) (Complex.normSq_nonneg _)
  exact crossing_bound (Clo hi C) (Hlo_symm hi e) (by positivity) hL hc0 hcap
    finrank_euclideanSpace
    (fun b t ht => claim_holds hi S Ω h1 hΩ he hL heL C hC K hK b t ht) f

include h1 hΩ he hL heL hC hK in
/-- **Paper IV Theorem 3, the trace test, with the claim proved**: the positive part of
C†C - (4K²/L) E on the low space has trace at most 2K². -/
theorem theorem3_trace :
    ∑ i, max ((Mop_symm (Clo hi C) (Hlo_symm hi e) (2 * (2 * K ^ 2) / L)).eigenvalues
      (finrank_euclideanSpace (𝕜 := ℂ) (ι := Lo hi)) i) 0 ≤ 2 * K ^ 2 := by
  have hc0 : ∀ x, 0 ≤ cost (Hlo hi e) x := fun x => by
    rw [cost_eq]; exact Finset.sum_nonneg fun l _ => mul_nonneg (he l) (Complex.normSq_nonneg _)
  have hcap : ∀ x, cost (Hlo hi e) x ≤ L * ‖x‖ ^ 2 := fun x => by
    rw [cost_eq, EuclideanSpace.norm_sq_eq, Finset.mul_sum]
    refine Finset.sum_le_sum fun l _ => ?_
    rw [← Complex.normSq_eq_norm_sq]
    exact mul_le_mul_of_nonneg_right (heL l l.2) (Complex.normSq_nonneg _)
  exact trace_test (Clo hi C) (Hlo_symm hi e) (by positivity) hL hc0 hcap _
    (fun b t ht => claim_holds hi S Ω h1 hΩ he hL heL C hC K hK b t ht)

end Claim

end FNE.CAR.ClaimBridge
