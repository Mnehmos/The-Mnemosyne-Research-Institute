import FNE.PaperIVProp6
import FNE.PaperIVThm3

/-
# Paper IV (draft 2.5), Theorem 4 assertion 1: necessity with a single cap, on finite modes

The paper fixes one cap L and a uniform bound K₀ on the crossing action over inputs with H ≤ L.
Its proof (Section 8.1) sets h = L/3, runs the Theorem 3 determinant argument with soft legs below h
(whose inputs then cost at most 3h = L), bounds the middle band h < e ≤ L by the one-particle norm
bound ‖C_L‖ ≤ K₀, and combines the two parts with a factor two:
C†C ≤ (8K₀²/h) E + 2D with tr D ≤ 2K₀².

Abstract part (namespace `FNE.PaperIV.Thm4`):
* `posTrace_le_hs`: a pointwise bound ‖C f‖² - c⟨f, H f⟩ ≤ κ‖A f‖² gives tr[C†C - cH]_+ ≤ κ‖A‖²_HS.
* `norm_proj_le`, `hs_comp_le`, `hs_adj`: Hilbert-Schmidt bookkeeping.
* `single_cap`: the combining step with the soft band as a spectral projection P commuting with H.
* `single_cap_split`: the same step with the soft band as its own space (restriction Sr, isometric
  adjoint J), the form used below.

Fock part (namespace `FNE.CAR.ClaimBridge`, any matrix CAR representation with a vacuum vector):
* `vac_cut`, `cut_create`: the vacuum has energy 0 and c_l†Ω lies below any L ≥ e_l.
* `one_particle`: the cap-L hypothesis tested on a†(f)Ω gives ‖C_L f‖ ≤ K₀‖f‖ (the paper's
  "one-particle inputs give ‖C_L‖ ≤ K₀").
* `Jemb`, `Rst`, `Cs` and lemmas: the soft band (modes with e ≤ L/3) as a subspace, the crossing kept
  on it, and the cost and gap splitting.
* `cross_soft`: on vectors with no particles in hi', the soft crossing acts as the full one, so the
  cap-L hypothesis is the Theorem 3 hypothesis at level L/3.
* `theorem4_single_cap`: if modes outside hi have 0 ≤ e ≤ L and the crossing has norm ≤ K₀ on every
  vector with no high particles and energy ≤ L, then tr[C_L†C_L - (24K₀²/L) E]_+ ≤ 4K₀².

Not formalized: the vacuum and uniform boundedness steps that produce K₀ from finite variance, the
removal of the pair action, the sufficiency direction and assertion 2 (compactness and finite-mode
approximation), and the continuum limit R → ∞ over infinitely many modes.
-/


noncomputable section
namespace FNE.PaperIV.Thm4

open FNE.PaperIV.Crossing FNE.PaperIV.Prop6

variable {E F G : Type*} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [FiniteDimensional ℂ E]
  [NormedAddCommGroup F] [InnerProductSpace ℂ F] [FiniteDimensional ℂ F]
  [NormedAddCommGroup G] [InnerProductSpace ℂ G] [FiniteDimensional ℂ G]

local notation "⟪" x ", " y "⟫" => @inner ℂ _ _ x y

/-- **Domination.** If ‖C f‖² - c⟨f, H f⟩ ≤ κ‖A f‖² for every f, the positive trace of C†C - cH is at
most κ times the Hilbert-Schmidt sum of A, in any orthonormal basis. -/
theorem posTrace_le_hs (C : E →ₗ[ℂ] F) {H : E →ₗ[ℂ] E} (hH : H.IsSymmetric) (c : ℝ)
    (A : E →ₗ[ℂ] G) {κ : ℝ} (hκ : 0 ≤ κ) (hA : ∀ f, ‖C f‖ ^ 2 - c * cost H f ≤ κ * ‖A f‖ ^ 2)
    {n : ℕ} (hn : Module.finrank ℂ E = n) (b : OrthonormalBasis (Fin n) ℂ E) :
    ∑ i, max ((Mop_symm C hH c).eigenvalues hn i) 0 ≤ κ * ∑ j, ‖A (b j)‖ ^ 2 := by
  calc ∑ i, max ((Mop_symm C hH c).eigenvalues hn i) 0
      ≤ ∑ i, κ * ‖A ((Mop_symm C hH c).eigenvectorBasis hn i)‖ ^ 2 := by
        refine Finset.sum_le_sum fun i _ => max_le ?_ (by positivity)
        rw [eig_Mop C hH]
        exact hA _
    _ = κ * ∑ j, ‖A (b j)‖ ^ 2 := by rw [← Finset.mul_sum, hs_indep A _ b]

/-- A symmetric idempotent is a contraction. -/
lemma norm_proj_le {P : E →ₗ[ℂ] E} (hPs : P.IsSymmetric) (hPP : P ∘ₗ P = P) (x : E) :
    ‖P x‖ ≤ ‖x‖ := by
  have h1 : ⟪P x, P x⟫ = ⟪x, P x⟫ := by
    rw [hPs, ← LinearMap.comp_apply P P, hPP]
  have h2 : ‖P x‖ ^ 2 ≤ ‖x‖ * ‖P x‖ := by
    have h3 : (⟪P x, P x⟫).re = ‖P x‖ ^ 2 := by
      rw [inner_self_eq_norm_sq_to_K]; norm_cast
    rw [← h3, h1]
    exact (Complex.re_le_norm _).trans (norm_inner_le_norm _ _)
  rcases (norm_nonneg (P x)).eq_or_lt with h0 | h0
  · rw [← h0]; exact norm_nonneg _
  · nlinarith

/-- Composing with a symmetric contraction on the right does not raise a Hilbert-Schmidt sum. -/
lemma hs_comp_le (A : E →ₗ[ℂ] G) {P : E →ₗ[ℂ] E} (hPs : P.IsSymmetric)
    (hP : ∀ x, ‖P x‖ ≤ ‖x‖) {n : ℕ} (b : OrthonormalBasis (Fin n) ℂ E) :
    ∑ j, ‖A (P (b j))‖ ^ 2 ≤ ∑ j, ‖A (b j)‖ ^ 2 := by
  set g := stdOrthonormalBasis ℂ G
  have key : ∀ B : E →ₗ[ℂ] G, ∑ j, ‖B (b j)‖ ^ 2 = ∑ k, ‖LinearMap.adjoint B (g k)‖ ^ 2 := by
    intro B
    simp_rw [← g.sum_sq_norm_inner_right (B _), ← LinearMap.adjoint_inner_left]
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun k _ => ?_
    exact b.sum_sq_norm_inner_left _
  have h1 := key (A ∘ₗ P)
  simp only [LinearMap.coe_comp, Function.comp_apply] at h1
  rw [h1, key A]
  refine Finset.sum_le_sum fun k _ => ?_
  have hadj : LinearMap.adjoint (A ∘ₗ P) (g k) = P (LinearMap.adjoint A (g k)) := by
    refine ext_inner_left ℂ fun y => ?_
    rw [LinearMap.adjoint_inner_right, ← hPs, LinearMap.adjoint_inner_right]
    rfl
  rw [hadj]
  exact pow_le_pow_left₀ (norm_nonneg _) (hP _) 2

/-- **Paper IV Theorem 4 (1), the combining step (finite dimension).** Let P be the spectral
projection onto the soft band (symmetric, idempotent, commuting with H), with the gap
h‖f‖² ≤ ⟨f, H f⟩ on its complement and the one-particle bound ‖C f‖ ≤ K₀‖f‖ there. If the soft
crossing C P passes the trace test at level c with positive trace ≤ B, then C passes it at any
c' ≥ max(2c, 2K₀²/h) with positive trace ≤ 2B. -/
theorem single_cap (C : E →ₗ[ℂ] F) {H : E →ₗ[ℂ] E} (hH : H.IsSymmetric)
    (hpos : ∀ f, 0 ≤ cost H f) {P : E →ₗ[ℂ] E} (hPs : P.IsSymmetric) (hPP : P ∘ₗ P = P)
    (hHP : H ∘ₗ P = P ∘ₗ H) {h K0 c c' B : ℝ} (hh : 0 < h)
    (hgap : ∀ f, P f = 0 → h * ‖f‖ ^ 2 ≤ cost H f)
    (hK0 : ∀ f, P f = 0 → ‖C f‖ ≤ K0 * ‖f‖) {n : ℕ} (hn : Module.finrank ℂ E = n)
    (hsoft : ∑ i, max ((Mop_symm (C ∘ₗ P) hH c).eigenvalues hn i) 0 ≤ B)
    (hc : 2 * c ≤ c') (hc2 : 2 * K0 ^ 2 / h ≤ c') :
    ∑ i, max ((Mop_symm C hH c').eigenvalues hn i) 0 ≤ 2 * B := by
  have hQ : ∀ f, P (f - P f) = 0 := fun f => by
    rw [map_sub, ← LinearMap.comp_apply P P, hPP, sub_self]
  have hPH : ∀ x, P (H x) = H (P x) := fun x => by
    rw [← LinearMap.comp_apply P H, ← hHP]; rfl
  have hPPx : ∀ x, P (P x) = P x := fun x => by rw [← LinearMap.comp_apply P P, hPP]
  have hsplit : ∀ f, cost H f = cost H (P f) + cost H (f - P f) := by
    intro f
    have hx1 : ⟪P f, H (f - P f)⟫ = 0 := by
      rw [hPs, hPH, hQ, map_zero, inner_zero_right]
    have hx2 : ⟪f - P f, H (P f)⟫ = 0 := by
      rw [← hPH, ← hPs, hQ, inner_zero_left]
    have : ⟪f, H f⟫ = ⟪P f, H (P f)⟫ + ⟪f - P f, H (f - P f)⟫ := by
      have hf : f = P f + (f - P f) := by abel
      conv_lhs => rw [hf]
      rw [map_add, inner_add_left, inner_add_right, inner_add_right, hx1, hx2]
      ring
    unfold cost
    rw [this, Complex.add_re]
  set T := Mop_symm (C ∘ₗ P) hH c
  set R := rootPos T hn
  have hsoftf : ∀ f, ‖C (P f)‖ ^ 2 ≤ c * cost H (P f) + ‖R (P f)‖ ^ 2 := by
    intro f
    have h1 := form_le T hn (P f)
    rw [re_inner_Mop] at h1
    simp only [LinearMap.coe_comp, Function.comp_apply, hPPx] at h1
    linarith
  have hhard : ∀ f, ‖C (f - P f)‖ ^ 2 ≤ K0 ^ 2 / h * cost H (f - P f) := by
    intro f
    have h1 := pow_le_pow_left₀ (norm_nonneg _) (hK0 _ (hQ f)) 2
    have h2 := hgap _ (hQ f)
    rw [mul_pow] at h1
    rw [div_mul_eq_mul_div, le_div_iff₀ hh]
    nlinarith [sq_nonneg K0]
  have hdom : ∀ f, ‖C f‖ ^ 2 - c' * cost H f ≤ 2 * ‖(R ∘ₗ P) f‖ ^ 2 := by
    intro f
    have hCf : ‖C f‖ ≤ ‖C (P f)‖ + ‖C (f - P f)‖ := by
      have : C f = C (P f) + C (f - P f) := by rw [← map_add]; congr 1; abel
      rw [this]; exact norm_add_le _ _
    have hsq := pow_le_pow_left₀ (norm_nonneg _) hCf 2
    have e1 := hsoftf f
    have e2 := hhard f
    have p1 := hpos (P f)
    have p2 := hpos (f - P f)
    have q1 : 2 * c * cost H (P f) ≤ c' * cost H (P f) := mul_le_mul_of_nonneg_right hc p1
    have q2 : 2 * (K0 ^ 2 / h) * cost H (f - P f) ≤ c' * cost H (f - P f) := by
      have : 2 * (K0 ^ 2 / h) = 2 * K0 ^ 2 / h := by ring
      rw [this]; exact mul_le_mul_of_nonneg_right hc2 p2
    rw [hsplit f]
    simp only [LinearMap.coe_comp, Function.comp_apply]
    nlinarith [sq_nonneg (‖C (P f)‖ - ‖C (f - P f)‖)]
  set b := T.eigenvectorBasis hn
  have hmain := posTrace_le_hs C hH c' (R ∘ₗ P) (by norm_num) hdom hn b
  simp only [LinearMap.coe_comp, Function.comp_apply] at hmain
  have hhs := hs_comp_le R hPs (norm_proj_le hPs hPP) b
  rw [hs_rootPos T hn] at hhs
  linarith

/-- A Hilbert-Schmidt sum equals that of the adjoint in a standard basis of the target. -/
lemma hs_adj {X Y : Type*} [NormedAddCommGroup X] [InnerProductSpace ℂ X] [FiniteDimensional ℂ X]
    [NormedAddCommGroup Y] [InnerProductSpace ℂ Y] [FiniteDimensional ℂ Y] (B : X →ₗ[ℂ] Y)
    {m : ℕ} (b0 : OrthonormalBasis (Fin m) ℂ X) :
    ∑ j, ‖B (b0 j)‖ ^ 2 = ∑ k, ‖LinearMap.adjoint B (stdOrthonormalBasis ℂ Y k)‖ ^ 2 := by
  simp_rw [← (stdOrthonormalBasis ℂ Y).sum_sq_norm_inner_right (B _), ← LinearMap.adjoint_inner_left]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun k _ => ?_
  exact b0.sum_sq_norm_inner_left _

/-- **Paper IV Theorem 4 (1), the combining step with the soft band as its own space.** The low
space E splits through a restriction Sr : E → E' onto the soft band and its adjoint J (an isometry).
Assume the crossing agrees on the soft band (‖C (J x)‖ = ‖C' x‖), cost splits as the soft cost plus
the cost of the hard remainder f - J Sr f, the remainder has a gap h, and ‖C g‖² ≤ K₀²‖g‖². If the
soft test passes at level c with positive trace ≤ B, the full test passes at any c' ≥ max(2c, 2K₀²/h)
with positive trace ≤ 2B. -/
theorem single_cap_split {E' F' : Type*} [NormedAddCommGroup E'] [InnerProductSpace ℂ E']
    [FiniteDimensional ℂ E'] [NormedAddCommGroup F'] [InnerProductSpace ℂ F'] [FiniteDimensional ℂ F']
    (C : E →ₗ[ℂ] F) {H : E →ₗ[ℂ] E} (hH : H.IsSymmetric) (C' : E' →ₗ[ℂ] F') {H' : E' →ₗ[ℂ] E'}
    (hH' : H'.IsSymmetric) (Sr : E →ₗ[ℂ] E') (J : E' →ₗ[ℂ] E) (hJ : ∀ x, ‖J x‖ = ‖x‖)
    (hadj : LinearMap.adjoint Sr = J) (hC' : ∀ x, ‖C (J x)‖ = ‖C' x‖)
    (hsplit : ∀ f, cost H f = cost H' (Sr f) + cost H (f - J (Sr f)))
    (hpos' : ∀ x, 0 ≤ cost H' x) (hpos : ∀ f, 0 ≤ cost H f) {h K0 c c' B : ℝ} (hh : 0 < h)
    (hgap : ∀ f, h * ‖f - J (Sr f)‖ ^ 2 ≤ cost H (f - J (Sr f)))
    (hK0 : ∀ g, ‖C g‖ ^ 2 ≤ K0 ^ 2 * ‖g‖ ^ 2) {n n' : ℕ} (hn : Module.finrank ℂ E = n)
    (hn' : Module.finrank ℂ E' = n')
    (hsoft : ∑ i, max ((Mop_symm C' hH' c).eigenvalues hn' i) 0 ≤ B)
    (hc : 2 * c ≤ c') (hc2 : 2 * K0 ^ 2 / h ≤ c') :
    ∑ i, max ((Mop_symm C hH c').eigenvalues hn i) 0 ≤ 2 * B := by
  set T' := Mop_symm C' hH' c
  set R' := rootPos T' hn'
  have hsoftf : ∀ f, ‖C' (Sr f)‖ ^ 2 ≤ c * cost H' (Sr f) + ‖R' (Sr f)‖ ^ 2 := by
    intro f
    have h1 := form_le T' hn' (Sr f)
    rw [re_inner_Mop] at h1
    linarith
  have hhard : ∀ f, ‖C (f - J (Sr f))‖ ^ 2 ≤ K0 ^ 2 / h * cost H (f - J (Sr f)) := by
    intro f
    have h1 := hK0 (f - J (Sr f))
    have h2 := hgap f
    rw [div_mul_eq_mul_div, le_div_iff₀ hh]
    nlinarith [sq_nonneg K0]
  have hdom : ∀ f, ‖C f‖ ^ 2 - c' * cost H f ≤ 2 * ‖(R' ∘ₗ Sr) f‖ ^ 2 := by
    intro f
    have hCf : ‖C f‖ ≤ ‖C' (Sr f)‖ + ‖C (f - J (Sr f))‖ := by
      have : C f = C (J (Sr f)) + C (f - J (Sr f)) := by rw [← map_add]; congr 1; abel
      rw [this, ← hC']; exact norm_add_le _ _
    have hsq := pow_le_pow_left₀ (norm_nonneg _) hCf 2
    have e1 := hsoftf f
    have e2 := hhard f
    have p1 := hpos' (Sr f)
    have p2 := hpos (f - J (Sr f))
    have q1 : 2 * c * cost H' (Sr f) ≤ c' * cost H' (Sr f) := mul_le_mul_of_nonneg_right hc p1
    have q2 : 2 * (K0 ^ 2 / h) * cost H (f - J (Sr f)) ≤ c' * cost H (f - J (Sr f)) := by
      have : 2 * (K0 ^ 2 / h) = 2 * K0 ^ 2 / h := by ring
      rw [this]; exact mul_le_mul_of_nonneg_right hc2 p2
    rw [hsplit f]
    simp only [LinearMap.coe_comp, Function.comp_apply]
    nlinarith [sq_nonneg (‖C' (Sr f)‖ - ‖C (f - J (Sr f))‖)]
  have hmain := posTrace_le_hs C hH c' (R' ∘ₗ Sr) (by norm_num) hdom hn
    ((Mop_symm C hH c').eigenvectorBasis hn)
  refine hmain.trans ?_
  have hhs : ∑ j, ‖(R' ∘ₗ Sr) ((Mop_symm C hH c').eigenvectorBasis hn j)‖ ^ 2
      = ∑ i, max (T'.eigenvalues hn' i) 0 := by
    rw [hs_adj, ← hs_rootPos T' hn', hs_adj R' (T'.eigenvectorBasis hn')]
    refine Finset.sum_congr rfl fun k _ => ?_
    rw [LinearMap.adjoint_comp, hadj, LinearMap.comp_apply, hJ]
  rw [hhs]
  linarith

end FNE.PaperIV.Thm4

namespace FNE.CAR.ClaimBridge

open FNE.CAR FNE.CAR.Claim FNE.PaperIV.Crossing FNE.PaperIV.Thm4 Matrix

variable {ι X : Type*} [Fintype ι] [DecidableEq ι] [Fintype X] [DecidableEq X]

section Split

variable (hi hi' : Finset ι)

/-- The embedding matrix of the soft band (modes outside hi') into the low band (outside hi). -/
def Jmat : Matrix (Lo hi) (Lo hi') ℂ := Matrix.of fun l l' => if (l : ι) = l' then 1 else 0

/-- Extension by zero from the soft band to the low band. -/
noncomputable def Jemb : EuclideanSpace ℂ (Lo hi') →ₗ[ℂ] EuclideanSpace ℂ (Lo hi) :=
  (Jmat hi hi').toEuclideanLin

/-- Restriction from the low band to the soft band. -/
noncomputable def Rst : EuclideanSpace ℂ (Lo hi) →ₗ[ℂ] EuclideanSpace ℂ (Lo hi') :=
  (Jmat hi hi')ᴴ.toEuclideanLin

lemma Rst_adjoint : LinearMap.adjoint (Rst hi hi') = Jemb hi hi' := by
  rw [Rst, ← Matrix.toEuclideanLin_conjTranspose_eq_adjoint, conjTranspose_conjTranspose]; rfl

lemma Jemb_apply (y : EuclideanSpace ℂ (Lo hi')) (l : Lo hi) :
    (Jemb hi hi' y).ofLp l = if hl : (l : ι) ∈ hi' then 0 else y.ofLp ⟨l, hl⟩ := by
  have e : (Jemb hi hi' y).ofLp l
      = ∑ l' : Lo hi', (if (l : ι) = l' then (1 : ℂ) else 0) * y.ofLp l' := rfl
  rw [e]
  split_ifs with hl
  · refine Finset.sum_eq_zero fun l' _ => ?_
    rw [if_neg]; · ring
    intro h; exact l'.2 (h ▸ hl)
  · rw [Fintype.sum_eq_single ⟨l, hl⟩]
    · simp
    · intro l' hne
      rw [if_neg]; · ring
      intro h; exact hne (Subtype.ext h.symm)

variable {hi hi'} (hsub : hi ⊆ hi')

include hsub in
lemma Rst_apply (f : EuclideanSpace ℂ (Lo hi)) (l' : Lo hi') :
    (Rst hi hi' f).ofLp l' = f.ofLp ⟨l', fun h => l'.2 (hsub h)⟩ := by
  have e : (Rst hi hi' f).ofLp l'
      = ∑ l : Lo hi, star (if (l : ι) = l' then (1 : ℂ) else 0) * f.ofLp l := rfl
  rw [e, Fintype.sum_eq_single ⟨l', fun h => l'.2 (hsub h)⟩]
  · simp
  · intro l hne
    rw [if_neg]; · simp
    intro h; exact hne (Subtype.ext h)

include hsub in
lemma JR_apply (f : EuclideanSpace ℂ (Lo hi)) (l : Lo hi) :
    (Jemb hi hi' (Rst hi hi' f)).ofLp l = if (l : ι) ∈ hi' then 0 else f.ofLp l := by
  rw [Jemb_apply]
  split_ifs with hl
  · rfl
  · rw [Rst_apply hsub]

include hsub in
lemma ext_J (y : EuclideanSpace ℂ (Lo hi')) : ext hi (Jemb hi hi' y) = ext hi' y := by
  funext l
  by_cases hl : l ∈ hi
  · rw [ext_high hi _ hl, ext_high hi' _ (hsub hl)]
  · rw [show l = ((⟨l, hl⟩ : Lo hi) : ι) from rfl, ext_low, Jemb_apply]
    by_cases hl' : l ∈ hi'
    · rw [dif_pos hl', ext_high hi' _ hl']
    · rw [dif_neg hl']; exact (ext_low hi' y ⟨l, hl'⟩).symm

include hsub in
lemma norm_Jemb (y : EuclideanSpace ℂ (Lo hi')) : ‖Jemb hi hi' y‖ = ‖y‖ := by
  have h := ip_ext hi (Jemb hi hi' y) (Jemb hi hi' y)
  rw [ext_J hsub, ip_ext hi' y y, inner_self_eq_norm_sq_to_K, inner_self_eq_norm_sq_to_K] at h
  have h2 : ‖y‖ ^ 2 = ‖Jemb hi hi' y‖ ^ 2 := by exact_mod_cast h
  exact ((pow_left_inj₀ (norm_nonneg _) (norm_nonneg _) two_ne_zero).1 h2).symm

include hsub in
lemma cost_J (e : ι → ℝ) (y : EuclideanSpace ℂ (Lo hi')) :
    cost (Hlo hi e) (Jemb hi hi' y) = cost (Hlo hi' e) y := by
  rw [← cost_ext hi, ← cost_ext hi', ext_J hsub]

/-- The crossing kept on the soft band: rows in hi, columns outside hi'. -/
def Cs (hi hi' : Finset ι) (C : Matrix ι ι ℂ) : Matrix ι ι ℂ :=
  Matrix.of fun h l => if h ∈ hi ∧ l ∉ hi' then C h l else 0

lemma Cs_mulVec (C : Matrix ι ι ℂ) (y : EuclideanSpace ℂ (Lo hi')) (h : ι) :
    (Cs hi hi' C *ᵥ ext hi' y) h = if h ∈ hi then (C *ᵥ ext hi' y) h else 0 := by
  simp only [mulVec, dotProduct, Cs, of_apply]
  split_ifs with hh
  · refine Finset.sum_congr rfl fun l _ => ?_
    by_cases hl : l ∈ hi'
    · rw [ext_high hi' y hl]; simp
    · simp [hh, hl]
  · simp [hh]

include hsub in
lemma norm_CJ (C : Matrix ι ι ℂ) (y : EuclideanSpace ℂ (Lo hi')) :
    ‖Clo hi C (Jemb hi hi' y)‖ = ‖Clo hi' (Cs hi hi' C) y‖ := by
  have hsq : ‖Clo hi C (Jemb hi hi' y)‖ ^ 2 = ‖Clo hi' (Cs hi hi' C) y‖ ^ 2 := by
    rw [norm_Clo, norm_Clo, ext_J hsub, ← Finset.sum_subset hsub]
    · refine Finset.sum_congr rfl fun h hh => ?_
      rw [Cs_mulVec, if_pos hh]
    · intro h _ hh; rw [Cs_mulVec, if_neg hh, map_zero]
  exact (pow_left_inj₀ (norm_nonneg _) (norm_nonneg _) two_ne_zero).1 hsq

include hsub in
lemma cost_split (e : ι → ℝ) (f : EuclideanSpace ℂ (Lo hi)) :
    cost (Hlo hi e) f = cost (Hlo hi' e) (Rst hi hi' f)
      + cost (Hlo hi e) (f - Jemb hi hi' (Rst hi hi' f)) := by
  rw [← cost_J hsub, cost_eq, cost_eq, cost_eq, ← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun l _ => ?_
  simp only [WithLp.ofLp_sub, Pi.sub_apply, JR_apply hsub]
  split_ifs <;> simp

include hsub in
lemma gap_split (e : ι → ℝ) {h : ℝ} (hmid : ∀ l ∈ hi', l ∉ hi → h ≤ e l)
    (f : EuclideanSpace ℂ (Lo hi)) :
    h * ‖f - Jemb hi hi' (Rst hi hi' f)‖ ^ 2 ≤ cost (Hlo hi e) (f - Jemb hi hi' (Rst hi hi' f)) := by
  rw [cost_eq, EuclideanSpace.norm_sq_eq, Finset.mul_sum]
  refine Finset.sum_le_sum fun l _ => ?_
  simp only [WithLp.ofLp_sub, Pi.sub_apply, JR_apply hsub]
  rw [← Complex.normSq_eq_norm_sq]
  split_ifs with hl
  · exact mul_le_mul_of_nonneg_right (hmid l hl l.2) (Complex.normSq_nonneg _)
  · simp

end Split

section Fock

variable (S : CARSystem ι (Matrix X X ℂ)) (Ω : X → ℂ) (h1 : star Ω ⬝ᵥ Ω = 1)
  (hΩ : ∀ k, S.c k *ᵥ Ω = 0) {e : ι → ℝ}

include hΩ in
/-- The vacuum lies in the zero-energy spectral subspace. -/
lemma vac_cut : Spectral.cut (Hop_herm S e) (Set.Iic 0) Ω = Ω := by
  have hH0 : Hop S e *ᵥ Ω = 0 := by
    unfold Hop
    rw [Matrix.sum_mulVec]
    refine Finset.sum_eq_zero fun k _ => ?_
    rw [Matrix.smul_mulVec, ← mulVec_mulVec, hΩ, mulVec_zero, smul_zero]
  refine Spectral.co_ext (Hop_herm S e) fun j => ?_
  rw [Spectral.co_cut]
  split_ifs with hj
  · rfl
  · have h := Spectral.co_H (Hop_herm S e) Ω j
    rw [hH0, Spectral.co_zero] at h
    have hne : ((Hop_herm S e).eigenvalues j : ℂ) ≠ 0 := by
      simp only [Set.mem_Iic, not_le] at hj; exact_mod_cast hj.ne'
    exact ((mul_eq_zero.1 h.symm).resolve_left hne).symm

include hΩ in
/-- A one-particle vector c_l†Ω with e_l ≤ L lies below L. -/
lemma cut_create {L : ℝ} (l : ι) (hl : e l ≤ L) :
    Spectral.cut (Hop_herm S e) (Set.Iic L) (star (S.c l) *ᵥ Ω) = star (S.c l) *ᵥ Ω := by
  have hs : star (Hop S e) = Hop S e := by
    rw [Matrix.star_eq_conjTranspose]; exact (Hop_herm S e).eq
  have hY : Hop S e * star (S.c l) = star (S.c l) * Hop S e - ((-e l : ℝ) : ℂ) • star (S.c l) := by
    have h := congrArg star (Hop_shift S e l)
    rw [star_mul, star_sub, star_mul, star_smul, hs, Complex.star_def, Complex.conj_ofReal] at h
    rw [h]; push_cast
    rw [neg_smul, sub_neg_eq_add, sub_add_cancel]
  have hvac := vac_cut S Ω hΩ (e := e)
  refine Spectral.co_ext (Hop_herm S e) fun j => ?_
  rw [Spectral.co_cut]
  split_ifs with hj
  · rfl
  · rw [← hvac, Spectral.co_Y_cut (Hop_herm S e) hY, if_neg]
    simp only [Set.mem_Iic, not_le] at hj ⊢
    linarith

variable (hi : Finset ι) {L : ℝ} (heL : ∀ l, l ∉ hi → e l ≤ L) (C : Matrix ι ι ℂ) (K0 : ℝ)
  (hK0 : ∀ Φ : X → ℂ, (∀ h ∈ hi, S.c h *ᵥ Φ = 0) →
      Spectral.cut (Hop_herm S e) (Set.Iic L) Φ = Φ →
      Spectral.nsq ((∑ h ∈ hi, star (S.c h) * S.a (fun l => star (C h l))) *ᵥ Φ)
        ≤ K0 ^ 2 * Spectral.nsq Φ)

include h1 hΩ heL hK0 in
/-- **The one-particle inputs give ‖C_L‖ ≤ K₀.** Testing the cap-L hypothesis on a†(f)Ω. -/
lemma one_particle (f : EuclideanSpace ℂ (Lo hi)) : ‖Clo hi C f‖ ^ 2 ≤ K0 ^ 2 * ‖f‖ ^ 2 := by
  rcases eq_or_ne f 0 with hf | hf
  · simp [hf]
  set r := ‖f‖ with hr
  have hr0 : 0 < r := norm_pos_iff.2 hf
  set b : EuclideanSpace ℂ (Lo hi) := ((r⁻¹ : ℝ) : ℂ) • f with hbdef
  have hb : ‖b‖ = 1 := by
    rw [hbdef, norm_smul, Complex.norm_real, Real.norm_eq_abs, abs_inv, abs_of_pos hr0,
      inv_mul_cancel₀ hr0.ne']
  have hfb : f = ((r : ℝ) : ℂ) • b := by
    rw [hbdef, smul_smul, ← Complex.ofReal_mul, mul_inv_cancel₀ hr0.ne', Complex.ofReal_one,
      one_smul]
  suffices hsuf : ‖Clo hi C b‖ ^ 2 ≤ K0 ^ 2 by
    rw [hfb, map_smul, norm_smul, Complex.norm_real, Real.norm_eq_abs, abs_of_pos hr0, mul_pow]
    nlinarith [sq_nonneg r]
  set F : ℕ → ι → ℂ := fun _ => ext hi b with hF
  have hON : CARSystem.IsON F 1 := by
    intro j k hj hk
    obtain rfl : j = 0 := by omega
    obtain rfl : k = 0 := by omega
    simp only [hF, ip_ext, if_true]
    rw [inner_self_eq_norm_sq_to_K, hb]; simp
  have hΦhigh : ∀ h ∈ hi, S.c h *ᵥ slVec S Ω F 1 = 0 := fun h hh =>
    c_slater_zero S Ω h1 hΩ F 1 hON (fun _ _ => ext_high hi b hh)
  have hΦcut : Spectral.cut (Hop_herm S e) (Set.Iic L) (slVec S Ω F 1) = slVec S Ω F 1 := by
    show Spectral.cut (Hop_herm S e) (Set.Iic L) (S.ad (ext hi b) *ᵥ Ω) = S.ad (ext hi b) *ᵥ Ω
    rw [S.ad_eq, Matrix.sum_mulVec, Spectral.cut_sum]
    refine Finset.sum_congr rfl fun l _ => ?_
    rw [Matrix.smul_mulVec, Spectral.cut_smul]
    by_cases hl : l ∈ hi
    · rw [ext_high hi b hl]; simp
    · rw [cut_create S Ω hΩ l (heL l hl)]
  have hΦn : Spectral.nsq (slVec S Ω F 1) = 1 := by
    rw [Spectral.nsq, slVec_unit S Ω h1 hΩ F 1 hON, Complex.one_re]
  have hK := hK0 _ hΦhigh hΦcut
  rw [nsq_cross S hi _ _ hΦhigh, hΦn, mul_one] at hK
  calc ‖Clo hi C b‖ ^ 2 = ∑ h ∈ hi, Complex.normSq ((C *ᵥ ext hi b) h) := norm_Clo hi C b
    _ = ∑ h ∈ hi, Spectral.nsq (S.a (fun l => star (C h l)) *ᵥ slVec S Ω F 1) := by
        refine Finset.sum_congr rfl fun h _ => ?_
        rw [nsq_a_slater S Ω h1 hΩ F 1 hON, Finset.sum_range_one]
        have : ip (F 0) (fun l => star (C h l)) = star ((C *ᵥ ext hi b) h) := by
          simp [hF, ip, mulVec, dotProduct, star_sum, mul_comm]
        rw [this, Complex.star_def, Complex.normSq_conj]
    _ ≤ K0 ^ 2 := hK

/-- On a vector with no particles in hi', the soft crossing acts as the full one. -/
lemma cross_soft {hi' : Finset ι} (hsub : hi ⊆ hi') (Φ : X → ℂ)
    (hΦ : ∀ h ∈ hi', S.c h *ᵥ Φ = 0) :
    (∑ h ∈ hi', star (S.c h) * S.a (fun l => star (Cs hi hi' C h l))) *ᵥ Φ
      = (∑ h ∈ hi, star (S.c h) * S.a (fun l => star (C h l))) *ᵥ Φ := by
  have ha : ∀ h, S.a (fun l => star (Cs hi hi' C h l)) *ᵥ Φ
      = if h ∈ hi then S.a (fun l => star (C h l)) *ᵥ Φ else 0 := by
    intro h
    rw [a_mulVec]
    split_ifs with hh
    · rw [a_mulVec]
      refine Finset.sum_congr rfl fun l _ => ?_
      by_cases hl : l ∈ hi'
      · rw [hΦ l hl]; simp
      · simp [Cs, hh, hl]
    · refine Finset.sum_eq_zero fun l _ => ?_
      simp [Cs, hh]
  rw [Matrix.sum_mulVec, Matrix.sum_mulVec, ← Finset.sum_subset hsub]
  · refine Finset.sum_congr rfl fun h hh => ?_
    rw [← mulVec_mulVec, ← mulVec_mulVec, ha, if_pos hh]
  · intro h _ hh
    rw [← mulVec_mulVec, ha, if_neg hh, mulVec_zero]

include h1 hΩ heL hK0 in
/-- **Paper IV Theorem 4 (1), necessity with a single cap (finite modes).** Modes outside hi have
0 ≤ e ≤ L, and the crossing X = Σₕ cₕ† a(C̄ₕ) has norm at most K₀ on every vector with no particles
in hi and energy ≤ L (one cap only). Then the positive part of C_L†C_L - (24K₀²/L) E on the low space
has trace at most 4K₀², the paper's C†C ≤ (8K₀²/h) E + 2D with h = L/3 and tr D ≤ 2K₀². -/
theorem theorem4_single_cap (he : ∀ k, 0 ≤ e k) (hL : 0 < L) :
    ∑ i, max ((Mop_symm (Clo hi C) (Hlo_symm hi e) (24 * K0 ^ 2 / L)).eigenvalues
      (finrank_euclideanSpace (𝕜 := ℂ) (ι := Lo hi)) i) 0 ≤ 4 * K0 ^ 2 := by
  classical
  set hi' := hi ∪ Finset.univ.filter (fun l => L / 3 < e l) with hhi'
  have hsub : hi ⊆ hi' := Finset.subset_union_left
  have hL3 : 0 < L / 3 := by positivity
  have heL' : ∀ l, l ∉ hi' → e l ≤ L / 3 := by
    intro l hl
    simp only [hhi', Finset.mem_union, Finset.mem_filter, Finset.mem_univ, true_and, not_or,
      not_lt] at hl
    exact hl.2
  have hmid : ∀ l ∈ hi', l ∉ hi → L / 3 ≤ e l := by
    intro l hl hl0
    simp only [hhi', Finset.mem_union, Finset.mem_filter, Finset.mem_univ, true_and] at hl
    exact (hl.resolve_left hl0).le
  have hCs : ∀ h l, l ∈ hi' → Cs hi hi' C h l = 0 := by
    intro h l hl; simp [Cs, hl]
  have hK' : ∀ Φ : X → ℂ, (∀ h ∈ hi', S.c h *ᵥ Φ = 0) →
      Spectral.cut (Hop_herm S e) (Set.Iic (3 * (L / 3))) Φ = Φ →
      Spectral.nsq ((∑ h ∈ hi', star (S.c h) * S.a (fun l => star (Cs hi hi' C h l))) *ᵥ Φ)
        ≤ K0 ^ 2 * Spectral.nsq Φ := by
    intro Φ hΦ hcut
    rw [show 3 * (L / 3) = L by ring] at hcut
    rw [cross_soft S hi C hsub Φ hΦ]
    exact hK0 Φ (fun h hh => hΦ h (hsub hh)) hcut
  have T3 := theorem3_trace hi' S Ω h1 hΩ he hL3 heL' (Cs hi hi' C) hCs K0 hK'
  have hpos : ∀ (s : Finset ι) (x : EuclideanSpace ℂ (Lo s)), 0 ≤ cost (Hlo s e) x := fun s x => by
    rw [cost_eq]; exact Finset.sum_nonneg fun l _ => mul_nonneg (he l) (Complex.normSq_nonneg _)
  have key := single_cap_split (Clo hi C) (Hlo_symm hi e) (Clo hi' (Cs hi hi' C)) (Hlo_symm hi' e)
    (Rst hi hi') (Jemb hi hi') (norm_Jemb hsub) (Rst_adjoint hi hi') (norm_CJ hsub C)
    (cost_split hsub e) (hpos hi') (hpos hi) hL3 (gap_split hsub e hmid)
    (one_particle S Ω h1 hΩ hi heL C K0 hK0)
    (finrank_euclideanSpace (𝕜 := ℂ) (ι := Lo hi)) _ T3
    (c' := 24 * K0 ^ 2 / L)
    (le_of_eq (by field_simp; ring))
    (by
      rw [show 2 * K0 ^ 2 / (L / 3) = 6 * K0 ^ 2 / L by field_simp; ring]
      exact div_le_div_of_nonneg_right (by nlinarith [sq_nonneg K0]) hL.le)
  linarith

end Fock

end FNE.CAR.ClaimBridge
