/-
# Paper II (draft 2.5), Theorem 2: the spacelike plane t = c

For a measure carried by a time slice, F̂(2E, 0) is a pure phase, so the pair kernel (2) between
two packets at opposite momenta ±B d keeps its full size. One electron mode and one positron mode
in a neutral superposition of the vacuum and the pair (here: the rotated vacuum given by a unit
vector v) give ⟨T⟩ ≤ t(a + d) - 2√(t(1-t))|b|, which is negative for small t and grows like B.

* `neg_trace_le_quad`: -tr M₋ ≤ Re v†Mv for a unit vector v.
* `pair_state`: one electron and one positron mode with diagonal entries a, d and pair entry b:
  some state of some CAR system has Re⟨T⟩ ≤ -min(β/4, β²/(4σ)) when a + d ≤ σ and |b| ≥ β.
-/
import FNE.PaperIIThm2Null

open MeasureTheory Filter Topology Real ComplexConjugate Matrix
open scoped InnerProductSpace RealInnerProductSpace MatrixOrder ComplexOrder

noncomputable section

set_option linter.unusedSectionVars false

namespace FNE.PaperIIKernel

/-- For a unit vector v, -tr M₋ ≤ Re v†Mv. -/
lemma neg_trace_le_quad {ι : Type*} [Fintype ι] [DecidableEq ι] {M : Matrix ι ι ℂ}
    (hM : M.IsHermitian) (v : ι → ℂ) (hv : star v ⬝ᵥ v = 1) :
    -(M⁻).trace.re ≤ (star v ⬝ᵥ (M *ᵥ v)).re := by
  set Z := vecMulVec v (star v) with hZdef
  have hZ : Z.PosSemidef := posSemidef_vecMulVec_self_star v
  have hZZ : Z * Z = Z := by
    rw [hZdef, vecMulVec_mul_vecMulVec, hv, one_smul]
  have hZh : Zᴴ = Z := by rw [hZdef, conjTranspose_vecMulVec, star_star]
  have h1 : (1 - Z) = (1 - Z)ᴴ * (1 - Z) := by
    rw [conjTranspose_sub, conjTranspose_one, hZh, Matrix.sub_mul, Matrix.mul_sub,
      Matrix.mul_sub, Matrix.one_mul, Matrix.mul_one, Matrix.one_mul, hZZ]
    abel
  have hZ1 : (1 - Z).PosSemidef := by rw [h1]; exact posSemidef_conjTranspose_mul_self _
  have h := FNE.CAR.CARSystem.trace_step_one hM hZ hZ1
  have e : (M * Z).trace = star v ⬝ᵥ (M *ᵥ v) := by
    rw [Matrix.trace_mul_comm, hZdef, vecMulVec_mul, trace_vecMulVec, dotProduct_comm,
      ← dotProduct_mulVec]
  rwa [e] at h


/-- The quadratic form of S = [[a, b], [b̄, -d]] at v = (x, y). -/
lemma quad_two (a d b x y : ℂ) :
    star (Sum.elim (fun _ : Unit => x) (fun _ : Unit => y)) ⬝ᵥ
      (FNE.CAR.CARSystem.Sblock (Matrix.of fun _ _ : Unit => a) (Matrix.of fun _ _ : Unit => d)
        (Matrix.of fun _ _ : Unit => b) *ᵥ Sum.elim (fun _ : Unit => x) (fun _ : Unit => y))
      = conj x * a * x + conj x * b * y + conj y * conj b * x - conj y * d * y := by
  simp [dotProduct, mulVec, FNE.CAR.CARSystem.Sblock, Fintype.sum_sum_type, fromBlocks]
  ring

/-- **Pair-state bound.** One electron mode and one positron mode, diagonal entries a, d, pair
entry b. If a + d ≤ σ and |b| ≥ β > 0, a state of some CAR system has
Re⟨T⟩ ≤ -min(β/4, β²/(4σ)). -/
theorem pair_state (Ae Ad B : Matrix Unit Unit ℂ) (hAe : Ae.IsHermitian) (hAd : Ad.IsHermitian)
    {σ β : ℝ} (hσ : 0 < σ) (hβ : 0 < β) (hs : (Ae () ()).re + (Ad () ()).re ≤ σ)
    (hb : β ≤ ‖B () ()‖) :
    ∃ (X : Type) (_ : Fintype X) (_ : DecidableEq X)
      (S : FNE.CAR.CARSystem (Unit ⊕ Unit) (Matrix X X ℂ)) (ρ : FNE.CAR.State (Matrix X X ℂ)),
      (ρ.ω (S.stress Ae Ad B)).re ≤ -min (β / 4) (β ^ 2 / (4 * σ)) := by
  obtain ⟨X, h1, h2, S, ρ, hρ⟩ := FNE.CAR.CARSystem.ground_attained Ae Ad B hAe hAd
  refine ⟨X, h1, h2, S, ρ, ?_⟩
  set a := Ae () (); set d := Ad () (); set b := B () ()
  set r := ‖b‖ with hr
  have hr0 : 0 < r := lt_of_lt_of_le hβ hb
  have hAe' : Ae = Matrix.of fun _ _ : Unit => a := by ext i j; cases i; cases j; rfl
  have hAd' : Ad = Matrix.of fun _ _ : Unit => d := by ext i j; cases i; cases j; rfl
  have hB' : B = Matrix.of fun _ _ : Unit => b := by ext i j; cases i; cases j; rfl
  obtain ⟨t, ht⟩ : ∃ t : ℝ, t = min (1 / 2) (β ^ 2 / (4 * σ ^ 2)) := ⟨_, rfl⟩
  have ht0 : 0 ≤ t := by rw [ht]; exact le_min (by norm_num) (by positivity)
  have ht2 : t ≤ 1 / 2 := by rw [ht]; exact min_le_left _ _
  have htb : t ≤ β ^ 2 / (4 * σ ^ 2) := by rw [ht]; exact min_le_right _ _
  set x : ℝ := √t with hx
  set w : ℝ := √(1 - t) with hw
  have hx2 : x ^ 2 = t := Real.sq_sqrt ht0
  have hw2 : w ^ 2 = 1 - t := Real.sq_sqrt (by linarith)
  have hx0 : 0 ≤ x := Real.sqrt_nonneg _
  have hw0 : 0 ≤ w := Real.sqrt_nonneg _
  set y : ℂ := -((w / r : ℝ) : ℂ) * conj b with hy
  have hbb : conj b * b = ((r ^ 2 : ℝ) : ℂ) := by
    rw [hr, Complex.conj_mul', Complex.ofReal_pow]
  have hv : star (Sum.elim (fun _ : Unit => (x : ℂ)) (fun _ : Unit => y))
      ⬝ᵥ Sum.elim (fun _ : Unit => (x : ℂ)) (fun _ : Unit => y) = 1 := by
    simp only [dotProduct, Fintype.sum_sum_type, Fintype.univ_unit, Finset.sum_singleton,
      Pi.star_apply, Sum.elim_inl, Sum.elim_inr, hy, RCLike.star_def, map_mul, map_neg,
      Complex.conj_conj, Complex.conj_ofReal]
    have e : ((x : ℂ)) * x + -((w / r : ℝ) : ℂ) * b * (-((w / r : ℝ) : ℂ) * conj b)
        = ((x ^ 2 + w ^ 2 / r ^ 2 * r ^ 2 : ℝ) : ℂ) := by
      rw [show -((w / r : ℝ) : ℂ) * b * (-((w / r : ℝ) : ℂ) * conj b)
        = ((w / r : ℝ) : ℂ) ^ 2 * (conj b * b) by ring, hbb]
      push_cast; ring
    rw [e, div_mul_cancel₀ _ (by positivity), hx2, hw2]
    norm_num
  have hq := neg_trace_le_quad (FNE.CAR.CARSystem.Sblock_isHermitian Ae Ad B hAe hAd) _ hv
  rw [hAe', hAd', hB', quad_two] at hq
  rw [hAe', hAd', hB'] at hρ
  have hval : (conj (x : ℂ) * a * x + conj (x : ℂ) * b * y + conj y * conj b * x
      - conj y * d * y).re = t * a.re - 2 * (x * w) * r - (1 - t) * d.re := by
    have e1 : conj (x : ℂ) * a * x = ((x ^ 2 : ℝ) : ℂ) * a := by
      rw [Complex.conj_ofReal]; push_cast; ring
    have e2 : conj (x : ℂ) * b * y = -((x * w / r * r ^ 2 : ℝ) : ℂ) := by
      rw [Complex.conj_ofReal, hy,
        show (x : ℂ) * b * (-((w / r : ℝ) : ℂ) * conj b) = -((x : ℂ) * ((w / r : ℝ) : ℂ))
          * (conj b * b) by ring, hbb]
      push_cast; ring
    have e3 : conj y * conj b * x = -((x * w / r * r ^ 2 : ℝ) : ℂ) := by
      rw [hy, map_mul, map_neg, Complex.conj_ofReal, Complex.conj_conj,
        show -((w / r : ℝ) : ℂ) * b * conj b * x = -((x : ℂ) * ((w / r : ℝ) : ℂ))
          * (conj b * b) by ring, hbb]
      push_cast; ring
    have e4 : conj y * d * y = ((w ^ 2 / r ^ 2 * r ^ 2 : ℝ) : ℂ) * d := by
      rw [hy, map_mul, map_neg, Complex.conj_ofReal, Complex.conj_conj,
        show -((w / r : ℝ) : ℂ) * b * d * (-((w / r : ℝ) : ℂ) * conj b)
          = ((w / r : ℝ) : ℂ) ^ 2 * (conj b * b) * d by ring, hbb]
      push_cast; ring
    rw [e1, e2, e3, e4]
    simp only [Complex.sub_re, Complex.add_re, Complex.neg_re, Complex.re_ofReal_mul,
      Complex.ofReal_re]
    rw [hx2, div_mul_cancel₀ _ (by positivity : (r ^ 2 : ℝ) ≠ 0), hw2]
    field_simp
    ring
  rw [hval] at hq
  have hre : (ρ.ω (S.stress (Matrix.of fun _ _ : Unit => a) (Matrix.of fun _ _ : Unit => d)
      (Matrix.of fun _ _ : Unit => b))).re
      = d.re - ((FNE.CAR.CARSystem.Sblock (Matrix.of fun _ _ : Unit => a)
          (Matrix.of fun _ _ : Unit => d) (Matrix.of fun _ _ : Unit => b))⁻).trace.re := by
    rw [hρ, Complex.sub_re]
    simp [Matrix.trace]
  rw [hAe', hAd', hB', hre]
  have hw7 : 7 / 10 ≤ w := by
    rw [hw, show (7 / 10 : ℝ) = √((7 / 10) ^ 2) by rw [Real.sqrt_sq]; norm_num]
    exact Real.sqrt_le_sqrt (by nlinarith)
  have hxs : x * σ ≤ β / 2 := by
    have h2 : x ≤ β / (2 * σ) := by
      rw [hx, show β / (2 * σ) = √((β / (2 * σ)) ^ 2) by rw [Real.sqrt_sq (by positivity)]]
      exact Real.sqrt_le_sqrt (by rw [div_pow]; convert htb using 2; ring)
    calc x * σ ≤ β / (2 * σ) * σ := mul_le_mul_of_nonneg_right h2 hσ.le
      _ = β / 2 := by field_simp
  obtain ⟨μ, hμ⟩ : ∃ μ : ℝ, μ = min (1 / 2) (β / (2 * σ)) := ⟨_, rfl⟩
  have hμ0 : 0 ≤ μ := by rw [hμ]; exact le_min (by norm_num) (by positivity)
  have hμx : μ ≤ x := by
    rw [hx]
    refine Real.le_sqrt_of_sq_le ?_
    rw [ht]
    refine le_min ?_ ?_
    · have : μ ≤ 1 / 2 := by rw [hμ]; exact min_le_left _ _
      nlinarith
    · have : μ ≤ β / (2 * σ) := by rw [hμ]; exact min_le_right _ _
      calc μ ^ 2 ≤ (β / (2 * σ)) ^ 2 := pow_le_pow_left₀ hμ0 this 2
        _ = β ^ 2 / (4 * σ ^ 2) := by field_simp; ring
  have hmin : min (β / 4) (β ^ 2 / (4 * σ)) ≤ μ * β / 2 := by
    rcases min_cases (1 / 2 : ℝ) (β / (2 * σ)) with ⟨h, _⟩ | ⟨h, _⟩
    · rw [hμ, h]
      calc min (β / 4) (β ^ 2 / (4 * σ)) ≤ β / 4 := min_le_left _ _
        _ = 1 / 2 * β / 2 := by ring
    · rw [hμ, h]
      calc min (β / 4) (β ^ 2 / (4 * σ)) ≤ β ^ 2 / (4 * σ) := min_le_right _ _
        _ = β / (2 * σ) * β / 2 := by field_simp; ring
  have k1 : t * (a.re + d.re) ≤ t * σ := mul_le_mul_of_nonneg_left hs ht0
  have k2 : x * w * β ≤ x * w * r := mul_le_mul_of_nonneg_left hb (mul_nonneg hx0 hw0)
  have k3 : t * σ = x * (x * σ) := by rw [← hx2]; ring
  have k4 : x * (x * σ) ≤ x * (β / 2) := mul_le_mul_of_nonneg_left hxs hx0
  have k5 : x * (7 / 10) * β ≤ x * w * β :=
    mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left hw7 hx0) hβ.le
  have k6 : μ * β ≤ x * β := mul_le_mul_of_nonneg_right hμx hβ.le
  have k7 : 0 ≤ x * β := mul_nonneg hx0 hβ.le
  nlinarith

variable (F : Measure (ℝ × V3)) [IsProbabilityMeasure F]

/-- A measure carried by the time slice x⁰ = c: F̂(s, 0) is a pure phase. -/
lemma Fhat_time (c s : ℝ) (hF : ∀ᵐ x ∂F, x.1 = c) :
    Fhat F (s, 0) = Complex.exp (((s * c) : ℝ) * Complex.I) := by
  unfold Fhat
  rw [integral_congr_ae (g := fun _ => Complex.exp (((s * c) : ℝ) * Complex.I))]
  · simp
  · filter_upwards [hF] with x hx
    simp only [inner_zero_left, sub_zero, hx]

section Pert

variable {m : ℝ} {n : V3}

/-- Crude bound ‖A(p,q)‖ ≤ 2(λp + λq)/(2(2π)³). -/
lemma norm_Aker_le (hm : 0 < m) (hn : ‖n‖ ≤ 1) (p q : V3) :
    ‖Aker F m n p q‖ ≤ (lam m n p + lam m n q) * 2 / (2 * (2 * π) ^ 3) := by
  have ha := xr_pos hm hn p; have hb := xr_pos hm hn q
  have ha2 := xr_le hm hn p; have hb2 := xr_le hm hn q
  have hs2 : √(xr m n p * xr m n q) ≤ 2 := by
    rw [show (2 : ℝ) = √(2 ^ 2) by rw [Real.sqrt_sq]; norm_num]
    exact Real.sqrt_le_sqrt (by nlinarith)
  have hl : 0 ≤ lam m n p + lam m n q := by linarith [lam_pos hm hn p, lam_pos hm hn q]
  unfold Aker
  rw [norm_mul, Complex.norm_real, Real.norm_eq_abs, pref_eq]
  have hF1 := norm_Fhat_le F (P4 m p - P4 m q)
  have h0 : 0 ≤ (lam m n p + lam m n q) * (√(xr m n p * xr m n q) / (2 * (2 * π) ^ 3)) := by
    positivity
  rw [abs_of_nonneg h0]
  calc (lam m n p + lam m n q) * (√(xr m n p * xr m n q) / (2 * (2 * π) ^ 3))
        * ‖Fhat F (P4 m p - P4 m q)‖
      ≤ (lam m n p + lam m n q) * (2 / (2 * (2 * π) ^ 3)) * 1 := by
        gcongr
    _ = _ := by ring

/-- **Pair-kernel perturbation**, the analogue of `Aker_pert` for kernel (2). -/
lemma Bker_pert (hm : 0 < m) (hn : ‖n‖ ≤ 1) {β δ : ℝ} (hβ : 0 < β) (p q p' q' : V3)
    (hp : ‖p - p'‖ ≤ δ) (hq : ‖q - q'‖ ≤ δ) (hp' : β ≤ xr m n p') (hq' : β ≤ xr m n q') :
    ‖Bker F m n p q - Bker F m n p' q'‖
      ≤ (8 * δ + (lam m n p' + lam m n q') * (4 * δ * (1 / En m p' + 1 / En m q') / β
          + 2 * Hmod F ((P4 m p + P4 m q) - (P4 m p' + P4 m q')))) / (2 * (2 * π) ^ 3) := by
  set C := 2 * (2 * π) ^ 3 with hC
  have hCp : 0 < C := by positivity
  set a := xr m n p; set b := xr m n q; set a' := xr m n p'; set b' := xr m n q'
  have ha := xr_pos hm hn p; have hb := xr_pos hm hn q
  have ha' := xr_pos hm hn p'; have hb' := xr_pos hm hn q'
  have ha2 := xr_le hm hn p; have hb2 := xr_le hm hn q
  have ha2' := xr_le hm hn p'; have hb2' := xr_le hm hn q'
  set s := √(a * b); set s' := √(a' * b')
  have hs2 : s ≤ 2 := by
    rw [show (2 : ℝ) = √(2 ^ 2) by rw [Real.sqrt_sq]; norm_num]
    exact Real.sqrt_le_sqrt (by nlinarith)
  have hs0 : 0 ≤ s := Real.sqrt_nonneg _
  have hs'2 : s' ≤ 2 := by
    rw [show (2 : ℝ) = √(2 ^ 2) by rw [Real.sqrt_sq]; norm_num]
    exact Real.sqrt_le_sqrt (by nlinarith)
  have hs'0 : 0 ≤ s' := Real.sqrt_nonneg _
  have hda : |a - a'| ≤ 2 * δ / En m p' :=
    (xr_lip hm hn p p').trans (by gcongr; exact (En_pos m hm p').le)
  have hdb : |b - b'| ≤ 2 * δ / En m q' :=
    (xr_lip hm hn q q').trans (by gcongr; exact (En_pos m hm q').le)
  have hab : |a * b - a' * b'| ≤ 2 * |a - a'| + 2 * |b - b'| := by
    rw [show a * b - a' * b' = (a - a') * b + a' * (b - b') by ring]
    refine (abs_add_le _ _).trans ?_
    rw [abs_mul, abs_mul, abs_of_pos hb, abs_of_pos ha']
    nlinarith [abs_nonneg (a - a'), abs_nonneg (b - b')]
  have hss : |s - s'| ≤ (4 * δ * (1 / En m p' + 1 / En m q')) / β := by
    have hs'β : β ≤ s' := by
      rw [show β = √(β ^ 2) from (Real.sqrt_sq hβ.le).symm]
      exact Real.sqrt_le_sqrt (by nlinarith)
    refine (abs_sqrt_sub_le (by positivity) (by positivity)).trans ?_
    rw [div_le_div_iff₀ (by linarith) hβ]
    have hnum : |a * b - a' * b'| ≤ 4 * δ * (1 / En m p' + 1 / En m q') := by
      have : 2 * |a - a'| + 2 * |b - b'| ≤ 4 * δ * (1 / En m p' + 1 / En m q') := by
        have e1 : 2 * δ / En m p' = 2 * δ * (1 / En m p') := by ring
        have e2 : 2 * δ / En m q' = 2 * δ * (1 / En m q') := by ring
        rw [e1] at hda; rw [e2] at hdb; linarith
      linarith
    have hpos : 0 ≤ 4 * δ * (1 / En m p' + 1 / En m q') := (abs_nonneg _).trans hnum
    calc |a * b - a' * b'| * β ≤ (4 * δ * (1 / En m p' + 1 / En m q')) * β := by gcongr
      _ ≤ _ := by gcongr
  have hlp := lam_lip (m := m) hn p p'
  have hlq := lam_lip (m := m) hn q q'
  have hll : |(lam m n p - lam m n q) - (lam m n p' - lam m n q')| ≤ 4 * δ := by
    rw [show (lam m n p - lam m n q) - (lam m n p' - lam m n q')
      = (lam m n p - lam m n p') - (lam m n q - lam m n q') by ring]
    exact (abs_sub _ _).trans (by linarith)
  have hlp0 := lam_pos hm hn p'; have hlq0 := lam_pos hm hn q'
  have hl' : |lam m n p' - lam m n q'| ≤ lam m n p' + lam m n q' := by
    rw [abs_le]; constructor <;> linarith
  have hl'0 : 0 ≤ lam m n p' + lam m n q' := by linarith
  have hH := norm_Fhat_sub_le F (P4 m p + P4 m q) (P4 m p' + P4 m q')
  have hF1 := norm_Fhat_le F (P4 m p + P4 m q)
  have hH0 : 0 ≤ Hmod F ((P4 m p + P4 m q) - (P4 m p' + P4 m q')) := (norm_nonneg _).trans hH
  unfold Bker
  rw [pref_eq, pref_eq]
  set L := (lam m n p - lam m n q) * (s / C)
  set L' := (lam m n p' - lam m n q') * (s' / C)
  set G := Fhat F (P4 m p + P4 m q); set G' := Fhat F (P4 m p' + P4 m q')
  have e : (L : ℂ) * G - (L' : ℂ) * G' = ((L - L' : ℝ) : ℂ) * G + (L' : ℂ) * (G - G') := by
    push_cast; ring
  have hLL : |L - L'| ≤ (8 * δ + (lam m n p' + lam m n q') * (4 * δ * (1 / En m p' + 1 / En m q') / β)) / C := by
    rw [show L - L' = ((lam m n p - lam m n q) * s - (lam m n p' - lam m n q') * s') / C by
      simp only [L, L']; ring, abs_div, abs_of_pos hCp]
    gcongr
    rw [show (lam m n p - lam m n q) * s - (lam m n p' - lam m n q') * s'
      = ((lam m n p - lam m n q) - (lam m n p' - lam m n q')) * s
        + (lam m n p' - lam m n q') * (s - s') by ring]
    refine (abs_add_le _ _).trans ?_
    rw [abs_mul, abs_mul, abs_of_nonneg hs0]
    have h1 : |(lam m n p - lam m n q) - (lam m n p' - lam m n q')| * s ≤ 4 * δ * 2 :=
      mul_le_mul hll hs2 hs0 (by linarith [abs_nonneg ((lam m n p - lam m n q) - (lam m n p' - lam m n q'))])
    have h2 : |lam m n p' - lam m n q'| * |s - s'|
        ≤ (lam m n p' + lam m n q') * ((4 * δ * (1 / En m p' + 1 / En m q')) / β) :=
      mul_le_mul hl' hss (abs_nonneg _) hl'0
    linarith
  have hL'b : |L'| ≤ (lam m n p' + lam m n q') * 2 / C := by
    simp only [L']
    rw [abs_mul, abs_div, abs_of_nonneg hs'0, abs_of_pos hCp, mul_div_assoc]
    exact mul_le_mul hl' (by gcongr) (by positivity) hl'0
  rw [e]
  calc ‖((L - L' : ℝ) : ℂ) * G + (L' : ℂ) * (G - G')‖
      ≤ |L - L'| * 1 + |L'| * Hmod F ((P4 m p + P4 m q) - (P4 m p' + P4 m q')) := by
        refine (norm_add_le _ _).trans ?_
        rw [norm_mul, norm_mul, Complex.norm_real, Complex.norm_real, Real.norm_eq_abs,
          Real.norm_eq_abs]
        gcongr
    _ ≤ (8 * δ + (lam m n p' + lam m n q') * (4 * δ * (1 / En m p' + 1 / En m q') / β)) / C
          + (lam m n p' + lam m n q') * 2 / C * Hmod F ((P4 m p + P4 m q) - (P4 m p' + P4 m q')) := by
        gcongr; linarith
    _ = _ := by ring

/-- The change of the four-momentum sum has norm at most 2δ. -/
lemma norm_P4_sum_le {δ : ℝ} (p q p' q' : V3) (hp : ‖p - p'‖ ≤ δ) (hq : ‖q - q'‖ ≤ δ) :
    ‖(P4 m p + P4 m q) - (P4 m p' + P4 m q')‖ ≤ 2 * δ := by
  rw [norm_prod_le_iff]
  constructor
  · simp only [P4, Prod.fst_sub, Prod.fst_add, Real.norm_eq_abs]
    have h1 := En_lip m p p'; have h2 := En_lip m q q'
    rw [show En m p + En m q - (En m p' + En m q') = (En m p - En m p') + (En m q - En m q') by ring]
    exact (abs_add_le _ _).trans (by linarith)
  · simp only [P4, Prod.snd_sub, Prod.snd_add]
    rw [show p + q - (p' + q') = (p - p') + (q - q') by abel]
    exact (norm_add_le _ _).trans (by linarith)

end Pert

section Space

variable (m : ℝ) (n : V3)

lemma Bmat_smul_pk (s δ : ℝ) (a b : V3) :
    Bmat F m n (fun _ : Unit => fun p => (s : ℂ) * (pk δ a p : ℂ))
      (fun _ : Unit => fun p => (s : ℂ) * (pk δ b p : ℂ)) () ()
      = ((s ^ 2 : ℝ) : ℂ) * ∫ z, Bker F m n z.1 z.2 * (conj ((pk δ a z.1 : ℂ)) * (pk δ b z.2 : ℂ)) ∂μ2 := by
  unfold Bmat
  rw [← integral_const_mul]
  congr 1; ext z
  simp only [map_mul, Complex.conj_ofReal, Complex.ofReal_pow]
  ring

lemma Amat_smul_pk (s δ : ℝ) (a : V3) :
    Amat F m n (fun _ : Unit => fun p => (s : ℂ) * (pk δ a p : ℂ)) () ()
      = ((s ^ 2 : ℝ) : ℂ) * ∫ z, Aker F m n z.1 z.2 * (conj ((pk δ a z.1 : ℂ)) * (pk δ a z.2 : ℂ)) ∂μ2 := by
  rw [← omean_eq_Amat, omean_smul]; rfl

/-- Packet entries near the centres: diagonal entries at most 24 Y I²/C, pair entry at least
Y I²/(2C). -/
lemma space_bounds (hm : 0 < m) (hn1 : ‖n‖ ≤ 1) {δ Y r : ℝ} (p0 q0 : V3) (hδ : 0 < δ)
    (hδ1 : δ ≤ 1) (hY : 544 ≤ Y) (hE1 : En m p0 ≤ 2 * Y) (hE2 : En m q0 ≤ 2 * Y)
    (hY1 : Y ≤ En m p0) (hY2 : Y ≤ En m q0) (hx1 : 1 / 4 ≤ xr m n p0) (hx2 : 1 / 4 ≤ xr m n q0)
    (hlam : lam m n p0 + lam m n q0 ≤ 4 * Y) (hB0 : Y / (2 * (2 * π) ^ 3) ≤ ‖Bker F m n p0 q0‖)
    (hrH : ∀ D : ℝ × V3, ‖D‖ < r → Hmod F D < 1 / 64) (hδr : 2 * δ < r) :
    ‖∫ z, Aker F m n z.1 z.2 * (conj ((pk δ p0 z.1 : ℂ)) * (pk δ p0 z.2 : ℂ)) ∂μ2‖
        ≤ 24 * Y / (2 * (2 * π) ^ 3) * ((∫ p, tent δ p) * ∫ p, tent δ p) ∧
    ‖∫ z, Aker F m n z.1 z.2 * (conj ((pk δ q0 z.1 : ℂ)) * (pk δ q0 z.2 : ℂ)) ∂μ2‖
        ≤ 24 * Y / (2 * (2 * π) ^ 3) * ((∫ p, tent δ p) * ∫ p, tent δ p) ∧
    Y / (2 * (2 * (2 * π) ^ 3)) * ((∫ p, tent δ p) * ∫ p, tent δ p)
      ≤ ‖∫ z, Bker F m n z.1 z.2 * (conj ((pk δ p0 z.1 : ℂ)) * (pk δ q0 z.2 : ℂ)) ∂μ2‖ := by
  set C := 2 * (2 * π) ^ 3 with hC
  have hCp : 0 < C := by positivity
  have hI := integral_tent_pos hδ
  have hII : 0 ≤ (∫ p, tent δ p) * ∫ p, tent δ p := by positivity
  have hkA : Continuous fun z : V3 × V3 => Aker F m n z.1 z.2 := continuous_Aker F m n hm
  have hkB : Continuous fun z : V3 × V3 => Bker F m n z.1 z.2 := continuous_Bker F m n hm
  -- diagonal bound
  have hdiag : ∀ c : V3, En m c ≤ 2 * Y →
      ‖∫ z, Aker F m n z.1 z.2 * (conj ((pk δ c z.1 : ℂ)) * (pk δ c z.2 : ℂ)) ∂μ2‖
        ≤ 24 * Y / C * ((∫ p, tent δ p) * ∫ p, tent δ p) := by
    intro c hc
    have h := box_estimate (fun p q => Aker F m n p q) hkA 0 (24 * Y / C) (pk δ c) (pk δ c)
      (continuous_pk δ c) (hasCompactSupport_pk δ c) (fun p => tent_nonneg _ _)
      (continuous_pk δ c) (hasCompactSupport_pk δ c) (fun p => tent_nonneg _ _) ?_
    · rw [zero_mul, sub_zero, integral_pk] at h
      exact h
    · intro p q hp hq
      have hp' := pk_ne_zero hp; have hq' := pk_ne_zero hq
      rw [sub_zero]
      refine (norm_Aker_le F hm hn1 p q).trans ?_
      have ep := En_lip m p c; have eq := En_lip m q c
      have lp := lam_le hm hn1 p; have lq := lam_le hm hn1 q
      have h6 : lam m n p + lam m n q ≤ 12 * Y := by
        rw [abs_le] at ep eq; linarith
      rw [div_le_div_iff_of_pos_right hCp]
      linarith
  refine ⟨hdiag p0 hE1, hdiag q0 hE2, ?_⟩
  -- pair bound
  have hEp := En_pos m hm p0; have hEq := En_pos m hm q0
  have hε : ∀ p q, pk δ p0 p ≠ 0 → pk δ q0 q ≠ 0 →
      ‖Bker F m n p q - Bker F m n p0 q0‖ ≤ 3 * Y / (8 * C) := by
    intro p q hp hq
    have hp' := (pk_ne_zero hp).le; have hq' := (pk_ne_zero hq).le
    have h := Bker_pert F hm hn1 (by norm_num : (0 : ℝ) < 1 / 4) p q p0 q0 hp' hq' hx1 hx2
    have hD := norm_P4_sum_le (m := m) p q p0 q0 hp' hq'
    have hH : Hmod F ((P4 m p + P4 m q) - (P4 m p0 + P4 m q0)) < 1 / 64 :=
      hrH _ (lt_of_le_of_lt hD hδr)
    have hl0 : 0 ≤ lam m n p0 + lam m n q0 := by
      linarith [lam_pos hm hn1 p0, lam_pos hm hn1 q0]
    have hinv1 : 1 / En m p0 ≤ 1 / Y := one_div_le_one_div_of_le (by linarith) hY1
    have hinv2 : 1 / En m q0 ≤ 1 / Y := one_div_le_one_div_of_le (by linarith) hY2
    have hYp : 0 < Y := by linarith
    have hH0 : 0 ≤ Hmod F ((P4 m p + P4 m q) - (P4 m p0 + P4 m q0)) :=
      (norm_nonneg _).trans (norm_Fhat_sub_le F _ _)
    have k1 : 4 * δ * (1 / En m p0 + 1 / En m q0) / (1 / 4) ≤ 32 / Y := by
      rw [div_le_iff₀ (by norm_num : (0 : ℝ) < 1 / 4)]
      have : 4 * δ * (1 / En m p0 + 1 / En m q0) ≤ 4 * 1 * (1 / Y + 1 / Y) := by
        gcongr
      have e : 32 / Y * (1 / 4) = 4 * 1 * (1 / Y + 1 / Y) := by ring
      linarith
    have hX0 : 0 ≤ 4 * δ * (1 / En m p0 + 1 / En m q0) / (1 / 4)
        + 2 * Hmod F ((P4 m p + P4 m q) - (P4 m p0 + P4 m q0)) := by
      have : 0 ≤ 4 * δ * (1 / En m p0 + 1 / En m q0) / (1 / 4) := by positivity
      linarith
    have k2 : (lam m n p0 + lam m n q0)
        * (4 * δ * (1 / En m p0 + 1 / En m q0) / (1 / 4)
          + 2 * Hmod F ((P4 m p + P4 m q) - (P4 m p0 + P4 m q0)))
        ≤ (4 * Y) * (32 / Y + 2 * (1 / 64)) :=
      mul_le_mul hlam (by linarith) hX0 (by positivity)
    have k3 : (4 * Y) * (32 / Y + 2 * (1 / 64)) = 128 + Y / 8 := by field_simp; ring
    have hsum : 8 * δ + (lam m n p0 + lam m n q0)
        * (4 * δ * (1 / En m p0 + 1 / En m q0) / (1 / 4)
          + 2 * Hmod F ((P4 m p + P4 m q) - (P4 m p0 + P4 m q0))) ≤ 3 * Y / 8 := by
      linarith
    refine h.trans ?_
    calc _ ≤ 3 * Y / 8 / C := div_le_div_of_nonneg_right hsum hCp.le
      _ = 3 * Y / (8 * C) := by field_simp
  have h := box_estimate (fun p q => Bker F m n p q) hkB (Bker F m n p0 q0) (3 * Y / (8 * C))
    (pk δ p0) (pk δ q0) (continuous_pk δ p0) (hasCompactSupport_pk δ p0)
    (fun p => tent_nonneg _ _) (continuous_pk δ q0) (hasCompactSupport_pk δ q0)
    (fun p => tent_nonneg _ _) hε
  rw [integral_pk, integral_pk] at h
  set Z := ∫ z, Bker F m n z.1 z.2 * (conj ((pk δ p0 z.1 : ℂ)) * (pk δ q0 z.2 : ℂ)) ∂μ2
  set II := (∫ p, tent δ p) * ∫ p, tent δ p
  have hK : ‖Bker F m n p0 q0 * ((II : ℝ) : ℂ)‖ = ‖Bker F m n p0 q0‖ * II := by
    rw [norm_mul, Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg hII]
  have htri : ‖Bker F m n p0 q0 * ((II : ℝ) : ℂ)‖ ≤ ‖Z‖ + 3 * Y / (8 * C) * II := by
    have := norm_sub_norm_le (Bker F m n p0 q0 * ((II : ℝ) : ℂ)) Z
    rw [norm_sub_rev] at this
    linarith
  rw [hK] at htri
  have hm1 : Y / C * II ≤ ‖Bker F m n p0 q0‖ * II := mul_le_mul_of_nonneg_right hB0 hII
  have e : Y / (2 * C) * II = Y / C * II - 3 * Y / (8 * C) * II - Y / (8 * C) * II := by
    field_simp; ring
  have hpos : 0 ≤ Y / (8 * C) * II := by
    have : 0 ≤ Y := by linarith
    positivity
  linarith

/-- Final arithmetic of the spacelike case. -/
lemma space_num {s I J C Y M : ℝ} (hs2 : s ^ 2 = 1 / J) (hI : 0 < I) (hJ : 0 < J) (hC : 0 < C)
    (hY : 0 < Y) (hYM : 768 * |M| * C * J / (I * I) ≤ Y) :
    -min (s ^ 2 * (Y / (2 * C) * (I * I)) / 4)
      ((s ^ 2 * (Y / (2 * C) * (I * I))) ^ 2 / (4 * (s ^ 2 * (48 * Y / C * (I * I))))) ≤ -M := by
  obtain ⟨K, hK⟩ : ∃ K : ℝ, K = s ^ 2 * (Y / C * (I * I)) := ⟨_, rfl⟩
  have hK0 : 0 < K := by rw [hK, hs2]; positivity
  have e1 : s ^ 2 * (Y / (2 * C) * (I * I)) / 4 = K / 8 := by rw [hK]; ring
  have e2 : (s ^ 2 * (Y / (2 * C) * (I * I))) ^ 2 / (4 * (s ^ 2 * (48 * Y / C * (I * I))))
      = K / 768 := by
    rw [hK]; field_simp; ring
  rw [e1, e2, min_eq_right (by linarith)]
  have hKM : M ≤ K / 768 := by
    have hKe : K = Y * I ^ 2 / (C * J) := by rw [hK, hs2]; field_simp
    rw [hKe]
    have h1 : 768 * |M| * C * J ≤ Y * (I * I) := by
      rwa [div_le_iff₀ (by positivity)] at hYM
    have h3 : |M| ≤ Y * (I * I) / (768 * C * J) := by
      rw [le_div_iff₀ (by positivity)]; linarith
    have h4 : Y * I ^ 2 / (C * J) / 768 = Y * (I * I) / (768 * C * J) := by
      field_simp
    rw [h4]
    linarith [le_abs_self M]
  linarith

/-- Centre data for p₀ = Y(n + w), q₀ = -p₀ with w ⟂ n unit and Y ≥ m. -/
lemma space_centres (hm : 0 < m) (hn : ‖n‖ = 1) (w : V3) (hw : ‖w‖ = 1) (hnw : ⟪n, w⟫ = 0)
    {Y : ℝ} (hYm : m ≤ Y) (c : ℝ) (hF : ∀ᵐ x ∂F, x.1 = c) :
    En m (Y • (n + w)) ≤ 2 * Y ∧ En m (-(Y • (n + w))) ≤ 2 * Y ∧
    Y ≤ En m (Y • (n + w)) ∧ Y ≤ En m (-(Y • (n + w))) ∧
    1 / 4 ≤ xr m n (Y • (n + w)) ∧ 1 / 4 ≤ xr m n (-(Y • (n + w))) ∧
    lam m n (Y • (n + w)) + lam m n (-(Y • (n + w))) ≤ 4 * Y ∧
    Y / (2 * (2 * π) ^ 3) ≤ ‖Bker F m n (Y • (n + w)) (-(Y • (n + w)))‖ := by
  set C := 2 * (2 * π) ^ 3 with hC
  have hCp : 0 < C := by positivity
  have hY0 : 0 < Y := lt_of_lt_of_le hm hYm
  set p0 := Y • (n + w) with hp0
  have hnw2 : ‖n + w‖ ^ 2 = 2 := by
    rw [@norm_add_sq_real, hn, hw, hnw]; norm_num
  have hp2 : ‖p0‖ ^ 2 = 2 * Y ^ 2 := by
    rw [hp0, norm_smul, mul_pow, hnw2, Real.norm_eq_abs, sq_abs]; ring
  have hq2 : ‖-p0‖ ^ 2 = 2 * Y ^ 2 := by rw [norm_neg, hp2]
  obtain ⟨E, hE⟩ : ∃ E : ℝ, E = √(m ^ 2 + 2 * Y ^ 2) := ⟨_, rfl⟩
  have hEp : En m p0 = E := by rw [En, hp2, hE]
  have hEq : En m (-p0) = E := by rw [En, hq2, hE]
  have hE2 : E ^ 2 = m ^ 2 + 2 * Y ^ 2 := by rw [hE, Real.sq_sqrt (by positivity)]
  have hE0 : 0 ≤ E := by rw [hE]; exact Real.sqrt_nonneg _
  have hEle : E ≤ 2 * Y := by
    rw [hE, show 2 * Y = √((2 * Y) ^ 2) by rw [Real.sqrt_sq (by linarith)]]
    exact Real.sqrt_le_sqrt (by nlinarith)
  have hYE : Y ≤ E := by
    rw [hE]
    calc Y = √(Y ^ 2) := (Real.sqrt_sq hY0.le).symm
      _ ≤ _ := Real.sqrt_le_sqrt (by nlinarith)
  have hEpos : 0 < E := lt_of_lt_of_le hY0 hYE
  have h43 : 4 * Y ≤ 3 * E := by nlinarith
  have hin : ⟪n, p0⟫ = Y := by
    rw [hp0, inner_smul_right, inner_add_right, real_inner_self_eq_norm_sq, hn, hnw]; ring
  have hinq : ⟪n, -p0⟫ = -Y := by rw [inner_neg_right, hin]
  have hlp : lam m n p0 = E - Y := by rw [lam, hEp, hin]
  have hlq : lam m n (-p0) = E + Y := by rw [lam, hEq, hinq]; ring
  have hxp : xr m n p0 = (E - Y) / E := by rw [xr, hlp, hEp]
  have hxq : xr m n (-p0) = (E + Y) / E := by rw [xr, hlq, hEq]
  refine ⟨hEp ▸ hEle, hEq ▸ hEle, hEp ▸ hYE, hEq ▸ hYE, ?_, ?_, ?_, ?_⟩
  · rw [hxp, le_div_iff₀ hEpos]; linarith
  · rw [hxq, le_div_iff₀ hEpos]; linarith
  · rw [hlp, hlq]; linarith
  · have hsum : P4 m p0 + P4 m (-p0) = ((2 * E : ℝ), (0 : V3)) := by
      simp only [P4, hEp, hEq, Prod.mk_add_mk, add_neg_cancel]; congr 1; ring
    have hph : ‖Fhat F (P4 m p0 + P4 m (-p0))‖ = 1 := by
      rw [hsum, Fhat_time F c (2 * E) hF]; exact Complex.norm_exp_ofReal_mul_I _
    have hprod : 1 / 2 ≤ xr m n p0 * xr m n (-p0) := by
      rw [hxp, hxq, div_mul_div_comm, le_div_iff₀ (by positivity)]; nlinarith
    have hsq : 1 / 2 ≤ √(xr m n p0 * xr m n (-p0)) := by
      rw [show (1 / 2 : ℝ) = √((1 / 2) ^ 2) by rw [Real.sqrt_sq]; norm_num]
      exact Real.sqrt_le_sqrt (by nlinarith)
    unfold Bker
    rw [norm_mul, hph, mul_one, Complex.norm_real, Real.norm_eq_abs, pref_eq, hlp, hlq,
      show E - Y - (E + Y) = -(2 * Y) by ring, abs_mul, abs_neg, abs_of_pos (by linarith),
      abs_of_nonneg (by positivity)]
    calc Y / C = 2 * Y * (1 / 2 / C) := by field_simp
      _ ≤ 2 * Y * (√(xr m n p0 * xr m n (-p0)) / C) := by gcongr

/-- **Paper II (2.5) Theorem 2, spacelike plane, zero width.** For a probability measure carried by
a time slice x⁰ = c and every M there are unit continuous compactly supported electron and positron
orbitals g, h and a state of a CAR system on one electron and one positron mode (a rotated vacuum,
the paper's neutral superposition of the vacuum and the pair) whose stress mean, with the number
and pair entries of kernels (1)-(2) on g, h, is at most -M. -/
theorem thm2_space_state (hm : 0 < m) (hn : ‖n‖ = 1) (c : ℝ) (hF : ∀ᵐ x ∂F, x.1 = c) (M : ℝ) :
    ∃ g h : V3 → ℂ, Continuous g ∧ HasCompactSupport g ∧ ∫ p, ‖g p‖ ^ 2 = 1 ∧
      Continuous h ∧ HasCompactSupport h ∧ ∫ p, ‖h p‖ ^ 2 = 1 ∧
      ∃ (X : Type) (_ : Fintype X) (_ : DecidableEq X)
        (S : FNE.CAR.CARSystem (Unit ⊕ Unit) (Matrix X X ℂ)) (ρ : FNE.CAR.State (Matrix X X ℂ)),
        (ρ.ω (S.stress (Amat F m n (fun _ : Unit => g)) (Amat F m n (fun _ : Unit => h))
          (Bmat F m n (fun _ : Unit => g) (fun _ : Unit => h)))).re ≤ -M := by
  obtain ⟨w, hw, hwn, hnw⟩ := exists_perp n n
  obtain ⟨r, hr, hrH⟩ : ∃ r > 0, ∀ D : ℝ × V3, ‖D‖ < r → Hmod F D < 1 / 64 := by
    obtain ⟨r, hr, h⟩ := Metric.continuous_iff.1 (continuous_Hmod F) 0 (1 / 64) (by norm_num)
    refine ⟨r, hr, fun D hD => ?_⟩
    have h' := h D (by rwa [dist_zero_right])
    rw [Real.dist_eq, Hmod_zero, sub_zero] at h'
    exact (le_abs_self _).trans_lt h'
  obtain ⟨δ, hδdef⟩ : ∃ δ : ℝ, δ = min (r / 4) 1 := ⟨_, rfl⟩
  have hδ : 0 < δ := by rw [hδdef]; exact lt_min (by positivity) one_pos
  have hδ1 : δ ≤ 1 := by rw [hδdef]; exact min_le_right _ _
  have hδr : 2 * δ < r := by have := min_le_left (r / 4) 1; rw [← hδdef] at this; linarith
  obtain ⟨I, hIdef⟩ : ∃ I : ℝ, I = ∫ p, tent δ p := ⟨_, rfl⟩
  obtain ⟨J, hJdef⟩ : ∃ J : ℝ, J = ∫ p, tent δ p ^ 2 := ⟨_, rfl⟩
  have hI : 0 < I := hIdef ▸ integral_tent_pos hδ
  have hJ : 0 < J := hJdef ▸ integral_tent_sq_pos hδ
  obtain ⟨C, hC⟩ : ∃ C : ℝ, C = 2 * (2 * π) ^ 3 := ⟨_, rfl⟩
  have hCp : 0 < C := by rw [hC]; positivity
  obtain ⟨Y, hY⟩ : ∃ Y : ℝ, Y = 544 + m + 768 * |M| * C * J / (I * I) := ⟨_, rfl⟩
  have hT : 0 ≤ 768 * |M| * C * J / (I * I) := by positivity
  have hY544 : 544 ≤ Y := by rw [hY]; linarith
  have hYm : m ≤ Y := by rw [hY]; linarith
  have hYM : 768 * |M| * C * J / (I * I) ≤ Y := by rw [hY]; linarith
  have hY0 : 0 < Y := by linarith
  obtain ⟨hE1, hE2, hY1, hY2, hx1, hx2, hlam, hB0⟩ :=
    space_centres F m n hm hn w hw hnw hYm c hF
  obtain ⟨hA1, hA2, hB⟩ := space_bounds F m n hm hn.le (Y • (n + w)) (-(Y • (n + w))) hδ hδ1
    hY544 hE1 hE2 hY1 hY2 hx1 hx2 hlam hB0 hrH hδr
  rw [← hIdef, ← hC] at hA1 hA2 hB
  obtain ⟨s, hs⟩ : ∃ s : ℝ, s = 1 / √J := ⟨_, rfl⟩
  have hs2 : s ^ 2 = 1 / J := by rw [hs, div_pow, Real.sq_sqrt hJ.le, one_pow]
  have hunit : ∀ a : V3, ∫ p, ‖(s : ℂ) * (pk δ a p : ℂ)‖ ^ 2 = 1 := by
    intro a
    rw [norm_sq_smul_integral, hs2]
    have e : ∫ p, ‖(pk δ a p : ℂ)‖ ^ 2 = J := by
      rw [hJdef, ← integral_pk_sq δ a]
      congr 1; ext p
      rw [Complex.norm_real, Real.norm_eq_abs, sq_abs]
    rw [e, one_div_mul_cancel hJ.ne']
  have hcont : ∀ a : V3, Continuous fun p => (s : ℂ) * (pk δ a p : ℂ) := fun a =>
    continuous_const.mul (Complex.continuous_ofReal.comp (continuous_pk δ a))
  have hcs : ∀ a : V3, HasCompactSupport fun p => (s : ℂ) * (pk δ a p : ℂ) := fun a =>
    ((hasCompactSupport_pk δ a).comp_left Complex.ofReal_zero).mul_left
  refine ⟨fun p => (s : ℂ) * (pk δ (Y • (n + w)) p : ℂ),
    fun p => (s : ℂ) * (pk δ (-(Y • (n + w))) p : ℂ), hcont _, hcs _, hunit _, hcont _, hcs _,
    hunit _, ?_⟩
  set Ae := Amat F m n (fun _ : Unit => fun p => (s : ℂ) * (pk δ (Y • (n + w)) p : ℂ))
  set Ad := Amat F m n (fun _ : Unit => fun p => (s : ℂ) * (pk δ (-(Y • (n + w))) p : ℂ))
  set Bm := Bmat F m n (fun _ : Unit => fun p => (s : ℂ) * (pk δ (Y • (n + w)) p : ℂ))
    (fun _ : Unit => fun p => (s : ℂ) * (pk δ (-(Y • (n + w))) p : ℂ))
  have eA : Ae () () = ((s ^ 2 : ℝ) : ℂ) * _ := Amat_smul_pk F m n s δ (Y • (n + w))
  have eD : Ad () () = ((s ^ 2 : ℝ) : ℂ) * _ := Amat_smul_pk F m n s δ (-(Y • (n + w)))
  have eB : Bm () () = ((s ^ 2 : ℝ) : ℂ) * _ := Bmat_smul_pk F m n s δ (Y • (n + w)) (-(Y • (n + w)))
  have hs20 : 0 ≤ s ^ 2 := sq_nonneg s
  have nA : ‖Ae () ()‖ ≤ s ^ 2 * (24 * Y / C * (I * I)) := by
    rw [eA, norm_mul, Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg hs20]
    exact mul_le_mul_of_nonneg_left hA1 hs20
  have nD : ‖Ad () ()‖ ≤ s ^ 2 * (24 * Y / C * (I * I)) := by
    rw [eD, norm_mul, Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg hs20]
    exact mul_le_mul_of_nonneg_left hA2 hs20
  have nB : s ^ 2 * (Y / (2 * C) * (I * I)) ≤ ‖Bm () ()‖ := by
    rw [eB, norm_mul, Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg hs20]
    exact mul_le_mul_of_nonneg_left hB hs20
  have hsum : (Ae () ()).re + (Ad () ()).re ≤ s ^ 2 * (48 * Y / C * (I * I)) := by
    have := Complex.re_le_norm (Ae () ()); have := Complex.re_le_norm (Ad () ())
    have e : s ^ 2 * (48 * Y / C * (I * I)) = 2 * (s ^ 2 * (24 * Y / C * (I * I))) := by ring
    linarith
  have hs2p : 0 < s ^ 2 := by rw [hs2]; positivity
  obtain ⟨X, h1, h2, S, ρ, hρ⟩ := pair_state Ae Ad Bm (Amat_isHermitian F m n _)
    (Amat_isHermitian F m n _) (by positivity) (by positivity) hsum nB
  refine ⟨X, h1, h2, S, ρ, hρ.trans ?_⟩
  exact space_num hs2 hI hJ hCp hY0 hYM

end Space

end FNE.PaperIIKernel
