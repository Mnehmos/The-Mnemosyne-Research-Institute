import DnumConjectures.Common.StaticSpherical

/-!
# OQ-70 / OQ-70a — the DEC mass–redshift exponent

Lineage: **CLAUDE-DNUM**. Ledgers: CL-107, CL-115, OQ-70; reports CP14 §(DEC exponent),
CP15 (counterexample to the full-DEC version), C15 audit.

Let `M_min(D)` be the least ADM mass (cavity radius `R_c = 1`) of a configuration in a given
matter class reaching clock ratio at least `D`. The exponent is `α` in `M_min(D) ≈ D^α` as
`D → ∞`.

* **Full DEC (radial tension allowed): conjecture refuted** (CP15). `ln D` grows without
  bound at bounded `2M/R_c ≈ 12.6` (ln D = 194 at w = −0.99, 401 at w = −0.995; E74/E78
  configurations). Lean target `full_dec_Mmin_bounded` — numerical, needs a family of witnesses.
* **`p_r ≥ 0` (OQ-70a): open conjecture `α = ½`.** `α ≥ ⅓` is proved on paper (CL-115:
  `ln D_out ≤ 3 ln(M/m₁) + P₁/x₁ − ½ ln(1 − x₁)`); periodic-profile optimisation
  converges to `x = 0.8, P = 0`, i.e. `α = ½` (numerical).

**Scope.** The ledger question includes surface layers; `Dnum.Profile` is the smooth class.
Surface layers are limits of thin smooth layers, so the smooth statement is expected to be
equivalent, but that is not proved.
-/

namespace Dnum.Claude.OQ70

open Real Filter Topology

/-- `M_min(D)` over the profiles satisfying `cls`. -/
noncomputable def Mmin (cls : Dnum.Profile → Prop) (D : ℝ) : ℝ :=
  sInf { M : ℝ | ∃ P : Dnum.Profile, cls P ∧ Real.log D ≤ P.lnD ∧ M = P.admMass }

/-- The `p_r ≥ 0` class. -/
def NonnegPr (P : Dnum.Profile) : Prop := P.NonnegRadialPressure

/-- The full DEC class (every `Profile` already satisfies the DEC). -/
def FullDEC (_ : Dnum.Profile) : Prop := True

/-- Every `D` is reachable in the `p_r ≥ 0` class (so `Mmin` is an infimum over a non-empty
set). Housekeeping target; the stiff and isotropic families provide witnesses. -/
theorem nonnegPr_reachable (D : ℝ) :
    ∃ P : Dnum.Profile, NonnegPr P ∧ Real.log D ≤ P.lnD := by
  sorry

/-- **Proved on paper (CL-115): `α ≥ ⅓` for `p_r ≥ 0`.**
Formalized as: `liminf log M_min(D) / log D ≥ ⅓`, in the `∀ ε, eventually` form. -/
theorem alpha_ge_third (ε : ℝ) (hε : 0 < ε) :
    ∀ᶠ D in atTop, (1 / 3 - ε) * Real.log D ≤ Real.log (Mmin NonnegPr D) := by
  sorry

/-- **OQ-70a (open conjecture): `α_DEC = ½` for anisotropic DEC matter with `p_r ≥ 0`.**
Recorded as a proposition, not asserted. -/
def oq70a_conjecture : Prop :=
  Tendsto (fun D => Real.log (Mmin NonnegPr D) / Real.log D) atTop (𝓝 (1 / 2))

/-- The lower half of OQ-70a, the part that is genuinely open (the upper half is the
numerical construction): `liminf log M_min / log D ≥ ½`. -/
def oq70a_lower : Prop :=
  ∀ ε > 0, ∀ᶠ D in atTop, (1 / 2 - ε) * Real.log D ≤ Real.log (Mmin NonnegPr D)

/-- The upper half of OQ-70a (constructive side; numerically supported by the periodic
profiles converging to `x = 0.8, z = 0`). -/
def oq70a_upper : Prop :=
  ∀ ε > 0, ∀ᶠ D in atTop, Real.log (Mmin NonnegPr D) ≤ (1 / 2 + ε) * Real.log D

/-- **CP15: the full-DEC version is false.** With radial tension, `M_min` stays bounded.
Numerical in the ledger (2M/R_c ≈ 12.6, so `M ≤ 6.3`; stated with margin `M ≤ 7`). -/
theorem full_dec_Mmin_bounded : ∀ D : ℝ, 1 < D → Mmin FullDEC D ≤ 7 := by
  sorry

end Dnum.Claude.OQ70
