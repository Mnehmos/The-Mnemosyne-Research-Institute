import DnumConjectures.Common.KappaDEC

/-!
# OQ-89 — the value of `κ_DEC`: bracket and open targets

Lineage: **CLAUDE-DNUM**. Ledgers: OQ-89 (open), CL-127-PROVED, CL-164, CL-166, CL-167.

Current bracket (ledger, CP23): `0.35355 ≤ κ_DEC ≤ 0.4941679`.

* Lower end `1/(2√2)` follows from CL-127-PROVED because `r ≥ R_c` on the matter
  (`Dnum.Claude.CL127.lnD_le_two_sqrt_two_Mp`). **Proved on paper.**
* Upper end is an interval-certified numerical configuration (saturated shell–envelope–shell),
  not a closed form. In Lean it needs an explicit witness profile.
* The true value is **open**. There is no conjecture for it in the ledgers; the candidate
  lower bounds `κ ≥ κ₁*` and `κ ≥ 0.494202` were refuted (E112g). `κ ≥ 0.494` is untested
  analytically and is listed below as a question, not a conjecture.
-/

namespace Dnum.Claude.OQ89

open Real

/-- Lower end of the bracket (from CL-127-PROVED). Proved on paper. -/
theorem kappa_lower : 1 / (2 * Real.sqrt 2) ≤ Dnum.kappaDEC := by
  sorry

/-- Upper end of the bracket (CL-167 interval certificate, saturated). Numerical; needs a
witness. Stated with the rounded value 0.4942. -/
theorem kappa_upper : Dnum.kappaDEC ≤ 0.4942 := by
  sorry

/-- The class is non-empty with `D > 1` (so `kappaDEC` is an infimum over a non-empty,
bounded-below set). Housekeeping target. -/
theorem exists_profile_lnD_pos : ∃ P : Dnum.Profile, 0 < P.lnD := by
  sorry

/-- **Open question, not a conjecture** (OQ-89, CP23 note): is `κ_DEC ≥ 0.494`? -/
def question_kappa_ge_0494 : Prop := (0.494 : ℝ) ≤ Dnum.kappaDEC

end Dnum.Claude.OQ89
