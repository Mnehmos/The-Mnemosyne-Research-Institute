import DnumConjectures.Common.StaticSpherical

/-!
# The cavity constant `κ_DEC` — definition only

Shared definition used by the Principal-lineage conjecture (PR06.1) and by the
CLAUDE-DNUM bracket results (OQ-89). This file makes no claim.

`κ_DEC` is the best constant in `M_p ≥ κ R_c ln D` over static spherical horizonless DEC
matter around a flat cavity:

  `κ_DEC = inf { M_p / (R_c ln D) : D > 1 }`.

**Scope caveat.** `Dnum.Profile` is the smooth class (no distributional thin shells). The
ledger's κ_DEC also admits thin shells, and the best known configurations (CL-166/CL-167)
are hybrids of shells and a thin envelope. Shells are limits of thin smooth layers
(CL-135, CL-145), so the smooth infimum is *expected* to equal the ledger's κ_DEC, but this
equality is **not proved** and is itself listed as target `kappa_smooth_eq_with_shells` in
`CATALOGUE.md`. Statements proved for the smooth class transfer to the ledger value only
via that target.
-/

namespace Dnum

/-- `κ_DEC` over the smooth class, `R_c = 1`. -/
noncomputable def kappaDEC : ℝ :=
  sInf { k : ℝ | ∃ P : Profile, 0 < P.lnD ∧ k = P.Mp / P.lnD }

end Dnum
