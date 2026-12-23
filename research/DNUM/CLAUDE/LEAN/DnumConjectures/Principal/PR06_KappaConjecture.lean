import DnumConjectures.Common.KappaDEC

/-!
# PR06.1 — conjecture `κ_DEC = 4/(5 ln 5)` (Principal lineage)

Lineage: **Principal** (DNUM Principal Research Checkpoint 06, §PR06.1, 2026-12-06),
formalized by the CLAUDE-DNUM verification layer. The Principal's text is in
`PRINCIPAL/DNUM-Principal-Research-Checkpoint-06.md`; this file restates the conjecture
only and adds no Principal-lineage claim.

Status in the ledgers (CLAUDE-DNUM): **refuted numerically** (CL-166, E104 run 3, E112b,
E112c; interval-certified upper bound 0.4941679 at CP23, CL-167). Not refuted in Lean.

Lean targets:

* `pr06_conjecture` is recorded as a `def … : Prop`, **not** as an axiom or theorem, so
  nothing downstream can use it.
* `pr06_refuted` is a `Prop` target (not asserted) matching the ledger verdict; it is the formal target matching the ledger verdict. A proof needs an explicit
  admissible `Profile` with `M_p / ln D < 4/(5 ln 5)` — e.g. a smoothed version of the
  shell–envelope–shell configuration in `MATH/kappa_DEC_counterexample.md` — with interval
  bounds on the two integrals.
-/

namespace Dnum.Principal.PR06

open Real

/-- The PR06.1 conjecture, as a proposition (not asserted). -/
def pr06_conjecture : Prop := Dnum.kappaDEC = 4 / (5 * Real.log 5)

/-- Ledger verdict (CL-166): the conjecture is false. Open in Lean. -/
def pr06_refuted : Prop :=
  Dnum.kappaDEC < 4 / (5 * Real.log 5)

/-- The ledger verdict, once proved, refutes the conjecture. -/
theorem not_pr06_conjecture (href : pr06_refuted) : ¬ pr06_conjecture :=
  fun h => by unfold pr06_conjecture at h; unfold pr06_refuted at href; linarith

end Dnum.Principal.PR06
