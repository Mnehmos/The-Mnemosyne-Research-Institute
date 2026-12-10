import DnumConjectures.Common.Switch

/-!
# CL-276 / OQ-158 — switches needed to halve the `L^d` torus: `k_min(½) = L^(d−1)`

Lineage: **CLAUDE-DNUM**. Ledger: CL-276 (CP39, E283/E284); OQ-158 narrowed.

Evidence in the ledger: exhaustive minimum bisection for 4×4 (8), 4×6 (8), 3×3×3 (26);
slab constructions using exactly `L^(d−1)` switches for d = 2 (L ≤ 32), d = 3 (L ≤ 12),
d = 4 (L = 4, 6). The lower bound `k ≥ ⌈min |∂S| / 2⌉` holds because one switch removes two
edges. The general minimum-bisection value `2L^(d−1)` for even `L` is the edge-isoperimetric
theorem for the discrete torus (literature **recalled**, not read: Bollobás–Leader type).

Status for Lean: the general statement is a **formalization target resting on a recalled
literature theorem**; the small cases are decidable.
-/

namespace Dnum.Claude.Torus

open Dnum.Graphs Classical

variable (L d : ℕ) [NeZero L]

/-- The discrete torus `(ℤ/L)^d` with nearest-neighbour edges. -/
def torusSG : SimpleGraph (Fin d → ZMod L) :=
  SimpleGraph.fromRel fun x y => ∃ i, y i = x i + 1 ∧ ∀ j, j ≠ i → y j = x j

/-- The torus as an edge set. -/
noncomputable def torusEdges : EdgeSet (Fin d → ZMod L) := (torusSG L d).edgeFinset

/-- Edge boundary `|∂S|`. -/
noncomputable def boundary (S : Finset (Fin d → ZMod L)) : ℕ :=
  Nat.card { p : (Fin d → ZMod L) × (Fin d → ZMod L) //
    p.1 ∈ S ∧ p.2 ∉ S ∧ (torusSG L d).Adj p.1 p.2 }

/-- **Minimum bisection of the even torus is `2 L^(d−1)`** (recalled literature theorem;
exhaustive for 4×4, 4×6). -/
theorem min_bisection (hL : 4 ≤ L) (hEven : Even L) (hd : 1 ≤ d) :
    (∀ S : Finset (Fin d → ZMod L), 2 * S.card = L ^ d → 2 * L ^ (d - 1) ≤ boundary L d S) ∧
    ∃ S : Finset (Fin d → ZMod L), 2 * S.card = L ^ d ∧ boundary L d S = 2 * L ^ (d - 1) := by
  sorry

/-- `H` has a union of components with exactly half the vertices. -/
def HasHalfCut (H : EdgeSet (Fin d → ZMod L)) : Prop :=
  ∃ S : Finset (Fin d → ZMod L), 2 * S.card = L ^ d ∧
    ∀ x y, (toSG H).Adj x y → (x ∈ S ↔ y ∈ S)

/-- **CL-276: `k_min(½) = L^(d−1)`.** Lower bound: no fewer switches separate half the
vertices. Upper bound: the slab construction reaches two components of `N/2` with exactly
`L^(d−1)` switches. -/
theorem kmin_half (hL : 4 ≤ L) (hEven : Even L) (hd : 1 ≤ d) :
    (∀ k H, ReachIn k (torusEdges L d) H → HasHalfCut L d H → L ^ (d - 1) ≤ k) ∧
    ∃ H, ReachIn (L ^ (d - 1)) (torusEdges L d) H ∧ numComponents H = 2 ∧ HasHalfCut L d H := by
  sorry

end Dnum.Claude.Torus
