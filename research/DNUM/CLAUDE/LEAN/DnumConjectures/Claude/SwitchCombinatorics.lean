import DnumConjectures.Common.Switch

/-!
# CL-262 and OQ-155 — switch fragmentation of the cycle `C_N`

Lineage: **CLAUDE-DNUM** formalization. Ledgers: CL-262 (CP38, E263/E264), OQ-155.
The closed form `S(N, L) = N(N − 2L + 1)/2` was **principal-derived** (Principal lineage,
reported to CLAUDE-DNUM) and **reproduced** by CLAUDE-DNUM by exhaustive enumeration for
`6 ≤ N ≤ 40`. The general-2-regular split and merge formulas were checked on 200 random
graphs (E263b). The limit `‖A² C_N‖ / N² → √3` is a **post-hoc, unproved** CLAUDE-DNUM
observation (E264c: monotone 1.441–1.551 for N = 20–32; the registered 5 % gate failed).

Status for Lean:

* `split_count_cycle`, `split_count_twoRegular`, `merge_count_twoRegular` — believed true
  (exhaustive / random checks); no written general proof in the repository. Small cases are
  decidable in principle.
* `oq155_conjecture` — **open conjecture**, recorded as a `Prop`.
* `oq155_uniform_bound` — the weaker "any uniform bound" asked for in OQ-155; open in Lean,
  expected to be elementary (`deg ≤ N²`, bounded path multiplicity).
-/

namespace Dnum.Claude.Switch

open Dnum.Graphs Classical Filter Topology

/-- `H` has exactly two connected components and both have at least `L` vertices. -/
def SplitsMacro (L : ℕ) {N : ℕ} (H : EdgeSet (Fin N)) : Prop :=
  ∃ c₁ c₂ : (toSG H).ConnectedComponent, c₁ ≠ c₂ ∧ (∀ c, c = c₁ ∨ c = c₂) ∧
    L ≤ c₁.supp.ncard ∧ L ≤ c₂.supp.ncard

/-- **CL-262 (principal-derived, reproduced for 6 ≤ N ≤ 40).** The number of single
switches of `C_N` that split it into two cycles of length `≥ L` is `N(N − 2L + 1)/2`. -/
theorem split_count_cycle (N L : ℕ) (hL : 3 ≤ L) (hLN : 2 * L ≤ N) :
    Nat.card { H : EdgeSet (Fin N) // Switch (cycleGraph N) H ∧ SplitsMacro L H }
      = N * (N - 2 * L + 1) / 2 := by
  sorry

/-- The components of `H` that are not components of `G` (as vertex sets) all have at
least `L` vertices. -/
def NewPartsLarge {V : Type*} [DecidableEq V] (L : ℕ) (G H : EdgeSet V) : Prop :=
  ∀ c : (toSG H).ConnectedComponent,
    (∀ c₀ : (toSG G).ConnectedComponent, c.supp ≠ c₀.supp) → L ≤ c.supp.ncard

/-- **CL-262, general 2-regular graphs (E263b, 200 random graphs).**
Splits of `G` creating two new cycles of length `≥ L`:
`Σ_{components c, |c| ≥ 2L} |c|(|c| − 2L + 1)/2`. -/
theorem split_count_twoRegular (N L : ℕ) (hL : 3 ≤ L) (G : EdgeSet (Fin N))
    (hG : IsTwoRegular G) :
    Nat.card { H : EdgeSet (Fin N) //
        Switch G H ∧ numComponents H = numComponents G + 1 ∧ NewPartsLarge L G H }
      = ∑ c : (toSG G).ConnectedComponent,
          if 2 * L ≤ c.supp.ncard then c.supp.ncard * (c.supp.ncard - 2 * L + 1) / 2 else 0 := by
  sorry

/-- **Merge count (E263b).** Switches of a 2-regular `G` joining two cycles:
`Σ_{i<j} 2 lᵢ lⱼ = N² − Σ_c |c|²`. -/
theorem merge_count_twoRegular (N : ℕ) (G : EdgeSet (Fin N)) (hG : IsTwoRegular G) :
    Nat.card { H : EdgeSet (Fin N) // Switch G H ∧ numComponents H + 1 = numComponents G }
      = N ^ 2 - ∑ c : (toSG G).ConnectedComponent, c.supp.ncard ^ 2 := by
  sorry

/-! ### OQ-155 — the second-order remainder `‖A² C_N‖` -/

/-- Number of two-step switch paths `C_N → K → H`, i.e. the `H`-entry of `A² C_N`. -/
noncomputable def paths2 (N : ℕ) (H : EdgeSet (Fin N)) : ℕ :=
  Nat.card { K : EdgeSet (Fin N) // Switch (cycleGraph N) K ∧ Switch K H }

/-- `‖A² C_N‖²` (Euclidean norm in the labeled-graph basis). -/
noncomputable def normSqA2 (N : ℕ) : ℕ := ∑ H : EdgeSet (Fin N), paths2 N H ^ 2

/-- **OQ-155 (open conjecture, post hoc): `‖A² C_N‖ / N² → √3`.** Not asserted. -/
def oq155_conjecture : Prop :=
  Tendsto (fun N : ℕ => Real.sqrt (normSqA2 N) / (N : ℝ) ^ 2) atTop (𝓝 (Real.sqrt 3))

/-- **OQ-155, weak form: a uniform bound `‖A² C_N‖ ≤ C N²`.** Open in Lean. -/
theorem oq155_uniform_bound : ∃ C : ℝ, ∀ N : ℕ, Real.sqrt (normSqA2 N) ≤ C * (N : ℝ) ^ 2 := by
  sorry

end Dnum.Claude.Switch
