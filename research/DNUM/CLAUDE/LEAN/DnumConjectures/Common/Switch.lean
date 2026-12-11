import Mathlib

/-!
# Labeled simple graphs as edge sets, and the 2-switch move — definitions only

Shared setting for the cycle-geometry statements of CP37–CP39 (E252–E287). This file
makes no claim.

Source: docstring of `CLAUDE/EXPERIMENTS/E263_265_switch_combinatorics.py`. A graph on a
vertex type `V` is a finite set of unordered pairs. A **2-switch** removes two vertex-disjoint
edges `{a,b}, {c,d}` and adds `{a,c}, {b,d}`, provided both are absent (so the result stays
simple). The other rewiring `{a,d}, {b,c}` is the same move with `c, d` relabelled. Each
target graph arises from exactly one switch, so the switch adjacency matrix `A_sw` is 0/1
and counting switches equals counting target graphs.
-/

namespace Dnum.Graphs

open Classical

variable {V : Type*} [DecidableEq V]

/-- A labeled graph on `V` as an edge set. -/
abbrev EdgeSet (V : Type*) := Finset (Sym2 V)

/-- The 2-switch relation `G → H`. -/
def Switch (G H : EdgeSet V) : Prop :=
  ∃ a b c d : V,
    a ≠ b ∧ a ≠ c ∧ a ≠ d ∧ b ≠ c ∧ b ≠ d ∧ c ≠ d ∧
    s(a, b) ∈ G ∧ s(c, d) ∈ G ∧ s(a, c) ∉ G ∧ s(b, d) ∉ G ∧
    H = ((G.erase s(a, b)).erase s(c, d)) ∪ {s(a, c), s(b, d)}

/-- `H` is reachable from `G` by exactly `k` switches. -/
def ReachIn : ℕ → EdgeSet V → EdgeSet V → Prop
  | 0, G, H => G = H
  | k + 1, G, H => ∃ K, Switch G K ∧ ReachIn k K H

/-- The simple graph with edge set `G` (diagonal pairs are discarded). -/
def toSG (G : EdgeSet V) : SimpleGraph V := SimpleGraph.fromEdgeSet (G : Set (Sym2 V))

/-- Number of connected components. -/
noncomputable def numComponents (G : EdgeSet V) : ℕ := Nat.card (toSG G).ConnectedComponent

/-- Every vertex has degree 2 and there are no loops. -/
def IsTwoRegular [Fintype V] (G : EdgeSet V) : Prop :=
  (∀ e ∈ G, ¬ e.IsDiag) ∧ ∀ v : V, (G.filter (fun e => v ∈ e)).card = 2

/-- The labeled cycle `C_N`: `0 – 1 – ⋯ – (N−1) – 0`. -/
def cycleGraph (N : ℕ) : EdgeSet (Fin N) :=
  Finset.univ.image (fun i : Fin N => s(i, finRotate N i))

end Dnum.Graphs
