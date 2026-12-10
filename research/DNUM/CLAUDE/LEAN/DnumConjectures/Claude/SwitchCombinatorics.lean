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
* `oq155_conjecture` — **open conjecture**, recorded as a `Prop`. **Proved in Lean:**
  `oq155_of_closed_form` — the exact closed form `normSqA2_closed_form` implies it, so OQ-155
  reduces to a finite counting identity.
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
def split_count_cycle : Prop :=
  ∀ (N L : ℕ) (hL : 3 ≤ L) (hLN : 2 * L ≤ N),
    Nat.card { H : EdgeSet (Fin N) // Switch (cycleGraph N) H ∧ SplitsMacro L H }
      = N * (N - 2 * L + 1) / 2

/-- The components of `H` that are not components of `G` (as vertex sets) all have at
least `L` vertices. -/
def NewPartsLarge {V : Type*} [DecidableEq V] (L : ℕ) (G H : EdgeSet V) : Prop :=
  ∀ c : (toSG H).ConnectedComponent,
    (∀ c₀ : (toSG G).ConnectedComponent, c.supp ≠ c₀.supp) → L ≤ c.supp.ncard

/-- **CL-262, general 2-regular graphs (E263b, 200 random graphs).**
Splits of `G` creating two new cycles of length `≥ L`:
`Σ_{components c, |c| ≥ 2L} |c|(|c| − 2L + 1)/2`. -/
def split_count_twoRegular : Prop :=
  ∀ (N L : ℕ) (hL : 3 ≤ L) (G : EdgeSet (Fin N))
    (hG : IsTwoRegular G),
    Nat.card { H : EdgeSet (Fin N) //
        Switch G H ∧ numComponents H = numComponents G + 1 ∧ NewPartsLarge L G H }
      = ∑ c : (toSG G).ConnectedComponent,
          if 2 * L ≤ c.supp.ncard then c.supp.ncard * (c.supp.ncard - 2 * L + 1) / 2 else 0

/-- **Merge count (E263b).** Switches of a 2-regular `G` joining two cycles:
`Σ_{i<j} 2 lᵢ lⱼ = N² − Σ_c |c|²`. -/
def merge_count_twoRegular : Prop :=
  ∀ (N : ℕ) (G : EdgeSet (Fin N)) (hG : IsTwoRegular G),
    Nat.card { H : EdgeSet (Fin N) // Switch G H ∧ numComponents H + 1 = numComponents G }
      = N ^ 2 - ∑ c : (toSG G).ConnectedComponent, c.supp.ncard ^ 2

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
def oq155_uniform_bound : Prop :=
  ∃ C : ℝ, ∀ N : ℕ, Real.sqrt (normSqA2 N) ≤ C * (N : ℝ) ^ 2

/-! ### OQ-155 — exact structure (CLAUDE-DNUM, 2026-12-10, exhaustive enumeration)

Exhaustive enumeration of all two-step switch paths from `C_N` for `6 ≤ N ≤ 26`
(scratch computation, same switch rule as E263–E265) gives:

* `deg(C_N) = N(N − 4)` for every `N` in range;
* `‖A²C_N‖² = 3N⁴ − 20N³ + 31N² − 8N` **exactly** for `7 ≤ N ≤ 26` (fitted on 5 values,
  confirmed on the other 15); `N = 6` is an exception (630 vs 636);
* every target `H ≠ C_N` is reached by at most 5 two-step paths.

These are numerical observations (exhaustive per `N`, not a proof). They are consistent with
the external review's decomposition of PR #12 (return paths `deg² = N⁴ + O(N³)`;
four well-separated original edges give 12 targets with 2 paths each, `2N⁴ + O(N³)`;
the rest `O(N³)` given a uniform multiplicity bound). With `deg = N(N − 4)` the return term is
exactly `N²(N − 4)²`, leaving `2N⁴ − 12N³ + 15N² − 8N` for non-returning targets. -/

/-- Number of single switches of `C_N`. NUM: equals `N(N − 4)` for `6 ≤ N ≤ 26`. -/
def deg_cycle : Prop :=
  ∀ N : ℕ, 6 ≤ N →
    Nat.card { K : EdgeSet (Fin N) // Switch (cycleGraph N) K } = N * (N - 4)

/-- Uniform multiplicity bound for non-returning two-step targets (the key lemma of the
review's proof strategy). NUM: holds with `B = 5` for `6 ≤ N ≤ 26`. -/
def multiplicity_bound : Prop :=
  ∃ B : ℕ, ∀ N : ℕ, ∀ H : EdgeSet (Fin N), H ≠ cycleGraph N → paths2 N H ≤ B

/-- The sharp numerical form of the multiplicity bound. -/
def multiplicity_bound_five : Prop :=
  ∀ N : ℕ, ∀ H : EdgeSet (Fin N), H ≠ cycleGraph N → paths2 N H ≤ 5

/-- **Exact closed form (new conjecture, NUM for 7 ≤ N ≤ 26).** -/
def normSqA2_closed_form : Prop :=
  ∀ N : ℕ, 7 ≤ N →
    (normSqA2 N : ℝ) = 3 * (N : ℝ) ^ 4 - 20 * (N : ℝ) ^ 3 + 31 * (N : ℝ) ^ 2 - 8 * N

/-- The review's asymptotic form `‖A²C_N‖² = 3N⁴ + O(N³)`. -/
def normSqA2_asymptotic : Prop :=
  ∃ C : ℝ, ∀ N : ℕ, |(normSqA2 N : ℝ) - 3 * (N : ℝ) ^ 4| ≤ C * (N : ℝ) ^ 3

/-- The exact closed form implies OQ-155. -/
theorem oq155_of_closed_form (h : normSqA2_closed_form) : oq155_conjecture := by
  unfold oq155_conjecture
  have key : Tendsto (fun N : ℕ => Real.sqrt (3 - 20 / (N : ℝ) + 31 / (N : ℝ) ^ 2 - 8 / (N : ℝ) ^ 3))
      atTop (𝓝 (Real.sqrt 3)) := by
    have h1 : Tendsto (fun N : ℕ => (1 : ℝ) / (N : ℝ)) atTop (𝓝 0) :=
      tendsto_one_div_atTop_nhds_zero_nat
    have h2 : Tendsto (fun N : ℕ => 3 - 20 * ((1 : ℝ) / N) + 31 * ((1 : ℝ) / N) ^ 2
        - 8 * ((1 : ℝ) / N) ^ 3) atTop (𝓝 (3 - 20 * 0 + 31 * 0 ^ 2 - 8 * 0 ^ 3)) := by
      exact ((tendsto_const_nhds.sub (h1.const_mul 20)).add ((h1.pow 2).const_mul 31)).sub
        ((h1.pow 3).const_mul 8)
    have h3 := (Real.continuous_sqrt.tendsto _).comp h2
    simp only [mul_zero, sub_zero, add_zero, ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true,
      zero_pow] at h3
    refine h3.congr' ?_
    filter_upwards [eventually_gt_atTop 0] with N hN
    simp only [Function.comp]
    congr 1
    field_simp
  refine key.congr' ?_
  filter_upwards [eventually_ge_atTop 7] with N hN
  have hNpos : (0 : ℝ) < N := by exact_mod_cast (by omega : 0 < N)
  rw [h N hN]
  have hN2 : (0 : ℝ) < (N : ℝ) ^ 2 := by positivity
  have hrw : 3 - 20 / (N : ℝ) + 31 / (N : ℝ) ^ 2 - 8 / (N : ℝ) ^ 3
      = (3 * (N : ℝ) ^ 4 - 20 * (N : ℝ) ^ 3 + 31 * (N : ℝ) ^ 2 - 8 * N) / ((N : ℝ) ^ 2) ^ 2 := by
    field_simp
  rw [hrw, Real.sqrt_div' _ (by positivity), Real.sqrt_sq hN2.le]

end Dnum.Claude.Switch
