# DNUM conjecture catalogue for Lean (CLAUDE-DNUM, 2026-12-10)

Formal statements of the mathematical conjectures and proved-on-paper theorems in the DNUM
ledgers, prepared for machine proof. The package is in `CLAUDE/LEAN/` (Lean 4 v4.36.0,
Mathlib v4.36.0). Every statement **elaborates**: `lake build` succeeds, and the package
contains **no `sorry`**.

**Trust model (revised 2026-12-10 after external review of PR #12).** Only proved results are
`theorem`s. Every unproved statement (open conjecture, paper proof awaiting formalization,
numerical claim) is a `def … : Prop` target, so it can never be used as a premise. A proof of
target `foo` is a new `theorem foo_proof : foo`. `DnumConjectures/Audit.lean` pins the axioms
of every proved theorem with `#guard_msgs`, so the build fails if any of them comes to depend on
`sorryAx`. Results that need an unproved target take it as an explicit hypothesis (for example
`oq155_of_closed_form`).

This is CLAUDE-DNUM verification-layer work. Each entry names the lineage the statement
**comes from**. Principal-lineage statements live only in `DnumConjectures/Principal/`.
Shared definitions in `DnumConjectures/Common/` make no claims. Nothing here is a novelty
claim. Literature is "recalled" unless stated otherwise. Nothing has been submitted.

## Scope

"Conjecture" here means a ledger statement whose status is conjecture, numerical-only or
open-proof, and that has a precise mathematical form. The catalogue also includes the
proved-on-paper theorems those conjectures rest on, because the conjectures are stated in
their terms and their Lean proofs come first.

Open questions that are physical-model questions (most OQs after OQ-95: bounce
cosmology, tether dynamics, lattice field theory, and so on) are **out of scope**. They are
not conjectures with a fixed mathematical statement.

## Status legend

| Tag | Meaning |
|---|---|
| **OPEN-CONJ** | Open conjecture in the ledgers. Recorded as a `def … : Prop` and **not asserted**. |
| **REFUTED-NUM** | Refuted numerically in the ledgers. The Lean target (a `Prop`) is the negation. |
| **PAPER** | Proved on paper in the repository and not yet proved in Lean. The target is a `def … : Prop`. |
| **NUM** | Numerically supported only (exhaustive or random checks). Target is a `def … : Prop`. |
| **CAP** | Computer-assisted proof on paper: a written reduction to finitely many cases, which are checked by exhaustive enumeration. Not kernel-verified, not refereed. Target is a `def … : Prop`. |
| **RECALLED** | The general case rests on a literature theorem that is recalled, not read. |
| **LEAN ✓** | Proved in Lean. |
| **DEFERRED** | Not formalized. The reason is given. |

## Catalogue

### A. Cavity / redshift bounds (static spherical DEC matter)

Model: `Common/StaticSpherical.lean`. This is the reduced ODE (2.1) of `MATH/CL127_proof.md`
in integral form, with `ln D`, `K_p`, `M_p` and the ADM mass defined by identities
(3.1)–(3.2). The GR derivation of (2.1) and (3.1) is **taken as the definition** and is not
formalized. The model is the smooth class, so thin shells enter only as limits.

| ID | Lineage | Ledger | Statement (Lean name) | Status |
|---|---|---|---|---|
| A1 | CLAUDE | CL-127-PROVED | `calibration_slope_v`, `calibration_slope_u`, `b_zero` | **LEAN ✓** |
| A2 | CLAUDE | CL-127-PROVED | `b_deriv`: `b′` is the derivative of `b` | PAPER |
| A3 | CLAUDE | CL-127-PROVED | `beta_ge`, `beta_pos`: `β(σ) ≥ β(1) = 3√2/2 − 2 > 0` on `(0,1]` | **LEAN ✓** (exact factorisation; no interval arithmetic). Erratum: the first version said the minimum was `√2/8` at `σ = √2/4`; that is the minimum of the cubic numerator `h`, not of `β`. |
| A4 | CLAUDE | CL-127-PROVED | `calibration_nonneg`: `Ġ ≥ 0` at every DEC state | PAPER |
| A5 | CLAUDE | CL-127-PROVED | `cl127`: `ln D ≤ 2√2 K_p` | PAPER |
| A6 | CLAUDE | CL-127-PROVED | `lnD_le_two_sqrt_two_Mp`: `ln D ≤ 2√2 M_p` | PAPER |
| A7 | CLAUDE | CL-115 | `alpha_ge_third`: `α ≥ ⅓` for `p_r ≥ 0` | PAPER (statement calibration to be checked against E74) |
| A8 | CLAUDE | OQ-70a, CL-115 | `oq70a_conjecture` (`α = ½`), split into `oq70a_lower` and `oq70a_upper` | **OPEN-CONJ** |
| A9 | CLAUDE | CP15, C15 | `full_dec_Mmin_bounded`: the full-DEC version of A8 fails (`M_min ≤ 7` for every `D`) | REFUTED-NUM. Check the CP15 configurations meet the boundary conditions `z(0) = z(S) = 0` first. |
| A10 | CLAUDE | OQ-70 | `nonnegPr_reachable` (housekeeping) | PAPER-level (explicit families) |

### B. The cavity constant κ_DEC

Definition: `Common/KappaDEC.lean`, `κ_DEC = inf M_p/ln D` over the smooth class.

| ID | Lineage | Ledger | Statement (Lean name) | Status |
|---|---|---|---|---|
| B1 | **Principal** | PR06.1 | `pr06_conjecture`: `κ_DEC = 4/(5 ln 5)` | Recorded as a `Prop`. **REFUTED-NUM** (CL-166) |
| B2 | CLAUDE (verdict on B1) | CL-166, CL-167 | `pr06_refuted`: `κ_DEC < 4/(5 ln 5)`. `not_pr06_conjecture` (**LEAN ✓**) derives `¬ pr06_conjecture` from it. | REFUTED-NUM. Needs an explicit witness profile with interval bounds. |
| B3 | CLAUDE | OQ-89 | `kappa_lower`: `1/(2√2) ≤ κ_DEC` | PAPER (from A6) |
| B4 | CLAUDE | OQ-89, CL-167 | `kappa_upper`: `κ_DEC ≤ 0.4942` | NUM (interval-certified, saturated) |
| B5 | CLAUDE | OQ-89 | `exists_profile_lnD_pos` (housekeeping: the `sInf` set is non-empty; it is bounded below by `1/(2√2)` once A6 is proved) | PAPER-level. Conclusions drawn from `kappaDEC` need B5 and A6 first, because Lean's `sInf` of an empty or unbounded set is 0. The same holds for `Mmin` in A7–A10, which needs A10 and `admMass ≥ 0`. |
| B6 | CLAUDE | OQ-89 | `question_kappa_ge_0494`: is `κ_DEC ≥ 0.494`? | Open **question**, not a conjecture |
| B7 | CLAUDE | — | `kappa_smooth_eq_with_shells`: the smooth infimum equals the ledger κ_DEC, which admits thin shells | **Not stated in Lean.** It needs a distributional-shell model. This gap is listed so it is not forgotten. |

### C. Thin-shell towers (finite-dimensional; most tractable)

`Claude/ShellTowers.lean`

| ID | Lineage | Ledger | Statement (Lean name) | Status |
|---|---|---|---|---|
| C1 | CLAUDE | CL-164, Lemma A | `lemmaA_sub`, `lemmaA_add` | **LEAN ✓** |
| C2 | CLAUDE | CL-164, Lemma A | `shell_dec_iff`: `|𝒫| ≤ σ ⇔ ab ≥ 1/5` | PAPER |
| C3 | CLAUDE (single-shell case also in PR06.1) | CL-164 Step 3 | `single_shell` | PAPER |
| C4 | CLAUDE | CL-164 Step 4 | `log_mean_ge_geom_mean` | PAPER (classical inequality, recalled) |
| C5 | CLAUDE | CL-164 | `tower_bound`: `κ₀ ln D ≤ M_p` | PAPER (unrefereed) |
| C6 | CLAUDE | CL-164 | `tower_bound_eq`: equality forces `D = 5` | PAPER |

### D. Switch combinatorics on cycle geometries

`Common/Switch.lean`, `Claude/SwitchCombinatorics.lean`, `Claude/TorusBisection.lean`

| ID | Lineage | Ledger | Statement (Lean name) | Status |
|---|---|---|---|---|
| D1 | Principal-derived, reproduced by CLAUDE | CL-262 | `split_count_cycle`: `S(N,L) = N(N − 2L + 1)/2` | NUM (exhaustive for 6 ≤ N ≤ 40). No general proof in the repository. |
| D2 | CLAUDE | CL-262, E263b | `split_count_twoRegular` | NUM (200 random graphs) |
| D3 | CLAUDE | E263b | `merge_count_twoRegular`: merges `= N² − Σ|c|²` | NUM (200 random graphs) |
| D4 | CLAUDE | OQ-155, CL-262 | `oq155_conjecture`: `‖A²C_N‖/N² → √3` | **CAP** (2026-12-10): it follows from D9 (CAP) via D12 (LEAN ✓). See `notes/OQ155_closed_form_proof.md`. |
| D5 | CLAUDE | OQ-155 | `oq155_uniform_bound`: `‖A²C_N‖ ≤ C N²` | Open in Lean; expected to be elementary |
| D8 | CLAUDE (new, 2026-12-10) | OQ-155 | `deg_cycle`: `C_N` has exactly `N(N − 4)` switch neighbours | **PAPER** (short counting proof in `notes/OQ155_closed_form_proof.md`, Step 1). Exhaustive for 6 ≤ N ≤ 33. |
| D9 | CLAUDE (new) | OQ-155 | `normSqA2_closed_form`: `‖A²C_N‖² = 3N⁴ − 20N³ + 31N² − 8N` for `N ≥ 7` | **CAP** (2026-12-10). The locality lemma is reduced to N ≤ 16 and checked exhaustively; the value is a polynomial of degree ≤ 4 for N ≥ 21; the exact values for 7 ≤ N ≤ 26 are enumerated. The C counter corroborates every N from 6 to 33 and N = 40, 48, 56, 64. `N = 6` gives 630, not 636. The formula was found post hoc, not pre-registered. See `notes/OQ155_closed_form_proof.md`. |
| D10 | CLAUDE (new) | OQ-155 | `multiplicity_bound`, `multiplicity_bound_five`: every non-returning target has at most `B` (numerically 5) two-step paths | NUM (6 ≤ N ≤ 33). The locality reduction of D9 extends to it (sketch only, PAPER-sketch). |
| D11 | CLAUDE (new) | OQ-155 | `normSqA2_asymptotic`: `‖A²C_N‖² = 3N⁴ + O(N³)` (the review's form) | CAP (follows from D9) |
| D12 | CLAUDE (new) | OQ-155 | `oq155_of_closed_form`: D9 implies OQ-155 | **LEAN ✓** |
| D6 | CLAUDE | CL-276, OQ-158 | `min_bisection`: the even `L^d` torus has minimum bisection `2L^(d−1)` | RECALLED (exhaustive for 4×4 and 4×6) |
| D7 | CLAUDE | CL-276 | `kmin_half`: `k_min(½) = L^(d−1)` switches | Lower bound follows from D6. Upper bound is the slab construction (NUM for d ≤ 4). |

### E. Deferred (not formalized), with reasons

| ID | Lineage | Ledger | Conjecture | Why deferred |
|---|---|---|---|---|
| E1 | **NEON** | N05-3, C05-3 | **Conjecture K1**: `g ≤ 1` on every captured ray of a prograde circular emitter in Kerr | Mathlib has no Lorentzian geometry or Kerr geodesics. Formalizing it needs the explicit Carter-constant capture criterion and the emitter redshift as real functions. That reduction has not been written and checked in the repository. Status: NUM (20 radii). |
| E2 | CLAUDE | OQ-102 | κ < κ₀ under DEC plus a causal material model | Needs a material model (characteristic speeds). Not a fixed mathematical statement yet. |
| E3 | CLAUDE | CL-268, OQ-150 | Normalised ground geometry = Ewens(½) for all N (`P_conn ∝ N^(−1/2)`) | Needs the switch Hamiltonian and its ground state. The Ewens asymptotic alone is classical (recalled). |
| E4 | CLAUDE | OQ-156 | Constructive `k*(N)` bounds for `N ≤ 64` | No conjectured value in the ledger. |
| — | CLAUDE | CL-124 / OQ-83, OQ-87, OQ-90 | Earlier conjectures | **Closed** on paper by CL-127-PROVED and CL-145. They are covered by A5 and by the thin-shell gap B7. |
| — | CLAUDE | CL-107 (DEC exponent `(1+w)/2` for the full DEC) | | Refuted (CP15); covered by A9. |

## Response to the external review of PR #12 (2026-12-10)

| Review point | Outcome |
|---|---|
| β minimum is wrong; `β` is decreasing with minimum `β(1) = 3√2/2 − 2` | **Confirmed and proved in Lean** (A3). The paper's `√2/8` at `√2/4` is correct for the cubic numerator `h`, so `MATH/CL127_proof.md` stands; only this package's docstring was wrong. |
| OQ-155: `‖A²C_N‖² = 3N⁴ + O(N³)` via return / independent / exceptional paths | **Strongly supported.** Exhaustive enumeration shows an exact quartic (D9) with leading coefficient 3, a return term of exactly `N²(N − 4)²` (D8), and non-returning multiplicity ≤ 5 (D10). **Update, later on 2026-12-10:** D9 now has a computer-assisted proof (status CAP; see `notes/OQ155_closed_form_proof.md`). With D12 this settles OQ-155 at CAP level. The proof is not kernel-verified. |
| `sorry` theorems can be used as premises | **Fixed.** All unproved statements are now `Prop` targets, and `Audit.lean` checks every theorem's axioms. |
| `sInf` needs non-emptiness and lower bounds | Recorded as explicit prerequisites (B5, A10). |
| Sharp κ_DEC via calibration linear programs (2026-12-10) | **No improvement.** Separable calibrations stop at exactly 1/(2√2). Every apparent improvement (up to 0.4978, above the certified upper bound) failed off-sample checks. Kept as negative results in `notes/KAPPA_DEC_calibration_LP_negative_results.md`. The bracket 0.35355 ≤ κ_DEC ≤ 0.4941679 is unchanged. |
| Smooth versus thin-shell classes | Still open (B7). A distributional-shell model has not been written. |
| "Recover E139" | **No such experiment exists in this repository.** `SHARED/EXPERIMENT_REGISTRY.md` lists E139–E143 as "IDs skipped by PRS13; never used". Not acted on. |
| Generalised stress-cap and chamber investigations | The multi-layer "chambers" are **Principal-lineage** results (PR09, PR11: "three-layer chambers outperform the single shell", interval-certified). They are not yet catalogued here. Adding them needs the Principal statements restated in `Principal/` without mixing lineages. |

## Suggested solving order

1. **C2–C6** (shell towers): elementary real analysis. The proof is a concavity and induction argument; see `MATH/kappa_DEC_shell_towers_proof.md`.
2. **A2–A4** (calibration): one-variable and two-variable inequalities. Use `nlinarith` or `polyrith` after substituting `σ = √(1−x)`. A3 has an exact minimum `√2/8` at `σ = √2/4`.
3. **D8–D10, then D9** (OQ-155 via the review's decomposition; D12 already closes the limit),
   then **D5, D3, D1, D2** (finite combinatorics). Check small `N` with `decide` or `native_decide` on a computable reformulation first.
4. **A5–A6, B3** (integrate the calibration): needs `intervalIntegral` and a fundamental-theorem-of-calculus argument for an absolutely continuous `Φ(x(s), z(s))`.
5. **D6–D7**: needs the torus edge-isoperimetric inequality.
6. **A7–A9, B2, B4**: need explicit witness profiles and certified numerics. These are the hardest.
7. **A8**: genuine open conjecture. D4 reduces to D9.

## Build

```
cd research/DNUM/CLAUDE/LEAN
lake exe cache get     # prebuilt Mathlib
lake build
```

Network hosts needed in the cloud environment: `releases.lean-lang.org` (toolchain) and
`cache.mathlib.org` (Mathlib cache). `.lake/` is git-ignored.
