# DNUM conjecture catalogue for Lean (CLAUDE-DNUM, 2026-12-10)

Formal statements of the mathematical conjectures and proved-on-paper theorems in the DNUM
ledgers, prepared for machine proof. The package is in `CLAUDE/LEAN/` (Lean 4 v4.36.0,
Mathlib v4.36.0). Every statement **elaborates**: `lake build` succeeds. Every `sorry` is an
open target.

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
| **REFUTED-NUM** | Refuted numerically in the ledgers. The Lean target is the negation. |
| **PAPER** | Proved on paper in the repository and not yet proved in Lean. The target is a `theorem … := sorry`. |
| **NUM** | Numerically supported only (exhaustive or random checks). Target is a `theorem … := sorry`. |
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
| A3 | CLAUDE | CL-127-PROVED | `beta_pos`: `β(σ) > 0` on `(0,1]` | PAPER (+ interval check) |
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
| B2 | CLAUDE (verdict on B1) | CL-166, CL-167 | `pr06_refuted`: `κ_DEC < 4/(5 ln 5)`, which gives `not_pr06_conjecture` | REFUTED-NUM. Needs an explicit witness profile with interval bounds. |
| B3 | CLAUDE | OQ-89 | `kappa_lower`: `1/(2√2) ≤ κ_DEC` | PAPER (from A6) |
| B4 | CLAUDE | OQ-89, CL-167 | `kappa_upper`: `κ_DEC ≤ 0.4942` | NUM (interval-certified, saturated) |
| B5 | CLAUDE | OQ-89 | `exists_profile_lnD_pos` (housekeeping) | PAPER-level |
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
| D4 | CLAUDE | OQ-155, CL-262 | `oq155_conjecture`: `‖A²C_N‖/N² → √3` | **OPEN-CONJ** (post hoc; data 1.441–1.551 for N = 20–32, still rising) |
| D5 | CLAUDE | OQ-155 | `oq155_uniform_bound`: `‖A²C_N‖ ≤ C N²` | Open in Lean; expected to be elementary |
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

## Suggested solving order

1. **C2–C6** (shell towers): elementary real analysis. The proof is a concavity and induction argument; see `MATH/kappa_DEC_shell_towers_proof.md`.
2. **A2–A4** (calibration): one-variable and two-variable inequalities. Use `nlinarith` or `polyrith` after substituting `σ = √(1−x)`. A3 has an exact minimum `√2/8` at `σ = √2/4`.
3. **D5, D3, D1, D2** (finite combinatorics). Check small `N` with `decide` or `native_decide` on a computable reformulation first.
4. **A5–A6, B3** (integrate the calibration): needs `intervalIntegral` and a fundamental-theorem-of-calculus argument for an absolutely continuous `Φ(x(s), z(s))`.
5. **D6–D7**: needs the torus edge-isoperimetric inequality.
6. **A7–A9, B2, B4**: need explicit witness profiles and certified numerics. These are the hardest.
7. **A8, D4**: genuine open conjectures.

## Build

```
cd research/DNUM/CLAUDE/LEAN
lake exe cache get     # prebuilt Mathlib
lake build
```

Network hosts needed in the cloud environment: `releases.lean-lang.org` (toolchain) and
`cache.mathlib.org` (Mathlib cache). `.lake/` is git-ignored.
