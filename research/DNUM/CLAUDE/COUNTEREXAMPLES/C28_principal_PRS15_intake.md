# C28 — Intake and verification memo for Principal Research Synthesis 15 / Verification Order 11

*CLAUDE-DNUM · Checkpoint 28 · 2026-12-07 · private (P01 and P02 private; no novelty claimed; nothing submitted)*

Input: `PRINCIPAL/DNUM-Principal-Research-Checkpoint-15.md`.
- **PRS14 was not received** and is not in the repository or on any accessible branch. It is recorded as missing.
- CP27 was recovered at commit 0acb4b1.
- NEON URD03 CP03 was recovered from branch `neon/dnum-urd03-cp03` (commit 7d344ba). It was read, not executed: equations were re-derived and runs reproduced independently.
- Literature (Cao 2024, McMaken 2023, Carballo-Rubio 2026, FGG 1990, FMP 1990) is **unread**: access blocked (403) or not attempted. Statements attributed to it are recalled or principal-reported only.

Labels used below: **identity** (algebra), **theorem** (proved under stated assumptions), **numerical** (computed, with tolerance), **speculative** (heuristic or recalled).

---

## C28-0 KISS summary

1. **Endpoint (E153).** The principal is right. Each series branch diverges like ±(√6/8) ln N, and only their sum converges, still to (3√2/4)π. CP27's numerical check passed only because two wrong tail corrections cancelled. The proof is otherwise intact (`MATH/period_series_endpoint_correction.md`).
2. **Budget (E154).** The principal is right that CP27's log had units of m⁻². Corrected (s-wave), the allowed blueshift exponent is B_max = ½ ln(12 ρ_P/ρ_c), independent of mass: **32.0** for the toy ρ_c = 10⁷⁰ kg/m³ and **1.69** at Planck density. The CP27 conclusion strengthens: the trapped region must end within ~10⁻⁶⁰–10⁻³⁸ s.
3. **Degenerate horizons (E155).** A p-fold inner horizon slows the blueshift from e^V to e^(V^(1/p)). The blueshift is slowed but not stopped. Such horizons are fine-tuned (codimension p − 1), and in the DNUM exterior p ≤ 2.
4. **Horizon avoidance (E156).** A collapsing homogeneous ball with a local density cut-off avoids trapped surfaces only if its mass is below M_crit = √(8/(9πρ_c)). That is about one Planck mass at Planck density, and 28 M☉ even at nuclear density. Any trapped region with a regular centre has an inner apparent horizon (lemma).
5. **NEON CI18 (E157).** Both ignition runs reproduce. However, a ball of that universe embedded in empty space needs one of the following:
   - a negative-energy boundary shell;
   - an external energy supply;
   - passage through a trapped region, which brings back the CP27 inner horizon.
   Its boundary pressure is ≈ −ρ, so it cannot be glued to a vacuum exterior without a shell.
6. **Walls (E158).** The Farhi–Guth obstruction is not an artefact of the conservative thin wall. For **any** positive-energy wall with any surface equation of state, an inflating interior forces the exterior to the far side of the Einstein–Rosen bridge (identity). Switching sides requires R ≤ 2M. None of the 220 same-side starts inflate.
7. **Backreaction and tunnelling (E159/E160).** The controlled semiclassical window closes exactly where the survival question is decided. Tunnelling is unsuppressed only at Planck masses, where the calculation is uncontrolled. The missing theory is recorded, and no rate is claimed.

**Answer to the central question (C28-9):** within the assumptions tested, **no**. The strongest defensible statement is a conditional exclusion, not a no-go theorem.

---

## C28-1 Errata (historical files unchanged; their hashes remain valid)

| ID | Erratum | Old claim (file) | Correction | Evidence |
|---|---|---|---|---|
| E-CP28-1 | Endpoint convergence | "excess 1, Saalschützian, terms j⁻², both branches converge at z = 1" (`MATH/period_series_mellin_proof.md` §0, §5) | Excess 0, terms ±(√6/8)/j, branch-wise log divergence, paired convergence to (3√2/4)π | E153; `MATH/period_series_endpoint_correction.md`; CL-182-ERR |
| E-CP28-2 | Dimension error | E151 B_max = ½ln(48πρ/(l_p²κ²)) = 45–61 (argument in m⁻²) | s-wave B_max = ½ln(192π²ρr₋²/(l_p²κ²)) = ½ln(12ρ_P/ρ_c) = 32.0 / 1.69 | E154; CL-187-ERR |
| E-CP28-3 | Missing coefficient | κ_eff = (p/2)A^(1/p)\|ṙ₋\|^((p−1)/p) (C27, E147) | κ_eff = (p/2)A^(1/p)(2\|ṙ₋\|)^((p−1)/p); CP27's form is low by 2^((p−1)/p) = 1.59, 1.74, 1.81 (p = 3, 5, 7) | E155a; CL-185-ERR |
| E-CP28-4 | Wording | "rays track the side towards which r₋ moves" (C27) | Rays trail the horizon: they track on the side r₋ moves **away from** | E155a; CL-185-ERR |

OQ-114 is resolved:
- CP27's √V law at the moving extremal horizon was pre-asymptotic. The asymptotic law is V^(1/p).
- The static-plateau "V^(3.1–3.4)" came from the remnant eternal order-4 root left after the merger in that toy (E155d).
- Without a remnant, ln q grows like ≈ 1.75 ln V over V = 10–320 (local slopes falling toward 3/2).

---

## C28-2 E153: endpoint (P0)

All E153 checks are numerical except a and b, which are exact.

| Check | Result |
|---|---|
| E153a: excess 0 | ✅ (exact) |
| E153b: c₁ = −c₂ = √6/8 | ✅ (error 2e-41) |
| E153c: principal's table | ✅. The first run compared strings and failed spuriously; it now uses a rounding comparison (recorded in code). |
| E153d: paired sum to 1e-12 | ❌ **failed as registered** (3.7e-12, tail estimate). Post-hoc Richardson: 1.3e-17 ✅ |
| E153e: branch partial sums ~ c ln N | ✅ |

Absolute vs paired convergence:
- The paired series Σ(t¹ + t²) converges **absolutely**.
- The branch series diverge.
- "Combined convergence" means convergence of the paired series. It is not convergence of two conditionally convergent series.

---

## C28-3 E154: dimensionally consistent budget (P0)

- s-wave reading: ρ_4D = ρ_2D/(4πr²).
- With κ₋ = 3M/r₋² and r₋³ = 3M/(4πρ_c) (leading order in r₋/M), ρ r₋²/κ² = 1/(16π²ρ), so **B_max = ½ ln(12 ρ_P/ρ_c)**, independent of M. Status: identity at leading order; exact-root numbers agree to 1e-6.

| ρ_c (kg/m³) | B_max | Δv allowed (10 M☉ / 4.3e6 / 1e9 M☉) | unamplified s-wave / ρ_c | 4-D thermal bracket / ρ_c |
|---|---|---|---|---|
| 10⁷⁰ (toy) | 31.996 | 1.5e-38 / 1.9e-40 / 3.2e-41 s | 1.6e-28 | 2e7 – 1e18 |
| 2.11355e96 (Planck) | 1.688 | 2.2e-57 / 2.9e-59 / **4.7e-60 s** | **0.034** | 2e51 – 7e61 |

Audit of the approximations and assumptions:
- **Optimistic, not conservative.** The s-wave estimate omits higher multipoles and the 4-D anomaly. A 4-D local-thermal bracket ħκ⁴/(480π²) is a bracket, not a derived renormalized stress tensor (RSET). It would exceed ρ_c by 10⁷–10⁶² before any amplification. With κr₋ ~ 10¹⁷–10³¹ ≫ 1, the s-wave reduction is itself questionable.
- **Planck-density case.** The unamplified density is already 3 % of ρ_c, so semiclassical control is marginal from the start.
- **Clocks.** Δv is advanced time at r₋. Along the outgoing boundary dv/dτ ≥ 1, so the bound also holds, more strongly, in proper time.
- **Onset.** Δv starts at the onset of near-horizon tracking. Earlier exposure only increases B.

---

## C28-4 E155: degenerate focusing (P1)

Toy family: f_p = (x + s)^p (x − s)/(r^(p+1) + L^(p+1)). All E155a–e checks are ✅ (numerical).

| p | measured / corrected κ_eff | measured / CP27 form | budget slope d ln B / d ln V |
|---|---|---|---|
| 1 | 0.9991 | 0.9991 | 1.000 |
| 3 | 0.9958 | 1.581 | 0.3333 |
| 5 | 0.9983 | 1.738 | 0.2000 |
| 7 | 0.9991 | 1.810 | 0.1429 |

- **Realised ln q (p = 3, sine ramp):** 3.5, 6.5, 13.5, 24.1, 39.6 at V = 10…2560. The local slopes fall toward 1/3 (0.36 at the end). This is numerical, finite-V evidence for ln q ∝ V^(1/p).
- **Merger ramps and non-adiabaticity.** Most of ln q accrues after the merger in the remnant toy (artefact). Without a remnant, ln q grows logarithmically in V.
- **Perturbation stability (theorem, local).** A degenerate root of order p has codimension p − 1. Under a generic perturbation εg it splits into a simple root with κ = (p/2)A^(1/p)\|εg\|^((p−1)/p) (measured/predicted → 0.9999, 0.998, 0.993 at ε = 10⁻¹²). Degeneracy is **not** generically stable.
- **Matter model.** In the DNUM exterior m″ = −6β/r⁵ ≠ 0, so p ≤ 2 (p = 2 only at the merger M_crit). Higher p would need a different, fine-tuned matter model. None is supplied.

---

## C28-5 E156: horizon-avoiding cosmogenesis (P1)

Model: a homogeneous dust ball with the effective law H² = (8π/3)ρ(1 − ρ/ρ_c), matched shell-free to the effective exterior.

- **Identity.** 2m/R = Ṙ² = (2M₀/R)(1 − ρ/ρ_c).
- **Theorem.** max 2m/R = (M₀/M_crit)^(2/3), with **M_crit = √(8/(9πρ_c))**, equal to the exterior's extremal (horizon-merger) mass.
- **Numerical checks:**
  - E156a ❌ **failed as registered**. Taking the maximum over solver output steps misses the true maximum by ~3e-5. The post-hoc event-located maximum agrees to ≤ 2e-11 ✅. The registered trapped pattern [F, F, T, T, T] and the constraint residual < 2e-12 both held.
  - E156b ✅ (extremal mass = M_crit to 1e-15).
  - E156c ✅.

| ρ_c | M_crit |
|---|---|
| Planck 2.1e96 kg/m³ | 1.8e-8 kg ≈ 0.83 m_P |
| 10⁷⁰ | 2.6e5 kg |
| EC spin–torsion ~10⁵⁰ (recalled scale) | 2.6e15 kg |
| nuclear 2.3e17 | 27.6 M☉ |

**Necessary condition, any local trigger (theorem-level).** The boundary passes R = 2M₀ at density ρ_H = 3/(32πM₀²). That is 2e18 kg/m³ for 3 M☉, 18 kg/m³ for 10⁹ M☉. Avoidance needs an O(1) modification already at ρ_H. Any trigger that switches on only at ρ ≫ ρ_H, as density- or curvature-triggered effective models do, cannot avoid trapping for astrophysical masses. A non-local trigger is not excluded (heuristic; untested).

**Regular-centre lemma (theorem, spherical symmetry).**
- Between a regular centre (2m/R → 0) and a trapped sphere there is a marginal sphere, so every trapped region with a regular centre has an **inner apparent horizon**.
- A causally separate child needs trapped or anti-trapped spheres.
- "Horizon-avoiding" can therefore at most mean avoiding a *long-lived, large-κ* inner horizon, not every horizon.

Classification of outcomes:
- **(A) Horizonless bounce** (M₀ < M_crit): no trapped sphere; matter re-emerges into the same universe. **Not** child-universe formation (PRS15's own caveat).
- **(B) Temporary trapped region, black-to-white:** outer and inner apparent horizons. Bounded by the E154 budget.
- **(C) Eternal RN-type tower:** Cauchy horizon, mass inflation (CP27).
- **(D) Cosmological interior beyond the bridge** (Farhi–Guth type; E157/E158).

Schematic diagrams: `FIGURES/CLAUDE-DNUM-CP28_causal.png`. They are drawn topology, not computed compactifications.

---

## C28-6 E157: NEON CI18 ignition and junctions (P1)

**Reproduction (numerical).** I re-derived the equations independently: closed FRW, 8πG = 1, spin–torsion as stiff negative energy, friction transfer, solved with scipy DOP853. Both witnesses reproduce:

| witness | a₀ (NEON) | rel. err | Ḣ₀ rel. err | bounces | e-folds | max Hamiltonian residual |
|---|---|---|---|---|---|---|
| hero (m = 0.42, V_Λ = 0.35, γ = 0.15/0.20) | 1.252906 | 3.5e-7 | 1.7e-6 | 1 | 55 | 7.8e-11 |
| pure hysteresis (m = 0.30, V_Λ = 0.38, γ = 0) | 1.25767 | 2.8e-7 | 2.2e-6 | 1 | 55 | 4.9e-11 |

NEON's homogeneous claim is **confirmed as a homogeneous cosmological solution**. The questions below concern embedding it as an isolated collapsing object.

**Boundary (identity).** Take a comoving sphere χ_b with R = a sin χ_b.
- Misner–Sharp: C = 2Gm/R = (ȧ² + 1) sin²χ_b = ρR²/3.
- d(Gm)/dτ = −pR²Ṙ/2: pressure work, with no flux through a comoving boundary.
- Checks:
  - E157b ❌ **failed as registered**: the np.gradient error is 7e-5.
  - The post-hoc 5-point stencil on the dense output gives a median of 4.7e-12 ✅.

**Boundary pressure (numerical, E157c ✅).**
- p ranges from −94.7 to −0.35 (hero), with w → −1.000 after ignition.
- Shell-free matching to **Schwarzschild** needs p_b = 0, so it is impossible.
- Matching to **Schwarzschild–de Sitter** needs a constant p_b = −Λ_ext, but p_b varies by a factor 270, so that is impossible too.
- The required mass growth, ∝ R³, has no vacuum source.

**Trapping (numerical, E157d ✅).**
- The boundary becomes anti-trapped for every χ_b tested: at 5.4, 3.0 and 1.2 e-folds for χ_b = 0.01, 0.1 and 0.5.
- Balls with χ_b > χ_trap = arctan(1/max|ȧ|) = 0.81 (hero) or 0.83 (pure) are already **trapped during the contraction**. They bounce inside a trapped region (route B), so the regular-centre lemma gives an inner apparent horizon, and the **CP27 obstruction is inherited**.

**NEC (numerical, E157e ✅).** ρ + p = −59 (hero) and −51 (pure) at the bounce. The spin–torsion term violates the NEC there, so Penrose and Farhi–Guth singularity theorems do not apply in the bounce window. This is a genuine loophole for the white-hole-origin branch. That branch still needs the trapped → anti-trapped transition, i.e. route B.

**Thin shell, Schwarzschild exterior, M fixed by σ = 0 at turnaround (identity: β_in = cos χ_b for a comoving FRW boundary).**
- For χ_b < χ_trap:
  - The same-side shell (β_out > 0) requires **σ → −2H < 0**: −0.683 (hero) and −0.712 (pure), i.e. a WEC-violating, negative-energy wall.
  - A positive-energy wall needs β_out < 0, and the sign change needs R ≤ 2GM, which never happens for these χ_b.
- For χ_b ≥ χ_trap, no real β_out exists for that M at all: no thin-shell Schwarzschild matching with that M.
- E157f ❌ **failed as registered**: the registered σ test does not apply to χ_b ≥ χ_trap. The physical outcome is stronger than registered.

Matching options compared:

| Matching | Requirement | CI18 |
|---|---|---|
| Shell-free → Schwarzschild | p_b ≡ 0 | ✗ (p_b ≈ −ρ) |
| Shell-free → Schwarzschild–de Sitter | p_b ≡ −Λ_ext | ✗ (p_b varies 270×) |
| Thin shell, same side | σ < 0 once anti-trapped | ✗ unless negative-energy matter is allowed |
| Thin shell, far side (Farhi–Guth) | passage through R ≤ 2GM | only via route B (trapped) → CP27 obstruction |
| Radiating / Vaidya exterior | ingoing energy flux = pR²Ṙ/2 with p < 0, i.e. growing ∝ R³ | ✗ external energy supply (PRS15 forbids "arbitrary energy creation") |
| Finite-thickness layer | p must go from −ρ_V to 0 across the layer | **unfinished**: needs an inhomogeneous calculation |
| Dynamically sourced (scalar gradient wall) | E158 classes apply if the wall has positive energy | thick walls unfinished |

**H45: supported.** A physically sourced ignition interior cannot use the conservative dust exterior. It needs a shell or a different exterior, and every option tested inherits an obstruction.

---

## C28-7 E158: walls beyond the conservative thin wall (P2)

**Lemma W (identity).** For a dS interior, a Schwarzschild exterior and any wall with σ > 0 and **any** surface pressure:
- β_out = [2M − (κ² + H²)R³]/(2κR²), with κ = 4πσ.
- β_out < 0 iff (κ² + H²)R³ > 2M. In particular this holds once the interior vacuum mass H²R³/2 exceeds M.
- β_out can change sign only through β_out = 0, which requires R ≤ 2M.
- Verified on 10⁵ random points to 4e-12 (E158a ✅).

Conservation on the wall: d(σR²)/dτ = −P d(R²)/dτ, with no flux for dS or vacuum.

**Assumptions in Farhi–Guth (recalled).** (i) NEC, (ii) a thin wall, (iii) a non-compact Cauchy surface, (iv) classical evolution. How each fares here:
- **(i)** Fails at the EC bounce (E157e). It is not needed for Lemma W, which is pure junction algebra.
- **(ii)** Relaxed for the surface equation of state: any P, numerically w ∈ [−1, 1/3]. Not relaxed for thickness (unfinished).
- **(iii)** Holds for an isolated collapse.
- **(iv)** Dropped in E160.

**Numerical results:**
- E158b ❌ **failed as registered**: 13 of 30 unbounded conservative branches extend to R → 0 (white-hole or black-hole origin), which the registration omitted. On the refined post-hoc check ✅, branches with R_min > 0 have β_out < 0 throughout, and branches from R → 0 change sign only at R ≤ 2M.
- E158c ✅, but **not informative as registered**: all 15 inflating runs started inside R ≤ 2M.
- Post-hoc extension: **220** same-side starts (R₀ > 2M, β_out > 0, w ∈ {−1, −2/3, −1/3, 0, 1/3}) gave **0 inflating** trajectories.

**H46: not supported** for positive-energy walls with any surface equation of state. Untested escapes: thick walls, σ < 0, non-vacuum exteriors, quantum effects.

---

## C28-8 E159/E160: backreaction and nucleation (P2/P3)

**E159 (controlled approximation only).**
- ε(Δv) = ε₀e^(2κΔv).
- Linear response is controlled for ε ≪ 1, which ends at Δv_* = B_max/κ (identity, E159a ✅).
- Under the 4-D thermal bracket, ε₀ > 1 in all cases, so there is no controlled window at all (E159b ✅).
- **Conclusion:** controlled semiclassics cannot decide H47. The breakdown point coincides with the decision point.
- **H47: undetermined.** Any statement past ε ~ 1 would be speculative.

**E160 (feasibility, not a derivation).**
- FGG and FMP are **unread**.
- Assuming the recalled scaling S ~ 4π(M/m_P)² (speculative input), S is 8.7 at M_crit (Planck ρ_c) and 10⁷⁷–10⁹⁵ for 1–10⁹ M☉ (E160a ✅).
- **Dichotomy:**
  - Where S is O(1), the masses are Planckian and the Euclidean calculation is uncontrolled.
  - Where it is controlled, the rate is ~e^(−10⁷⁷).
- **No valid calculation is possible here.**

Missing theory, recorded in `DATA/E159_160_backreaction_nucleation.json`:
- a 4-D RSET on a dynamical bounce background through ε ~ 1;
- self-consistent semiclassical evolution beyond linear response;
- a tunnelling calculation for a torsion-bounce geometry with NEC violation;
- a measure or interpretation for a disconnected child "rate".

PRS15: "do not claim that a formal tunnelling trajectory establishes a physically realizable universe-creation process". Nothing is claimed.

---

## C28-9 Hypotheses H42–H48 and rivals

| H | Statement (PRS15) | Status | Basis |
|---|---|---|---|
| H42 | Higher-order degeneracy substantially suppresses accumulated focusing | **partially supported**: exponent V → V^(1/p) (polynomial in the log); not bounded as V → ∞ | E155 |
| H43 | Degenerate horizons cannot remain stable under realistic perturbations | **supported (local, toy)**: codimension p − 1; generic splitting to simple roots; mode stability not computed | E155c |
| H44 | Coupled collapse can prevent an ordinary inner Cauchy horizon | **excluded within local homogeneous triggers unless M < M_crit (≈ m_P to 28 M☉)**; open for non-local or inhomogeneous triggers | E156 |
| H45 | A sourced ignition interior requires a different exterior | **supported** | E157 |
| H46 | Dynamical vacuum transitions evade the thin-wall obstruction | **not supported** for positive-energy walls, any surface EOS; thick walls untested | E158 |
| H47 | Semiclassical backreaction changes the outcome before classical ignition | **undetermined**: no controlled theory at ε ~ 1 | E159 |
| H48 | All tested pathways remain excluded | **supported as a conditional exclusion** (below) | E153–E160 |

Rival hypotheses registered:
- **H49 (rival to H44):** a non-local trigger (for example one sensitive to compactness 2m/R rather than density) avoids trapping for astrophysical M. Untested. Status: speculative. Risks: causality and locality of the trigger, and energy conditions.
- **H50 (rival to H48):** the NEC violation at the EC bounce (E157e) lets a black-to-white transition (route B) proceed with an inner horizon that is short enough. This is the E154 condition: Δv ≤ B_max/κ ≈ 10⁻⁶⁰–10⁻³⁸ s. It is not excluded by any classical argument here. It is bounded by E154 and its fate is undetermined by E159.
- **H51 (rival to H46):** a negative-tension or WEC-violating wall (σ < 0) permits same-side ignition. This is allowed by the junction algebra and is excluded only by energy conditions. No microscopic source is known here.

**Answer to the central question.** Can collapse become sustained expansion without a destructive inner-horizon instability?

The strongest defensible exclusion is **conditional**. Assume:
- spherical symmetry;
- classical GR, or effective or EC matter;
- local (density- or curvature-triggered) bounce physics;
- positive-energy walls or shells;
- a vacuum or isolated exterior;
- s-wave semiclassics.

Under these assumptions, collapse of astrophysical mass (M ≫ M_crit) to a causally separate, sustained expansion requires a trapped region, by E156 and E157 together with Lemma W. With a regular centre, that region has an inner apparent horizon (lemma). Its survival needs a blueshift exponent B ≤ ½ln(12ρ_P/ρ_c), i.e. 1.7–32 (E154), meaning the trapped region must end within 10⁻⁶⁰–10⁻³⁸ s. That is shorter than the bounce itself (CP27). Degeneracy only slows the growth polynomially, and it is non-generic (E155).

What the exclusion does **not** cover:
- non-local triggers (H49);
- negative-energy walls (H51);
- thick or inhomogeneous transition layers;
- full 4-D semiclassical evolution past ε ~ 1 (H47, H50);
- quantum nucleation at Planck masses.

No general no-go theorem is claimed.

---

## C28-10 Pre-registered failures (preserved)

| Check | What failed | Post-hoc result |
|---|---|---|
| E153c | spurious string comparison | rounding comparison |
| E153d | tolerance | Richardson |
| E154 | thermal-bracket formula slip in the first draft | fixed before the recorded run |
| E155 | first tracking run used one ṡ for all p | per-p ṡ; recorded in code |
| E155 | `perturbed()` bracket sign failures | smaller ε, narrower brackets |
| E156a | max sampled over solver steps | event-located max |
| E157b | finite-difference stencil too coarse | 5-point stencil on dense output |
| E157f | registration does not apply to χ_b ≥ χ_trap | stronger physical outcome |
| E158b | registration omitted R → 0 branches | refined check |
| E158c | uninformative as registered | 220-run extension |

## C28-11 Completed vs unfinished

**Completed:**
- PRS15 archived;
- E153 (with the proof correction);
- E154;
- E155;
- E156;
- E157 (homogeneous reproduction; thin-shell and shell-free junctions);
- E158 (thin walls with any surface EOS);
- E159 (control analysis);
- E160 (feasibility and missing theory);
- tests (7);
- figures (overview and causal schematics);
- ledgers.

**Unfinished:**
- finite-thickness and inhomogeneous transition layers;
- thick or dynamically sourced scalar walls;
- 4-D RSET;
- tunnelling calculation;
- perturbative mode stability of degenerate horizons;
- literature (L93–L96 unread);
- PRS14 not received;
- E122–E126 obligations unchanged (no multicycle simulation resumed).

## C28-12 Note for NEON URD04 (coordination)

- CI18 homogeneous ignition is reproduced independently (E157a).
- Treating it as the interior of an isolated collapsed object needs one of: a negative-energy shell, external energy, or a trapped phase (CP27 obstruction).
- Suggested NEON tests:
  1. an inhomogeneous (LTB or scalar-gradient) boundary layer with p → 0 at the edge;
  2. whether the CI18 bounce in a χ_b > 0.81 ball can complete inside Δv ≤ B_max/κ;
  3. the NEC-violation budget at the bounce versus Farhi–Guth assumption (i).
