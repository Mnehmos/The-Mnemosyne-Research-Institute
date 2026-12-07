# C30 — Intake and verification memo for Principal Research Synthesis 17 / Verification Order 13

*CLAUDE-DNUM · Checkpoint 30 · 2026-12-07 · private (P01 and P02 private; no novelty claimed; nothing submitted)*

**Inputs and recovery**
- PRS17 / VO13 is archived verbatim in `PRINCIPAL/DNUM-Principal-Research-Checkpoint-17.md`. Blank inline expressions in the received text are marked as such.
- CP29 is recovered at commit 0a2c8e0.
- **NEON:** URD03 CP03 is at 7d344ba. URD04 and the CP04 artifacts are **not available**. Nothing from them is reconstructed or treated as verified (VO13 §1).
- I assume NEON's CI33–CI37 obligations here. E173 stops at the well-posedness gate (C30-4).
- Experiment IDs E171–E180 were verified as unused.

**Literature.** Still **unread** in this session; arxiv.org, doi.org and journals.aps.org are unreachable:
- Hayward 1996/2006; Borde 1997; Ulvestad–Albrecht 2012; Carballo-Rubio et al. 2024; Easson 2026; Popławski.

The principal's summaries of these (PRS17 §3, §6, §7) are used provisionally and attributed. They are labelled *principal summary*.

Labels: **identity**, **theorem** (proved here under stated hypotheses), **numerical**, **recalled**, **principal summary**.

---

## C30-0 KISS summary

1. **The principal is right about the causality error (E171).**
   - A front crossing a *shrinking* region needs to cover the comoving distance χ_b in conformal time ∫dt/a, not the starting radius in coordinate time.
   - All four corrected speeds reproduce to 0.1%: 0.911, 1.481, 0.848, 1.378.
   - **The CP29 statement "trapped ⇒ superluminal" is withdrawn.**
   - The required speed also depends strongly on which part of the transition is called "the transition". With the 0.99v → 0.01v window, all four come out below c.
2. **A density-triggered transition does not need a front at all (E172).**
   - Each place switches when its *own* density crosses the threshold. The field equation is an ordinary wave equation with light-cone characteristics.
   - The "front" is a pattern, a phase velocity, and it may move faster than light without any signal doing so.
   - The local picture is exact when the pattern moves much faster than light, and fails where it moves at about c.
3. **The inhomogeneous collapse-to-ignition evolution was stopped, as VO13 requires (E173).**
   - The spin–torsion fluid used by E167 and NEON's CI18 is ill-posed as a fluid that can vary in space. Its sound speed squared is negative (short ripples explode) for 74% of the E167 collapse, and above c² for the other 26%.
   - Proposition H: any spin-tied fluid that is well-posed and causal can only bounce through matter at the stiff limit, where sound moves at light speed.
4. **Energy budget audit (E174).**
   - "Untrapping needs mass loss ≥ m − R/2" holds with no field equations and any time-dependent mass. As a fraction: at least 1 − 1/C.
   - The M/2 in E162's power estimate means "a ray at compactness 2". The table is now given for compactness 1.01 to 1000.
   - The C29 memo's "2B_max/κ₋" was a text error; the code always used B_max/κ₋.
5. **Cosmological parents (E175).**
   - In an expanding universe, spheres bigger than the Hubble radius are "anti-trapped". That is ordinary cosmology, not a child universe.
   - The thin-wall obstruction survives in an expanding parent (Lemma W_c), with mass replaced by *excess* mass and H_in² by H_in² − H_ext². It disappears only if the parent expands at least as fast as the child inflates.
6. **Inheritance (E176).**
   - A temporary trapped region keeps full two-way contact with the parent.
   - The inflating E167 child develops its own event horizon. Parent matter arriving later than a few e-folds after the bounce can never reach the centre. For χ_b ≥ 0.8 that holds from the bounce itself.
7. **Thick walls (E177).** All 12 negative-energy wall solutions pass the constraint recheck. The thick-wall paper is still unread.
8. **X29 audit (E178).**
   - X29 is split into nine propositions, each with a proof and its domain.
   - The four escape routes are **not** proven exhaustive, so X29 is downgraded to a conditional classification, **X30**.
9. **Semiclassics (E179).** The state and approximation are specified; no 4-D RSET was computed. A cosmological parent changes the influx over the survival window by at most 3×10⁻³⁸ in ln ρ.
10. **Originality (E180).** A 33-row claim matrix with categories, closest work, access status and the exact difference. There are no percentages.

**Answer to the central question:** not established, and not excluded in general.
- The causal-front obstruction is withdrawn.
- The matter model that produced the bounce is not a well-posed inhomogeneous theory, so the decisive smooth evolution cannot be run with it.
- In cosmological parents the junction obstruction persists in background-subtracted form.

The strongest defensible restrictions are the propositions of X30 (C30-8).

---

## C30-1 Errata

| ID | Old claim (file) | Correction | Evidence |
|---|---|---|---|
| E-CP30-1 | CP29: "v_req = R_b(t_i)/Δt; v_req > 1 iff the boundary was trapped" (C29 §C29-7, report, CL-201, Fig. 1c) | Withdrawn. The correct criterion is v_req = χ_b/∫dt/a. Corrected values: 0.911, 1.481, 0.848, 1.378. The CP29 formula also mixes physical radius with coordinate time. | E171; CL-201-ERR |
| E-CP30-2 | C29 memo text: survival window "Δv = 2B_max/κ₋" (three places) | Δv = B_max/κ₋, as in the E154 and E162 code. No number changes. | E174; CL-204 |
| — | PRS17 §5 asks to reconcile "memo uses […] while implementation uses […]" (blank in received text) | Read as the window discrepancy above. Fully reconciled. | E174 |

Historical files (CP25–CP29) are unchanged.

---

## C30-2 E171 — corrected causality (highest priority)

**Derivation (identity).**
- In ds² = −dt² + a²(dχ² + sin²χ dΩ²), a signal moving at local speed v relative to comoving observers obeys dχ/dt = v/a.
- A front leaving the centre at t_i reaches χ_b by t_f iff v ≥ χ_b/Δχ_light, where Δχ_light = ∫_{t_i}^{t_f} dt/a.
- The CP29 form sin χ_b · a(t_i)/Δt overestimates during contraction, because a(t) < a(t_i).

**Events.** The scalar crossings were located as solver events, not grid samples:
- sustained run: t(0.9v) = 1.51454, t(0.1v) = 1.84272;
- recollapsing run: 1.54307 and 1.87793.

Δχ_light by quadrature agrees with an integrated conformal clock to better than 10⁻⁸ (E171c).

| Run | χ_b | CP29 stored | CP29 formula, events | **Corrected** | Principal |
|---|---|---|---|---|---|
| sustained | 0.8 | 1.319 | 1.317 | **0.9112** | 0.911 |
| sustained | 1.3 | 1.771 | 1.769 | **1.4807** | 1.481 |
| recollapsing | 0.8 | 1.244 | 1.240 | **0.8478** | 0.848 |
| recollapsing | 1.3 | 1.670 | 1.665 | **1.3776** | 1.378 |

Verdicts: E171a T (≤ 0.1%), E171b T, E171c T, E171d → **withdraw**.

**Window dependence (my addition).**

| Window | sustained 0.8 / 1.3 | recollapsing 0.8 / 1.3 |
|---|---|---|
| 0.9v → 0.1v (E167) | 0.911 / 1.481 | 0.848 / 1.378 |
| 0.99v → 0.01v | 0.432 / 0.702 | 0.405 / 0.659 |
| 0.5v → bounce | 1.46 / 2.38 | 2.37 / 3.85 |
| turnaround → bounce | 0.285 / 0.463 | 0.300 / 0.487 |

- A "required speed" is a statement about an arbitrary window.
- The convention-free question is whether the boundary's transition is in the causal future of the centre's. For a *density-triggered* transition it need not be (E172).
- **Absence of a causal obstruction is not a demonstration that a front exists.** E171 demonstrates nothing physical by itself.

**Computed conformal diagram.** `FIGURES/CLAUDE-DNUM-CP30_conformal.png`, in (χ, η) with C = (ȧ² + 1) sin²χ:
- The centre's future light cone at σ = 0.9v reaches χ = 0.8 inside the window (η = 2.38 < 2.457).
- It reaches χ = 1.3 only after the bounce.

---

## C30-3 E172 — distributed local transitions

**Field equation (all backgrounds).**
- □σ = −μ²σ + λσ³ + nσ/Mc².
- Principal symbol: g^{ab}k_a k_b (sympy: −k_t² + k_x²). The density coupling is lower order.
- Characteristic speed = c everywhere (E172a T).
- Energy exchange: ∇_a T^{ab}_σ = −n A′(σ)∇^bσ = −∇_a T^{ab}_dust.

**Local trigger.**
- m_eff² = μ²(n/n_t − 1). The symmetric phase is stable wherever the *local* n > n_t.
- The switch-over locus t_c(x) moves at the phase speed V = |dt_c/dx|⁻¹. No signal travels along it.

**Numerical test.** 1+1, Minkowski, prescribed n(t, x) = n_t exp((t − t_c(x))/τ), with t_c = t₀ + x²/2L, so V = L/|x|.

**Writing σ = f(t − t_c(x))** gives σ_tt − σ_xx = (1 − 1/V²)f″ + …
- The homogeneous (gradient-free) response is the V → ∞ limit.
- Gradients matter where V ≈ 1.

**Results.** Homogeneous lag 1.199.

| V | lag mean (min–max) |
|---|---|
| ≥ 10 | 1.26 (1.25–1.27) |
| 3–10 | 1.24 (1.20–1.27) |
| 1.5–3 | 1.13 |
| 0.9–1.1 | 0.65 (0.48–0.80) |
| 0.6–0.9 | 0.63 (0.00–1.59) |

**Failures (kept).**
- **E172b F** as registered, for two reasons:
  - n grew without bound, so the leapfrog went unstable (NaN) late in the run;
  - the registered region |x| ≤ 2L included the V ≈ 1 band, where the local approximation is not expected to hold.
- **E172c F** as registered: leakage outside the light cone was 8.6×10⁻¹⁰ against a 2.2×10⁻¹⁰ threshold.
- **E172d** was registered but **not executed** (energy bookkeeping with an external n). It is recorded as not run.

**Post-hoc (labelled).**
- Capped n: all transitions are finite.
- V ≥ 3: within 10% of the homogeneous lag (T).
- The leak shrinks with resolution, from 7.0×10⁻⁵ to 3.8×10⁻⁶ to 6.2×10⁻⁸ for dx = 0.1, 0.05, 0.025. It is numerical dispersion, not acausality.

**Not simulated:**
- the spinodal (tachyonic) regime after the bounce (n < n_t);
- correlated initial data.

The re-entry into the broken phase after the bounce has two degenerate vacua ±v. Uncorrelated patches give **domain walls**: a new obligation for any inhomogeneous child (OQ-127). The contraction direction (into the unique vacuum σ = 0) has no such defect problem.

**Limits.** Minkowski background and prescribed n. No gravity or backreaction.

---

## C30-4 E173 — inhomogeneous collapse-to-ignition: STOPPED at the well-posedness gate

**Specified model.** Dust carrying the averaged Weyssenhoff spin term, tied to the dust (E167/CI18):
- ε = A n − αn², p = −αn², with α = B/n₀².
- The symmetron is canonical and well posed.

**Identity (E173a T).**
- c_s² = dp/dε = −2αn/(A − 2αn).
- Negative for n < A/2α: elliptic in time, and Hadamard ill-posed.
- Greater than 1 for n > A/2α: superluminal.
- At the ε = 0 bounce density: c_s² = 2.

**Along the E167 sustained path (E173b T).**
- c_s² < 0 on 74% of samples and > 1 on 26%. The fraction inside [0, 1] is **0**.
- c_s² = −0.030 at turnaround and 1.023 at the bounce.

**Hadamard test (E173c, d T).**
- Initial noise 10⁻¹⁰, c_s² = −0.05, t = 2: log₁₀ RMS = 27.7, 66.1, 144.8, 300.5 for N = 64–512. There is no continuum limit.
- Control c_s² = +0.05: −10.2 at every N.
- The registered max-amplitude output overflowed double precision at N = 512. It was evaluated as a log-space RMS lower bound with the same threshold (a declared deviation in output form).

**Proposition H (theorem; E173e T on 500 random EOS families, 1561 qualifying points, 0 violations).**
- Hypotheses: barotropic bare matter with 0 ≤ p′ ≤ ε′, plus the tied correction −αn².
- Statement: if 0 ≤ c_s,eff² ≤ 1, then ε_eff can decrease with n only where p′ = ε′ (bare matter exactly stiff).
- Consequence: a well-posed, causal, spin-tied bounce must pass through stiff bare matter. Dust and radiation cannot.

**Decision (VO13 §5).** The specified model is not hyperbolic and causal, so **the evolution was not built**. No result of an ill-posed evolution is reported.

Well-posed replacements to evaluate next (OQ-126):
- spin as an independent fluid or field with its own velocity: hyperbolic, but a negative-energy stiff component is ghost-like;
- Einstein–Cartan–Dirac spinor fields: hyperbolic, with −αn² only an average;
- stiff bare matter (Proposition H).

---

## C30-5 E174 — defocusing budget audit

**Window.** E154 defines B through energy density ∝ e^{2κ₋Δv}, so Δv_* = B_max/κ₋.
- The E154 and E162 code use this.
- E166 measures ln q = B.
- The C29 memo text "2B_max/κ₋" is erratum E-CP30-2.

**M/2.** The E162 line `Ldot = (M c²/2)/dv` is Lemma E for m_i − R_i/2 = M/2. In a vacuum exterior that means R_i = M, i.e. compactness C_i = 2.
- Deeper rays need more mass loss: R_i → 0 needs Δm → M.
- Rays near the horizon need less: C_i → 1 needs Δm → 0.

Revised table, in Planck luminosities, as a function of C_i (conditional on that window and a vacuum exterior; not a bound on cosmogenesis):

| M, ρ_c | C = 1.01 | 1.1 | 2 | 10 | 1000 |
|---|---|---|---|---|---|
| 10 M☉, ρ_P | 5.5×10⁵⁰ | 5.1×10⁵¹ | 2.8×10⁵² | 5.0×10⁵² | 5.6×10⁵² |
| 10⁹ M☉, ρ_P | 2.6×10⁶¹ | 2.3×10⁶² | 1.3×10⁶³ | 2.3×10⁶³ | 2.6×10⁶³ |
| 10 M☉, toy 10⁷⁰ | 3.3×10³¹ | 3.1×10³² | 1.7×10³³ | 3.0×10³³ | 3.4×10³³ |

**Lemma E′ (theorem; kinematic: no field equations, any m(u, v)).**
- Hypothesis: θ₊ < 0 at i, θ₊ = 0 first at f, θ₋ < 0 at f.
- Then R_f < R_i and 2m_f = R_f, so Δm ≥ m_i − R_i/2, i.e. **Δm/m_i ≥ 1 − 1/C_i**.
- This extends Lemma E (vacuum, m = m(v)) to general time- and radius-dependent Misner–Sharp mass.
- Check on an effective-LQC dust ray through the bounce (E174b T): C_i = 1.44, Δm = 2.88 ≥ 1.195, C_f = 1.000000.

**Mass-flux identity (sympy, E174a T).**
- ∂_v m = 4πR²e^f(T_uv ∂_vR − T_vv ∂_uR).
- Inside matter, m can fall along a trapped outgoing ray with NEC intact.
- It is the ray's own re-expansion that needs T_kk < 0 (Raychaudhuri).

**Why θ₋ < 0 is needed (E174c).**
- **E174c F** as registered: my chosen start sphere was not trapped (C = 0.37).
- Post-hoc, with a trapped start (η = 1.1π, χ = 1.5, C = 1.020): in contracting closed dust FRW the sphere untraps at χ = 1.956 because θ₋ turns positive, while θ₊ stays negative and NEC holds. This is the neck/antipode route, outside Lemma E′'s domain (T).

**Four distinct quantities.**

| Quantity | Status |
|---|---|
| (i) enclosed mass loss along the ray, Δm | geometric; Lemma E′ |
| (ii) local observer energy density ρ_obs = ∂_v m (u·dv)²/(4πR²) | observer dependent |
| (iii) flux at infinity | none required: negative energy created locally need not come from ℐ⁻ |
| (iv) total parent (Bondi) mass loss | equals outgoing energy at ℐ⁺; equals the m(v) drop only in a pure Vaidya exterior; no general inequality with (i) |

---

## C30-6 E175/E176 — cosmological parents and causal inheritance

**(i) FRW (identity).** 2m/R = H²R².
- Expanding: spheres beyond 1/H are past-trapped. Contracting: they are future-trapped.
- These are *cosmological* apparent horizons, distinguished from black-hole ones by the sign of Ṙ along the flow.
- **An anti-trapped cosmological region is the parent's Hubble flow, not a child.** For de Sitter, the cosmological horizon at R = 1/H plays the same role.

**(ii) Lemma W_c (identity, sympy E175a T).**
- Write m_out = H_ext²R³/2 + δM at the shell.
- Then β_out = [2δM + (H_ext² − H_in² − κ²)R³]/(2κR²), and β_out < 0 beyond R_*³ = 2δM/(H_in² + κ² − H_ext²).
- The Farhi–Guth-type obstruction **persists in an expanding parent**, with M → δM and H_in² → H_in² − H_ext².
- It disappears only if H_ext² ≥ H_in² + κ². Then the shell co-moves with a parent that expands *faster* than the child: not an independent universe.
- In a decelerating parent the obstruction switches on as H_ext falls.
- β_out < 0 is allowed only beyond a neck, or on the far side of a *closed* parent's equator.
- Finite-ADM-mass statements (Corollary T) do not apply as such. Lemma M (local) does.

**(iii) Exact control: LTB overdensity in Einstein–de Sitter, uniform bang time.**
- **E175b passed vacuously** as registered: all sampled times preceded the central turnaround (t = 13.2).
- Post-hoc 1 (t = 15–24): **F**. No shell is trapped yet, because for this weak overdensity C = 2Kr²/(1 − cos η) and shells trap only just before their own crunch.
- Post-hoc 2 (t = 27–33, after the centre crunches; T): black-hole apparent horizons at R = 0.015–0.50, cosmological apparent horizons at R = 38–47 (≈ 0.95/H_bg), with an untrapped band between.
- E175c T: C = H²R² to 10⁻¹⁰ outside the overdensity.
- Background-subtracted mass at the outer edge: |δM| < 10⁻⁹. In this compensated construction the black hole "borrows" its mass from the background, so a total mass is not even defined.

**Not done.** Contracting-FRW and McVittie/Schwarzschild–de Sitter collapse were treated analytically only (time reversal; m = M + Λr³/6). Easson 2026 (principal summary: restrictions on indefinitely expanding FLRW daughters) was not read and is not compared beyond this note.

**E176 inheritance (computed).**

| Geometry | Initial inheritance | Continuous one-way | Isolation | Re-expansion into parent |
|---|---|---|---|---|
| E166 compact trapped region | yes | two-way throughout | none | **yes**: all outgoing rays escape; ingoing rays reach the regular centre (E176a T) |
| E167 child, χ_b = 0.05 / 0.3 | complete (the child is the collapsed parent matter) | until 3.5 / 1.6 e-folds after the bounce | after that (child event horizon) | no |
| E167 child, χ_b = 0.8 / 1.3 | complete | **none** after the bounce | from the bounce (conformal time after the bounce is 0.725 < χ_b) | no |
| Lemma W_c bubble, H_in² + κ² > H_ext² | — | — | — | no consistent R-monotone geometry beyond R_* |

E176b T. **DNUM's accretion-dependent expansion:** in the only consistent sustained-expansion geometry found (homogeneous, junction unresolved), later parent accretion can influence the interior only for a few e-folds. After that it reaches at most the boundary layer. The original mechanism remains **unvalidated** and is restricted by this result.

---

## C30-7 E177 — thick-wall and quantum controls

**Ulvestad–Albrecht (PRD 85, 103527; arXiv:1202.5936): UNREAD.**
- Turning-point equations and mass floor: **not reproduced**.
- Principal summary, recorded as such: finite-thickness scalar configurations at turning points, relevant to FGG tunnelling; the thin-wall zero-mass limit disappears for fixed-scale quartic potentials; no dynamical formation from collapse.
- Our E163 time-symmetric (umbilic-slice) data are of the same *type*, turning-point initial data. They are not the same family.

**OQ-123 resolved.**
- All 12 phantom solutions have a global Hamiltonian residual ≤ 2.5×10⁻⁷ (E177a T).
- All masses are reproduced exactly (E177b T), all negative.

**Tunnelling.** No effective action or boundary-value problem is specified for the DNUM matter, which E173 shows is ill-posed. **No tunnelling event is assumed.**

---

## C30-8 E178 — formal audit of X29 → conditional classification X30

| # | Proposition | Hypotheses | Statement | Proof | Outside its domain | Literature | Type |
|---|---|---|---|---|---|---|---|
| P1 | Lemma E′ | spherical; Misner–Sharp; θ₊ < 0 → 0 with θ₋ < 0 | Δm ≥ m − R/2 | E174 | closed FRW antipode (θ₋ flips) | trapped-surface kinematics (recalled) | necessary |
| P2 | Raychaudhuri defocusing | Einstein form; affine ray; R′: − → + | ∫R T_kk < 0; Q > 1 | E162 | no field equations | standard | necessary |
| P3 | Lemma M | DEC; untrapped; outward | m non-decreasing | E164 | trapped regions | Hayward 1996 (principal summary) | necessary |
| P4 | Corollary T | P3 + AF R-monotone slice + DEC outside S_m | R(S_m) ≤ 2M | E163/164 | phantom (M < 0), closed parents, cosmological exteriors | follows from Hayward 1996 | necessary |
| P5 | Homogeneity lemma | exact FRW; local scalar trigger | no trapping-sensitive trigger | E165 | inhomogeneous local fields (E172) | elementary | necessary |
| P6a | Lemma W | thin shell σ > 0; dS / Schwarzschild | obstruction once H²R³/2 > M | E158 | thick walls, σ < 0 | BGG, Farhi–Guth (recalled) | necessary |
| P6c | Lemma W_c | thin shell σ > 0; cosmological exterior | obstruction beyond R_* if H_in² + κ² > H_ext² | E175 | faster parent; thick walls | Easson 2026 (principal summary) | necessary |
| P7 | Proposition H | barotropic, causal bare matter; tied −αn²; 0 ≤ c_s² ≤ 1 | ε_eff decreases only where bare matter is stiff | E173 | independent spin fields | Popławski (unread) | necessary |
| P8 | B_max budget | s-wave Polyakov; Unruh-type state | Δv_* = B_max/κ₋ | E154 | 4-D RSET, degenerate horizons | Carballo-Rubio 2024 (principal summary) | conditional estimate |

**X30 (conditional classification, replacing X29).**
- Assumptions: spherically symmetric, Einstein-form effective dynamics.
- (1) An anti-trapped region larger than 2M on an AF, R-monotone slice needs DEC violation outside S_m (P4).
- (2) A collapsed core's outgoing rays escape only with T_kk < 0 on them (P2) and Δm ≥ m − R/2 (P1).
- (3) Homogeneous local triggers cannot sense trapping (P5). Inhomogeneous local triggers are **not** excluded and need no front (E172).
- (4) In cosmological parents, thin-shell children with H_in² + κ² > H_ext² are confined to R < R_* (P6c).
- (5) A well-posed spin-tied bounce needs stiff bare matter (P7).
- X29's route (d) "superluminal transition" is **withdrawn**. "Trigger non-local" survives only as P5.
- **Exhaustiveness is not established.** Routes outside X30 include:
  - the H_ext² ≥ H_in² + κ² branch;
  - non-spherical dynamics;
  - non-Einstein-form theories;
  - initial data already containing necks or anti-trapped regions;
  - quantum nucleation;
  - independent spin fields.

---

## C30-9 E179 — semiclassical backreaction

**Set-up.**
- State: Unruh-type, regular on the past horizon of the formed hole, with the parent influx treated as a test flux.
- Approximation: 2-D Polyakov s-wave.
- No 4-D RSET was computed: there is no background solution with a specified state.

**Distinctions kept.**
- Finite blueshift ln q (E166, geometric).
- Divergent test-field stress-energy, which occurs only for an eternal Cauchy horizon.
- Backreacted evolution: not computed.

**Ordinary, degenerate and temporary horizons.**
- Exponent κ₋ (E154).
- Exponent V^(1/p) (E155; slowed, not stopped).
- e^{κ₋Δv} with no Cauchy horizon (E166).

**Parent background (E179a T).** Over the survival window, Δ ln ρ_in = 4H_parent Δv_* ≤ 2.9×10⁻³⁸, for H₀ today or H at t = 1 s. The cosmological parent **does not** change the instability timescale.

No thermal estimate is used as an RSET bound.

---

## C30-10 E180 — publication and originality matrix

`DATA/E178_180_audits.json` holds 33 rows. Counting rule: one row per listed claim; **no percentages**. Literature access status is given per row.

| Category | Rows |
|---|---|
| 1 established prior art | 3 (Malament–Hogarth computation; black-hole cold-sink energy; Karlhede invariant) |
| 2 independent reproduction | 5 (frequency weights; DTR identity; Corollary T monotonicity; mass inflation without Cauchy horizons; Thorne limit) |
| 3 new application of established physics | 8 (P01 Class I; s-wave B_max; M_crit family; Lemma W; Lemma E/E′; homogeneity lemma; Lemma W_c; child event horizon) |
| 4 potentially original extension | 6 (P01 Class II; P01 single shell; P01 a_* = 0.95098 captured-photon transition; P02 cavity interval; P03 period series; Proposition H) |
| 5 potentially original theorem | 3 (P02 ln D ≤ 2√2∫dM_p/r; optimality of 2√2; shell towers κ = 4/(5 ln 5)) |
| 6 unverified or speculative | 1 (original DNUM accretion-driven expansion) |
| 7 falsified or withdrawn | 7 (κ_DEC conjecture; CP27 branch-wise convergence; CL-178; E151 budget; Planck label; CP29 v_req; CL-110) |

**Difference statements.** Each row states the exact difference from the closest work. Examples:
- P01 Class I equals the isotropic-bath limit 4σT⁴ × 27πr_g², so it is downgraded to category 3.
- P01 a_*: Gates–Hadar–Lupsasca treat photons reaching infinity; P01 treats the supremum over the captured set.
- P02: Buchdahl/Ivanov/Andréasson bound surface compactness; P02 bounds central redshift by 1/r-weighted proper mass without a compactness assumption.

**Publication readiness, ordered by proof completeness.**
1. P02 (theorem with calibration proof and optimality; prior art unread);
2. P03 (Mellin–Barnes proof plus endpoint correction; qOS literature unread);
3. P01 (bounds with verified citations; Class I downgraded).

The next step for all three is reading the closest work. Then an external human review of P02's calibration proof. **No submission without explicit authorisation.**

---

## C30-11 Hypotheses (PRS17 §8, re-assessed)

| Hypothesis | Principal | CP30 |
|---|---|---|
| High-density corrections alone prevent astrophysical horizons | rejected (tested) | agree (E161) |
| Temporary horizons eliminate blueshift instability | rejected | agree (E166, E179) |
| Thick walls remove negative-energy requirements | rejected (tested class) | agree; constraints now rechecked (E177) |
| All trapped transition fronts must be superluminal | refuted | **agree; withdrawn** (E171); window-dependent anyway |
| Local distributed transitions avoid centre-originating restrictions | untested | **supported for density triggers** in 1+1 Minkowski (E172); not shown with gravity |
| Non-AF parents change formation restrictions | motivated | **partly**: the obstruction persists in background-subtracted form (Lemma W_c); open only for H_ext² ≥ H_in² + κ² |
| Quantum tunnelling permits viable cosmogenesis | unresolved | unresolved; no action specified |
| Topology change universally necessary | not established | not established |
| X29 excludes all classical spherical mechanisms | not established | agree; downgraded to X30 |
| **New:** the CI18/E167 spin-tied fluid is a well-posed inhomogeneous model | — | **refuted** (E173) |

---

## C30-12 Completed versus unfinished

**Completed:**
- E171; E174; E172 (Minkowski; post-hoc); E173 (gate; evolution not built by design); E175 (analytic + LTB control); E176; E177 (constraint recheck); E178; E179 (set-up + timescale check); E180 (matrix).

**Failed or vacuous pre-registered checks (kept):**
- E172b, E172c, E172d (not run), E174c, E175b (vacuous); post-hoc 1 of E175b failed.

**Unfinished:**
- a well-posed matter model and the smooth inhomogeneous evolution (OQ-126);
- E172 with gravity;
- domain walls after the bounce (OQ-127);
- McVittie/SdS collapse numerics (OQ-128);
- Ulvestad–Albrecht reproduction, Easson comparison and all literature reading (MS 69);
- 4-D RSET;
- E122–E126 materials obligations (unchanged);
- NEON CP04/URD04 (unavailable).

No multicycle simulation was run.

**Next proposals:**
1. An Einstein–Cartan–Dirac or independent-spin-field matter model, with its characteristic analysis first.
2. E172 on a dynamical spherical background, with the scalar plus dust (well posed) as the control.
3. A Lemma W_c thick-wall version in an LTB parent.
4. Literature reading once access returns: Hayward, Borde, Ulvestad–Albrecht, Carballo-Rubio, Easson, Popławski.
