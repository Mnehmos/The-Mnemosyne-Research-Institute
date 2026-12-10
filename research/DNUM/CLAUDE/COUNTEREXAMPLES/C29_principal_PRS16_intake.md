# C29 — Intake and verification memo for Principal Research Synthesis 16 / Verification Order 12

*CLAUDE-DNUM · Checkpoint 29 · 2026-12-07 · private (P01 and P02 private; no novelty claimed; nothing submitted)*

**Inputs and recovery**
- PRS16 / VO12 is archived verbatim in `PRINCIPAL/DNUM-Principal-Research-Checkpoint-16.md`.
- CP28 is recovered at commit 98e7d68.
- NEON URD03 CP03 is recovered at 7d344ba on `neon/dnum-urd03-cp03` (read only).
- **NEON URD04 was not found** on any fetched branch. The coordination points requested by VO12 §14 are therefore recorded as open obligations (C29-11), not done.
- Experiment IDs E161–E170 were verified as unused: the registry ended at E159/E160.

**Literature.** Every primary source named in VO12 is **UNREAD**. DNS resolution failed for arxiv.org, doi.org and journals.aps.org in this session. Unread sources:
- Hayward PRD 53, 1938 (1996);
- Hayward PRL 96, 031103 (2006);
- Borde PRD 55, 7615 (1997);
- "Creating universes with thick walls", PRD 85, 103527 (2012);
- Penrose 1965; Geroch 1967; Gannon 1975; FGG/FMP 1990.

Every statement attributed to these sources is labelled *recalled*. Every result labelled *proved here* or *computed here* was re-derived in this checkpoint.

Labels used below: **identity** (algebra), **theorem** (proved under stated assumptions), **numerical** (computed, with tolerance), **recalled** (unread source), **speculative**.

---

## C29-0 KISS summary

The question: can a physical phase transition turn collapse into a growing universe, without manual tricks and without destroying itself at an inner horizon? Ten checks, in plain words:

1. **Density audit (E161).**
   - The horizon-density formula is right.
   - The "Planck" density used in CP25–CP28 was really the loop-quantum-cosmology value, 0.41 ρ_P (erratum E-CP29-1).
   - A density trigger can only prevent a horizon if the object weighs less than the mass whose horizon density equals the trigger density. For any density near Planck, that is about a Planck mass. Holds for any trigger shape that is exactly GR below threshold (theorem).
2. **Defocusing budget (E162).**
   - Light rays that are already trapped *outside* the dense core can turn around only if the mass inside them drops by at least m − r/2 (Lemma E).
   - Doing that before the inner-horizon blueshift wins needs 10³³–10⁶³ Planck luminosities of negative energy. No known source comes close.
3. **Thick walls (E163/E164).** A thick, smooth layer does not help.
   - With positive energy (DEC), no anti-trapped sphere larger than 2M exists outside (Corollary T).
   - Every phantom (negative-energy) layer we found has **negative total mass**.
   - A thick wall spreads the negative energy out; it does not remove it.
4. **Compactness triggers (E165).**
   - Inside uniform matter, no local physical quantity can "know" whether a sphere is trapped (theorem).
   - In vacuum such a detector exists (Karlhede invariant), but coupling to it needs derivatives of curvature, which threatens well-posedness.
5. **Horizons (E166).** We calculated the causal diagram of a temporary trapped region.
   - Every light ray escapes, so there is no event horizon and no Cauchy horizon.
   - The inner-horizon blueshift still grows like e^(κ₋Δv); the CP28 budget still bites.
6. **Phase-transition engine (E167).**
   - A symmetron + Einstein–Cartan model *can* make a homogeneous patch bounce and inflate for 30 e-folds (1 of 12 runs).
   - Its edge is anti-trapped (an expanding universe seen from outside), so it cannot be glued to an ordinary exterior without the E157/E163 obstruction.
   - Making the transition at the same time across a trapped ball needs a front faster than light.
7. **Literature (E168).** Blocked; nothing reproduced.
8. **Topology (E169).** Recalled theorems plus our lemmas give one conditional statement (C29-9): within classical spherical models with a regular centre, a child universe needs NEC violation *outside* the trapped core of order the total mass, or a neck, or a white-hole region, or topology change or loss of global hyperbolicity.
9. **Map (E170).** None of the 12 pathways passes all 10 criteria. Each row is one model; rows are not combined.

**Answer to the central question:** within the model classes tested, **no**. The strongest defensible result is a **conditional exclusion** (C29-9), not a no-go theorem.

---

## C29-1 Errata and qualification responses (historical files unchanged; their hashes remain valid)

| ID | Item | Old claim (file) | Correction | Evidence |
|---|---|---|---|---|
| E-CP29-1 | Planck label | "ρ_c = 2.11355×10⁹⁶ kg/m³ (Planck density)"; "B_max = 1.69 at Planck density" (CP25–CP28 reports, C28-0 item 2, E154 labels) | 2.11355×10⁹⁶ = **0.410 ρ_P** = ρ_LQC. At ρ_P = c⁵/(ħG²) = 5.156×10⁹⁶: B_max = ½ ln 12 = **1.242**. At ρ_LQC: 1.688. M_crit = 1.16×10⁻⁸ kg (ρ_P), 1.81×10⁻⁸ kg (ρ_LQC); m_P = 2.18×10⁻⁸ kg. | E161d; CL-195-ERR |
| Q-CP29-1 | Apparent ≠ Cauchy horizon | CP27/CP28 wording "inner horizon ⇒ Cauchy-horizon instability" | An inner *apparent* horizon in a compact trapped region is **not** a Cauchy horizon: E166 computes that every outgoing ray escapes. What survives is the **finite-time** blueshift e^(κ₋Δv) (slope 0.8302 vs κ₋ = 0.8304), which E154's budget bounds. | E166; CL-200 |
| Q-CP29-2 | Compactness triggers acausal? | C28 "compactness triggers are non-local" | Not necessarily: local, covariant horizon detectors exist in vacuum (Karlhede, X = (5√3/4)(r/M − 2)). They are impossible **inside homogeneous matter** (theorem), and they need ∇Riemann couplings (well-posedness not established). | E165; CL-199 |
| Q-CP29-3 | Thermal estimate | E159 4-D thermal flux | It remains an estimate, **not** a renormalised stress-energy bound. No RSET bound is claimed anywhere in CP29. | — |

---

## C29-2 E161 — compactness and density audit

**Identities (sympy, E161a T).**
- ρ_H = 3c⁶/(32πG³M²).
- A homogeneous trigger at ρ_t halts the collapse at R_t with R_H/R_t = (ρ_t/ρ_H)^(1/3).

**ρ_H table (E161d T).**

| M | ρ_H (kg/m³) |
|---|---|
| 10 M☉ | 1.84×10¹⁷ |
| 4.3×10⁶ M☉ | 9.96×10⁵ |
| 10⁹ M☉ | 18.4 |
| 10¹¹ M☉ | 1.84×10⁻³ |

**Radius ratio R_H/R_t.**

| | nuclear 2.3×10¹⁷ | ρ_LQC | ρ_P |
|---|---|---|---|
| 10 M☉ | 1.08 | 2.26×10²⁶ | 3.04×10²⁶ |
| 10⁹ M☉ | 2.3×10⁵ | 4.9×10³¹ | 6.5×10³¹ |

Even at nuclear density, a 10 M☉ ball is already inside its horizon when the trigger fires.

**Generalised criterion (theorem within the effective homogeneous model).**
- Model: 2m/R = Ṙ² = (2M/R) F(x), with x = ρ/ρ_c, F(0) = 1, F(1) = 0.
- max 2m/R = 2M^(2/3)(4πρ_c/3)^(1/3) Φ_F, with Φ_F = max x^(1/3)F(x).
- Hence M_crit = (2Φ_F)^(−3/2) √(3/(4πρ_c)).
- Numerical collapse matches this to 2×10⁻¹⁶ for five F (E161b T). A dynamical ODE check for F = 1 − x² agrees to 6×10⁻¹¹.
- Results:

| F | Φ_F | M_crit √ρ_c |
|---|---|---|
| 1 − x | 0.4725 | 0.5319 (= √(8/9π), E156) |
| 1 − x² | 0.6197 | 0.3541 |
| 1 − x⁴ | 0.7454 | 0.2684 |
| (1 − x)eˣ | 0.6614 | 0.3212 |
| smooth step | 0.7237 | 0.2806 |

**Bound.**
- If GR holds exactly below the trigger (F = 1 for x ≤ x_t), then M_crit ≤ M_H(x_t ρ_c) = √(3/(32π x_t ρ_c)).
- In words: **no density trigger of this class can protect anything heavier than the mass whose horizon density equals the trigger density.**
- The general form M_crit ≤ min_x √(3/(32πxρ_c)) F^(−3/2) follows tautologically from Φ ≥ x^(1/3)F.

**Registered failure E161c (F, preserved).**
- I registered a tanh smooth step as "F = 1 below x_t", but it is not exactly 1 there, so the plateau premise failed. The test was mis-specified.
- Post-hoc checks, labelled as such:
  - exact plateau triggers at x_t = 0.1, 0.5, 0.9 satisfy the bound (T);
  - the general bound holds for all five F (T).

**Inhomogeneous collapse.**
- Effective-LTB, with each shell obeying the law with its own **mean enclosed** density and no shell crossing: shell r has max 2m/R = (m(r)/M_crit)^(2/3). Trapping occurs iff M > M_crit, for every profile (identity in that model).
- A **local**-density trigger couples shells through pressure gradients and is **not** covered (OQ-121).

---

## C29-3 E162 — defocusing budget

**Derivation (sympy, E162a T).**
- Double-null metric, affine k = e^f ∂_v: R″ = −(R/2) G_kk = −4πG R T_kk.
- Generalised Vaidya: G_kk = 2 ∂_v m (k^v)²/r².
- So static effective exteriors (DNUM, Hayward, Bardeen, qOS) have T_kk = 0 on radial rays: **they cannot defocus anything** (ρ = −p_r).

**Normalisation-invariant budget.**
- Q = −4π∫R T_kk dλ / |R′_i|.
- An initially converging ray (R′_i < 0) re-expands only if Q > 1 (necessary). Q is invariant under λ → cλ (checked to 0).
- Example: an LQC dust ray through the bounce has R′ −0.180 → +1.031 and Q = 6.72, identity to 1.5×10⁻¹².
- A CI18 ray was not converging initially (R′_i = +0.126), so it is an identity check only (2×10⁻¹⁰), not a defocusing example.

**Lemma E (theorem; spherical symmetry, Einstein form, m = m(v) along the ray).**
- An outgoing ray trapped at (r_i, m_i) untraps only after Δm ≥ m_i − r_i/2.
- 2000 random Vaidya rays: all 241 that untrapped satisfy it (minimum ratio 1.0036).

**Required power.**
- Assumption: the mass drop must occur within the inner-horizon survival window Δv = 2B_max/κ₋ (CP28 budget).
- Results:

| M | ρ_c | required negative-energy power / L_P |
|---|---|---|
| 10 M☉ | 10⁷⁰ (toy) | 1.7×10³³ |
| 10 M☉ | ρ_LQC | 1.1×10⁵² |
| 10 M☉ | ρ_P | 2.8×10⁵² |
| 10⁹ M☉ | ρ_P | 1.3×10⁶³ |

- Hawking-type fluxes are ≈ L_P (m_P/M)²/(15360π) ≈ 2×10⁻⁵ L_P (m_P/M)². The ratio is not close (Figure 1a).

**Sources (necessary versus sufficient).**
- T_kk ≥ 0, so they cannot defocus: vacuum energy, static effective exteriors, canonical scalar fields, NEC fluids.
- T_kk < 0 possible: effective LQC matter (ρ > ρ_c/2), averaged EC spin fluid (−2Ba⁻⁶), quantum ingoing flux, non-minimal or modified gravity.
- Negative T_kk is **necessary**; it is **not sufficient**. It must sit on the trapped exterior rays with integrated size Q > 1 there, not only in the core.

---

## C29-4 E163/E164 — finite-thickness boundary and Misner–Sharp monotonicity

**Identity (sympy, E164a T).**
- ∂_a m = 4πR²(T_a^b − δ_a^b T)∂_b R. On a slice: dm/ds = 4πR²(ρ R_s − j R_n), and 1 − 2m/R = R_s² − R_n².
- Lemma M (theorem): in untrapped regions with DEC, m is non-decreasing outward along an R-increasing slice.
- Hayward 1996 is unread; this is re-derived, not reproduced.

**Corollary T (theorem).**
- Assumptions: spherical symmetry, Einstein form, an asymptotically flat R-monotone slice, and DEC outside the outermost marginal sphere S_m.
- Conclusion: R(S_m) ≤ 2M.
- Otherwise one of:
  - (i) a neck (R_s = 0);
  - (ii) a DEC deficit ≥ R_m/2 − M integrated outside;
  - (iii) a white-hole-type (anti-trapped, past-directed) region.
- **A thick wall cannot hide an inflating interior larger than 2M behind positive energy. It relocates the deficit, which the endpoints fix.**

**Numerical initial-value problem (E163).**
- Setup: umbilic (time-symmetric outside) slice; closed de Sitter interior H; tanh layer of radius R_w and width w; scalar velocity amplitude v; constraint ODEs in R; β-shooting with brentq on κ(R_out) = 0.
- Reported per solution: ρ, p_r, p_t, flux j, field gradients, Misner–Sharp m, expansions θ±, residuals and max 2m/R.
- **DEC (canonical) scan, 24 configurations:** only 2 R-monotone solutions. Both have R_w = 0.5 < 1/H and no anti-trapped region; M = 0.263 and 0.254 (E163a, b T). Every R_w ≥ 1.5 configuration gives a neck in every shot, or no sign change.
- **Phantom (signed shooting, post-hoc):** 12 solutions, all violating DEC, **all with negative ADM mass**, M from −0.33 to −2.0×10¹⁸. The deficit satisfies ≥ R_m/2 − M (inequality T). Figure 1b.
- **Answer to VO12 §5:** a thick layer **distributes** the negative energy; it does not eliminate it. This agrees with E157 (thin-shell σ → −2H) and E158 (Lemma W).

**Failures preserved.**
- **E163c F** as registered: the pointwise Hamiltonian residual used a normalisation floor of 10⁻³⁰ in vacuum, giving meaningless 10¹¹ values. Post-hoc 5-point global residual: 2.0×10⁻⁸ and 1.1×10⁻⁷ for the two DEC solutions (T).
- **E163d vacuous** as registered: the phantom β had the wrong sign, so there were no phantom solutions to test. The post-hoc budget identity at 10⁻⁴ is **F** (grid resolution); the inequality and the identity at grid tolerance are T.
- The phantom solutions' constraint residual was **not** re-checked with the global 5-point method (limitation; OQ-123).

---

## C29-5 E165 — compactness triggers (H49)

| Trigger type | Local | Covariant | Causal | Well-posed | Fires at the horizon of large M? |
|---|---|---|---|---|---|
| density ρ > ρ_t | yes | yes | yes | yes (with EOS) | no: ρ_H ∝ M⁻² (E161) |
| curvature scalar (Kretschmann) | yes | yes | yes | yes | no: K(2M) = 10⁻¹⁵² Planck for 1 M☉ |
| Karlhede X = I/K^(3/2) | yes | yes | if second-order dynamics; not established | **unknown** (∇Riemann ⇒ higher derivatives, Ostrogradsky risk) | in vacuum yes, X = 0 at r = 2M for every M; **inside matter no** |
| geometric compactness 2m/R | no (needs the sphere) | spherically only | — | — | by definition |
| extra dynamical field ψ | yes | yes | yes | yes | only if sourced by an X-like term, which vanishes inside matter |

- E165a was registered as I = −720M²(r − 2M)/r⁹. sympy gives **+720** (sign convention): **F as registered**. Sign-corrected post-hoc: T, with X = (5√3/4)(r/M − 2).
- E165b T and E165c T.
- **Homogeneity theorem (proved).** In an FRW region, every local scalar is constant on a homogeneous slice, while C = 2m/R ranges over [0, ∞) on that slice. So no local trigger fires on trapped and not untrapped spheres inside OS-type matter.
- **H49 verdict:** *excluded* for homogeneous interiors; *unresolved* for vacuum or inhomogeneous triggers, where the obstacle is well-posedness.

---

## C29-6 E166 — dynamical horizon classification

**Model.** Hayward-type F = 1 − 2mr²/(r³ + 2ml²), with l = 1, M = 6 and smooth on/off m(v); this is a recalled construction (paper unread). Results:
- Static: two roots above m* = (3√3/4) l, none below (E166a T).
- Durations 20, 40, 80, 160: all 240 outgoing rays from the regular centre reach r = 60 (E166b T).
  - The trapped region is **compact**, bounded by outer and inner **trapping (apparent) horizons**.
  - There is **no event horizon and no Cauchy horizon** in the computed domain.
- max ln q = 17.8, 34.4, 67.6, 134.0, slope 0.8302 against κ₋ = 0.8304 (E166c T).
  - The inner trapping horizon still amplifies by e^(κ₋Δv).
  - The trapped phase must therefore end within Δv ≲ 2B_max/κ₋, which is Planckian for any astrophysical mass (CP28).

**Calculated causal diagram.** `FIGURES/CLAUDE-DNUM-CP29_causal.png`, from integrated rays, compactified (u, v), trapped points in red. The chart is labelled by launch time at the centre, not by retarded time at ℐ⁺.

**Classification.**
- Apparent and trapping horizons: computed.
- Event horizon: absent.
- Cauchy horizon: absent.
- An eternal Cauchy horizon is **not** inferred from the inner apparent horizon (VO12).

**Cost of closing the region.** It requires ∂_v m < 0 of size m − r/2 (Lemma E), i.e. negative ingoing energy. E166 *prescribes* m(v); it does not source it.

---

## C29-7 E167 — phase-transition engine

**Model.**
- Closed FRW dust whose mass depends on a symmetron σ: A(σ) = 1 + σ²/(2Mc²).
- Potential V = V₀ − μ²σ²/2 + λσ⁴/4.
- Averaged EC spin term −B a⁻⁶ with B = 0.08.
- Conservation is built in. Hamiltonian residual ≤ 9×10⁻¹⁰ in the runs that completed.

**Scan:** μ ∈ {0.3, 0.6} × three λ × n_t ∈ {5, 20}, 12 runs.

| Outcome | Runs |
|---|---|
| no bounce (guard or tmax; kinetic σ outruns the spin term) | 5 |
| recollapse after re-expansion (second turnaround, not followed) | 5 |
| **sustained expansion**: μ = 0.3, λ = 0.0045, n_t = 5, 30 e-folds, p/ρ → −0.961, ρ + p = −1.0×10⁴ at the bounce | 1 |
| undetermined (tmax; Hamiltonian 8×10⁻⁵) | 1 |

**Boundary analysis.**
- Identity: |H R_b| = √(C − sin²χ_b).
- Classifies four boundary radii χ_b ∈ {0.05, 0.3, 0.8, 1.3}.
- In the sustained run:
  - every boundary ends **anti-trapped**, so the junction obstruction of E157/E163 applies;
  - χ_b = 0.05 and 0.3 were never trapped;
  - χ_b = 0.8 and 1.3 were trapped before the bounce.

**Front speed.**
- Required speed v_req = R_b/Δt_transition.
- Across the 8 completed-transition boundaries, **v_req > 1 iff the boundary was trapped** before the bounce (1.32, 1.77; 1.24, 1.67) (Figure 1c).
- A homogeneous transition across a trapped ball is therefore not causally realisable by a front starting at the centre. A slower front makes the problem inhomogeneous, which E167 does not model (OQ-124).

**No manual disconnection.** The child region is never detached by hand. Its edge is simply reported as anti-trapped.

**Failures preserved.**
- **E167a F**: one run ended at tmax with Hamiltonian residual 8×10⁻⁵ > 10⁻⁶.
- **E167c F** as registered: I registered the identity with H > 0, but the collapsing phase has H < 0, so the signed error is exactly 2.
- Post-hoc |identity|: ≤ 3×10⁻¹¹ in 11 runs. The 12th (μ = 0.6, λ = 0.09, n_t = 20) gives 2.6×10⁻¹⁰–2.8×10⁻⁹, so the post-hoc 10⁻¹⁰ threshold **fails** (F, recorded). It holds at 3×10⁻⁹; I attribute this to floating-point cancellation in C − sin²χ near C ≈ sin²χ, but that is not proved.
- **E167d F** as registered: v_req was undefined where the transition did not complete. Post-hoc, on completed transitions only: T.

**H54 verdict.** A phase transition removes the bounce problem *homogeneously*. It does **not** remove the boundary problem or the trapped-ball problem. **Unresolved**, leaning negative.

---

## C29-8 E168 — thick-wall literature

**BLOCKED.** "Creating universes with thick walls" (PRD 85, 103527) was **not read** (network failure). Nothing is reproduced, and no claim is made about its methods or conclusions.

The comparison obligation is carried as MS-67 and OQ-122. Once readable, compare:
- its equations, energy conditions and endpoints with Corollary T;
- its numerical walls with E163;
- any claimed escape from Corollary T, against assumptions (i)–(iii) above.

---

## C29-9 E169 — topological and causal obstructions; strongest conditional exclusion

| Statement | Status | Assumptions |
|---|---|---|
| Penrose 1965 | recalled | Einstein eqs., NEC, closed trapped surface, non-compact Cauchy surface ⇒ null incompleteness |
| Geroch 1967 | recalled | compact region between slices, time orientable, no CTCs ⇒ no change of spatial topology |
| Gannon 1975 / Borde 1997 | recalled; Borde unread | NEC/WEC, trapped surface, null completeness, global hyperbolicity ⇒ (as recalled) a regular BH needs topology change of Cauchy surfaces or the failure of an assumption |
| Lemma E | proved here | spherical, Einstein form, m = m(v) on the ray |
| Corollary T | proved here | spherical, Einstein form, AF, R-monotone slice, DEC outside S_m |
| Homogeneity lemma | proved here | FRW region, local trigger |

**Conditional exclusion X29 (proved from Lemma E, Corollary T and the homogeneity lemma, plus the recalled Penrose theorem).**
- Assumptions:
  - classical or effective spherically symmetric spacetime;
  - Einstein-form field equations with effective stress-energy;
  - asymptotically flat exterior of mass M;
  - regular centre;
  - transition triggered by local scalars;
  - the CP28 inner-horizon budget B_max.
- Claim: an anti-trapped (inflating) region larger than 2M cannot be connected to that exterior unless **at least one** of the following holds:
  - (a) NEC is violated on the trapped *exterior* rays with integrated Q > 1, i.e. mass loss ≥ m − r/2 within Δv ≲ 2B_max/κ₋. That is 10³³–10⁶³ L_P; no identified source.
  - (b) DEC is violated outside the marginal sphere with deficit ≥ R_m/2 − M. Every such solution found has M < 0.
  - (c) the slice has a neck: an Einstein–Rosen bridge, the Farhi–Guth branch, white-hole-type initial data, or (by Borde as recalled) a change of Cauchy-surface topology or loss of global hyperbolicity.
  - (d) the trigger is non-local, or the homogeneous transition is acausal (v_req > 1).

**What this excludes.**
- Only formation from **ordinary collapse** in this model class.
- It does **not** exclude: quantum nucleation (outside approximation); non-spherical dynamics; theories without an Einstein-form effective description; initial conditions that already contain a neck.
- **H56** is therefore *partly supported*: route (c) is topological. But (a), (b) and (d) are local energy or causality alternatives, so topology is not shown to be *the* fundamental obstruction.

---

## C29-10 E170 — integrated viability map

`FIGURES/CLAUDE-DNUM-CP29_viability.png`; `DATA/E168_170_literature_topology_map.json`. Codes:
- **D**: demonstrated within that model;
- **F**: failed;
- **U**: unresolved;
- **O**: outside the approximation.

Rows are single models and are not combined (VO12).

| Pathway [evidence] | cons | constr | admiss | defoc | horiz | semicl | global | sustain | reheat | inherit |
|---|---|---|---|---|---|---|---|---|---|---|
| P1 horizonless bounce [E156, E161] | D | D | U | D | D | O | D | **F** | O | O |
| P2 temporary trapped region [E154, E162, E166] | D | D | F | F | F | F | U | U | O | O |
| P3 eternal RN tower [CP27] | D | D | D | U | F | F | F | U | O | O |
| P4 degenerate inner horizon [E155] | D | D | F | U | F | U | F | U | O | O |
| P5 positive-energy thin wall [E158] | D | D | D | F | F | O | F | D | U | U |
| P6 negative-energy thin shell [E157] | D | D | F | D | D | O | U | D | D | U |
| P7 thick wall, DEC [E163] | D | D | D | F | F | O | F | U | U | U |
| P8 thick wall, phantom [E163] | D | D | F | D | D | O | U | U | U | U |
| P9 external energy supply [E157] | F | U | F | U | U | O | U | U | U | U |
| P10 compactness trigger [E165] | U | U | U | U | F | O | U | U | O | O |
| P11 symmetron + EC engine [E167] | D | D | D | D | F | U | F | D | U | O |
| P12 quantum nucleation [E160] | O | O | U | O | O | F | O | U | O | O |

- **0 of 12 pathways pass all criteria.**
- P11 is the most complete classical row. It fails on horizon evolution (trapped balls need v_req > 1) and global causal consistency (anti-trapped edge).
- E170a (each D/F cites supporting evidence) was audited by hand against this memo. That audit is a judgement, not an automated test.

---

## C29-11 Hypotheses H49–H56 (equal rigor)

| H | Statement | CP29 status | Decisive evidence |
|---|---|---|---|
| H49 | Physically sourced compactness trigger avoids trapping | **Excluded inside homogeneous matter; unresolved in vacuum/inhomogeneous** (well-posedness) | E165 theorem, E161 bound |
| H50 | Rapid black-to-white transitions survive the amplification budget | **Disfavoured**: needs ≥ 10³³ L_P negative-energy power | E162 Lemma E, E166 |
| H51 | Physically justified negative-energy boundaries permit ignition | **Unresolved**: algebraically works (E157); no physical source of the required size | E157, E162 |
| H52 | Finite-thickness layers evade the thin-wall obstruction | **Refuted in the tested class**: Corollary T; phantom layers have M < 0 | E163/E164 |
| H53 | Available mechanisms supply the required defocusing | **Disfavoured**: local core sources cannot reach exterior rays; needed power is 10³³–10⁶³ L_P | E162 |
| H54 | Phase transitions eliminate destructive horizon structure | **Unresolved, leaning negative**: homogeneous success, boundary failure, v_req > 1 | E167 |
| H55 | Combined conservation and focusing constraints exclude the tested classical mechanisms | **Supported** as X29 (conditional) | C29-9 |
| H56 | Global topology is the fundamental obstruction | **Partly supported**: one of four escape routes is topological; not shown fundamental | C29-9 |

---

## C29-12 Failures, limitations, unfinished work

**Failed or vacuous pre-registered checks (kept):**
- E161c, E163c, E163d (vacuous), E165a (sign), E167a, E167c, E167d.
- Failed post-hoc checks: E163d identity at 10⁻⁴; E167c |identity| at 10⁻¹⁰.

**Limitations:**
- All of the literature is unread (C29-8, C29-9).
- E163 uses a time-symmetric-outside slice only.
- E166 prescribes m(v) rather than sourcing it.
- E167 is homogeneous only, recollapsing runs are not followed, and the EC spin term is averaged.
- No RSET was computed.
- Spherical symmetry throughout.

**NEON URD04 was not found.** The obligations stay open:
- the inhomogeneous constraint-preserving equations (compare with E163);
- scalar-field dynamics (compare with E167);
- spin-density evolution;
- global matching (compare with Corollary T).

**Earlier obligations unchanged:** E122–E126, finite-thickness dynamics (now partly addressed), 4-D RSET, tunnelling calculation, mode stability. No multicycle simulation was resumed.

**Proposals for the next checkpoint:**
1. An inhomogeneous E167: front propagation at v ≤ 1 with a constraint-preserving evolution, using NEON URD04's equations if delivered.
2. A dynamical (not initial-data) E163 evolution through formation.
3. A well-posedness analysis of a Karlhede-sourced scalar.
4. Reading Borde 1997, Hayward 1996/2006 and PRD 85 103527 once access is available. Confirm or correct each recalled statement.
