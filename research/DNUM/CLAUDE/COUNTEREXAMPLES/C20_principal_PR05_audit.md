# C20 — Audit of DNUM Principal Research Checkpoint 05 (2026-12-06)

Input: `PRINCIPAL/DNUM-Principal-Research-Checkpoint-05.md` (Verification Order 05). Experiments E93–E101 (`CLAUDE/EXPERIMENTS/`, data in `DATA/`). Tests: `TESTS/test_cp20_regressions.py`. Private manuscript: `PREPRINTS/P02/P02_draft_v0.1_PRIVATE.md`. Geometrized units unless stated.

## C20-1 Theorem consolidation (item 1, E93)

| Check | Result |
|---|---|
| Surface layers from the **Israel junction conditions** (not smoothing) | **Proved exactly.** With 8πRσ_s = 2(q₋−q₊) and 8πR𝒫 = [(2−x+z)/(2q)], the certificate jump is **J = Δx + (√2/2)·8πR(σ_s − 𝒫)**, independent of z on either side. The key function F = k(2−x)/√(1−x) + b + 2 ln q − (4√2−4k)q has F′ = 1 identically. The surface DEC gives J ≥ Δx. 2×10⁵ random layers: 0 violations. Independent re-derivation in the tests. |
| Classification | Exact: structure equations, identities, linearity reductions, disc₊ factorisation, closed-form b, junction jump. Exact roots + interval certificates: β > 0, disc₋, B₋. Analytic + numerical: asymptotic sharpness. Numerical: κ upper bounds, stability counts. (E93 C) |
| P02 | Private draft v0.1 written. No submission, no novelty claim. |

## C20-2 Cavity constant and stability-restricted classes (items 1–2, OQ-89, OQ-91; E94, E95)
- **New upper bound κ_DEC ≤ 0.497** (supersedes 0.570). A single thin shell on the cavity wall at the DEC limit (2m/R = 24/25, 𝒫 = σ, D = 5) has κ = (1 − 1/D)/ln D = 0.8/ln 5. The 1/r weighting costs nothing at r = R_c, so shells, which are strictly sub-optimal for the weighted form, are optimal so far for the cavity form.
- Towers of up to 5 shells give no improvement: κ = 0.516 at ln D = 2, 0.640 at ln D = 3, and growing beyond that. The search is limited by the shell count at large ln D.
- **0.354 ≤ κ_DEC ≤ 0.497.**
- **PR05.1 hierarchy:** κ_DEC ≤ κ_stable ≤ κ_realizable is correct by nesting. For single shells with a causal surface EOS (β² = d𝒫/dσ ≤ 1), dynamical stability (V″ > 0 of the Israel shell potential) requires 2m/R ≤ 0.844 (D ≤ 2.53). This gives **κ_stable(single shells) = 0.652** and a weighted ratio of 0.543. β²_crit grows from 0.01 at 2m/R = 0.05 to 4.75 at 24/25.
- **Stiff stars, resolved (inconclusive E88 point):**
  - The turning point is at ρ_c/ρ_s = 3.02.
  - **Erratum E88-LBL:** E88 and C19 reported central *pressure* p_c/ρ_s (2.02) as ρ_c/ρ_s. The values ln D = 1.42, ratio 0.636 and compactness 0.708 are unchanged.
  - The zero-frequency Chandrasekhar equation has a regular singular point at the surface, where u ≈ A + B ln(R − r). A node can therefore lie exponentially close to R. It is detected by comparing sign(u) with sign(Πu′).
  - Unstable modes: 0 at ρ_c/ρ_s ≤ 3.00; 1 from 3.05 to about 137; 2 at 137.6 and 10³; 4 at 10⁶.
  - The "inconclusive" E88 point (labelled 2.70, actually ρ_c/ρ_s = 3.70) has **one unstable mode**.
- **Collisionless (Einstein-cluster) envelopes:** circular orbits are stable iff C < 2/3 (exact: V″ ∝ (3C − 2)/(C − 1)). This is test-particle stability; collective modes of the cluster were not computed.
- **Not advanced:** non-radial modes, elastic and anisotropic-fluid stars beyond shells, formation histories.

## C20-3 Strength-limited structures (item 3, E96)

| PR05.2 statement | Verdict |
|---|---|
| p_t/ρ = C/(4(1−C)), C ≤ 4ε/(1+4ε), D_env = (R_out/R_c)^{C/(2(1−C))}, R_out/R_c ≥ D_env^{1/(2ε)} | **Confirmed** (symbolic). Widget: C = 0.03846, 10⁵⁰. |
| Boundary contributions | The family needs a **surface layer on the cavity wall** (x jumps 0 → C). Its stress ratio is (√(1+4ε) − 1)/4 ≤ ε/2, within the strength limit. It adds ln D = ½ ln(1+4ε), so D_total = D_env√(1+4ε) (10.20 in the widget). The outer edge joins Schwarzschild continuously. |
| Assumptions | p_r = 0; constant C; static; spherical; supports, stability and assembly excluded. The cluster form is orbit-stable only for C < 2/3. |
| General inequality | For any strength-limited configuration (surface layers included): **R_out/R_c ≥ e⁻¹ D^{2(1−x_max)/((1+ε)x_max)}**. Numerically x_max ≈ 8ε (E88), so the exponent is ≈ 1/(4ε). The constant-compactness family reproduces PR05 up to (1+ε) and e⁻¹. |
| Natural vs artificial | Steel (ε ≈ 1.4×10⁻¹²) needs ≈ 1.2×10¹¹ e-folds of radius for D = 2, and carbon nanotubes ≈ 2×10⁸. Only degenerate matter (ε ≳ 10⁻⁴) gives order-unity ln D, and it exists only in self-gravitating natural objects of stellar mass. **PR05's conclusion holds.** |
| Envelope transit (OQ-88) | Within the family: **t ≥ (2/C) D_env ln D_env R_c/c for C ≤ 2/3**. For 2/3 < C ≤ 4/5, t = D_env R_c(1 − D^{−(α−1)/α})/((α−1)(1−C)c). Both scale as D R_c/c. The general case remains open. |

## C20-4 Replacement-adjusted lifecycle (item 4, E97)
3000 draws each, correlated (technology copula ρ = 0.6) and independent. The model adds per-draw totals, Weibull degradation, repairability and recycling energy. Medians over 1 Gyr, correlated case, M⊕ (5–95 %):

| Architecture | Total | Acquired | Net replacement | P(lowest total) |
|---|---|---|---|---|
| Hybrid spin | 1 876 (67–77 311) | 6.5 | 1 858 | 0.49 |
| Thin-disc accretion (assumed) | 1 897 | 34 | 1 858 | 0.25 |
| Stellar | 2 213 (natural burn 3 818) | 0 | 2 213 | 0.14 |
| Hot-flow accretion | 3 721 | 1 019 | 1 858 | 0.12 |
| Fusion | 14 131 | 8 035 | 2 313 | 0.00 |
| Central spin | 34 829 | 3.3 | 34 829 | 0.00 |

- **PR05.3 ranking confirmed:** hybrid spin is lowest, central spin highest. Absolute values are about 3× PR05's because of Weibull renewal and repair overheads.
- PR05's sums are internally inconsistent. The central-spin entry includes natural consumption (≈15 M⊕) and the others exclude it (hybrid: 608 vs 626).
- Summing medians biases totals when the components are anti-correlated. For fusion, the sum of medians is 10 348 M⊕ and the median of the totals is 14 131 M⊕.
- **Durability vs conversion:** a 10 % lifetime increase beats a 10 % conversion increase in 99–100 % of draws for stellar, spin, hybrid and thin-disc accretion, in 68–73 % for hot-flow accretion, and in only 23–29 % for fusion, where fuel dominates. PR05's elevation of durability is confirmed except for fusion.
- Correlation changes medians by less than 10 % and widens the tails.
- PR05 widget (83.72 M⊕) reproduced.

## C20-5 Continuous host mass (item 5, primary, E98)
- **PR05.4 scaling T ∝ M^{−1/2}: confirmed and made exact.** Specific intensity I_ν/ν³ is conserved and the hole absorbs through 27πM² from all directions. Hence any passive waste-heat sink into a black hole obeys **P ≤ 108πσT∞⁴(GM/c²)²**, where T∞ is the redshifted temperature of the hottest radiator. Equality requires an enclosure around the hole.
- Required temperature for 1.1×10²⁶ W: 3.7×10⁵ K (12 M☉), 636 K (4×10⁶ M☉), 127 K (10⁸ M☉), 40 K (10⁹ M☉). PR05's extrapolations are uniformly 1.63× higher, because E90's reference was an open sphere at 3 r_g.
- **Full hiding** of 1.1×10²⁶ W needs M ≥ 1.8×10⁷ M☉ at 300 K, 1.6×10⁶ M☉ at 1000 K and 4×10⁵ M☉ at 2000 K. Stellar and intermediate-mass holes hide ≤ 3×10⁻⁵ at 300 K.
- **Ray-traced capture** (open radiators) matches the analytic static result: 0.50 at 3 r_g, 0.147 at 6 r_g. Orbiting radiators capture less (0.10 at 6 r_g, aberration).
- **Qualitative change at supermassive scale: yes**, with a decisive condition. The enclosure must also absorb the host's own luminosity. Its slack corresponds to Eddington ratios ≲ 3×10⁻¹¹ (10⁹ M☉) to 3×10⁻⁹ (10¹¹ M☉), below observed quiescent nuclei (Sgr A* ~10⁻⁹). A dark sink therefore needs the enclosure to **cut off natural inflow**, after which the energy source must be acquired fuel or the spin reservoir fed artificially.
- Engineering at 10⁹ M☉: enclosure at 10 r_g, mass ≈ 460 M⊕ at 1 kg/m², tidal gradient ≈ 10⁻⁷ m/s² per km, round-trip latency ≈ 1×10⁵ s.
- Spin reservoirs and Bondi supply are never limiting above ~10² M☉.
- **Competitiveness by class (this model):**
  - Stellar and intermediate holes: energy sources only, with no concealment.
  - Supermassive holes ≳ 10⁶–10⁷ M☉: full waste-heat concealment at 300–1000 K, if starved.
  - Ultramassive holes: same, but nearest hosts are ~16 Mpc away.

## C20-6 Observability (item 6, E98 E)
- **Without hiding:** 1.1×10²⁶ W at 300 K reaches WISE W3 1 mJy to 5.2 kpc. It is detectable at the nearest stellar-mass host (≈10 pc) but confused with natural host luminosity for M ≳ 10⁴ M☉.
- **With full hiding:** the residual signature is a "dark nucleus", whose emission is far below the Bondi prediction. Natural radiatively inefficient flows already reach L/(Ṁ_B c²) ~ 10⁻⁶, so attribution needs deeper emission limits or missing variability or jet signatures. The enclosure mass is dynamically invisible. Occultation and lensing signatures were not modelled.
- Real surveys: not accessed (blocked, not authorised).

## C20-7 Computing scope audit (item 7, E99)
- **E91 scope erratum (E91-SCOPE):** "for any geometry, directional or shielded" is too broad. The Tolman floor holds for every channel that ends on matter or equilibrium radiation, including all directional and selective designs in open sky or inside matter shells.
- **Channels that end on a horizon** have floor T∞ ≥ T_H, with capacity ≤ 108πσT∞⁴(GM/c²)². The cost per bit at infinity can then fall below kT_CMB ln 2: 0.37× at 1 K, and 4.4×10⁴² bit/s at 1 K for 10⁹ M☉. The limit is set by insulation leakage, T_min = T_CMB(e_eff R²/(27 r_g²))^{1/4}: 0.12–0.67 K for e_eff = 10⁻⁶–10⁻³ at 10 r_g.
- This is a **reservoir effect available at N ≈ 1**, not a time-dilation advantage. Static DEC support near a horizon gives D ≤ √(1+4ε) ≤ √5, the ISCO gives √2, and photon-rocket hovering costs ~mc⁵/(4GM) (≈10¹² W per kg at 10⁹ M☉). The E91 negative result for intrinsic time-dilation advantage stands.
- Preservation: cryogenic storage against a horizon sink suppresses Arrhenius degradation, again a reservoir effect.

## C20-8 Transfer operators and identifiability (item 8, E100)
Five specified bounces (S stiff LQC-like = E92; W wide stiff; R radiation-like; M matter-like; X asymmetric stiff→radiation). Tensor equation μ″ + (k² − a″/a)μ = 0, 21 k values in [0.032, 10].

| Model | max \|det T − 1\| | \|β\|² at k = 0.032 / 0.32 / 1 / 3.2 |
|---|---|---|
| S | 1.9×10⁻¹⁰ | 5.3 / 0.58 / 0.020 / 1.1×10⁻⁶ |
| W | 1.9×10⁻¹⁰ | 2.5 / 0.026 / 2.2×10⁻⁶ / ~0 |
| R | 1.9×10⁻¹⁰ | 428 / 3.1 / 0.046 / 9.8×10⁻⁷ |
| M | 3.6×10⁻⁸ | 3.1×10⁷ / 48 / 0.084 / 4.7×10⁻⁷ |
| X | 1.8×10⁻¹⁰ | 58 / 1.4 / 0.036 / 1.4×10⁻⁶ |

- **det T = 1 verified** in every model (symplectic transfer; |α|² − |β|² = 1 to the same accuracy). S reproduces E92.
- Values below ~10⁻¹⁷ are the numerical floor.
- **Caveat (model M, low k):** the background grid ends at t = 10⁷, where the matter-like conformal time is only ≈ 2×10², so for k ≲ 0.1 the in/out states are not adiabatic (k·η ≈ 6). The large M values at low k are finite-time amplifications, not asymptotic Bogoliubov coefficients. det T = 1 is unaffected.
- **Degeneracy:** for random-phase (diagonal) states, the output spectrum determines only (n_in + ½)(1 + 2|β|²). An alternative pre-bounce spectrum through another bounce reproduces it to rounding (≤ 7.6×10⁻¹⁰ absolute, on outputs up to ~10⁷). It does so at every k where the alternative needs n_in ≥ 0. Degenerate fraction of k: S→W 1.00, R→S 1.00, S→X 0.57, S→R 0.43, S→M 0.38. Only the vacuum-positivity bound excludes a bounce, and only where it would overproduce.
- **Phase:** median |Δ arg(αβ)| relative to S is W 0.11, X 0.16, R 0.73, M 2.30 rad. Phase-coherent (squeezed) observables can therefore partly discriminate the bounces where |β| is not negligible.
- **Vector and anisotropic modes (analytic):** vector modes decay as a⁻² with no mixing. Bianchi-I shear σ²/ρ is inherited unchanged through a classical stiff phase; effective-LQC corrections are not modelled. Scalar transfer equals tensor transfer only in model S.
- **Verdict:** reversibility (det T = 1) does **not** imply observational recoverability. PR05.5's identifiability concern is confirmed. Nothing here bears on parent–child formation.

## C20-9 Parent–child geometry (item 9, E101)
- For f = 1 − 2m(r)/r: G^t_t = G^r_r = −2m′/r² and G^θ_θ = −m″/r. **NEC ⇔ d(m′/r²)/dr ≤ 0**, valid in both static and dynamical regions (exact, sympy).
- **Frolov–Markov–Mukhanov matching** of a Schwarzschild interior to a de Sitter core: r₀³ = 2Mℓ², requiring ℓ < 2M. The transition layer satisfies the NEC.
- **Hayward-type smooth interior:** satisfies the NEC. Inner horizon r₋ ≈ ℓ, κ₋ ≈ 1/ℓ, e-folding time ℓ/c (5×10⁻⁴⁴ s for ℓ = ℓ_P; 3.3 ns for 1 m).
- By Penrose (1965), these nonsingular interiors evade the singularity by losing global hyperbolicity through a Cauchy horizon (Borde 1997, snippet).
- **Inheritance:**
  - A stationary parent passes at most (M, J, Q). M sets where the child's history begins, through r₀.
  - The core scale ℓ is a universal model input.
  - Perturbations reach the child through the inner horizon with blueshift e^{κ₋v} (mass inflation), so the linear transfer operator is undefined unless κ₋ = 0.
- **No model here establishes parent–child formation.** A single-universe bounce (E92, E100) is not nested formation.

## C20-10 Integrity (item 10)
All checkpoints, errata, failed methods, P01 and the P02 draft are private and preserved. Full-text literature is still blocked by the network policy. **No submission.**

## C20-11 Errata and corrections
- **E88-LBL**: stiff-family "ρ_c/ρ_s" in E88, C19 and CP19 is the central pressure p_c/ρ_s; the turning point is at ρ_c/ρ_s = 3.02. The "inconclusive 2.70" point is ρ_c/ρ_s = 3.70 and has one unstable mode.
- **E91-SCOPE**: E91's floor is restricted to matter- or equilibrium-terminated channels (C20-7).
- **CL-137 superseded**: κ upper bound 0.570 → 0.497 (C20-2).
- **PR05.3**: inconsistent inclusion of natural consumption; sums of medians replaced by per-draw totals (C20-4).
- **PR05.4**: extrapolated temperatures replaced by the exact enclosure bound (factor 1.63; C20-5).
