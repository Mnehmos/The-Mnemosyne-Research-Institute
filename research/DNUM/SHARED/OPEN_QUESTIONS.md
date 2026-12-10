# DNUM Open Questions (returned to NEON and the program)

Each question cites the evidence that raised it. Status: OPEN unless noted.

**OQ-01 · Throughput of capture channels not connected to infinity.**
At the a=0.998 ISCO, 71% of captured directions are not past-infinity-connected: they are horizon-born or E ≤ 0 (E01-H).
The Liouville ceiling (CL-03) does not bound them.
Question for NEON: derive a phase-space bound on the total étendue of trapped (horizon-to-horizon) null geodesics that cross a
radiator surface inside the photon region, and state whether the collapse-formed (no white hole) spacetime changes it.
This decides whether Sgr A*-mass holes can exceed the ~5×10²⁴ W (300 K) ceiling.

**OQ-02 · Moving radiators and g_max.**
The ceiling scales with g²_max. For orbiting radiators at the ISCO, captured rays can have g > 1 (Doppler).
Question: what is the supremum of ∫ g² dG_∞ over physically realizable (timelike, supported or geodesic) radiator worldlines?

**OQ-03 · Distant-frame vs proper-frame load.**
NEON's Q̇_c is a proper-frame rate while P_useful is defined on the distant clock. At Γ = 0.0927 these differ by ~11×.
Theorem 1 must say which one is 10²⁶ W.

**OQ-04 · Multiple scattering and SSA.**
E01-T is exact to O(τ), and τ ≈ 3×10⁻⁷ at ṁ₀ = 10⁻⁶. CP03's ṁ₀ = 0.15 regime and SSA re-emission (C01-7) need a full Monte Carlo.
Request: NEON to specify T_e(r), σ(r) and the electron distribution for a thermodynamically consistent hot inflow.

**OQ-05 · Containment in magnetically arrested flows.**
Static-ZAMO gas leaks 10³–10⁶× more than rain (CL-05). A MAD velocity field (stalled infall, v^r > 0 episodes) needs to be prescribed.
Which flow fraction must be held stationary before leakage exceeds a target, say 10⁻⁶?

**OQ-06 · Matched-workload metric.**
"H_eff ~ 10⁶" for reversible logic is not comparable to H. Define H_work = (useful operations × Landauer-equivalent energy at T_op)
/ L_esc,tech, or a similar workload-normalized metric, before comparing architectures (Experiment 04).

**OQ-07 · CP02 distributed-sink figure.**
What per-sink capacity produced CP02's ~5.5×10¹⁶ W for 10⁴ × 10 M☉ sinks? NEON's formula gives 3.3×10¹⁴ W (C01-9).

**OQ-08 · Finite-N ring coefficient.**
μ_crit N³ = 2.453 (N=7) → 2.299 (N→∞). Do 1PN precession and Peters decay shift the boundary at 100–1000 r_g?
A symmetric ring cancels ℓ=2 radiation; what is the ℓ=N radiated power and lifetime?

**OQ-09 · Unexplained 5% factors.**
CP01 ballast (1.054×) and CP02 collector area (1.052×) share a ~5% factor. Is it a 95% delivery efficiency? Needs confirmation from the archive.

**OQ-10 · Archive recovery.**
The CP01 F05 files, CP02/CP03 bundles (C++ transport, lifecycle grid, EHT injection key) and NEON-CP00 were not supplied.
H03-05…07 cannot be tested without them.

---
## Added at CLAUDE-DNUM CP02 (2026-12-04)

**OQ-11 · Global Kerr bound for orbiting radiators.** The Schwarzschild static answer is exact (112π at fixed local T). For geodesic
radiators in near-extremal Kerr we have only per-area numbers at the ISCO (CL-12). Needed: the supremum of ∫ g² dG over Class I + II
(E>0) channels reachable by circular and plunging orbits, with E ≤ 0 channels kept in a separate orbital-energy ledger.

**OQ-12 · Non-material support.** Static Tolman-temperature radiators beat the ceiling but cannot be supported by materials (CL-10).
Can momentum-flux or field support (e.g. a dynamic ring, a stream-supported shell) reach x < 3 at finite cost, and what does that
cost in energy and entropy?

**OQ-13 · Kernel for other emitters.** E10 covers only the certified aperture, whose rays stay inside r_ISCO. Emitters with outward or
off-plane launch directions will weight r > r_ISCO and higher latitudes. A kernel over launch direction is needed.

**OQ-14 · Observational forward model.** E10-D spectra still lack absorption, extinction, instrument response and time dependence
(orbital modulation). NEON should specify the reference natural-variability model to compare against.

**OQ-15 · Ballast feasibility.** Ablation and shielding of cold ballast in 10⁹ K plasma; extraction and transport energy; the entropy
ledger. Not executed.

**OQ-11 update (2026-12-05).** Class I part solved for g ≤ 1 emitters (95.83π at a* = 0.998, E13-E). Orbiting/Class II part is
unbounded without a kinematic constraint → OQ-16.

**OQ-15 update (2026-12-05).** Lifecycle bounds in E15; ablation now model-limited → OQ-18.

**OQ-16 · Kerr ceiling for orbiting emitters.** Requires NEON to specify the allowed emitter 4-velocity field.

**OQ-17 · MAD hardening diagnostic.** GR transport with multiple scattering and a returning-radiation field.

**OQ-18 · Ballast ablation.** Two-temperature RIAF ions, ram flux and plume radiation.

**OQ-19 · Network cost model.** Cost model, objective weights and demand profile, required before any Pareto frontier.

**OQ-20 · Station orbital evolution.** With an explicit power source (self-powered vs. beamed or accreted).

**OQ-16 update (2026-12-05).** Per-area radius sweep done (E17). Global bound still needs an emitter velocity field.

**OQ-17 update (2026-12-05).** Single-scattering degeneracy mapped (E18). GR multiple scattering with broadband seeds remains.

**OQ-19 update (2026-12-05).** Break-even forms done (E21). Full directed-network optimization needs cost data.

**OQ-21 · H13 population model.** Explicit priors, heterogeneous strategies and survey selection functions.

**OQ-22 · Θₑ-independent velocity diagnostics.** Polarization or line features that break the (Θₑ, γ) degeneracy.

**OQ-23 · Athermal decay.** Are there archive-decay channels for which time dilation beats cryogenic storage?

## Added at CLAUDE-DNUM CP05 (2026-12-05)

**OQ-03 closed with correction.** NEON CP05's rules adopted. The external-supply rule is corrected to Γ²P_loc + ΩL̇_γ,∞ (C05-1).

**OQ-16 update.** K1 g ≤ 1 numerically supported on 20 radii (E22). K3 supremum derived: [γ(1+β)]² × 4σT⁴⟨A_sh⟩.
K2 equatorial envelope ≤ 114.7π. Remaining parts → OQ-24…27.

**OQ-17 / OQ-22 update.** Tail-On kinematics verified. The averaged law holds to rms ≈ 20 %, max 56 %. The flat-space polarization contrast
is 1–3 % for broad seeds and up to 6 % (17 % at grazing escape) for beamed seeds (E23) → OQ-28.

**OQ-24 · Proof of K1.** Analytic proof that g ≤ 1 on every captured ray of prograde circular emitters, for all a* and r ≥ r_ISCO.

**OQ-25 · K1 Class II global value.** The étendue of horizon-born rays with turning points ≥ r_ISCO, and its g-weighted bound.

**OQ-26 · Inclined K2.** Spherical (non-equatorial) bound orbits.

**OQ-27 · Energy-charged K3.** Captured power per unit power spent holding the emitter's Lorentz factor against radiation recoil.

**OQ-28 · GR polarized transport.** Multiple scattering, returning radiation and disk seeds, compared with Chan, Begelman & Dexter
(2025).

**OQ-29 · Bench gates.** A measured ε_fault tolerance, and a pump-heat scaling model, are needed before the 63 % / 75 % gates
are meaningful.

**OQ-30 · H21 flux retention.** Retention and expulsion timescales of injected magnetic flux near MAD saturation (needs GRMHD
literature or models).

## Added at CLAUDE-DNUM CP06 (2026-12-05)

**OQ-24 · CLOSED** by P01 Theorem 2 (WORK proof; CLAUDE E26 verification). Threshold a* = 0.9509791804174512.
The CP05 K2 envelope ≤ 114.7π is withdrawn (C06-1); use WORK's 96.45π ray-wise envelope.

**OQ-31 · Energy conditions for non-shell supports.** The r ≥ 2.5 DEC threshold assumes a self-supported static shell.

**OQ-32 · Hawking feeding.** A feeding mechanism for M ≲ 4×10¹⁰ kg holes under Klein–Nishina opacity and multi-species emission.

**OQ-33 · Cold sink + rotational stock vs stellar infrastructure.** The first DNUM-ECON lifecycle comparison, at equal resource cost.

**OQ-34 · Lineage merge.** The WORK lineage (commits 5ffa76a, c38f110, c1588ce) is not in this repository. Merge it, or
archive its code and data, so that its GRMHD, camera, orbital-LP and thermal results can be rerun.

**OQ-35 · Background temperature map.** T_bg seen by 300–1,000 K radiators in galactic nuclei (Sgr A* central parsec, M87*)
vs the field. This decides where H31's sink half has any value (C06S-2c).

**OQ-36 · H33 transport cost.** Cost per watt-parsec of beamed power, and the entropy penalty of exporting waste heat, between hosts.

## Added at CLAUDE-DNUM CP07 (2026-12-05)

**OQ-35 · PARTLY CLOSED** (E29): quiescent nuclei, clusters and RIAFs give no shadow advantage for selective, shaded
radiators; the AGN dust cavity keeps a dark polar cone. Remaining → OQ-37.

**OQ-37 · H35 in enshrouded or super-Eddington nuclei.** Environments bright in the mid-IR in nearly all directions within ~25 r_g.

**OQ-38 · Orbiting radiators in bright skies.** Aberration and Doppler for circular-orbit radiators, replacing E29-A's static observers.

**OQ-39 · Multiobjective break-even framework (P03).** Pareto axes from E30 plus construction energy, materials,
reliability, latency and exposure, with no invented costs.

**OQ-38 · Orbiting radiators — PARTLY CLOSED (CP08, E34-A).** Schwarzschild orbiters capture less and absorb more than
static radiators; Kerr orbits remain open.

**OQ-40 · Kerr and plasma channel effects for clock-domain links (E31 extension).**

**OQ-41 · Feeding and gravitational positioning of micro holes (Q09).**

**OQ-42 · Survey selection functions in the Fermi model (E33 extension).** Replace the single threshold P_det.

See also `SHARED/OPEN_QUESTION_INVENTORY.md` (Q01–Q25, Directive 14 Addendum B).

**OQ-43 · Read Reiss & Feng 2025 in full** and state exactly what E31/P06 adds (route costs, suspension equivalence,
control limits). Blocked here: arXiv not reachable.

**OQ-44 · Escaping efficiency with returning radiation absorbed by the disk** (E35-B treats the disk as transparent).

**OQ-44 · partly answered (E40-B):** 1.65 % of a Schwarzschild disk's Killing output returns to the disk; the Kerr case
and reprocessing are open.

**OQ-45 · Stability of gravitational cavities** (E42-A): radial and non-spherical stability of DEC and Einstein-cluster
shells, and whether any thick-shell equation of state approaches D = 3–5.

**OQ-46 · Control cost of bound-unstable dilation** (E36-E): station-keeping thrust and noise budget for e-fold times of
12–50 min at Sgr A*; compare Reiss & Feng's orbits.

**OQ-47 · Far-IR closure of the cold-waste-heat survival channel** (E43): add 60–500 µm surveys to the population model.

**OQ-48 · Radiative Penrose radiators** (E40-A): net energy budget of a radiator at the near-extremal ISCO that dumps
negative-energy photons; literature check.

**OQ-49 · Spin inheritance with torsion** (E44-C): does the Einstein–Cartan bounce itself dilute vorticity, or is
inflation required?

**OQ-50 · Full texts** of Reiss & Feng, Biamonte, Aaronson, Reilly & Lloyd, the "Falling Forward" OSF preprint (L27)
and Hsiao et al. Blocked: the network policy refuses arXiv, Semantic Scholar and OpenAlex.

**OQ-51 · Idrissov 2026 comparison** (E46-A): does arXiv:2610.17629's exact causal stability radius equal 2.370 M?
Full text needed.

**OQ-52 · Layered cavities** (E46-C): radial stability of nested shells; construction sequence; whether D_core = 5^K is
already known (multi-shell Einstein–Vlasov steady states).

**OQ-53 · E45 against real data** with misspecified natural models (JWST/MIRI, VLT/GRAVITY, ALMA polarimetry).

**OQ-54 · Consistent rotating collapse** with torsion; what happens at the inner horizon with an EC spin fluid.

**OQ-55 · Using Penrose-extracted energy**: E49 leaves it as emitter orbital energy; conversion to work at infinity, with
recoil repayment, is not modelled.

**OQ-56 · Addendum D** and the WORK data archive remain missing (request filed).

### CP12 (2026-12-05)
**OQ-57 · Non-radial stability of layered cavities** (ℓ ≥ 1 modes, finite thickness, nonlinear basins, assembly) — E52 covers radial only.

**OQ-58 · Real-catalogue concealment and cold-radiator tests** (Directive 17 items 3–4) — blocked by network; datasets listed in the missing-sources request.

**OQ-59 · Orbit-control environment terms**: gravitational-wave, tidal, drag and thermal disturbances in the nonlinear E55 model; correlated navigation noise.

**OQ-60 · Does any economical communication architecture exploit lens gain** (SGL or compact-object) beyond equal-cost arrays?

**OQ-61 · Shear damping in EC collapse** (viscosity, particle production) — the only route around CL-96 fine-tuning; plus inner-horizon/mass-inflation modelling (OQ-54).

## Added at CLAUDE-DNUM CP13 (2026-12-05, Directive 18)

**OQ-62 · Idrissov eqs. 27–33**: does the general interior-mass criterion already contain E52's finite-q jump maps and E59's bound? Needs the full text.

**OQ-63 · Relativistic non-radial stability** of thin and layered shells: E60 is Newtonian; the strain estimate ε ≥ (C/8)(c/c_L)² is not computed.

**OQ-64 · Scaling theorem with radial pressure**: extend CL-97 beyond p_r = 0 (isotropic and general anisotropic matter).

**OQ-65 · Heat geometry in practice**: what angular-momentum distribution does real waste-heat deposition have (CL-99), and can collimation approach l = 1/Ω_H economically?

**OQ-66 · Real-catalogue test of the 28.6 K blind spot** (needs VizieR/IRSA; beams currently recalled).

**OQ-67 · Multi-target lens networks**: cost of SGL links when targets are many or moving, against equal-cost arrays.

**OQ-68 · Relativistic spin → shear** (beyond Newtonian spheroids) and kinetic (Knudsen ≳ 1) isotropisation in collapse.

**OQ-69 · Reiss & Feng reconciliation**: which of our specific computed results (E31, E47, E55, E65) are not anticipated? Needs the full text.

## Added at CLAUDE-DNUM CP14 (2026-12-05, Directive 19)

**OQ-70 · DEC exponent with radial pressure**: prove (or refute) α_DEC = ½ for anisotropic DEC matter with p_r ≥ 0, including surface layers.

**OQ-71 · Global relativistic ℓ ≥ 2 perturbations of elastic, finite-thickness shells and coupled layers** (E68 gives only the local limit).

**OQ-72 · Near-IR/optical survey limits** (2MASS, Gaia, WISE W1–W2) in the E63/E71 detectability model; does any blind spot survive full coverage?

**OQ-73 · Spin-equilibrium engines**: realistic extraction (BZ, MAD) and accretion torques; literature comparison of the 0.65–0.97 cycle bound.

**OQ-74 · Interior state at bounce density** (dust-like vs radiation-like) and mass inflation; decides between EC and ρ²-type mechanisms (CL-113).

**OQ-75 · Compact-object lenses for communication**: white-dwarf/neutron-star plasma, magnetospheres, occultation geometry, prior art.

**OQ-76 · Unifying cost relations** (mass–time, energy–entropy, capture, concealment, computation): a common invariance-based framework.

### CP15 updates (2026-12-05)
- **OQ-70 → split.** (a) p_r ≥ 0: is α = ½ optimal? Proved α ≥ ⅓; numerical optimum ½ (CL-115). (b) Full DEC: **answered — no bound** with radial tension (CL-114).
- **OQ-72 → partly answered.** NIR/optical added with recalled limits (CL-117); real catalogues still blocked.
- **OQ-73 → answered for ISCO thin disks** (CL-116); MAD/jet torques and photon capture remain.

**OQ-77 · Stability-restricted mass–redshift law**: do 0 ≤ dp_r/dρ ≤ 1 or full relativistic elastic stability exclude the CL-114 tension configurations and restore a power law?

**OQ-78 · Sharp p_r ≥ 0 exponent**: close the gap between the proved ⅓ and the numerical ½ (handle the P′ boundary term and oscillating profiles analytically).

**OQ-79 · Literature tension**: arXiv:2411.14018 (snippet) reports DEC violation beyond some compactness for anisotropic stars; E74 reaches 2m/r = 0.99999 under the DEC with an empty cavity and radial tension. Resolve by reading.

**OQ-80 · Spin cycles with realistic torques**: photon capture (Thorne a_eq = 0.998), MAD spin-down (GSM j ~ 0.9), jet efficiencies; optimal cycles under these.

**OQ-81 · Kerr capture beyond isotropic Class I**: angular-momentum flux of captured isotropic radiation, ± Killing-energy channels, plasma.

**OQ-82 · Moving-node lens links**: retarded positions, Doppler, SNR budgets and pointing for co-orbiting nodes in the strong field (CL-120 is static).

### CP16 updates (2026-12-05) — principal lineage PR01
**OQ-83 · Proper-resource redshift bound** — *CLOSED (strong form) 2026-12-06 by CL-127-PROVED (E83)*: prove (or refute) ln D ≤ ∫√(x/(1−x)) d ln m − ½ ln(1−x_max) for static spherical DEC matter (CL-124); identify equality cases.

**OQ-84 · Accessibility cost**: combine signal delay and proper resources into a single access-cost functional for the resource vector 𝓡 (PR01 §6); is there a trade-off bound between ln D, M_proper and round-trip time?

**OQ-85 · Formation cost**: proper mass is rest energy; what binding energy and assembly work does a deep-redshift envelope require (E_assembly vs M_ADM vs M_proper)?

### CP17 updates (2026-12-06) — principal lineage PR02
**OQ-86 · Meaning of W**: does W = ∫dm/(1−x) = ∫ρ√g_rr dV_proper relate to binding energy, assembly work or optical geometry? Not a conserved charge; no literature name found (snippet level).

**OQ-87 · Prove CL-127** — *CLOSED 2026-12-06: proved by calibration (E83, CL-127-PROVED)*: ln D ≤ 2√2 ∫dM_p/r for static spherical DEC matter around a flat cavity; equality only asymptotically (stiff x = ½ plateau)? A proof settles OQ-83 in its strong form.

**OQ-88 · Envelope transit bound**: is there a general lower bound on the light time across a deep-redshift envelope proportional to D R_c/c (observed 3–70 D R_c/c)?

**OQ-89 · Optimal cavity-radius constant**: what is inf M_p/(R_c ln D) over DEC configurations (proved ≥ 1/(2√2) ≈ 0.354; observed ≥ 1.13)?
  - *Update 2026-12-06 (E87):* 0.354 ≤ κ ≤ 0.570 (admissible configuration at ln D = 1.56); weak-field limit 0.904. Still open; dependence on ln D unresolved (search weak above ln D ≈ 3).

**OQ-90 · Embedded thin shells**: prove the CL-127 certificate jump condition for DEC shells with matter on both sides directly (currently only as limits of continuous layers).
  - **CLOSED 2026-12-06 (E86, CL-135):** layer coefficient c = 1 + (√2/2)(1−ν)/√(1−x) ≥ 1, margin ≥ Δx.

**OQ-91 · Stability and formation**: do dynamical stability, causal material response or finite formation resources strengthen CL-127 or its cavity-radius form?
  - *Update 2026-12-06 (E88):* for the causal stiff family the stable branch ends at ratio 0.636 (first mass maximum). Non-radial, anisotropic, elastic, collisionless, tension-supported stability and formation not advanced.

**OQ-92 · Stable-branch constant**: what is sup ln D/(2√2K_p) over radially stable DEC configurations (≥ 0.636 from the stiff family)?

**OQ-93 · Survey validation of attribution (E90)**: test the synthetic natural classes against real WISE/IRAS/Gaia catalogues (requires authorisation and network access).

### Updates 2026-12-06 (CP20)
- **OQ-88** (envelope transit): proved within the constant-compactness family (E96 D); general case open.
- **OQ-89**: 0.354 ≤ κ_DEC ≤ 0.497 (single DEC shell, E94); κ_stable(single causal shells) = 0.652 (E95).
- **OQ-91**: stiff-family modes resolved (E95 A2); collisionless orbit stability C < 2/3; non-radial, elastic, formation still open.
- **OQ-92** (stable-branch constant): ≥ 0.636 (stiff family); single causal-stable shells reach weighted ratio 0.543.

**OQ-94 · Multi-shell and hybrid κ_DEC**: does any configuration beat the single DEC shell (κ = 0.497 at D = 5), e.g. shells plus smooth matter or many-shell towers at large ln D?

**OQ-95 · Starved supermassive sinks**: can a supermassive host be enclosed and starved while its energy source is maintained, and what is the residual "dark nucleus" signature against natural RIAF populations?

**OQ-96 · Inner-extremal interiors**: do κ₋ = 0 regular interiors permit a finite perturbation transfer operator from parent to child core?

### CP21 additions (2026-12-06, Verification Order 06)

- **OQ-89 (update)**: single-shell minimum 4/(5 ln 5) proved (E104 A); hybrid shell–envelope–shell search: see E104 verdict; collectively stable collisionless shells κ ≥ 0.773 (E105). Global value still open.
- **OQ-95 (update)**: BZ powering needs only ~2e-15 Eddington inflow (E106); whether a magnetically arrested flow can be sustained at that rate is unknown. EHT rings exclude complete mm-opaque enclosures of M87* and Sgr A* (E108, memory-level).
- **OQ-96 (update)**: power-law blueshift for n = 3 gives a bounded linear transfer (E110), but the minimal family violates ρ ≥ 0; open in richer families.

**OQ-97 · Horizon-computing technology threshold**: is there any credible radiator technology with areal mass × (1 + lifetime/replacement) ≲ 1e-4 kg m⁻²? Only then can a sub-CMB reservoir beat conventional cold computing (CL-156).

**OQ-98 · Inner-extremal NEC**: does any inner-extremal regular interior (beyond the minimal quartic family) satisfy ρ ≥ 0 and the NEC everywhere?

**OQ-99 · Starved-flow physics**: can magnetically arrested inflow be sustained at Ṁ ~ 1e-15 Eddington, and what is its radiative signature?

**OQ-100 · Calibrated attribution**: with a real black-hole mass function and Eddington-ratio distribution, what fraction of quiescent nuclei are naturally indistinguishable from enclosed sinks?

- **OQ-89 (update, post-CP21)**: conjecture κ_DEC = 4/(5 ln 5) **proved for all finite towers of vacuum-separated DEC thin shells** (CL-164, E112). Open for configurations with continuous matter (envelopes, hybrids; E104).
- **OQ-101 (VO07 E117)**: how would a 1e26 W load couple to a BZ circuit or jet (load impedance, current closure, placement) without being destroyed by the jet it taps? Flux and spin supply are not binding (CL-165).
- **OQ-89 (update, VO07)**: conjecture κ_DEC = 4/(5 ln 5) **refuted numerically** (CL-166): κ = 0.494524 (strict interior) / 0.494202 (saturated). Bracket 0.35355 ≤ κ_DEC ≤ 0.494202. Open: the true value; interval-validated certificate; more layers/knots (E112 part 3); stability of the minimiser.
- **OQ-89 (update, CP23)**: bracket 0.35355 ≤ κ_DEC ≤ 0.4941679 (interval-certified, saturated); strict-interior certificate 0.4943742. Closed-form certificate 0.495072 (CL-167). Candidate lower-bound inequalities κ ≥ κ₁* and κ ≥ 0.494202 refuted (E112g); κ ≥ 0.494 untested analytically.
- **OQ-102 (VO07A E113b)**: under DEC plus a causal material model (characteristic speeds ≤ 1; e.g. an elastic solid with p_t ≈ ρ), is κ < 4/(5 ln 5) still achievable? Barotropic fluids are excluded for every candidate so far (CL-169).
- **OQ-103 (E119)**: does an ekpyrotic (w > 1) contraction joined to a bounce leave ANY information-carrying observable (phases, cross-correlations, non-Gaussianity from a specified coupling) that identifies pre-bounce data while keeping isotropy (ν_in ≤ 1/2)?
- **OQ-104 (E120)**: what rate of rest-mass or vacuum-energy creation at an effective bounce gives a child that grows ≥ 1e10 R₀, and what mechanism separates it causally from the parent exterior? Without both, no parent–child formation pathway exists in the tested models.
- **OQ-105 (E128)**: does ρ_c regularisation cut off mass inflation at the inner horizon r₋ of the effective exterior, or does the periodic interior end at its first Cauchy-horizon crossing?
- **OQ-106 (E129)**: does bulk-viscous entropy production in E129 (negative viscous pressure ⇒ lower w_eff) reproduce Tolman/Barrow–Dabrowski cycle growth, and at what entropy cost per cycle?
- **OQ-107 (E133)**: in a two-field ekpyrotic model, does the matter-phase scale-invariant ζ survive the ekpyrotic phase and E120's bounce, and what is the tensor-to-scalar ratio?
- **OQ-108 (E128b)**: in a dynamical effective (qOS-type) exterior, does classical influx enter through M in both terms (no DTR mass inflation, CL-178) or obey the effective NEC at r₋ (inflation)? Does the backreaction of the divergent test-field blueshift remain destructive in the first case?
- **OQ-109 (E137)**: does the semiclassical renormalised stress tensor diverge at the inner horizon of the effective exterior (as for RN-type Cauchy horizons), independently fixing N_survive = 0?
- **OQ-110 (C26-7)**: does an exterior with a degenerate inner horizon (κ₋ = 0, E110) admit a shell-free periodic interior, and does it avoid T3?
- **OQ-108 update (2026-12-07, CP27)**: moot for mass inflation. Both variants inflate (CL-178-ERR, CL-183). The physical influx sign remains relevant only to the direction of ṙ₋ (E146).
- **OQ-111 (E145)**: do Cao et al.'s eqs 3.19–3.24 approach the Cauchy horizon from the static-core side (as E145 predicts for M-in-both-terms influx)? Needs the paper (MS 60).
- **OQ-112 (E149)**: 4-D RSET (or a trace-anomaly approximation) in the dynamical effective exterior. Does it reproduce the 2-D e^(2B) scaling?
- **OQ-113 (E150)**: quantum nucleation rate of a false-vacuum bubble in the static core (r < r₋). Where does the nucleated bubble emerge, given the E128 tower?
- **OQ-114 (E147)**: why is the static inner-extremal exponent V^(3.1–3.4) rather than the triple-root approach value 3/2? Why does ∫κ_eff dv underestimate the moving case at large V?
- **OQ-115 (E152/C27-9)**: is there an effective interior whose shell-free exterior is inner-extremal (m′(r₋) = 1/2) and stays quasi-static under accretion?
- **OQ-114 RESOLVED (2026-12-07, CP28 E155)**: √V was pre-asymptotic; V^(3.1–3.4) was the remnant order-4 root of the toy; asymptotic law V^(1/p) (CL-185-ERR, CL-189).
- **OQ-116 (E157)**: a finite-thickness / inhomogeneous boundary layer (LTB or scalar gradient) taking p from −ρ_V to 0: can it embed CI18 ignition without negative energy or trapping?
- **OQ-117 (E156/H49)**: is there a causal, local-in-geometry trigger (e.g. compactness-triggered) that avoids trapping for M ≫ M_crit without violating energy conditions beyond the bounce?
- **OQ-118 (E157/H50)**: can a black-to-white transition inside a χ_b > 0.81 CI18 ball complete within Δv ≤ B_max/κ₋?
- **OQ-119 (E158/H51)**: is there any microscopic source for a σ < 0 wall consistent with quantum inequalities?
- **OQ-120 (E159)**: 4-D RSET on a dynamical bounce background through ε ~ 1 (supersedes the CP27 part of OQ-112 for the decision question).
- **OQ-121 (E161)**: does a LOCAL-density trigger (pressure-coupled shells) change M_crit relative to the mean-density LTB result?
- **OQ-122 (E168)**: does PRD 85 103527 evade Corollary T, and through which assumption?
- **OQ-123 (E163)**: global 5-point constraint residual for the 12 phantom solutions (not yet checked); dynamical evolution of thick layers through formation.
- **OQ-124 (E167)**: inhomogeneous engine with a causal (v ≤ 1) transition front: does the trapped outer region ever join the expanding core?
- **OQ-125 (E165)**: is a scalar sourced by the Karlhede invariant well-posed (hyperbolicity, Ostrogradsky)?
- **OQ-123 RESOLVED (CP30, E177)**: all 12 phantom solutions satisfy the constraint (max residual 2.5e-7). Dynamical evolution of thick layers remains open.
- **OQ-124 UPDATED (CP30)**: the causal-front premise is withdrawn (E171); the inhomogeneous engine is blocked by E173 (ill-posed matter) → OQ-126.
- **OQ-126 (E173)**: a well-posed, causal matter model for the spin–torsion bounce (Einstein–Cartan–Dirac spinors, independent spin fluid, or stiff bare matter per Prop H), with characteristic analysis first; then the smooth inhomogeneous collapse-to-ignition evolution.
- **OQ-127 (E172)**: distributed transitions with gravity on a dynamical spherical background; domain walls on re-entry into the Z₂-broken phase after the bounce.
- **OQ-128 (E175)**: McVittie / Schwarzschild–de Sitter / contracting-FRW collapse numerics (treated analytically only).
- **OQ-129 (E175)**: the Lemma W_c branch H_ext² ≥ H_in² + κ², thick-wall analogue in an LTB parent, and non-spherical extensions.
- **OQ-126 UPDATED (CP31)**: single-fluid replacements excluded by H+ (E181); microscopic ECD is hyperbolic but the 1+1 toy shows a finite-rate instability for the bounce sign → OQ-130.
- **OQ-130 (E182)**: 3+1 Einstein–Cartan–Dirac perturbations around a bounce; ensemble/correlation assumption behind ⟨J_A²⟩ ∝ −n²; constraint propagation; sign conventions (non-minimal couplings).
- **OQ-131 (E187)**: does any quantum inequality apply to negative-energy fluxes inside trapped regions near an inner horizon? (decides whether the L ≤ L_P window survives).
- **OQ-132 (E184/E185)**: can parent disturbances reach the child boundary under any admissible matching once inflation ends?
- **OQ-131 UPDATED (CP32)**: E193 shows E187 was a criteria incompatibility; Fewster–Roman 2003 (snippet) — no QI for null-averaged energy in 4-D Minkowski. Needs smeared null energy inequalities near an inner horizon (QGC coordination requested; QGC unavailable).
- **OQ-133 (E197)**: 3+1 Einstein–Cartan–Dirac perturbations with Fermi pressure and Jeans growth; axial vs scalar channel assignment; is the scalar rate bounded by m√(x−1)? (H32-1)
- **OQ-134 (E198)**: is the LQC Euclidean-phase k-unbounded growth physical or a perturbation-scheme artefact? (H32-3)
- **OQ-135 (E199)**: gravitating inhomogeneous vacuum transition with back-reacting metric; cause of the 0.68 kink exponent (H32-4); vacuum selection with inequivalent vacua (P2/P3 inconclusive).
- **OQ-136 (E200)**: full SdS causal analysis of class D shells (no static exterior) (H32-5).
- **OQ-131 UPDATED (CP33)**: needs smeared NEI near a qOS inner horizon (E206: the star crosses r₋ before bouncing); QGC still unavailable (MS 74).
- **OQ-134 NARROWED (CP33)**: E209 — DA elliptic/ill-posed; DM and HY UV-bounded. Open as H33-3 (does any anomaly-free, well-posed scheme give k-unbounded growth?).
- **OQ-135 PARTLY RESOLVED (CP33)**: E214 — the 0.62–0.68 exponent is a counting-time artefact (0.30 with KZ-proportional counting) but not robust (fixed delay 0.13, P1 F); larger runs H33-4. Inequivalent vacua: lighter-mass vacuum selected; mechanism H33-5.
- **OQ-136 RESOLVED (CP33)**: E210 — class D is D_p (finite-band, finite-duration bidirectional access).
- **OQ-137 (E217)**: derive a mapping from BH-origin (bounce) parameters to (n_s, r, f_NL, Ω_k); until then the hypothesis is untested (H33-6).
- **OQ-138 (E210)**: compute the returned energy through the D_p access band (H33-7).
- **OQ-135 NARROWED (CP34)**: E223–E225 — selection between degenerate inequivalent vacua is radiation-driven in 1+1 (H34-1); 3+1/gravitating version → OQ-139.
- **OQ-137 unchanged (CP34).**
- **OQ-139 (E223, H34-2/H34-3)**: 3+1 and gravitating environmental selection; geometric-ecology design registered (per-domain FRW from the domain's own vacuum energy; no added coupling), not run.
- **OQ-140 (E221, H34-4)**: what physical process, if any, drives an SdS black hole to δ ≪ 1 (near-Nariai access)?
- **OQ-141 (principal §5, H34-5)**: charged/rotating/superradiant evaporation laws in the q-classification; does any physical law give q < 3?
- **OQ-142 (E223 DAMP)**: damp radiation modes only (not wall motion) to separate radiation pressure from arrested coarsening.
- **OQ-142 RESOLVED (CP35)**: E232 — selection persists when only bulk radiation is removed (walls undamped); DAMP freeze was arrested coarsening.
- **OQ-139 UPDATED (CP35)**: 2D done (E233/E234: drift ∝ ΔP, critical radius σ/ΔP); 3D and gravitating open.
- **OQ-145 (E232, H35-1b)**: mechanism of radiation-free selection — wall-localised excitations (shape mode ω = 1.219 < m_L; one-sided band m_L < ω < m_H)? Test: remove wall-localised modes, keep translation.
- **OQ-146 (E235)**: Einstein–scalar (spherical or 3+1) simulation with constraint monitoring and Israel matching of competing domains.
- **OQ-147 (E230/E234)**: 3D lattice selection; quantum vs classical (cutoff-dependent) ΔP; interacting thermal masses; σ(T).
- **OQ-148 (E240)**: Hamma-type link–boson exchange model with conserved total charge (needs source text and QGC107–109).
- **OQ-145 RESOLVED (CP36)**: E247 — removing wall-localised excitations (REKINK) removes the residual selection; E246 — wobbling-wall recoil toward the heavy vacuum.
- **OQ-149 (E246/E247)**: split the wall-excitation channel into shape-mode recoil vs near-wall radiation pressure; control the sign of the initial wobble (E246 drift magnitude phase dependent).
- **OQ-150 (E245)**: normalisation of the graph-switch term (K vs K/N) and the large-N law for t*/K; physical justification of the switch term.
- **OQ-151 (E243e/E245d)**: fermion fragments under finite coupling for N ≥ 12 (needs a sign-aware reduction).
- **OQ-146 narrowed (CP36)**: thin-wall Israel junction done (E249); full Einstein–scalar evolution still open. **OQ-147 narrowed**: 3D lattice thermal pressure checked (E248c); quantum vs classical ΔP open.
- **OQ-149 RESOLVED (CP37)**: E256 — shape mode contributes ≈ 1/3 of residual selection; near-wall continuum ≈ 2/3; neither necessary nor sufficient.
- **OQ-150 narrowed (CP37)**: normalised t*_B saturates (10.43 at N = 20); asymptotics beyond N = 20 and the physical justification of the switch term open.
- **OQ-152 (E257)**: reflection-dominated walls — any admissible potential or bound-state structure with R > (k_L − k_H)/(k_L + k_H)? Nonlinear packets.
- **OQ-153 (E258)**: heavy-disc collapse lengthened by excitation; phase/amplitude scan; 3D counterpart.
- **OQ-154 (E255)**: dynamics beyond the symmetric sector; finite-size scaling of connected-start memory.
- **OQ-150 narrowed (CP38)**: under normalisation the ground geometry is Ewens(½) (P_conn ∝ N^(−1/2)); the remaining question is purely dynamical (lifetimes beyond the t² regime).
- **OQ-152 narrowed (CP38 E275)**: yes for a designed three-vacuum wall (R = 1 band); open for the DNUM two-vacuum wall and for a below-threshold control that behaves ordinarily.
- **OQ-155 (E264c)**: prove ‖A²C_N‖/N² → √3 (or any uniform bound) rigorously; finite-time fragmentation beyond Taylor order.
- **OQ-156 (E267/E268)**: an *intrinsic* locality notion that permits topology change without merges at infinite distance — does one exist? Constructive k*(N) bounds for N ≤ 64 (not produced).
- **OQ-157 (E269)**: any common Hamiltonian in which macroscopic separation forms and then persists (none observed at N = 128 under Bg(3)).
- **OQ-158 (E272)**: quantum/thermal dynamics on higher-valence graphs; does combinatorial protection (k_min ∝ L or N) survive dynamics?
- **OQ-159 (E280)**: self-consistent expansion (Friedmann back-reaction, thermal bath) with resolution beyond a = 2; small-H non-monotonicity.
- **OQ-158 narrowed (CP39 E283/E284)**: combinatorial k_min = N^((d−1)/d) proved for tori; small-N exact dynamics show no dynamical protection. Remaining: N ≥ 16 regular-graph dynamics beyond the symmetric sector.
- **OQ-160 (E287)**: is the E_loc torus kinetically inaccessible (glass) or entropically disfavoured against fragmented zero-energy unions?
- **OQ-161 (E286)**: an intrinsic (graph-distance) length-dependent switch rate — does it give formation, connectivity and a sharp long-wavelength spectrum together?
- **OQ-162 (E288)**: pin the composite-wall plateau mode; then an ensemble selection run with reflective walls.
- **OQ-163 (E289)**: self-consistent Einstein–radiation–shell static solutions and stability (Tolman interior + Israel junction).
- **OQ-164 (E290)**: separate heating from selection in cycles (heat-matched static control; exact discrete energy).
- **OQ-160 resolved in part (CP40 E293)**: the E_loc torus is thermodynamically a minority among zero-energy states for N ≥ 64 (exact census). Kinetics also hinder it (no E = 0 at N = 50 despite P₁ = 0.67; hysteresis). Open: whether a cluster or loop move (beyond 2-switches) removes the kinetic barrier.
- **OQ-161 answered for the tested kernel (CP40 E294)**: reversible distance suppression preserves the ensemble and delays collapse; metric survives only where moves stop; no formation.
- **OQ-162 (CP40 E295)**: pinning by a fourth term fails logarithmically; open: a pin that fixes width without freezing the wall; ensemble selection with reflective walls still not attempted.
- **OQ-163 answered (CP40 E296)**: radially stable static GR radiation shells exist to 2M/R ≈ 0.51 for an idealised membrane. New **OQ-165**: nonradial stability; a material (not membrane) wall; whether any physical leakage path reaches a horizon.
- **OQ-164 answered (CP40 E297)**: beyond-heating effect in at most 1 arm; new **OQ-166**: dt/2 ensemble rerun to test robustness of the C200_19 effect.
- **OQ-167 (CP40 E299)**: back-reaction of extracted work on a self-consistent Friedmann background.
- **OQ-168 (CP40 E301)**: a protection mechanism that does not act by reducing the move rate (every tested geometric suppression slows annealing as much as collapse).
- **OQ-167 answered negatively (CP41 E306)**: with full back-reaction and classical modes, the oscillating background gives no measurable transfer at H/m ≤ 0.16. New **OQ-169**: quantum (Bogoliubov) production and its back-reaction; **OQ-170**: H/m ≈ 1 and resonant massive χ through gravity only.
- **OQ-171 (CP41 E311)**: a material (elastic, emissive, creeping) shell film; the elastic breathing mode raises the mapped power to ~0.16 W/kg at 2000 K.
- **OQ-172 (CP41)**: non-spherical driven shells and cylindrical/rotating sources — the only routes past Birkhoff for an exterior gravitational signal.
- **OQ-173 (CP41)**: Blandford–Znajek computed rather than recalled.
- **OQ-174 (CP41)**: multi-flyby tours as the one engineerable gravitational energy channel (Δv per year vs chemical/electric).
- **OQ-168 still open (CP41 E303)**: accepted-move matching shows no structural protection from distance suppression. **OQ-175**: a move-rate-neutral protection mechanism.
- **OQ-166 answered (CP41 E302)**: the C200_19 effect is dt-robust (−0.044 ± 0.008 at dt/2). Open: its dependence on amplitude and period (proposed E322).
- **OQ-174 partly answered (CP42 E320)**: tours give large Δv to reused mass; payload boarding dominates. **OQ-176**: momentum-exchange tethers to supply cycler boarding Δv with a balanced momentum bank.
- **OQ-177 (CP42)**: computed (OML) current collection for a Jovian EDT.
- **OQ-178 (CP42)**: closed-form Rayleigh onset threshold and η ∝ A for the heat-driven shell.
- **OQ-179 (CP42)**: SGL imaging S/N with corona and pointing (30 pc exoplanet).
- **OQ-180 (CP42)**: theory of the friction channel: why a zero-mean H(t)φ̇ slows domain conversion; sign and size of the friction work.
- **OQ-181 (CP42)**: the period window (strong 150–250, weak 100 and 400) and measurement-phase dependence.
- **OQ-182 (CP42)**: does the friction effect survive in 2D?
- **OQ-183 (CP43)**: theory of the parametric friction effect: why time-modulated friction (either net sign) slows domain conversion and why phase matters (FRICTION_ONLY −0.067 vs FRIC_NEG −0.025).
- **OQ-184 (CP43)**: stability of the tether co-orbital equilibrium with J2, Io eccentricity, the Laplace resonance; Europa/Ganymede/Callisto as sinks (higher 1 − n/Ω, weaker B).
- **OQ-185 (CP43)**: realistic current collection (OML) and thermal/radiation budget at the co-orbital point ≈ 170 000 km ahead of Io.
- **OQ-186 (CP43)**: SGL extended-source imaging with solar-corona noise; station-keeping requirement as distinct from PSF scale (PRS42).
- **OQ-180 update (CP43)**: net-energy-removal explanation falsified (H43-3 F); see OQ-183.
- **OQ-175 still open**: no move-rate-neutral protection mechanism found; CP42 slowing is kinetics.
- **OQ-187 (CP44)**: theory of the tether co-orbital libration–eccentricity coupling: why the current schedule I ∝ r² (β = −1) confines the equilibrium while β ≥ 0 drives Io impact at higher thrust; robustness over initial conditions, > 5 yr, and with OML (not ideal) current.
- **OQ-188 (CP44)**: lower bound on tape thickness (micrometeoroid and radiation survivability, manufacture, deployment): OML specific power keeps rising below 10 μm.
- **OQ-189 (CP44)**: collective back-reaction of a tether fleet on the Io torus and Alfvén wings at ≥ 10 % of the flux-tube current; the scale at which craft shield one another.
- **OQ-190 (CP44)**: Track B: why the odd (phase-sensitive) response is non-perturbative while the even part scales as amplitude²; amplitude scan; does the −¼H² Liouville term alone reproduce the rectified part?
- **OQ-191 (CP44)**: comparison with QGC nonadiabatic-bounce particle creation awaits the QGC findings (MS 84); shared mathematics only (F5), no cross-validation.
- **OQ-184 update (CP44)**: answered in part: passive equilibrium unstable in the fuller model (H44-1 F); scheduled-current remedy post hoc (CL-320).
- **OQ-185 update (CP44)**: answered in part by E348 (CL-321).
- **OQ-183 update (CP44)**: narrowed by E351 (CL-324/325); see OQ-190.
