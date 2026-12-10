# Open-question inventory — Directive 14 Addendum B item 14 (created 2026-12-05, CLAUDE-DNUM CP08)

Complements `OPEN_QUESTIONS.md` (the historical OQ list). Tracks: **A** gravitational infrastructure and astrophysics ·
**B** RCE · **C** foundational. Tractability: **MT** mathematically tractable · **CT** computationally tractable · **EA**
experimentally accessible (analogue) · **OT** observationally testable · **SP** currently speculative. Priority = scientific
value × tractability, ranked 1 (highest) to 3. "Result" cites the experiment that answered it, where one did.

| ID | Tr | Precise question | Class | Pri | Status / result | Next step |
|---|---|---|---|---|---|---|
| Q01 | B | Can a slow-clock client gain anything over ideal local suspension (duty cycle 1/D) when using far hardware? | MT | 1 | **Answered (negative):** never more; equal only when latency/job time → 0 (E31-B) | Look for prior statements in L10–L13 |
| Q02 | B | Does any static region run clocks faster than the asymptotic frame? | MT | 1 | **Answered (no)** under the strong energy condition: the static lapse is subharmonic, so N ≤ 1 (maximum principle) | Quantify cosmological underdensity exceptions (~10⁻⁵) |
| Q03 | B | What does each route to clock ratio D cost per kg of hardware? | MT | 1 | **Answered:** static shell D ≤ 2.24; stable Schwarzschild orbit D ≤ 1.41; unstable orbits cost (D/3 − 1)mc² roughly; SR costs (D−1)mc²; Kerr ISCO releases energy, D ≤ 10.8 at a = 0.998 (E31-A) | Kerr non-equatorial and plunging-orbit variants |
| Q04 | B | Which workloads benefit from clock separation? | CT | 1 | **Answered:** only batch jobs with job time ≫ round trip, and only around stellar-mass holes (round trip 0.1 s); speed-up > 1 needs job time > t_rt/(D − 1): around Sgr A* (12 h round trip) that is > 1.2 h at D = 10.8 and > 12 h at D = 2 (E31-B) | Workload traces with dependency graphs |
| Q05 | B | How autonomous must the fast side be? | MT+CT | 1 | **Answered:** autonomy ratio ≥ D (uplink starvation); direct feedback loses stability at λ(D h_c + τ) ≈ 0.9, while autonomous control is unaffected across D = 1–30 (E31-C, D) | Add Kerr channel, plasma scattering, error correction |
| Q06 | B/C | Is slow-clock preservation better than cooling and shielding? | MT | 1 | **Answered (no, except narrow cases):** intrinsic rates fall by 1/D (≤ 10.8), but external photon dose per coordinate time rises about ∝ D, and cooling gives 10⁴–10⁴⁸ (Arrhenius) (E31-E) | List processes immune to cooling (radioactive, tunnelling) |
| Q07 | B | Can synthetic micro holes form clock domains? | MT | 1 | **Answered (no):** ≥ 0.4–800 M☉ for 1 µm–1 m hardware at 10⁴ m s⁻² tidal tolerance (E32) | — |
| Q08 | B/A | Is there a useful optimum mass for a synthetic hole as an energy converter? | MT | 1 | **Answered:** M_bal = 3.8×10¹⁰ kg, 2.4×10¹¹ W per hole, Eddington-capped at 6.32 W kg⁻¹ (E32) | Feeding cross-section problem (Q09) |
| Q09 | B/A | Can a micro hole be fed or positioned at all? | MT | 2 | **Partly:** EM positioning needs M ≳ 2×10²¹ kg even at 10⁻⁶ m s⁻² and the Schwinger field (E32). Feeding geometry is open | Gravitational-tractor and dense-beam feeding |
| Q10 | B | Is decoding the hole-as-processor output tractable? | MT | 3 | Literature (Harlow–Hayden, unchecked): exponentially hard | Check reference |
| Q11 | A | Do orbiting radiators beat static ones for shadow cooling? | CT | 1 | **Answered (no):** at r = 6 the Killing-energy captured falls 0.146 → 0.102, and background absorbed rises 1.92 → 2.80 × far value (E34-A). Orbits only remove the hover cost | Kerr prograde/retrograde orbits |
| Q12 | A/C | Can gravitational concealment explain waste-heat silence? | MT+CT | 1 | **Answered (mostly no):** the ceiling 4σT⁴⟨A_sh⟩ is ≤ 3×10¹⁷ W for stellar holes and 6×10²⁸ W for Sgr A* at 3000 K. Upper bounds on N loosen by ≤ 1.09× (99th percentile 1.04×) under realistic host mixes; ≤ 49× only if all civilisations sit at a 4×10¹⁰ M☉ hole with 3000 K radiators (E33) | Use real survey selection functions |
| Q13 | C | How much does silence tell us? | MT | 2 | **Answered (model):** 0.1–1 bit about log N under log-uniform priors (E33-C) | Combine several surveys |
| Q14 | A | Is fuel delivery, not extraction, the binding constraint near holes? | CT | 1 | **Supported:** Bondi supply onto a 10 M☉ hole in the warm ISM gives ~10²⁴ W (Eddington ratio 10⁻⁸). TDE-averaged supply at an SMBH is 10³³–10³⁵ W (E34-B) | Engineered delivery cost |
| Q15 | A | Encounter and replacement timescales in nested networks? | CT | 2 | Close encounters (1 AU) every ~4×10⁷ yr per object; 100 AU every ~10⁴ yr in a 10⁶ pc⁻³ cusp (E34-B); GW timescales in E27 | N-body for rings + cusp |
| Q16 | A | Enshrouded and super-Eddington environments for H35 | CT | 2 | Open (OQ-37) | Radiative-transfer model |
| Q17 | A | Superradiance and BZ efficiency recomputation | MT | 2 | Open | Literature formula check + recompute |
| Q18 | A | H34 vs WORK H24 | CT | 2 | **Blocked:** WORK data not in this repository | Needs artifacts |
| Q19 | A/C | Can industrialisation *increase* detectability? | MT | 2 | Implied by Q12: any power above the ceiling is radiated, often hotter and more concentrated than starlight | Spectral signatures |
| Q20 | C | Is entropy management or energy acquisition the binding constraint? | MT | 1 | **Evidence:** at every host the sink (∝ M²T⁴) binds before the stock (E29-C, E33-A) | General statement for non-BH systems |
| Q21 | C | Kardashev alternatives: can equal-power civilisations differ greatly in computation? | MT | 2 | Partial: Landauer–Tolman sets bits/s ≤ P∞/(kT∞ ln2), so computation per watt depends on T_reject (E27 I1) | Formalise a multi-axis index |
| Q22 | C | Nested-universe propositions: which are falsifiable? | SP→OT | 3 | Not executed; literature review needed (Smolin, Popławski, bounce cosmologies; unchecked) | Separate track; do not couple to GR results |
| Q23 | C | Information "present but inaccessible" — a precise definition? | MT | 2 | Not executed. Candidate: mutual information between region and observer's causal past = 0 while the global state is pure | Toy models with horizons |
| Q24 | B | Analogue tests of clock-domain architectures | EA | 3 | Not executed. An asynchronous-clock testbed reproduces only the scheduling and latency, not gravity | Specify the testbed |
| Q25 | C | Is there a hierarchy of control (materials → … → geometry)? | SP | 3 | Not executed. E31/E32 suggest geometry control is the costliest by many orders | — |

## CP10 status updates (2026-12-05, Directive 15)
| ID | Update |
|---|---|
| Q01 | Extended to active clients (E36): equivalence with underclocking; dilation unique only for non-underclockable clients, never selective |
| Q03 | Revised (E36-E): bound-unstable Kerr orbits give D ≤ 43 (a = 0.998) with energy release; gravitational cavities D ≤ 5 (DEC) without a hole (E42-A) |
| Q11 | Kerr (E40-A): orbiting radiators still capture less than static/ZAMO; ergoregion emitters capture negative-energy photons |
| Q12 | Narrowed (E38): the ceiling bounds capture, not camouflage; camouflage ceilings are 10⁷–10¹³ times higher in hostile nuclei |
| Q16 | Executed at screening level (E38): enshrouded, super-Eddington and jet environments |
| Q17 | Ledger (E39) with literature efficiencies (superradiance, Penrose, MAD); full BZ recomputation still open |
| Q18 | WORK H24 rule applied to H34 analytically (E39-E); WORK numerical surfaces still unavailable |
| Q22 | Started (E44): explicit OS + Einstein–Cartan model with inheritance constraints and falsification criteria |
| Q24 | Partly: E37 gives the latency/allocation structure an asynchronous testbed would need to reproduce |

### CP11 updates
| Q | Update |
|---|---|
| Q12 | E45: spectral degeneracy is host-dependent; spatial/temporal channels break it in dusty and AGN hosts (if resolved / reverberating) |
| Q17 | E49-A: radiative Penrose ledger closed (first law per photon); extraction ≤ 0.34 per local joule, delivered as orbital energy |
| Q22 | E51: curvature inheritance identity; rotation obstruction; production required for stellar parents |

### CP12 updates
| Q | Update |
|---|---|
| OQ-51/OQ-57 | E52: collective radial stability solved (Birkhoff decoupling); non-radial open |
| OQ-55 | E57: cycle closed at ledger level (reservoir, first law, heat-sink identity); conversion hardware still not modelled |
| OQ-54 | E58: anisotropy fine-tuning quantified; rotating model + inner horizon still open |
| Q17 | E57: Penrose with photon-fate checks reproduces the 0.207 limit |

## CP13 status updates (2026-12-05, Directive 18)
| Q | Update |
|---|---|
| OQ-51 | Numerically matches relayed Idrissov value to 8 s.f.; CL-72 reclassified; text unread → OQ-62 |
| OQ-57 | E60: Newtonian non-radial answered (fluid unstable; rigidity thresholds); relativistic → OQ-63 |
| OQ-59 | E65: drag, GW and thermal terms estimated; thermal load dominates |
| OQ-60 | E64: SGL economics for one target; many targets → OQ-67 |
| OQ-61 | E66: shear damping routes quantified; none available within their own validity → OQ-68 |
| OQ-58 | Still blocked (network) → OQ-66 |

## CP14 status updates (2026-12-05, Directive 19)
| Q | Update |
|---|---|
| OQ-62 | Resolved for the radial criterion: eq. 33 (relayed) matches E52 to 1.4e-7 |
| OQ-63 | Local relativistic dispersion and elastic estimate (E68); global → OQ-71 |
| OQ-64 | (1+w) bound proved; DEC exponent conjecture → OQ-70 |
| OQ-66 | Still blocked; hot-end artefact found → OQ-72 |
| OQ-67 | Multi-target crossover ~5e6 (E72) |
| OQ-68 | Open (relativistic spin → shear); mechanism comparison E73 |
| OQ-89 | Bounds 0.354 ≤ κ ≤ 0.570 (E87); open |
| OQ-90 | Closed (E86, CL-135) |
| OQ-91 | Stiff-family radial stability (E88); rest open → OQ-92 |
| OQ-88 | Family proof (E96 D) |
| OQ-89 | 0.354–0.497 (E94) |
| OQ-91 | Stiff modes resolved; shells; clusters (E95) |

## CP21 status updates (2026-12-06, Verification Order 06)
| Q | Update |
|---|---|
| OQ-89 | Single-shell 4/(5 ln 5) proved; hybrid search E104; collective-stability restriction κ ≥ 0.773 (E105) |
| OQ-95 | Inflow requirement ~2e-15 Eddington (E106); EHT occultation constraint (E108); → OQ-99, OQ-100 |
| OQ-96 | Partially advanced (E110); → OQ-98 |
| OQ-97 | New (E103) |
| OQ-98 | New (E110) |
| OQ-99 | New (E106) |
| OQ-100 | New (E108) |
| OQ-89 | Proved for vacuum-separated shell towers (E112, CL-164); continuous/hybrid open (E104) |
