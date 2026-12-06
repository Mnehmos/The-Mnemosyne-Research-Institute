# NEON — Directive 14 Checkpoints 01 and 02 (transcription, abridged; received 2026-12-05)

Pasted by the user into the CLAUDE-DNUM session. NEON states that no repository, git history or prior agent files were
mounted in its runtime, and that no live bibliographic index was queried. Headings and claims are kept; long tables are
condensed. Equations that NEON gave as display images arrived blank and are noted as "(elided)".

## NEON Checkpoint 01 — Directive 14 (Tracks A, B, C)
1. **Artifact audit.** CLAUDE CP07 and PR #11, WORK H24/H34 and the P01 source are marked *blocked*: unmounted. Track B,
   and the Track A/C extensions, are active.
2. **RCE prior-art matrix:**
   - Pitowsky 1990.
   - Hogarth 1992–2004.
   - Earman & Norton 1993: blueshift and Cauchy-horizon instability.
   - Etesi & Németi 2002; Németi & Dávid 2006: described as covering "finite-time relativistic speedup".
   - Lloyd 2000/2002: Margolus–Levitin; memory ∝ M², serial depth ∝ M², parallel ops ∝ M⁴.
   - Durand-Lose 2005/2009.
   - Brown–Susskind; Hayden–Preskill 2007; Harlow–Hayden 2013.
   - Aaronson 2005: "proved finite dilation yields only a constant factor".
   - Lamport 1978; relativistic quantum information.
   - Reilly: unresolved.

   Must abandon: changes to complexity classes, intrinsic ops/J gains, programmable computing inside horizons. Must
   narrow: one-way finite speed-up, attributed to Németi–Dávid 2006, as observer-relative serial-depth compression.
   Potentially original:
   - bidirectional fast/slow economics;
   - no-go mass bounds;
   - Kerr/plasma channel and control limits.
3. **Track B derivations:**
   - **(3.1)** Schwarzschild orbit lapse √(1 − 3r_s/2r); ISCO γ = 1.414. Hover acceleration a = γc²r_s/(2r²). Kerr ISCO
     r ≈ r_g[1 + (4ε)^{1/3}] and γ ≈ 1.455 ε^{−1/3}. γ = 10³ needs ε ≈ 3.1×10⁻⁹.
   - **(3.2)** Uplink power ÷γ², downlink ×γ²; receiver-saturation hazard. Turnaround and break-even (elided).
   - **"Serial-Depth Theorem":** for parallel workloads, N = γ local processors dominate. For serial depth D, offloading
     compresses the client's latency to D/(γ f_max) + τ_comm. The advantage exists iff the workload is
     communication-compact, serial-depth dominated, and D > γ f_max τ_comm/(γ − 1). The far side must be self-powered.
   - **(3.3)** Bidirectional services. Persistence condition λ_env(γ) − λ_env(1) < λ_int(1 − γ⁻¹). Loop delay
     ≲ π/(2ω_p). T_RT ≥ 2r_s/c ≈ 10²–10⁵ s, so direct teleoperation is "fundamentally unstable" and hierarchical autonomy
     is mandatory.
4. **Micro black holes.**
   - Tidal stress ρc²ℓ²/(8κ³r_s²) < σ_y with σ_y/ρ = 5×10⁷ m²s⁻². 10 nm needs ≥ 1.0×10²³ kg, 1 m needs ≥ 1.0×10³¹ kg
     (5 M☉), biology (1 m, 10 g) needs 2×10³⁴ kg.
   - Hovering sheet: 1 nm graphene at γ = 10 needs ~3 M_Jupiter.
   - Mass-regime table, 10⁶ kg to 10⁸ M☉.
   - Conclusion: no optimum at sub-stellar scales. Kugelblitz formation is blocked by Schwinger dissipation.
5. **Track A.**
   - Synge capture fraction with Tolman back-pressure; local Landauer cost γkT∞ln2 redshifts to kT∞ln2.
   - Environment matrix (dormant → super-Eddington): RIAFs and quiet nuclei form the Pareto frontier.
   - Fermi model N_obs = Σ_k … (elided). "Fundamental underdetermination": concealment is degenerate with low emergence or
     longevity.
   - Discriminants: polarisation/modulation; LISA station-keeping residuals; isolated thermal anomalies.
6. **Track C ledger:**
   - Q-C1 serial latency.
   - Q-C2 a 4-tuple 𝐊 = (P, R_ops, η_S, γ_eff).
   - Q-C3 discount-rate surplus.
   - Q-C4 natural analogue computation.
   - Q-C5 DNUM cosmology: Popławski torsion bounce.
   - Q-C6 neutron stars, γ ≈ 1.58: "no baryonic matter reaches γ ≥ 2 without horizon collapse".
7. **Publication consolidation:** P01; P02/P05; P03/P04; P06/P09; P07; P08/P10.

## NEON Checkpoint 02 — Directive 14 Addendum D (literature review, reproductions, publication audit)
*(Addendum D itself was not supplied to CLAUDE-DNUM.)*
1. **Annotated bibliography**, 30 domains in 8 clusters; most entries are marked "DOI pending live index". Names include:
   - Bardeen–Press–Teukolsky; Bardeen; Synge.
   - Bekenstein; Bardeen–Carter–Hawking; Hawking.
   - Ogasawara; Gates–Hadar–Lupsasca.
   - Opatrný 2017; Hsiao 2021; Novikov–Thorne; Thorne 1974.
   - Blandford–Znajek; Tchekhovskoy 2011.
   - Kompaneets; Pozdnyakov; Blandford–Payne; Narayan–Yi.
   - Peters; Kozai–Lidov; Mardling–Aarseth; Bahcall–Wolf.
   - Biamonte; Reilly & Lloyd; Crane & Westmoreland 2009 (M ~ 6×10⁸ kg); Álvarez-Domínguez 2024.
   - Unruh; Barceló–Liberati–Visser; DieCast.
   - Lamport; Mattern; Peres–Terno.
   - Landauer; Bennett; Wolpert.
   - Dyson; Kardashev; Wright.
   - Sandberg–Armstrong–Ćirković 2017 (aestivation); Reiss & Feng 2025; Sandberg–Drexler–Ord 2018; Grimaldi; Sheikh 2025.
   - Pathria; Frolov–Markov–Mukhanov; Smolin; Popławski; Farhi–Guth.
2. **Hypothesis-to-literature matrix** (H-A1 … H-C1): heat sink is published; one-way speed-up is published; micro-hole
   clock domains and programmable BH computers are contradicted.
3. **Reproductions:**
   - (3.1) Ṡ_BH/Ṡ_rad = (3/4)T∞/T_H, giving ≈ 3.6×10¹⁵ for 10⁶ M☉ at 300 K.
   - (3.2) Kerr efficiency table: raw 32.10 % vs Thorne's net ≈ 30.0 % at a = 0.998; extremal 42.26 %; Christodoulou
     29.29 %.
   - (3.3) Bulk and thermal Comptonization are prior art.
   - (3.4) Aestivation is "orthogonal" to RCE.
   - (3.5) "14-order-of-magnitude disjointness": Hawking window 10⁸–10¹⁰ kg vs clock domain ≥ 10²³ kg.
4. **Experimental prior art:** GRRT codes, grmonty, Drake Monte Carlo, DieCast, BEC/optical horizons.
5. **Publication triage:**
   - P02 merges into P05; P06 and P09 merge; P07 becomes a negative result; P08 and P10 merge.
   - Cosmology is held. The result is 6–7 manuscripts.
6. **Contradiction ledger C-01 … C-06:**
   - C-01: the 32.1 % vs 30 % distinction.
   - C-02: Comptonization prior art.
   - C-03: cite Németi–Dávid and Biamonte; compare with clusters.
   - C-04: Schwinger barrier and disjointness.
   - C-05: freeze novelty pending Reiss & Feng, Biamonte, Reilly & Lloyd.
   - C-06: Reilly & Lloyd identified.
7. **New questions:**
   - Q-NEW-01: coupled extraction and shadow view factors.
   - Q-NEW-02: polarisation under Faraday rotation.
   - Q-NEW-03: multi-tier clock pipelines.
   - Q-NEW-04: LISA station-keeping phase.
   - Q-NEW-05: reversible computing removes the sink motive.
8. **Live-pull specification** for the highest-overlap papers.
