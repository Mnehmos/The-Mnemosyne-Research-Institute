# C10 — Audit of the negative results, new principles and self-errata (Directive 15; 2026-12-05)

Evidence: E36–E44 (`DATA/E36…E44*.json`), earlier CL entries. Classes used below:
- **U**: universal theorem within a stated theory (fails only if the theory or its explicit hypotheses fail).
- **C**: conditional engineering exclusion (fails if a named resource, material or architecture changes).
- **M**: model-dependent (fails if priors or environment inputs change).

## C10-1 · Negative results, classified (Directive 15 item 1)

| # | Negative result | Class | Exact assumptions / domain | Observer, time coordinate | Fails if … (counterexample or alternative) |
|---|---|---|---|---|---|
| N1 | One-way clock-domain speed-up ≤ D and never beats ideal suspension (CL-43) | **U** for suspendable clients | Client at clock ratio D to the remote processor; ideal, free suspension or uniform underclocking available | Client proper time vs remote proper time | The client can neither suspend nor uniformly underclock (biology). Then dilation is the *unique* uniform time-scaling (E36-B), but it is non-selective: the whole external universe speeds up by D, not just the computer |
| N2 | No static region runs clocks faster than infinity (CL-44) | **U** | Static, asymptotically flat, strong energy condition (lapse subharmonic) | Static lapse vs infinity | Non-static spacetimes; SEC violation (Λ-dominated or exotic matter); cosmological underdensities (~10⁻⁵); spacetimes without a flat asymptotic reference |
| N3 | Route costs to D: static shell D ≤ 2.236, stable orbit ≤ 1.414, Kerr ISCO 10.8 "the only energy-releasing route" (CL-45) | **C** — **partly wrong, see C10-3** | The 2.236 holds for a *light* test shell holding its own weight around a hole (DEC) | Coordinate time at infinity | Bound-but-unstable Kerr orbits release energy and reach D = 43 (a = 0.998) and 185 (a = 0.9999) (E36-E). Self-gravitating cavities reach D ≤ 5 (DEC) with no hole (E42-A) |
| N4 | Direct feedback across clock domains is unstable; autonomy ≥ D (CL-46, CL-57) | **C** | Static-gain control of an unstable plant; λτ < 1 | Fast-side proper time | Predictor or model-based controllers (robustness ∝ e^{−λτ}); intermediate supervisors help by only 1–4 % around SMBHs (E37-C) |
| N5 | Slow-clock preservation is worse than cooling and shielding (CL-47) | **C** | Isotropic external background; Arrhenius-type processes | Coordinate time | Processes immune to cooling (radioactive decay, tunnelling), and a cavity shielded inside a massive shell (E42-A) |
| N6 | Micro holes cannot host hardware clock domains (CL-48) | **C** (tidal) → **U** at nuclear scale | Conventional self-supported hardware in free fall near the hole; σ/ρ ≤ 5×10⁷ m² s⁻² | Proper acceleration across the hardware | Tidal-free alternatives without a hole: gravitational cavities (E42-A). At femtometre scale the required 10¹²–10¹³ kg hole irradiates the hardware at 10³³–10³⁶ W m⁻² (E42-B): excluded on any material grounds |
| N7 | EM positioning of a hole needs ≥ 2×10²¹ kg (CL-50) | **C** | EM forces on the hole's charge, limited by Schwinger discharge | — | Gravitational tractors; positioning by accretion momentum |
| N8 | Concealable power ≤ 4σT⁴⟨A_sh⟩ (CL-51) | **U** for *capture* | Geometric optics; radiators at T; hole shadow area | Energy at infinity | It is not a bound on *concealment*. Camouflage ceilings exceed it by 10⁷–10¹³ in hostile nuclei (E38-A) |
| N9 | Concealment loosens bounds on N by ≤ 1.09× (CL-52) | **M** — **narrowed, see C10-3** | Capture-only concealment; E33 host mix | — | Camouflage in active or dusty nuclei, and flexible natural-SED models (E38-B) |
| N10 | Orbiting radiators capture less waste heat than static ones (CL-53) | **C** (Schwarzschild) → confirmed in Kerr | Isotropic emission in the radiator frame | Killing energy | Inside the ergoregion, emission includes negative-energy photons that the hole captures (E40-A). Orbits only remove the hover cost |
| N11 | A 1 rad LISA station-keeping signature costs ≥ 1.8×10³³ W (CL-59) | **C** | Photon rocket | Coordinate time | Any mechanism must exchange ≥ δ·L_GW ≥ 5.8×10³² W (E41). Non-dissipative gravitational exchange with a partner mass emits no light, but mimics natural resonances |
| N12 | P01 capture bounds (Theorems 1–2) | **U** | Geodesic optics in Kerr; no plasma, no wave effects | Energy at infinity | Plasma refraction, diffraction at λ ≳ r_g, stimulated or superradiant scattering |
| N13 | Light-only kugelblitze cannot form (lit L21) | **C** (contested) | Schwinger dissipation in the formation region | — | Page 2025: rapidly changing influx evades it in idealised processes (L22) |
| N14 | No cooling advantage in RIAFs with selective radiators (E29) | **M** | Assumed environment SEDs | — | Different SEDs, or including camouflage rather than cooling |
| N15 | Programmable black-hole computers excluded (lit) | **C** | Decoding Hawking radiation is exponentially hard (L14, unchecked) | — | Partial or approximate decoding tasks |

**Rule applied:** no entry above is promoted to a universal prohibition unless its class is U, and every U entry names the
hypothesis whose failure defeats it.

## C10-2 · New principles and results (Directive 15 items 2–10)
1. **Time-scaling equivalence (E36-A, B).**
   - *Equivalence:* for an active client, gravitational dilation, uniform underclocking and fine-grained suspension give
     identical experienced cycle times, (t_job + t_rt)/D + t_think.
   - *Difference:* only the gap structure and external throughput differ; the latter falls by D in every case.
   - *Where dilation is unique:* the only uniform, gap-free slow-down for systems that cannot underclock (biology).
   - *Limits:* it is never selective; the whole external universe speeds up, not just the computer.
   - *Cost:* SR flight costs (D−1)c² per kg. Orbital relocation costs only transport, ~4.5×10¹² J kg⁻¹ to the Galactic
     Centre at 0.01c.
2. **Bound-unstable dilation (E36-E).**
   - *Range:* prograde Kerr circular orbits between r_mb and r_ISCO have E < 1, so placement releases energy, and reach:
     - D = 5.8 at a = 0.9;
     - D = 43 at a = 0.998;
     - D = 185 at a = 0.9999.
   - *Price:* active control, not energy. The instability e-folds no faster than 12 min (a = 0.998) to 51 min
     (a = 0.9999) of coordinate time at Sgr A*.
   - *Checks:* the Schwarzschild limits (r_mb = 4, D = 2) and an analytic Lyapunov exponent derived here are reproduced.
3. **Ratio emulation (E37).**
   - *Claim:* a multi-tier clock network can be emulated by two nodes plus local underclocking, with two exceptions.
     - **Latency:** all clock ratios lie within a few r_g, so intermediate tiers cut the client round trip by 40–272×
       against a far node.
     - **Non-scalable members:** biology, or archives with fixed decay rates, need physically distinct D bands at once.
       A two-node system serves at most two.
   - *Not an advantage:* mid-tier supervisors barely reduce the far node's autonomy demand (1–4 %).
4. **Capture vs camouflage vs attribution (E38).**
   - *Ceilings:* camouflage ceilings (3σ of band luminosity uncertainty) are 10³² W (quiet) to 4×10³⁷ W (dusty
     nucleus). That is 10⁷–10¹³ times the capture ceiling at 300 K.
   - *Survival window:* a 300 K radiator survives outside R_min = 0.07–2 pc. It remains unresolved at JWST resolution
     for hosts beyond 0.05–1.5 Mpc.
   - *Spectral identifiability* depends on prior knowledge of the natural SED. The detection threshold x_min is:
     - fixed template: 0.1–13 %;
     - torus with fixed temperature range: 0.2–46 %;
     - flexible torus or torus + dust shell: never (x = 0.6 still unidentified).
   - **Hostile environments do reduce technological identifiability while raising escaping radiation.**
5. **Kerr radiators and returning radiation (E40).**
   - *Ordering:* across a = 0–0.998, orbiting radiators capture less waste heat than static or ZAMO ones, and every gain
     in capture comes with blue-shifted background heating (Figure, panel c).
   - *Ergoregion effect:* at the a = 0.998 ISCO, 17 % of a radiator's photons have negative Killing energy and are all
     captured. This is a radiative Penrose effect; novelty unknown.
   - *Returning radiation:* in a Schwarzschild thin disk, 1.65 % of the Killing output returns to the disk (OQ-44
     partly answered). The direct capture of 0.30 % plus 0.36 % crossing inside the ISCO brackets E35's 0.42 %.
6. **Energy ledger (E39).**
   - *Spin-up:* reproduces Bardeen's spin-up (M/M₀ = 2.202 at a = 0.998).
   - *Per-kg yields:* binding, escaping, collected and useful energy per kg (useful ≈ 0.076 at a = 0.998 with 50 % sky
     coverage and half-Carnot conversion; radiators 2.2×10⁻³ m² per useful W at 300 K).
   - *Reservoir and depletion:* rotational reservoir 27 % of M at a = 0.998; MAD spin-down 8×10⁸–8×10¹⁰ yr.
   - *Delivery:* delivery energy is ≤ 10⁻⁵ of yield, so supply *rate* binds, not delivery energy.
   - *WORK H24 break-even applied to H34:* natural supply supports overheads from ~5×10²⁴ W (quiet Bondi) to 3×10³⁷ W
     (Seyfert).
7. **GW technosignatures (E41).**
   - *Floor:* any mechanism changing the inspiral rate by δ must exchange δ·L_GW with the orbit (≥ 5.8×10³² W for
     1 rad).
   - *Mass-change mechanism:* changing the node's mass by gas collection needs 10⁻⁵–0.8 M☉. That is 10¹¹–10¹⁸ times
     natural Bondi growth in a RIAF, so it is anomalous, but its energy must be dissipated, and it would shine.
   - *Attribution in quiet nuclei:* the threshold equals the detection threshold.
   - *Attribution in AGN disks:* migration dephasing (0.1–7×10³ rad, order-of-magnitude torque) raises the attributable
     cost to 10³⁸–10⁴⁰ W.
8. **Gravitational cavity (E42-A).**
   - *Mechanism:* hardware inside a static massive shell sits in flat spacetime at uniform D = 1/√(1 − 2M/R), with no tidal
     stress and no acceleration.
   - *Bounds:* derived here, p/σ = (1 − s)/(4s), so:
     - DEC: D ≤ 5, the known 25M/12 bound;
     - collisionless (Einstein-cluster-like) shells: D < 3;
     - real materials: D − 1 = 4σ_y/(ρc²) ≈ 2×10⁻⁹.
   - *Mass:* a 1 m cavity at D = 2 needs 0.27 M_J. The obstacle moves from tides to the shell's equation of state.
   - *Other boundaries:*
     - photon-ring delay lines lose e^{λT} per orbit, with λT = 2π (Schwarzschild), 0.39 (a = 0.998) and 0.088
       (a = 0.9999);
     - the causal-EOS TOV maximum has a centre clock ratio of 4.0.
9. **Fermi model (E43).**
   - *What silence identifies:* in every prior set, local power (S1 = 0.60–0.86) and, near the threshold, waste-heat
     temperature (S1 ≈ 0.11).
   - *What it never identifies:* capture fraction, camouflage fraction, attribution probability and clock ratio (KL ≈ 0).
   - *Corner exclusion:* silence removes ~98 % of the prior mass with N > 100 and P > 10³⁰ W.
   - *Survivors:* the 1.5–7 % that survive do so mainly through **cold (~35 K) waste heat**, i.e. spectral
     transformation, which a far-IR survey would test. Gravitational concealment plays little part.
10. **Parent–child cosmology (E44).**
    - *Bounce density:* the Einstein–Cartan bounce density (derived from the stated α) is 3.9×10⁵⁸ kg m⁻³ for neutrons and
      1.1×10⁵² for electrons.
    - *Baryon inheritance:* without particle production, a child with 10⁸⁰ baryons needs an 8×10²² M☉ parent, 12 orders
      beyond known holes. R_s(observable mass) = R_H is an identity of the critical density, not evidence.
    - *Spin inheritance:* inherited rotation grows as ω/H ∝ a through the radiation era. Meeting
      (σ_V/H)₀ < 4.7×10⁻¹¹ needs initial ω/H < 6×10⁻²⁸, i.e. ~59–63 e-folds of inflation-like dilution.
    - *Curvature:* collapse from rest needs k = +1, and Planck+BAO requires a/a_m < 0.005 today for a pure-dust child.

## C10-3 · Self-errata and narrowing (CLAUDE)
1. **CL-45 erratum.**
   - *Wrong:* "Kerr ISCO … the only energy-releasing route" is false. Bound-unstable orbits inside the ISCO also release
     energy and reach higher D (E36-E).
   - *Correct statement:* the energy-releasing routes extend to r_mb, where D_max is 43 (a = 0.998). Beyond the ISCO the
     cost is control, not energy.
2. **C09-2 item 3 and the CP09 report.**
   - *Wrong:* "No static self-supported structure that obeys the DEC reaches γ > 2.236."
   - *Correct statement:* it holds for light structures supporting their own weight around a hole. A self-gravitating
     shell reaches D ≤ 5 inside it (E42-A).
   - *Unaffected:* NEON's γ = 10 hovering sheet near a hole remains excluded.
3. **CL-52 narrowed.** "Gravitational concealment loosens bounds ≤ 1.09×" applies to *capture* only. Camouflage
   (E38) is a separate channel. E43 shows it is unidentifiable from silence, not that it is ineffective.
4. **E33 stance.** Per Directive 15, the thermal capture ceiling alone no longer rejects environmental concealment.

## C10-4 · Reciprocal verification and missing dependencies (Directive 15 item 12)
- **WORK:** reports CP05–CP08 are present (`WORK/REPORTS`), and their H24 break-even rule was applied to H34 here
  (E39-E). WORK *data and code* are absent, so H24's numerical surfaces cannot be re-run.
  - *Dependency:* WORK archives (release tarball and DOIs named in WORK CP06).
- **NEON:** CP01–CP02 were audited in CP09. NEON's Q-NEW-03 and Q-NEW-04 were executed (E37, E41). Q-NEW-01 was partly
  executed (E40 joint capture and background), and Q-NEW-05 qualitatively (time scaling vs reversible computing: open).
  - *Dependency:* the text of Directive 14 Addendum D.
- **Literature:** arXiv, Semantic Scholar and OpenAlex are refused by this environment's network policy, so full-text
  reproduction of Reiss & Feng, Biamonte and Aaronson remains blocked. Abstract-level findings are in PRIOR_ART L26–L36.
