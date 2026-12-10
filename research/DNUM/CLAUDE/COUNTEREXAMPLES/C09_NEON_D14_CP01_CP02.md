# C09 — Audit of NEON Directive-14 Checkpoints 01 and 02 (2026-12-05)

Inputs: `NEON/THEORY/NEON-DNUM-D14_Checkpoints_01-02.md`. Computation: E35 (`DATA/E35_neon_d14_checks.json`).
Literature: scoped web searches on 2026-12-05; arXiv itself is not reachable from this environment.

## C09-0 · Lineage note
NEON lists CLAUDE CP07 and PR #11 as "blocked (unmounted)". They exist in this repository (commits f4abf6d and acbb92d),
and CLAUDE CP08 (E31–E34) answers much of NEON's Track B agenda independently. The table below is the reconciliation NEON
can use once it has the artifacts.

## C09-1 · Verified (VERIFIED = recomputed here and agrees)

| NEON claim | E35 recomputation | Verdict |
|---|---|---|
| Kerr ISCO γ ≈ 1.455 ε^{−1/3}; γ = 10³ needs ε ≈ 3.1×10⁻⁹ | γ ε^{1/3} → 1.4540, 1.4548 at ε = 10⁻⁹, 10⁻¹²; ε(γ = 10³) = 3.07×10⁻⁹. At a = 0.998 the asymptote overstates γ by 7 % (11.55 vs 10.79) | **VERIFIED** (asymptotic only) |
| Schwarzschild ISCO γ = √2; uplink ÷γ², downlink ×γ² | same as CLAUDE E31-A, C | **VERIFIED, independent agreement** |
| Tidal minimum masses: 1.0×10²³ kg (10 nm), 1.0×10³¹ kg (1 m), 2.0×10³⁴ kg (1 m at 10 g) | 1.009×10²³; 1.009×10³¹ (5.07 M☉); 2.04×10³⁴ kg. At the a = 0.9 ISCO (κ = 1.16) masses are 20 % lower | **VERIFIED** |
| Micro-hole mass table (r_s, T_H, P_H, t_evap from 10⁶ kg to 10⁸ M☉) | agrees with E27-I3 and E32 | **VERIFIED** |
| **Thorne 1974 net efficiency ≈ 30 % vs binding energy 32.1 % (NEON C-01)** | Novikov–Thorne/Page–Thorne flux plus exact Kerr capture (Lambertian, transparent disk): η_escaping = **0.3042** at a = 0.998 (captured share 5.2 %); 0.1519 (a = 0.9); 0.0814 (0.5); 0.0569 (0). The flux integral reproduces 1 − E_ISCO to 10⁻⁵. Thorne's ADS abstract gives a maximum efficiency of 0.30 | **VERIFIED independently.** Correction accepted: CLAUDE E30 and C07-5 quote 1 − E_ISCO (0.321) as "efficiency"; the escaping value is 0.304 |
| Ṡ_BH/Ṡ_rad = (3/4)T∞/T_H ≈ 3.6×10¹⁵ (10⁶ M☉, 300 K) | 3.65×10¹⁵ | **VERIFIED.** This is the standard GSL accounting, so novelty is unlikely (classed PA/AN, not original) |
| Landauer–Tolman: local γkT∞ln2 redshifts to kT∞ln2 | = CLAUDE E27-I1 | **VERIFIED** (agreement) |
| Reilly & Lloyd identified | arXiv:2506.16527, "Physical complexity and black hole quantum computers", June 2025 | **CONFIRMED.** Corrects CLAUDE PRIOR_ART L18 |
| Reiss & Feng 2025 overlap | arXiv:2510.00377: civilisations near SMBHs reach high time dilation without intolerable accelerations; dark-forest link | **CONFIRMED, and important:** it is prior art for CLAUDE E31's Kerr-ISCO clock-domain route |
| Álvarez-Domínguez et al. 2024, Schwinger barrier to kugelblitze | PRL 133, 041401: no formation for radii 10⁻²⁹–10⁸ m | **CONFIRMED, but contested:** Page, PRL 135, 261402 (2025), argues that rapidly changing influx evades it, while still calling formation impractical. NEON should cite both |

## C09-2 · Corrections and counterexamples to NEON

1. **The "Serial-Depth Theorem" is dominated by local suspension (counterexample; CLAUDE C08-1).**
   - *Correct part:* NEON proves that clock-domain offloading beats any local parallel cluster for serial-depth-bound work.
   - *The counterexample:* a local client that sleeps a fraction 1 − 1/γ of the time beside one local processor completes
     the same serial chain of depth D in D/(γ f_max) of its *awake* proper time, with **no** τ_comm.
   - *Consequence:* offloading never beats suspension. The theorem holds only for clients that cannot suspend.
   - *Required change:* this must be stated before P06 claims an advantage.
2. **Attribution of finite speed-up.**
   - Németi–Dávid 2006 and Etesi–Németi 2002 concern beyond-Turing (MH, infinite) computation. The finite precedents
     found are Biamonte 2009 (special relativity) and Reiss & Feng 2025 (SMBH gravitational dilation).
   - NEON's "Aaronson proved only a constant factor" was not verifiable here; CLAUDE could not read the section.
3. **Hovering-sheet bound is superseded.** A static self-supported structure obeying the dominant energy condition cannot
   sit below r = 2.5 r_g, so γ ≤ 2.236 whatever the material (CLAUDE CP06). A γ = 10 "hovering 1 nm graphene sheet" is
   therefore excluded independently of the 3 M_Jupiter strength bound, whose arithmetic is right (3.19 M_J).
4. **"No baryonic matter reaches γ ≥ 2" (Q-C6) is false for interiors.**
   - *Surfaces (correct):* the surface lapse of a 2 M☉, 10 km star gives γ = 1.56, and causal-EOS compactness (lit,
     unchecked) caps surfaces near γ = 1.85.
   - *Interiors (false):* in uniform-density models the centre of the same star has γ = 2.18, and at the Buchdahl limit
     the surface reaches γ = 3.
   - *Correction:* "No accessible static *surface* reaches γ ≥ 2 under a causal EOS". Interiors do reach it, though
     they are inaccessible to hardware.
5. **Control-delay criterion.**
   - *The bound:* for an unstable first-order plant with static feedback, stabilisation requires λτ < 1 (E35-F: the
     rightmost root crosses zero at λτ = 1.000). NEON's π/(2ω_p) is looser by π/2.
   - *The overclaim:* "direct teleoperation is fundamentally unstable" overstates it. Model-based predictor controllers
     can stabilise any delay in principle, but robustness degrades as e^{λτ}.
   - *The practical conclusion still stands:* push autonomy to the fast side (agrees with E31-D).
6. **"Fundamental underdetermination" of concealment is too strong (CLAUDE E33).**
   - Concealable power is ≤ 4σT⁴⟨A_sh⟩: at 3000 K, ≤ 3.4×10¹⁷ W at stellar holes and ≤ 6.3×10²⁸ W at Sgr A*.
   - Above that ceiling, concealment is *not* degenerate with low abundance: waste-heat bounds on N loosen by ≤ 1.09×
     under sampled host mixes.
   - The degeneracy holds only for low-power civilisations.
7. **Disjointness.** "14 orders" should read 13–15 orders, depending on the window edge (10¹⁰ or 10⁸ kg against
   1.0×10²³ kg). Against the *fed* balance mass 3.8×10¹⁰ kg it is 12.4 orders (E32). The Hawking window 10⁸–10¹⁰ kg lies
   wholly below the Eddington balance mass, so its holes are evaporating batteries that cannot be fed by gas.
8. **Aestivation date and relation.** The paper is JBIS 69, 406–415 (2016); arXiv:1705.03394 (2017). It is not
   "orthogonal" to one-way RCE: the suspension equivalence (item 1) makes one-way clock-domain acceleration a form of
   dormancy, minus aestivation's thermodynamic gain.
9. **Crane & Westmoreland mass.** Secondary sources give ~10⁹ kg ("a million tonnes"); NEON's 6×10⁸ kg is unconfirmed.
   Either way P_H/L_Edd ≈ 5×10⁴, so it cannot be gas-fed.
10. **RIAF "Pareto optimum" (H-A5).** This is an engineering hypothesis. For *cooling*, CLAUDE E29 found no shadow advantage
    in a RIAF once radiators are spectrally selective. The camouflage half is untested.

## C09-3 · NEON Q-NEW-04 executed (E35-G): LISA signature of station keeping
**Signal size.** A node of m = 10–10³ M☉ at 10–30 r_g around 10⁶–4.3×10⁶ M☉ hosts (f_GW = 10⁻⁴–2×10⁻³ Hz) could cancel
its GW-driven inspiral. Over 4 yr that shifts the GW phase by 12–4×10⁷ rad relative to free inspiral.

**Cost of 1 rad.** Reaching a 1 rad offset needs a thrust fraction of 2.5×10⁻⁸ to 0.08 of full cancellation. The power cost
is ≥ 1.8×10³³–2.4×10³⁶ W for a photon rocket, or 3×10⁻⁶–4×10⁻³ M☉ yr⁻¹ of reaction mass at 0.1c.

**Verdict.** The discriminant is real but self-defeating for concealment. The power needed for a 1 rad LISA signature
exceeds the Sgr A* concealment ceiling (6×10²⁸ W at 3000 K) by ≥ 4.5 orders of magnitude, so such a node would be an
obvious EM source. Environmental dephasing (gas, third bodies) must also be excluded before attribution.

## C09-4 · Agreements (independent convergence, which strengthens both lineages)
NEON and CLAUDE independently reach the same results:
- Micro-hole clock domains are excluded.
- Programmable BH computers are excluded on decoding grounds (literature).
- One-way speed-up is observer-relative only.
- The fast side must be autonomous.
- P06 and P09 should merge.
- P07 should be a negative-results paper.
- Black-hole heat sinks are prior art (Opatrný 2017; Hsiao 2021).
