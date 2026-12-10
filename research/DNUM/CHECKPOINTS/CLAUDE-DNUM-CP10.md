# CLAUDE-DNUM Checkpoint 10 — execution record (2026-12-05)

**Trigger:** DNUM Universal Research Directive 15, pasted by the user. It is archived as `NEON/DIRECTIVES/DNUM-Directive-15.md`.

## Commands
```
for e in E36_active_client E37_multitier_clocks E38_concealment_environments E39_energy_ledger \
         E40_kerr_radiators_returning E41_gw_technosignatures E42_hardware_boundaries E43_fermi_multidim \
         E44_parent_child_cosmology; do python3 CLAUDE/EXPERIMENTS/$e.py; done
python3 CLAUDE/EXPERIMENTS/make_figures_cp10.py      # FIGURES/CLAUDE-DNUM-CP10_overview.png
python3 REPORTS/build_cp10_pdf.py                    # REPORTS/CLAUDE-DNUM-CP10.md and CLAUDE-DNUM_Checkpoint_10.pdf (5 pages)
```

## Internal checks
- **E36:** Schwarzschild limits reproduced: r_mb = 4 gives E = 1 and D = 2. The Lyapunov exponents match the analytic
  values derived here, √((6 − r)/(r³(r − 3))), to 10⁻⁸.
- **E39:** spin-up matches Bardeen's closed form, a = 0.998 at M/M₀ = 2.2024.
- **E40:** Schwarzschild static capture 0.1466 vs E34's 0.146. Returning-radiation fates bracket E35's captured share.
- **E42:**
  - The junction closed form matches numerically.
  - Causal TOV maximum compactness is 0.352 (literature: 0.354).
  - Schwarzschild photon-orbit λT = 2π.
- **E44:** the Cartan density closed form matches.

## Incidents and decisions
1. **Network access.** arXiv, Semantic Scholar and OpenAlex are refused by the network proxy. A personal environment
   allowing these four hosts was proposed (create_environment). The approval could not be shown in the user's mobile
   app; the server answered for the user, and nothing was changed. Literature work relied on WebSearch abstracts.
2. **E36 Lyapunov check.** The first comparison set a coordinate-time exponent against a proper-time formula. Fixed by
   comparing like with like; both now agree.
3. **E38 identifiability.** The first run used only flexible natural models, and no threshold was found at any
   amplitude. Kept as a result. Constrained families (a fixed template, and a fixed temperature range) were added to
   bracket it.
4. **E40 ergoregion.** A ZAMO at r = 1.237, a = 0.998 gave a negative captured Killing fraction. These are real
   negative-energy photons, now reported separately. A ZAMO is not geodesic.
5. **E41 natural dephasing.** The first model had gas drag only and underestimated AGN effects. An order-of-magnitude
   Type-I migration torque was added.
6. **Shell-bound discrepancy (2.236 vs 5).** Resolved: the two numbers bound different configurations, a light test
   shell around a hole versus a self-gravitating shell. This exposed the C09-2 item 3 wording error (C10-3).
7. **Report fixes.** The CP10 figure legend and x-label were fixed, and the report's latency range now spans all cases.

## Outputs (SHA-256)
```
41b758ece164dece216e97a3afd72e5c3387b938a198965e17eae9e17891ce36  DATA/E36_active_client.json
06f7aff50454b9211e65c5172f7eb3f00cdb84c7b5036832e25b2430908028d1  DATA/E37_multitier_clocks.json
46277bdf5d1c9f33f5c8d009c7f103f6bdc8164afc128b0a04be7035c145f82b  DATA/E38_concealment_environments.json
b6f4b9d5d2420298f129f42beb8df14329c96d11e7dea02140b5fd922bb417b2  DATA/E39_energy_ledger.json
8afdf2e3d9e7d15514c55b6996b2dbe501f0ee3eadead23e27b406a0f12da79b  DATA/E40_kerr_radiators_returning.json
21b62b7a1a2673b8ea8270bcca0f600d580c66ea91e63ee970e9898c80c058b5  DATA/E41_gw_technosignatures.json
984a3167de0f4fe97a8c2f3b46dd3dcd955c3991cee1ae6e4f3fcf2f71452ab1  DATA/E42_hardware_boundaries.json
e9c0502e55f20025606b2e3a167d69faf4013d2bd041501b68dad06ea7f12ffd  DATA/E43_fermi_multidim.json
ff0ac39824a9f4712acbab1181e7b23d47df5bf8ee7e28c5ade3e19219ffacf7  DATA/E44_parent_child_cosmology.json
599e5ff2e496f37e52ecd8c5972d218ea2f6e918cd9ca3ea91b92714f1c2a154  FIGURES/CLAUDE-DNUM-CP10_overview.png
33b9e09765fed0b2386ad6e0a6e930f0f8426915e12f8e560c1ddbd267cada77  REPORTS/CLAUDE-DNUM_Checkpoint_10.pdf
```

## Ledger entries
- **CLAIMS_LEDGER:** CL-60..71, CL-45-ERRATUM, C09-ERRATUM, CL-52-NARROWED.
- **EXPERIMENT_REGISTRY:** E36–E44.
- **OPEN_QUESTIONS:** OQ-44 updated; OQ-45..50 added.
- **PRIOR_ART_RCE:** L26–L36.
- **OPEN_QUESTION_INVENTORY:** CP10 status updates.
- **PUBLICATION_READINESS:** P06+P09 entry updated.
- Nothing has been submitted.
