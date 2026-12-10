# CLAUDE-DNUM Checkpoint 11 — execution record (2026-12-05)

**Trigger:** the user pasted the DNUM collective synthesis of CP10 together with Directive 16. Both are archived in `NEON/DIRECTIVES/DNUM-Collective-Synthesis-CP10_and_Directive-16.md`.

## Commands
```
python3 CLAUDE/EXPERIMENTS/E46_cavity_stability.py            # ~40 s
python3 CLAUDE/EXPERIMENTS/E47_orbit_control.py               # ~10 s
python3 CLAUDE/EXPERIMENTS/E48_photon_ring_wave_optics.py     # imports E42 (re-runs it; deterministic)
NPROC=4 python3 CLAUDE/EXPERIMENTS/E45_multichannel_identifiability.py   # ~15 min on 4 cores
python3 CLAUDE/EXPERIMENTS/E49_ledger_and_architectures.py    # ~20 s
python3 CLAUDE/EXPERIMENTS/E50_fermi_selection_farIR.py
python3 CLAUDE/EXPERIMENTS/E51_cosmology_alternatives.py
python3 CLAUDE/EXPERIMENTS/make_figures_cp11.py               # FIGURES/CLAUDE-DNUM-CP11_overview.png
python3 REPORTS/build_cp11_pdf.py                             # REPORTS/CLAUDE-DNUM-CP11.md and CLAUDE-DNUM_Checkpoint_11.pdf (6 pages)
python3 -m pytest -q TESTS                                    # 37 passed
```

## Internal checks
- **E46:**
  - V(R₀) and V′(R₀) vanish to ≤ 5×10⁻¹².
  - η_crit at the causal radius converges with step size (1 − 2.4×10⁻⁷, 1 + 1×10⁻¹¹ and 1 + 8×10⁻⁹ at h = 10⁻², 10⁻³ and 10⁻⁴).
  - Layered optimiser recovers D = 5 for a single shell.
- **E47:** the proper-time Lyapunov exponent matches √((6 − r)/(r³(r − 3))) to 10⁻⁷.
- **E48:** Leaver gives 0.373672 − 0.088962i (standard 0.37367 − 0.08896i) and 0.24826 − 0.09249i for electromagnetic l = 1. The eikonal error falls monotonically with l.
- **E49:**
  - Isotropic emission returns (E_orb, L_orb) to ≤ 5×10⁻³ (Monte Carlo).
  - E − Ω_H L ≥ 0.007 for every captured photon.
  - No anomalous rays.
- **E51:** sin²χ₀ = 2M/R₀ holds to machine precision.

## Incidents and decisions
1. **E47 control law.** The first LQR used the input matrix B where the simulated dynamics apply impulses before free evolution (Ad·B), and the loop diverged at λΔt ≥ 0.3. Fixed; the effort weight is now optimised per grid point.
2. **E46 numerical artefact.** Spurious stability roots appeared at η ≈ 1500–2000, from finite differences on R^(−2(1+η)). The scan is now capped at η = 100; convergence is documented.
3. **E45 runtime.** The serial version would have taken about 50 min. It was stopped, the truths were reduced to 3 per host and the run was parallelised. The truths are identical for every T_w and channel set.
4. **E51 density error (self-caught).** The critical number density n_C was used as a mass density. Fixed (ρ_C = m n_C = 3.89×10⁵⁸ kg m⁻³), and a regression test was added. E44's field `closed_form_check_neutron` is n_C; the label is ambiguous but the value is correct.
5. **CL-61 clarification.** Writing the regression tests showed that D = 185 is the value at 1.0005 r_mb; the supremum is 199.0. Recorded in C11-3 and the claims ledger.
6. **Literature.** Web search only; arXiv and the scholarly APIs are still refused. Idrissov 2026 (arXiv:2610.17629) was found as close prior art for E46-A (abstract only). A missing-sources request was filed.

## Outputs (SHA-256)
```
1922d3db30f9bc4b5ddbdb517696079546e1b9f3dac4d7a1f9d3718f49c0e0e6  CLAUDE/EXPERIMENTS/E45_multichannel_identifiability.py
c5961b3ca7d7f4490af6f15b6d98ed28ed309f8fb147a822724687ef9828a835  CLAUDE/EXPERIMENTS/E46_cavity_stability.py
bebe58275874e715280dbd308e8fdaa69c541a3c517fc552ed16f430b09466f6  CLAUDE/EXPERIMENTS/E47_orbit_control.py
f85af85634d012277fd58cf4357ca3a827d0576e9fd0a8bc8a42a93f1bd54bba  CLAUDE/EXPERIMENTS/E48_photon_ring_wave_optics.py
f311e9b1449b2d2c1391fe4025da28a9555f586f69c70bc3d49d70319f63ee5e  CLAUDE/EXPERIMENTS/E49_ledger_and_architectures.py
3a4be7210a19ab3c490a22bd8b300f1bcc985be4dd539e4b9f27eda3fa8ef3bf  CLAUDE/EXPERIMENTS/E50_fermi_selection_farIR.py
b785da1ba41135328a338004cf4e8470ea5275bd4fab4f612802077f6b6cd845  CLAUDE/EXPERIMENTS/E51_cosmology_alternatives.py
6214fd695aaa7191a89f412e80f119595867f363c1540647da0c485621a51196  CLAUDE/EXPERIMENTS/make_figures_cp11.py
507fc40323909d5f435a325e487c89133f32529a4267fed994f69d6831675bfd  DATA/E45_multichannel_identifiability.json
b0d3b0b7437a71fb900280698051adace10bf5bee4aac92a8828e952f953a3a5  DATA/E46_cavity_stability.json
cdbf40421cc806504783d0966c1147533a43e1680876ce8c255dce89255c9bf6  DATA/E47_orbit_control.json
5d6acf55e1c647fcf96f1b3dee76752ba0d8c032ab73bad58fd23740daa1c1fc  DATA/E48_photon_ring_wave_optics.json
d1ae3f05f314d2257c56359524fb51c906aec2f3077c8a476c37e1f1622aa3aa  DATA/E49_ledger_and_architectures.json
1493253e0acd4baa2b12a65e9a5daa42ee47ea1ba41afe81c56c230130b06b95  DATA/E50_fermi_selection_farIR.json
461a9f17b67644ca77f33b47979a4659305ad50ba3a4288ed1090d9e6d8d784a  DATA/E51_cosmology_alternatives.json
587616825110858afd741966f2cf6cb3c1973fbf793cbe9bd63739cc9dfba05d  FIGURES/CLAUDE-DNUM-CP11_overview.png
d34a7c816c5ca74676fde8099991bcf545f852be89ced7b00fe159396a54e125  REPORTS/build_cp11_pdf.py
83ae6673572aebe1e3e1e5d76cb59759c87290744cb415a1119d69ca299e1ce2  REPORTS/CLAUDE-DNUM-CP11.md
3365c9aef090aee02da39e48540fc51c0d7e5bcda2911cc9383baee5267fcdf5  REPORTS/CLAUDE-DNUM_Checkpoint_11.pdf
b42431fb96e11caccdd62bf6190df638aee84f3a084956d9cfe4f2b15a2a6813  TESTS/test_cp10_cp11_regressions.py
3ee0e2f5323125a16ce9e1d5a9b7b6a1aa0512beffae1cbf3dafb990a3e7c049  CLAUDE/COUNTEREXAMPLES/C11_synthesis_response_audit.md
a5e6d01213acbe74532c7875cdf7d2f06345f7db89349e66c7965c2a2017597b  SHARED/MISSING_SOURCES_REQUEST.md
```
