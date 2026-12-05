# CLAUDE-DNUM Checkpoint 04: reproducibility record (2026-12-05)

Environment: Python 3.13.18, NumPy 2.5.3, SciPy, CoolProp 8.1.0, Matplotlib, ReportLab, Linux x86-64.

```
cd research/DNUM/CLAUDE/EXPERIMENTS
python3 E17_kerr_orbit_sweep.py        # ~15 s (1.2e5-ray sky, 1,500 normals, 8 radii)
python3 E18_compton_degeneracy.py      # ~3 min (seed 3 grid, seed 9 pairs)
python3 E18b_mc_uncertainty.py         # ~1 min (seeds 1-8, 1e6 photons)
python3 E19_ballast_exergy.py          # <1 s
python3 E20_robust_control.py          # ~10 min (seeds 0-2 for noisy cases)
python3 E21_comparative_advantage.py   # <1 s
python3 make_figures_cp04.py
cd ../../REPORTS && python3 build_cp04_pdf.py
```

Output checksums (SHA-256):
```
edd29ad3ea1c1ac382bfa769ea05eca053f0341450351feaa9f877649c736226  E17_kerr_orbit_sweep.json
c8803bd92ab092cf43b9f592e9d6b6d159813915687b63bdf74cc590d18d2b6b  E18_compton_degeneracy.json
b0785402dd77deed7e55b4d76ea78b83640279db2e6438e7ad85bc7af6f8094c  E18b_mc_uncertainty.json
5ecfc129d3c05e6f7d73af0d2a33b690a2ac62ba2a0e9753281a7b341e0794ea  E19_ballast_exergy.json
2feeb31f319b55ed733769a94511b4472ac2ef8a701b45c78db0c9232ffa94ef  E20_robust_control.json
9365657bf1ec67bbd6d9ff80229944295685b341040bcb975f286b31b55f89e1  E21_comparative_advantage.json
```

Failures preserved:
- E17 first imported E13 (no main guard), which re-ran E13 on import; E13's JSON was verified unchanged
  (c4111d5f…). circ/isco are now copied into E17.
- E18's first run stalled: E14's Maxwell–Jüttner rejection sampler accepts with probability ~exp(-1/Theta) and hangs
  for Theta << 1 inside the equal-mean root search. Replaced in E18 by an inverse-CDF sampler; E14 left unchanged.
- E18b found CP03's single-run Lambertian X_out (6.63) was a +2 sigma draw (8-seed mean 6.00 +- 0.10).
- E17's captured Killing energy at the ISCO (0.077) differs from E08's (0.051) because the optimal normal is
  degenerate between captured solid angle and captured Killing energy; both maximise captured solid angle.
