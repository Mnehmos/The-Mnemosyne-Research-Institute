# CLAUDE-DNUM Checkpoint 02: reproducibility record (2026-12-04)

Environment: Python 3.13, NumPy, SciPy, Matplotlib, pint 0.26.2, Linux x86-64, 4 cores.

```
cd research/DNUM/CLAUDE/EXPERIMENTS
python3 E08_global_throughput.py          # ~75 s
python3 E10_containment_kernel.py         # ~11 min, 4 workers
python3 E11_thermal_qualification.py      # ~2 min
python3 make_figures_cp02.py
cd ../../REPORTS && python3 build_cp02_pdf.py
cd ../../.. && python3 -m pytest research/DNUM/TESTS -q     # 22 passed
```

Output checksums (SHA-256):
```
b64c34fe080b655b7cec762431839277e5f399ad0000e050f8c19bedee9cbf08  E07_units_audit.json
4c864c3496ee93450309ab62be76d536095d0e67df0f9daa7d7030f844972ef6  E08_global_throughput.json
e0a80e1f3e665287d407fb6b441858005152a1cbc4313b7935d86fe5f9b3bcbe  E10_containment_kernel.json
4d39b19e61a6d3896811cb6748b75504e11ec3777fe06a01fc69eae12939d21e  E11_thermal_qualification.json
```
Seeds: E10 aperture seeds 11 and 12 and spectral sampler 2026. E08 and E11 are deterministic.
Failures preserved:
- E08 ran out of memory with an unchunked 3000×400,000 projection matrix; fixed by chunking.
- E10 first used radial bins outside r_ISCO, where the aperture's rays never go; rebinned.
- In E11, two concurrent copies wrote one log, so both were stopped.
- The E11 hard-switch thermostat stalled LSODA; replaced by an event-driven mode switch.
- E11 initially snapped Te to the limit when recovery started above it, giving an energy residual of 0.9997. Fixed with a cooling mode;
  all residuals are now ≤ 1.2×10⁻⁹.
