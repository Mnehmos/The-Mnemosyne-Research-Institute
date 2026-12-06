# CLAUDE-DNUM Checkpoint 03: reproducibility record (2026-12-05)

Environment: Python 3.13.18, NumPy 2.5.3, SciPy, mpmath 1.3.0, sympy 1.14.0, CoolProp 8.1.0, Matplotlib, ReportLab, Linux x86-64.

```
cd research/DNUM/CLAUDE/EXPERIMENTS
python3 E12_exact_static_bounds.py     # ~5 s   (mpmath, 40 digits)
python3 E13_kerr_coupled_modes.py      # ~5 s   (reads DATA/E08_global_throughput.json)
python3 E14_double_doppler.py          # ~15 s  (seed 1, 1e6 photons per point)
python3 E15_ballast_lifecycle.py       # <1 s   (CoolProp optional)
python3 E16_recovery_control.py        # ~7 min (seeds 0-2 per noisy case)
# steady-state fault bound: appended to DATA/E16 by E16's steady_fault_bound() (see CP03 log)
python3 make_figures_cp03.py
cd ../../REPORTS && python3 build_cp03_pdf.py
```

Input: `NEON/THEORY/NEON-DNUM_Checkpoint_03.pdf` SHA-256 1e3ac51491ddaf08f660835ceb0631eaa44adf6203e720f1d522a832758beba3
(text extraction alongside; display equations partly lost in extraction, as in the pasted copy).

Output checksums (SHA-256):
```
7f7c55487b7d965b3d6d0030c407c1f977d3c0caf5f43cc1073ae76a45c7bcc3  E12_exact_static_bounds.json
c4111d5f9e84ea32a9643e5b4a47a69cbed005538d0739e9dd505f55fd113a61  E13_kerr_coupled_modes.json
58e0648b7c9abd581cf9ab7c979c0c448bb49c98168276e6fb47d206add48daf  E14_double_doppler.json
f6ac5b8e00176da82e733bf43d70b27016ca9884d3939db0486ce2e1dcf23995  E15_ballast_lifecycle.json
560e2e9557308dd39ab0f0750e535c24d337cd917b592cc13e3661fc1626dc72  E16_recovery_control.json
```
Validation: E16 RK4 integrator reproduces E11's event-driven thermostat fault work (0.666498 vs 0.666498).
E12 single-shell Class II capture checked by an independent Monte Carlo ray fate (0.9245π vs 0.9248π).

Failures preserved:
- E12 first integrated the entropy integrand directly in x; the √(x−2) endpoint singularity limited mpmath to 7×10⁻²³.
  Fixed by x = 2 + u² (agreement 1.2×10⁻⁴¹). Both values are kept in the JSON.
- E16 first counted "seconds above limit" with zero tolerance; the k_p = 10⁸ validation run chattered at 390.007 K and
  reported 382 s. Now counted above T_lim + 0.05 K.
- Ice heat capacities in E15 are approximate literature values (±5 %), not an authoritative table; flagged as such.
