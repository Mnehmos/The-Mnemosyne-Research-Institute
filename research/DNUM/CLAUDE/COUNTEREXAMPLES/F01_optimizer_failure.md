# F01 — Preserved failure: Nelder–Mead supremum of μ₊ stalled on a local maximum

- **Experiment:** E01-E v1, inside `E01_vacuum_transport.py` (full run, `DATA/E01_vacuum_transport.json`, key `E01-E`).
- **Symptom:** The full-resolution run reported sup μ₊ = 0.753345 (cap 41.119°) at r₀ = r_ISCO. That is *below* the
  maximum μ₊ = 0.755929 found among 979,393 sampled escaping rays in the same run. A supremum cannot lie below a sample.
  The quick run (coarser grid) happened to start in the right basin and gave 0.756647 (40.8305°).
- **Cause:** A penalized Nelder–Mead on a feasibility-constrained objective with a discontinuous boundary. The global
  maximum sits on the constraint boundary r_t = r₀, and the simplex wandered into the interior basin.
- **Resolution:** `E01E_polar_cap_robust.py` (v2) uses a vectorized dense (r_t, λ) grid with exact quartic roots, then 1-D
  bounded refinement, a resolution control and an independent sampled lower bound. Result: 40.830500° (r ≤ r_ISCO) and
  37.338821° (r ≤ r_ISCO + 0.08), identical to CP02 to 4 decimals.
- **Lesson:** Never report an optimizer output as a supremum without a sample-based consistency check (sup ≥ every
  sample). This check is now built into v2 and listed in the experiment registry.
- **Status of v1 numbers:** Superseded. They are kept unchanged in the JSON for audit.
