# F02 — Preserved failures caught by unit controls before any physics run

1. **Maxwell–Jüttner slot mismatch** (`transport.sample_mj_electrons`, first version). Accepted electrons were written to
   slots other than the photon they were tested against. This destroyed the collision-rate weighting (1 − β·k̂).
   Detected because the isotropic single-scatter amplification at Θ = 8.43 came out 851 against the exact 1 + (4/3)⟨γ²β²⟩ = 1140.
2. **β-biased flux envelope** (second version). The acceptance probability (1 − βμ)/(1 + β) has mean 1/(1 + β), which biased
   speeds low (−3% at Θ = 0.1, −3% at Θ = 1). Fixed with envelope 2. The Gamma-proposal also hung at Θ = 0.01; it was replaced by
   a tabulated inverse CDF. The final sampler agrees with the exact quadrature at Θ ∈ {0.01, 0.1, 1, 8.43, 17} with |z| ≤ 1.07
   (`TESTS/test_core.py::test_mj_single_scatter_amplification_exact`).
3. **Shadow Monte Carlo box too small** (E02-A, first version). An impact-plane box of ±6.5 r_g truncated the edge-on
   extreme-Kerr shadow, which reaches α = 7.0. This gave 11σ deficits. Fixed with ±8 r_g; all 12 checks now have |z| ≤ 1.25.
4. **Backward-fate test** (E01-H, quick run). Reversing the local direction is not time reversal in Kerr, because it flips frame
   dragging. The correct test keeps (E, L, Q) and flips the radial sign. Only the quick-run `Pi_best_infinity_connected`
   values were affected; the full run uses the corrected test.

No physics result reported in CLAUDE-DNUM CP01 was produced with a buggy version.
