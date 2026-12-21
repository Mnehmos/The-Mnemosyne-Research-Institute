# REPORT FNE-V3: stabilization frontier and counterexample package (13 Dec 2026)

This report responds to "FNE — Checkpoints 02, U02 and 04 synthesis". The records are in
`VERIFICATION_RECORDS_03.md` (VR-25 … VR-34) and the classifications in `CLAIM_LEDGER_ADDENDUM_V3.md`.

**No result here has been independently peer reviewed. Nothing has been submitted or sent to anyone.**

---

## KISS summary

1. **The original discovery is now packaged for expert review.** There is a draft manuscript
   (`../manuscript/DSNEC_counterexample_DRAFT.md`). Its two-electron witness is certified by interval arithmetic to
   break the published fermionic DSNEC bound by a factor of at least **1.86**. The best numerical value is about 1.93.
   - The counterexample needs no QED and no experiment.
   - The scalar version of the inequality uses the same geometry, so this is a real fermion–boson difference.
2. **The "noise wall" is lower than we feared, but it has not gone.** Our model of the quantum state includes:
   - every angular channel;
   - particle–antiparticle pairs;
   - both opposing null stresses;
   - a finite energy.

   In that model, a negative null-stress signal can be larger than its own noise (SNR about 1.2–1.6) while the
   energy-density noise is *below* vacuum. Even so, the energy-density noise is still about 3–7 times the size of the
   negative signal.
3. **"Pauli saturation" is reproduced qualitatively.** Adding electrons alone stops helping. Allowing positrons helps
   more, but it also saturates.
4. **What we did not show.**
   - That any of these states exists in the continuum or can be prepared.
   - That QED preserves the effect.
   - That there is a stable negative-energy source.

---

## 1. Proven or established results

| item | class | basis |
|---|---|---|
| fixed-point fermionic DSNEC is unbounded below (Slater stacking) | PROVEN-INTERNAL (earlier cycles) | Lemma 1 plus stacking |
| W4: two-spin witness ratio ∈ [1.86256, 1.87746], for every m with b₀ ≥ 50m² | PROVEN-INTERNAL, computer-assisted | VR-28, `code/v11_*` |
| W3+: single-electron massive violation for m ≥ 0.967/σ (corrected bound) and m ≥ 0.484/σ (printed bound) | PROVEN-INTERNAL | VR-29 |
| S1–S3 stabilization lemmas | PROVEN-INTERNAL (elementary) | VR-32 |
| scalar DSNEC is at the same fixed transverse point; no downstream dependence in 2405.05963 | ESTABLISHED (READ) | VR-33 |

## 2. Proof drafts

- **Manuscript.** `manuscript/DSNEC_counterexample_DRAFT.md` is an internal draft. Before external expert review it
  still needs:
  - an authorship decision by the principal;
  - a referee-style read of §6 (where the published argument fails);
  - formatting.
- **Principal-reported, not reproduced here.** Fixed-band saturation (analytical mechanism), the 2-D Coulomb–SNR
  scaling (conditional), and QED IR double counting (preliminary).

## 3. Numerical findings (all in-model; none is continuum-certified)

### 3.1 Energy-penalised T_vv ground states (VR-27)

- SNR 12.6 at ⟨H⟩ = 1.16 ħc/σ, and SNR 2.7 at ⟨H⟩ = 0.18 ħc/σ. The SNR diverges only as ⟨H⟩ → ∞.
- Slater-only (number-conserving) states saturate at SNR 0.147. With positrons allowed they saturate at 0.368.

### 3.2 Joint full-tensor model (VR-30)

**Validation:**
- T_vv agrees with independent code to 10⁻¹¹.
- The T₀₀ vacuum variance agrees with an independent integral to 6 × 10⁻⁵.

**Key rows:**

| c | δ | SNR_vv | T₀₀ noise / vacuum | T₀₀ noise / \|signal\| | ⟨H⟩ |
|---|---|---|---|---|---|
| 0 | 1e-5 | 12.56 | 2.88 | 18.1 | 1.16 |
| 0.1 | 1e-5 | 1.61 | 0.87 | 6.07 | 0.64 |
| 0.1 | 1e-4 | 1.22 | 0.84 | 6.71 | 0.15 |
| 1.0 | 1e-5 | 0.35 | 0.28 | 2.85 | — |

At c = 0.1, the T_uu noise is also below vacuum.

**Comparison with the principal's R03 summary:**

| | principal R03 | this model |
|---|---|---|
| SNR | 1.165 | 1.2–1.6 |
| T₀₀ noise / vacuum | 1.29 | 0.84–0.87 |

The principal's consistency estimate of SNR ≈ 0.042 with all channels included is **not** reproduced here. The likely
cause is a difference in window or normalisation, but this cannot be checked without the source.

### 3.3 Grid convergence (VR-31)

| c | δ | SNR_vv (40,24,10; MZ 6) | SNR_vv (48,32,12; MZ 7) | sd₀₀/vac (coarse → fine) | ⟨H⟩ (coarse → fine) |
|---|---|---|---|---|---|
| 0.1 | 1e-5 | 1.6115594 | 1.6115581 | 0.87039859 → 0.87039856 | 0.643164 → 0.643146 |
| 0.1 | 1e-4 | 1.2156495 | 1.2156496 | 0.83894589 → 0.83894591 | 0.145624 → 0.145624 |
| 1.0 | 1e-5 | 0.3497949 | 0.3497945 | 0.28065693 → 0.28065691 | 0.465317 → 0.465304 |
| 1.0 | 1e-4 | 0.3204393 | 0.3204392 | 0.28202180 → 0.28202180 | 0.152120 → 0.152119 |

The vacuum sd of T_vv, T_uu and T₀₀ agrees to 10⁻¹⁰ relative. The largest relative change in any reported quantity is
3 × 10⁻⁵ (⟨H⟩ at c = 1.0, δ = 1e-5).

**Reading.** The c > 0 rows are converged in grid and MZ to about 10⁻⁵ *within this window and discretisation
family*.
- This is evidence against grid artefacts.
- It is **not** a continuum or UV-completeness proof. Both grids cut off momentum at a similar scale relative to the
  Gaussian window, so leakage beyond the cutoff is not tested by this comparison.

The grid is not stored in the JSON; it is recorded here from the command line:
`v12_joint_tensor_noise.py ../results/v12b_grid_convergence.json 48,32,12 7 0.1,1.0`.

## 4. Hypotheses

- **Universal Slater SNR ceiling 0.0581.** Unproven. It needs a state-independent variance lower bound. The VR-27
  Slater levels are higher, but comparability with the reported ceiling is unknown.
- **Neutral fermions overcome collective limits.** The v12 states are neutral and pair-coherent. This is suggestive
  only.
- **H-QED1, H-QED2** (QED negativity), unchanged.
- **Area-smeared fermionic DSNEC exists** (H-area), unchanged.

## 5. Experimental proposals

None active. The QED survival windows are principal-reported NUMERICAL results and are not a proposal.

## 6. Retracted or superseded

- **v10 energies and SNRs.** Superseded because zero eigenvalues were filled. The file is kept.
- **"Full-tensor stabilization impossible".** Recorded as unsupported. It is not adopted, and VR-30 is evidence
  against it in the model.
- The earlier retraction list stands unchanged.

## 7. Unresolved questions

1. Do the c > 0 states converge as the grid and MZ grow?
2. The UV tail beyond the grid.
3. Is the δ → 0 limit continuum-meaningful?
4. Momentum density T₀ᵢ and the transverse pressures are not yet in the covariance.
5. m > 0.
6. Implementability: these are Bogoliubov states that create pairs relative to the vacuum.
7. A gauge-invariant, renormalised QED finite-wavepacket null stress.
8. The window conventions behind 0.0581 and 0.042.

## 8. Next priorities

1. **Counterexample package.**
   - Principal decisions on authorship and the reviewer list.
   - Optionally, a Lean or exact-rational re-check of the v11 polynomial ranges.
   - Contacting the authors of 2405.10228 only with the principal's authorization.
2. **Extend v12** to T₀ᵢ and T_xx/T_yy, and to m = 1/σ and m = 2/σ. Then add the absolute-fluctuation frontier,
   i.e. the minimum of max(sd T_μν) / |mean T_vv|.
3. **QED form factors** from a primary source (READ), then the robustness margins of VR-24.
4. **Independent audit of FNE-T02** and of the existing energy-constrained inequalities. This is not started in this
   cycle.
5. **Request to the principal:** the Checkpoint 02, U02 and 04 source files, so that VR-34 can be reproduced.
