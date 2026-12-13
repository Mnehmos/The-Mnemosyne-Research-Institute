# FNE-V3 verification records, part 3 (13 Dec 2026)

This file adds records VR-25 … VR-34. It responds to the principal's message "FNE — Checkpoints 02, U02 and 04
synthesis". It does not edit `VERIFICATION_RECORDS.md` or `VERIFICATION_RECORDS_02.md`.

Status labels use the taxonomy in `CLAIM_LEDGER.md`. **Nothing here has been independently peer reviewed.** Where a
record says "certified", that means a computer-assisted interval enclosure was computed in this lineage, using code
that is in this directory.

## Access register, update

| item | status | how it was read |
|---|---|---|
| Checkpoint 02, U02, 04 reports (QED windows, Pauli saturation, R03, 0.0581 ceiling) | **NOT AVAILABLE** | Not found in any upload or on any branch (Ernest's cp086–cp114 are the collapse line). Every number below is **principal-reported**. |
| arXiv:2111.05772 (Fliss, Freivogel, Kontou; scalar DSNEC) | **READ** (key sections: geometry, Eqs. 46 and 51) | full text, fetched from arxiv.org |
| arXiv:2405.05963 (Kontou, wormholes and energy conditions) | **READ** (reference list and the sections that cite QEIs) | full text, fetched from arxiv.org |
| arXiv:2405.10228 version history | checked: only v1 and v2 exist | arxiv.org abstract page |

## VR-25 Correction to VR-01 (access label of arXiv:2405.10228)

VR-01 described 2405.10228 as "abstract only". The cycle-1 literature file already recorded it as READ. The v2 full
text was then supplied and read (VR-16 access register). **Correction:** from VR-16 onwards the paper is READ. The
VR-01 conclusions do not change. VR-01 itself is left unedited.

## VR-26 v10 channel noise budget. **SUPERSEDED / INVALID for energies**

`code/v10_channel_noise_budget.py` filled numerically-zero eigenvalues of the target operator. Because of that, its
optimised states carry ⟨H⟩ ≈ 1.7 × 10³ ħc/σ per channel. Those states are artifacts, so **every energy and SNR value
in v10 is invalid.** The file is kept on purpose.

The following parts are still valid. They are vacuum quantities and do not depend on the optimisation.

| quantity | value |
|---|---|
| vacuum variance, channel m_z = 0 | 2.44 × 10⁻⁷ |
| decay of vacuum variance between neighbouring channels | about 30× per channel |
| ground-state (all channels) T_vv | −2.4589 × 10⁻⁴ |
| vacuum standard deviation (total) | 7.2114 × 10⁻⁴ |

v10b replaces v10.

## VR-27 v10b energy-penalised ground states. **NUMERICAL (in-model)**

**Model:**
- isotropic 4-D Gaussian window, σ = 1, m = 0;
- grid (48, 32, 12), channels |m_z| ≤ 8;
- quasi-free (Dirac-sea) states, with pair terms included.

The state is the ground state of T_vv + δH, with H = diag(E, −E).

| δ | SNR = −mean/sd | mean T_vv | ⟨H⟩ (ħc/σ) | ⟨N⟩ |
|---|---|---|---|---|
| 1e-9 | 5486 | −2.4525e-4 | 1400 | — |
| 1e-8 | 2246 | — | 429 | — |
| 1e-7 | 443 | — | 105 | — |
| 1e-6 | 75 | −2.07e-4 | 17.6 | — |
| 1e-5 | 12.56 | −1.6244e-4 | 1.164 | 1.77 |
| 1e-4 | 2.70 | −1.358e-4 | 0.176 | 0.277 |

**Reading:**
- As δ → 0 the T_vv variance vanishes (S1, correlation → −1) and the energy diverges. This is the expected trade-off.
- Large T_vv SNR at finite energy is available inside the model. These numbers are **T_vv only**; VR-30 adds the rest
  of the tensor.
- Number-conserving greedy Slater search, with orbitals drawn from the eigenvectors of the target operator:
  - electrons only: SNR saturates at **0.1467**, while ⟨H⟩ rises to 5800;
  - electrons plus positrons: SNR saturates at **0.3678**.

  This is consistent with the principal-reported "Pauli saturation" mechanism. The saturation level is higher than the
  reported 0.0581 "ceiling". We cannot tell whether the two windows and normalisations are comparable, because the
  source is not available, so we draw **no conclusion** about the ceiling from this comparison.

## VR-28 v11 certified two-spin DSNEC witness. **PROVEN-INTERNAL (computer-assisted)**

**Witness:**
- profile f = √a·p(a) on [1/200, 3], where p has degree 7 and rational coefficients (10 decimals, c₀ = 1);
- L_b = 100 (B = 2.48663);
- spin-up and spin-down electrons share the same profile.

**Interval enclosure, n = 300 cells:**
- midpoint rule plus a rigorous fourth-order remainder;
- Taylor ranges in exact rationals, Gaussian factors in mpmath interval arithmetic;
- exact normalisation.

Result:

| quantity | enclosure |
|---|---|
| A | [−0.005006886, −0.004967173] |
| ratio to the Fragoso–Guo bound | **[1.8625642, 1.8774558]** |
| quadrature estimate of the ratio | 1.870014 |

**Scope.** The enclosure is valid for every m ≥ 0 with b₀ ≥ 50 m², by Lemma 1: the kernel does not depend on m or on
the b-centre once the support condition holds.

**Effect on claims.** Cycle-1 C4 (two-spin factor 1.90, NUMERICAL) is promoted for the certified lower bound 1.8626
only. The supremum 1.926 is still NUMERICAL.

## VR-29 Single-electron massive thresholds. **PROVEN-INTERNAL**

The two spins in the v11 witness do not interfere, so the single-electron ratio is half the two-spin ratio. That gives
a certified single-electron ratio ≥ 1.8625642/2 = 0.93128.

The ratio to the massless bound is at most e^{−x}(1 + x + x²/2), where:
- x = m²σ² for the corrected threshold;
- x = 4m²σ² for the printed threshold.

Solving e^{−x}(1 + x + x²/2) = 0.93128 gives x = 0.93486 (recomputed today with mpmath). A single electron then gives a certified violation of:

- the corrected bound for m ≥ 0.967/σ;
- the printed bound for m ≥ 0.484/σ.

The cycle-1 C5 numerical thresholds, 0.129/σ and 0.064/σ, are smaller. They stay NUMERICAL. The certified thresholds
are deliberately conservative.

## VR-30 v12 joint full-tensor quasi-free noise model. **NUMERICAL (in-model); validated**

**Model content:**
- one-particle matrices of T₀₀, T_vv and T_uu, built from explicit 4-spinors;
- all channels |m_z| ≤ MZ;
- particle, antiparticle and pair blocks;
- Dirac-sea subtraction.

**Validation (`results/v12_check.json`):**
- **V1.** Per-channel ground-state T_vv equals the independent v03d computation to 2 × 10⁻¹² … 3 × 10⁻¹¹.
- **V2.** T₀₀ vacuum variance in the model is 1.0439387 × 10⁻⁶. An independent lab-frame integral (spin trace
  1 + p̂·q̂) gives 1.0438738 × 10⁻⁶. The ratio is 1.00006.

**Vacuum values (grid 40, 24, 10; MZ = 6):**

| quantity | value |
|---|---|
| sd T_vv = sd T_uu | 7.2114e-4 |
| sd T₀₀ | 1.02173e-3 |
| corr(T_vv, T₀₀) | 0.472 |
| corr(T_vv, T_uu) | 0.049 |

**Joint scan.** The state is the ground state of T_vv + c·T₀₀ + δH.

| c | δ | SNR_vv | sd₀₀ / sd₀₀(vac) | sd₀₀ / \|mean T_vv\| | ⟨H⟩ | corr(vv, 00) |
|---|---|---|---|---|---|---|
| 0 | 1e-5 | 12.56 | 2.88 | 18.1 | 1.164 | — |
| 0 | 1e-4 | 2.70 | 1.56 | 11.7 | 0.176 | — |
| 0.03 | 1e-5 | 3.72 | 1.25 | 8.23 | 0.83 | — |
| 0.1 | 1e-5 | 1.612 | 0.870 | 6.07 | 0.643 | −0.994 |
| 0.1 | 1e-4 | 1.216 | 0.839 | 6.71 | 0.146 | −0.907 |
| 0.3 | 1e-5 | 0.751 | 0.558 | 4.41 | — | — |
| 1.0 | 1e-5 | 0.350 | 0.281 | 2.85 | — | — |

The c = 0.1 states also have:
- T_uu noise below vacuum (2.84e-4 at δ = 1e-5);
- mean T_uu < 0;
- mean T₀₀ ≈ 0.

Cross-grid check: the c = 0, δ = 1e-5 row agrees with v10b on the finer grid to about 3 × 10⁻⁵ relative.

**Reading, NUMERICAL and in-model only:**
- One family of states has all of the following at once:
  - T_vv SNR above 1;
  - T₀₀ and T_uu noise below vacuum;
  - finite ⟨H⟩ of about 0.15–0.6 ħc/σ.

  The principal-reported R03 result (SNR 1.165 in a truncated angular model) therefore **survives** in this model,
  which includes all channels up to MZ, the pair terms, T_uu, and a finite energy.
- The **absolute** noise barrier is still there. Across the whole family sd T₀₀ is at least 2.85 × |mean T_vv|. The
  barrier is weakened, not removed.
- Not included yet:
  - momentum density and the transverse pressures;
  - m > 0;
  - UV leakage beyond the grid;
  - continuum existence and implementability of the limiting states.

## VR-31 v12b grid convergence of the c > 0 rows. **NUMERICAL**

Results are in `results/v12b_grid_convergence.{json,log}` (grid 48, 32, 12; MZ = 7). The comparison is in
`REPORT_FNE-V3.md` §3.3.

**Result.** Refining from (40, 24, 10; MZ 6) to (48, 32, 12; MZ 7) changes every c ∈ {0.1, 1.0} row by at most
3 × 10⁻⁵ relative. The vacuum sd values agree to 10⁻¹⁰.

**Scope.** The rows are converged in grid and MZ within this discretisation family. This is not a UV or continuum
certificate: the momentum cutoff scale is similar on both grids.

## VR-32 Stabilization lemmas S1–S3 (`STABILIZATION_NOTES.md`). **PROVEN-INTERNAL (elementary)**

- **S1.** ρ(A, B) = −1 if and only if ψ is an eigenvector of A + cB with c = σ_A/σ_B. This is standard linear algebra.
- **S2.** Robertson: σ_A σ_B ≥ |⟨[A, B]⟩|/2. The bound is **state-dependent**. It gives no state-independent
  impossibility, and the c-number part of the commutator in the vacuum is **not** claimed to vanish.
- **S3.** For axially symmetric windows, T_vv is block-diagonal in m_z.

Per the principal's directive, S2 is **not** used to infer an impossibility theorem.

## VR-33 Literature dependency checks. **ESTABLISHED (sources READ)**

- **2111.05772, scalar DSNEC.** The bound is stated at a fixed transverse point (ȳ = 0, Eqs. 46 and 51), which is the
  same geometry as the fermionic counterexample. So the fermionic failure is a genuine boson–fermion difference, not a
  change of geometry.
- **2405.05963.** It does not cite 2405.10228. It uses Dirac QWEIs (its refs 38–40), so no downstream result depends
  on the fermionic DSNEC.
- **2405.10228.** Only v1 and v2 exist, so no erratum has been posted on arXiv as of today.

## VR-34 Principal-reported synthesis claims (Checkpoints 02, U02, 04). **Classified as instructed; NOT reproduced**

| reported claim | class used here | reproduced? |
|---|---|---|
| QED survival windows (300 keV·60° fails; four others survive) | NUMERICAL (principal-reported) | no |
| Pauli saturation: 63 extra electrons give 1.40× signal for 65× energy | NUMERICAL (principal-reported); mechanism consistent with VR-27 | qualitatively |
| fixed-band saturation | analytical mechanism with numerical support (PROOF-DRAFT level) | no |
| universal Slater-determinant SNR ceiling 0.0581 | **HYPOTHESIS (unproven)**; needs a state-independent variance lower bound | no; VR-27 levels are higher, but comparability is unknown |
| 2-D Coulomb–SNR invariance | conditional scaling law (PROOF-DRAFT) | no |
| neutral fermions necessarily overcome collective limits | HYPOTHESIS | no |
| QED IR double counting resolved | PROOF-DRAFT (preliminary) | no |
| real photons leave the measurement region | geometry-dependent; not a general claim | no |
| full-tensor stabilization impossible | **unsupported**; not adopted; VR-30 is evidence against it in the model | — |
| joint optimisation improves stability | NUMERICAL, supported in truncated models; VR-30 extends this to all channels and T_uu | yes, in-model |
| complete QED negativity | HYPOTHESIS (H-QED1/H-QED2) | no |
| R03: SNR 1.165, positive energy 1.57×, T₀₀ noise 1.29× vacuum | NUMERICAL (principal-reported) | similar SNR found (VR-30) |
| principal's consistency estimate: SNR ≈ 0.042 with the remaining channels | NUMERICAL estimate | **not reproduced**: VR-30 keeps SNR ≈ 1.2–1.6 with all channels in the model; the windows may differ |
| synchrotron critical energy as a real/virtual boundary | not a sharp boundary (principal); recorded | — |
| Coulomb energy as null stress | not null stress (principal); recorded | — |
