# Claim ledger, addendum V3 (13 Dec 2026)

This addendum extends `CLAIM_LEDGER.md`, which is left unedited. It uses the same taxonomy. The records are in
`VERIFICATION_RECORDS_03.md`.

**Nothing listed here has been independently peer reviewed.** Agreement between AI lineages does not promote a claim.

## PROVEN-INTERNAL (new or promoted)

| id | statement | record | note |
|---|---|---|---|
| W4 | A two-electron (opposite-spin) state has a fixed-transverse-point double-null T_vv below the Fragoso–Guo bound by a factor in **[1.86256, 1.87746]**. This holds for every m ≥ 0 with b₀ ≥ 50 m². | VR-28 | computer-assisted interval enclosure; promotes cycle-1 C4 for the lower bound 1.8626 only |
| W3+ | A single electron violates the corrected massive bound for m ≥ 0.967/σ and the printed bound for m ≥ 0.484/σ. | VR-29 | deliberately conservative thresholds |
| S1 | ρ(A, B) = −1 ⇔ ψ is an eigenvector of A + cB with c = σ_A/σ_B | VR-32 | elementary |
| S2 | σ_A σ_B ≥ \|⟨[A, B]⟩\|/2. The bound is state-dependent; **no impossibility follows from it** | VR-32 | elementary |
| S3 | T_vv is block-diagonal in m_z for axially symmetric windows | VR-32 | elementary |

## ESTABLISHED (literature, READ)

| id | statement | record |
|---|---|---|
| Lit-1 | The scalar DSNEC (2111.05772) is stated at the same fixed transverse point. The fermionic failure is a genuine boson–fermion difference. | VR-33 |
| Lit-2 | 2405.05963 does not depend on 2405.10228. | VR-33 |

## NUMERICAL (in-model; not continuum-certified)

| id | statement | record |
|---|---|---|
| N-E1 | Energy-penalised quasi-free ground states reach a T_vv SNR of 12.6 at ⟨H⟩ = 1.16 ħc/σ and of 2.7 at ⟨H⟩ = 0.18 ħc/σ (m = 0, σ = 1). | VR-27 |
| N-E2 | Number-conserving Slater states saturate at SNR 0.147 (electrons only) and 0.368 (electrons and positrons). | VR-27 |
| N-J1 | With joint T_vv + c·T₀₀ optimisation (c = 0.1) the model reaches SNR_vv of 1.2–1.6, with T₀₀ and T_uu noise below vacuum and finite ⟨H⟩. This includes all channels, pair terms and T_uu. | VR-30, VR-31 (grid- and MZ-converged to 3 × 10⁻⁵ in the discretisation family) |
| N-J2 | In the same family, sd T₀₀ is at least 2.85 × \|mean T_vv\|. **The absolute-noise barrier is weakened, not removed.** | VR-30 |

## Principal-reported (Checkpoints 02, U02, 04; sources not available here)

These are classified as the principal instructed (VR-34):

| claim | class |
|---|---|
| fixed-band saturation | analytical mechanism with numerical support |
| universal Slater-determinant SNR ceiling 0.0581 | **unproven (HYPOTHESIS)** |
| 2-D Coulomb–SNR invariance | conditional scaling law |
| neutral fermions necessarily overcome collective limits | HYPOTHESIS |
| QED IR double counting resolved | preliminary |
| real photons leave the measurement region | geometry-dependent |
| full-tensor stabilization impossible | **unsupported** |
| joint optimisation improves stability | supported in truncated models (and in the VR-30 model) |
| complete QED negativity | promising but unresolved |

## SUPERSEDED

| id | item | reason |
|---|---|---|
| v10 | `v10_channel_noise_budget` energies and SNRs | It filled zero eigenvalues, giving ⟨H⟩ ≈ 1.7e3. The vacuum quantities remain valid. Replaced by v10b. |

## Corrections

- VR-01 said "abstract only" for 2405.10228. It has been READ since VR-16 (VR-25).

## Not claimed

- No stable negative-energy source has been found.
- No continuum optimality, no implementability, and no QED result is claimed.
