# FNE-V report 2: reclassification, new audits, and scoping of the interacting-QED question

Claude lineage, 13 Dec 2026. This is an internal research record. It is **not peer reviewed**, not submitted and not
published. Status labels follow `CLAIM_LEDGER.md`. Records are in `VERIFICATION_RECORDS_02.md`.

---

## KISS explanation (plain language)

**What we are testing.** Quantum fields can briefly carry negative energy along a light ray. Physicists have proposed
rules ("energy conditions") that cap how negative a smoothed measurement can be. One published rule for electrons is
the "double-smeared null energy condition" of Fragoso and Guo. It averages over two light-like directions at a single
transverse point.

**What we found.**
1. **The rule is broken by explicit states, and the break is now certified twice.** CP084 found one family of states;
   FNE-005 found a simpler two-electron state. I recomputed the second state with my own code, using interval
   arithmetic, which gives guaranteed error bars. It goes 31% below the rule's floor, with guaranteed bounds
   1.306–1.317 times the floor. Stacking more such electrons makes it as negative as you like. I have now read the
   paper itself and confirmed the specific steps in its proof that fail.
2. **Several earlier labels were too strong.** Some results previously called "proven" are analytical drafts or numerical
   findings. They are now labelled that way (`CLAIM_LEDGER.md`).
3. **Many of Ernest's new formulas check out.** These are the pair spectrum, the time-gate constants, the optimal
   switch-on shape, and the angular constants in the noise analysis. The big theorems are still drafts, because nobody
   outside has re-proved them.

**The big open question.** Real electrons interact with light (QED). Does the negative reading survive? For a single
electron, I found a way to frame it exactly. The answer depends only on three standard "gravitational form factors" of
the electron. The best-known witnesses can tolerate a 0.8–6% change in the relevant interaction kernel before they stop
being negative. QED changes are expected to be well below that in the relevant range, but I have not computed them.
"Arbitrarily negative" (many electrons) is much less clear, because electron–electron interactions grow with the square
of the number of electrons.

**What this does not mean.** No energy source, no gravitational device, and no claim about ordinary energy density. The
negative reading is a smoothed light-like stress at one transverse point, in flat spacetime.

---

## 1. Established and PROVEN-INTERNAL results

- **L1** Spin decoupling of the Dirac null stress: hand proof, CAS, and Lean for the matrix identities.
- **W1** CP084 counterexample: interval-certified one-packet value, plus Slater additivity.
- **W2** FNE-005 two-electron witness (new this turn).
  - Ratio to the Fragoso–Guo floor is ∈ [1.30604, 1.31692], rigorous enclosure (`v07`).
  - Normalization matched to the paper's own Eqs. 3, 4, 24, A.6 and A.7.
- **W3** A single electron violates the threshold-corrected massive bound at m = 2: the tail is ≤ 13e⁻⁴ < 0.24, while
  the witness ratio is 0.656.
- **L7** CP085 occupation inequality (exact identity).
- **R-FG** Fragoso–Guo v2 text read; the following points are confirmed:
  - the fixed transverse point;
  - the threshold inconsistency (Eq. 42 versus Eq. 44);
  - the Eq. 32→33 non-identity (ratio 1 + erf(√2 b));
  - the eigenvalue misstatement.
- **S-FNE003** FNE-003 algebraic core:
  - the signed-shell identity;
  - Gaussian moment cancellation;
  - the window product;
  - the CAR rearrangement.
- **S-FNE005** FNE-005 and CII-04 constants:
  - pair spin sum;
  - phase-space factor (π/4)(k·P)⁴b³(1/3 − b²/5);
  - C_w = 1/(240π²);
  - optimal-gate transform and I[g*] = 16;
  - L(u) zeros and peak;
  - |b|²_HS, π/15, 1/(3840π²).

## 2. Analytical proof drafts

| item | notes |
|---|---|
| T5 (Claude) | temporal Ḣ^{3/2} necessity, no budget |
| P4 (Claude) | longitudinal direction unsampled |
| L3 (Claude) | conditional on λ₂ |
| P6 (Claude) | moment restoration, stated family only |
| FNE-003 (Ernest) | 4-D Gaussian bound |
| FNE-004 (Ernest) | rank classification, τ⁻⁴ |
| FNE-005 R1/R2, U1, g* (Ernest) | resource theorem, unrestricted w∗w bound, optimal gate |
| FNE-T01, FNE-T02 (Ernest) | fixed-mean-energy counterexamples; sharp spatial H^{1/2} endpoint |
| CII-04 C27–C29 (Ernest) | fluctuation and joint-noise claims |
| P-CP085 (Ernest) | energy-constrained bound |

T5 and FNE-005 R2 (s = 1) agree on the Ḣ^{3/2} temporal test by different constructions. This is internal agreement
only.

## 3. Numerical findings

- 4-D Gaussian full-Fock infimum: −2.4643e-4 (Claude) versus −2.3242e-4 (checkpoint). The 8.6% particle-sector
  discrepancy is unresolved. **These are estimated continuum extrema, not exact values.**
- Mass scan:
  - m = 2: λ_min = −3.619e-11, with pairs at about 1%;
  - Campaign II fits: N2 ~ Λ^{1/2} at α = 9/4, thin shell ~ exp(−c m²).
- Witness robustness margins R: 0.0081 (W2), 0.062 (W1), up to ~0.18 on grids (`v09`).
- Not reproduced:
  - Ernest's CII-03 aperture ratios;
  - CII-04 frontier values 6.05 and 3.84;
  - CII-06 C37 (SNR > 11).

## 4. Working hypotheses

- **H-3/2:** unrestricted boundedness for α ∈ (2, 5/2].
- **H-QED1, H-QED2:** see §7.
- **H-area:** a transverse-averaged fermionic bound exists.

## 5. Experimental proposals

None active for FNE.

## 6. Falsified or retracted

All nine items of the principal's 13 Dec ledger, plus:
- C07;
- the Claude-lineage superseded and invalid Campaign II files (`CLAIM_LEDGER.md` §6).

None is reinstated.

## 7. The flagship question: does negative null stress survive interacting QED?

### 7.1 An exact one-particle reduction (PROOF-DRAFT; standard ingredients recalled, not re-read)

**Setting.** Assume an isolated spin-½ one-particle shell of mass m. In QED this needs an infrared regulator, for
example a photon mass. Assume a conserved, symmetric, vacuum-subtracted total stress tensor. Then for a one-particle
wavepacket |ψ⟩ = Σ_s∫ψ_s(p)|p, s⟩, translation covariance alone gives

```
⟨ψ| T_kk(F) |ψ⟩ = Σ_{s,s'} ∫∫ ψ_s(p)* ψ_s'(p') F̂(p − p') ⟨p,s| T_kk(0) |p',s'⟩ .
```

**Form factors.** Lorentz covariance, conservation, hermiticity and parity restrict the matrix element to three form
factors A(t), B(t), D(t), with t = Δ², Δ = p′ − p, P = (p + p′)/2. This is the standard gravitational form-factor
decomposition, *recalled*. For null k:

```
k_μ k_ν ⟨p'|T^{μν}|p⟩ = ū(p') [ A(t) (k·P) k̸ + B(t) (k·P) i k_μ σ^{μρ} Δ_ρ /(2m) + D(t) (k·Δ)² /(4m) ] u(p).
```

- The free Dirac field has A ≡ 1, B ≡ D ≡ 0. This reproduces the L1 kernel.
- Momentum and angular-momentum conservation fix A(0) = 1 and B(0) = 0 (*recalled*).

So, in any theory with such a shell, **the one-particle question reduces exactly to the form factors on the momentum
transfers the witness probes.** No vacuum-polarization or many-body input is needed for one-particle negativity.

### 7.2 Which momentum transfers do the witnesses probe?

At a fixed transverse point, F̂ does not confine Δ⊥. The witnesses use azimuthally uniform packets, so Δ⊥ reaches
2|p⊥|max. Put the b-band at threshold, b ≈ m²/(4a_min), with mσ ≫ 1.

| witness | p⊥²_max / m² | max (−t)/m² |
|---|---|---|
| CP084 two-bin | a_max/a_min − 1 = 2.04 | ≈ 8.2 |
| FNE-005 polynomial | 124 | ≈ 496 |

k·P = a + a′ and k·Δ = 2(a − a′) are both of order 1/σ, so they are small.

### 7.3 Robustness

Suppose the full interacting kernel differs from the free one by a relative amount η, uniformly on the support. Then a
witness stays negative if η < R(f).

- R(f) = 0.062 for CP084.
- R(f) = 0.008 for FNE-005.

For −t ≲ 8m², one-loop QED deviations of A, B and D from the free values are *expected* to be of order α/π ≈ 2×10⁻³,
times an O(1) function of t/m². This is a recalled order of magnitude, **not computed here**.

**H-QED1** (HYPOTHESIS): CP084-type single-electron witnesses remain strictly negative in QED at physical α.

Caveats:
1. B and D add new spin structures. The bound must use |ū Γ u| on the support, not a pure relative change.
2. Charged particles are infraparticles. Sharp one-electron states do not exist without the regulator. The IR-divergent
   part of the t-dependence must be handled with soft-photon dressing, or by the regulator limit taken after the
   expectation.
3. At large −t (the FNE-005 profile), Sudakov-type double logarithms may erode the 0.8% margin. Witnesses with a narrow
   a-ratio are preferred.

### 7.4 Unboundedness (H-QED2, HYPOTHESIS, weaker)

Free-field unboundedness comes from stacking N packets. In QED each pair of electrons contributes O(α) two-body terms
to the sampled stress, and there are about N² pairs, while the gain is only −Nδ. Unboundedness at a fixed transverse
point in QED is therefore **open**, and not suggested by the free result alone.

### 7.5 Falsification and next computation (the strongest unresolved objective)

1. Take the one-loop electron gravitational form factors A, B, D for −t ∈ [0, 10m²] from the literature. This must be
   *read*, not recalled, before use.
2. Compute the CP084-witness expectation with these form factors, using interval-certified quadrature.
3. **Falsifier of H-QED1:** a sign change for every witness in a family whose a-ratio keeps −t ≲ 10m².
4. Independently, search for a QED-compatible bound at a fixed transverse point. Such a bound would falsify H-QED2.

## 8. Unresolved questions

- Particle-sector discrepancy in N-4D.
- H-3/2.
- Continuum certification of any Gaussian optimum.
- Sharpness of C_Σ.
- CII-06 C37 reproduction; this needs Ernest's archive.
- Whether arXiv:2405.10228 has a v3 or erratum. Check before any external communication; contact only with
  authorization.

## 9. Next priorities

1. QED one-particle form-factor test, §7.5 (flagship).
2. Request the CII-06 and FNE-005 reproduction archives, then reproduce C37 and the FNE-005 Js shell ratios
   independently.
3. Write T5 in full: move it from PROOF-DRAFT to PROVEN-INTERNAL.
4. Resolve the N-4D particle-sector discrepancy: angular-channel truncation test.
