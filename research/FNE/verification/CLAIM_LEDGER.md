# FNE claim ledger: Claude lineage and audited Ernest claims (13 Dec 2026)

## How to read this ledger

This ledger applies the principal's status taxonomy (13 Dec 2026) to:
- every claim made in the Claude lineage (Campaign II falsification `eb1d7e9`, FNE-V `2953e21`, and this update);
- every Ernest claim audited so far.

**Labels used earlier.** "VERIFIED", "CONFIRMED", "PROVEN" and "PROVEN (sketch)" in earlier files are superseded by the
labels below. The old files are not edited. Where they differ, this ledger governs.

**Peer review.** No result here has been independently peer reviewed. No result is EXTERNALLY-VERIFIED. Agreement
between this lineage and Ernest's is internal reproduction, not peer review. No claim is promoted because several
agents agree.

### Status classes

| class | meaning used here |
|---|---|
| ESTABLISHED | standard textbook or literature mathematics/physics. Literature items are marked *recalled* or *principal-reported* unless actually read. |
| PROVEN-INTERNAL | a complete argument written down and checked inside this lineage: by hand plus CAS, Lean, or interval arithmetic. Not peer reviewed. |
| PROOF-DRAFT | an analytical argument whose steps are not all written or checked to the standard above. |
| NUMERICAL | supported by computation only. Floating-point, not certified, unless stated otherwise. |
| HYPOTHESIS | a working conjecture. |
| EXPERIMENTAL-PROPOSAL | a proposed measurement. None is active. |
| EXTERNALLY-VERIFIED | checked by an independent outside party. **No entries.** |
| RETRACTED | withdrawn; not to be reinstated. |

### Fields

Each record gives:
- **S**: statement;
- **A**: assumptions;
- **E**: evidence;
- **U**: uncertainty;
- **D**: dependencies;
- **F**: what would falsify it;
- **P**: publication status.

"P: internal" means internal only, unpublished, not submitted.

---

## 1. PROVEN-INTERNAL

### L1 Spin decoupling of the free Dirac null stress (Claude, FNE-V Lemma 1)
- **S:**
  - A Λ₊(p) A = (a/E) A with A = (1−α_z)/2.
  - The smeared T_vv therefore splits into two identical scalar copies with particle kernel
    (2π)⁻³ (a+a′)/2 √(aa′/(EE′)) F̂.
- **A:** free Dirac field, any m ≥ 0; F̂ a tempered sampling transform.
- **E:**
  - hand proof (`PROOFS.md` Lemma 1);
  - sympy S1–S4;
  - Lean `A_idem`, `AHA`, `A_Lplus_A`, `A_Lv_A` (no sorry; standard axioms).
- **U:** the Lean files check the matrix identities, not the second-quantized statement.
- **D:** none.
- **F:** a momentum where A Λ₊ A ≠ (a/E) A.
- **P:** internal.

### W1 CP084 DSNEC counterexample (Ernest; certificate independently enclosed by Claude)
- **S:** at a fixed transverse point, unit-SD Gaussian double-null sampling of free Dirac T_vv admits finite-energy
  Slater states with expectation → −∞. One packet already has a strictly negative value (≤ −2.209e-7).
- **A:** free Dirac field; fixed transverse point; unit-SD Gaussians in u and v; any m ≥ 0.
- **E:** interval enclosure [−2.23544e-7, −2.20925e-7] (`v01`); kernel from L1; Slater additivity.
- **U:** the computer-assisted step relies on mpmath interval rounding.
- **D:** L1, interval arithmetic.
- **F:** an error in L1, or in the enclosure code.
- **P:** internal; flagged to Ernest's PRs #101 and #102 as a comment only.

### W2 FNE-005 two-electron witness (Ernest; enclosed independently by Claude)
- **S:** a two-electron Slater state gives ⟨T_vv⟩ / (1/(96π³)) ∈ [−1.31692, −1.30604].
- **A:** as for W1.
- **E:** `v07`, VR-16.
- **U:** same as W1.
- **D:** L1, VR-16 normalization (read from the paper).
- **F:** a normalization mismatch with the paper. The paper's own Eqs. 3, 4, 24, A.6 and A.7 were checked.
- **P:** internal.

### W3 Single electron below the massive Fragoso–Guo bound at m = 2
- **S:** with the corrected threshold, the ratio of Eq. (46) to the massless bound is ≤ 13e⁻⁴ < 0.24 at m = 2. One spin
  of W2 gives ratio 0.656.
- **A:** as in VR-16.
- **E:** an elementary Gamma-tail argument (VR-16), re-derived.
- **U:** low.
- **D:** W2.
- **F:** an algebra error in (uv − m²)³/(6v²).
- **P:** internal.

### L7 CP085 occupation inequality K + Q ≥ 0 (Claude, FNE-V Lemma 7)
- **S:** K = 2√(aa′)∫(−s)h(a+s)h(a′+s)ds, so K + Q is a Gram-type positive kernel.
- **A:** CP085 setting.
- **E:** an exact identity (`PROOFS.md` Lemma 7), with numerical λ_min(K+Q) at rounding level (`v05`).
- **U:** the identity is complete; the surrounding CP085 bound is classified separately (P-CP085).
- **D:** none.
- **F:** a sign error in the identity.
- **P:** internal.

### R-FG Forensic statements about arXiv:2405.10228v2
- **S:**
  - fixed transverse point (Eq. 24);
  - inconsistent threshold (Eq. 42 versus Eq. 44);
  - the Eq. 32→33 step is not an identity (ratio 1 + erf(√2 b));
  - A's eigenvalues are misstated.
- **E:** paper text READ (VR-17).
- **U:** statements about one version (v2) of the text.
- **F:** a v3 or erratum, which should be checked before any external use.
- **P:** internal. **No contact with the authors without the principal's authorization.**

### S-FNE003 FNE-003 algebraic core
- **S:** identities A1–A4 of VR-18.
- **E:** sympy and numerics (`v06`).
- **D:** none.
- **F:** a counterexample to an identity.
- **P:** internal.

### S-FNE005 FNE-005 pair-spectrum reduction and constants
- **S:**
  - spin sum 2λ_pλ_q/(E_pE_q);
  - phase-space factor (π/4)(k·P)⁴ b³(1/3 − b²/5);
  - C_w = 1/(240π²);
  - ĝ* = 8J₂(x)/x², I[g*] = 16;
  - CII-04's |b|²_HS, π/15 and 1/(3840π²).
- **E:** `v08`. Exact or closed-form, with numerics to ≤ 1e-11 (I[g*] closed form; quadrature 15.998).
- **P:** internal.

## 2. PROOF-DRAFT

| id | statement | A | E | U / what is missing | F | lineage |
|---|---|---|---|---|---|---|
| T5 | ∫ω³\|f̂_t\|² = ∞ ⇒ T_vv(f) unbounded below on finite-particle states (Ḣ^{3/2} necessity, no budget) | hypothesis (H) of `PROOFS.md`; product sampling | BCS packet-product construction; Lean `pair_gain_bound` for the algebra | packet-overlap estimates are sketched, not written in full | an f with ∫ω³\|f̂\|² = ∞, satisfying (H), and a finite lower bound | Claude |
| P4 | longitudinal direction unsampled ⇒ one-particle infimum −∞ | product sampling, y,x sampled | reflected-sheet construction + Campaign II F2 numerics | sketch | finite one-particle infimum for such sampling | Claude |
| L3 | one transverse direction unsampled ⇒ one-particle infimum ≥ λ₂(g) | λ₂(g) > −∞ | complete reduction by translation invariance | **conditional**: λ₂ finite is NUMERICAL (−3.23533e-4) | λ₂ = −∞ | Claude |
| P6 | moment restoration for the stated family | stated family only | algebra (Lean `moment_family`) | sufficiency in general not established | — | Claude |
| L2c | BdG trace formula in the continuum | Hilbert–Schmidt/trace-class hypotheses | finite-dimensional formula ESTABLISHED | continuum hypotheses not verified for the 4-D Gaussian | — | Claude/Ernest |
| P-CP085 | ⟨S_v⟩ ≥ −C*√(N P_u/L_u)/L_v³, C* = 0.02298 | CP085 setting | L7 (PROVEN-INTERNAL) + C* reproduced to 15 digits | the remaining steps of CP085 are Ernest's draft | a state violating the bound | Ernest |
| FNE-003 | finite unrestricted lower bound for 4-D Gaussian sampling, constant C_Σ | Gaussian windows | S-FNE003 checked; domain and finiteness argument read | C_Σ finiteness bullets and form closure not re-proven; C_Σ ≈ 0.084 uncertified | a state below −C_Σ | Ernest |
| FNE-004 | Gaussian rank classification; τ⁻⁴ rate | Gaussian, lower-rank by convolution | read; 9/8 and 3n−√(n(1−n)) arithmetic checked | τ⁻⁴ upper and lower arguments not re-proven | — | Ernest |
| FNE-005 R1/R2 | under ⟨H^s⟩ ≤ M the infimum is finite iff J_s < ∞; temporal test μ ∈ H^{(4−s)/2} | free Dirac, F = μ⊗w class | constants checked (S-FNE005); agrees with T5 at s = 1 | the CAR marginal argument and the sharp coefficient were read, not re-proven | — | Ernest |
| FNE-005 U1 | finite unrestricted bound for w∗w, w = g² Schwartz with moment conditions | stated | signed-shell identity checked (A1); Gaussian case of moment cancellation checked (A2) | the non-Gaussian exchange argument was not checked | — | Ernest |
| FNE-005 g* | (8/3π)(1−t²)^{3/2} minimizes the leading deficit among gates on [−1, 1] | normalized, nonnegative | FT and I = 16 checked; alternatives larger | minimality uses a cited identity (principal-reported) | a profile with I < 16 | Ernest |
| FNE-T01 | fixed mean energy is not enough below spatial H^{1/2}; C07 retraction | Schwartz time gate | read | not re-derived | — | Ernest |
| FNE-T02 | spatial H^{1/2} is the sharp universal endpoint at fixed mean energy; full-tensor instability | stated | read; total-variance identity ESTABLISHED | not re-derived | — | Ernest |
| CII-04 C27–C29 | moment threshold s* = 2α−3; joint-cost frontier; repeatability | 2 < α ≤ 5/2, Gaussian space | constants checked (VR-20) | frontier and error estimates not reproduced | — | Ernest |

## 3. NUMERICAL

| id | statement | evidence | uncertainty | lineage |
|---|---|---|---|---|
| N-4D | isotropic 4-D Gaussian (σ = 1, m = 0) full-Fock infimum ≈ −2.4643e-4 (Claude) versus −2.3242e-4 (checkpoint) | `v03d` | particle-sector discrepancy of 8.6% unresolved; **an estimated continuum extremum, not exact** | Claude / Ernest |
| N-mass | m = 2: λ_min = −3.619e-11 (converged); pair fraction ~1% | `v03b`, `v03d` | particle-sector grid sensitivity (−2.0 to −2.6e-9) | Claude |
| N-CII | α = 9/4: N2 ~ Λ^{1/2}; thin-shell decay ~ exp(−c m²) | Campaign II `results/` | fits over a finite range | Claude |
| N-λ₂ | two-dimensional one-particle infimum λ₂ = −3.23533e-4 σ_v⁻³σ_u⁻¹ | cycle-1 | discretization | Claude |
| N-R | witness robustness margins R = 0.0081 (W2), 0.062 (W1), up to ~0.18 (grid search) | `v09` | crude metric; grid-dependent | Claude |
| N-CII03/06 | aperture SD ratios; C37 SNR > 11 | Ernest reports | **not reproduced** | Ernest |
| N-CII04 | joint-noise frontier values 6.05 and 3.84 | Ernest report | not reproduced | Ernest |

## 4. HYPOTHESIS

| id | statement | what would support it | what would falsify it |
|---|---|---|---|
| H-3/2 | for product sampling with ∫ω³\|f̂_t\|² < ∞ (α ∈ (2, 5/2]), T_vv(f) is bounded below without a budget | a proof of an unrestricted bound for Gamma-type onsets | an explicit sequence of finite-energy states → −∞ |
| H-QED1 | in QED (photon-mass regulator, small α), single-electron wavepackets still give strictly negative fixed-transverse-point double-null T_vv | robustness margins (N-R) far exceed α/π; exact form-factor reduction (REPORT §7) | one-loop gravitational form factors whose correction exceeds R(f) on the witness support for every witness |
| H-QED2 | in QED the fixed-transverse-point double-null T_vv is unbounded below | a stacking construction with two-body O(α N²) terms controlled | a QED energy inequality at a fixed transverse point |
| H-area | an area-smeared (transverse-averaged) fermionic double-null bound exists | the other lineage's transverse-Gaussian numerics; L3 | an unbounded sequence with transverse smearing |

## 5. EXPERIMENTAL-PROPOSAL

None active. FNE has no experimental proposal at present. CII-03, CII-04 and CII-06 discuss detector noise
theoretically only. The NBS-01 telescope-time question is a separate programme and is not FNE.

## 6. RETRACTED (not to be reinstated)

Ledger of the principal, 13 Dec 2026, plus Claude-lineage items:

1. H² temporal threshold (replaced by the Ḣ^{3/2} label; FNE-V VR-06, FNE-T01).
2. Universal massive pair dominance (FNE-V VR-08).
3. Universal quartic mass suppression of particle backflow (VR-08; Campaign II thin-shell exp(−c m²)).
4. Full-rank covariance sufficient for arbitrary non-Gaussian sampling.
5. Universal Compton wall.
6. Classical EM positivity theorem.
7. Phase oscillation as decoherence.
8. Fixed mean energy as a guarantee of local stability (FNE-T01, FNE-T02).
9. Numerical convergence as proof of continuum optimality.
10. Campaign II C07 (as recorded in FNE-T01).
11. Claude lineage, Campaign II f1: asymptote coefficient /120 → /480 (SUPERSEDED file kept).
12. Claude lineage, Campaign II f3c: kernel factor dropped (INVALID file kept).

## 7. Dependency summary (additions to `DEPENDENCIES.md`)

```
L1 ──► W1, W2, W3, N-4D, N-mass, N-R, L3, P4, T5
W2 ──► W3
L7 ──► P-CP085
S-FNE003 ──► FNE-003      S-FNE005 ──► FNE-005 R1/R2, g*, CII-04 constants
T5  ≈ FNE-005 R2 (s = 1), internal agreement only
N-R ──► H-QED1 (motivation only)
```
