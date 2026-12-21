# FNE-V verification records, part 2 (13 Dec 2026)

This file adds records VR-16 … VR-24 for the documents supplied with the principal's 13 Dec message. It does not
edit `VERIFICATION_RECORDS.md`. Every status label here uses the taxonomy in `CLAIM_LEDGER.md`:

- ESTABLISHED
- PROVEN-INTERNAL
- PROOF-DRAFT
- NUMERICAL
- HYPOTHESIS
- EXPERIMENTAL-PROPOSAL
- EXTERNALLY-VERIFIED
- RETRACTED

**Nothing here has been independently peer reviewed.** "Verified" below means only that the check described was carried
out inside this lineage, with my own code or algebra.

## Access register, update

| item | status now | how it was read |
|---|---|---|
| arXiv:2405.10228v2 (Fragoso & Guo), full text | **READ** (v2 PDF supplied by the principal; earlier only the abstract) | pdftotext; equations checked in context |
| FNE-003 (four-dimensional Gaussian bound) | READ | PDF |
| FNE-004 (Gaussian rank classification) | READ | PDF |
| FNE-005 (resource theorem, sharpness, unrestricted sampling, two-electron certificate) | READ | PDF |
| FNE-T01 (proof and campaign reconciliation) | READ | PDF |
| FNE-T02 (sharp spatial Sobolev endpoint) | READ | PDF |
| FNE-CII-03 revised, CII-04, CII-06 | READ (CII-03 and CII-06 skimmed past their claims pages) | PDF |
| Ernest CP084 PDF | READ | PDF |
| an independent CP084 check from another lineage ("report.pdf", gravity-research external check) | READ | PDF; **its claims are recorded, not adopted** |
| Ernest's reproduction archives (`check.py`, reproduce.sh, data) | **not supplied** | — |
| FNE-001, -002, -006 … -014; G01–G04 source text | **not supplied** | — |

The literature cited inside these reports is **principal-reported**, not read by me. That covers Ford–Helfer–Roman,
Fewster–Mistry, Bostelmann–Fewster, Dyda–Kuznetsov–Kwaśnicki, Foschi and Fliss–Rolph.

---

## VR-16 FNE-005 p.10: an independent two-electron witness against the Fragoso–Guo Gaussian bound. **PROVEN-INTERNAL (computer-assisted)**

**Claim (Ernest).** Take one free Dirac field at a fixed transverse point, T_vv with v = t + z, and unit-SD normalized
Gaussians in u and v.
- The state is a Slater determinant of two orthogonal good-spin electrons with wavefunction f(a)h(b)/√(2π).
- f ∝ √a (1 − 11a/4 + 67a²/40) on [1/100, 5/4].
- h = 1/√20 on [b₀, b₀+20], with b₀ = 1 + 25m².
- Claimed expectation: 2AB/(4π²) ≈ −4.4059605e-4.
- Claimed ratio to the bound −1/(96π³): greater than 1.3071.

**Independent checks** (`code/v07_fne005_two_electron.py` → `results/v07_fne005_two_electron.json`):

1. *Spinor.*
   - U = √(a/E)[1 + (mβ + α⊥·p⊥)/(2a)] r, with α_z r = −r, is a unit positive-energy eigenvector.
   - A U = √(a/E) r, and the two spins are orthogonal.
   - Checked at random (a, b, θ, m); maximum residual 8.3e-15.
2. *Normalization of Eq. (50).*
   - With the paper's |ĝ|² = σe^{−σ²ω²}, f = g² has mass 1/(2√π) and variance σ²/2. Both reproduced to 30 digits.
   - At σ = √2, rescaling both factors to unit mass gives exactly −1/(96π³) = −3.3595348e-4.
3. *Reduced kernel.*
   - Same derivation as VR-01: Lemma 1 of `PROOFS.md`, plus the Jacobian d³p = 2E da db dθ.
   - It gives AB/(4π²) per spin, with no dependence on m or b₀.
4. *Values* (mpmath, 30 digits).
   - A = −0.0036137767707.
   - B = 2.406628274631. The closed form 2[√(π/2) erf(20/√2) − (1 − e^{−200})/20] agrees.
   - Two-spin expectation −4.4059604626e-4. Ratio to the bound 1.31147932.
5. *Rigorous enclosure.*
   - A is enclosed with an n = 200 midpoint rule in interval arithmetic (mpmath.iv). The remainder h⁴/24·(F_xx + F_yy)
     is enclosed cellwise, and the normalization integral is exact (rational).
   - A ∈ [−0.00362878, −0.00359879].
   - Using B > 2(√(π/2)(1 − 10⁻⁸⁰) − 1/20), the ratio is ∈ **[1.30604, 1.31692] > 1**.

**Verdict.**
- The witness violates Eq. (50) (equivalently Eq. (2)) as normalized. My enclosure is consistent with Ernest's
  rational enclosure A = −0.003613777 ± 7.3e-8.
- This witness is a second one, distinct from CP084's two-bin vector. It is *not* fully independent of CP084: both use
  the same reduced kernel, which I derived myself (Lemma 1).
- The margin depends on the normalization matching the paper. From the paper's own text I checked:
  - its T₊₊ (Eqs. 3, 4, A.6, A.7) equals Re ψ†A i∂₊ψ with A = (1 − α₁)/2;
  - its smearing (Eq. 24) is ∫dx⁺dx⁻ f₊f₋, the same as mine.
- The Slater stacking over disjoint b-bands makes the violation unbounded, whatever finite convention factor applies.
- *Massive case.* Ernest's tail bound, that the ratio of Eq. (46) to the massless bound is ≤ Pr(X + Y ≥ 4d) with
  X ~ Γ(2), Y ~ Γ(1), was re-derived by me:
  - the integrand factorizes as (vu³/6)(1 − d/(uv))³;
  - X + Y ≥ 2√(XY) ≥ 4d;
  - the sum is Γ(3), so the tail is e^{−4d}(1 + 4d + 8d²).
  - At m = 2 with the corrected threshold (d = 1) the tail is 13e⁻⁴ ≈ 0.238. One spin alone gives ratio 0.656 to the
    massless bound, so a **single electron violates the massive bound at m = 2** (PROVEN-INTERNAL, elementary).

**Smoothness.** f and h have jumps at the support edges. The expectation is a bounded quadratic form on L² over the
bounded rectangle, because the kernel is bounded there. So smooth compactly supported approximants keep a strict
violation. Each approximant has compact momentum support, hence finite energy.

## VR-17 arXiv:2405.10228v2, forensic points. **Text READ; statements below are about the paper's text**

| point (from CP084, FNE-005, or the other lineage's check) | what the v2 text says | status |
|---|---|---|
| The bound is at a fixed transverse point | Eq. (24): ∫dx⁺dx⁻ :T₊₊:(x⁺, x⁻, 0⊥) f₊f₋; §2: "put all the other inputs to zero" | **confirmed by reading** |
| Mass-shell threshold | Eq. (42): 4k₊k₋ = k⊥² + m²; Eq. (44) domain: D = {k₊k₋ ≥ m²}. These are inconsistent; the correct domain is k₊k₋ ≥ m²/4 | **confirmed by reading** |
| Eqs. (32)→(33) | Eq. (33) replaces the half-line (μ₋ ≥ 0) product ĝ(−k₋+μ₋)ĝ(k̃₋−μ₋) by its average with the reflected term. On the diagonal, with unit-SD sampling, the half-line coefficient divided by the averaged one is 1 + erf(√2 b), which is not 1 (1.9545 at b = 1; recomputed analytically) | **confirmed: the "=" is not an identity** |
| Eq. (2) / Eq. (50) prefactor | both read −1/(96π⁴σ₊³σ₋), consistent with Eq. (49). §3.2 prose mentions "our pre-factor 1/(48π⁴)" when comparing with the boson case | internal prose inconsistency only (minor) |
| "A has eigenvalues 0, 0, 2, 2" | A = (1 − L)/2 (Eq. A.7) has eigenvalues 0, 0, 1, 1. Eq. (36)'s spin sum (1 − k₁/ω)/V fits 0, 0, 1, 1 | **confirmed** misstatement; it does not affect the counterexample |
| Eq. (46) polynomial | vu³/6 − m²u²/2 + m⁴u/(2v) − m⁶/(6v²) = (uv − m²)³/(6v²) | **confirmed** (algebra) |
| Other lineage: "particle-sector c-number for μ₊ < 0 diverges linearly in k₋" | not re-derived here | **recorded, not adopted** |

The counterexample (VR-01, VR-16) does not depend on any of these diagnoses.

## VR-18 FNE-003: four-dimensional Gaussian bound. **PROOF-DRAFT (Ernest); algebraic core checked**

Checks (`code/v06_fne003_identities.py` → `results/v06_fne003_identities.json`):

- **A1** *Signed-shell identity*, checked symbolically (sympy): ee′(a+a′)/2 = M_e[F(M_a, M_q) + d_a²/4 + |d_q|²/16] − d_e(M_a d_a/2 + M_q·d_q/8), with F = a² + (|q|² + m²)/4, on both signed shells. **True.**
- **A2** *Gaussian second-moment cancellation.* For ξ ~ N(M, V) with symbolic V, the V-terms of the symbol remove every
  second-moment correction of ξ_e F(ξ_a, ξ_q) exactly. **True** (Isserlis, symbolic).
- **A3** *Window product.* ĝ₁(ξ−P)ĝ₁(ξ−P′) = e^{−dᵀS₁d/2} e^{−2(ξ−M)ᵀS₁(ξ−M)}. **True** (numerical, random SPD S₁).
- **A4** *CAR rearrangement.* :O†O: = O†O − ‖B‖² = ‖A‖² − OO†. **True** (Fock space for 2 modes).

Not independently proven by me:
- the form-domain and closure argument;
- the four-bullet finiteness argument for C_Σ;
- the value C_Σ ≈ 0.08413 (m = 0, Σ = I), which is uncertified.

C_Σ is not directly comparable with my numerical optimum (−2.4643e-4, isotropic σ = 1 in (t, x, y, z)). The FNE-003
coordinates X = (u, v−u, −x, −y) define a different Gaussian family, so the sharpness of C_Σ is unknown.

## VR-19 FNE-005 resource theorem (R1, R2), sharp coefficient, optimal gate. **PROOF-DRAFT (Ernest); constants checked**

Checks (`code/v08_fne005_cii04_constants.py` → `results/v08_fne005_cii04_constants.json`):

- *Pair spin sum.* Σ_rl|U_r†(1−α·n)V_l|² = 2λ_pλ_q/(E_pE_q). Maximum error 1.8e-15 over 50 random (p, q, n, m).
- *Pair phase-space reduction.*
  - The claim is ∫d³p d³q δ⁴(P−p−q)(λ_p−λ_q)²/4 · 2λ_pλ_q/(E_pE_q) = (π/4)(k·P)⁴ b³(1/3 − b²/5).
  - I integrated in the lab frame (radial root-finding, Gauss–Legendre over directions) for three (P, m), including
    moving P. Relative error ≤ 6e-14.
  - This fixes the garbled PDF factor as **b³**(1/3 − b²/5).
- C_w = 1/(240π²) (exact).
- *Optimal gate.*
  - The Fourier transform of g* = (8/(3π))(1−t²)₊^{3/2} is 8J₂(x)/x² (error 1e-11).
  - I[g*] = 64∫J₂²/x = 16 (closed form ∫₀^∞J_ν²/x = 1/(2ν); quadrature 15.998).
  - Three other normalized compact profiles give I = 18.7, 30.6 and 63.6, which is consistent with minimality.
  - Minimality itself rests on a cited fractional-Laplacian identity (Dyda et al., principal-reported), so it stays
    PROOF-DRAFT.
- *L(u).* Zeros 1.19136 and 3.91122; the null stress (∝ −L) peaks at +0.548147 at u = 2.13262. The magic angle is
  54.7356°. All match FNE-005.
- *Gaussian-time asymptotics.*
  - J₁τ⁴ → C_w/2, so D₁ ~ √(2MC_w) τ⁻² and D_s ~ √(2MC_wΓ((5−s)/2)) τ^{−(5−s)/2}.
  - Instantaneous sampling needs s > 5.
  - The pair probability is MΓ(3/2)τ.
  - Peak deficit divided by vacuum rms is 2√(Mτ/Γ(5/2)).
  - All re-derived by hand (elementary Gamma integrals) and consistent.

**Relation to my Theorem 5.**
- FNE-005 R2 at s = 1 (fixed mean energy) and my Theorem 5 (no budget) both identify ∫ω³|f̂_t|² as the temporal test,
  that is, the Ḣ^{3/2} label.
- The constructions differ: vacuum-plus-one-pair states versus BCS products. This is agreement between two internal
  lineages, **not independent peer review**.

## VR-20 CII-04: fluctuation and joint-noise claims C27–C29. **PROOF-DRAFT (Ernest); constants checked; frontier numbers NUMERICAL (not reproduced)**

Checked:
- b(n) = −(n_z/2) L_n P L₋n has |b|²_HS = n_z²(1−n_z²)/8.
- L_n(1−P)L₋n = −L_n P L₋n (error 1.5e-16).
- ∫|b|²dΩ = π/15.
- The vacuum constant is 1/(3840π²), re-derived with r = ω/2.
- The α = 9/4 growth π/√(2ε) is elementary.

Not reproduced:
- the joint-cost frontier values 6.05 and 3.84;
- the moment threshold s* = 2α − 3;
- the continuum error estimates (§05–07).

## VR-21 FNE-004, FNE-T01, FNE-T02. **PROOF-DRAFT (Ernest); read, partially checked**

- *FNE-004.*
  - Two-band determinant ratio ((a₀+2a₀)/2)²/(a₀·2a₀) = 9/8 (arithmetic checked).
  - Spacelike-plane value 3n − √(n(1−n)) < 0 at n = 0.01 (checked: −0.0695).
  - The τ⁻⁴ rate argument was read; it is not independently proven.
- *FNE-T01* (fixed-mean-energy counterexample family w_β): read, not re-derived.
- *FNE-T02.*
  - Sharp spatial H^{1/2} endpoint: read, not re-derived.
  - The covariance identity C_mix = (1−p)C₀ + pC_Q + p(1−p)μμᵀ is the law of total variance (ESTABLISHED, elementary).
  - The resulting sd/|mean| ≥ √((1−p)/p) for rare-state mixtures is elementary.
  - The log-cusp density example is not re-derived.

## VR-22 Consistency of my earlier records with FNE-005 p.9 (hyperplane supports). **No conflict**

FNE-005 states that any probability measure supported on an affine hyperplane fails without a budget, including the
timelike plane y = 0 tangent to k. Its construction there is a Slater sum of disjoint shifts, each of order −b^{−1/2},
which diverges.

My Lemma 3 asserts only that the **one-particle** infimum is bounded when one transverse direction is unsampled. It
already records that the sum over negative modes diverges (cycle-1 C9). The statements are compatible, and VR-11 stands
as written: it concerns one-particle behaviour.

## VR-23 CII-03 revised and CII-06. **NUMERICAL (Ernest); not reproduced**

- *CII-03:* ball versus Gaussian aperture SD/deficit ratios (191.25 and 201.99), and the energy-density sign changes.
- *CII-06 C37:* a determinant state whose forward deficit exceeds eleven times its own standard deviation, with a large
  positive T₀₀ in the same window.
- The variance formula V = ‖(1−P)TP‖²_HS for a quasi-free (Slater) state is standard (ESTABLISHED).
- The claimed computer-assisted moment bound cannot be checked without Ernest's matrices and code.
- **Next audit item:** request the CII-06 archive and reproduce C37 with independent code.

## VR-24 Robustness margin of one-particle witnesses (scoping for interacting QED). **NUMERICAL**

`code/v09_witness_robustness.py` → `results/v09_witness_robustness.json`.

**Margin.** If the reduced kernel K ≥ 0 is perturbed to K(1+ε) with |ε| ≤ η on the witness support, the witness stays
negative whenever η < R(f) := −⟨f, Kf⟩/⟨|f|, K|f|⟩.

| witness | R |
|---|---|
| FNE-005 polynomial | 0.00812 |
| CP084 (3, −1) two-bin | 0.0618 |
| best found, 60-point grids on [0, L], L = 0.6 … 5 | 0.18 … 0.037 (grid-dependent, not claimed optimal) |

**Reading.** All of these margins exceed α/π ≈ 0.0023. They are **not** a QED result, for three reasons:

1. QED corrections enter through gravitational form factors with new spin structures, not only multiplicatively.
2. Fixed-transverse-point sampling admits arbitrarily large transverse momentum transfer.
3. Multi-electron Slater stacking acquires O(α) two-body terms whose number grows like N².

See `REPORT_FNE-V2.md` §7.
