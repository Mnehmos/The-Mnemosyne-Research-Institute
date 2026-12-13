# FNE-V verification records (Claude lineage, PR #108)

Independent referee records, 2026-12-13. Each record gives:
- the claim as stated, with its source;
- what I checked, and how;
- counterexample attempts;
- the verdict;
- dependencies (see `DEPENDENCIES.md`).

Verdicts:
- **VERIFIED**: independently reproduced, with a rigorous or certified method.
- **CONFIRMED**: independent proof or independent numerics agree; rigour level as stated.
- **REFUTED**: an explicit counterexample or contradiction.
- **NOT ESTABLISHED**: the cited evidence does not support the claim as stated.
- **DISCREPANT**: independent numbers disagree beyond the stated accuracy.
- **REPAIRABLE**: true under added hypotheses, which are stated.
- **NOT AUDITED**: the source was unavailable, or I did not reach it.

Numerical agreement is reported as evidence, never as proof.

## Access register (what could and could not be audited)

Every branch (111 remote branches), every PR and the repository tree were searched on 2026-12-13.

| requested item | found? | where |
|---|---|---|
| Ernest CP084 (DSNEC counterexample, rational certificate) | yes | `origin/ernest/flagship-01-cp084`, PR #101 |
| Ernest CP085 (finite-momentum lower bound) | yes, audited as VR-15 | `origin/ernest/flagship-01-cp085`, PR #102 |
| Ernest "FNE-001 … FNE-014" archive | **no** | no file, branch or PR with these identifiers |
| "Campaign II" reports other than Checkpoint 01 | **no** | — |
| G01–G04 | **no** | — |
| CII-04 fluctuation-suppression and joint-noise theorems | **no** | — |
| "latest universal generalization checkpoint" | **no** | — |
| unrestricted Gaussian rank classification; fixed-energy and energy-moment classification theorems (source text) | **no** | Checkpoint 01 refers to FNE-004's "rank-four covariance" criterion only in passing |
| Campaign II Checkpoint Report 01 | yes, as text pasted into the request (some formulas did not survive the paste) | this audit |

Priorities 2–5 of the FNE-V mandate therefore cannot be audited from source. Below I audit everything in Checkpoint
01 that bears on them. To audit the rest, the missing documents need to be pushed to a branch or attached.

---

## VR-01 CP084: free-Dirac counterexample to fixed-transverse-point DSNEC, and its rational certificate. **VERIFIED**

**Claim (CP084 README).**
- The two-bin trial vector c = (3, −1)/√10 has expectation −2.222353804e-7.
- The two-bin minimum is −2.311783713e-7.
- A strict bound holds: expectation ≤ −1173005129/12500000000000000 (= −9.384e-8).
- Slater sums over disjoint b-bins tend to −∞; 8192 packets are certified at ≤ −7.68741e-4.

**Checks.**
1. *Kernel.* I independently re-derived the reduced kernel: cycle-1 C2, and here Lemma 1 with Corollary 1a. The
   kernel was cross-checked against position-space Dirac quadrature in cycle-1 E01.
2. *Interval arithmetic* (`code/v01_cp084_certificate.py`, mpmath.iv, 40 digits, outward rounding; 48 cells per bin
   and 192 for B_J).
   - Expectation ∈ [−2.23544e-7, −2.20925e-7].
   - B_J ∈ [0.922797, 0.925805].
   - The certificate inequality holds with a margin of more than a factor 2.
3. *High-precision values.*
   - Two-bin minimum: −2.31178371314e-7.
   - Trial expectation: −2.2223538036e-7.
   - Both agree with CP084 to every digit printed.
4. *Slater extension.*
   - Orthogonality comes from disjoint b-support, and expectations add because the operator is quadratic.
   - The value per packet does not depend on the b-centre (C2: the reduced kernel depends only on b − b').
   - So 8192 packets give ≤ 8192 × (−2.20925e-7) = −1.8098e-3 rigorously. This is stronger than CP084's certified
     −7.687e-4, which used its weaker per-packet bound.

**Counterexample attempt.** I looked for a reason the reduced form could misrepresent the Dirac form.
- Every factor checks out: the spinor good component (LEAN `A_Lplus_A`), the Jacobian, the normal ordering, and the
  absence of a sea mismatch, since all states are particle states.
- No defect was found.

**Not verified.** CP084's forensic statements about specific equations of arXiv:2405.10228. I have only the abstract
(`literature/LITERATURE_2026-12-12.md`), so these remain principal-reported.

**Dependencies.** C2 [P], E01 [N], Lemma 1 [P + LEAN core], interval enclosure [IV].

## VR-02 Checkpoint 01 §1.1: exact full-Fock spin decoupling. **CONFIRMED (PROVEN independently)**

- PROOFS Lemma 1. The core matrix identities A² = A, AH(p)A = −p_z A, AΛ₊A = (a/E)A and AΛ_vA = (a_q/E)A are
  machine-checked in Lean (`lean/FneV/Dirac.lean`, standard axioms only) for all real p and m.
- The checkpoint's numerical check (4.48e-15) was not re-run; it is not needed given the proof.
- Scope: an identity of quadratic forms on finite-particle vectors. The measure-zero set a = 0 is irrelevant.

## VR-03 Checkpoint 01 §1.1: "exact BdG ground-state trace formula over the full Fock space". **REPAIRABLE**

- In finite dimension the formula is standard and correct (PROOFS Lemma 2).
- In the continuum it needs hypotheses that the checkpoint does not state:
  1. The pair block must be Hilbert–Schmidt for the minimizer to lie in the vacuum representation.
     - This holds for the isotropic Gaussian, because the pair kernel decays like a Gaussian in E_p + E_q.
     - It fails for Gamma time sampling with α ≤ 5/2 (Campaign II ledger §1b).
  2. Tr(P₊M⁻P₊) and Tr(P₋M⁺P₋) must both be finite.
  3. The numerical "infimum" must come from nested truncations, or be accompanied by an a-posteriori error bound.
- I evaluate the formula without a divergent sea subtraction using E0 = −Tr(P₊M⁻P₊) − Tr(P₋M⁺P₋) (VR-07).

## VR-04 Checkpoint 01 §1.2: DSNEC audit numbers. **CONFIRMED (numerical values); literature statements NOT AUDITED**

- −1/(96π³) = −3.35953e-4: arithmetic confirmed.
- One-particle infimum −3.235e-4 (96.3%): agrees with my cycle-1 value −3.23533e-4.
- Same orbital, both spins: −6.47e-4. This is exactly twice the one-particle value by Lemma 1, and is consistent
  with my C4 limit factor 1.926.
- N orthogonal orbitals → −∞: agrees with my C9 (in the 3-D form) and with CP084.
- Not audited (paper text not read): "Eq. (2) prints −1/(96π⁴)" and "the error arises from dropping the μ₋ < 0
  quadrants".

## VR-05 Checkpoint 01 §2.1: "rank-4 covariance is not sufficient". **CONFIRMED for the unbounded rows; bounded rows NOT ESTABLISHED**

- **Unbounded rows (sharp 4-D box, S³ shell measure, exponential cusp).** These follow rigorously, at sketch level,
  from PROOFS Theorem 5 and its non-separable form: ∫ω³|f̂(ω, K≈0)|² dω diverges in each case.
- **Bounded rows (Gaussian, three-pole causal, C¹ B-spline, Lorentzian).** These rest only on numerical
  convergence. No sufficiency theorem exists in either lineage. Their status remains numerical.

## VR-06 Checkpoint 01 §2.2: "full-Fock boundedness requires f_t ∈ H²(ℝ)". **NOT ESTABLISHED; inconsistent with the checkpoint's own data**

- **Proven (Theorem 5, sketch):** under a mild regularity hypothesis (H), the condition ∫ω³|f̂_t|² dω < ∞, i.e.
  f_t ∈ Ḣ^{3/2} at high frequency, is *necessary*.
- **The checkpoint's own divergence rates fit H^{3/2}, not H².** The box diverges ∝ K² and the cusp ∝ ln K. These
  are exactly the growth rates of ∫^K ω³|F|². An H²-type ∫ω⁴|F|² would give K³ and K.
- **Decisive open case: α ∈ (2, 5/2] in Gamma sampling,** e.g. α = 9/4.
  - There f_t ∉ H², yet the energy-weighted pair integral is finite (1.0749e-6, Campaign II ledger §1c).
  - Every trial family I constructed stays bounded.
  - Neither lineage has a boundedness proof for this case.
- **Verdict:** the H² claim is unsupported as stated. The sharp threshold is open between H^{3/2} (proven necessary)
  and H² (claimed).
- **Not verified:** the checkpoint's per-doubling coefficient ln2/16.

## VR-07 Checkpoint 01 §3.1: isotropic 4-D Gaussian optimum (m = 0). **Pair sector CONFIRMED; particle sector DISCREPANT**

Independent implementation (`code/v03*.py`). Spin decoupling is exact (Lemma 1), so I diagonalize one spin copy per
azimuthal channel m_z on a (P, cos θ) Nyström grid.

| quantity (σ = 1) | Checkpoint 01 | FNE-V (this audit) | relation |
|---|---|---|---|
| one-particle λ_min, single spin, m_z = 0 | −2.2132e-5 | −2.219280e-5 (grids 40×24 to 80×40 agree to 2e-7 rel.) | differs by 0.27%; checkpoint claims 1.9e-5 rel. accuracy |
| particle + antiparticle, both spins, no pair mixing | −1.6769e-4 | −1.8220e-4 (90×56 grid, m_z ≤ 7, tail < 1e-5 rel.) | **differs by 8.6%**. Truncating my sum to \|m_z\| ≤ 1 gives −1.666e-4, close to theirs. |
| pair-creation extra | −6.4731e-5 | −6.46929e-5 (48×32) and −6.46929e-5 (64×40) | **agrees to 0.06%** |
| full-Fock total | −2.3242e-4 | −2.4589e-4 (48×32) → −2.4643e-4 (64×40) | differs by 6.0%, all of it from the particle sector |

**On the continuum validity of the optimum (mandate priority 6).**
- The pair block is Hilbert–Schmidt, because its decay is Gaussian.
- My Tr(Q⁻) converges in both grid and channel (table above).
- So the infimum is finite and realized in Fock space, with numerical support but no proof.
- The checkpoint's particle-sector number is not reproduced. The most likely cause, which is unconfirmed, is
  angular-channel truncation.

## VR-08 Checkpoint 01 §3.2: mass crossover, and particle backflow "∼ e^{−c(mσ)⁴}". **REFUTED (particle side)**

- **Explicit eigenstates.** In isotropic 4-D Gaussian sampling, single spin, channel m_z = 0, the minimum is
  λ_min(m = 2) = −3.6192e-11. Grid refinement from 80×56 to 140×80 gives −3.6059, −3.6154, −3.6181 and −3.6192
  (×1e-11). Double-precision resolution is about 1e-16 × λ_max ≈ 5e-17.
- **Independent cross-check.** The minimizing eigenvector sits at mean P ≈ 4.10 and cos θ ≈ 0.913, i.e. near the +z
  axis where a is small. This matches the independent extended-precision thin-shell family (Campaign II ledger §3):
  P = 2m, λ per unit width −8.27e-12 at m = 2.
- **Comparison with the checkpoint.** The checkpoint's *entire* particle+antiparticle sector at m = 2 is −6.01e-18.
  A single one of my eigenvalues is 6.0e6 times larger in magnitude. The table below compares the full sectors.
- **The proposed mechanism.** The 2×2 AM–GM determinant argument is a restriction to neighbouring modes. The full
  operator is variationally at least as negative as any such restriction, and its true minimizers live at small a,
  where the argument's premise 2k₊σ > 1 fails.
- **The mass law** is Gaussian (∝ m²) or slower, not quartic (ledger §3 fits; table below).
- **Consequence for the crossover claim.** "Pair creation dominates by 2.5×10⁶ at m = 2" does not survive.
  - The checkpoint's own pair-extra value, −1.51e-11, is *smaller* in magnitude than my single particle eigenvalue.
  - My pair-sector value at m = 2 is −1.49e-11, which reproduces the checkpoint's −1.51e-11. The pair sector is not
    in dispute; the particle sector is.

Particle+antiparticle sector (4·Tr Q⁻), checkpoint versus FNE-V:

| m (σ = 1) | Checkpoint particle+antiparticle | FNE-V particle+antiparticle, 4·Tr Q⁻ (60×40 → 90×56) | Checkpoint pair extra | FNE-V pair extra (BdG 48×32 → 64×40) | FNE-V single λ_min (converged) | FNE-V pair fraction |
|---|---|---|---|---|---|---|
| 0 | −1.60e-4 (§3.2); −1.6769e-4 (§3.1) | −1.8173e-4 → −1.8220e-4 | −6.80e-5 (§3.2); −6.4731e-5 (§3.1) | −6.4693e-5 → −6.4693e-5 | −2.21928e-5 | 26% |
| 0.5 | −6.95e-5 | −8.731e-5 → −8.773e-5 | −3.70e-5 | not computed | −8.6498e-6 | — |
| 1 | −2.17e-6 | −8.507e-6 → −8.673e-6 | −2.55e-6 | −2.6009e-6 → −2.6008e-6 | −3.9474e-7 | 23% (checkpoint: 54%, "crossover") |
| 1.5 | — | −2.41e-7 → −2.60e-7 | — | — | −5.569e-9 | — |
| 2 | **−6.01e-18** | −2.02e-9 → −2.61e-9 (trace still grid-sensitive); rigorous-in-principle floor 4\|λ_min\| = 1.45e-10 | −1.51e-11 | −1.4618e-11 → −1.4897e-11 | **−3.619e-11** | **0.7–1%** (checkpoint: pair dominates by 2.5×10⁶) |

**Reading the table.**
- The checkpoint's **pair-sector values agree with mine at every mass checked**: 0.06% at m = 0, 2% at m = 1 and
  1.4% at m = 2.
- Its **particle-sector values are increasingly too small** as m grows: by 8%, 26%, a factor 4, and at m = 2 a
  factor of more than 10⁷.
- So the "mass crossover" is an artefact of the particle-sector computation. In my calculation the particle sector
  dominates at every mass from 0 to 2.
- The checkpoint is also internally inconsistent at m = 0: §3.1 and §3.2 give different particle and pair values.
- **Mass law of λ_min.** log10|λ_min| is −4.65, −5.06, −6.40, −8.25 and −10.44 for m = 0 to 2 in steps of 0.5. The
  second differences *shrink* (0.93, 0.51, 0.34), the opposite of quartic behaviour. Together with the
  thin-shell fits (ledger §3), the decay is at most Gaussian in m.

## VR-09 Checkpoint 01 §3.3: anisotropic limits. **Scaling form CONFIRMED; numbers NOT AUDITED**

- E_min(σ₊, σ₋, L⊥) = −σ₊^{-3} σ₋^{-1} Φ(L⊥/√(σ₊σ₋)) follows from boost covariance and dilation invariance at
  m = 0. Under a boost, T_++ picks up λ^{-2}, σ₊ → λσ₊ and σ₋ → σ₋/λ. Under a dilation the bound scales as s^{-4}.
- The σ_t^{-3.92} exponent and the saturation constants were not recomputed.

## VR-10 Checkpoint 01 §4: moment restoration, "only ⟨H^p⟩ with p ≥ 3 restores". **Necessity CONFIRMED (LEAN); sufficiency NOT ESTABLISHED**

- PROOFS Proposition 6; the divergence ε^{1−α/p} → ∞ for p < α is LEAN `moment_family`.
- A family that stays bounded at p = α does not prove that the constraint restores a bound.
- The DSNEC "−N at cost N²" statement is CONFIRMED. It is consistent with my cycle-1 √E law, NNE ≤ 2√(S P_u).

## VR-11 Checkpoint 01 §4: "3D anisotropy subtlety". **REFUTED (the two cases are interchanged)**

| sampled directions (checkpoint coordinates, x¹ longitudinal) | checkpoint claim | correct statement | proof |
|---|---|---|---|
| (t, x¹, x²): transverse x³ missing | one-particle divergence ∝ −E | **one-particle bounded**, ≥ −3.23533e-4 σ_v^{-3} σ_u^{-1} | Lemma 3 (transverse averaging) |
| (t, x², x³): longitudinal x¹ missing | one-particle finite | **one-particle −∞, ∝ −E** | Proposition 4 (reflected sheets, Δω = 0 with Δk₁ = 2cE) + Campaign II F2 numerics |

The checkpoint's justification, "Δω ≈ Δk₁ is constrained by temporal smearing", fails for reflected momenta.

## VR-12 Checkpoint 01 §5: directional control. **NOT AUDITED**

Conformal tracelessness (1.8e-15) is a consistency check of the tensor implementation. It does not establish
optimality. The omnidirectional claim ("every null direction simultaneously") needs a statement of which directions
were checked.

## VR-13 Checkpoint 01 §7: "realistic detectors with finite 4-D extent and C¹/H² switching cannot measure unbounded fermionic NNE". **NOT ESTABLISHED (interpretation)**

There is no boundedness theorem for any 4-D sampling in either lineage. Every bounded case is numerical. The
temporal-regularity threshold is itself open (VR-06).

## VR-15 CP085: energy-constrained bound ⟨S_v⟩ ≥ −C* √(N P_u/L_u)/L_v³, C* = 0.02298. **VERIFIED (independent re-derivation)**

**Occupation part.**
- The key operator inequality K ≥ −Q is asserted tersely in CP085. Here it gets an exact one-line identity and proof
  (PROOFS Lemma 7), plus numerical confirmation that λ_min(K + Q) sits at rounding level.
- Tr Q = √(2/π)/(24L_v³) is confirmed.
- The B-cut, Hilbert–Schmidt triangle step and optimization reproduce C_n = 0.0106660603620.

**Pair part.**
- The weighted Cauchy–Schwarz step uses αα† ≤ γ_e and α†α ≤ γ_p; both follow from 0 ≤ Γ ≤ 1.
- The scalar integral, with a-fraction integral = 1/30, is confirmed.
- This gives C_p = 0.0123139418887 and C* = 0.022980002250710, matching every printed digit.

**Consistency with independent numerics.** Cycle-1 E05 found an energy-constrained optimum of 2√S = 3.437e-4, which
is 66.9 times below C*. The bound is valid but not sharp in its constant. That agrees with CP085's own remark that the
coefficient need not be optimal.

**Not re-audited.** CP085's explicit attaining states, i.e. the claim of sharpness in scaling. My cycle-1 √(P_u)
family independently shows that the √P_u power is attained.

## VR-14 Items requested but unavailable. **NOT AUDITED**

FNE-001–014, G01–G04, CII-04, the universal generalization checkpoint, and the source texts of the rank,
fixed-energy and energy-moment classification theorems (see the access register).
