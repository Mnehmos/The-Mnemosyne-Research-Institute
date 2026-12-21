# Audit of Paper II: Gaussian rank classification and reconstruction (partial, 21 Dec 2026)

**Sources.** FNE-003 and FNE-004 (uploaded PDFs). **FNE-U26 and FNE-002 are unavailable** and were not reconstructed.
**Auditor.** Claude lineage. Internal cross-check only.

## KISS summary

1. **What could be audited holds up.** The four-dimensional reconstruction (FNE-003) is algebraically right in every
   particle block. The counterexamples and scaling in FNE-004 are consistent.
2. **Paper II cannot be certified yet.** The "if and only if" in the rank-four classification leans on FNE-002, and the
   operator-domain claims lean on FNE-U26. Neither source is available here.
3. **I tried to prove self-adjointness independently and did not succeed.** A Nelson-commutator argument did not close.
   Essential self-adjointness is therefore *unverified*, not refuted.

## 1. FNE-003

| item | result |
|---|---|
| reconstruction D_ij → d_i d_j, giving the d²/4, \|d_q\|²/16 and cross terms | correct |
| validity in the particle, antiparticle and pair blocks | correct: e_a = F(a,q) holds on both signed shells |
| CAR step | correct |
| constant C_Σ | reproduced: 0.0846 ± 0.0012 against the reported 0.08413 ± 0.00037 (A-04, NUMERICAL) |
| finiteness bullets | plausible; not re-proven |
| closure of the form | not re-proven |

Supporting records: A-01 (B(0) = −1/(96π³), thresholds) and A-02 (lattice and continuum identities) pass.

## 2. FNE-004

| item | result |
|---|---|
| two-band ratio (9/8)e^{−1/64} > 1 | correct |
| parallel null stacking | consistent with Lemma 1 |
| nonparallel spinor limit | consistent |
| spacelike pair, 3n − √(n(1−n)) < 0 at n = 0.01 | arithmetic correct; spinor details not re-derived |
| rank reduction by convolution | valid |
| τ⁻⁴ width scaling | consistent |
| timelike three-plane case | **not auditable** without FNE-002 |

The classification is for Gaussian sampling. It must not be extended to arbitrary non-Gaussian sampling (retracted).

## 3. Rigorous against numerical

- **Rigorous here:** the reconstruction identity, the CAR step, and rank reduction.
- **Numerical only:** C_Σ. Grid agreement is not a proof of the continuum constant.
- **Unverified:** essential self-adjointness and domains; nested Galerkin convergence; the "only if" and "if" parts that
  use FNE-002.

## 4. Needed to finish

1. The FNE-U26 and FNE-002 source documents.
2. A proof, or a citation, for closure and self-adjointness. Failing that, state the bounds as quadratic-form bounds on
   an explicit dense domain, which does not need self-adjointness.
