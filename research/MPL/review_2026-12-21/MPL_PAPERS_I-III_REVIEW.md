# Review of the corrected MPL Papers I, II and III (21 Dec 2026)

Internal adversarial reading, Claude lineage. All three were read in full, and the displayed arguments were checked by
hand except where stated. This is not peer review or proof certification.

## KISS summary

- **No fatal error found in any of the three.**
- **None of the three depends on MPL25 or on Navarro–Navarro (NN) for its main theorem.** They need not wait for the
  MPL25 question.
- Each needs small edits. Papers I and II should cite NN.
- The largest scientific weakness is presentational: Paper III's upper constant is enormous, and the text should say so.

## Paper I: local identification with collisionless matter

| step | finding |
|---|---|
| cone necessity; four-atom zeroth moment; simplex smoothing | correct |
| kernel of the divergence symbol, spanned by ξ^{⊗r}⊗p⊗p with ξ(p) = 0 | correct (prime-divisor argument) |
| lifting orders through spatial Taylor data | correct; positivity kept by shrinking the patch |
| constraint repair with four bumps; Gaussian-time induction | correct |
| infinite-jet version with diagonal cutoffs in x and p | correct; this closes the earlier convergence gap |
| closure statement (Q positive semidefinite, trace ≤ 0) | correct |
| shared-preparation rigidity theorem | correct under its stated hypotheses |
| Palatini blind region and scalar separation | correct; recomputed R(0) = −2 and 3H² = 1 − 3δ/2 against 1 − δ |

Edits:
1. Cite NN where section 6 mentions the conserved companion.
2. Section 11 says no two-sided counterexample is proved in the smooth metric-only class. MPL25 now supplies a
   nonvariational one. For metric *actions*, Theorem 5 of the comparison note excludes one for unrestricted conserved
   sources of nonpositive trace. It does not decide the Vlasov-only case.
3. The rigidity theorem's strength lies in *preparation inclusion* and the momentum property. Say in the abstract that
   both are assumptions about the rival.

## Paper II: momentum completeness

| step | finding |
|---|---|
| cubic identity (r+ts)²(r−2ts) = r³ − 3t²rs² − 2t³s³ | correct |
| first tilt variation gives D = −D(n,n)g | correct |
| reduction to order two; trace loophole by the cutoff argument | correct |
| converse by Codazzi, including Lovelock terms | correct |
| f(R) selection theorem with Maxwell data | correct; both constraints and the field amplitudes recomputed |
| nonsingular-matrix obstruction with dust | correct; mixed-coefficient identity recomputed |
| quadratic gravity: eigenvalues −b/2 and −2(3a+b); trace equation; R = 0 subfamily | correct |
| periodic perturbation giving S₀ₓ = −bεk cos(kx)/2 | leading coefficient checked; the linearity claim for third derivatives was read, not expanded |

Edits:
1. **Cite NN.** This helps the paper. The theorem assumes conservation, not an action, and NN show that conservation is
   strictly weaker. So condition (M) excludes a class that action-based arguments do not reach.
2. Any wording that treats conserved and variational tensors as interchangeable must go. I found none.

## Paper III: polarization exchange and concealment

| step | finding |
|---|---|
| edge rotation; reduced scalar system; mixed boundary contraction | consistent; Ricci components not re-derived symbolically |
| exact silence on I × J; signs m < 0, D < 0, Y < 0 | correct |
| orbit-length reading and later-pulse reading | correct |
| moment theorem: multipliers 3/4 and 45/64 | correct; v² law confirmed numerically to 7 digits for three pulses |
| zero-curvature pair and spectral transport | read; the commutators and reduction are consistent, not re-derived term by term |
| no infinite cancellation | correct |
| duration functional, convexity, sign-switch obstruction | correct |
| linear lower bound with constant 0.93 | correct; at R ≥ 2 the calculation gives about 1.13, at R < 2 at least 1.2 |
| linear upper bound | correct as a rate |
| C₀ = sinh²(π/2) ≈ 5.296 as an infimum | correct |

Edits:
1. **State how loose the upper bound is.** The explicit localised family gives cost/(N+1) of about 4×10⁶ at N = 1 and
   2.6×10⁵ at N = 12, against a lower constant near 0.5 (`c02.json`, NUMERICAL). "Comparable" is true, but the true
   constant is unknown within several orders of magnitude.
2. The moment theorem needs a > 0 up to the exit. At M₀ = π/2 this is restrictive: a smooth compact bump I tried drove
   the radius to zero first. Add a sentence where the theorem is stated.

## Order of work

1. Papers I, II and III: make the edits, then send for specialist reading when the principal authorises it.
2. MPL25: revise first (comparison note, section 6).

## Ledger

- The MPL ledger has 220 records, as stated. **NN appears in neither CSV.** The source files were not edited.
  Proposed new rows are in `MPL_LEDGER_ADDENDUM_26.csv`.
- C-139 ("Action obstruction") and C-140 ("Strict inequivalence") are the rows most affected.
