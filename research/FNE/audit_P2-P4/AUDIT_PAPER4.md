# Audit of Paper IV: sampling regularity (completed 21 Dec 2026)

**Sources.** Paper IV draft and records (branch `claude/fne-paper4`, b10c03f); FNE-T02 (uploaded PDF).
**Auditor.** Claude lineage, the same lineage as the Paper IV branch. This is an internal cross-check, not independent
review. It promotes nothing beyond PROVEN-INTERNAL.

## KISS summary

1. **No error found in the main theorems** that were checked in full.
2. **Paper IV and FNE-T02 disagree about what is open.** Paper IV lists the γ = 2 endpoint, sharp-edged detectors and
   Sobolev sufficiency as open. T02's argument covers them for nonnegative windows with a Schwartz time factor.
   Paper IV should adopt T02's subtraction argument and update its list.
3. **The massless gap closes.** Paper IV's Lemma 4 needs m > 0. Paper III's Lemma N supplies the m = 0 case.
4. Three pieces were read but not re-proven. They are listed in section 3 and keep their earlier status.

## 1. Checked by hand

| item | result |
|---|---|
| Theorem 1, pair density: h = β³/3 − β⁵/5, massless limit 1/(120π) | correct; agrees with Paper III's (2π)⁻⁶π/30 and with VR-19 |
| mass expansion 1 − 30m⁴/P⁴ | correct |
| C_T = 2/π⁴ | correct; derived independently by Fourier transform |
| Theorem 2, thresholds and the Gamma window 2 < α ≤ 5/2 | correct |
| Lemma 3, constant 2 and its optimality | correct; needs ‖χ‖ < ∞ stated |
| Lemma 4; Theorem 5 (a), (b), (c); Corollary 6; Theorem 7 | correct |
| Proposition 9(c), SNR ≤ √(2E/m) | correct |

## 2. FNE-T02, step by step

Checked: the Gram split; positivity from f ≥ 0; the energy-conjugated remainder bound (a_p − a_q)²/(8E_pE_q)|f̂|;
the overlap volume CQ²/(1+r); the dyadic sum bR/Q; and H^{1/2} ⇒ b < ∞.

The dyadic L² condition has b finite for |ĝ| ~ |K|⁻². That is the endpoint Paper IV calls open.

## 3. Not re-proven

- Theorem 8: read. It is consistent with T02's condition diverging as R^{2−γ}. The trial state was not re-derived.
- Proposition 9(a) is plausible; **9(b) is only a sketch** and should be labelled PROOF-DRAFT.
- T02's low-energy and noncomparable-band parts, and the log-cusp T₀₀ example, were read only.

## 4. Edits required in the manuscript

1. Replace the open-problem list as in KISS item 2, with T02's hypotheses stated (f ≥ 0, Schwartz time factor).
2. Add the m = 0 case: finite ∫√(1+|K|)|ĝ| and ∫(1+|K|)|ĝ|² suffice, by Paper III Lemma N.
3. Keep three notions apart throughout: a bounded negative expectation, a finite *vacuum* variance, and a finite
   *excited-state* variance. The H^{1/2} spatial, H^{3/2} temporal (fixed-energy) and H² (vacuum variance) thresholds
   answer different questions. The retracted H² temporal threshold must not return.
4. Label 9(b) as a sketch, or prove it.

**Status.** Not yet a self-contained manuscript: the edits above and the section 3 items remain.
