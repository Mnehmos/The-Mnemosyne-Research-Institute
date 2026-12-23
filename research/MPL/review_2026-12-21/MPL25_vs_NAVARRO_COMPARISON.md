# MPL25 against Navarro and Navarro: comparison, corrections and two follow-on theorems

21 Dec 2026. Internal review, Claude lineage. MPL25 was drafted with AI and reviewed with AI, and so was this note.
**Nothing here is independently peer-reviewed.** The new statements in sections 4 and 5 are PROOF-DRAFT: complete
proofs are written out, but nobody else has checked them.

Sources, both read in full:
- **MPL25**, *A conserved metric correction invisible to trace-nonpositive matter* (21 Dec 2026 draft).
- **NN**, A. Navarro and J. Navarro, *Identically conserved gravitational tensors need not be variational*,
  arXiv:2612.23408v1 (14 Dec 2026). NN's companion paper, their ref. [20], is unpublished and was not seen.

---

## KISS summary

1. **Is MPL25 a strengthening of NN's Proposition 2.1? No. It is an example of it.** MPL25's tensor is NN's general
   tensor with particular choices plugged in. The match is exact, including the sign. NN must be credited for the
   conservation mechanism and for the first published nonvariational example.
2. **Does MPL25 contain something NN does not? Yes: the exact, two-sided equivalence.** NN show that their theory and
   Einstein's agree in formal power series around certain backgrounds, and say "Other branches are not excluded."
   MPL25's choices make the tensor trace-free, and that excludes every other branch.
3. **MPL25's mathematics holds up.** I found no error in its main theorem. Its order bound of 21 is not sharp; the
   order is 19, the same as NN's.
4. **New: a better example (section 4).** A *polynomial* tensor of order at most 7 has exactly Einstein's solutions
   for vacuum and all trace-free matter. It needs no cutoffs, and ordinary massive gas tells it apart from Einstein.
5. **New: the "variational frontier" is closed for this mechanism (section 5).** If the equations come from a metric
   action, and agree with Einstein's for every conserved source of nonpositive trace, they *are* Einstein's.
   What remains open is narrower: actions tested only against specific matter, such as a Vlasov gas.
6. **Recommendation.** Do not post MPL25 as it stands. Revise it to cite NN, and consider leading with section 4.

---

## 1. MPL25's tensor is an instance of NN's (exact)

NN take natural scalars v, u₁..u_D and a natural pseudoscalar Φ, and set ω = du₁∧…∧du_D = J dV. ω_i = J_i dV is ω with
its i-th factor replaced by dv. Their conserved tensor E_Φ is defined by

  ∫ E_Φ^{ab} h_ab dV = ∫ Φ [ (P_v h) J − Σ_i (P_{u_i} h) J_i ] dV.

**Proposition 1.** In MPL25 take u_i = I_{i−1} (i = 1..4), v = I₄ and Φ = χ(W) β(t) Δ, extended by zero to W ≤ 0.
Then H = E_Φ.

*Proof.* Here J = Δ. Expand MPL25's 5×5 determinant B(h) along its first column (DI_j[h]). With rows j = 0..4, the
minor of row 4 is Δ with sign +1. For j < 4 the minor M_j has dI₄ in the last row. Moving it to slot j costs
(−1)^{3−j}, so M_j = (−1)^{3−j} J_{j+1}. The cofactor sign is (−1)^j, so the term is −DI_j[h] J_{j+1}. Hence
B(h) = P_v(h) J − Σ P_{u_i}(h) J_i, and multiplying by χβΔ gives NN's integrand. ∎

**Consequence for priority.** Naturality, symmetry, conservation, the use of Komar-type intrinsic coordinates and the
avoidance of division by the coordinate determinant are all in NN's Proposition 2.1 and the text around it. On the
documents available, NN's preprint is dated 14 Dec and the MPL25 draft 21 Dec. If earlier dated MPL records exist,
they support *independent derivation*, not priority of publication.

## 2. What is and is not additional

| feature | NN Theorem 1.1 | MPL25 |
|---|---|---|
| dimension, signature | every D ≥ 2, every signature | D = 4, Lorentzian |
| form | polynomial in metric derivatives | smooth, with cutoffs |
| order in D = 4 | 19 | ≤ 21 stated; **19** (section 3) |
| trace | not zero | **zero** |
| agreement with Einstein | formal power series about an Einstein vacuum or a trace-free-matter solution | **exact, all smooth solutions**, for every total trace ≤ 0 |
| other branches | "not excluded" | **excluded** |
| massive collisionless matter | not treated | **included** |
| explicit separating source | not treated | scalar plus gas, given a standard Cauchy result |
| fails to be variational | on every open jet domain, even within a conformal class | shown globally; local version in section 3 |

**Verdict.** MPL25 is *not* a strengthening of Proposition 2.1, and not a uniform strengthening of Theorem 1.1. It is
a specialisation that proves a stronger *equivalence* statement which NN explicitly leave open for their own tensor.
It does not settle that question for NN's tensor, only for a different one.

NN's own nonvariationality test cannot be quoted for MPL25. It varies the metric conformally in *both* slots, and
that pairing vanishes identically for a trace-free tensor of this kind. A separate argument is needed; see below.

## 3. Check of MPL25's proof

Verified by hand, with exact finite-field checks where marked (†, script `c01_jets.py`: three random integer 11-jets
over F_p, p = 2147483629, Lorentzian, W > 0, t > 0 when Λ = 0).

| step | result |
|---|---|
| conformal invariance of I₀..I₄; P(2ωg) = 0 † | holds |
| DI_j[L_X g] = dI_j(X); P(L_X g) = 0 † | holds |
| determinant equals the NN form † | holds |
| Δ ≠ 0 and P ≠ 0 at an explicit jet † | holds; nonzero mod p certifies nonzero exactly |
| σ₁₀(P)(ξ) = Δ² A₄(ξ), A₄ = ĝ(ξ,ξ)⁴ A(ξ) † | holds |
| choice dt = ξ by a conformal change with zero two-jet | holds |
| H = Δ² A₄(ξ) ≠ 0 at the event | holds; even order gives sign + |
| tracing argument, both directions | holds |
| N² = 0 and inverse I − N | holds; t − τ ≥ t₀/2 on the support |
| separating history | holds *given* Paper I's jet lift and the coupled Einstein–scalar–Vlasov Cauchy theorem |

**Sharper order.** The top adjoint terms are P_v* (order 10) on ΦJ (order 9), and P_{u₄}* (order 8) on ΦJ₄ (order 11).
Both give 19. Lower-order coefficients contribute at most 12 through P_v*. So ord H ≤ 19.

**Local nonvariationality, and exact order.** Apply NN's formula (6) for δα(h,k). Order 19 can come only from δΦ and
δv. Write ℓ(ξ) = (dI₀∧dI₁∧dI₂∧ξ)/dV. The skew operator L* − L has symbol, up to sign and powers of i,

  2 χβΔ ℓ(ξ) ĝ(ξ,ξ)⁷ A(ξ)⊗A(ξ),

which is nonzero wherever χβΔ ≠ 0. So H is nonvariational on every open jet domain meeting that set, not only
globally, and its order there is exactly 19.

## 4. A polynomial example with exact equivalence (PROOF-DRAFT)

**Theorem 2.** In D = 4 Lorentzian there is a nonzero natural symmetric tensor H, polynomial in g, g⁻¹, curvature and
its covariant derivatives, of order at most 7, with ∇·H ≡ 0 and tr H ≡ 0, such that for every total stress with
tr T = 0 on the region considered, and every constant λ,

  Q + λH = T ⇔ Q = T   (all smooth solutions).

For λ ≠ 0 the two laws differ for massive collisionless gas. H is not locally variational on any nonempty open jet
domain.

*Construction.* Let * be the Hodge dual on two-forms and W = tr C². Take
- u₁ = (tr C³)²/W³, u₂ = (tr *C·C)²/W², u₃ = (tr *C·C²)²/W³,
- u₄ = |du₁|⁴_g / W, v = |du₂|⁴_g / W,
- Φ = W^K t J, with K a large integer and J = (du₁∧…∧du₄)/dV.

*Proof.*
1. **Invariance.** Under g → e^{2ω}g, W scales by e^{−4ω} and |du|⁴_g by e^{−4ω}. So all five scalars are conformally
   invariant. The squares make them even under orientation reversal.
2. **Conserved and trace-free.** NN's Proposition 2.1 gives conservation. P_{u_i}(2ωg) = P_v(2ωg) = 0 gives tr H = 0.
3. **Polynomial.** J² and JJ_i are Gram determinants. Only powers of W occur in denominators, and a large K clears
   them, including after the adjoint derivatives. The identities then extend to W = 0 by density.
4. **Order.** v and u₄ have order 3, so J and J_i have order at most 4. Three adjoint derivatives give at most 7.
5. **Equivalence.** Trace either equation: t = tr T = 0 throughout the region. So Φ ≡ 0 there, and H ≡ 0.
6. **Nonzero.** At a jet with W, J and the cubic symbol σ₃ of (P_v J − ΣP_{u_i}J_i) all nonzero, change g to e^{2φ}g
   with φ vanishing to fourth order. The invariants do not change, and every coefficient derivative that enters H at
   the event is unchanged. Only ∂³t moves, by (6/κ)∂³□φ, an arbitrary symmetric cubic. H then moves by a nonzero
   multiple of σ₃ contracted with that cubic. So H ≢ 0. Such jets exist: `c01_poly.json` gives three, exactly.
7. **Separation.** H is a nonzero polynomial on jets, so it is nonzero somewhere in the open set of jets that Paper I
   realises by Einstein–Vlasov histories. Those histories violate the rival law.
8. **Nonvariational.** By NN's formula (6), δα(fg, k) = ∫ (δ_f Φ)(P_v(k)ω − ΣP_{u_i}(k)ω_i), since the u_i and v do not
   respond to f. Choose f with f = df = 0 and □f ≠ 0 at a point: then δ_f t ≠ 0, so δ_fΦ ≠ 0. Choose k with nonzero
   second factor. Localising gives δα ≠ 0. Jets that allow this are dense, because the conditions are polynomial. ∎

**What this adds.** It removes MPL25's cutoffs. It gives an exact version of what NN prove formally for the trace-free
sector, including Einstein–Maxwell and vacuum. The separating source is ordinary massive gas, so Paper I suffices and
no scalar field is needed.
**What it does not do.** It gives no equivalence for massive matter. No *analytic* finite-order response can, by
Paper I's identification theorem. NN announce order 5 in D ≥ 4 for tensors without the trace-free property, so **no
low-order claim should be made**.

## 5. Rigidity: why a metric action cannot do this (PROOF-DRAFT)

Let D ≥ 3 and t = tr Q = (DΛ − (D−2)R/2)/κ. Let S = Q + H be a smooth natural tensor of finite order.

**Lemma 3 (no trace-free variational example).** If H is locally variational on all Lorentzian metrics, trace-free,
and zero wherever t ≤ 0, then H ≡ 0.
*Proof.* Trace freedom makes the action invariant along compactly supported conformal paths. Differentiating that
invariance shows that the zero set of H is conformally invariant. At any jet with t > 0, choose ω with ω = dω = 0 at
the point and □ω making t < 0. H vanishes there, so it vanishes at the original jet. ∎
This is MPL25's own argument, read as a general obstruction.

**Lemma 4.** Let ℰ[φ] be a scalar Euler–Lagrange expression of order m ≥ 1. Then m is even, and ℰ is affine along
every rank-one direction η^{⊗m} of the top derivatives.
*Proof.* The linearisation Σ ℰ^I ∂_I is formally self-adjoint. At order m this forces m even. At order m−1 it gives
m D_j ℰ^{jI'} = 2ℰ^{I'}. The right side has order at most m, so the terms with (m+1)-th derivatives on the left must
cancel: ∂²ℰ/∂φ_{jI'}∂φ_K, symmetrised over j and K, is zero. Contract every index with η. ∎

**Theorem 5.** Suppose S is locally variational on all Lorentzian metrics. Suppose that on every open set, for every
metric and every symmetric conserved T with tr T ≤ 0, S = T ⇔ Q = T. Then S = Q.

*Proof.*
1. If t < 0 near a point, take T = Q. Then S = Q there, so H = 0. By continuity H = 0 wherever t ≤ 0.
2. If tr S < 0 at a point, take T = S near it; S is conserved. Then Q = S and t = tr S < 0. So wherever t > 0,
   tr S ≥ 0, that is, **tr H ≥ −t**.
3. Fix g₀ and put g = e^{2φ}g₀. Then ℰ[φ] = 2√|g| tr H is the Euler–Lagrange expression of the action restricted to
   the conformal class. Let m be its order.
4. Suppose m ≥ 3. Fix the lower jets with t > 0. By step 2, ℰ is bounded below on the fibre of m-th derivatives. By
   Lemma 4 it is affine along each η^{⊗m}, so it is constant along each. These directions span, so ℰ does not depend
   on the m-th derivatives. Where t ≤ 0, ℰ = 0. This contradicts the order, so m ≤ 2.
5. For m ≤ 2, move the second derivatives of φ along η⊗η with η non-null. Then t runs affinely over all of ℝ. ℰ is
   affine on that line and zero on a half-line, so it is zero. Hence tr H ≡ 0, and Lemma 3 gives H ≡ 0. ∎

**Consistency checks.** Metric f(R) with a bump at positive t: tr H contains (D−1)□f′, unbounded below, so the
converse inclusion fails, as Paper I says. Bach gravity: trace-free, but nonzero where t ≤ 0. Palatini f(R): not a
metric-only law, so not covered. Lemma 4 was tested symbolically at orders 2 and 4, with a failing nonvariational
control (`c02_checks.py`).

**Scope.** Sources here are *arbitrary* conserved tensors of nonpositive trace. Real matter supplies fewer, and step 2
then fails: a jet with tr S < 0 need not be produced by any gas. Theorem 5 says nothing about restricted matter, about
the trace-free sector alone, or about whether an invertible multiplier could make a nonvariational law variational.
NN raise the multiplier question and it stays open.

**The frontier, restated.** Is there a metric action with H ≢ 0 whose *Einstein–Vlasov* histories coincide exactly
with Einstein's in both directions? Any example must use the limited reach of the matter. It cannot rest on the
trace sign alone.

## 6. Corrections to make in MPL25

1. **Cite NN** in the introduction and at the construction, and state Proposition 1. Suggested wording:
   > The conserved tensor used here is an instance of a general construction of Navarro and Navarro
   > (arXiv:2612.23408, Proposition 2.1), who gave the first published nonvariational examples, in every dimension and
   > signature. Our choice of conformally invariant scalars and of a weight supported at positive trace makes the
   > tensor trace-free, and yields a nonperturbative two-sided equivalence that is not addressed for their tensor.

   "First published" is my reading of NN's claim to answer Takens' problem. Confirm it with a specialist, or drop it.
2. Replace "Priority and boundaries" accordingly. Cite Takens, Anderson–Pohjanpelto, and Deser's converse claims,
   which NN refute. The words "derived independently" need a dated record behind them.
3. Replace "at most 21" by 19, and add the local symbol argument of section 3.
4. "Proposed theorem" can become "Theorem". Keep the coupled Cauchy result as a named assumption of the separation
   statement only.
5. State Lemma 3 as a lemma. Decide whether section 4 replaces the cutoff example as the main result.

## 7. Limits of this review

- The finite-field checks use three random jets each. Zeros mod p support the identities; the proofs are analytic.
- The literature search was brief and found no precedent for sections 4 and 5. **That is not a novelty finding.**
- Anderson–Pohjanpelto, Kruglikov, Khavkine and Deser were not read.
- The coupled Einstein–scalar–Vlasov existence theorem was taken as standard, as in MPL25.
