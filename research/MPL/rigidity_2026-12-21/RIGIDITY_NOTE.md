# Conserved laws can hide from trace-free matter; action-based laws cannot

21 Dec 2026. Follows `../review_2026-12-21/MPL25_vs_NAVARRO_COMPARISON.md` ("the comparison note"). AI-derived, Claude
lineage. Status of every theorem here: **PROOF-DRAFT**. The proofs are complete as written but nobody else has checked
them. No novelty is claimed.

## KISS summary

1. **The two halves now fit together.** Take the sector of trace-free sources: vacuum, light, and the like.
   - Drop the action and keep only conservation: a rival law *can* share every Einstein solution exactly. The
     comparison note's Theorem 2 gives a polynomial example.
   - Require an action: **it cannot** (Theorem A). The rival must be Einstein's law itself.
   So in this sector, having an action is exactly what restores uniqueness.
2. **Paper I's open `f(R)` question is settled.** Paper I notes that a smooth bump added to a metric `f(R)` action keeps
   all of Einstein's solutions for nonpositive trace, and leaves the converse open. The converse is **false**: every
   nonlinear example has extra vacuum universes (Proposition B). Paper I's own equations already contain the proof.
3. **The Vlasov question is reduced, not solved.** For ordinary massive gas, the question becomes a pointwise one about
   derivatives at a single event (Theorem C). Any counterexample must hide one specific direction of the metric.

## Setting

D = 4, Lorentzian, κ > 0. Q = (G + Λg)/κ and t = tr Q = (4Λ − R)/κ. S = Q + H is a smooth natural symmetric tensor of
finite order. "Variational" means locally variational on all Lorentzian metrics. *Flat at x* means vanishing to
infinite order at x. A **formal history** at x is a smooth pair (g, T) near x, with T symmetric and conserved, that
satisfies the field equation up to a flat error at x.

Two facts used below:
- **(F1)** If φ = dφ = 0 at x, then under g → e^{2φ}g, G changes by −2∇∇φ + 2g□φ and t by 6□φ/κ. (Checked.)
- **(F2)** Lemma 4 of the comparison note: a scalar Euler–Lagrange expression of order m is affine along each
  rank-one direction η^{⊗m} of its top derivatives.

## Theorem A (trace-free sources)

**Let S be variational. Suppose S and Q have the same formal histories among sources whose trace is flat at x. Then
S = Q. If S is real-analytic in the metric jet, it is enough to compare genuine analytic solutions with tr T = 0.**

*Proof.* Fix g₀, write g = e^{2φ}g₀, and let E[φ] = tr H. Then 2√|g| E is the Euler–Lagrange expression of the action
restricted to the conformal class. Let m be its order in φ.

*Step 1: m ≤ 2.* Suppose m ≥ 3. The jets with t ≠ 0 are dense, so some jet with t ≠ 0 has nonzero top symbol, and some
non-characteristic covector η. By (F2), t + E is affine and nonconstant along η^{⊗m}. Move along that line to a jet
with t + E = 0. The lower jet is unchanged, so still t ≠ 0. Because η is non-characteristic, the equation
tr S[e^{2φ}g₀] = 0 can be solved order by order, starting from this m-jet. Take a metric g with that Taylor series
(Borel), and set T = S[g]. T is conserved and its trace is flat, so (g, T) is a formal history of S, hence of Q. Then
t(x) = tr T(x) = 0, a contradiction.

*Step 2: E = c t with c independent of second derivatives.* Any jet with t = 0 at x extends to a series with t flat, since
t = 0 is a second-order equation with non-characteristic directions. Taking T = Q[g] gives H flat, so E = 0 there. So E
vanishes on {t = 0}. For non-null η, t is affine and nonconstant along η⊗η, and E is affine there too. So E is a constant
multiple of t on each such line. These directions span, so E = c t with c = c(x, φ, dφ), smooth.

*Step 3: c is a universal constant.* Put ψ = e^φ. In the variable ψ, the Euler–Lagrange expression is
(2c/κ)√|g₀| (6□₀ψ − R₀ψ + 4Λψ³). Self-adjointness requires D_b(coefficient of ψ_ab) = coefficient of ψ_a. The terms in
second derivatives of ψ force ∂c/∂ψ_a = 0. What remains is ∂_b c + (∂c/∂ψ)ψ_b = 0 for all ψ_b, so c depends on neither x
nor ψ. (Checked symbolically.) So the natural scalar c[g] is constant in spacetime for *every* metric. Varying its
highest derivatives shows that it depends on none of them. It is a number.

*Step 4: c = 0.* H′ = H − cQ is variational and trace-free. So its action is conformally invariant, and
H′[e^{2φ}g] is H′[g] times a power of e^φ. Take g with t flat. Choose φ with φ = dφ = 0 at x, □φ(x) = 0, trace-free Hessian
arbitrary, and e^{2φ}g again with t flat; step 2's formal solvability allows this. H vanishes at x for both metrics,
so H′ = −cQ for both. Covariance makes the two values of cQ(x) equal. By (F1) they differ by −2c∇∇φ/κ. So c = 0.

*Step 5: H = 0.* Now H is trace-free and conformally covariant. Every jet of g is conformal to one with t flat, where
H = 0. So H ≡ 0.

*Analytic case.* All jets are realised by analytic metrics. The series in steps 1, 2 and 4 come from
non-characteristic analytic Cauchy problems, so Cauchy–Kovalevskaya makes them genuine solutions with tr T = 0. ∎

**Sharpness.** The word "variational" cannot be replaced by "conserved". The polynomial tensor in the comparison note
satisfies every other hypothesis. If Theorems 2 and A both survive review, that tensor also shows a *physical*
consequence of failing Takens' problem, rather than only a formal one.

**Scope.** The sources are arbitrary conserved trace-free tensors. Maxwell fields or massless gas alone supply fewer, so
Theorem A does **not** say that Einstein–Maxwell solutions determine the action. It also says nothing about laws that
become variational only after multiplication by a factor.

## Proposition B (metric f(R): the converse fails)

**Let f be smooth, with f″ ≠ 0 and f′ ≠ 0 at some R₀. Then metric f(R) gravity has a smooth vacuum solution that no
Einstein law with a fixed Λ admits. In particular no nonlinear f(R) shares all histories with Einstein in both directions, for
any matter class that includes vacuum. The same holds with a sufficiently dilute massive gas present.**

*Proof.* In a flat homogeneous geometry put F = f′(R) and solve

  ȧ = Ha, Ḣ = R/6 − 2H², Ṙ = (FR − f − 6FH²)/(6H f″),

with R(0) = R₀ and any H(0) > 0 for which the numerator is nonzero. This is Paper I, section 6. The last equation is the
normal equation, and the pressure equation follows from the contracted identity because H ≠ 0. Then R is not constant,
while every Einstein vacuum has R = 4Λ. For small gas density the solution changes continuously, so R stays
nonconstant by a fixed amount. Einstein's equation would require R − 4Λ = −κ tr T, which is as small as the density. ∎

*Illustration (NUMERICAL).* With Λ = 0 and f = R + 0.05·bump centred at R = −2, the vacuum history runs from R = −2.000
to R = −1.967 with constraint residual 3×10⁻⁹. The finite-difference pressure residual is 3×10⁻³, limited by second
differencing; the exact FRW identity was verified symbolically.

This closes ledger item DD/14. The bump theory is one-sided only.

## Theorem C (massive gas: reduction to a pointwise question)

Let K be the cone of stresses with T(ζ,ζ) > 0 for every covector ζ ≠ 0, and tr T < 0. By Paper I it is the set of
stresses of massive gas at an event where the gas is present.

**S and Q have the same formal histories with massive gas present at x if and only if, for every metric jet,
(i) Q ∈ K implies H = 0, and (ii) S ∈ K implies H = 0.**

*Proof.* Paper I's moment lift uses only two properties of its target: it is conserved on the trial metric, and its value at x
lies in K. If S[g](x) ∈ K, apply the lift to S[g] instead of Q[g]. This gives a nonnegative gas on g whose stress matches
S[g] up to a flat error. So g is a formal history of S, hence of Q, and H is flat at x. The same argument with Q gives (i).
Conversely, K is open, so (i) or (ii) near x gives H = 0 near x. ∎

**Corollary (a counterexample must hide a direction).** Suppose S is variational, of even order m ≥ 3, and affine in its
m-th derivatives, and that (i) and (ii) hold. At every lower jet with Q ∉ K where the top symbol σ_η is not identically
zero, there is a nonzero N, depending only on that lower jet, with:
- N·T ≥ 0 for all T ∈ K, and N·S ≤ 0 for every value of the top derivatives;
- σ_η(N) = 0 for **every** covector η.

*Proof.* As the m-th derivatives vary, S sweeps an affine subspace. Were S ∈ K somewhere on it, (ii) would give Q = S ∈ K.
So the subspace misses the open convex cone K, and a separating N exists. N must annihilate the subspace's directions,
that is, the image of every σ_η. For even m self-adjointness makes σ_η symmetric, so σ_η(N) = 0. ∎

Gauge directions η⊙X depend on η; N does not. So N is an extra degeneracy, like a conformal direction (N = −g) or a
"lapse" direction (N = uu). Metric f(R) with f″ ≠ 0 has none, which is a second reason that it fails.

## What is still open

1. Does a variational H ≢ 0 satisfying (i) and (ii) exist? The candidates are actions whose leading symbol ignores the
   conformal factor or a curvature-defined lapse. I looked at the action F(ρ), with ρ the energy-density eigenvalue
   of Q. Its symbol appears to ignore the lapse, but in the hypersurface-orthogonal case its energy constraint
   takes both signs, which violates N·S ≤ 0. That is a heuristic, not a proof.
2. From formal to genuine histories for gas. A gas cannot reproduce an arbitrary smooth stress exactly on an open
   region, so Theorem C does not upgrade automatically.
3. Theorem A for Maxwell sources only.
4. Whether a multiplier can make the comparison note's tensor variational.

## Changes to earlier statements

- Comparison note, section 5, "Scope": it says Theorem 5 covers nothing about the trace-free sector alone. Theorem A now
  covers that sector. The earlier file is left unedited.
- Comparison note, "The frontier, restated": Theorem C is the precise form of that question at the formal level.
- Paper I, section 11, last paragraph: replace the one-sided remark with Proposition B.

## Suggested structure for the revised MPL25

1. Navarro–Navarro construction, cited.
2. The polynomial trace-free tensor: exact equivalence without an action.
3. Theorem A: impossibility with an action.
4. The cutoff tensor for massive matter, as an extension.

This is a cleaner paper than the current draft, with one sharp message. It should not be posted before a specialist
has checked Theorem 2 and Theorem A.
