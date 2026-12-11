---
title: "Ernest Flagship 01 | CP023"
subtitle: "Moving scalar condensates: a directional causality bound"
date: "2026-12-11"
---

**Decision.** The moving phase–triplet route cannot evade the null-stress gate within a causal first-derivative scalar completion of the specified kind. A moving background can defocus one null direction with a positive quadratic Hamiltonian, but the concrete example then propagates outside the metric light cone. The corresponding general obstruction is established in [Dubovsky et al., especially Eq. 52 and Sec. 4](https://arxiv.org/pdf/hep-th/0512260). This checkpoint adapts it to the collapse focusing diagnostic and verifies an independent simple control; it is not a novelty claim for the no-go result.

## Two evaluations of the principal symbol

Use signature $(+---)$ and a minimally coupled real-scalar matter action $F(B^{AB},\Phi)$, $B^{AB}=g^{\mu\nu}\partial_\mu\Phi^A\partial_\nu\Phi^B$. Derivatives with respect to $B$ act on symmetric matrices using the full matrix contraction. This includes CP022's moving scalar proxy, not a microscopic torsion spinor or higher-derivative curvature action. At a smooth background point define $u(v)^A=v^\mu\partial_\mu\Phi^A$, and write $\mathcal P(v)$ for the action Hessian principal symbol at the metric-dual covector to $v$. For any polarization $a$,
$$
 a^T\mathcal P(v)a=2v^2 F_{AB}a^Aa^B+
 4 F_{AB,CD} a^{(A}u(v)^{B)}a^{(C}u(v)^{D)}.
$$
The Hilbert stress is $T(v,v)=2F_{AB}u(v)^Au(v)^B-v^2F$. Exchanging $a=u(w)$ and $v\leftrightarrow w$ leaves the second derivative term unchanged. With $S(v,w)=u(w)^T\mathcal P(v)u(w)$,
$$ S(v,w)-S(w,v)=v^2 T(w,w)-w^2 T(v,v). $$
The factor relative to the paper follows from using the full Hessian rather than its quadratic-Lagrangian coefficient. No linearized equation of state or special rest frame for the stress tensor was assumed.

## Collapse tests

In an orthonormal frame take unit $t$ and unit spatial $n$ orthogonal to it. Define $e=u(t)$, $f=u(n)$, $K=\mathcal P(t)$, $G=-\mathcal P(n)$ and $k_\pm=t\pm n$. The two useful forms of the swap identity are
$$
 {T_{++}+T_{--}\over2}=e^T G e+f^T Kf,\qquad
 T_{\pm\pm}=(e\pm f)^T G(e\pm f)+f^T\mathcal P(k_\pm)f .
$$
If $K$ and $G$ are positive in the same frame, the average is nonnegative even without a causality assumption. Do not infer a separate sign from this average. For each individual sign, if $K$ is positive and there are no characteristics outside the metric cone in this direction, $\mathcal P(k_\pm)$ is positive semidefinite: the symbol tends to positive definite at large absolute speed, and a negative eigenvalue at $c=\pm1$ would force a zero at larger absolute speed on the same side. Thus causality and positive spatial stiffness give the individual lower bound $T_{\pm\pm}\ge(e\pm f)^TG(e\pm f)$. In particular, under the stated assumptions a negative $T_{\pm\pm}$ diagnoses a faster-than-light characteristic or a failed energy gate. This is a necessary pointwise test. A common positive-energy frame is not equivalent to merely having real frequencies.

One can use a shifted spatial covector if the time frame choice makes $G$ indefinite. For any spacelike $s$ with $\mathcal P(s)$ negative semidefinite, and for a metric-null $k$ with $\mathcal P(k)$ positive semidefinite, the first identity gives
$$
 T(k,k)=\frac{u(s)^T\mathcal P(k)u(s)-u(k)^T\mathcal P(s)u(k)}{-s^2}\ge0.
$$
This is the direct covector version of the relevant literature argument; it avoids mistaking a boosted negative Hamiltonian for a new counterexample. Its existence hypotheses must be checked in any proposed system.

## Exact one-sided control

In $1+1$ flat spacetime, take $\Phi^0=t,\Phi^1=x$ and $b=B-\mathrm{diag}(1,-1)$. The shift-symmetric polynomial
$$F=\tfrac12(b^{00}+b^{11})-\tfrac54 b^{01}
 +\tfrac18(b^{00})^2+\tfrac58(b^{00}-b^{11})b^{01}$$
has that affine solution exactly, by constant currents. Its complete null stresses are $(-1/2,9/2)$. At that point $K=\mathrm{diag}(2,1),G=I$ and the characteristic polynomial is the determinant of
$$ \mathcal P(ct+n)=\mathrm{diag}(2c^2+2.5c-1,\ c^2-2.5c-1). $$
Four distinct real roots are approximately $-1.56873,-.35078,.31873,2.85078$. Positive quadratic energy and real roots are not enough. This control is intentionally only $1+1$: embedding the background unchanged into three spatial dimensions would add transverse health checks, and the example is not stellar matter. The symbolic audit uses arbitrary background gradients and Hessian coefficients for the swap and both radial identities, and independently differentiates the explicit control action.

**Implication.** For a matched, causal, positive-energy first-derivative scalar model, this test leaves no local radial defocusing source to integrate on either null ray. The opposite-direction average alone would not justify that conclusion: the two rays sample different events. The result does not include higher derivatives, nonminimal gravity, spinor coherence, or traversals through caustics; it is not a global collapse no-go. Pivot away from another parameter sweep of the moving scalar proxy and test a controlled quantum or derivative contribution with complete optical budgets.

**Reproduce:** run check_cp023.py (SymPy and NumPy). Includes protocol, exact symbol, numerical roots, and check log.
