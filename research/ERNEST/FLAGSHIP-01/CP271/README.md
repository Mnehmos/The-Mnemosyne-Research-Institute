---
title: "CP271 | A spectral cost for localized pressure changes"
author: "Levario Ramirez"
date: "December 16, 2026"
---

## In plain language

The pressure changes from CP270 were localized by leaving the launch field untouched on one side. An exactly positive-frequency field cannot be modified in that way and remain exactly positive-frequency on the same geometry. More strongly, within the fixed-support **real phase** family, the allowed pressure change goes to zero if the negative-frequency component goes to zero. The numerical cutoff initially seemed to evade that restriction, but the apparent escape put almost all of the change above the cutoff. This does not rule out changing the amplitude, moving the geometry, or preparing a nonlocalized positive-frequency state.

## 1. From the exact phase fibre to a fixed-support tangent

As in CP270, use the paired massless classical launch amplitudes \(A,C\), \(P=|C|^2\), \(Q=|A|^2\), \(Z=A^*C\), \(J=4\operatorname{Im}Z\). The geometry and stress-energy constraint sources are fixed while rephasing \(A,C\) by \(\phi\mp\delta/2\) and their partners by conjugation. Let \(I\) be the fixed closed support interval strictly inside the connected radial domain, and assume \(P,Q>0\) and \(P-Q\ne0\) on \(I\).

For real tangent \(d=\partial_\epsilon\delta|_0\), put \(h=(P+Q)/(2(P-Q))\) and \(k=2\gamma\operatorname{Re}Z/(P-Q)\). With overall phase fixed at the left,
\[
 \dot\phi=-h\,d+\int_{\inf I}^{x}(h'-k)d\,dy,\qquad
 T d=i\begin{pmatrix}A(\dot\phi-d/2)\\ C(\dot\phi+d/2)\end{pmatrix}.
\]
Here the integral is zero to the left and constant to the right, and coefficients under it are only needed on \(I\). The dot denotes variation in preparation, not dynamical time. If desired, conjugate partners are restored after applying the first-chirality reference analysis. The first variation of both launch radial null stresses is
\[
 \dot q_\pm=-8\,\gamma e^{-2S}R^{-2}\operatorname{Re}Z\,d .
\]
In particular, small \(\|d\|_{L^2(I)}\) forces small response against any fixed bounded spatial gate on \(I\). There is no statement about pointwise suprema for unbounded spatial oscillation.

**Exactly positive frequencies.** Take a fixed self-adjoint, local Dirac-type radial Hamiltonian \(H\) on the connected open radial domain, with the smooth coefficients of the local model away from endpoints. The theorem of [Bär and Strohmaier](https://arxiv.org/abs/math-ph/0004002) applies to an \(L^2\) section in a semibounded spectral subspace of a self-adjoint extension; it does not require a complete underlying manifold. Since the anchored tangent \(Td\) vanishes on a nonempty interval to the left, \(P_- Td=0\), with \(P_-=\chi_{(-\infty,0)}(H)\), implies \(Td=0\), and hence \(d=0\). The same argument for the difference of two exactly positive-frequency launch profiles excludes an anchored finite change of this kind, assuming both use the very same \(H\). A spatially constant gauge phase removed by alignment does not evade this comparison. This uses a published theorem; the specialization to this fibre does not claim priority over that theorem.

\newpage

## 2. Fixed-support coercivity, not just an empty kernel

**Statement.** If \(H\) has constant Dirac principal matrix in the chosen conformal radial coordinate near \(I\) (equivalently use a fixed unitary chiral convention there), the fixed background is smooth there, and the parent is square-integrable, there is \(c_I>0\) with
\[
 \|P_- T d\|_{L^2}^2\ge c_I\|d\|_{L^2(I)}^2\quad (d\text{ real}).
\]
No computable continuum coefficient is asserted. It can depend on the interval, radial reference, field and metric. This proof does not assume compact global resolvent.

**Local comparison.** In a chiral convention write the principal part as \(-i\sigma_3\partial_x\). Compare with the constant free operator \(B\) on a circle containing a copy of the collar. A smooth cutoff transfer \(M\) equals identity on \(I\) and has support in the collar; \(HM-MB\) is bounded since the principal parts agree on its support. For resolvents at \(z=\pm i\sqrt{1+s^2}\) their intertwining defect has norm \(O((1+s^2)^{-1})\) and is compact because the circle resolvent is compact. Integrate the two resolvents to conclude \(F(H)M-MF(B)\) is compact for \(F(x)=x/\sqrt{1+x^2}\). For \(G(x)=\mathbf{1}_{x<0}-(1-F(x))/2\), the function \((x+i)G(x)\) is bounded, including the jump at zero. Locally \(M^*(H+i)^{-1}\) is compact by the first-order elliptic estimate and Rellich's theorem, so \(M^*G(H)M\) is compact. The circle analog is also compact. Thus on vectors supported in \(I\), the quadratic form of the negative spectral projector agrees with its free-circle analog modulo a compact form. The argument also handles zero modes; no spectral gap at zero is needed.

**Real parameter.** Write \(Td=v\,d+Kd\) with
\[
 v=i\left(-P A/(P-Q),\,-Q C/(P-Q)\right)^T.
\]
The integral map \(K\) is compact: on the support it is a bounded-kernel Volterra operator, and its exterior tail is a rank-one multiple of the square-integrable parent. Also \(\inf_I |v|^2=\inf_I PQ(P+Q)/(P-Q)^2>0\). For either Hardy projection on the comparison circle, commutation with each component of the smooth extended \(v\) changes it by a compact operator (first approximate the multiplier in supremum norm by trigonometric polynomials). With real scalar input, restriction of the real part of either nonzero-frequency Hardy form is one-half the \(L^2\) form, up to the finite-rank zero mode. More explicitly, the imaginary part of the one-sided projection sends real inputs to real functions after division by \(i\); it drops out when the moved multiplier is the real function \(|v_j|^2\). Thus the real quadratic form has coercive principal term \(\tfrac12 |v|^2\) plus compact error.

The positive semidefinite form \(\|P_- T d\|^2\) is therefore a coercive multiplication operator plus a compact self-adjoint operator on real \(L^2(I)\). If its infimum on unit vectors were zero, take a weakly convergent unit sequence: its weak limit belongs to the kernel and vanishes by unique continuation; the compact part then vanishes along the sequence, contradicting the multiplication lower bound. This proves the estimate. For complex \(d\), a local circular carrier control puts the spectral norm almost entirely in one band; thus an empty kernel alone would not prove this bound, and the phase being real is essential to this argument.

\newpage

## 3. What the cutoff hid in the actual CP270 reference

The numerical Hamiltonian is the same finite radial basis construction as CP270, not the proof's circle comparison operator. We preserved the support \([-0.158,0.158]\), used real tapered Legendre degrees 0–15 and compared nested spaces of dimension 4–16. The actual finite-basis projected negative fraction is normalized by the full quadrature tangent norm; the unresolved fraction is the norm not represented by the truncation. Numerical quadrature, projection and tail terms are measured separately; the charged sectors were not reprojected to solve new initial data. The proxy is the signed launch-only integral \(-2\pi G\int_{-2t_0}^{0}R\,\dot q_-\,dx\) at the fixed \(t_0=0.026897038468\), not a propagated null-ray dose.

| Radial cutoff | Basis modes per component | Minimum resolved negative fraction | Unresolved fraction of that minimizing direction | Minimum negative plus unresolved |
|--:|--:|--:|--:|--:|
| 44 | 504 | at roundoff | 1.000000 | 0.25819 |
| 72 | 825 | \(2.72\times10^{-9}\) | 0.99999995 | 0.25451 |
| 100 | 1145 | \(1.23\times10^{-5}\) | 0.995781 | 0.25310 |

The last column is optimized separately. It pessimistically charges every unresolved component in the diagnostic; it is **not** a rigorous continuum lower bound. On the four-dimensional smoother family at cutoff 100, the minimum resolved fraction is already 0.27807 with unresolved fraction only 0.000120 in that minimizing direction. The largest launch-proxy per total tangent norm is 0.09684; for the pessimistic cost norm the maximum is 0.12627 at cutoff 100. Common-phase gauge removal leaves the key unresolved conclusion intact, and an independent higher-order quadrature changes the reported combined minimum by less than \(10^{-8}\). A centered nonlinear-phase check agrees with the derived first variation to \(1.1\times10^{-11}\). In the separate constant-vector Fourier control, the high-carrier real perturbation has negative fraction one-half, while the same compact envelope with complex carrier can suppress it below \(5\times10^{-18}\) at the tested resolution.

## 4. What survives and what to test next

The pressure gain accessible through this fixed-support real phase fibre necessarily vanishes with the negative-frequency tangent norm in the stated fixed local continuum Hamiltonian. There is no quantitative inequality here for unrestricted changes of initial state, no exact positivity claim for the archived parent, and no reproduction of a collapse bounce. Geometry-updating or nonlocalized constraint-preserving amplitude changes sit outside the theorem. Next: derive the full real tangent constraints inside the positive sector when individual characteristic populations can vary, then distinguish physical nonlocal changes from gauge and truncation artefacts before further sourced evolutions.

**Replay.** Recover the pinned CP270 and earlier solver sources, run the tangent calculation and independent Fourier control, then check the saved receipts. This is AI-assisted theoretical research, not externally peer reviewed.
