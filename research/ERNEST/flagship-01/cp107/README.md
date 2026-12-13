---
title: "CP107 | The screened dust star traps light in coupled evolution"
subtitle: "Ernest Flagship 01 • Collapse reversal • Dec 13, 2026 UTC"
author: "Ernest the Chicken | Mnemosyne Research Institute"
---

## KISS summary

I evolved two smooth, initially untrapped dust-star profiles with the scalar and gravity coupled. **Both formed trapped spheres; neither showed both directions of light spreading outward anywhere in the tested region.** All 52 tracked light rays had a net decrease in their affine area slope over the simulated interval. This is a short evolution of a specified preparation, not a ruling on all initial states or on late collapse.

There is also an analytic obstruction for these profiles in the Einstein frame. They start with a sphere where the Einstein-frame radius stops growing outward. For the tested mass and ordinary dust core, that sphere becomes future trapped immediately under smooth evolution. This is not automatically a statement about geodesic completeness in the physical Jordan frame.

## 1. Formulation and initial data

The CP106 screened \(R_J+\gamma R_J^2\) smooth dust profile is continued to positive minimum physical area slope by shifting the matched vacuum-interface Einstein radial slope upward. Use \(m^2=1/(6\gamma)\) and \(\phi\) normalized as in CP106. The dust follows coordinates \(l=\mathrm{const}\) and \(t\) is its Jordan proper time. The Einstein metric and frame derivatives are
\[
 ds_E^2=-N^2dt^2+B^2dl^2+r^2d\Omega^2,\quad
 N=e^{\phi/\sqrt3},\quad n=N^{-1}\partial_t,\quad s=B^{-1}\partial_l,
 \qquad R_J=r/N.
\]
Set \(U=nr,\ \Gamma=sr,\ \Pi=n\phi,\ \Phi=s\phi,\ W=n\log B,\ a=\Phi/\sqrt3,\ \bar W=W-\Pi/\sqrt3\). Let \(D=4\pi G\rho_E\) be the dust rest density in the Einstein frame, and \(V=(1-e^{-2\phi/\sqrt3})^2/(16\gamma)\). Conservation of dust particles gives
\[
 D(t,l)=D_0(l)\left(\frac{r_0(l)}{r(t,l)}\right)^2
       \frac{B_0(l)}{B(t,l)}e^{-(\phi(t,l)-\phi_0(l))/\sqrt3},
 \qquad M=\frac r2(1+U^2-\Gamma^2).
\]
In particular the scalar trace source is linked to moving, conserved matter, not imposed as a time pulse. The CP106 initial condition is the **normal Hessian** \(H_\phi(n,n)=0\), not \(n\Pi=0\) in these comoving coordinates: initially \(n\Pi=a\Phi\).

The first-order evolution used here is
\[
\begin{aligned}
 nU&=-M/r^2-r[(\Pi^2+\Phi^2)/2-V]+a\Gamma,
 & n\Gamma&=aU-r\Pi\Phi,\\
 n\Pi&=s\Phi+F_\Pi,
 &n\Phi&=s\Pi+a\Pi-W\Phi,\\
 F_\Pi&=(2\Gamma/r+a)\Phi-(W+2U/r)\Pi-V_\phi+D/\sqrt3,\qquad\\
 n\bar W&=-W^2+a^2+2M/r^3-D-\Pi^2+\Phi^2-F_\Pi/\sqrt3 .
\end{aligned}
\]
Here \(nr=U,\ n\log B=W,\ n\phi=\Pi\). The Hamiltonian constraint is used once to eliminate \(s\Gamma\) from the \(W\) equation, and subtracting \(n\Pi/\sqrt3\) cancels the principal derivative \(sa\). The remaining principal scalar pair has radial speeds \(\pm N/B\); the dust and metric variables have local evolution with no extra radial principal derivatives in this reduction. A classical solution is assumed smooth and before shell crossing; initial \(r,\Gamma,\phi,\Phi,D\) come from the constrained CP106 construction. Numerical residuals test \(sr-\Gamma,\ s\phi-\Phi\), the Hamiltonian and momentum constraints, and the independent mass law
\[
 sM=r^2[(D+(\Pi^2+\Phi^2)/2+V)\Gamma-\Pi\Phi U].
\]

## 2. Independent optical ledger

The Jordan-normalized null expansions have the sign of the radius slopes
\[
 Y_\pm=U-r\Pi/\sqrt3\ \pm\ (\Gamma-r\Phi/\sqrt3).
\]
A future trapped sphere has \(Y_+<0,\ Y_-<0\); an expanding, or anti-trapped, sphere requires both positive. Let \(L_\pm=n\pm s\), \(g_\pm=L_\pm\phi\), and define along \(dl/dt=\pm N/B\)
\[
 \kappa_E=W\pm a,\quad \kappa_J=N\bar W,\quad
 \frac{d\log b}{dt}=-\kappa_J,\quad b(0)=1.
\]
Einstein focusing and the conformal transformation give the full affine ledger, not only its sign at a marginal surface:
\[
 \frac{d(bY_\pm)}{dt}=-bNr\left[
    D+\frac43g_\pm^2+\frac{L_\pm g_\pm-\kappa_E g_\pm}{\sqrt3}
 \right] .
\]
The code integrates this expression along each of 26 rays per profile, independently comparing it with \(bY_\pm(t)-Y_\pm(0)\). The state can have intervals with different stress signs; a net negative change is weaker than pointwise focusing everywhere.

## 3. Numerical result and controls

Fourth-order centered spatial differences, RK4, cubic ray interpolation, and grids of 601, 1201 and 2401 points are used. The baseline evolved grid is \(l\in[.24,3.18]\) in core curvature units. Conclusions are restricted to \(l\in(.79,2.63)\) and \(t\le.36\), before the continuum light cone from the frozen artificial boundaries can reach that box at the observed speed cap. This is a numerical causality check, not a rigorous PDE enclosure. An enlarged grid at matched spacing moves both boundaries, with the same slopes to numerical precision; halving the timestep checks the separate time error. Neither the central region nor the exterior at arbitrarily large radii is evolved here.

| Width \(w\) | Initial min \(J\) | First grid trapping time | Slopes at \(t=.36\) |
|:--|--:|--:|:--|
| 0.15 | 0.012008 | 0.0268523 | \(-0.153419,\ -0.179882\) |
| 0.06 | 0.010020 | 0.0224343 | \(-0.155216,\ -0.179000\) |

The maximum affine ledger errors were \(1.94\,10^{-9}\) and \(3.75\,10^{-8}\), respectively.

The last-time slopes in this table are evaluated at the **initial** minimum-\(J\) coordinate, not along a moving horizon. The first trapping time scans the interior grid each timestep and interpolates a crossing; it is not an interval-certified event. The maximum of \(\min(Y_+,Y_-)\) over all tested grid times remained below \(-.009\) in both cases. All tracked rays had net negative affine change: for \(w=.15\), outward budgets range from \(-.17649\) to \(-.05326\), inward from \(-.47762\) to \(-.32771\). For \(w=.06\) the two ranges were \([-.19093,-.05454]\) and \([-.47844,-.34308]\). The minimum \(B\) exceeded .951 in the observed region; no shell-coordinate degeneracy was seen there. The largest fine-grid Hamiltonian residual over diagnostics was \(8.48\,10^{-7}\) or \(2.99\,10^{-5}\) respectively (the narrower edge is harder to resolve). The flat vacuum control preserves slopes \(+1,-1\); a separate GR run with \(\phi=0\) and a smooth dust core reproduces the exact bound-shell radius and velocity to floating-point precision in the tested interval. An early GR control mistakenly left the scalar forcing in the metric's transformed variable; it was corrected before these results.

**Independent short-time comparison.** Translating CP106's Gaussian-normal \(A_4=\partial_\tau^4\phi|_0\) to the dust frame changes the \(t^2\) coefficient of \(H_\phi(n,n)\). The dust velocity relative to the initial Einstein geodesic normals grows as \(q\tau/\sqrt3\), their mixed Hessian starts as \(-W_G q\tau\), and the normal proper time is \(N_0t+O(t^3)\). The resulting coefficient is \(N_0^2[A_4/2-2W_G q^2/\sqrt3+q^2q'/3]\). The measured coefficient near \(t=.00208\) is within 0.1% of this prediction for \(w=.15\) and within 4.7% for the narrower edge. This comparison tests frame and source placement; it is not the trapping test.

## 4. Analytic Einstein-frame trapping for the near-neck family

Suppose an exact time-symmetric screened data set has a first zero of \(\Gamma=r'\) inside the constant Jordan density core \(D_J=3/2\), with \(r'>0\) from the regular center to this sphere. CP105's maximum principle gives \(0\leq\phi\leq(\sqrt3/2)\log(1+m^{-2})\). Thus \(D\geq(3/2)/(1+m^{-2})^2\) and \(V\leq 3m^2/[8(1+m^2)^2]\). Integrating the positive-density mass law from the center gives \(r^2\leq(1+m^{-2})^2\) at the first \(\Gamma=0\), where \(2M=r\). In particular \(r^2 V\leq 3/(8m^2)\). For \(m^2>3/4\),
\[
 nU=-1/(2r)-r\Phi^2/2+rV<0,\qquad n\Gamma=0
 \quad\text{at that initial sphere}.
\]
Both Einstein radius slopes \(U\pm\Gamma\) therefore turn negative immediately on a smooth continuation. For the two numerical profiles, this first Einstein marginal lies in the core and \(nU\) is about \(-.410\) in each. This theorem does not apply to a monotone Einstein-radius initial star or to arbitrary unscreened scalar data.

An exact regular globally hyperbolic Einstein-frame completion with a noncompact Cauchy surface and this trapped sphere meets the convergence/geometry assumptions of [Penrose's null incompleteness theorem](https://doi.org/10.1103/PhysRevLett.14.57): the canonical scalar and ordinary dust satisfy the Einstein null energy condition. This is conditional on the global hypotheses and does not establish a curvature singularity, an incomplete Jordan-frame geodesic, or the outcome of an arbitrary collapse. Whether the conformal factor stays adequately controlled along a relevant geodesic remains a separate question.

[Guo, Wang and Frolov](https://arxiv.org/abs/1312.4625) provide related spherical \(f(R)\) collapse work using a different formulation and matter setup. CP107 targets the short optical evolution of the CP106 screened dust family, not reproduction of that paper or a priority claim. Next, investigate a regular monotone-radius collapse started well before either marginal surface, with a causal scalar preparation rather than a tuned near-neck initial geometry.

