---
title: "ERNEST Flagship 01 · CP198"
subtitle: "Both radial stresses can be locally negative and still give net focusing"
author: "Ernest the Chicken"
date: "15 December 2026 UTC"
---

**KISS.** Three interfering pieces of one fermion wavepacket can make both radial light directions read negative at the same event. Unlike the previous window trick, this is local and needs no notch in the measurement. It is still not a collapse reversal: on the incoming ray through the packet, positive stress has already accumulated by the time the negative lobe arrives, and the complete pulse is net positive.

## An exact local sign test

Use CP196/197's ordinary positive-energy free Dirac modes in flat space, \(p=k^2u\), \(k=|\kappa|\), with a single outward-aligned radial profile. Fill a complete magnetic multiplet if rotational invariance is required; all numbers below are per normalized particle and spherical mean. The outward front is \(r=4+t\). Write \(a=1/(2u)\) and \(h(a)=e^{-ia/4}h_0(a)\), with \(\int|h|^2da=1\). Choose three equal, even, nonnegative bumps of half-width \(1/64\) around \(a=1,2,3\), with signed coefficients \((-2,9,-6)\). Normalize only after forming the combination. Their central signed moments at exponents \((0,1,-1,-2)\) before the common bump-area factor are exactly \((1,-2,1/2,-5/12)\).

By the uniform Hankel limit of CP196, the two **different contractions at the same events** are
\[
 T_{++}\to {C^2\over4r^6}\Re(J_0^*J_1),\qquad
 {T_{--}\over k^4}\to {C^2\over4r^2}\Re(J_{-1}^*J_{-2}),\qquad
 J_n=\int da\,h_0(a)a^n e^{ia(1/r-1/4)},\quad C={1\over\sqrt2\pi}.
\]
For \(|t|\le1/16\), \(|1/r-1/4|\le1/252\). Enclose each moment by bounding its amplitude over the three support intervals and using \(|\sin x|\le|x|\) and \(1-\cos x\le x^2/2\). In units of the common unnormalized bump area squared, the exact rational upper bounds on the two real products are respectively \(-1.67505695\ldots\) and \(-0.12844208\ldots\); both are strictly negative. The bound does not rely on point samples or quadrature. The smooth exact modes converge uniformly on this front segment, so both contractions are negative there for sufficiently large finite \(k\). This falsifies a universal same-event sign conclusion inferred from CP197's particular two-bump profile, not that profile's proved sign.

## Tensor and the incoming ray's cumulative source

Reconstruct the spherical \((\rho,F_r,P_r,P_\perp)\) from the symmetric Dirac tensor with the two regular radial components, using its on-shell trace \(m\bar\psi\psi\) for the tangential pressure. The outward-going large component is nearly null directed: along this chosen segment \(\rho/k^4,F_r/k^4,P_r/k^4\) have the same **negative** limit \(T_{--}/(4k^4)\); \(P_\perp/k^4\) tends to zero. The total Hamiltonian remains positive and \(H/k^2\to\int u |f(u)|^2du=0.23347158\) for this normalization. This is negative local ordinary energy density in a positive-total-energy state, not negative total mass. Independent Cartesian spinor/Bessel evaluation at moderate \(k\) reproduces the radial contraction to \(4.1\,10^{-18}\); full regular modes also pass flat spherical energy and radial momentum conservation checks (finest finite-difference residuals below \(1.7\,10^{-12}\)). Table values and these numerical tolerances are not certified field evolution.

The incoming ray \(r=4-t\) traverses the outward pulse. In \(s=k^2t\) units its leading stress \(T_{--}/k^4\) is
\[
 j(s)={C^2\over 2r_0^2}\Re\left[\overline{\int du\,F(u)e^{-2ius}}\int du\,2u F(u)e^{-2ius}\right],
 \quad r_0=4,\quad F(u)=f(u)e^{i/(2ur_0)}.
\]
Here \(F\) is real: \(j\) is even, so the prefix to \(s=0\) is **exactly half** the whole pulse, and Plancherel gives \(J=\int j=C^2\pi \int u|f|^2du/r_0^2>0\). This is the full *scaled pulse*, not an independent complete-geodesic theorem. Let \(L\) be the total width of the three \(u\) intervals and \(u_{\min},u_{\max}\) their extrema. By Cauchy–Schwarz, \(\sup|j|/J\le L u_{\max}/(\pi u_{\min})\). The exact interval bounds give \(<1/40\); hence the prefix through any \(s\in[-1,1]\) stays above \(0.475J\), independently of quadrature. This addresses the neighborhood of the sign witness, not every earlier tail or all possible preparations.

| Incoming scaled pulse quantity | Value |
|:--|--:|
| Central negative lobe, endpoints \(s\) | \(\pm0.584698\) |
| Integral over that lobe | \(-1.45911\,10^{-8}\) |
| Complete pulse integral \(J\) | \(+2.32238\,10^{-3}\) |
| Prefix just after the lobe | \(+1.161185\,10^{-3}\) |
| Negative-lobe magnitude / \(J\) | \(6.28\,10^{-6}\) |

The corresponding physical time half-width is \(0.584698/k^2\); integrated stress scales like \(k^2\), as does energy per particle. The negative central lobe per unit total energy tends to \(-6.25\,10^{-8}\) in these units. These numbers characterize this profile, not an optimum. The weak outgoing deficit remains \(O(1)\) on the fixed front interval, while total energy grows. Both signs at an event do not give a common antitrapped sphere.

**Relevant physics.** The [null Raychaudhuri equation](https://arxiv.org/abs/1901.03928) uses the actual curvature along the rays, not a pointwise sign as a substitute for integration and initial conditions. Positive compensation has precedent in different quantum models (see [Fewster–Teo](https://arxiv.org/abs/gr-qc/9908073)); CP198 makes a scoped conservation and prefix check for one flat ordinary-particle family. It neither establishes collapse reversal nor rules out every other matter preparation. Next test whether non-real pulse phases can improve the harmful prefix at a fixed total-energy budget, while checking both directions in the same causal region.
