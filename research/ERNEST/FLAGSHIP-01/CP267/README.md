---
title: "CP267: A sharp phase-area bound on the pressure that delays trapping"
author: "Levario Ramirez"
date: "16 December 2026"
---

## Plain-language result

In these massless Dirac models, the pressure that keeps outward light moving is limited by how much spinor current can cross the inward light path, and by how that current changes the spinor's phase. Even if the phase were arranged as favorably as the mathematical bound allows, the most compact tested central ray could not stay open beyond coordinate time **0.03446** on its calculated geometry. Outward light actually stopped gaining radius at **0.02690**. This is an obstruction within the tested geometry and matter reduction, not a general prohibition on collapse reversal.

## From spinor flow to pressure

Use the paired, torsion-free, classical massless radial reduction. On a causal inward line \(x=\ell-t\) in \(ds^2=e^{2S}(-dt^2+dx^2)+R^2d\Omega^2\), separate co-propagating amplitudes \(a\) from crossing amplitudes \(c\). Group the appropriate components of the two opposite chiralities with the fixed CP266 tetrad convention. Put \(\gamma=e^S/R\). The characteristic equations and angular stress then give
\[
\dot a=-\gamma c,\quad Q=2\,\mathrm{Im}(a^\dagger c),\quad
\int B\,d\lambda=8\pi G\int\gamma Q\,dt
=-16\pi G\,\mathrm{Im}\int a^\dagger\,da.
\]
Here \(B=4\pi GR^2T_{ln}\), \(d\lambda=e^{2S}dt\), and \(K=R\,l(R)\) obeys \(dK/d\lambda=B-1\). The sign and tetrad factors were tested separately in both original solvers.

The number density and number current are \(N=\|c\|^2+\|a\|^2\), \(J=\|c\|^2-\|a\|^2\), with \(\partial_tN+\partial_xJ=0\). For a prefix ending at \(T\), the past-directed wedge intersects the launch slice on \([\ell-2T,\ell]\). Across the evolving right boundary it loses \(N+J=2\|c\|^2\); across the left boundary it loses \(N-J=2\|a\|^2\). Consequently \(P=\int_0^T\|c\|^2dt\le P_*=\tfrac12\int_{\ell-2T}^{\ell}N(0,x)dx\), with no unknown boundary flux. This is a number-current budget, not a particle energy cutoff.

## Sharp phase-area bound

Reparametrize by \(s=\int_0^t\gamma^2dt\), \(L=s(T)\), \(r=\|a(0)\|\). Then \(\int_0^L\|a_s\|^2ds=P\). With endpoint unrestricted, the sharp upper bound for \(|\mathrm{Im}\int_0^L a^\dagger a_s ds|\) is
\[
\mathcal A(L,P,r)=
\begin{cases} LP/\pi,&r=0,\\[2pt]
 LP/(2\theta)+(r^2/2)\tan\theta,&r>0,\quad
 \theta/\cos\theta=\sqrt{LP}/r,\quad 0<\theta<\pi/2.
\end{cases}
\]
For zero action or length the bound is zero. To prove it, put \(v=a_s\) and use the self-adjoint integral operator \(M(s,u)=\tfrac i2\operatorname{sgn}(s-u)\). The signed area is \(\langle v,Mv\rangle+\operatorname{Re}\langle i a(0),v\rangle\). Its eigenfunctions are the complete antiperiodic Fourier basis with eigenvalues \(L/[(2j+1)\pi]\), \(j\) any integer. For \(\eta>L/\pi\), completion of the square gives
\[
\eta P+\tfrac14r^2\langle 1,(\eta-M)^{-1}1\rangle
=\eta P+\tfrac12r^2\tan\bigl(L/(2\eta)\bigr).
\]
Indeed \(f=(\eta-M)^{-1}1\) solves \(f'=if/\eta\) and \(\eta[f(0)+f(L)]=2\). Minimizing yields the displayed formula. The equality derivative is \(v=(\eta-M)^{-1}i a(0)/2\); when \(r=0\) it is the top Fourier mode at fixed action. Complex conjugation, after a fixed unitary rotation making \(a(0)\) real, reverses the sign. The comparison is sharp over paths, not over solutions of the coupled Einstein–Dirac equations.

\newpage

## A causal outgoing-envelope test

For each prefix,
\[
K(T)\le K(0)-\lambda(T)+16\pi G\,\mathcal A(L(T),P_*(T),r).
\]
Whenever the right side is nonpositive, outward expansion cannot be positive at that event. The first sign loss of this upper envelope is a single-event deadline, **not** a proof it can never reopen later. Continue testing the envelope or invoke a separate monotonicity condition for that claim. The bound uses the initial wedge charge and the geometry along the ray, but no choice of angular phase or sampled pointwise maximum of \(B\).

| Sourced near-margin phase | Observed central \(K=0\), coordinate \(t\) | Envelope first nonpositive | Labels with a crossing of the envelope / 193 |
|:--|--:|--:|--:|
| \(\pi\) (most compact) | 0.0268970 | 0.0344593 | 185 |
| \(+\pi/2\) | 0.1258215 | 0.1582290 | 151 |
| \(-\pi/2\) | 0.1585275 | Not by 0.20 | 0 |

At the most compact ray's first observed loss, the actual signed angular-pressure dose was 0.00058434 (in the length units of \(K\)), versus 0.00443135 with the measured crossing charge or 0.00628041 with the initial-wedge allowance. At the end of its run the sharp wedge bound 0.06211585 improves on the norm-only Cauchy–Schwarz triangle bound 0.06928414 obtained from the same charge. The improvement is not a comparison with the older pointwise \(B\) cutoff. At the weak CP261 unprojected central ray's endpoint, the signed dose 0.00055065 is below the wedge bound 0.00454900 (triangle 0.00564375); the outgoing slope remains positive there while inward convergence persists.

## What was actually tested

Eleven unchanged sourced runs: three meshes each for the two weak preparations, and five configurations for the three near-margin phases. The compact tube used 193 inward labels. We reconstructed \(Q\) from separately interpolated components, integrated the phase from a direct along-ray derivative, and independently computed the stress and geometric \(K\). The phase/stress residual on the most compact run decreased from \(3.16\times10^{-8}\) to \(1.24\times10^{-10}\); the finest weak residuals were below \(1.43\times10^{-9}\). The resolved charge never exceeded its available wedge norm on sampled points. The report includes one corrected coarse-grid tolerance, 300 equality-path tests, five discrete spectra, and 500 complex-vector checks. These are numerical checks, not interval enclosures.

The mathematical extremizer is a rotating derivative; at zero initial amplitude the path is a semicircle. The underlying free-endpoint area geometry is related to the classical [Dido problem](https://doi.org/10.1080/26375451.2023.2250980). It is not claimed as newly discovered geometry. The contribution tested here is its use with the characteristic phase and causal crossing budget in this specific matter model. The paired spherical spinor starting point has precedent in [Ventrella and Choptuik](https://arxiv.org/abs/gr-qc/0304007); the enclosed mass conventions follow [Hayward](https://arxiv.org/abs/gr-qc/9408002).

**What's missing:** the wedge controls the crossing amplitude action in the area problem, not the crossing field's own phase rate. It does not bound the competing inward negative-stress dose at fixed charge alone. Test that other phase rate next under an independent physical spectral or derivative constraint. No fine-tuned formation, sustained reversal, or geodesic completeness was demonstrated.
