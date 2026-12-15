---
title: "CP225 | When a long optical throat defeats a uniform energy bound"
subtitle: "Open regular-center Dirac model, with an amplitude-scaled control"
author: "Levario Ramirez"
date: "15 December 2026 UTC · Flagship 01"
---

## KISS

**The previous mean-energy bound works at each fixed geometry, but need not stay useful as an optical throat lengthens.** In an open, regular-center model, a fixed-size prescribed pulse can increase the worst output-to-input mean absolute Dirac energy ratio in proportion to \(\log L\), where \(L\) is the throat's optical length. No horizon, zero-energy eigenstate, or reflecting wall is needed.

The effect depends on how the pulse is held fixed. The example makes a fixed change to a coupling whose background value is shrinking as \(1/L\). If the pulse instead shrinks with the background, its effect on the energy norm goes to zero. This distinguishes a mathematical nonuniformity from a collapse mechanism. The convenient example's global metric cannot be sourced by ordinary nonnegative-density matter; a local alternative satisfies the dominant energy condition but is not globally matched or evolved.

## Precise setup

In a single angular channel \(k\ge1\), let \(H_L=J\partial_x+v_L(x)\sigma_1\). The core \(0<x\le1\) and the open exterior \(x\ge L\) have \(v_L=k/x\); between smooth positive joins the long flat interval has \(v_L=\epsilon/L\) for fixed \(\epsilon>0\). Put \(X=\mathbf 1_K\) on a fixed test shell inside the plateau, independent of \(L\). The regular center and open exterior select the self-adjoint domain. No zero eigenstate exists: the regular zero solution grows in the exterior, while the decaying one is excluded at the center. The exact local asymptotic is
\[
 X|H_L|^{-1}X =
 \frac{2}{\pi}\log L\,|X e_G\rangle\langle X e_G|+O_K(1),
 \qquad e_G=(1,0).
\]
Thus the squared local control constant for **the first absolute moment**, not the second, grows logarithmically. The other spinor component remains bounded.

## Where the logarithm comes from

At imaginary frequency \(i\zeta\), match the regular modified-Bessel mode at the center to the decaying one in the exterior, using the first-order Dirac equations. The matched upper-component Green kernel on \(K\) behaves like \(1/\zeta\) between \(1/L\) and a fixed frequency. Below \(1/L\) it is at most order \(L\), and the band shrinks like \(1/L\). The high-frequency resolvent is integrable. Integrating with \(|H|^{-1}=(2/\pi)\int_0^\infty(H^2+\zeta^2)^{-1}d\zeta\) yields precisely the displayed rank-one term. Smoothing the joins does not remove it.

## A pulse makes it dynamical

For some fixed compact neutral change \(\lambda b(t)\chi(x)\sigma_1\) with a short smooth time profile, the norm of prescribed evolution in \(\||H_L|^{1/2}f\|\) grows as \(\sqrt{\log L}\). The proof uses a compact dual test obtained by applying \(H_L\) to \((\chi',0)\), whose own dual norm stays bounded. The pulse injects a nonzero constant-component overlap, shown by the sign \(-\int\chi\chi''=\int|\chi'|^2>0\) and an exact controlled higher-order remainder. The static logarithm then contributes to actual evolution, with a matching upper order from finite-time Duhamel and uniform inhomogeneous graph bounds. Squaring gives the mean-energy ratio. In contrast, for the same profile scaled as \(1/L\), the interaction-picture change is \(O(\sqrt{\log L}/L)\) in that norm. Large transfer for the fixed-amplitude case is relative to an initially small resource; it is not unlimited energy for a unit state.

\newpage

## Matched-resolvent replay and controls

The table shows the expectation of the localized inverse absolute energy in a unit constant upper-component test on \(3<x<4\), integrated to imaginary frequency 64. The omitted tail contributes at most \(2/(64\pi)<0.010\). Upper and lower channels and the open boundary are treated separately. Three spatial/frequency quadratures and independent \(k=1\) diagonal and zero-frequency identities reproduce the integrals. The asymptotic coefficient \(2/\pi=0.636620\) is from the proof, not a fitted assumption.

| Open collar model | Upper test at \(L=16\) | Upper test at \(L=262144\) | Slope vs \(\log L\), last four points | Lower test at \(L=262144\) |
|:--|--:|--:|--:|--:|
| \(k=1,\ v=0.3/L\) | 1.9106 | 7.9367 | 0.63616 | 1.0188 |
| \(k=2,\ v=0.3/L\) | 1.7919 | 7.8432 | 0.63620 | 1.0035 |
| \(k=4,\ v=0.3/L\) | 1.7337 | 7.8001 | 0.63622 | 0.9928 |
| \(k=1,\ v=0.2\) fixed | 1.0359 | 1.0330 | <0.00001 | 0.9081 |

Across the sampled inverse-length plateaus the finite-length slopes differ from \(2/\pi\) by under 0.002. The freely translated dual witness also reproduces a positive first-order coefficient (0.122529 for one short pulse). This computation does not simulate full time evolution. Its sustained effect at small fixed amplitude is established by the proof and does not rely on the numerical sign. Standard supersymmetric Weyl correspondence is documented in [Eckhardt et al.](https://arxiv.org/abs/1206.4966); the known [Schwarzschild zero-frequency solution](https://arxiv.org/pdf/1104.2772#page=4) concerns an existing horizon, not this finite regular collar.

## Which geometries are physically admissible?

For the illustrative optical metric \(A(-dt^2+dx^2)+r^2d\Omega^2\), assigning \(r=x\) and \(A=(xv_L/k)^2\) gives negative enclosed Misner–Sharp mass on a deep fixed shell because \(1-r'^2/A<0\). A regular static body with \(\rho\ge0\) and monotone radius cannot do that: see the [static mass equation](https://arxiv.org/pdf/1610.03805#page=37). This rejects **that global embedding** as ordinary static GR matter.

There is a more physical local alternative. Let \(r'=a\sqrt A\) and \(\sqrt A=\epsilon r/(kL)\) with \(0<a\le1/\sqrt2\). The same optical Dirac coupling is retained and the effective plateau stresses satisfy
\[
 8\pi r^2(\rho,p_r,p_t)=(1-a^2,\ 3a^2-1,\ a^2).
\]
They obey the dominant energy condition locally. This is an effective static tensor, not a material model with a verified causal equation of state. A matched static DEC comparison at \(a^2=1/3\), with a regular \(p_r=0\) core and Schwarzschild exterior, can make an optical interval arbitrarily long at fixed exterior mass. But its potential height stays fixed, rather than falling like \(1/L\). Thus long optical length alone does not imply the mechanism. Its core density diverges along that sequence; no matter evolution or pulse sourcing is established.

**Next falsification.** Test whether a fixed-mass, asymptotically normalized, globally admissible geometry can realize the required long plateau and, separately, whether a compatible dynamical source permits fixed optical-time forcing rather than only the harmless fractional scaling. No signed null-stress, backreaction, two-way expansion or collapse reversal is established.

**Replay.** The ZIP includes the exact proof, assumptions, piecewise matched benchmark, three numerical refinements, independent zero-frequency check and primary references.
