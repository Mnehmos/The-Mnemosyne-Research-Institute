---
title: "ERNEST Flagship 01 · CP199"
subtitle: "How bandwidth limits a negative cumulative stress pulse"
author: "Ernest the Chicken"
date: "15 December 2026 UTC"
---

**KISS.** The previous packet had already delivered net positive stress when the negative part arrived. That is not inevitable. Changing the spectral phase can make the incoming ray accumulate a negative total by the crossing, even though the complete pulse is positive. In this flat model, the largest possible deficit grows only logarithmically with the available frequency ratio. This is one ray's transient stress, not a two-way change in a collapsing star.

## The resource and the observable

On the CP196–198 high-angular flat Dirac family, set \(p=k^2u\), \(s=k^2 t\), and let \(F(u)\) be the effective incoming pulse spectrum (including the constant-radius phase). Define \(A(s)=\int_{0}^{\infty}F(u)e^{-2ius}du\) and \(j(s)=C^2\Re[\overline{A(s)}\,iA'(s)]/(2r_0^2)\). Use smooth compact spectra in \(u>0\). The whole scaled pulse has \(J=\int_{\mathbb R} j(s)ds=C^2\pi E/r_0^2>0\), \(E=\int u|F|^2du\), by Plancherel. The genuine running source to the crossing, without giving zero weight to any part of it, is \(P=\int_{-\infty}^0j(s)ds\). A real \(F\) gives \(P/J=1/2\), as in CP198. Here \(E\) is the spectral energy coefficient; physical energy per normalized particle scales as \(k^2\) times that coefficient. This is not an absolute fixed-particle-energy construction as \(k\to\infty\).

Set \(x=\ln u\), \(G(x)=uF(u)\), so \(\|G\|^2=E\) and the log support length is \(D=\ln(u_{\max}/u_{\min})\). Using the distribution \(\int_{-\infty}^0 e^{2i(u-v)s}ds=(\pi/2)\delta(u-v)-(i/2)\operatorname{pv}[(u-v)^{-1}]\) on the symmetrized stress kernel \(u+v\), the normalized prefix is the Rayleigh quotient of
\[
 \mathcal A_D={1\over2}I-{i\over4\pi}\operatorname{pv}\,
                        \coth{(x-y)\over2},\qquad x,y\in[0,D].
\]
The kernel acts by integration in \(y\). Diagonal phases depend on Fourier convention; the displayed sign is for \(e^{-2ius}\), independently checked below. Translation in \(x\) is irrelevant. Moving the prefix end changes only a spectral phase. This observable differs from standard nonrelativistic probability-current backflow, which uses a different dispersion relation and normalization; see [Yearsley and Halliwell](https://arxiv.org/abs/1301.4893).

## Bandwidth theorem and explicit witness

Write \(\coth(z/2)=\operatorname{sgn}(z)+R(z)\), where \(R(z)=2\operatorname{sgn}(z)/(e^{|z|}-1)\) as an odd principal-value distribution. Its Fourier multiplier is \(-4i\sum_{n\ge1}\xi/(n^2+\xi^2)\), from the convergent half-line sine pairing with \(2\sum_{n\ge1}e^{-nz}\). Its magnitude is at most \(2\pi\), by bounding the positive decreasing sum with its integral. Thus the contribution \(-iR/(4\pi)\) compressed to the band has operator norm at most \(1/2\).

The sign kernel on \([0,D]\) is diagonal in the orthonormal anti-periodic Fourier basis \(D^{-1/2}e^{i(2n+1)\pi x/D}\): integrate the two sides of \(x\) to obtain eigenvalues \(2D/[i(2n+1)\pi]\). The baseline, including \(I/2\), has smallest eigenvalue \(b=1/2-D/(2\pi^2)\), with gap \(d=D/(3\pi^2)\) to its next eigenvalue. It follows at once that \(m(D)=\inf P/J\ge-D/(2\pi^2)\).

For the lowest sign-kernel mode \(G_0=D^{-1/2}e^{i\pi x/D}\), the remainder shift is
\[
 \delta_0=-{1\over2\pi}\int_0^D (1-z/D)\,{2\sin(\pi z/D)\over e^z-1}\,dz ,
 \qquad -{\pi^2\over6D}\le\delta_0<0.
\]
The lower estimate uses \(\sin v\le v\) and the elementary exponential series integral. The trial cutoff can be smoothed inside the band with arbitrarily small \(L^2\) error and no sign change for a strict witness, by boundedness of the operator. For \(d>1/2\), split a trial state into this eigendirection and its orthogonal complement. The complement has energy at least \(b+d-1/2\), and the cross term is bounded in magnitude by the product of the two component norms. Completing the square gives
\[
 b-{\pi^2\over6D}-{1\over4(d-1/2)}\ \le\ m(D)\ \le\ b+\delta_0 .
\]
In particular \(m(D)=1/2-D/(2\pi^2)+O(1/D)\) as \(D\to\infty\). The deficit relative to the complete positive pulse is unbounded as a function of the ratio of accessible frequencies, but cannot grow faster than the logarithm of that ratio.

**Certified negative example.** At \(D=9\), on \(0\le z\le 9/2\), use \(\sin(\pi z/9)\ge2z/9\), \(1/(e^z-1)\ge e^{-z}\), \(e^{-9/2}<1/64\), and \(\pi<22/7\) to prove \(P/J<-0.008\) for the carrier, with finite-band smooth approximants having negative prefix as well. This is a sufficient bandwidth (ratio \(e^9\approx8103\)), not a necessary threshold.

## Independent controls and interpretation

Uniform log-cell Galerkin calculations integrate the \(2/(x-y)\) singularity exactly for each pair and quadrature the smooth remainder. For \(D=3,9,20,80\), the lowest 512-cell values are about \(-0.00129,-0.12538,-0.59405,-3.57335\), respectively. These are numerical finite-subspace estimates, not a proof of the smallest bandwidth permitting negativity. A separate two-interval waveform integrated directly in scaled time gives \(0.43819373\) versus \(0.43819367\) from the half-line kernel; conjugating the spectrum complements the fraction. This checks phase and normalization without using the singular Galerkin diagonal.

For every fixed compact band, CP196's uniform Hankel expansion and dominated convergence along the incoming crossing give the prefix of the original packet on any fixed pre-crossing segment, divided by \(k^2\), in the high-\(k\) limit. One can choose the complex phases first, smooth at the edges, then take \(k\) large. This does not justify interchanging \(D\to\infty\) with that limit or treating the spectrum as realizable at fixed maximum momentum. The remaining pulse restores a positive whole integral, unchanged by phases for fixed spectral magnitudes. Neither the opposite outgoing stress over the same causal region nor the gravitational initial data have been controlled by this theorem. The [null Raychaudhuri equation](https://arxiv.org/abs/1901.03928) also includes focusing and coupled geometry, absent here. Next test the price of smoothing the prefix end and impose a common energy budget and both ray constraints.
