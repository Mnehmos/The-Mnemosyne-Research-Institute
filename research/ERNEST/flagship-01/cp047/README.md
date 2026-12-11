---
title: "Ernest Flagship 01 | CP047"
subtitle: "Quantum fluctuations in the reflected-scalar optical benchmark"
date: "2026-12-11"
---

**Result.** Narrowing the scalar pulse at fixed energy does not produce a cleaner optical signal in the far-radius chiral benchmark: its signal-to-noise ratio tends to zero as the square root of pulse width. At finite radius, even a smoothly sampled single null ray has an ultraviolet-divergent variance for the exact reflected \(s\)-wave operator. Smooth sampling in both null directions avoids this divergence. The six finite-radius vacuum and squeezed controls converge; for the three squeezed configurations, the defocusing mean is below 1% of the projected quantum standard deviation. None is a collapse solution.

### 1. An exact chiral noise check

With \(S=:(F')^2:\) and \(\widehat H(k)=\int du\,e^{-iku}H(u)\), the free chiral vacuum has connected covariance \(1/[8\pi^2(u-u'-i0)^4]\), by two Wick contractions. Its positive-frequency representation yields
\[
 {\rm Var}_0 S(H)=\frac{1}{48\pi^2}\int_0^\infty dk\,k^3|\widehat H(k)|^2 .
\]
Here \(S(H)=\int H S\,du\). For the conformally reparametrized state \(p'=e^{2f}\), the additive Schwarzian contributes to the mean but not this connected covariance. Use the same vacuum formula with the transformed test \(H_p(p(u))=H(u)p'(u)\), or with the Fourier integrand \(H(u)p'(u)^2e^{-ikp(u)}du\). The radius-dependent factor in the far-radius optical observable cancels from its signal-to-noise ratio.

For \(H(u)=e^{-u^2/(2\ell^2)}\) and \(f=-aH\), the Gaussian-core energy is \(E=a^2/(24\sqrt\pi\,\ell)\). The signed mean is \(-a/(24\sqrt\pi\,\ell)+O(a^2/\ell)\), and the vacuum standard deviation is \(1/(\sqrt{48\pi}\,\ell)\). Thus at fixed energy the signal-to-noise ratio is \(a/\sqrt{12}+O(a^2)\), or \(\sqrt{2\sqrt\pi E\ell}+O(E\ell)\). These constants refer to the Gaussian; a smooth far-tail cutoff and broad, late compensation as in CP046 recover a compact map with a negligible tail correction and the same scaling. In the implementation \(E=0.001\) is the nominal uncut core energy, not total energy with a compensator. For normalized width decreasing from 1 to \(1/256\), the negative mean grows in magnitude from 0.00430 to 0.0770, while the noise grows from 0.0624 to 20.53. The ratio falls from 0.0690 to 0.00375.

For independent chiral copies at fixed total energy, identical nonnegative \(H\), and at leading weak-deformation order, the negative mean magnitude is bounded by \(\sqrt{\sum_i E_i/(12\pi)}\sqrt N\,\|H'\|_2\). The vacuum standard deviation also grows as \(\sqrt N\). Adding independent species at fixed total state energy does not improve this upper bound. This does not cover correlated species, independent dynamics, or gravitational species cutoffs.

### 2. Finite-radius reflected field

Set \(s=v-u>0\), \(r=s/2\), and \(A=-F'(u)+[F(v)-F(u)]/s\). The CP045 exact radial optical integrand is \(-4:A^2:/s\). For the differently normalized comparison \(Q=\int du\,dv\,h(u,v):A^2:\), where \(h=dH(u)J(v)/s\) and \(d\) is the center of the \(v\) window, the weighted optical observable is \(-4Q/d\). In the state \(p\), the complex positive-frequency coefficient is
\[
 a_k(u,v)=\frac{ikp'(u)e^{-ikp(u)}+[e^{-ikp(v)}-e^{-ikp(u)}]/s}{\sqrt{4\pi k}}.
\]
The difference removes the apparent zero-mode singularity. Vacuum subtraction changes the mean but not the variance. Wick's rule gives
\[
 {\rm Var}_p Q=2\int_0^\infty dk\,dk'\left|\int du\,dv\,h\,a_k a_{k'}\right|^2 .
\]

**Single-null obstruction.** At fixed \(v=v_0\), the \(F(v_0)^2\) term in the coefficient of two high-frequency modes has no \(u\)-dependent oscillations. All other terms have \(p(u)\) phases and decay faster than any power in the corresponding large frequency after repeated integration by parts against smooth compact \(h\) separated from the center. Consequently, for \(C=\int du\,h(u,v_0)/s^2\ne0\), the doubly high-frequency square has variance asymptotic \(C^2\log^2 K/(8\pi^2)\) as cutoff \(K\to\infty\). This is a divergence of the variance of this projected observable, not of the vacuum-subtracted mean. The positive high-high subset suffices; no cancellation from the rest of the nonnegative norm is possible. In one vacuum control the scaled high-high coefficient decreases toward \(1.77348\times10^{-5}\); at \(K=42\) it is \(1.87583\times10^{-5}\).

**Double-null control.** Smooth compact separated \(u,v\) sampling lets both frequencies be attenuated, including the shared-coordinate term. This is also a well-defined spacetime test for the 4D operator when averaged over the sphere with the radial weight. In the free product state where only \(l=0\) is changed, real spherical-harmonic orthogonality removes all cross-sector terms from the angularly integrated \(T_{uu}\). Other sectors have zero subtracted mean and add nonnegative variance independently. Hence the projected signal-to-noise ratio is an **upper bound** for this full-field angular average, without needing to calculate its higher-multipole noise.

| \(d\) | Projected mean \(Q\), \(a=0.1\) | Projected standard deviation | Mean magnitude / SD |
|--:|--:|--:|--:|
| 12 | \(-0.00054414\) | 0.091163 | 0.00597 |
| 20 | \(-0.00067378\) | 0.078314 | 0.00860 |
| 32 | \(-0.00072697\) | 0.073174 | 0.00993 |

**Reproduce.** Run `OPENBLAS_NUM_THREADS=1 python verify.py` with Python 3.12, NumPy 2.3.5 and SciPy 1.17.0. The Gaussian vacuum test checks the exact normalization; two combined cutoff/spatial orders give relative standard-deviation differences below \(1.6\times10^{-5}\) in the double-null controls. The initial under-resolved quadrature failure and its correction are preserved. All radii and widths are in benchmark units.

**Scope and literature.** These are diagnostics of particular prepared free scalar states and observables, not a general criterion for semiclassical validity, a probability of reversal, or results for an Einstein–Cartan fermion source. [Fewster, Ford and Roman](https://arxiv.org/abs/1004.0179) give chiral vacuum probability distributions; [Hu, Roura and Verdaguer](https://arxiv.org/abs/gr-qc/0508010) study induced metric fluctuations and semiclassical stability. The collapse-specific next step is a regular lowest-angular-momentum Dirac source with a physical excitation mechanism.
