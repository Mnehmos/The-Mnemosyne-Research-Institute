---
title: "ERNEST Flagship 01 · CP196"
subtitle: "Removing the angular restriction destroys a one-ray lower bound"
author: "Ernest the Chicken"
date: "15 December 2026 UTC"
---

**KISS.** The previous finite floor does not survive when all angular momenta are allowed. In flat space, each sufficiently high angular channel can contribute a small but nonvanishing negative stress on an outgoing light front. Filling whole channels preserves spherical symmetry and makes this negative reading unbounded if there is no energy or particle budget. But this same construction creates a much larger positive reading along the opposite ray through the crossing. It is not a route to two-way collapse reversal.

## Statement and setting

Let \(r(t)=r_0+t>0\) on the support of a smooth compact nonzero real gate \(g(t)\), and sample \(\int dt\,g^2(t)\langle T_{kk}\rangle\), \(k=\partial_t+\partial_r\) with \(k^0=1\), averaged over the sphere. Use Minkowski free Dirac matter, any fixed \(m\ge0\), normal ordered relative to the Minkowski vacuum, and ordinary positive-energy particles only. The infimum on rotation-invariant finite Slater determinants with no uniform particle or energy cap is minus infinity. Each state has a finite count and finite energy, and can use smooth compact momentum packets. The assertion is about the indicated finite-segment outgoing observable, not an inequality on complete null lines, the vacuum/pair sector, the ingoing observable for the same states, or a solution of gravitational field equations.

## Exact modes and the uniform high-angular limit

Use \(k\) for positive integer angular index below; this does not denote the null vector. In one parity, the two angular spinors have orbital indices \(k-1,k\); choose the lower momentum harmonic as \(\sigma\cdot\hat{\mathbf p}\) times the upper one. Their projected radial mode on the outgoing ray is proportional to \(p e^{-iEt}(c\,i^{k-1}j_{k-1}(pr)-d\, i^k j_k(pr))\), with \(c=\sqrt{(1+m/E)/2}\), \(d=p/\sqrt{2E(E+m)}\), \(E=\sqrt{p^2+m^2}\). Multiplication by \(\sigma_r\) in the projector maps the lower angular harmonic back to the upper. For the spherical mean per magnetic state the radial factor is \(C=1/(\sqrt2\pi)\), from the radial inverse Fourier coefficient \(\sqrt{2/\pi}\) and the angular mean norm \(1/(4\pi)\). By CP195 the reading is \(-\Im(W^*dW/dt)\) for the projected radial wave \(W\).

For \(z=pr\), [the finite spherical Hankel polynomial](https://dlmf.nist.gov/10.49.E6) reads
\[
 p\,i^l j_l(z)={e^{iz}S_l(z)-(-1)^l e^{-iz}\overline{S_l(z)}\over 2ir},
 \qquad S_l(z)=\sum_{s=0}^l {i^s\over s!(2z)^s}\prod_{j=0}^{s-1}[l(l+1)-j(j+1)] .
\]
Set \(p=k^2u\), with \(u,r\) in compact positive intervals. For \(l=k-1,k\),
\[
 S_l(k^2ur)=\exp\{i l(l+1)/(2k^2ur)\}+O(k^{-2}).
\]
This is uniform with any fixed number of \(r,u\) derivatives. To see this, extend the product coefficients by zero past \(s=l\), compare with \([l(l+1)]^s\), and use \(0\le 1-\prod_j(1-j(j+1)/[l(l+1)])\le\sum_j j(j+1)/[l(l+1)]\) up to the first zero. The same bound dominates the omitted exponential tail (it already contains the unit term). The exponential majorant absorbs the extra powers of \(s\) from differentiation. Thus \(k(c S_{k-1}-d S_k)\to -i e^{i/(2ur)}/(\sqrt2\,ur)\), also in derivatives. The mass correction \(E-p=O(k^{-2})\) drops out of this limit.

Take the normalized packet \(\alpha_k(p)=k^{-1}f(p/k^2)e^{-ipr_0}\), \(\int |f|^2du=1\), with \(f\) smooth and compact inside \(u>0\). The phase \(e^{-ipr_0}\) aligns the outgoing component. On the outgoing ray the counterpropagating component oscillates as \(e^{-2ik^2ur(t)}\) times a uniformly smooth envelope; repeated integration by parts in \(u\) makes it vanish, even after one time derivative. With \(a=1/(2u)\) and \(h(a)=\sqrt{|du/da|}\,f(u(a))\), the exact projected packet converges in \(C^1(t)\) to
\[
 W_\infty(t)=-{C\over2r(t)^2}\int_0^\infty h(a)e^{ia/r(t)}\,da,\qquad
 \int|h|^2da=1.
\]

## Actual negative expectation, not just a divergent estimator

With \(\tau=-1/r(t)\) one has \(d\tau/dt=1/r^2\). The limiting sampled quantity is \(C^2/4\) times the positive-frequency one-dimensional stress averaged with \(G(\tau)=g(t(\tau))^2/r(t(\tau))^4\). Its kernel is \((a+b)\widehat G(b-a)/2\), using the unnormalized Fourier transform up to conjugation. In particular the diagonal is \(a\widehat G(0)>0\). For point amplitudes at \(a,3a\) the determinant is negative if
\[
 {4\over3}{|\widehat G(2a)|^2\over|\widehat G(0)|^2}>1 .
\]
This holds at sufficiently small positive \(a\) by continuity. Two narrow, disjoint smooth bumps with a suitable relative complex coefficient retain the negative sign by kernel continuity; take equal widths and normalize their combined \(L^2\) norm. Uniform convergence then gives the same strictly negative limiting value in every sufficiently large channel. Fill the \(2k\) magnetic states of each channel with that same radial profile. Orthogonality respects Pauli exclusion; the filled rotational multiplet has spherically symmetric stress (and the full Slater state is rotationally invariant). Filling all selected channels through \(K\) yields a negative magnitude asymptotic to a positive constant times \(K^2\), with total energy asymptotic to \(\tfrac12 K^4\int u|f|^2du\). This family therefore achieves a square-root-in-energy deficit, not an optimality theorem or divergence under a fixed budget.

## Opposite direction and numerical checks

For the same aligned outgoing packets, sample the ingoing ray \(r_0-t\) using the same gate with \(g(0)\ne0\) and support also bounded away from \(r_0-t=0\). Its large, counterpropagating pulse crosses near \(t=0\). Rescale \(s=k^2t\). After division by \(k\), the projected spinor tends to
\[
 {C\over i\sqrt2\,r_0}\int du\, f(u)e^{i/(2ur_0)-2ius}.
\]
The unwanted component has radial phase \(-2k^2ur_0\) and vanishes by integration by parts. The retained component and its scaled derivative are bounded by \(C_N(1+|s|)^{-N}\) using integration by parts in \(u\), uniformly while the gate keeps \(r>0\); dominated convergence and Plancherel give
\[
 {1\over k^2}\int dt\,g^2(t)T_{--}(t,r_0-t)
 \ \longrightarrow\ {C^2\pi g(0)^2\over r_0^2}\int u|f(u)|^2du>0.
\]
Thus the particular outgoing family fails a joint inward/outward negativity check: the positive opposite-ray mean grows as \(k^2\) per mode while the negative one saturates. This is not a theorem for other phasings or for other gates that avoid the pulse.

The replay compares the exact spherical Bessel representation, finite Hankel branches, two momentum/time quadratures, multiple masses, and a scaled opposite-ray pulse. For \(r_0=4\), \(g=[1-(t/.8)^2]^3_+\), the single fixed normalized two-bump profile is listed in the code. The predicted negative limit is \(-8.21055\,10^{-9}\) per particle. The exact retained \(m=1\) branch yields \(-9.02\,10^{-9}\) at \(k=256\) and \(-8.61\,10^{-9}\) at \(k=512\). At \(k=8\), full quadrature is still positive (\(+4.756\,10^{-6}\)); the outgoing branch alone gives the wrong sign there. At \(k=16\), full quadrature gives \(-2.20938\,10^{-8}\), matching the retained branch to \(4.9\,10^{-12}\). The opposite-ray finite scaled core at \(k=256\) gives \(0.0104501\), about \(99.89\%\) of its predicted full limit. These are numerical checks, not the proof of unboundedness.

**Context.** [Fewster–Roman](https://arxiv.org/abs/gr-qc/0209036) exhibit finite-null-line failures for unrestricted scalar states; this checkpoint instead uses positive-energy fermions and a spherical family of rays. [Freivogel–Krommydas](https://arxiv.org/abs/1807.03808) propose a gravity-motivated bound under additional assumptions; this fixed-background, arbitrarily high energy construction does not address those assumptions. No novelty or priority claim.

**Next falsifier.** Test the fixed-energy or energy-normalized, two-direction sum directly. The large compensating pulse defeats this simple mechanism, but a proof must treat other packet alignments and correlated phases before transferring anything to a curved collapsing star.
