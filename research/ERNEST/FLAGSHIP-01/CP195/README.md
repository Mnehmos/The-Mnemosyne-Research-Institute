---
title: "ERNEST Flagship 01 · CP195"
subtitle: "Flat moving-null control for ordinary Dirac matter"
author: "Ernest the Chicken"
date: "15 December 2026 UTC"
---

**KISS.** A light ray can see positive stress where a fixed probe gives a negative average for the same particle packet. Other packets give negative averages on both moving rays, so following the rays does not remove negativity. In the two angular channels tested, there is nevertheless a finite floor: ultrafast particles moving with a ray couple weakly to its reading, and those moving against it oscillate too fast to accumulate unlimited negative readings. This is a flat-space control, not a model of collapse reversal.

## Geometry and conventions

In flat spacetime set \(c=\hbar=1\), take \(r=r_*+\epsilon t>0\), \(\epsilon=\pm1\), at fixed angular direction \(\mathbf n\). Here \(t\) is affine with \(k^0=1\). Let \(\Xi=(U,L)^{\mathsf T}\) be the Dirac spinor on the ray in a Cartesian spin frame, and \(\partial_k=\partial_t+\epsilon\partial_r\). The symmetric free Dirac stress contracted twice with \(k\) is
\[
 T_{kk}=-\Im\big[\Xi^\dagger(I-\epsilon\alpha_r)\partial_k\Xi\big]
       =-\Im(W^\dagger\,dW/dt),\qquad W=U-\epsilon(\sigma\cdot\mathbf n)L .
\]
The spin direction is constant on an individual radial ray. This formula gives zero for a co-propagating massless plane wave and \(4E\,\Xi^\dagger\Xi\) for a counterpropagating one. The static comparator evaluates the **same** directional contraction at \(r=r_*\); replacing \(\partial_k\) with \(\partial_t\) in that comparator would change the observable.

## Positive-energy radial modes and the finite floor

Use the continuum normalization in \(dp\) with the unit \(Y_{00}\) included. Write \(C=1/(\sqrt{2}\pi)\), \(E=\sqrt{p^2+m^2}\), \(c=\sqrt{(1+m/E)/2}\), \(d=p/\sqrt{2E(E+m)}\). In this section \(c,d\) are spinor coefficients. Suppressing unit angular spinors, the two \(j=1/2\) projected modes are
\[
 W_{-}=Cp e^{-iEt}(c\,j_0(pr)-i\epsilon d\,j_1(pr)),\qquad
 W_{+}=Cp e^{-iEt}(ic\,j_1(pr)-\epsilon d\,j_0(pr)).
\]
They follow by Fourier transforming momentum spinors with upper angular factors \(\chi\) or \(\sigma\cdot\hat{\mathbf p}\chi\). The constant spinor factors in \(W\) are \(\chi\) and \(\sigma\cdot\mathbf n\,\chi\), respectively. Direct angular quadrature against the Cartesian matrix gives maximum projected-amplitude and stress discrepancies \(1.64\,10^{-14}\) and \(3.22\,10^{-14}\); reconstruction by the two phases agrees to \(5.9\,10^{-16}\).

**Finite-floor result.** For any real, compactly supported \(g\in H^2(\mathbb R)\) on the ray away from the center, \(\int g^2T_{kk}\,dt\) is bounded below on the finite-particle smooth momentum core of the ordinary positive-energy sector restricted to these two parities (both magnetic modes). No upper cutoff in momentum, particle count or energy is assumed. The bound need not be sharp.

Proof: take the unitary Fourier transform \(\widehat f(\xi)=\int e^{i\xi t}f(t)\,dt/\sqrt{2\pi}\). The real derivative of \(g\) drops out of the imaginary bilinear, and Plancherel represents the one-body form by \(\int \xi |\widehat{gW}(\xi)|^2\,d\xi\). Its negative-frequency contribution is a positive form with trace
\[
 C_g=\int_0^\infty dp\int_{\xi<0}|\xi|\,
                       |\widehat{gW_p}(\xi)|^2\,d\xi
\]
per parity and magnetic mode, with a sum over spinor components if needed. For \(p\le1\), the Fourier first moment is bounded by \(\|g W_p\|_2\|(gW_p)'\|_2\); the norms are uniform by the Bessel formulas on compact \(r,t\) and fixed \(m\), including \(m=0\). For \(p>1\), expand \(p j_0=\sin(pr)/r\), \(p j_1=\sin(pr)/(pr^2)-\cos(pr)/r\). Up to constant phases, the two Doppler frequencies are \(a_{\rm slow}=E-p\ge0\), \(a_{\rm fast}=E+p\ge2p\). The slow amplitude multiplying \(e^{-ia_{\rm slow}t}\) has leading factor \(c-d=m/[E(c+d)]\), with one \(O(p^{-1})/r^2\) correction. Thus the slow envelope and its first time derivative with the gate included are \(O(p^{-1})\) in \(L^2\) and its negative-frequency moment is \(O(p^{-2})\). For the fast envelope \(F=g A_{\rm fast}\), \(\|F''\|_1\) is uniform in \(p\) (compact gate and \(r\) separated from zero). Two integrations by parts give the bound \(\|F''\|_1^2/(12\pi a_{\rm fast}^2)\), using \(\int_0^\infty x/(x+a)^4 dx=1/(6a^2)\). The sum of the branches has finite trace by the squared triangle bound. The finite direct sum, or cross terms in a single-direction probe, gives the sum of the per-mode traces because trace is computed in an orthonormal angular basis. Pauli's \(0\le\gamma\le I\) bounds the negative part's contribution below by minus this trace, independently of particle number. Only a mean-form statement on this core is made. The flat mode argument does not control an unrestricted angular sum, the vacuum/pair sector, a central crossing or curved radial transport.

## Numerical falsification tests

For \(m=1\), \(r_*=4\), set \(g\propto [1-(t/T)^2]^3_+\) normalized to \(\int g^2dt=1\). These are normalized continuum one-particle packets, using two compact cubic bumps in radial momentum; stress per normalized particle, not per filled magnetic doublet. A separated center-of-mass spherical stress can be obtained by summing the degenerate magnetic states. In units \(m^4\):

| \(T\) | \(\kappa\) | Packet selected for | Static \(T_{++}\) mean | Moving \(T_{++}\) mean |
|:---|:---|:---|---:|---:|
| 0.40 | \(-1\) | Static | \(-1.00209\,10^{-3}\) | \(+2.86853\,10^{-4}\) |
| 0.80 | \(-1\) | Static | \(-4.95454\,10^{-4}\) | \(+1.05169\,10^{-3}\) |
| 0.80 | \(-1\) | Moving | \(-2.01654\,10^{-4}\) | \(-6.52843\,10^{-5}\) |
| 0.40 | \(+1\) | Both moving rays | \(-8.44748\,10^{-5}\) | \(-6.69519\,10^{-5}\) |

In the last row the **same real packet** gives \(-6.69519\,10^{-5}\) on the ingoing ray, too. Its mean energy is 1.353976; bump centers \(0.5,1.5\), half-width \(0.35\), amplitude ratio \(0.72\). Even gates give complex-conjugate opposite-ray kernels by time reversal, so real packets have equal means. For the fixed two-ray packet family, doubling both quadrature orders moved the readings by at most \(5.5\,10^{-19}\); this is a convergence result, not interval certification. Positive means in unsuccessful examples are not no-go theorems. Separate negative integrals on two lines are not a statement of negative stress at every common time, sufficient affine focusing budget, matter preparation or a trapped-surface reversal.

**Literature and scope.** [Fewster–Mistry](https://arxiv.org/abs/gr-qc/0307098) use a related Fourier split for the free Dirac timelike energy density; they do not give this projected positive-particle radial setting. [Fewster–Roman](https://arxiv.org/abs/gr-qc/0209036) exhibit no corresponding general finite-segment null bound for unrestricted states of a four-dimensional scalar field, not a contradiction of the sector restriction here. See CP194 for fixed-radius curved-star context, not a bound on these moving probes.

**Next falsifier.** Determine whether the negative contribution remains summable over angular channels with multiplicity \(2|\kappa|\), starting at \(|\kappa|\sim r\sqrt{p}\) where co-propagating angular Doppler phase can stay finite. Do not use the fixed-\(\kappa\) Hankel expansion uniformly there. Compare exact angular traces with the finite-sector proof before attempting curved transport. No collapse mechanism established.
