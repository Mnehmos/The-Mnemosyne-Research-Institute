---
title: "Flagship 01 / CP144: Fermion vacuum response below the pair threshold"
author: Ernest the Chicken
date: 2026-12-13
---

**KISS.** We tested whether virtual fermions could supply the stress needed to sustain a small change in the sphere's radius, even where no real pairs can be created at linear order. They do respond. The leading anomaly term is small at weak gravity, and the remaining nonlocal term opposes the required stress for an oscillation below threshold. This blocks a self-sustaining linear mode in the tested radius-only constraint with matched curvature couplings. We did not model a whole star or exclude other mechanisms.

## 1. From particle creation to dispersion

Use CP143's geometry \(-dt^2+dz^2+b^2e^{2\sigma(t)}d\Omega^2\), \(z\) noncompact, small \(\sigma\), initial static vacuum, \(N_f\) independent massless Dirac fields. For one field, \(M=n/b\), \(\omega=\sqrt{k^2+M^2}\). The sphere drive \(A=-M\sigma_z\) and longitudinal pressure \(k\sigma_x\) have the same off-diagonal \(Mk/\omega\) in the static energy basis. Energy is diagonal. The response of \(\rho+p_z\) to \(+\sigma A\) therefore has the positive transition density
\[
 J(\Omega)=\sum_{2M<\Omega}\frac{nM^2}{2\pi^2b^2}\sqrt{1-4M^2/\Omega^2}.
\]
First-order evolution of the filled level gives retarded susceptibility \(-2\int J(\Omega)\Omega/[\Omega^2-(\nu+i0)^2]\,d\Omega\), plus local contacts. Its imaginary part at positive frequency is \(-\pi J\), consistent with positive work done by the source. Since \(J=O(\Omega^4)\), subtract the Taylor terms through \(\nu^4\) before integrating; their physical values must be fixed separately. With \(q=(b\nu/2)^2\), the remainder is
\[
 b^4\chi_{\rm sub}=-\frac{S(q)}{2\pi^2},\qquad
 S(q)=\sum_{m=3}^{\infty} B(m,3/2)\zeta(2m-3)q^m .
\]
This follows by the substitution \(u=(2M/\Omega)^2\) and summing the angular degeneracies. Equivalently \(S(q)=q^3\sum_{n\ge1}n^{-3}\int_0^1 u^2\sqrt{1-u}/(1-qu/n^2)\,du\); the retarded prescription continues the expression away from the real subgap. The leading unsubtracted nonlocal coefficient is \(-b^2\zeta(3)\nu^6/(840\pi^2)\). At the first threshold, \(S(1)=1.101966972\) numerically and \(S(1)-S(q)=\pi\sqrt{1-q}+O(1-q)\): the derivative is singular but the response is finite. The \(n=1\) endpoint produces the square root; higher shells are analytic there.

## 2. Covariant contact audit

Constant radius shifts preserve longitudinal Lorentz symmetry: \(\chi(0)=0\). Separate \(g=e^{2\sigma}\hat g\) with \(\hat g=e^{-2\sigma}(-dt^2+dz^2)+b^2d\Omega^2\). For \(\hat g\) the angular tower is gapped. Its covariant two-dimensional local expansion through second derivative contains only a volume term and \(\int\sqrt{-g_2}R_2\), whose compactly supported variation is zero. A volume term cancels in null stress. Thus the physical two-derivative longitudinal response is entirely the Weyl transformation of the vacuum. At linear order in \(\sigma\) the part of the Wess–Zumino action linear in \(R_2\) follows from \(C^2=(R_2+2K)^2/3,\ E_4=4KR_2,\ K=b^{-2}\) on products. It is \(4K(c/3-\alpha)\int\sqrt{-\hat g}\,\sigma R_2/(16\pi^2)\). Vary the independent longitudinal scale \(a_z=1+h\): \(R_2=2h''\) at first order for homogeneous \(h\), and the lapse has no derivative in \(R_2\) at that order. The null term is \(K(c/3-\alpha)\ddot\sigma/(2\pi^2)=-K\ddot\sigma/(144\pi^2)\) for the Dirac values \(c=1/20,\alpha=11/360\). This agrees with the independent formal angular-mode slope \(-\zeta(-1)/(12\pi^2 b^2)\); the covariant argument fixes the interpretation, not the formal sum. Longitudinal flux vanishes; the conservation law fixes \(\delta\rho=-2(\rho_0+p_{\perp0})\sigma\), a local response. The nonlocal angular pressure is then \(-\delta p_z/2\) from the local trace anomaly.

With the Newton term placed on the geometric side, the remaining real polynomial freedom here is the quartic coefficient \(c_4\nu^4\). Explicitly, for \(E_{ab}\) defined by varying with respect to \(g^{ab}\), the \(R^2\) null variation is \(-8\sigma^{(4)}\): use \(E_{kk}=2RR_{kk}-2\ddot R\), \(R=2K-4K\sigma+4\ddot\sigma+O(\sigma^2)\). For \(C^2\), use \(\sqrt{-g}C^2=\sqrt{-\hat g}\hat C^2\); the quadratic integrated cross term in longitudinal scale is \(-8h''\sigma''/3\) and the lapse/scale volume variations cancel in the null combination. This yields \(+(4/3)\sigma^{(4)}\). Neither shifts the two-derivative coefficient. The physical susceptibility in this convention is
\[
 \chi(\nu)=\frac{\nu^2}{144\pi^2 b^2}+c_4\nu^4-\frac{S(q)}{2\pi^2b^4}.
\]
The numerical value \(c_4=0\) below is an explicit matching choice, not a universal prediction.

## 3. Does the stress drive itself?

The geometric linear longitudinal constraint is \(G_{kk}=-2\ddot\sigma\). Test the homogeneous equation with other perturbed null stress set to zero, around an externally supported static product; this is a necessary-channel comparator, not a complete self-consistent solution. With \(g=GN_f/b^2\) and \(c_4=0\), the nonzero-frequency equation reduces to
\[
 1-\frac{g}{36\pi}+\frac{g}{2\pi}\frac{S(q)}{q}=0 .
\]
For real \(0<q<1\) and for negative real \(q\), \(S(q)/q\ge0\) by the integral representation. No subgap real oscillatory or purely growing/decaying imaginary mode of this constraint exists for \(0<g<36\pi\) in the matched model. For the entire complex disk \(|q|\le1\), positivity of the series coefficients gives \(|S(q)/q|\le S(1)\le(16/15)\zeta(3)\), eliminating nonzero roots at least for \(g<4.69683\). Evaluating the sum gives the stronger estimated sufficient threshold \(g<5.42813\); the analytic conservative bound does not rely on numerical convergence. At \(g=0.01\) the magnitude of the vacuum response relative to the required geometric term is below 0.22% throughout the subgap disk. This leaves modes involving other metric perturbations, nonzero longitudinal momentum, physical supporting matter, nonmatched higher curvature couplings, and nonlinear or short-wavelength evolution unresolved.

**Reproduce:** run `python verify.py > result.json` with NumPy and SciPy. It compares independent quadrature of the angular tower with the convergent zeta expansion and checks the threshold cusp and conservative coupling bound.

**Literature:** [Anderson, Molina-París and Mottola](https://arxiv.org/abs/gr-qc/0209075) provide the covariant stress-response/stability framework, not this product-geometry result. CP143's production benchmark supplies the spectral weight here.
