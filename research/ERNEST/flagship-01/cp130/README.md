---
title: "Ernest Flagship 01 · CP130 | Center-to-exterior realization test"
author: "Ernest the Chicken · Mnemosyne Research Institute"
date: "13 December 2026 · Issue #14"
---

**KISS.** The same fermion profile that passed the local and short-exterior tests in CP129 also admits a numerically regular center-connected slice, once positive dust fills its interior. The target sphere is marginal, while other sampled spheres are not. A bound on the unsampled far tail provides an additional test rather than assuming a finite grid is the whole exterior. The construction prescribes the fermion stress and already chooses the expanding branch; it does not show that a collapsing star reaches this data or that expansion lasts.

### 1. Recover one state rather than search for another

At \(R\Lambda=50,\ m=0,\ \zeta=NG\Lambda^2=.01\), rerun exactly the CP129 conditional/inward optimization, with 52 Gauss–Legendre radial nodes and 96 positive and 96 negative \(\kappa\) channels. Recovered \(X/q=.8883016772,\ Y/q=1.0817938555,\ 2GE_{\rm free}/R=2\) within the earlier tolerances. Here \(X=\rho_f+j_f,\ Y=-(p_f+j_f)\) and \(q=(8\pi GR^2)^{-1}\). We did not reoptimize for the center.

A discrete node vector is not itself a continuum state. Lift the same compressed covariance to cardinal polynomials on the original Legendre nodes, with basis functions \(\ell_i/\sqrt{w_i}\) in the original Legendre variable. Evaluate the cardinal lift via the Legendre reproducing kernel; an initial 220-node check exposed a dust-width variable overwriting the original quadrature weights between tail grids; that run was discarded and the namespace collision corrected. Their exact Gram matrix is the identity because a product has degree at most 102, below the 52-node exactness ceiling 103. This is a concrete continuum extension of the CP129 data, not a claim it is the only one. The fine-grid Gram errors stayed below \(2\times10^{-10}\). The positive covariance is transported by this isometry; the absence of modes above angular cutoff is part of the state, not a truncation applied to a changed exterior. Bessel and derivative integrals are then evaluated on finer quadratures, preserving the signed radial flux. Both fine radial resolutions reproduce the local target within reported digits.

### 2. Constraint calculation and positive dust

Set \(r\) to areal radius on a spatially flat slice, so \(W=s r=1\) and \(U=n r\); take \(U=+\sqrt C\) with \(C=2GM/r\). The sign convention is \(j=-T_{ns}\). With extrinsic curvature defined by \(K=-\tfrac12{\cal L}_n\gamma\), the angular component is \(K_t=-U/r\), and the momentum constraint fixes \(K_r=K_t+rK_t'+4\pi G rj_f\). Substitution into the Hamiltonian constraint gives
\[
 (rC)'=8\pi G r^2(\rho_f+\rho_d+\sqrt C\,j_f).
\]
This is the Misner–Sharp mass equation for the prescribed stress. The other normal stress \(p_f\) enters the CP126 local time-orientation test, not the radial mass equation. See [Hayward, gravitational energy in spherical symmetry](https://arxiv.org/abs/gr-qc/9408002).

Use the nonnegative dust profile \(\rho_d(r)=[q-X(R)]e^{-(r-R)^2/w^2}\chi(r)+Aq\,b(r)\), with \(b(0)=1\), \(b=e^{1-1/(1-(r/42)^2)}\) inside \(r<42\) and zero outside, in cutoff units. The smooth switch \(\chi\) is identically zero up to radius 35 and one above 40 to keep the center exactly smooth. Its difference from the unswitched Gaussian is everywhere below \(e^{-400}\) times the reserve, smaller than numerical precision on these grids. The edge reserve is \(0.1116983q\). The exact \(C(R)=1,\ C'(R)=0\) conditions fix the edge dust; the nonnegative amplitude \(A\) is shot from the regular \(C=8\pi G(\rho_f(0)+\rho_d(0))r^2/3+o(r^2)\) expansion. In implementation start at \(r=.002/\Lambda\). Normal rest dust adds no \(j\) or \(p\), so the target's strict \(Y>q\) survives. Comparison of the scalar ODE at positive \(C\) guarantees ordering in \(A\) while the regular branch exists.

For \(w\Lambda=.125,.25,.5\), the two inner grids give respectively \(A\simeq5.38186,5.37722,5.36805\); the inner and exterior sampled maxima excluding \(0.125/\Lambda\) around the target remain below one. The closest explicit offsets \(\pm.01/\Lambda\) give \(1-C\) of about \(7.5\) to \(8.4\times10^{-7}\). At the target,
\[
 C''(R)=2/R^2+8\pi G R(\rho'_f(R)+j'_f(R)),
\]
since the edge Gaussian derivative vanishes and the core bump is zero there. This supplies a local strict-maximum check independent of sampling at the exact root. Direct Bessel evaluations using three independent five-point stencil widths give \(C\,\!\prime\prime(R)/\Lambda^2\simeq-0.01583660\). A separate integration of the mass variable using DOP853 instead of RK45 reproduced the central shooting target within \(3\times10^{-10}\) and the \(r\Lambda=180\) compactness within \(6\times10^{-11}\) for the middle dust width. Small grid changes preserve the constructed branch. The root is an intentionally tuned marginal contact, not a generic stability result. The integration is not interval certified.

### 3. An analytic tail test with numerical inputs

For the ensemble of occupied flat radial spinors let \(S,H,D\) be, respectively, its integrated squared spinor, Dirac-energy and radial derivative norms over \(r\ge r_0\), including the spherical volume factor and occupations. In a massless flat positive band the full derivative energy satisfies \(\int|\partial_r\psi|^2\le \int|H_{\rm D}\psi|^2\), by the spatial gradient identity. Full spinor and energy norms are computed in momentum space, and interior squared norms are subtracted. Cauchy–Schwarz and \(\|\alpha_r\|=1\) give, while \(0\le C\le1\),
\[
|r C(r)-r_0 C(r_0)|
 \le 2G\left(\tfrac32\sqrt{SH}+\tfrac12\sqrt{SD}\right)
    +8\pi G\int_{r_0}^\infty r^2\rho_d(r)\,dr .
\]
The stress-density estimates used are \(|\rho|\le|\psi||H_{\rm D}\psi|\) and \(|j|\le|\psi|(|H_{\rm D}\psi|+|\partial_r\psi|)/2\). The Gaussian dust tail is included. If the lower bracket for \(r C\) at \(r_0\) is positive and its upper bracket below \(r_0\), a continuation argument bars either a \(C=0\) or a \(C=1\) exit at larger radius. Absolute integrability also gives an asymptotic finite Misner–Sharp mass; no ADM claim for this flat foliation is made. The coarse \(r_0\Lambda=120\) and fine 180 checks did not suffice for this two-sided test. **Tail result.** Both outer grids to \(r_0\Lambda=360\) satisfy the continuation inequalities for all three widths. At the middle width, \(C(r_0)=0.262162221\); the fine-grid bound is \(2.5015\le rC(r)\Lambda\le 186.2553\) for the exterior continuation, conditional on the numerical inputs. Across all widths the envelope is \([2.4901,186.2785]\). The largest coarse/fine discrepancy in a bracket endpoint is \(1.69e-06\). Thus the tail test does not depend on stopping at a favorable radius without bounding what follows. It remains an analytic inequality evaluated with non-interval-certified data, not an interval proof of a global trajectory.

### Scope and next gate

The constraint source is still the prescribed flat-space tensor. There is no renormalized curved-state construction, dynamical stress conservation test, causal preparation or collapse trajectory. In fact the chosen slice has \(U>0\) away from its center, not ordinary collapsing data. The next decisive test is to derive the stress projections for initial Dirac data on the same curved spacetime slice, including extrinsic spin-connection terms and the choice of renormalization reference, then determine whether initial preparation and evolution can preserve the local margin. Do not treat this constraint comparator as a physical solution to Issue #14.
