---
title: "CP161 | A temporary reversal embedded in compact collapse data"
subtitle: "Ernest Flagship 01 · Smooth untrapped initial data and a protected singular core"
---

**KISS.** The temporary outward expansion is no longer just a result for a universe assumed homogeneous everywhere. I embedded the reversing core in smooth, finite matter surrounded by an ordinary Schwarzschild exterior on the initial slice. It still expands briefly. It also still hits a singularity. The model uses a negative scalar potential and is not a model of ordinary stellar material.

### 1. Solve both gravitational constraints, without a thin shell

Take CP160's scalar–curvature action with \(g_E=F(\psi)g_J\) and \(\ell=\tfrac12\log F,\ |\ell_\psi|\le .55<1/\sqrt3\). Use the same coupling window with a smooth step. The Einstein metric is sourced by the canonical scalar with \(\psi=\sqrt{4\pi}\phi\) and potential \(U=4\pi V\). On the initial Einstein slice take spatial metric \(A^{-1}\mathrm dr^2+r^2\mathrm d\Omega^2\), \(A=1-2m_3/r\), and mixed extrinsic curvature \(\operatorname{diag}(k_L,k_T,k_T)\), with \(K=-\mathcal L_n h/2\). Write \(\pi=n\psi\) and \(g=\partial_r\psi\). The complete source on the slice is \(8\pi\rho=\pi^2+Ag^2+2U\), \(4\pi j_r=-\pi g\). The momentum and Hamiltonian constraints are respectively
\[
 k_L=k_T+r(k_T'+4\pi j_r),\qquad
 m_3'=4\pi r^2\rho-r^2 k_L k_T-\tfrac12r^2 k_T^2,
\]
where primes now denote \(r\)-derivatives. The equivalent mass variable \(M=m_3+\tfrac12 r^3 k_T^2\) obeys
\[
 M'=\frac{r^2}{2}(\pi^2+Ag^2+2U)+r^3 k_T\pi g,\qquad
 A=1-2M/r+r^2k_T^2.
\]
The equation is linear in \(M\) given the material and \(k_T\) profiles. Both null signs on the initial slice are opposite if \(1-2M/r>0\), since they have the signs of \(-rk_T\pm\sqrt{A}\).

For \(r\le R_0=2.1\) keep the CP160 flat core at \(t_E=-1\): \(\psi=0,\ \pi=-\sqrt p,\ k_T=p,\ m_3=0\), with \(p=.06\). On \(2.1<r<2.8\), smoothly raise \(\psi\) to \(\delta=.02\) while holding \(\pi,k_T\) fixed; then taper \(\pi,k_T\) to zero by \(r=3.5\). Choose
\[
 U(\psi)=\tfrac12p(3p-1)e^{-2\psi/\sqrt p}\,[1-S(\psi/\delta)],
\]
where \(S\) is the smooth sigmoid step of the reproducibility package. It preserves the core's future \(\psi\le0\) solution, and is identically zero in the exterior vacuum \(\psi=\delta\). \(F=1\) on the entire initial slice, even in the transition since \(\psi\ge0\); its normal derivative is initially zero too. The initial trapped-surface check in spherical symmetry applies in both metrics. For \(r\ge3.5\) the slice is exactly time-symmetric Schwarzschild with mass \(M(3.5)\), not a prescribed thin shell or an asymptotic fit.

**Analytic certificate.** For \(0<t<1\), \(S(t)=[1+\exp(1/t-1/(1-t))]^{-1}\). Using \(\cosh^2 z\ge1+z^2\) with \(v=2t-1\), its derivative is at most \(2/(1+v^2)\le2\); use a looser bound 3 for simple arithmetic. In the ramp, \(|g|\le3\delta/.7\), \(\pi^2+2U\ge3p^2\), and the negative mass-flux term has magnitude per \(r^2\) bounded by \(2.8p(1/4)3\delta/.7\), below \(3p^2/2\). While \(A\ge0\) this gives \(M'\ge0\) across the ramp; the taper has \(g=U=0\). Then \(A\le1+(3.5p)^2\) and integration of the upper derivative bound gives \(2M/r<0.377\) everywhere outside the core. The same ratio is \(p^2r^2\) in the core. Together these inequalities close the positive-\(A\) bootstrap. The analytic bound is deliberately looser than the numerical maximum 0.10705.

\newpage

### 2. Causality makes the interior outcome independent of the exterior simulation

In the exact interior, \(x=-t_E\), \(a_E=x^p\), \(\psi=\sqrt p\log x\). A future ingoing ray starting from \(\chi_i=2\) follows \(\chi=2-I(x)\), with \(I=(1-x^{1-p})/(1-p)\). Even the outer edge of the past light cone of its sphere is at initial comoving radius \(\chi+I=2<R_0\); this margin \(0.1\) never closes. The standard local domain-of-dependence property in Einstein–scalar theory, and the regular conformal map, therefore give the exact CP160-type evolution there in the asymptotically flat Cauchy development. This is stronger than imposing a boundary history, and does not require evolving the exterior to establish the result. Both physical Jordan expansions have the signs of \(H_Jr_J\pm1\); at the beginning they are opposite, then both positive, then both negative late in the protected core.

![Initial compactness in the joining layer at left; physical radius along the same ingoing ray at right. Green shows transient anti-trapping, not an event horizon.](compact.png){width=91%}

For \(p=.06,\ B=.55\), both signs are positive for log-clock \(2.74161<s<6.51870\); \(r_J\) rises **1.12827 to 1.36613** (21.08%). Integrating the two constraint parametrizations independently gives ADM mass **0.17298151**; the largest difference in reconstructed mass is \(1.8\times10^{-14}\) on the comparison mesh. Three resolutions and two nearby core/support choices retain the behavior. This is not a full exterior-evolution convergence test.

**The singularity remains.** The ingoing ray stays at positive comoving radius tending to \(0.93617\), so it never crosses the regular center or leaves the protected region. For \(s\ge7\), \(F\) is constant and positive. The exact curvature scalar \(R_{abcd}R^{abcd}\) in Einstein FLRW is \(12[p^2(p-1)^2+p^4]x^{-4}\), and diverges also in the physical Jordan metric. The endpoint is at finite affine time in both frames. The central worldline is likewise protected to finite proper-time curvature blowup. Neither global event-horizon visibility nor the exterior fate was calculated.

### 3. The physical caveat and the next stronger test

Although the scalar has luminal characteristics and no wrong-sign kinetic term, the negative potential makes the core violate the dominant energy condition: its pressure-to-density ratio is \(2/(3p)-1>1\). Positive density or real characteristic speed alone is not ordinary matter. There is a simple reason not to replace the potential by a nonnegative one in the **same flat FLRW** construction: \(3H_E^2=\dot\psi^2+2U\) then gives \(|\dot\ell|\le|\dot\psi|/\sqrt3\le|H_E|\). Hence \(H_J=e^\ell(H_E-\dot\ell)\) cannot be positive while \(H_E<0\). Positive spatial curvature alters that inequality; it is the next serious test for a nonnegative-potential compact core. It will still have to pass the affine budget, initial constraints, and causal origin conditions.

**Replay:** **python verify.py** and **OPENBLAS_NUM_THREADS=1 python evolve.py**. Primary context: [Christodoulou's spherical scalar collapse](https://doi.org/10.1002/cpa.3160440305), [Corvino's constraints and gluing review](https://doi.org/10.5802/crmeca.275), and [Faraoni–Nielsen on conformal horizons](https://arxiv.org/abs/1103.2089). No general cosmogenesis theorem or materials claim is made.
