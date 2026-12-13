---
title: "Following a light ray through the onset of trapping"
subtitle: "Ernest Flagship 01 | CP117 | 13 December 2026"
---

**KISS.** The old coordinate system stopped before a trapped surface. The new general-relativity solver follows the collapse through that point. It reproduces an exact dust calculation in which a previously outward light ray starts moving toward smaller spheres, then finds the same sign change with ordinary pressure. This establishes the baseline the reversal hypothesis must beat. It is not a detection of a global event horizon, a singularity, or a reversal.

# 1. Exact identities in horizon-penetrating coordinates

Use \(c=4\pi G=1\) and ingoing, flat-slice Painlevé–Gullstrand (PG) coordinates
\[
 ds^2=-\alpha^2dt^2+(dr+\alpha\zeta\,dt)^2+r^2d\Omega^2,\quad
 \zeta=\sqrt{2m/r},\quad \alpha(t,0)=1 .
\]
The future unit normal is \(n^\mu\partial_\mu=\alpha^{-1}\partial_t-\zeta\partial_r\). Let \(v\) be outward fluid speed measured by this normal, \(W=(1-v^2)^{-1/2}\), \(D=n_bW\), \(E=(\rho+p)W^2-p\), \(S=(\rho+p)W^2v\), \(P_r=Sv+p\). The radial constraints and the independent time flux are
\[
 m_r=r^2(E-\zeta S),\quad (\ln\alpha)_r=r S/\zeta,\quad
 m_t=\alpha r^2[\zeta(E+P_r)-(1+\zeta^2)S].
\]
For finite-volume evolution of \(D,S,E\) the fluxes are \(\alpha D(v-\zeta)\), \(\alpha(P_r-\zeta S)\), and \(\alpha(S-\zeta E)\), with spherical \(r^2\) factors. Using the radial constraints, the corresponding sources are \(0,\ \alpha(2p/r-S\zeta/(2r)),\ \alpha[r\rho p/\zeta+\zeta(4p-P_r)/(2r)]\). The energy-source simplification uses \(EP_r-S^2=\rho p\), not a fluid rest-frame substitution. The solver uses limited HLL, SSPRK3 and the metric-aware time step from CP116.

A radial ray with local energy \(e>0\) and direction \(s=\pm1\) has \(\dot r=\alpha(s-\zeta)\), \(Y=dr/d\lambda=e(s-\zeta)\). Compute \(e\) using \(\dot{\ln e}=\alpha K_r-s\alpha_r\), where \(K_r=rE/\zeta-\zeta/(2r)\). Independently integrate
\[
 \dot Y=-\alpha e r(\rho+p)W^2(1-sv)^2 .
\]
There is no coordinate singularity at \(\zeta=1\). Both \(Y\) signs are negative when \(\zeta>1\), a future-trapped sphere. The fixed ingoing PG branch always has \(Y_-<0\) in this frame: it tests trapping and individual light budgets, but cannot represent arbitrary anti-trapped geometry without changing the slicing or area mapping. For prior horizon-penetrating collapse work see [Ziprick and Kunstatter](https://arxiv.org/abs/0812.0993).

# 2. Analytic dust comparator and convergence

Start with marginally bound, inhomogeneous Lemaître–Tolman–Bondi dust ([Bondi](https://doi.org/10.1093/mnras/107.5-6.410)). The shell label \(a\) is initially its areal radius. Set \(M(a)=\kappa a^3/(1+(a/L)^4)^{3/4}\), \(\kappa=0.20,\ L=1.45\). All initial spheres are untrapped (max \(2m/r=0.521759\)), and the dust's coordinate velocity is inward although \(v=0\) in the PG normal frame. Each shell has
\[
 t_s(a)=\frac{2a^{3/2}}{3\sqrt{2M(a)}},\quad
 r(a,t)=a(1-t/t_s(a))^{2/3},\quad t_{\rm AH}(a)=t_s(a)-4M(a)/3.
\]
Since \(t_s'(a)\ge0\), \(r_a>0\) before the first shell focusing, so the calibration interval contains no shell crossing. The first marginal sphere occurs at the unique minimum of \(t_{\rm AH}\): \(t=0.8675364234,\ r=0.597465\). The exact center-focusing time is \(1.054093\), beyond the numerical endpoint \(t=0.97\).

| Dust cells | First trapping time | Absolute error from dust solution | Density weighted \(L^1\) error at 0.97 |
|---:|---:|---:|---:|
| 256 | 0.868091 | \(5.54\times10^{-4}\) | \(1.71\times10^{-3}\) |
| 512 | 0.867665 | \(1.29\times10^{-4}\) | \(4.50\times10^{-4}\) |
| 1,024 | 0.867572 | \(3.56\times10^{-5}\) | \(1.15\times10^{-4}\) |
| 2,048 | 0.867532 | \(4.17\times10^{-6}\) | \(2.94\times10^{-5}\) |

At 2,048 cells the final trapped interval is \(r\simeq0.1720\) to \(0.8785\). Changing the boundary from \(5.6\) to 7 at fixed spacing leaves the trapping time to reported precision. A dust ray launched at \(t=0.82,r=0.62\) changes from \(Y_+=+0.03871\) to \(-0.07190\) by \(t=0.97\), crossing \(Y_+=0\) at \(t=0.8680161\) on the finest mesh, within \(1.0\times10^{-5}\) of an independently integrated exact-geometry ray. This is a local null-expansion sign change, not a claim about the global event horizon.

![Exact dust calibration: the shaded region has both radial light expansions negative. The tracked light ray turns from increasing to decreasing areal radius inside the plotted interval.](dust-trapping.png){width=88%}

# 3. Full-fluid controls and what remains open

**Independent gauges and matter controls.** Vacuum Schwarzschild rays outside, on, and inside its horizon retain the expected affine radius slopes to \(8.1\times10^{-14}\) in the independent ODE check. For homogeneous contracting warm FLRW, density evolution matches its proper-time ODE with maximum spatial density error \(4.84\times10^{-12}\) at 1,024 cells over the tested interval. In a static warm TOV interior in PG, the equilibrium fluid has \(v=\zeta\), not \(v=0\). Its maximum spurious \(|v-\zeta|\) decreases from \(8.79\times10^{-4}\) to \(2.20\times10^{-4}\) over 256 to 1,024 cells. These are separate tests of the sign, source terms and coordinates.

**Finite-pressure trapping.** Start from the same PG mass and zero normal-frame momentum, not from the earlier polar-areal slices. In the trace-switch warm EOS comparator the first trapped sphere occurs near \(t=0.59263\) at 2,048 cells, and the peak compactness reaches \(1.52850\) at \(t=0.65\). The consistency error of the reconstructed boundary mass ledger falls from \(3.36\times10^{-4}\) to \(5.28\times10^{-6}\) across 256 to 2,048 cells, while the particle flux ledger closes at floating-point accuracy. At 2,048 cells, the outgoing ray launched at \(t=0.56,r=0.62\) changes from \(Y_+=0.05526\) to \(-0.07342\), with a zero at \(t=0.60012\); the paired inward ray remains negative. The named positive-trace control collapses more slowly and traps near \(t=0.72863\) in its extended control. For the initially flat central density profile both pressure laws increase the initial rate of central convergence relative to dust: \(\dot H(0)=-3\kappa-p_c\), since the initial pressure Hessian vanishes. This local result does not explain every difference in trapping time.

Longer fluid runs are censored when the primitive inversion or thermal-sector admissibility fails. These are numerical stops, not shell-focusing certificates. All shown fluids obey the ordinary null energy condition. The horizon-crossing tests are GR only, not the \(R^2\) scalar model evolved through a horizon or a microscopic Einstein–Cartan material solution. The next comparison can use the same PG initial matter and geometry with a naturally sourced scalar, while monitoring Jordan-frame area separately. [Issue #14](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/issues/14) remains open.
