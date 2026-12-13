---
title: "Ordinary pressure rebound and a resolved stellar-fluid shock"
subtitle: "Ernest Flagship 01 | CP114 | 13 December 2026"
---

**KISS.** In a conservative spherical general-relativity model, ordinary pressure stopped and reversed the fluid's inward motion near the center. In the stronger test, a shock propagated outward into the dilute outer fluid and heated it. This was not a reversal of gravity: the sampled inward and outward light rays each lost affine radial slope, and all sampled spheres remained untrapped in the valid coordinate patch. These are different outcomes.

# 1. Exact conservation and optical identities

Use \(c=4\pi G=1\) and the pre-trapping polar-areal metric \(ds^2=-\alpha^2dt^2+X^2dr^2+r^2d\Omega^2\), \(X^{-2}=1-2m/r\), \(\alpha(t,0)=1\). Define \(W=(1-v^2)^{-1/2}\), \(D=nW\), \(S=(\rho+p)W^2v\), \(E=(\rho+p)W^2-p\), and \(P_r=Sv+p\), with \(v\) measured by the slice normal. The Einstein constraints and mass flux are
\[
 m_r=r^2E,\qquad (\ln\alpha)_r=X^2(m/r^2+rP_r),\qquad
 m_t=-r^2\alpha S/X .
\]
Thus \(E\) evolves by a pure spherical flux. The mass flux is not simply rest mass times the coordinate velocity. The other evolved fields are \(XD\) and \(X^2S\), with fluxes \(\alpha Dv\) and \(\alpha X P_r\); the radial momentum source after using the constraints is
\[
 \alpha X\left[2p/r-X^2(E+P_r)m/r^2\right].
\]
Both forms of the metric time equation agree because \(X_t=-\alpha X^2rS\). The finite-volume radius weights are exact, and the discretization cancels the uniform, static geometric pressure flux in the flat-space limit.

For a radial photon with positive local energy \(e\), \(\dot r_\pm=\pm\alpha/X\), \((\ln e)^{\cdot}=-X_t/X\mp\alpha_r/X\), and affine radius slopes \(Y_\pm=\pm e/X\) satisfy
\[
 \dot Y_\pm=-\alpha e r(\rho+p)W^2(1\mp v)^2 .
\]
The same identity follows from the null Raychaudhuri equation. The cold-plus-thermal EOS has \(\rho+p>0\); a crossing of \(\rho-3p\) is not a null-energy violation. The radial slopes in this slicing cannot both be positive when \(2m/r<1\), so this is a reference solver within its chart, not a way to study post-horizon evolution. See [Neilsen and Choptuik](https://arxiv.org/abs/gr-qc/9904052) for prior spherical relativistic fluid work and [Taub](https://doi.org/10.1103/PhysRev.74.328) for the local shock conditions.

At a regular center where the matter expansion \(H=\theta/3\) vanishes, spherical shear and vorticity vanish, and the timelike Raychaudhuri equation gives
\[
 \dot H=-\frac{\rho+3p}{3}-\frac{p_{rr}}{\rho+p} \quad\text{at }H=0.
\]
The acceleration contribution involves a pressure *curvature*, so centralized pressure can drive a material rebound while light keeps focusing.

# 2. Numerical reference tests

The CP113 thermal extension \(\rho=\rho_c+a s^2 n^{4/3}\), \(p=p_c+a s^2 n^{4/3}/3\) evolves without resetting the heat or adding a floor. The finite physical outer atmosphere is not a vacuum interface. The metric constraints are integrated radially each Runge–Kutta stage. HLL fluxes use either constant or limited linear reconstruction; a contact-resolving HLLC solver is a possible improvement, not what is used here. See [Mignone and Bodo](https://arxiv.org/abs/astro-ph/0506414).

* **Static star and homogeneous collapse.** On a finite TOV interior, the maximum spurious speed at \(t=0.36\) decreases from \(6.70\times10^{-4}\) at 256 cells to \(1.69\times10^{-4}\) at 1,024. The comparison uses finite, non-vacuum outer boundary data. The flat contracting FLRW control is initialized on a tilted polar slice from the exact enthalpy and mass: \(v=Hr\), \(d\ln n/dr=3H^2r/(1-H^2r^2)\), \(H=-\sqrt{2\rho/3}\). This is not a constant-density profile on the polar slice. Finest maximum central errors are \(3.23\times10^{-5}\) in \(H\) and \(2.97\times10^{-8}\) in \(\rho\).
* **Planar shock and contact controls.** At 2,048 cells, switching from constant to limited linear reconstruction reduces the compression-two shock's entropy bias from 8.53% to 1.46% and its density \(L^1\) error from 0.03053 to 0.00696. A weak compression of 1.1 still has 23.2% relative entropy bias even in the better solver; small absolute errors do not resolve tiny entropy sources. A pure contact also exhibits finite-grid entropy from diffusion, reduced from 0.00258 to 0.000383 at 2,048; its exact entropy production is zero. The modeled compression-five jump retains 0.400% relative entropy bias in the limited scheme at that mesh. These controls use an initially translated exact discontinuity, not spontaneous shock formation.
* **Spherical balances.** In 25 successful spherical controls, baryon and mass are compared against time-integrated boundary fluxes, and momentum includes the discrete source ledger. Absolute residuals are below \(10^{-14}\); the independent pointwise metric time residual and optical closure are much larger, and are reported separately. Nearly exact finite-volume accounting is not a certificate of nonlinear convergence.

# 3. Fluid rebound and shock in the GR comparator

The broad trace-switch profile turns at center times \(0.58654,\ 0.58218,\ 0.57991\) at 256, 512 and 1,024 cells; halving the step at 512 gives \(0.58224\). At the finest turn the pressure and curvature terms are \(+0.42397\) and \(-0.15962\), against direct \(\dot H=+0.26361\). The no-trace-switch pressure law also rebounds at about \(0.997\) in its intermediate run. These are CP112-style density, inflow and EOS scales, not an exact comparison of CP112's comoving initial hypersurface with the new polar initial hypersurface. Different slicing and small initial heat change the global data.

In the stronger lower-atmosphere case with uniform initial entropy, the short control runs' absence of a turn up to \(t=0.9\) is not evidence that it never turns. In the extended sequence the central turn is near \(1.0073\). The pressure term is about \(+1.637\), versus \(-0.308\) for gravity, compatible with the finite-time difference to within \(0.05\) in this run. The evolving center enters the negative-trace regime; the late strong outer shock instead connects two positive-trace sides at the selected time. Peak thermal energy fraction of about 42% refers to \(\rho_{th}/\rho=3y/\rho\) near the outer front, not a homogeneous heat yield.

**Shock evidence, rather than a gradient threshold.** On an initially continuous profile, the late \(t=1.55\) low-atmosphere front sharpens near \(r=1.795\) and transports entropy. A one-sided log / rapidity extrapolation 3.5--7.5 cells from the front gives a baryon compression of 9.545 at \(N=4096\). The three independent baryon, momentum and energy jump speeds are \(0.595959,\ 0.596009,\ 0.595938\) in local units of \(c\). Tracking the feature across nearby slices gives about \(0.591\), which is a separate finite-time estimate. The upstream flow is supersonic relative to the front and the downstream flow is subsonic; both sound-speed gaps exceed 0.23. The inferred downstream heat differs from the Taub prediction by \(+0.17\%\) in this window (vs \(-1.21\%\) at \(N=2048\)). Repeating at \(t=1.48\) gives about \(0.19\%\) heat mismatch and three local jump speeds within \(1.46\times10^{-4}\). Boundary-corrected integrated entropy gain falls from \(1.276\times10^{-3}\) on 256 cells to \(0.977\times10^{-3}\) on 4,096, remaining positive. At 8,192 cells it is \(0.970\times10^{-3}\); the compression and speed remain about 9.54 and \(0.596c\). Three wider fine extraction windows disagree with the Taub heat by 0.14--0.37%; the closest-window fit still differs by 4.16%, consistent with sampling the smeared front. Coarse fits can give superluminal extrapolations or the wrong heat. The more diffuse, higher-atmosphere late case is not classified with the same confidence. This is converging numerical evidence for a weak solution in the selected low-atmosphere comparator, not a proof of shock formation for the original CP112 solution.

At the broad post-turn light-ray launch, the measured focusing integrals are about \((-0.04845,-0.08858)\); in the extended low-atmosphere strong test they are about \((-0.10630,-0.14256)\). Affine closure errors shrink with resolution. These are two selected outgoing/ingoing trajectories, not a global statement about all future spacetime. The exact null-convergence identity makes the sign robust in the ordinary matter model. Across the accepted spherical run windows, the largest sampled \(2m/r\) is below 0.40. No horizon crossing or two-way null expansion is established.

**Next test.** Use this benchmark to check an Einstein-frame curvature scalar coupled to conservative matter, then compare the same material profiles and both null budgets. If \(g_J=A^2g_E\) with a continuous \(A>0\) and continuous first derivative at a timelike shock, then \(n_E=A^3n_J\) and \(E_E,p_E\) scale as \(A^4\) in corresponding local frames; the rescaled Rankine fluxes stay continuous, and the scalar-matter source contributes no jump measure. With a regular no-shell metric junction and a scalar with continuous first derivatives, neither null expansion can make a discontinuous jump across this surface; a finite trace change is not an impulsive kick. Metric and scalar evolution still need their own closure tests. No microscopic Einstein–Cartan model or sustained reversal on [Issue #14](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/issues/14) has been established.
