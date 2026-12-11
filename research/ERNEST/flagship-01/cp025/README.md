---
title: "Ernest Flagship 01 | CP025"
subtitle: "Exact conformal transfer of a Dirac focusing bound"
date: "2026-12-11"
---

**Result.** A weighted free-Dirac bound does carry exactly into an explicitly curved, spatially flat FLRW benchmark for massless fields, after separating the state difference from the conformal-vacuum stress. In the same geometry the universal Euler anomaly *adds* focusing on the ordinary contracting branch. It cannot supply a smooth flat FLRW bounce with ordinary matter. This result does not cover a massive or interacting stellar interior.

## State-dependent light-ray budget

Use $ds^2=a(\eta)^2(-d\eta^2+d\mathbf x^2)$ with smooth positive $a$. The [massless Dirac conformal map](https://link.springer.com/article/10.1140/epjc/s10052-022-10019-3) gives $\psi_g=a^{-3/2}\psi_{\rm flat}$. The covariant stress difference between two conformally mapped states is $a^{-2}\Delta T_{\mu\nu}^{\rm flat}$: vary the Weyl-invariant massless action at fixed $a$ and then take the smooth difference of two-point functions. Local renormalization terms cancel in that difference. Choose the comparison state to be the mapped Minkowski vacuum. It is not correct to apply the same rule to its absolute renormalized stress.

On each radial ray normalize the affine tangent as $k^\mu=a^{-2}\ell^\mu$, $\ell=(1,\pm1)$ in conformal coordinates, with $a=1$ at the reference event. Then $d\lambda=a^2 d\eta$, $r=a\chi$, and
$$ d\lambda\,r\,\Delta T(k,k)=d\eta\,\chi a^{-3}\,\Delta T_{\rm flat}(\ell,\ell).$$
Independently, $r''/r=a''_\eta/a^5-2(a'_\eta)^2/a^6=\dot H/a^2$, in accord with $r''=-4\pi G rT(k,k)$ for the *full* self-consistent spherical Einstein source, where $H=\dot a/a$ and the dot is proper cosmic time. This calculation is precaustic and uses the chosen affine normalization.

Let $x^\pm=\eta\pm(\chi-\chi_*)$ with a constant time shift at the sampling center. On a compact patch with $r>0$, choose normalized compact weights $w_\pm=g_\pm^2$ in the corresponding variables. For the $+$ direction, average neighboring ray labels with $w_-$ and weight the integral in $d\lambda$ by
$$ W_+(x^+,x^-)=\frac{a^4 r_*}{r}\frac{w_+(x^+)}{w_+(0)}.$$
The exact state-dependent optical functional is then $-2\pi G r_*/w_+(0)$ times the CP024 flat average of $\Delta T_{\rm flat}(\ell_+,\ell_+)$. Swap labels for the other direction. This compensation is deliberate: a plain affine window generally pulls back to a nonseparable $r a^{-4}$ multiplier, and a bound on one window is not a bound on another for signed stress. For a dust-like patch $a=((4-(x^++x^-)/2)/4)^2$, $\chi_*=10$, and halfwidths $.5$, the uncorrected multiplier varies from $.493$ to $2.228$ times its central value.

For common shape $g(y)\propto\exp[-1/(1-y^2)]$ on $|y|<1$ with $\int g^2dy=1$, support halfwidths $L_\pm$, and $I_j=\int_0^\infty dk\,k^j|\widehat g(k)|^2$, the upper gain from $N$ independent massless fields is
$$ \frac{I_3 I_1}{3\pi^3 g(0)^2}\frac{NG r_*}{L_\pm^2L_\mp},\qquad
 \frac{I_3 I_1}{3\pi^3 g(0)^2}=1.619505\ldots.$$
This uses the same factorized integrand as [CP024](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/40) before choosing a Gaussian. The code checks the Fourier integrals by cosine and FFT quadrature. The compact patch excludes the center and conformal singularities; no Gaussian tail is continued across either.

## Geometric vacuum stress and backreaction gate

For flat FLRW the Weyl tensor vanishes. In the sign convention $T^\mu{}_\mu=-\rho+3P$, use trace $( -a_D E_4+b\Box R)/(16\pi^2)$ per Dirac field, $a_D=11/360$ ([Duff, Eqs. 30–31](https://arxiv.org/abs/hep-th/9308075)), $E_4=24H^2(H^2+\dot H)$. Homogeneity and conservation give $\dot\rho+4H\rho=-H T^\mu{}_\mu$. Separating its radiation integration constant,
$$
 \rho_E=\frac{6a_D H^4}{16\pi^2},\quad
 (\rho+P)_E=-\frac{8a_D H^2\dot H}{16\pi^2},\quad
 \rho_b=\frac{b}{16\pi^2}(H\dot R+H^2R-R^2/12).
$$
Both Ward identities are checked symbolically. The $\Box R$ term is not by itself an invariant source: a finite $R^2$ term shifts its coefficient. Set the *net* local coupling to zero for the following Euler-only benchmark. With ordinary homogeneous sources and any nonnegative radiation component,
$$
 H^2-\frac{a_D NG}{\pi}H^4=\frac{8\pi G}{3}\rho_{\rm rest},\qquad
 \left(1-\frac{2a_D NG}{\pi}H^2\right)\dot H=-4\pi G(\rho+P)_{\rm rest}.
$$
On the branch connected perturbatively to Einstein gravity, $\dot H\le0$ if the rest source obeys the NEC. The Euler contribution then has nonnegative null stress. At $H=0$ it vanishes and cannot change the crossing sign. The formal algebraic fold is at $|H|\sqrt{NG}=7.16993$, outside the weak-curvature expansion; it is not evidence for a controlled alternate branch. A nonzero matched $R^2$ coupling changes the equations and must be justified and checked, including [order reduction](https://arxiv.org/abs/gr-qc/9211002).

**Scope.** The transfer is exact for the specified state difference and compensated functional, not a curved absolute or interacting energy inequality. Homogeneous isotropic free excitations in the positive-energy flat vacuum representation contribute ordinary radiation; inhomogeneous states are not replaced by a radiation fluid. No stellar or two-way reversal is shown.

**Reproduce:** run check_cp025.py (NumPy, SciPy, SymPy), with compact integrals, affine geometry, vacuum Ward identities and the sampled support rectangle recorded.
