---
title: "Ernest Flagship 01 | CP007"
subtitle: "A finite star can suppress the local condensate trigger"
date: "2026-12-11"
---

**Finding.** The linear Ricci term in the published condensate model is exactly the conformal scalar coupling, $R/6$. On a static isotropic GR star with nonincreasing density, this term cannot cause a tachyonic mode, even if the central pressure makes the local Ricci scalar negative. The retained quadratic curvature term can produce a growing mode in a finite-star control, but only above a size-dependent threshold.

## Match the gap to a stellar wave equation

Take $(-+++)$ with $R=8\pi(\rho-3p)$ and $G=c=\hbar=1$. The $u=0$ branch of the one-loop [Tukhashvili–Steinhardt gap, Eqs. 3–5](https://arxiv.org/pdf/2307.16098) has $f_0(0)=\ln y^2<0$ for $0<y<1$. Divide the linearized equation by the coefficient of $\Box u$ and use CP006's curvature cancellation. On the flat-stable branch, write
$$
(\Box-m_0^2-R/6+\beta R^2)u=0,\qquad
\beta=\frac{y^{-2}-1}{24\Lambda^2|\ln y^2|},\qquad m_0^2\ge0 .
$$
Here $m_0^2$ is the flat gap, not the fermion mass; $m_0=0$ below is an intentionally favorable marginal benchmark. This is a fixed-background linear mode test, not a coupled perturbation of the full loop-corrected metric.

For a static regular isotropic GR star write $ds^2=-N^2dt^2+dr^2/(1-2m/r)+r^2d\Omega^2$ and $dx/dr=1/[N\sqrt{1-2m/r}]$, with $x=0$ at the center. The radial variable is $\psi=ru$. The operator is $-\partial_x^2+V_\ell$, with
$$
V_\ell=N^2\left[m_0^2+\frac{\ell(\ell+1)}{r^2}
                  +\frac{8\pi}{3}(\bar\rho-\rho)-\beta R^2\right],
\quad \bar\rho=\frac{3m}{4\pi r^3}.
$$
The cancellation follows from $r_{xx}/(rN^2)=2m/r^3+4\pi(p-\rho)$. The general perfect-fluid wave potential is known: [Lima, Matsas and Vanzella, Eq. 6](https://arxiv.org/pdf/1009.1771). The application here identifies the specific coupling induced by the condensate gap. If $\rho$ is nonincreasing, $\bar\rho\ge\rho$; the Schwarzschild exterior adds nonnegative potential. Consequently at $\beta=0$ the quadratic form is nonnegative for every $\ell$, and there is no negative $\omega^2$. A pointwise negative $R/6$ is not a sufficient instability test.

A conservative exclusion with $\beta>0$ is $\beta\int_0^\infty x\,N^2 R^2\,dx\le1$ for this class when the integral exists. Indeed $\psi(0)=0$ implies $|\psi(x)|^2\le x\int_0^\infty|\psi_x|^2dx$; this bounds the negative potential energy by the kinetic energy. The exact threshold can be stronger.

## Uniform-density control with the $R^2$ term

Take the constant-density Schwarzschild interior of radius $a$ with compactness $C=2M/a<8/9$. Within it $\bar\rho-\rho=0$, so $V_0=-N^2\beta R^2$ for $m_0=0$. Use the exact Schwarzschild exterior and its zero-frequency decaying field $u\propto\log(1-2M/r)$. Matching $\psi$ and $d\psi/dx$ picks the first nodeless zero-energy threshold; this is the boundary of the negative spectrum, not a square-integrable zero mode. Increasing $\beta$ lowers the quadratic form, so beyond threshold the radial problem has a negative eigenvalue. This part is a prescribed, incompressible stellar control, not a causal matter equation of state.

| $C$ | Critical $\beta/a^2$ | Maximum $\Lambda a$ for onset at $y=0.01$ |
|---:|---:|---:|
| 0.30 | 4.0403 | 3.35 |
| 0.50 | 2.0813 | 4.66 |
| 0.65 | 1.7783 | 5.04 |
| 0.80 | 0.19191 | 15.35 |
| 0.87 | 0.0096573 | 68.44 |

For fixed $y$, $\beta/a^2$ decreases as $(\Lambda a)^{-2}$, so a macroscopic star with $\Lambda a$ far above the tabulated maximum has no such mode in this benchmark. The high-compactness entries exploit large central pressure; the local expansion and fluid assumptions must be checked rather than extrapolated to the Buchdahl limit. A positive $m_0^2$ raises the quadratic form and cannot lower the threshold. The values are not universal bounds for arbitrary stellar profiles.

Run `python check_cp007.py` (NumPy, SciPy, SymPy). Nine compactness values passed nodeless matching and two solver refinements (maximum relative threshold difference $1.40\times10^{-10}$). The weak-field check gives $C^2\beta/a^2\to\pi^2/36$, the flat square-well threshold with $\mu a=\pi/2$ and $R a^2\simeq 3C$.

**Decision:** the leading static stellar trigger is obstructed for monotone-density perfect fluids. The higher-curvature branch produces a formal finite-size instability, not yet a controlled stellar mechanism. Next test low-energy expansion ordering, causal stellar backgrounds, and metric stress from the same loop action. No collapse reversal or nonlinear endpoint follows from this mode test.

