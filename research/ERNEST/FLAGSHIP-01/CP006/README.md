---
title: "Ernest Flagship 01 | CP006"
subtitle: "What can trigger a condensate, and what can sustain expansion?"
date: "2026-12-11"
---

**Finding.** In the published one-loop condensate gap equation, the Weyl-curvature contribution cancels at linear order about the uncondensed state. A Ricci-flat black-hole exterior therefore does not provide the proposed linear trigger at this order, however large its tidal curvature. Separately, a healthy two-derivative conformal truncation cannot turn a converging ray into a diverging ray that remains so after the conformal transient.

## Linear trigger in the published gap equation

Use [Tukhashvili and Steinhardt, Eqs. 3–5](https://arxiv.org/pdf/2307.16098), with $u=-2\xi\langle\bar\Psi\Psi\rangle/\Lambda$, $y=2m_\Psi/\Lambda>0$, and the paper's curvature symbols. The analytic form factors depend on $u^2$; direct differentiation gives

$$
\lim_{u\to0}\frac{(f'_1,f'_2,f'_3)}{u}=(4,2,2)(y^{-2}-1),
\qquad f_1(0)=\ln y^2 .
$$

Including the relative minus sign between the first and second quadratic invariants in Eq. 3, the combination is $(4R_1^2-2R_2^2+2R_3^2)(y^{-2}-1)$. Substitution of Eq. 4 yields $4R_1^2-2R_2^2+2R_3^2=R^2/24$: the $\Box R$, Ricci-tensor-squared and Riemann-tensor-squared terms cancel. Thus the curvature-dependent multiplier of the linearized gap equation is exactly

$$
\Delta B = \frac{R}{3\Lambda^2}\ln y^2+
  \frac{R^2}{12\Lambda^4}(y^{-2}-1).
$$

This is a fixed-background linearization, not a claim about curvature counterterms outside this equation. In a Ricci-flat region both terms vanish. The geometry still affects propagation via $\Box$; the result excludes a local curvature-induced shift of the linear gap, not a boundary-induced instability, higher-order or finite-amplitude nucleation, nor a trigger inside matter where $R$ need not vanish.

The magnitude ratio of the retained quadratic to linear terms at $u=0$ is $(|R|/\Lambda^2)(y^{-2}-1)/(4|\ln y^2|)$. The paper's $y=0.01$ and quoted bounce curvature scale $|R_b|/\Lambda^2=0.0035$ give 0.9499 **if evaluated at $u=0$**. The actual trajectory at the bounce has nonzero $u$. The calculation shows the small bare curvature ratio is not by itself a uniform ordering parameter near the symmetric branch; it does not establish that the actual bounce trajectory fails the curvature expansion.

## Two-derivative control: conformal transients

Independently consider a local two-derivative scalar–tensor action with coupling $F(\phi)R/2$, $F>0$, positive Einstein-frame scalar kinetic matrix, and other matter obeying the Einstein-frame null energy condition. Let the physical metric be $g_J$ and $g_E=\Omega^2g_J$ with $\Omega^2=F/M_{\rm P}^2$. For radial affine rays $d\lambda_E=\Omega^2d\lambda_J$, and in spherical symmetry $r_E=\Omega r_J$. Logarithmically differentiating the area gives
$$
\theta_E=\Omega^{-2}(\theta_J+2 k_J\cdot\partial \ln\Omega).
$$
Einstein-frame Raychaudhuri implies $d\theta_E/d\lambda_E\le-\theta_E^2/2$ on a regular caustic-free twist-free segment. If the conformal derivative vanishes at both endpoints, then negative initial $\theta_J$ cannot become positive at the second endpoint. In particular, for two-way expansion the ingoing family already fails if it must make this crossing. Even before the second endpoint, an initially negative $\theta_E$ means $r_E$ decreases and limits growth to $r_J(b)/r_J(a)\le \Omega(a)/\Omega(b)$. The bound does not exclude locally positive $\theta_J$ in the nonstationary region, nor does it assert a theorem about the full published higher-curvature effective action.

As a control use exact contracting flat Einstein-frame FRW sourced by a canonical massless scalar, $a_E=(-t)^{1/3}$ and $\phi_E=\sqrt{2/3}M_{\rm P}\ln(-t)$ on $t<0$. Set $\ln\Omega=2\exp(1-1/(1-x^2))$ on $|x|<1$, zero elsewhere, with $x=(t+1.7)/0.7$. This is a smooth function of the monotone scalar, specifying a conformal field redefinition, not a proposed microscopic condensate. Trace two future radial rays from $t=-3$ and comoving radius 3 to $t=-0.6$. Both Jordan expansions are positive on an intermediate interval on these sampled rays, while both Einstein expansions are decreasing and the initially converging ray never changes its Einstein sign. The Jordan signs agree with Einstein outside the pulse. This control is not a claim that two measured rays at different radii demonstrate formation of an anti-trapped sphere.

## Verification and next decision

Run `python check_cp006.py` (NumPy and SymPy). Exact differentiation reproduces the cancellations. Direct finite differences of Jordan areal radius agree with the transformed null expansions at second order; the finest normalized error is $9.03\times10^{-7}$. The published background calculation stops at $H=0$ and leaves perturbation stability open. Before a stellar evolution, reconstruct the metric variation and use the same loop action for gap and stress, then test the curvature trigger inside a finite star and the full principal structure. Neither control above substitutes for that calculation.

