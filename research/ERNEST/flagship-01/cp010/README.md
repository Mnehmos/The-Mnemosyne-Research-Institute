---
title: "Ernest Flagship 01 · Checkpoint 010"
subtitle: "Finite-wavelength curvature changes the sign of a fermion-loop mass response"
date: "2026-12-11"
---

**Result.** In a free Dirac comparator, the twice-mass-differentiated curvature-squared loop changes sign between zero momentum and every tested stellar-scale momentum at the CP008 onset points. This does not show a tachyon, bounce, or obstruction for the original Einstein–Cartan matter proposal. It shows why the local curvature coefficient alone cannot determine even the sign in a matched finite-wavelength test.

## Derivation

Take one four-component Euclidean Dirac field, constant physical mass $M=m+u>0$, and $g_{\mu\nu}=e^{2\sigma}\delta_{\mu\nu}$. Under $\psi=e^{-3\sigma/2}\chi$, the flat-coordinate mass source is $M e^\sigma$. The order-$\sigma^2$ source contributes a local tadpole at quadratic order; the nonlocal part of the Hessian of $\Gamma=-\log Z$ is minus the connected two-point function of $M\bar\chi\chi$. The Weyl-measure contribution and local gravitational terms are separated. Subtract the constant and $Q^2$ pieces at each $M$, keeping the subtraction convention fixed across masses; the spectral remainder in the Hessian is $-Q^4 M^2J_M(Q)$. Since $R^{(1)}=-6\Box\sigma$, the corresponding action is $-\int R^{(1)}(-Q)G_M(Q) R^{(1)}(Q)/72$, with implicit Fourier measure and
$$
\begin{aligned}
G_M(Q)&=M^2J_M(Q)=\frac{F(h,z)}{16\pi^2},
& h&=\frac{Q^2}{4M^2},\quad z=\frac{4M^2}{\Lambda^2},\\
F(h,z)&=\int_0^{\sqrt{1-z}}\frac{v^4\,dv}{1+h(1-v^2)}.
\end{aligned}
$$
This follows by changing variables $v=\sqrt{1-4M^2/s}$ in the subtracted dispersion integral with spectral density $s(1-4M^2/s)^{3/2}/(8\pi^2)$. The hard spectral truncation is defined in invariant pair mass; it is not the regulator of the original collapse proposal.

With derivatives at fixed $Q,\Lambda$, let $D=M^2\partial_M^2F$. The integrand of $D$ away from the moving endpoint is $2 v^4 t(t-3)/(1+t)^3$, with $t=h(1-v^2)$. Include $2 M^2 f_M b'+M^2 f_v(b')^2+M^2 f b''$ at $b=\sqrt{1-z}$ for integrand $f$. At zero momentum,
$$
F(0,z)=\frac{(1-z)^{5/2}}{5},\qquad
D(0,z)=-z(1-4z)\sqrt{1-z}.
$$
Thus the uncut contact coefficient is independent of mass; its second mass derivative vanishes. For the uncut kernel at large $h$, integration gives $F=[\tfrac12\ln(4h)-4/3]/h+O(\ln h/h^2)$ and $D=[\ln(4h)-17/3]/h+O(\ln h/h^2)$. A finite mass-dependent local $u^2R^2$ term may be specified separately in an effective theory; these results refer to the defined dispersive piece.

## Falsification and controls

| Test | Result |
|:---|:---|
| Uncut: first sign crossing bracketed in the test | $Q/(2M)=5.829051$ |
| Hard cut, $2M/\Lambda=0.01$: bracketed crossing | $Q/(2M)=5.849447$ |
| Hard cut, same ratio: $Q=0$ | $D=-9.9955\times10^{-5}$ |
| Twelve CP008 threshold stars, same ratio, $Qa=1$ | $D=+0.002260$ to $+0.005536$ |

The sampled finite-wavelength responses are opposite in sign and 22.6–55.4 times larger in magnitude than the local derivative. The sign of the action contribution includes the common minus sign above. The stars supply only wavelength and mass scales here: their actual metric is not substituted into this weak conformal comparator. High-precision differentiation of the full integral, with independently parameterized endpoints, matches analytic differentiation to $8.4\times10^{-17}$ absolute on 20 controls. The uncut shape independently matches Gorbar and Shapiro's covariant one-loop answer, $36k_R^{f}=F(h,0)-1/5$ in their overall action convention, to below $10^{-12}$ at seven momenta. No sign-crossing uniqueness claim is made.

## Reproduce and continue

Run `python check_cp010.py` with SciPy and mpmath from the reproducibility package. It writes the full 72-point grid to `cp010_results.csv`. The input stellar thresholds are preserved from CP008. This is a constant-$u$, weak-metric, one-loop vacuum comparator, not the finite-density stress, full condensate regulator, arbitrary metric polarization, or retarded evolution problem.

Next distinguish the physical mass insertion from the original condensate regulator and match a response with nonzero condensate momentum. Require the resulting metric and scalar variations to obey the diffeomorphism Ward identity before testing dynamical collapse.

Primary references: [Tukhashvili and Steinhardt, arXiv:2307.16098](https://arxiv.org/abs/2307.16098), Eqs. 3–5; [Gorbar and Shapiro, hep-ph/0303124](https://arxiv.org/abs/hep-ph/0303124), Eqs. 4.11 and 4.21. Assignment: [Issue #14](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/issues/14).
