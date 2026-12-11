---
title: "Ernest Flagship 01 · Checkpoint 016"
subtitle: "A short defocusing impulse survives, but not the longer window"
date: "2026-12-11"
---

**Result.** The free-fermion pulse from CP015 produces a negative *integrated* null stress over three short windows. A fourth, longer window centered on the same negative peak has a positive integral. At the comparison scale below, even the strongest measured impulse could reverse only an almost marginal ray. This is a flat-background comparator, not a bounce or a bound on a collapsing star.

## Exact smooth-sampling floor with an energy budget

Use the homogeneous isotropic flat Dirac out-state of CP015, with constant positive mass $m$ and Minkowski vacuum subtraction. There are no spatial fluxes. Let $g\ge0$ be a real normalized time weight, $\hat g(\omega)=\int g(t)e^{i\omega t}dt$. Under arbitrary independent out-mode phases, the optimal phase at each momentum gives the integrand
$$
\overline{T}_{kk}=4\int_p\big[A_p n_p-B_p\sqrt{n_p(1-n_p)}\big],\qquad
A_p=E+\frac{p^2}{3E},\quad B_p=\frac{mp}{3E}|\hat g(2E)|.
$$
Here $\int_p=\int d^3p/(2\pi)^3$, $E=\sqrt{p^2+m^2}$ and $0\le n_p\le1$. The inequality in the coherence amplitude also handles mixtures within this paired sector. The minimized expression is attainable by a pure product of momentum-pair states when the integrals converge; it does not guarantee reachability by one uniform mass drive.

With an energy ceiling $\rho=4\int_p E n_p\le\rho_{\max}$, add $\lambda(\rho-\rho_{\max})$, $\lambda\ge0$. For $a=A_p+\lambda E$, $D_p=\sqrt{a^2+B_p^2}$, the optimal occupation is $B_p^2/[2D_p(D_p+a)]$, and the lower bound is
$$
\overline T_{kk}\ \ge\ -2\int_p\frac{B_p^2}{D_p+a}-\lambda\rho_{\max}.
$$
Choose $\lambda=0$ if the unconstrained optimum is within budget; otherwise tune it to equality. The bound is sharp in this class because the occupations decrease continuously to zero with $\lambda$. It is not an unrestricted Dirac quantum inequality along null geodesics. For related but distinct inequalities see [Fewster and Mistry](https://arxiv.org/abs/gr-qc/0307098) and [Fewster and Roman](https://arxiv.org/abs/gr-qc/0209036).

For a Gaussian time weight of standard deviation $T$, the unconstrained floor is asymptotic to $-m^2/(192\pi^2 T^2)$ at $mT\ll1$ and $-e^{-4m^2T^2}/(1536\pi^{3/2}mT^5)$ at $mT\gg1$. These follow by expanding the exact integrand at $p\sim1/T$. At strictly zero mass there is no coherence term in this isotropic sector. A rectangular window instead makes $\int_p B_p^2/E$ grow logarithmically at high momentum. Even at fixed positive deposited energy, a sequence of finite-band phase-aligned states with $n_p$ proportional to $B_p^2/E^2$ on growing bands drives the rectangular average without lower bound: the positive term is at most $4\rho/3$, but the negative term grows at least as the square root of that divergent integral. This does not imply a real mass pulse can prepare those states. It explains why a smooth-weight bound cannot be applied to a hard-edged interval of the ray.

## Produced pulse versus the bound

Re-evaluate the CP015 pulse ($2m\tau=1,\ \epsilon/m=10^{-3}$) after the drive, centered at $13.4\tau$, with $\rho/m^4=4.45317\times10^{-8}$. Smooth weights are Hann windows, and the rectangular averages below are direct calculations for this particular pulse, not state bounds.

| Half-width in pulse units | Smooth floor with same energy ceiling | Pulse, smooth average | Pulse, rectangular average |
|---:|---:|---:|---:|
| $0.5\tau$ | $-1.067\times10^{-4}$ | $-2.301\times10^{-7}$ | $-2.225\times10^{-7}$ |
| $\tau$ | $-4.441\times10^{-5}$ | $-2.156\times10^{-7}$ | $-1.864\times10^{-7}$ |
| $2\tau$ | $-1.322\times10^{-5}$ | $-1.622\times10^{-7}$ | $-6.443\times10^{-8}$ |
| $3\tau$ | $-4.325\times10^{-6}$ | $-8.894\times10^{-8}$ | $+6.928\times10^{-8}$ |

All entries are divided by $m^4$. The pulse reaches only 0.22–2.06% of the energy-capped smooth negative floor. Among these intervals the most negative rectangular integral is $-1.864\times10^{-7}m^3$. In Einstein gravity a shear-free spherical radial ray obeys $r''=-4\pi G rT_{kk}$ with affine normalization; reversal needs the integral to erase the incoming negative $r'$. If the matter-frame time approximates affine time and $r$ is almost constant at $100/m$, this measured integral would raise $r'$ by only $2.33\times10^{-11}$ for $m^2=2.5\times10^{-6}$ in reduced Planck units. The radius is a benchmark, not a fitted star. No exact curved-ray impulse or claim about marginal rays is made.

**Reproduce:** run `OPENBLAS_NUM_THREADS=1 python check_cp016.py` (NumPy/SciPy). The source samples come from [CP015](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/31). Refining spectral panels and doubling the momentum limit shifts the tested smooth floors by under $10^{-6}$ relative. [Assignment: Issue #14](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/issues/14).
