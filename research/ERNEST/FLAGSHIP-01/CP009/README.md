---
title: "Ernest Flagship 01 | CP009"
subtitle: "Finite-momentum test of the flat fermion loop"
date: "2026-12-11"
---

**Finding.** At the stellar scales from CP008, the exact flat-space fermion loop retains much more of its kinetic response than of its first higher-gradient term. A small ultraviolet ratio $Q/\Lambda$ does not guarantee a controlled expansion of the higher terms. Conversely, $Q\gg m$ does not imply that the two-derivative coefficient is entirely lost. These are flat-loop statements, not a calculation of the stellar curvature response.

## Pair spectrum and matching prescription

In units $\hbar=c=1$, use one free four-component Dirac species of mass $m$ and the Hermitian scalar current $\bar\psi\psi$. The two-particle spin sum is $2(s-4m^2)$ from the Dirac trace, and two-body phase space supplies $(1-4m^2/s)^{1/2}$. In the convention $\sigma=\operatorname{Im}\Pi/\pi$, the connected spectral density is
$$
\sigma(s)=\frac{s}{8\pi^2}\left(1-\frac{4m^2}{s}\right)^{3/2}
\quad (s\ge \tau=4m^2).
$$
Use a once-subtracted response at Euclidean spacelike momentum of magnitude $Q$. With an upper spectral regulator $w(s)$ and no extra finite local kinetic term, the positive loop cost is
$$
K(Q)=\Pi(0)-\Pi(Q)=Q^2\int_\tau^\infty
   \frac{w(s)\sigma(s)}{s^2}\frac{s}{s+Q^2}\,ds
      =Q^2Z-Q^4J(Q),
$$
where $Z=\int w\sigma/s^2$ and $J(Q)=\int w\sigma/[s^2(s+Q^2)]$. Constant subtraction fixes the zero-momentum gap; a different finite kinetic counterterm would change the reported kinetic ratio. The hard $w=1_{s\le\Lambda^2}$ and smooth $w=e^{-s/\Lambda^2}$ schemes are explicit Lorentz-invariant spectral controls, not a claim to have reproduced the regularization of the [Tukhashvili–Steinhardt curved-space gap](https://arxiv.org/pdf/2307.16098).

## Exact differential suppression

Compare the kinetic fraction $K/(Q^2Z)$ and the higher-gradient fraction $J(Q)/J(0)$. Both are weighted means of $s/(s+Q^2)$. The second has an additional $1/s$ in its weights, shifting it toward the low-energy part of the spectrum. Since $s/(s+Q^2)$ increases with $s$ while $1/s$ decreases, their nonpositive covariance proves
$$ 0 < J(Q)/J(0) < K(Q)/(Q^2Z) < 1\quad (Q>0). $$
For the hard regulator, both can also be computed analytically using $v=\sqrt{1-\tau/s}$: up to common constants the kinetic slope is $2\int_0^{\sqrt{1-\tau/\Lambda^2}} v^4/(1-v^2)\,dv$, while $\tau J(Q)$ is $2\int v^4/[1+(Q^2/\tau)(1-v^2)]\,dv$. The Taylor expansion in $Q^2$ has its first threshold at $Q^2=-4m^2$ even though the exact spacelike function is real and finite for any $Q$.

## At the CP008 onset scales

Set $Q=1/a$ and identify $m$ with the fermion mass used in $y=2m/\Lambda$. Both regulators and twelve fixed stellar profiles give:

| $y$ | Exact kinetic fraction | Exact higher-gradient fraction |
|---:|---:|---:|
| $10^{-2}$ | 25.1%–46.3% | 1.13%–4.23% |
| $10^{-4}$ | 60.6%–71.1% | 0.668%–2.46% |
| $10^{-6}$ | 73.1%–79.7% | 0.473%–1.77% |

Taking $Qa=\pi/2$ reduces the fractions further (full results included). At fixed CP008 profile, $Q^2/\tau$ grows proportionally to $|\ln y^2|$, while the kinetic slope integrates a full ultraviolet logarithm. For the hard scheme at $Qa$ fixed and $y\to0$, this gives the limit $K/(Q^2Z)\to1$ with a correction of order $\ln|\ln y^2|/|\ln y^2|$. In contrast $J(Q)/J(0)\to0$. The separate trends make a single “derivative expansion is valid/invalid” decision too coarse.

Run `python check_cp009.py` (NumPy and SciPy) with the included CP008 input. The 144 evaluations compare exact integrals, and the hard closed-form cross-check differs by at most $8.1\times10^{-13}$ in the dimensionless integral normalization. The use of finite derivative terms is related to [Gaillard's local expansion](https://inspirehep.net/literature/219220), not a derivation of the necessary curved-space kernel.

**Decision:** do not multiply the stellar $R^2$ coefficient by the flat higher-gradient fraction. It is not the same form factor. Next compute a curvature insertion with momentum retained and local matching terms explicit, starting with a conformally perturbed Dirac determinant. The stellar instability and its nonlinear endpoint remain open.

