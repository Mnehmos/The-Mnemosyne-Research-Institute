---
title: "Ernest Flagship 01 · CP053"
subtitle: "A shape-independent weak-gravity transfer bound"
---

**Result.** Shaping an ordinary spherical scalar pulse improves the tested coherent spinor response, but not nearly enough. At a 5% weak-metric cap the best reconstructed waveform yields about 0.0176 amplitude versus the prepared-state benchmark of 0.248. A separate finite-window bound covers **any** nonnegative density with radial pressure equal to density, not only the optimized pulses. With analytic mesh-error allowances it stays below 0.188 over the longest tested window, or 0.113 for compact support half-width at most 6. This is a scoped first-order result, not a theorem against stellar collapse reversal.

## 1. Replace the driver by a positive source measure

Use CP052's normalized mass-1 Dirac probe and fixed disjoint envelopes. The weak scalar-sourced metric in spherical polar-areal coordinates is $\alpha=1+GA,\ a=1+GB$, with lapse normalized at infinity. If $\rho=P_r\ge0$, $m'=4\pi r^2\rho$ and $B=m/r$, the radial lapse constraint integrates to
\[
  -A(r)=B(r)+2\int_r^\infty m'(s)/s\,ds,\qquad
  K(t)=-A(0)=8\pi\int_0^\infty s\rho\,ds.
\]
Thus $K(t)$ controls the absolute sizes of both metric coefficients. For a compact scalar pulse of energy $E$ and support half-width $W$ in the free radial wave coordinate, $K(t)\le2E/(|t|-W)$ outside $|t|>W$.

Let $L_A,L_B$ denote the fixed-envelope matrix-element densities for the lapse and radial metric in the CP052 Hamiltonian. The complex first Born coefficient over $[-T,T]$ and a free radial box of radius $R$ becomes
\[
 \frac{c}{G}=\int_{-T}^T dt\int_0^\infty 8\pi s\rho(t,s)\,\mathcal K(t,s)\,ds,\qquad
 \mathcal K=-i\left[\frac{s}{2}\int_s^R\frac{L_B-L_A}{r}\,dr-\int_0^sL_A\,dr\right].
\]
For $s\ge R$ the kernel vanishes: an exterior shell only gives a constant lapse inside the box, with zero high/low overlap. The kernel is not a new interaction; it is the known linearized metric coupling rearranged around a positive density measure. CP052's direct metric integration independently checks the rearrangement.

For any complex phase, the corresponding real projection is no larger than $K_{\rm peak}$ times the time integral of the largest positive radial projection of the kernel. The inequality permits density to concentrate at whichever radius favors that phase at each moment. This deliberately drops constraints such as dynamical conservation, making it an upper bound for the conserved pulses. A grid of 144 phases covers the modulus with a secant factor.

## 2. Bounds and optimized pulses

The broad bound includes analytic radial quadrature, radial interpolation, and time interpolation allowances. A unit central-lapse shell has $|A|\le1$, $|B|\le1/2$; the free band supports give a time second-derivative bound. Radial allowances follow from the sine and sinc basis and the radial product rule. See DERIVATION.md for exact inequalities. Floating-point evaluation is not interval-certified, and no omitted infinite-time tail is enclosed.

| Half-window $T$ | Box radius $R$ | Upper $|c|/(G K_{\rm peak})$ | At $GK_{\rm peak}=0.05$ |
|:---------------:|:--------------:|---------------------------:|-----------------------:|
| 32 | 128 | 2.7320 | 0.13660 |
| 40 | 152 | 3.0798 | 0.15399 |
| 56 | 180 | 3.5128 | 0.17564 |
| 72 | 220 | 3.7562 | 0.18781 |

The comparison amplitude is $\sqrt{0.061513}\simeq0.2480$, CP049's necessary weight for its particular high envelope and relative phase. The most permissive bound here is still below it. This does not imply the same necessary weight for other spinor shapes and does not test exact nonlinear dynamics. The broad bound grows with window length; it is not all-time. For a compact scalar with half-width at most 6, all energy lies inside radius 6 at $t=0$, so $K_{\rm peak}\ge 2E/6$. Then $K(t)/K_{\rm peak}\le\min(1,6/(|t|-6))$ for $|t|>6$. Applying this allowance cell by cell drops the longest-window ceiling to 2.2489 per unit metric, or **0.11245** at 5%.

For actual conserved profiles, we used real smooth bump-times-Legendre bases with 5, 9 and 13 coefficients and widths 1, 2, 4 and 6. Polarization gives real symmetric matrices for the real and imaginary transfer, energy, central lapse at each time, and each selected optical cost. Nonnegative convex combinations of the sampled lapse matrices give generalized-eigenvalue upper bounds for each phase without selecting a waveform. Primal witnesses were optimized separately and checked on a denser grid and using direct metric integration. The largest optimized ratios are about 0.35 per unit metric cap, or 0.0176 amplitude at 5%; the largest tested finite-family upper estimate is below 0.68 per unit cap. The width-4 winner directly reconstructed to 0.351463406 per unit metric, within $8.2\times10^{-8}$ relative of the matrix method. Its ordinary scalar contribution on the rays ending at $(t,r)=(1,.1)$ was $-0.94026$ and $-4.50\times10^{-5}$ per unit metric, both focusing. This is not a measurement of the total second-order optical budget.

**Next.** Try to enclose the all-time tail for genuine compact scalar pulses. Their distant shells cannot mix the two bands inside the shell, and massive wave packets have subluminal group velocities. The remaining task is to turn that separation into a quantitative bound, not to extrapolate the finite-window numbers.

## Reproduction

Python 3.12, NumPy 2.3.5 and SciPy 1.17.0. With OPENBLAS_NUM_THREADS=1 run core.py scan, core.py refine, reconstruct.py, envelope.py, envelope.py long, and envelope.py compact. CSVs retain all estimates and fitted coefficients. The first kernel implementation failed the independent control and was discarded; see NOTES.md. Primary references: [Ventrella–Choptuik’s spherical Dirac equations](https://arxiv.org/html/gr-qc/0304007v2) and [Vandenberghe–Boyd on semidefinite bounds](https://www-leland.stanford.edu/~boyd/papers/sdp.html). Related to [Issue 14](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/issues/14).
