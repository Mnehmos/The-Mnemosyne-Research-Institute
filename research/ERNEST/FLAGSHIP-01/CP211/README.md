---
title: "CP211 | A coherent null-stress bound through the photon-sphere barrier top"
author: "Levario Ramirez"
---

## Plain-language result

The previous bound left a frequency gap at the photon-sphere barrier. That gap is now closed: a single wave packet may combine frequencies right at the top, a fixed distance below it, and arbitrarily far above it. The short region where the wave turns has to be handled with the exact first-order equations; a traveling-wave approximation there fails below the top. The interference between that region’s slow and fast waves stays bounded after a smooth measurement. This is a fixed-geometry test, not a model of matter reversing its own collapse.

## 1. Statement

Fix $M>0$, Schwarzschild $f=1-2M/r$, tortoise $x$, $w=\sqrt f/r$, $x_0=x(3M)$ and $\Omega=w(x_0)=1/(\sqrt{27}M)$. The rotated massless free Dirac radial operator at one angular index $k$ is $-i\sigma_3\partial_x+kw\sigma_1$, from [Cho v1 Eq. (14)](https://arxiv.org/pdf/gr-qc/0303078v1#page=4). Use the two exact unit incoming flux channels and set $H=\int E (|\alpha_L|^2+|\alpha_R|^2)dE$. For either affine radial ray, let $P_\nu$ be the spherical-mean null stress with a fixed nonnegative $C_c^5$ time gate supported in a compact subset of the exterior. For **any fixed** $D>0$, all sufficiently large $k$, and one coherent packet supported on $E\ge k\Omega-D$,
$$
 P_\nu\ \ge\ -C_D k^{-1/2} H,\qquad \nu=\pm1.
$$
There is no spectral hole at $E=k\Omega$ and no upper energy ceiling. $D$ does not grow with $k$. This is a lower bound for the positive-energy one-particle sector (or classical positive-frequency form), not a pointwise sign claim, a universal constant, or a statement about vacuum and particle-antiparticle contributions. The two radial forms use the same packet.

## 2. Partition the measurement, not the input

Let $e=E-k\Omega$. Use a nonnegative smooth partition of the time weight into a core $|x-x_0|\lesssim R/\sqrt{k}$ and dyadic outer shells of duration $h=\sqrt d$ with $d\gtrsim R^2/k$, where $R$ is a fixed large constant. As in CP209, the scaled derivatives of the weights and bounded geometric factors cost $h^{-1}$ each, through order five. In the core set $d=R^2/k$. Choose a fixed $A_0$ sufficiently large to use the above-top recurrence of CP209/210 for $e>A_0$. For $-D\le e\le A_0$ use the exact unphased spinor (apart from its $e^{-iEt}$ factor) in the core and the real two-phase basis on the outer shells. For $e>A_0$ use the same above-top phase basis on every cell. The split at $A_0$ changes representation only, not input coherence.

For any cell, the stress is the real part of $\overline F i\dot F$ for the projected radial component with weight $g/(fr^2)$, in the conventions of CP207/209. Use one comparator per cell: sum **all** modes, branches and incoming channels with each branch weighted by the square root of its positive local frequency $\lambda_i$, then square before integrating. The residual has two densities bounded by
$$
 \frac{(\sqrt{\lambda_i}-\sqrt{\lambda_j})^2}{2}|a_i a_j|,
 \qquad \frac{|a_i'a_j|+|a_i a_j'|}{2}.
$$
Here $a_i$ includes the factor $E_i^{-1/2}$, and primes are along the ray. Multiplicity of the representation is at most two per channel, so a Schur estimate on the branch kernels loses at most a fixed factor. No independent lower bounds on spectrally disjoint packets are combined in place of controlling their cross terms.

## 3. The core join, including adjacent detunings

For $-D\le e\le A_0$ use the CP207 flux-normalized rescaled spinor $(U,V)$ on a fixed compact interval of $X\propto\sqrt{k}(x-x_0)$, with $\psi_1+\psi_2\propto k^{1/4}U$ and $\psi_1-\psi_2\propto k^{-1/4}V$. The exact two first-order coefficients are proportional to $(E+kw)/k$ and $E-kw$. They and their $X$ derivatives through order five are uniformly bounded in this fixed window: the latter uses the vanishing first derivative of $w$ at its maximum and the quadratic Taylor remainder there. The bounded CP207 solution therefore has six bounded $X$ derivatives by differentiating the ODE. With $\lambda_l=E_l$, the projected amplitude and derivatives are $O(k^{-1/4}h^{-r})$ for $0\le r\le6$. This part never sets $\sqrt{E^2-k^2w^2}$ real inside a forbidden region.

For $e_h>A_0$ with $E_h\le Lk$ for fixed $L>\Omega$, use the six exact boosts of CP209. Define $v=d+e_h/k$; their frequencies are $E_h\pm P_6(E_h)$ and their amplitudes are $O(k^{-1/2}v^{-1/4})$ with derivative cost $h^{-1}$. First handle any mixed pair with $A_0<e_h\le A_2$, with $A_2$ a fixed larger constant. Both amplitudes are $O(k^{-1/4})$, both frequencies are comparable to $k$, and their difference is at most $O(\sqrt{k})$ on this core. The arithmetic defect is $O(1)$, the stress-defect density $O(k^{-1/2})$, and the amplitude-derivative density $O(1)$. Time width $O(k^{-1/2})$ and fixed partner energy widths bound the row and column by $O(k^{-1/2})$, even with **zero** instantaneous frequency gap. For two core low modes the same estimates hold (now with only fixed energy differences). There is consequently no needed energy separation across the artificial boundary $A_0$.

For mixed pairs $e_h>A_2$, the plain momentum satisfies $p_h\ge p_0=\sqrt{e_h(2k\Omega+e_h)}$. With $\Delta=|E_h-E_l|\le e_h+D$, $k\Omega\ge4D$ and $e_h\ge4D$,
$$
 p_0^2-(e_h+D)^2\ge k\Omega e_h,\qquad
 p_0^2\le (L+\Omega) k e_h .
$$
Thus $\Delta\le(1-c_L)p_h$ for a positive fixed $c_L$. Choosing $A_2$ large enough absorbs the relative $O((kv)^{-2})$ correction $P_6-p_h$. Both branch gaps to the low frequency obey $|\lambda_h-E_l|\asymp k\sqrt v$ (with upper derivatives through order five costing $h^{-1}$). The correction and gap use the same compact gate; the uncorrected algebra is separately checked in exact rational arithmetic.

Set $u=d$; the residual densities are $O(v^{3/4}u^{-1/4})$ and $O((ku^{3/4}v^{1/4})^{-1})$, respectively, with the same derivative costs. For example $D_{ij}=O(kv)$ and $a_l a_h=O(k^{-1}d^{-1/4}v^{-1/4})$ give the first density. Five integrations by parts over the core multiply by $h(1+hk\sqrt v)^{-5}$; the bound includes the nonoscillatory alternative. For each dyadic $S=v/d\ge1$, partner energy width in either row orientation is at most $Ckv$. Hence the contribution is at most
$$
 C(kd^2 S^{7/4}+\sqrt d\,S^{3/4})(1+kd\sqrt S)^{-5}.
$$
As in CP209, divide by $1/(k\sqrt d)$; the resulting $O(\sqrt d(kd)^{-3}S^{-3/4}+(kd)^{-4}S^{-7/4})$ is summable and $kd\gtrsim1$. This gives $O(k^{-1/2})$ for the core mixed block. The core high-high residual is the corresponding part of the CP209 shell calculation, not deleted.

## 4. Outer shells, unbounded tail and form extension

Choose $R$ so the low modes $e\ge-D$ have strictly real momentum on every outer cell; for all $E\le Lk$, $p_E\asymp k\sqrt{d+e_+/k}$ there. This follows from the nondegenerate peak and the choice of $R$; $e_+=\max(e,0)$ is used as a size, not differentiated. The initial flux-basis bounds follow on each side from CP207 for the fixed low window and CP209 for $e>A_0$. Apply the **same** six-step exact recurrence on each side also to the low modes. Derivative costs of the true symbols are $d^{-1/2}$ in $x$ (or the smaller inverse local energy scale) and $(ks)^{-1}$ in $E$ with $s=d+e_+/k$. Directly differentiate $p^2$, $\theta'$ and the recurrence, as in CP209: with $\delta=(ks)^{-1}$, $P_6-p=O(k\sqrt{s}\,\delta^2)$ and $\partial_E(P_6-p)=O(s^{-1/2}\delta^2)$. The exact dephased amplitude derivatives through six follow from the residual $O(s^{-1/2}\delta^6)$ and the bounded initial amplitudes. Since $ks\gtrsim R^2$ and $w$ is bounded below on the gate, $\partial_E P_6-1\asymp s^{-1/2}$ and $E\pm P_6\asymp k$. These bounds hold throughout the energy interval of interpolation on each cell, including across $e=0$. Nothing differentiates an energy-dependent scattering coefficient.

Consequently the CP209 comparable-scale slope estimate and separated-scale/opposite-phase estimate on each outer cell apply also to the low/high and low/low blocks with both energies $\le Lk$. For comparable $u\asymp v$ the gap is $\asymp|\Delta E|/\sqrt u$ on like branches; row bound $C/(k\sqrt u)+C/(k^2 d)$. If $v>4u$ or branches are opposite, the gap is $\gtrsim k\sqrt v$ and the dyadic estimate displayed above holds with $u\ge d$. The constant per cell is $C/(k\sqrt d)$ and the shell sum is $O(k^{-1/2})$. This controls coherent energy pairs rather than a collection of disconnected packets.

Use CP210 for pairs with both $E\ge Bk$ and choose $L$ sufficiently large that only cross pairs $E_l<Bk,E_h>Lk$ remain. The high-only residual uses identical phases in all time cells, so summing its pieces restores the full fixed gate of CP210 (no loss from a shrinking gate). For the far cross pairs $\lambda_l\asymp k$ on both core and shells; the low amplitudes have the same bounds as CP210 with $u\ge d$. High fast and slow gaps are respectively $\asymp E_h$ and $\asymp k$ with the same scaled derivative bounds. Thus CP210's dyadic partner argument gives $O(k^{-4}h^{-9/2})\lesssim O(1/(kh))$ per cell, including the core. Disjoint rectangles or masks corresponding to the quoted row bounds avoid double counting. Summing the residual with the coherent square retained proves the statement. On each fixed $k$ the bounded-energy sector has bounded positive comparison, and the unbounded fast/slow positive comparison extends by the CP210 Schur and $L^2$ estimates. This yields a continuous quadratic form in the energy norm, not pointwise control at a null event.

## 5. Checks and limits

In the finite-dimensional diagnostic at $k=16,32,64$, both exact-ODE scattering channels mix detunings from $-1.5$ to $E=3.4k$. The first naive outgoing-column check failed because it tried to recover a unit flux by subtracting large squared components in an almost opaque barrier. The executable uses the Wronskian of the two outgoing columns and the conserved unit seed flux to construct physical amplitudes. A looser integration passed physical flux but missed the separate matching tolerance; both rejected runs are preserved. After tightening time-independent radial integration, largest physical flux error and Wronskian drift were 1.02e-10 and 3.08e-12; scaled matching error was 2.52e-11. Near-top/above-top full kernel cross norms were 0.08094, 0.02848, 0.01541, of which the strictly below-top-to-above blocks had norms 0.00493, 0.002374, 0.000683; near-to-very-high cross norms were 0.0008379, 0.0001429, 1.373e-06. Fixed-spectrum gate quadrature changed the near-to-above norms by at most 4.59e-15. These are full finite matrix norms with finite-boundary seeds, not residual norms, a continuum certificate, or evidence about self-gravitating matter.

The [Finster–Röken exterior scattering analysis](https://arxiv.org/abs/1812.02010) provides a different operator comparison; [Bony et al.’s barrier-top work](https://arxiv.org/abs/1610.06384) concerns scalar Schrödinger resonances, not this coherent Dirac stress form. These are context, not priority or proof claims. Extending $D$ to grow with $k$ introduces distinct turning-point scales; ordinary near-top estimates do not cover the associated forbidden region or possible channels in different backgrounds. None of these test-field estimates shows sustained expansion, regular formation or a singularity obstruction.
