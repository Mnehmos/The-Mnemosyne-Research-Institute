---
title: "CP212 | A growing below-barrier window for coherent Dirac null stress"
author: "Levario Ramirez"
---

## Plain-language result

A barrier can make the separately propagated outgoing solutions enormous without amplifying a physical scattering state. For the Schwarzschild Dirac equation, two exact identities show that the squared spinor components, in their respective radial coordinates, are convex between the turning points. Neither can exceed its endpoint values there. That removes the exponential loss in a direct propagation estimate. The negative-stress bound now extends below the photon-sphere barrier by a frequency range that grows as a power of angular index, rather than a fixed range or just a logarithm. This is a test-field result, not a model of collapse reversal.

## 1. Statement

Use the massless positive-frequency Dirac partial wave of angular index $k$ on a fixed Schwarzschild exterior of mass $M$, with $f=1-2M/r$, tortoise coordinate $x$, $w=\sqrt f/r$, $x_0=x(3M)$ and $\Omega=w(x_0)$. In fixed units let $1\le D\le k^{1/2}$ for sufficiently large $k$. For both exact unit incoming flux channels, use one coherent input supported in $E\ge k\Omega-D$, with energy $H=\int E(|\alpha_L|^2+|\alpha_R|^2)dE$. For each fixed nonnegative $C_c^5$ affine radial null gate on a compact subset of $r>2M$, its spherical-mean stress satisfies
$$
         P_\pm\ge -C\,\frac{D^{7/4}}{\sqrt{k}}\,H .
$$
Here $C$ is independent of $D,k$ and the upper cutoff; constants depend on the fixed geometry and gates. This gives decay for $D=o(k^{2/7})$, including $D=k^{1/4}$ with bound $O(k^{-1/16})$. The upper restriction $D\le k^{1/2}$ is a proof range, not a sharp threshold; there is no positivity or optimality claim. States are not summed incoherently.

## 2. Invariant controlling the forbidden interval

From the massless form of [Cho v1 Eq. (14)](https://arxiv.org/pdf/gr-qc/0303078v1#page=4) use the first-order Hamiltonian $-i\sigma_3\partial_x+v\sigma_1$, $v=kw$. Put $a=(\psi_1+\psi_2)/\sqrt2$, $b=(\psi_1-\psi_2)/\sqrt2$. Then $a'=i(E+v)b$ and $b'=i(E-v)a$. In the single forbidden interval $x_-<x<x_+$ where $v>E$, introduce coordinates $ds/dx=E+v$ and $dt/dx=v-E$. Exact differentiation gives
$$
 a_{ss}=\frac{v-E}{E+v}a,\qquad b_{tt}=\frac{E+v}{v-E}b.
$$
Consequently $(|a|^2)_{ss}=2|a_s|^2+2(v-E)|a|^2/(E+v)\ge0$ and the analogous expression for $b$ in $t$ is nonnegative. The coordinates differ; no convexity in tortoise distance is assumed. Although $dt/dx$ vanishes at the turns, $t$ is strictly increasing inside, and continuity of the exact solution gives the endpoint chord inequality there. It holds for complex solutions and does not use a growing/decaying split or an exponentially small transmission estimate. **Both** components of each physical incidence mode are therefore bounded by their own turning-end values. A one-sided exponential transfer estimate would miss this fact.

## 3. Closing both turning endpoints from the allowed sides

Write $\rho=k\Omega-E>0$. For $\rho$ bounded use CP207, including the coalescing-turn regime. For $\rho$ above a sufficiently large fixed constant and $\rho\le D\le k^{1/2}$, the nondegenerate peak gives $|x_\pm-x_0|\asymp y_\rho=\sqrt{\rho/k}$ and $|v'(x_\pm)|\asymp \sqrt{k\rho}$. Define the simple-turning length $\ell=k^{-1/2}\rho^{-1/6}$, so that $k|v'(x_\pm)|\ell^3\asymp1$ and $y_\rho/\ell\asymp\rho^{2/3}$. The [usual simple-turning scale](https://dlmf.nist.gov/2.8.iii) motivates this choice; no Airy connection formula is used.

On either allowed side let $z=|x-x_\pm|$ denote distance from its turn. For $R\ell\le z\lesssim y_\rho$ the mean-value bounds on $v$ and its derivatives give
$$
 p=\sqrt{E^2-v^2}\asymp z^{1/2}\ell^{-3/2},
 \quad |\theta'|\lesssim z^{-1},\quad |\theta''|\lesssim z^{-2},\quad
 |p'/p|\lesssim z^{-1},\quad
 \theta=\tfrac12\operatorname{artanh}(v/E).
$$
For larger distances within a fixed neighborhood of $x_0$, $y=|x-x_0|\gtrsim y_\rho$ and $p\asymp ky$, with the same derivative bounds using $y$. This second estimate is used only after $z$ is a fixed positive multiple of $y_\rho$; both descriptions agree in the transition. Away from the peak the coefficients and derivatives are bounded at fixed scale, and the integrable tails contribute $O(k^{-1})$. The CP207/209 first flux-preserving boost followed by the local phases has dephased generator entries $-\theta'e^{\mp2i\int p}$. Divide by the corresponding oscillatory frequency to use an off-diagonal primitive of norm $O(|\theta'|/p)$; its derivative error and the quadratic product with the generator have integral bounded by
$$
 C\ell^{3/2}\int_{R\ell}^{\sim y_\rho} z^{-5/2}dz
 + C\int_{\sim y_\rho}^\mathrm{fixed}\frac{dy}{k y^3}+O(k^{-1})
 \ \lesssim R^{-3/2}+\rho^{-1}+k^{-1}.
$$
The primitive is less than one half after increasing fixed $R$ and the threshold on $\rho$. This controls both outgoing Jost bases on their own sides by Volterra/Gronwall. The incident/reflected/transmitted modes use coefficients of modulus at most one by exact conserved flux (no superradiant channel in this normalization); the conjugate flux-reversed column has the same amplitude bounds. Thus the bounds apply to **each same physical incidence mode at both allowed edges**, not two unrelated test solutions.

At $z=R\ell$ the boost is diagonal in $(a,b)$ and gives $|a|\lesssim S=(k\ell)^{1/2}$, $|b|\lesssim S^{-1}$. In a fixed-width turning layer in coordinate $(x-x_\pm)/\ell$, use scaled variables $(a/S,Sb)$. The off-diagonal coefficients $\ell(E+v)/S^2$ and $\ell S^2(E-v)$ are uniformly bounded, since $|E-v|\lesssim(k\ell^2)^{-1}$ there. Finite-interval propagation takes the allowed-edge bounds through the turns. Between the turns the previous chord inequalities apply. In particular the opaque region does not amplify the physically normalized component envelopes beyond $C S$ and $C/S$.

## 4. Coherent estimate on the growing core

Use a smooth nonnegative partition of the **gate** into a core with $h\asymp\sqrt{D/k}$ and dyadic outer cells $h_d=\sqrt d\gtrsim h$. Choose the core large enough to enclose all turning pairs for $e=E-k\Omega\ge-D$; choose the outer cells to begin where $p$ is real for every admitted energy. On the core use the exact spatial spinor multiplying $e^{-iEt}$, with reference frequency $\lambda_l=E$, for $-D\le e\le a_0D$ with sufficiently large fixed $a_0$. The endpoint and allowed-side estimates above and CP207/209 for the top and above-top modes imply
$$
 |a|\lesssim k^{1/4},\qquad |b|\lesssim k^{-1/4}D^{1/4}
$$
on that whole core. For the allowed portions this uses $p/k\lesssim\sqrt{D/k}$ and the boost factors $(k/p)^{1/2},(p/k)^{1/2}$; in the simple-turn layer and forbidden part it uses $S=k^{1/4}\rho^{-1/12}$. The coalescing fixed window supplies the same bounds when $p$ could be too small for that boost. For above-top detunings between the fixed regime and $a_0D$, $p\gtrsim\sqrt k$ and the exact Jost amplitude bound of CP209 applies.

For the energy-normalized selected ray component $A_l$, this gives $|A_l|\lesssim k^{-1/4}$ and $|\partial_x A_l|\lesssim k^{1/4}D^{1/4}$ from the exact equations ($|E-v|\lesssim D$ and $E+v\lesssim k$). For derivatives through six a looser uniform bound is $|\partial_x^r A_l|\lesssim k^{-1/4}(D/h)^r$. Indeed $(k^{-1/4}a,k^{1/4}D^{-1/2}b)$ is uniformly bounded; in $y/h$ both first-order coefficients and their derivatives through order five are $O(D)$ by the quadratic maximum of $w$, giving the stated induction.

For every cell compare the stress with a single nonnegative square weighting all coherent branches by $\sqrt\lambda$, as in CP211. The residual has amplitude-derivative and arithmetic/geometric frequency-defect terms. The core low-low block has derivative density $O(D^{1/4})$ and frequency-defect density $O(D^2/k^{3/2})$. The partner energy width is $O(D)$ and duration $O(h)$, giving $O(D^{7/4}/\sqrt k)$, with the second term smaller for $D\le k^{1/2}$. For an adjacent high branch $a_0D<e\le a_1D$ (fixed sufficiently large $a_1$), use the CP209 six exact boosts and $\lambda=E\pm P_6$. The amplitude is at most $O(k^{-1/4})$, its derivative at most $O(k^{-1/4}/h)$, and its gap to $\lambda_l$ is at most $O(\sqrt{kD})$. With no lower-gap assumption the defect density is $O(D/\sqrt k)$, giving $O(D^{5/2}/k)\le C D^{7/4}/\sqrt k$ after integrating time and partner bandwidth. The derivative term obeys the low-low bound.

For the farther high branch $e_h>a_1D$, $E_h\le Lk$ with fixed $L$, set $d\asymp D/k$, $v_*=d+e_h/k$ and $S_*=v_*/d$. The CP211 elementary $p_0^2-(e_h+D)^2\ge k\Omega e_h$ and relative six-boost error give a gap $\gtrsim k\sqrt{v_*}$ with derivative costs $h^{-1}$. Compared to CP211 core Schur densities (at $u=d$), the low amplitude costs $D^{1/4}$ extra and the derivative term at most a further $D$. Five integrations by parts cost $D/h$ per derivative, yielding the factor $(1+kh\sqrt{v_*}/D)^{-5}\asymp(1+\sqrt{S_*})^{-5}$ since $kh^2\asymp D$. Explicitly the dyadic row bound is
$$
 C D^{1/4}(k d^2 S_*^{7/4}+D\sqrt d\,S_*^{3/4})(1+\sqrt{S_*})^{-5}.
$$
This uses partner volume at most $Ckv_*$ in either orientation. Its sum is $O(D^{9/4}/k+D^{7/4}/\sqrt k)$, which stays within the target. The high/high core block with comparable-to-$k$ energies retains the CP209 bound on the core because $e\ge a_0D$ and its own derivative costs remain $h^{-1}$.

## 5. Outer and arbitrarily high energies

On the outer cells, the common six-boost real phase representation works across $e=0$, with $s\asymp d+e_+/k$, since $d\gtrsim D/k$ with sufficiently large fixed prefactor. The simple-turning bounds above ensure unit-flux amplitudes on either exterior side, CP209 mixed symbol bounds have the same constants, and $ks\gtrsim D\ge1$. For both energies $\le Lk$, CP209's Schur bound $C/(k\sqrt d)$ per outer cell sums to $O(1/\sqrt{kD})$. For both energies $\ge Bk$ use CP210 on the full gate, since its high phase and amplitude definitions agree across the partition. The remaining far pairs $E_l<Bk$, $E_h>Lk$ have high fast and slow gaps $\asymp E_h$ and $\asymp k$ on the fixed compact gate for $L$ large relative to $B$. The CP210 mixed estimate is unchanged on the outer cells. In the core the low-amplitude loss $D^{1/4}$ and five integrations with derivative cost $D/h$ multiply its $k^{-4}h^{-9/2}$ by at most $D^{21/4}$ (the derivative-density factor $1+D/(kh)$ is bounded). This gives $O(D^3/k^{7/4})\le C D^{7/4}/\sqrt k$. Schur controlling the complete residual proves the bound, and CP210's tail form extension plus finite energy estimates gives the finite-energy interpretation. Gates and physical incoming modes are fixed; no high-energy renormalization or source stress has been added.

## 6. Numerical checks and limits

For $M=1$, the replay covers 16 sub-barrier inputs at $k=20,40,80,160$, with depths from 0.65 to 4.690, including depth families proportional to $k^{2/7}$. Both physical incidence channels obey the two weighted chord checks to a maximum relative positive deviation of $1.24\times10^{-16}$ on the sampled intervals. Scaled component envelopes are at most 0.971 and 0.743; the maximum change under simultaneous boundary and integration refinement is $1.19\times10^{-4}$. The physical flux error stays below $9.77\times10^{-15}$ and relative Wronskian drift below $1.71\times10^{-11}$. The deepest fitted transmission probability is about $8.43\times10^{-69}$; the raw outgoing-column difference-of-squares diagnostic fails by up to $6.71\times10^{53}$ even though the normalized invariants pass. These finite-boundary calculations test the new component control and expose why naive unit-flux subtraction is ill conditioned. They do not establish the analytic power law, its sharpness, or an astrophysical source.

The result does not reach energies a fixed fractional amount below the barrier at large angular index while retaining decay. The losses in the power estimate are upper bounds and are not established as necessary. Nothing here identifies a full quantum source with tolerable fluctuations, proves backreaction or formation from regular stellar initial data, or asserts causal sustained expansion.
