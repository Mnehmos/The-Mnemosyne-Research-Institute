---
title: "CP213 | Forbidden-region attenuation sharpens the coherent null-stress bound"
author: "Levario Ramirez"
---

## Plain-language result

The previous calculation bounded a Dirac wave inside a photon-sphere barrier by its sizes at the two edges. The stronger result is that an incoming wave fades into the forbidden region from each edge at a rate set by the local tunneling momentum. The fading leaves less room for different frequencies to interfere. In the fixed black-hole model this lets the below-barrier frequency range grow faster while the bound on negative stress still decreases. It does not establish a stellar bounce.

## 1. Result and scope

Use the fixed Schwarzschild exterior, $f=1-2M/r$, tortoise radius $x$, $w=\sqrt f/r$ and $\Omega=\max w$ at $x_0=x(3M)$. In fixed units let $1\le D\le k^{1/2}$, $k$ sufficiently large, and take the two exact unit incoming flux channels of the massless positive-energy Dirac partial wave at angular index $k$. The one coherent packet has support $E\ge k\Omega-D$ and energy $H=\int E(|\alpha_L|^2+|\alpha_R|^2)dE$. Then for each fixed nonnegative compact $C^5$ affine radial gate supported strictly in the exterior,
$$
 P_\pm\ge -C\,D^{3/2} k^{-1/2} H .
$$
$C$ depends on fixed geometry and gates, not $D,k$ or any ultraviolet ceiling. This improves CP212's loss $D^{7/4}$ and gives decay for $D=o(k^{1/3})$, versus $o(k^{2/7})$ before. For example the range $D=k^{0.30}$ now has a decaying estimate. The exponent is not known to be sharp. No full quantized matter, gravitational backreaction, or dynamical-collapse conclusion follows.

## 2. One action for two exact scalar equations

Use [Cho v1 Eq. (14)](https://arxiv.org/pdf/gr-qc/0303078v1#page=4) in the CP212 rotated first-order form. Put $v=kw$, $a=(\psi_1+\psi_2)/\sqrt2$, $b=(\psi_1-\psi_2)/\sqrt2$; then $a'=i(E+v)b$, $b'=i(E-v)a$. For $x_-<x<x_+$ where $v>E$, set $\kappa=\sqrt{v^2-E^2}$, and use CP212's separately weighted coordinates $s'=E+v$, $t'=v-E$. The exact scalar equations are $a_{ss}=q_a a$, $b_{tt}=q_b b$ with $q_a=(v-E)/(v+E)$ and $q_b=q_a^{-1}$. If $\Phi'(x)=\kappa(x)$, then $\Phi_s=\xi_a=\sqrt{q_a}$ and $\Phi_t=\xi_b=\sqrt{q_b}$. In their respective coordinates the relative derivative obeys the **same** identity:
$$
   \frac{|\partial_s\xi_a|}{\xi_a^2}
   =\frac{|\partial_t\xi_b|}{\xi_b^2}
   =\frac{E\,|v'|}{\kappa^3}\,.
$$
Thus the difference of weighted radial coordinates does not require different actions. This is a local one-dimensional comparison, not an application of an eigenfunction theorem. The action is related to the classical forbidden-region distance in [Agmon's original treatment](https://press.princeton.edu/books/ebook/9781400853076/lectures-on-exponential-decay-of-solutions-of-second-order-elliptic-0).

Fix $0<\gamma<1$. At large deficit $\rho=k\Omega-E$ (still $\rho\le D$), let $\ell=k^{-1/2}\rho^{-1/6}$ and trim $R\ell$ from each turn. Write $L=x_-+R\ell$, $U=x_+-R\ell$. For sufficiently large fixed $R$ and then sufficiently large $\rho$, $L<U$. With $\delta$ the nearer turning distance, $\kappa^2\asymp k^{3/2}\rho^{1/2}\delta$ across the forbidden interval: $v-E$ is comparable to $k(x-x_-)(x_+-x)$ by the uniform negative second derivative near the nondegenerate peak, and the turning separation is $\asymp\sqrt{\rho/k}$. This factor estimate follows by interpolating $v-E$ between its two zeros and comparing its second derivative to constants of order $-k$. Also $|v'|\lesssim\sqrt{k\rho}$. Hence the common derivative ratio is $O((\ell/\delta)^{3/2})$. Choose $R$ so it is at most $(1-\gamma^2)/\gamma$ on the trimmed interval.

For either scalar radial coordinate $z=s$ or $t$, let $q$ denote its positive coefficient and $\xi=\sqrt q$. The left and right action profiles
$$
 f_L=e^{-\gamma\int_L^x\kappa\,dx},\qquad
 f_U=e^{-\gamma\int_x^U\kappa\,dx}
$$
satisfy $(\partial_z^2-q) f_{L,U}\le0$, by the derivative ratio and the terms $(\gamma^2-1)\xi^2\mp\gamma\partial_z\xi$. For a complex component $c=a$ or $b$, each real projection $\Re(e^{-i\phi}c)$ satisfies the same real scalar equation. Compare at both ends to $|c(L)|f_L+|c(U)|f_U$, apply the maximum principle to every projection, and take the phase that aligns at the point. This bounds the modulus, without needing to differentiate it at zeros.

CP212 controls the actual incoming-mode envelopes at both turns; the same upper bounds hold at $L,U$ by convexity. They are $C\sqrt{k\ell}$ and $C/\sqrt{k\ell}$ for $a,b$. The removed action is $O(R^{3/2})$ per end, independent of $k,\rho$, so the same two-sided result holds with the action integrals to the true turns, increasing $C_\gamma$. The trimmed-off layers obey it by the original envelope and bounded missing action. For a point at nearer turning distance $\delta$, both action integrals are at least $c(\delta/\ell)^{3/2}$. The forbidden spatial envelopes therefore have integrable thickness $O(\ell)$, not $O(\sqrt{\rho/k})$. Fixed small $\rho$ is handled by the CP207 coalescing core, not by extrapolating the simple-turn argument through merging turns.

## 3. Integrated amplitudes in the growing core

Use the CP212 time partition and core duration $O(h)$ with $h\asymp\sqrt{D/k}$. For low modes $-D\le E-k\Omega\le a_0D$ (fixed large $a_0$) take the exact unphased spatial component times $e^{-iEt}$, frequency $\lambda_l=E$. The projected component after energy weighting by $E^{-1/2}$ is $A_l$. The old pointwise estimates remain: $|A_l|\lesssim k^{-1/4}$, $|A_l'|\lesssim k^{1/4}D^{1/4}$. The new bound is
$$
  \int_{\rm core}|\partial_x^r A_l|\,dx
       \ \lesssim\ k^{-3/4}D^{1/4}(D/h)^r,\qquad 0\le r\le6.
$$

For $r=0$, a forbidden or simple-turning layer contributes $O(\ell^{3/2})$ or less after energy normalization. In the nearby allowed portion at distance $z$ from a simple turn outside the layer, CP212 has $|A_l|\lesssim p^{-1/2}$ with $p\asymp z^{1/2}\ell^{-3/2}$. Its integral up to $y_\rho\asymp\sqrt{\rho/k}$ is $O(\ell^{3/4}y_\rho^{3/4})=O(k^{-3/4}\rho^{1/4})$. Farther out, $p\asymp k|x-x_0|$ gives $O(k^{-1/2}h^{1/2})=O(k^{-3/4}D^{1/4})$. Above the barrier the latter integral bound follows from $p\gtrsim k|x-x_0|$ and flux-normalized amplitudes (CP209); the fixed coalescing core contributes $O(k^{-3/4})$ by CP207. These estimates in fact bound $k^{-1/2}\int |a|dx$ and the integral of $|b|$ separately. For derivatives, the balanced vector $(k^{-1/4}a,k^{1/4}D^{-1/2}b)$ has $L^1_x$ size $O(k^{-1/2}D^{1/4})$: for $b$ use its CP212 upper envelope $k^{-1/4}D^{1/4}$ over the core. In scaled coordinate $y/h$, its first-order coefficients and derivatives through order five are $O(D)$. Differentiating the ODE repeatedly bounds each derivative pointwise by $C_rD^r$ times the undifferentiated vector norm, then integrate. The conversion back to the energy-weighted selected component costs at most $Ck^{-1/4}$ since $D\le k^{1/2}$. No spectral derivative of scattering coefficients is used.

## 4. Coherent bounds, including the tail

As in CP211/212, comparator squares use all phases and both incoming channels at once, weighting each by $\sqrt\lambda$ within a nonnegative time cell. For two low modes in the core, the derivative part of a residual kernel entry is bounded by one $L^1$ amplitude and one sup derivative, $O(k^{-1/2}D^{1/2})$. Integrating partner bandwidth $O(D)$ gives $O(D^{3/2}/\sqrt{k})$ in either orientation. The defect part uses $|\lambda_i-\lambda_j|\lesssim D$ and frequencies $\asymp k$, giving after time and bandwidth $O(D^{13/4}/k^2)$, smaller on the stated range.

For adjacent high modes $a_0D<e\le a_1D$ (fixed $a_1$), the CP209 exact boosts give $|A_h|\lesssim k^{-1/4}D^{-1/4}$ and derivative cost $h^{-1}$; $\int|A_h|\lesssim k^{-3/4}D^{1/4}$. A gap lower bound is not used. The defect is $O(D)$ because the frequency difference can be $O(\sqrt{kD})$ and both frequencies are $\asymp k$. The mixed defect rows are $O(D^2/k)$ and derivative rows at most $O(D^{3/2}/\sqrt k)$.

For the farther but comparable-to-$k$ high side, $e_h>a_1D$ and $E_h\le L_0k$ for fixed $L_0$, define $d\asymp D/k$, $v_*=d+e_h/k$ and $S=v_*/d$. CP211's core momentum comparison gives gap $\gtrsim k\sqrt{v_*}$ and relative time-derivative costs $h^{-1}$. The new $L^1$ bounds replace CP212's low amplitude times cell duration by $h\, k^{-1/2}d^{-1/4}$, including for derivatives (retain the $D/h$ derivative cost). Five integrations by parts may put all derivatives on the low amplitude. Their uniform factor is $(1+h k\sqrt{v_*}/D)^{-5}\asymp(1+\sqrt S)^{-5}$. The CP212 dyadic partner-volume calculation, now without the extra $D^{1/4}$, gives
$$
 C(kd^2 S^{7/4}+D\sqrt d\,S^{3/4})(1+\sqrt S)^{-5}.
$$
It is summable in both row directions. The total $O(D^2/k+D^{3/2}/\sqrt k)$ is within the new bound. For core high/high with both energies comparable to $k$, the CP209 residual bound is unchanged.

Outside the core, real phases on common dyadic gates give the unchanged CP209/212 residual sum $O(1/\sqrt{kD})$. The pure high block $E_i,E_j\ge Bk$ keeps the CP210 full-gate $O(1/k)$ bound since the high representation agrees across cells. In the remaining distant rectangles $E_l<Bk$, $E_h>L_0 k$, the fast and slow phase gaps are $\asymp E_h$ and $\asymp k$. The CP210 and CP212 calculation has no extra integrated low amplitude loss now: five derivatives cost at most $D^5$ relative to the original core cell estimate $k^{-4}h^{-9/2}$, and the derivative-density relative factor $1+D/(kh)$ is bounded. Thus the core cross bound is $O(D^{11/4}k^{-7/4})$, at most the claimed loss. The outer cross bounds are unchanged. These are Schur estimates for separate rectangles of one residual kernel, not separate assumptions of positivity. The CP210 high-energy form extension and bounded finite-band comparison carry over. Both radial forms are bounded with the same coherent input.

## 5. Evidence and limits

For $M=1$, 12 two-channel, finite-boundary tests used $k=96,192,384$ and deficits 1.15–14.501. All prescribed central 70%-interval tests qualified at $\gamma=0.8$: the sampled common derivative ratio was at most 0.181, below the allowed 0.45, and both component envelopes held. Truncated action lengths were 15.29–201.21. At the center, the component amplitudes relative to their truncated-interval maxima were no greater than $6.30\times10^{-4}$; the largest exponential-envelope allowance there was $2.42\times10^{-3}$. The full forbidden amplitude integrals divided by their CP212 turning amplitude and $\ell$ reached at most 4.463 and 4.056. Normalized physical flux and relative Wronskian errors were below $1.25\times10^{-14}$ and $4.75\times10^{-12}$; the scaled envelope changed by at most $4.92\times10^{-7}$ under refinement. The smallest sampled transmission probability was $7.27\times10^{-213}$; raw outgoing-column flux subtraction was ill conditioned while physically normalized diagnostics passed. These controls test the exact two-sided comparator in finite numerical settings, not the coherent continuum rate itself.

The computation tests actual normalized modes in their finite-boundary approximation, not a connection coefficient fitted to the data. The analytic comparison does not presume that every sampled central interval has sufficient derivative margin. Deeper fixed-fraction sub-barrier energies, possible sharper action prefactors, optimization of the coherent exponent, massive fermions, pair terms and coupled stellar dynamics remain separate. Nothing here demonstrates sustained expansion or removes a singularity theorem.
