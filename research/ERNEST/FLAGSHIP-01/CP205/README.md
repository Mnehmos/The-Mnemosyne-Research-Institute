---
title: "CP205 | Negative radial stress is suppressed through centrifugal turning"
subtitle: "Flagship 01 · exact regular free Dirac modes · Issue #14"
author: "Levario Ramirez"
date: "15 December 2026 UTC"
---

## KISS

A radial wave grows larger near the point where its angular momentum blocks inward travel. But a passing light ray samples each momentum in that layer for only a short time. In this flat-space model, even allowing many momenta to interfere, the most negative integrated stress per unit energy shrinks at least as \(k^{-1/3}\) for the turning layer and the decaying region below it. Mixing this part with waves safely above the barrier does not evade the bound under a stated gap condition. The intermediate oscillatory range and the self-gravitating problem are still open.

## 1. Setting and results

On either light ray \(r=r_0\pm t\), use the radial, positive-energy, regular free-Dirac modes and spherical-mean normalization of [CP204](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/blob/f00ce7170589820508a324f12f553d61728ca171/research/ERNEST/FLAGSHIP-01/CP204/README.md). Put \(k=|\kappa|\), \(\nu=k+1/2\), \(E_p=\sqrt{m^2+p^2}\), \(F=\sqrt{E_p}\alpha\), and \(H=\|F\|_2^2\). The fixed physical-time gate \(g\ge0\) is bounded, compactly supported where \(0<r_*\le r\le r^*\). Write \(P[W]=\int g[-\operatorname{Im}(\bar W\dot W)]dt\). Fix a smooth cutoff \(0\le\chi\le1\) equal to one for \(y\le B_1\) and zero for \(y\ge B_2>B_1\), with both \(B_j\) finite. Form \(W_L\) by multiplying the **combined regular radial mode** by \(\chi((pr-\nu)/\nu^{1/3})\) before integrating in \(p\); include its time derivative in the stress.

1. For both ray signs, \(P[W_L]\ge-Ck^{-1/3}H\) for arbitrary spectra. In particular, this is an **unmodified physical-sector** bound for spectra satisfying \(p r^*\le\nu+B_1\nu^{1/3}\) throughout: the cutoff is identically one there. No lower momentum cutoff, including at \(m=0\), is imposed.
2. If \(g\in C_c^4\), and an independent unmasked packet \(W_U\) has support \(q r_*\ge(1+\eta)\nu\) for fixed \(\eta>0\), the \(L,U\) cross operator in \(P[W_L+W_U]\) has norm \(O_\eta(k^{-5/6})\) between the energy-normalized input spaces. Take four integrations by parts; there is no imposed upper momentum limit.
3. For a physical two-band state with only the unmodified low support of (1) and the high support of (2), combine these two estimates and CP204 to obtain \(P_\pm/H\ge-C_\eta k^{-1/3}\). This does **not** bound packets in the intermediate range, or allow dropping that range's cross terms in a general state.

All constants are independent of the packet or of \(k\) sufficiently large. The powers are sufficient, not sharp. Claim (1) needs no derivatives of the time gate. It is not a statement about gates whose normalization grows with k as the window shrinks.

## 2. A regular-mode envelope that includes deep decay

Set \(u_l(z)=z j_l(z)=\sqrt{\pi z/2}\,J_{l+1/2}(z)\) and \(z=pr\). Only \(l=k,k-1\) is needed for \(W\); the same estimates hold for any fixed finite number of neighboring orders. [DLMF 10.47.1](https://dlmf.nist.gov/10.47.E1) and [10.47.3](https://dlmf.nist.gov/10.47.E3) give the exact differential equation and normalization. The Airy expansions [DLMF 10.20.4](https://dlmf.nist.gov/10.20.E4) and [10.20.7](https://dlmf.nist.gov/10.20.E7) imply \(|u_l|\lesssim k^{1/6}\) and \(|u_l'|\lesssim k^{-1/6}\) on every fixed-width strip \(|z-\nu|\le C\nu^{1/3}\). The order shift \(l-k\) is fixed and changes the center by only \(O(1)\). For the exponent below this strip, no uniform extension of a compact Airy estimate is assumed:

* The equation is \(u_l''=[l(l+1)/z^2-1]u_l\). The regular small-\(z\) solution starts positive and increasing, and is convex until \(z=\sqrt{l(l+1)}\): a first zero of \(u_l\) or \(u_l'\) there contradicts their positive initial values and \(u_l''\ge0\). For \(z\le z_0=\nu-2\nu^{1/3}\), the bracket is at least \(a^2=c_0^2\nu^{-2/3}\). Integrating the equation with the positive \(\sinh\) Green kernel for \(u''-a^2u\) gives \(u_l(z_0)\ge u_l(z)\cosh(a(z_0-z))\). The endpoint Airy bound then yields \(u_l(z)\lesssim k^{1/6}\exp[-c(\nu-z)/\nu^{1/3}]\).
* Below \(z_0-\nu^{1/3}\), convexity gives \(0<u_l'(z)\le u_l(z+\nu^{1/3})/\nu^{1/3}\); use the compact Airy bounds above this. On \(z\ge\nu/3\), the scaled ODE in \(y=(z-\nu)/\nu^{1/3}\) has coefficient \(\nu^{2/3}(l(l+1)/z^2-1)\) bounded by \(C(1+|y|)\) and bounded derivatives of every fixed positive order. Repeated differentiation of this equation therefore controls \(u_l\)'s higher derivatives by the same exponential with polynomial factors in \(|y|\); absorb each fixed polynomial by reducing \(c\).
* At \(z\le\nu/3\), use convexity \(u_l(z)\le (2z/\nu)u_l(\nu/2)\). The factor \(z/\nu\) removes the potentially singular division by \(\sqrt{E_p}\) at zero mass and momentum. The recurrence \(j_l'=[l j_{l-1}-(l+1)j_{l+1}]/(2l+1)\) from [DLMF 10.51.1](https://dlmf.nist.gov/10.51.E1) bounds any fixed radial derivative by finitely many neighboring orders with bounded coefficients. Their factors \(p^h\) at order \(h\) are absorbed by the exponential in this low region.

The mode convention used in the replay is
\[
 W_\epsilon=C_0\int \alpha(p)e^{-i(E_pt+pr_0)}i^{k-1}
 \big[c_p\,p j_{k-1}(pr)-i\epsilon d_p\,p j_k(pr)\big]\,dp ,
 \quad c_p=\sqrt{\frac{E_p+m}{2E_p}},\quad d_p=\frac{p}{\sqrt{2E_p(E_p+m)}} ,
\]
with \(C_0=1/(\sqrt2\pi)\). Interchanging the radial orders for the other parity leaves the lower-envelope proof unchanged; the high-mode estimates use the two branches of CP204. After removing the time phase \(e^{-iE_pt}\), absorb the constant spectral phases in the input. The Dirac component coefficients are bounded (\(c,d\le1\)). Multiplying the radial modes \(u_l/r\) by \(\chi\) and \(E_p^{-1/2}\) thus gives the exact regular amplitude \(b_L\) satisfying, for \(0\le h\le5\),
\[
 |\partial_t^h b_L(p,t)|\le C_h k^{-1/3+2h/3} \mathcal W(p,t),\qquad
 \mathcal W(p,t)=\exp[-c|pr-\nu|/\nu^{1/3}].
\]
Take \(\chi\in C^5\) for the mixed estimate; \(C^1\) suffices for the one-leg result. At \(z\ge\nu/3\) one has \(p\asymp k\) on the cutoff support, so each time derivative of \(u_l\) or \(\chi\) costs \(O(k^{2/3})\). At \(z<\nu/3\) the preceding estimates give a polynomial in \(k\) times an exponential; shrink \(c\) once for the finite set of derivatives. This treats both directions since \(|\dot r|=1\).

## 3. Positive comparison and the small crossing time

Use \(Q_L=\int g|\int \sqrt{E_p}\,b_L F e^{-iE_pt}dp|^2dt\). Before integration the difference \(P-Q_L\) has a Hermitian amplitude-derivative part bounded by \(C\mathcal W(p,t)\mathcal W(q,t)\) since \(k^{-1/3}k^{1/3}=1\). The other term has the factor \((\sqrt{E_p}-\sqrt{E_q})^2/2\le |p-q|/2\) times the product of the two amplitudes. Since \(r_*|p-q|\le |pr-\nu|+|qr-\nu|\), that term obeys the same exponential bound with a possibly smaller exponent (indeed a factor \(k^{-1/3}\) remains).

Uniformly in \(t\), the exponential column has \(\int\mathcal W(q,t)dq=O(k^{1/3})\). Uniformly in \(p\), \(\int_{\mathrm{supp}\,g}\mathcal W(p,t)\,dt=O(k^{-2/3})\): for \(p\ge c_*k\) substitute \(pr(t)-\nu\) with derivative of magnitude \(p\), and for smaller \(p\) pick \(c_*>0\) so small that \(pr(t)\le\nu/2\) throughout, making the integral exponentially small. The row integral and symmetric column integral of the error are \(O(k^{-1/3})\). Schur's bound proves (1) without using any oscillatory cancellation. \(Q_L\) is itself bounded on \(L^2(dp)\) for fixed \(k\), because \(p\lesssim k\) on the cutoff support; the stress extends continuously from smooth compact spectra.

## 4. Mixed packets with a fixed upper margin

At any time on the overlap of the cutoff and \(q r_*\ge(1+\eta)\nu\), split the upper packet into CP204's exact fast and slow legs, local frequencies \(\lambda_{f,s}=E_q\pm q/w_k(qr)\). Their energy-normalized amplitudes, including fixed time derivatives, are \(O_\eta(q^{-1/2})\) and \(O_\eta(kq^{-3/2})\) in the original \(q\) coordinate. All time derivatives of their frequencies of positive order are \(O_\eta(q)\) and \(O_\eta(k^2/q)\). These follow directly from CP204's symbol estimates at fixed margin (before applying its reciprocal-coordinate Jacobian).

The fast gap \(\lambda_f-E_p\gtrsim_\eta q\) follows from \(p\le(\nu+B_2\nu^{1/3})/r\) and \(q\ge(1+\eta)\nu/r\). For the slow gap, at each time its monotonicity on \(q\ge(1+\eta)\nu/r\) and \(w\le(1-k(k+1)/(qr)^2)^{-1/2}\) give
\[
 \lambda_s(q)\le (\nu/r)\,[1+\eta-\sqrt{(1+\eta)^2-1}]+O_\eta(k^{-1}).
\]
The bracket is less than 1. Use a fixed smooth function of \(pr/\nu\) to restrict this comparison to \(pr/\nu\ge1-\theta\), for small fixed \(\theta(\eta)>0\) with the bracket below \(1-\theta\). Its complement is exponentially small in \(k^{2/3}\) and requires no phase separation for the slow leg, whose \(q^{-3/2}\) tail is square integrable. The fast comparison covers the entire low cutoff without that split.

On the separated supports, differentiated inverse gaps have the same \(O_\eta(q^{-1})\) or \(O_\eta(k^{-1})\) bounds because each fixed time derivative of a phase gap is at most the corresponding frequency scale. The upper and masked-lower stress amplitudes cost at most \(k^{2/3}\) per derivative up to four. Before integration their order-zero bounds are \(C_\eta k^{-1/3} q^{1/2}\mathcal W\) (fast) and \(C_\eta k^{5/3}q^{-3/2}\mathcal W\) (slow), including the two terms from differentiating the amplitudes. For example the slow frequency is \(O(k)\), making its carrier contribution \(k\cdot k^{-1/3}\cdot k q^{-3/2}\). Four integrations by parts and the time integral of the exponential give kernel bounds \(C_\eta k^{5/3}q^{-7/2}\) and \(C_\eta k^{-1/3}q^{-3/2}\). The low support has \(p\)-length \(O(k)\), the high support begins at \(q\gtrsim k\). Both Hilbert--Schmidt norms are \(O_\eta(k^{-5/6})\). The exponentially small slow complement has smaller norm by the same absolute integration with the low-momentum exponential. This proves (2), and (3) follows by the bound on the mixed quadratic form and the orthogonal energy norm of the two separated inputs.

## 5. Numerical checks and open boundary

The replay evaluates exact spherical Bessel functions and their derivatives, compares transition profiles with the leading Airy terms, and integrates finite energy-orthonormal momentum bump matrices on both rays. It retains the moving-cutoff derivative and compares the masked forms with an unmodified low-spectrum case. It also computes the actual mixed block for a fixed gap at finite upper numerical cutoff. The certificate checks 12 exact cutoff-edge values and derivatives, and 21 rational profile points. Independent cylindrical and spherical implementations agree to 4.92e-16 in the sampled functions and derivatives. Joint time and momentum refinement changes the 40 low-sector matrix diagnostics by at most 6.07e-15; the smallest sampled eigenvalue is -6.855e-06. The eight separated mixed blocks, checked across both rays for k=64 to 512, refine within 6.10e-19. Their sampled norms range from 1.535e-06 to 1.175e-04. The maximum relative derivative-control difference is 6.46e-09. These calculations only test signs, conventions, and convergence. They do not set the continuum constants, establish optimal powers, or prove all eigenvalues nonnegative.

The outstanding mathematical task is to cover the *intermediate oscillatory band* from a few Airy widths above turning out to the shrinking safe margin of CP204 and control its full coherent coupling. The physical gaps remain substantial: flat free propagation supplies no self-consistent matter dynamics, fluctuation control, or evidence that a stellar collapse reverses.

*Disclosure: AI-assisted derivation, computation and editing. No independent external validation or priority claim.*
