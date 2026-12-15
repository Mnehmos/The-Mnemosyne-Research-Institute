---
title: "CP220 | Infinity-only incidence restores the floorless Schwarzschild stress bound"
author: Levario Ramirez
---

## Plain-language result

**Where the waves come from matters.** In the fixed Schwarzschild model, the counterexample at zero energy floor needs an independent wave coming from the past-horizon side. If we allow waves to come in only from far away, the energy-relative negative-stress bound holds again, with neither a lower nor an upper energy cutoff. Particle number gives a second way to control the original two-channel problem: increasing the number at fixed energy weakens the bound only logarithmically. A regular collapsing star is time-dependent, so neither statement by itself decides whether it can reverse collapse.

## 1. Statements and originating claim

Let \(x=r_*\), \(w=\sqrt{1-2M/r}/r\), \(v=kw\), with fixed Schwarzschild mass \(M>0\), angular index \(k\), and free massless positive-frequency Dirac modes. The two unit incoming flux channels are labeled \(L\) (horizon end \(x=-\infty\)) and \(R\) (infinity end \(x=+\infty\)). The real physical stress forms \(P_\nu\), \(\nu=\pm1\), are the fixed nonnegative compact \(C^5\) affine exterior radial gates in [CP210](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/231), not the positive comparison squares. Write \(H=\int_0^\infty E (|\alpha_L|^2+|\alpha_R|^2)dE\), \(N=\int_0^\infty (|\alpha_L|^2+|\alpha_R|^2)dE\). The same input is used for both rays.

For sufficiently large \(k\), if \(\alpha_L=0\), then
\[
 P_\nu\ge -Ck^{-1/3}H
\]
for arbitrary coherent positive-frequency data in the energy-form domain, **with no spectral cutoff at either end**. Constants may depend on \(M\) and the two fixed gates but not on \(k\). For the full two-channel model at finite \(H>0,N\), there are \(c,a,C>0\) and a fixed polynomial bound \(k^A\) such that
\[
 \frac{P_\nu}{H}\ \ge\ -Ck^{-1/3}
  -Ck^A e^{-ck}(1+\sqrt{\mathcal L})
  -Ck^A e^{-2ck}(1+\mathcal L),\qquad
 \mathcal L=\log_+(a k N/H).
\]
Furthermore, for each fixed sufficiently large \(k\), the sharp growth of the worst negative ratio under \(N/H\le R\) as \(R\to\infty\) has order \(\Theta_k(\sqrt{\log R})\), in the same fixed energy units. The large-\(k\) exponential estimate and the fixed-\(k\) sharp law are different statements. The two-channel counterexample with no number restriction ([CP219, §§2–4](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/blob/cdd269694a90ab4afe4252abcd57578aec7db6dc/research/ERNEST/FLAGSHIP-01/CP219/README.md#2-incoming-modes-at-the-threshold)) is the exact originating result whose channel hypothesis is changed here. Neither result refutes a published scattering or decay theorem.

## 2. An energy-uniform horizon anchor

Use the first-order system \(\psi'=iE\sigma_3\psi+v\sigma_2\psi\) from [Cho, Eq. (14)](https://arxiv.org/pdf/gr-qc/0303078v1#page=4) and the unit incoming convention in CP219. Set
\[
 S(x)=\int_{-\infty}^x v(y)dy=2k\operatorname{artanh}\sqrt{1-2M/r}.
\]
The static decaying component is already known: [Smoller and Xie, Eq. (1.14)](https://arxiv.org/pdf/1104.2772#page=4) gives the same \(e^{-S}\) in the reduced wave system, and their §7 treats threshold Jost coefficients. Here we use the action to place a normalization anchor \(x_k\) at \(S=1\), not at a fixed radius where a threshold comparison constant could grow exponentially. In \(s=S(x)>0\),
\[
 r=M[1+\cosh(s/k)],\qquad
 \frac{dx}{ds}=\frac{M}{k}\big[\sinh(s/k)+2\coth(s/(2k))\big].
\]
Thus \(dx/ds\le C M(1/s+e^{s/k}/k)\). Two moment bounds, uniform in \(k\ge2\), follow:
\[
 \int_{-\infty}^{x_k}(x_k-y)v(y)dy=\int_0^1 s\,\frac{dx}{ds}ds\le C_M,\qquad
 \int_{x_k}^{\infty} e^{1-S(y)}dy\le C_M .
\]
The first is by interchanging the length and \(S\) integrals; the second integrates \(\exp(1-s)(1/s+e^{s/k}/k)\).

Let \(J_-\) be the exact horizon-outgoing mode, \(J_-(E,x)\sim e^{-iEx}e_2\) at \(x=-\infty\). For \(y\le x_k\) remove the free diagonal phase with base point \(x_k\) and multiply by the scalar \(e^{i E x_k}\). The resulting solution has initial column \(e_2\) at \(-\infty\) and a transformed potential of matrix norm \(v\). Its difference from the \(E=0\) transformed potential is at most \(2|E|(x_k-y)v\). Grönwall, \(\int_{-\infty}^{x_k}v=1\), and the first moment show
\[
 \|e^{iEx_k}J_-(E,x_k)-e^{\sigma_2}e_2\|\le C_M |E|.
\]
The \(\sigma_2=+1\) projection of the static column has norm \(e/\sqrt2\), so the same projected magnitude is bounded below for all \(0<E<E_0(M)\), uniformly in \(k\). Anchoring the free phase is necessary: the unanchored phase at \(x_k\) can move with \(k\), but its scalar modulus is irrelevant.

## 3. Local amplitude for waves incident only from infinity

For small \(0<E<E_0\) and large \(k\), \(x_k\) lies inside the barrier (indeed \(v(x_k)\to1/(4M)\)). Let \(X_E\) be the outer turning point. The right-incidence physical solution equals \(\mathcal T_R(E)J_-(E)\) near the horizon and hence by exact continuation everywhere. Both physical incident modes satisfy the polynomial envelope \(C(1+k)\) through the forbidden interval by [CP218, §3](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/blob/653835155759abadeb2272eab3978d3f134e6cd1/research/ERNEST/FLAGSHIP-01/CP218/README.md#3-a-different-estimate-below-a-fixed-fraction); this uses flux normalization, monotone allowed transfer and scalar maximum principles. In the constant basis \((1,-i),(1,i)\), the growing coefficient \(c_g\) of the right-incidence physical mode therefore obeys the exact identity
\[
 c_g(x_k)=e^{1-S(X_E)}c_g(X_E)
      -iE\int_{x_k}^{X_E} e^{1-S(y)}c_d(y)\,dy.
\]
At the far turn \(r_E\gtrsim k/E\), and \(e^{-S(X_E)}=[(1-\sqrt{1-2M/r_E})/(1+\sqrt{1-2M/r_E})]^k\le(C_M E/k)^k\). The uniform convolution in §2 gives \(|c_g(x_k)|\le C_M (1+k)E\). Divide by the nonzero magnitude of the growing projection of \(J_-(E,x_k)\) to obtain \(|\mathcal T_R|\le C_M(1+k)E\) uniformly. This is not a sharp low-energy greybody law. For conventional transmission calculations see [Unruh](https://doi.org/10.1103/PhysRevD.14.3251) and [Cho–Lin](https://arxiv.org/abs/gr-qc/0411090). Small transmission alone would not quantify the local field; it must be combined with propagation to the stated observation window.

On a fixed exterior gate and collar, the horizon mode propagated from \(S=1\) has polynomial derivative factors times \(e^{C_0 k}\). Indeed the free part \(iE\sigma_3\) is skew-Hermitian, and \(\int_{x_k}^x v = S(x)-1\le C_0 k\); derivatives come from the exact stationary equation and smooth compact geometry. For every soft \(E\le a k\), with \(a>0\) fixed small enough that the collar lies well inside the barrier, CP218 already gives the exponentially small local amplitude and finitely many derivatives for both channels. Thus for right incidence alone a common unweighted soft envelope on both gates is
\[
 A_R(E)\le Ck^A e^{-ck}\quad(0<E\le ak),\qquad
 A_R(E)\le Ck^A E e^{C_0 k}\quad(0<E\le E_0).
\]
Use the minimum on their overlap. Splitting the energy integral at \(e^{-(C_0+c)k}\) yields
\[
 \int_0^{ak}\frac{A_R(E)^2}{E}\,dE
  \le C k^{2A} e^{-2ck}(1+k+\log_+ k).
\]
The near-zero factor \(E\) is what removes the logarithmic divergence; this integral would not converge for a nonvanishing threshold. The measured current in the scattering step, the local stress kernel, and the energy spectral weight are separate quantities.

## 4. Full spectral join and number constraint

For right-only data put \(\beta(E)=\sqrt E\,\alpha_R(E)\). The soft-soft physical stress terms have Hilbert-Schmidt norm bounded by a constant times the integral in §3 because each time derivative of a soft mode was included in \(A_R\) up to powers of \(k\). The mixed finite-frequency partner up to \(C_1 k\) costs at most a polynomial times the square root of that integral. For \(V=E_h>C_1k\), CP218 §4 applies to the physical soft-hard kernel: slow projected partner \(O(kV^{-3/2})\) needs no slow gap and is square integrable; fast \(O(V^{1/2})\) in the stress density gives \(O(V^{-5/2})\) after three integrations by parts against the compact gate. Only polynomial factors and finitely many soft derivatives are needed. These bounds control both orientations of every mixed term. The \(E\ge a k\) hard block is bounded below by \(-C_H k^{-1/3}H\) from [CP218](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/239), with exact phases for arbitrary allowed incident channels. Exponential remainder terms can be absorbed into the polynomial bound. The decomposition initially holds for smooth compact energy packets, then extends by continuity in energy norm using the hard-block form extension and the bounded joins.

For two channels let \(\alpha(E)=(\alpha_L,\alpha_R)\) and \(I=\int_0^{ak}\|\alpha(E)\|\,dE\). Divide at \(\min(ak,H/N)\) and use ordinary and energy-weighted Cauchy–Schwarz on the two intervals, respectively. This gives \(I\le\sqrt H(1+\sqrt{\mathcal L})\), including \(H/N\ge ak\) where no upper soft interval remains. The unweighted exponential local estimate makes the two-soft and mixed joins no larger in magnitude than \(C k^A e^{-2ck} I^2\) and \(C k^A e^{-ck} I\sqrt H\), yielding the uniform displayed two-resource estimate. Replacing the soft square bound at fixed \(k\) by the exact threshold cancellation \(K(E,E')=O_k(E+E')\) from CP219 gives \(O_k(I\sqrt H)\) for the two-soft term as well: the other factor is \(\int_0^{ak} E\|\alpha(E)\|dE\le C_k\sqrt H\). The hard and mixed estimates then give \(O_k(1+\sqrt{\log R})\). For the matching lower growth, choose the CP219 witness with \(\eta\) of order \(1/R\) in fixed units; \(N/H\asymp1/[\eta\log(1/\eta)]\le R\) for large \(R\), and \(P_\nu/H\lesssim-c_{\nu,k}\sqrt{\log R}\) simultaneously. This does not bound absolute stress independently of the resources.

## 5. What this does and does not say about collapse

The restriction \(\alpha_L=0\) is a condition on past scattering data in an *eternal fixed exterior*. It does not set outgoing waves to zero: reflection and transmission of the \(R\)-channel wave remain in the solution. It is also not a justified substitute for Cauchy evolution from a regular stellar center. A star can reflect or create outgoing components, and changing its geometry changes the meaning of positive Killing frequency. [Ma and Zhang](https://arxiv.org/abs/2008.11429) establish decay with different Cauchy-data norms for the fixed Dirac system; those are not the gate integral divided by the first spectral energy moment. A useful next control is to test the same infrared condition for a regular-center static interior matched to the exterior, with physical boundary/domain conditions, before introducing a time-dependent boundary or backreaction.

## 6. Computational checks

The replay checks the two exact action-coordinate moments, phase-anchored horizon projection up to large angular indices, and finite-boundary two-ended first-order scattering with independent boundary/tolerance runs. It compares logarithmic-energy weighted \(C^1\) shell integrals for right versus horizon incidence; the log normalization retains tiny transmissions instead of interpreting underflow as zero. These tests audit normalization and the channel split, not an integral to exact zero or an observation of gravitational collapse.

For \(M=1\), the tested anchor indices range from 2 to 16,384. The maximum first moment is 4.114 and maximum growing-entry convolution is 3.271, with the smallest \(|c_g|\) of the phase-anchored auxiliary horizon mode 1.3245 over 32 \((k,E)\) points (\(E=0,0.002,0.010,0.030\)); changing horizon truncation and tolerance alters these projection checks by at most \(7.05\times10^{-12}\). The full two-ended finite-boundary solver tests nine positive energies from 0.016 to \(1.6\times10^{-6}\) at \(k=2,4,8,16\). The worst change in the right local log amplitude with changed outer boundaries and ODE tolerances is \(6.18\times10^{-7}\), and the largest physical flux residual is \(6.48\times10^{-16}\). The smallest tested log10 transmission probability is −229.07. The last/first logarithmic-energy shell contribution ratio for the infinity-incidence envelope is at most \(8.43\times10^{-15}\); the same ratio for horizon incidence is 0.968–0.969. In the rejected close-boundary pilot, conservative flow errors looked good but transmittance/log amplitude failed refinement. The remedy was a farther asymptotic boundary, not a looser tolerance. The no-floor conclusion is analytical, not an extrapolation of these finite shell ratios.
