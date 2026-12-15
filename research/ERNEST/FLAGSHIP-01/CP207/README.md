---
title: "CP207 | Negative radial Dirac stress at the Schwarzschild photon sphere"
subtitle: "Flagship 01 · double turning point · both unit-flux scattering channels · Issue #14"
author: "Levario Ramirez"
date: "15 December 2026 UTC"
---

## KISS

A real Schwarzschild black hole changes the wave problem. Instead of the simple turning point in flat space, the photon sphere sits at the top of a curved barrier. The wave can become larger there. I normalized the waves to equal incoming flux and kept both scattering channels. For energies in a fixed window around the barrier top, the largest negative contribution per unit incoming energy across a fixed radial section around the photon sphere still falls at least as the inverse square root of the angular index. That is a local result on a fixed background, not a result for a collapsing star.

## 1. Precise object and statement

Use the static Schwarzschild exterior of fixed mass \(M>0\), units \(c=\hbar=G=1\), and \(x=r+2M\log(r/(2M)-1)\), \(f=1-2M/r\). Work in a single angular partial wave \(k=|\kappa|\) of the positive-energy massless Dirac scattering space. Let \(x_0=x(3M)\), \(\Omega=1/(\sqrt{27}M)\). Restrict energy to \(E=k\Omega+e\), \(|e|\le D\), with \(D\) fixed. The two channels are incidence from spatial infinity and incidence from the horizon end of the **stationary exterior scattering problem**. No boundary condition representing matter inside a star is imposed.

Fix \(g\ge0\) bounded independently of \(k\) and a real smooth compactly supported \(\chi(X)\), \(X=\sqrt{k}(x-x_0)/(\sqrt{27}M)\). On either radial null ray \(x(t)=x_c\pm t\) use the affine tangent \(K_\pm=f^{-1}(\partial_t\pm\partial_x)\) normalized to Killing energy one. Let \(P_{\mathrm{top},\pm}=\int g\,\chi^2\,\langle T_{K_\pm K_\pm}\rangle_{\mathbb S^2}\,d\lambda_{\rm aff}\) be the local contribution, and \(H\) the positive Killing energy of the two-channel packet. Then for all sufficiently large \(k\),
\[
 P_{\mathrm{top},\pm}\ \ge\ -C k^{-1/2}H .
\]
There is arbitrary coherent mixing of frequencies and both channels **inside the stated energy window**, on either ray. The spatial gate is not renormalized as the layer shrinks. Moreover, for fixed nonnegative \(g\in C_c^1\) supported at radii in a fixed compact subset of \(r>2M\), the same \(P_\pm\ge-Ck^{-1/2}H\) holds with **no top-layer mask**. Section 5 proves this extension. No claim is made about packets with energies outside the window, optimality, or vacuum stress.

## 2. Exact spinor and double-turning scale

With the usual \(f^{-1/4}r^{-1}\) radial rescaling and a constant spinor rotation, use the radial Hamiltonian
\[
 H_k=-i\sigma_3\partial_x+k w(x)\sigma_1,\qquad
 w=\sqrt f/r,\qquad J=\psi^\dagger\sigma_3\psi .
\]
The massless potential and the partner squares \(k^2w^2\pm k w'\) agree with the Schwarzschild separation of [Cho, gr-qc/0303078 v1, Eq. (14)](https://arxiv.org/pdf/gr-qc/0303078v1#page=4). For the massless form of Eq. (14), a rotation about \(\sigma_1\) sends \(\sigma_3\) to \(\sigma_2\) and \(\sigma_2\) to \(-\sigma_3\); a further sign change of the off-diagonal term for the other parity preserves the current. Expanding the square of \(H_k\) gives \(-\partial_x^2+k^2w^2+k w'\sigma_2\); the two scalar equations cannot be interchanged independently of the first-order spinor. We use the first-order system everywhere. Its stationary generator \(iE\sigma_3+k w\sigma_2\) conserves \(J\) exactly, and \(\psi\mapsto\sigma_1\bar\psi\) exchanges the signs of flux at the same positive energy.

Write \(w^2=(r-2M)/r^3\). Because \(d/dx=f\,d/dr\), at \(3M\) its first derivative is zero and its second is \(-2/(729M^4)\). Thus \(k w=k\Omega-\Omega X^2/2+O_A(k^{-1/2})\) on every bounded \(|X|\le A\). This is a **quadratic** maximum, unlike flat centrifugal turning. In the \(\sigma_1\) eigenbasis put \(\xi=(\psi_1+\psi_2)/\sqrt2=k^{1/4}U\), \(\eta=(\psi_1-\psi_2)/\sqrt2=k^{-1/4}V\). The exact equations are
\[
 U_X=i\frac{\sqrt{27}M}{k}(E+k w)V,\qquad
 V_X=i\sqrt{27}M(E-k w)U .
\]
On each fixed compact \(X\)-interval their limiting system is \(U_X=2iV\), \(V_X=i(\sqrt{27}M e+X^2/2)U\). In particular the limiting scalar equation is \(U_{XX}+(X^2+6\sqrt3 M e)U=0\). This local normal form does not determine scattering normalization by itself.

## 3. Getting the normalization from infinity

Pick \(A\) large enough for the fixed \(D,M\) and the mask. Outside the compact top layer, \(|x-x_0|\ge A\sqrt{27}M/\sqrt{k}\), set \(p(x)=\sqrt{E^2-k^2w^2}>0\), \(2\theta=\operatorname{arctanh}(kw/E)\), \(B=\exp(\theta\sigma_1)\). Since \(B^\dagger\sigma_3B=\sigma_3\), this is a flux-preserving change of basis, not Euclidean normalization. With \(\psi=B e^{i\phi\sigma_3}z\) and \(\phi'=p\), the exact \(z'\) is off-diagonal with entries \(-\theta'e^{\mp2i\phi}\). At each end, \(p-E\) and \(\theta'\) are integrable (\(w=O(x^{-1})\) at \(+\infty\) and exponentially small at the horizon); this defines pure unit-flux outgoing solutions by ordinary Volterra integration for fixed \(k,E\).

An absolute integral of \(|\theta'|\) alone grows with \(k\), so it does not prove the barrier estimate. To use oscillation, let \(G\) be the off-diagonal generator and \(S\) its one-step oscillatory primitive, formed by dividing each entry by \(\mp2ip\); then \(S'=G+R\), where \(\|R\|\lesssim |(\theta'/p)'|\). Put \(z=(I+S)v\). The transformed equation is
\[
 (I+S)v'=(GS-R)v .
\]
In a fixed small neighborhood of the peak with \(y=|x-x_0|\ge A\sqrt{27}M/\sqrt{k}\), exact Taylor bounds and the fixed \(e\)-window give \(p\asymp k y\), \(|\theta'|\lesssim y^{-1}\), \(|\theta''|\lesssim y^{-2}\) and \(|p'/p|\lesssim y^{-1}\). Hence \(\|S\|\lesssim 1/(ky^2)\) and \(\|GS-R\|\lesssim 1/(ky^3)\). Outside that neighborhood \(p\ge c k\), with \(|w'|,|w''|,|w'|^2\) integrable; the pointwise \(S\) and integrated remainder there are \(O(k^{-1})\). The full exterior half-interval bounds are \(\|S\|_\infty+\int\|GS-R\|\,dx\le C/A^2+C/k\). Taking \(A\) larger if necessary, Gronwall gives \(z=O(1)\) at the two entrances to the scaled core, uniformly in \(e\).

At the entrances, \(e^\theta=((E+kw)/(E-kw))^{1/4}\asymp_A k^{1/4}\); the opposite \(\sigma_1\) eigenvector gets \(e^{-\theta}\asymp_A k^{-1/4}\). Thus the exterior unit-outgoing modes have bounded \((U,V)\) data on their respective sides. Integrate the exact scaled equations across the compact core: all coefficients and first derivatives needed here are uniformly bounded in \(X\). It follows that each unit-outgoing mode there has
\[
 \|\psi\|\lesssim k^{1/4},\qquad \|\partial_x\psi\|\lesssim k^{3/4}.
\]
An incoming stationary state is the outgoing mode on the opposite side multiplied by its transmission amplitude, whose modulus is \(\le1\) by the conserved flux; the reflection and transmission relation is obtained by matching the two independent right/left asymptotic channel bases. Both incoming states therefore obey the same two estimates. There is no use of a prescribed near-peak amplitude, or of a reflectionless approximation.

For smooth compactly supported spectral packets, the channel measure is \(dE\) with the usual Fourier factor \(1/\sqrt{2\pi}\). To see this normalization, the above scattering asymptotes are unit incident plane waves of speed one, plus outgoing plane waves and uniformly \(O(1/|x|)\) spinor errors on each end for fixed \(k\) and a compact energy interval. At early time, only the corresponding incoming plane wave in each asymptotic half-line remains there, by Fourier translation; the outgoing asymptote leaves the half-line in this limit. The compact-region remainder vanishes by the Riemann–Lebesgue lemma and dominated convergence, while the asymptotic errors have arbitrarily small \(L^2\) norm beyond a sufficiently large radius. Static Dirac norm conservation then yields the sum of the two incident \(L^2(dE)\) norms. Applying the same argument to the packet with coefficient \(\sqrt{E}\alpha\) gives \(H=\int E(|\alpha_L|^2+|\alpha_R|^2)dE\). This argument uses the scattering subspace and does not assume completeness of some more general field sector.

## 4. From modes to physical null stress

In signature \(+---\), take an orthonormal radial coframe \(\sqrt f\,dt,\sqrt f\,dx\) and radial \(\gamma^0\gamma^1=\sigma_3\). In \(T_{\ell\ell}=(i/2)\bar\Psi\gamma(\ell)\overleftrightarrow{\nabla}_{\ell}\Psi\) with \(\ell=\partial_t\pm\partial_x\), the radial spin connection contributes an anticommutator with the boost generator \(\gamma^0\gamma^1\); this is zero since it anticommutes with both radial gamma matrices. The angular connection one-forms vanish on \(\ell\). The derivative of the real factor \(f^{-1/4}/r\) drops out of the antisymmetrized expression. The remaining spacetime Clifford projection is \(1\mp\sigma_3\) on the radial spinor, times the factor \(\sqrt f\) from \(\gamma(\ell)\); the latter cancels \(f^{-1/2}\) from the quadratic rescaling. Thus the spherical average is a positive constant times \(r^{-2}[-\operatorname{Im}(\bar{\mathcal W}_\pm\dot{\mathcal W}_\pm)]\), where \(\mathcal W_\pm\) is the corresponding projected component of the full packet on the ray and the dot is \(d/dt\). With \(K=f^{-1}\ell\) and \(d\lambda_{\rm aff}=f\,dt\), the gate includes \(g/(f r^2)\), uniformly bounded near \(3M\). This is an affine null stress, not the Dirac probability flux \(J\).

Absorb the real \(\chi(X)\) into the amplitudes, which is equivalent to putting \(\chi^2\) into the stress weight. Divide each stationary component by \(\sqrt E\), so its dephased amplitude on the ray is \(O(k^{-1/4})\), with one time derivative \(O(k^{1/4})\), including the mask derivative. For the resulting form use the positive comparator that weights each amplitude by \(\sqrt E\) before summing frequencies and both channels. The difference kernel consists of a product of amplitude and amplitude derivative, bounded by \(C\), and the frequency defect \((\sqrt{E}-\sqrt{E'})^2/2\) times two amplitudes. The latter is bounded (indeed smaller), because the window has fixed width and \(E\asymp k\). The time support on a crossing radial ray is \(O(k^{-1/2})\) since \(|dx/dt|=1\). The spectral row and column widths are \(2D\) with two channels. Schur's estimate therefore gives the stated \(O(k^{-1/2})\) lower bound. All interference is retained. By continuity the result extends from smooth compactly supported energy packets to the whole stated energy window.

## 5. Fixed-width gate: retaining both exterior phases

The stress integral is local in time. Split its nonnegative weight into three smooth nonnegative pieces: the core of width \(C k^{-1/2}\) and the two exterior pieces, supported at \(y=|x-x_0|\ge c_A k^{-1/2}\) on their corresponding ends. Their transition derivatives are \(O(k^{1/2})\), supported where \(y\asymp k^{-1/2}\). This is a partition of the **measurement weight** applied to the full two-channel wave, not a split of the wavepacket in momentum or deletion of cross terms. The core already has the bound. For the outer parts it suffices to put \(y=|x-x_0|\) in a fixed small neighborhood and \(y\asymp1\) on the rest of the fixed compact gate.

On either side, each physical incoming scattering state is a sum of local Jost branches with coefficients of modulus at most 1; the \(z\)-amplitudes of §3 are bounded uniformly throughout that side. Their first spatial derivatives are \(O(y^{-1})\) by the exact off-diagonal transport equation. Expand the projected component using these two phases. On a ray the local time frequencies are \(E\pm p\) (the grouping exchanges between ray directions). Both are comparable to \(k\) throughout the fixed compact gate: \(w\) is bounded away from zero there and \(E-p=(kw)^2/(E+p)\). The energy-normalized amplitudes \(b_\pm\) and their time derivatives are \(O((ky)^{-1/2})\) and \(O((ky)^{-1/2}y^{-1})\). This uses \(e^\theta=O(y^{-1/2})\) and \(|\theta'|\lesssim1/y\), not rapid absolute differentiation of the oscillatory factors.

For each exterior piece, use the single positive comparator weighting **both** phases and both input channels by the square roots of their local frequencies before forming the square. The amplitude-derivative part of the difference is \(O((k y^2)^{-1})\), with integral \(O(k^{-1/2})\). For a same-branch pair of energies in the fixed band, \(|\partial_E(E\pm p)|\lesssim1/y\) throughout the interval between them. Its frequency defect including the two amplitudes is \(O((k^2y^3)^{-1})\); its time integral is \(O(k^{-1})\).

For an opposite-branch pair, the instantaneous gap is \(\asymp ky\), and its first time derivative is \(O(k)\), since \(p(E)+p(E')\asymp ky\) dominates the fixed \(|E-E'|\). The frequency defect with the two amplitudes is \(O(y)\), with time derivative \(O(1)\); here the positive-frequency denominator is \(O(k)\) and bounded below by \(ck\). Include the smooth weight: its fixed derivative is bounded, and its moving-edge derivative costs \(O(1/y)\) where nonzero. One integration by parts therefore bounds the entire opposite-branch frequency-error kernel by \(C\int (k y)^{-1}\,dt=O(k^{-1}\log k)\). All prefactors are bounded uniformly outside the small neighborhood, where the same calculation uses \(y\asymp1\). There are no boundary terms. Schur over the fixed energy interval and the two input channels, followed by the time-weight partition, yields the fixed-width theorem. This does not make the parabolic approximation outside the turning layer.

## 6. Numerical and falsification controls

The replay checks 20 cases at M=1, angular indices 16, 32, 64, 128 and five fixed detunings. The largest change in transmission under joint boundary and integration refinement is 7.13e-6; all two-channel flux and reciprocity residuals are below 2.62e-10. The largest discrepancy from the inverted parabola is 0.001592 at k=16 and 0.000199 at k=128; the exponent is not inferred from this sample. The rescaled component and radial derivative envelopes are at most 1.159 and 0.425 across both incident channels in the sampled core. The replay matches both unit-flux channels at finite boundaries with the exact first-order radial ODE, changes both domains and step tolerance, then checks the scaled core evolution against the partner-free spinor equations. It compares the transmission to the inverted-parabola reference \(1/(1+\exp(-\pi\,6\sqrt3 M e))\), from the standard [inverted-parabola transmission law, Eqs. (9)–(10)](https://arxiv.org/pdf/1703.04807#page=3), used only as a convention and asymptotic diagnostic. Neither the continuum bound nor its energy normalization assumes the parabolic barrier is globally exact.

The first curved benchmark therefore does not reveal an unsuppressed negative-stress channel in the specified barrier-top energy window, even with a fixed-width radial gate. The remaining tests include off-window energies and their coherent terms, resonant behavior in a *horizonless* configuration rather than this two-ended exterior, and a demonstrably controlled dynamical geometry. No step here self-sources the Schwarzschild metric.

*Disclosure: AI-assisted derivation, computation and editing. No external validation or priority claim.*
