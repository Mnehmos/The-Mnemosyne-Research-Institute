---
title: "CP268: Inward defocusing depends on signed phase, not charge alone"
author: "Levario Ramirez"
date: "16 December 2026"
---

## What changed

**In the most compact tested Dirac model, there was enough phase-rate magnitude to turn inward light in a sign-blind estimate. The actual phase ran the wrong way.** The inward light was converging more strongly when the outgoing slope reached zero. An exact crossing-phase identity accounts for the result in all eleven sourced replays.

A separate flat trace test shows why a simpler sign rule fails: any finite positive frequency floor still permits interference of the wrong sign under Gaussian averaging, even in cases where every two-frequency test passes. The wrong-sign magnitude per normalized trace nevertheless has an exponentially small upper bound at a high floor. This does not establish that a physically prepared collapsing body can realize the trace or turn around.

## Derive both signs on the same inward ray

Use the paired massless classical reduction of CP266–267 with zero torsion. The conformal metric is \(ds^2=e^{2S}(-dt^2+dx^2)+R^2d\Omega^2\). Along \(x=\ell-t\), let \(a\) and \(c\) be the co-propagating and crossing characteristic components, grouped over the independent doublets. Write \(\gamma=e^S/R\), \(n=e^{-2S}(\partial_t-\partial_x)\), \(D=-nR\), and \(Q=2\,\mathrm{Im}(a^\dagger c)\). Dots refer to change along the ray with coordinate \(t\), not at fixed \(x\).

The original spinor stress reduces to
\[
q_-=\rho+p_r-2f=\frac{e^{-2S}}{R^2}
  \left[8\,\mathrm{Im}(c^\dagger\partial_xc)+2\gamma Q\right].
\]
The crossing equation along this ray is \(\dot c=-2\partial_xc+\gamma a\). Because \(\mathrm{Im}(c^\dagger a)=-Q/2\), this gives exactly
\[
q_-=-\frac{4e^{-2S}}{R^2}\mathrm{Im}(c^\dagger\dot c),\quad
D(0)-D(t)=16\pi G\!\int_0^t w\,\mathrm{Im}(c^\dagger\dot c)\,dt,\qquad w=e^{-2S}/R.
\]
The factor follows from \(T_{nn}=e^{-2S}q_-\) and \(d\lambda=e^{2S}dt\). This complements the outgoing angular term in CP267, which depends on the phase of the \emph{co-propagating} amplitude. The two stress tests do not follow from one another.

Let \(A=\int w\|c\|^2dt\), \(J=\int w\|\dot c\|^2dt\). Cauchy–Schwarz gives \(|D(0)-D(t)|\le16\pi G\sqrt{AJ}\). The CP267 causal wedge bounds \(A\) by its crossing charge times \(\max w\), but it does not bound \(J\). On unrestricted traces, a fixed-magnitude \(c(t)=u\,e^{i\omega t}\) keeps \(A\) fixed and increases the signed gain linearly in \(\omega>0\); this formal trace is not claimed to be admissible spherical positive-frequency initial data. The necessary derivative budget for opening when \(A>0\) is \(J\ge D(0)^2/[(16\pi G)^2A]\). Passing that budget is not sufficient: the sign still matters.

## What the sources did

For the finest weak unprojected run at \(t=.9\), the actual gain was \(+1.4547653\times10^{-4}\); the phase result was \(+1.4547234\times10^{-4}\). The largest sign-blind bound for all weak runs over the tested window was 0.82% of the starting inward deficit. In the most compact run, on the same central inward trajectory at outgoing loss, direct geometry gave gain **−0.01980860**, compared with the phase result **−0.01980861**. The sign-blind bound there was \(+0.03157761\), larger than the launch deficit 0.01718698. The derivative budget was 3.38 times the necessary minimum; the failure was the sign, not the absence of raw phase-rate magnitude. It is a descriptive bound on these traces, not a uniform bound over other prepared states.

\newpage

## A positive-frequency floor does not force the Gaussian sign

For a flat crossing trace \(c(t)=\sum_j a_j e^{-i\omega_jt}\), take \(g_\sigma(t)=e^{-t^2/(2\sigma^2)}\). Its usual positive-energy-sign current is \(-\int g_\sigma\,\mathrm{Im}(c^*\dot c)dt\). Dividing by the positive Gaussian integral gives the real symmetric kernel
\[
M_{ij}=\frac{\omega_i+\omega_j}{2}
       \exp\!\left[-\frac{\sigma^2}{2}(\omega_i-\omega_j)^2\right].
\]
Negative values favor inward defocusing in the surrogate. The two-mode determinant is negative exactly when
\[
\log\!\left(1+\frac{(\omega-\nu)^2}{4\omega\nu}\right)>
\sigma^2(\omega-\nu)^2 .
\]
This shows all pairs with floors \(\Omega\ge1/(2\sigma)\) pass; if the floor is smaller, two sufficiently close frequencies just above it fail. This is an exact pair result only.

For many modes, set \(\omega=\Omega+x\), \(\nu=\Omega+y\). Removing positive diagonal factors and an irrelevant factor \(1/2\) leaves \(H=(2\Omega+x+y)\exp(\sigma^2xy)\). On Taylor coefficients of consecutive orders \(k,k+1\), its diagonal entries are \(2\Omega\,\sigma^{2k}/k!\) and \(2\Omega\,\sigma^{2k+2}/(k+1)!\); the off-diagonal entry is \(\sigma^{2k}/k!\). The block determinant is negative as soon as \(k+1>4\Omega^2\sigma^2\). Forward finite differences in each argument extract that block in the zero-step limit. A strictly negative determinant therefore persists for sufficiently small nonzero steps, using only frequencies in any prescribed nonempty finite interval above the floor. Replacing each line by a sufficiently narrow one-sided packet preserves the sign and permits \(L^2\) normalization. No negative frequencies are required.

Six finite matrices were certified using rational exponential series enclosures, including 6, 18 and 38 frequencies at \(\Omega\sigma=1,2,3\). For unit discrete coefficient norm and \(\sigma=1\) the first witnesses at those floors give roughly \(-9.75\times10^{-59}\), \(-3.07\times10^{-190}\) and \(-1.19\times10^{-401}\), respectively. These cancellation-heavy examples demonstrate a sign, not a useful magnitude, and their coefficient normalization is not the continuum trace norm.

## Magnitude still falls rapidly

For a square-integrable trace with no Fourier support below \(\Omega>0\), multiply by \(\sqrt{g_\sigma}\). The derivative of that real factor drops out of the imaginary current. With the unitary Fourier transform, only the negative-frequency leakage of the multiplied trace can contribute to the wrong sign. The kernel for that leakage is \((\sigma/\sqrt{\pi})e^{-\sigma^2(u+\omega)^2}\) for leakage coordinate \(u>0\) and \(\omega\ge\Omega\). The \(u\)-weighted squared Hilbert–Schmidt bound gives
\[
\int g_\sigma\,\mathrm{Im}(c^*\dot c)dt
\ \le\
\|c\|_2^2\,\frac{\sigma^2}{2\pi}
    \int_\Omega^\infty (s-\Omega)^2 e^{-2\sigma^2s^2}ds
\ \le\
\|c\|_2^2\,\frac{e^{-2\sigma^2\Omega^2}}{64\pi\sigma^4\Omega^3}.
\]
This is an upper bound, not a claim of sharp exponential asymptotics. It addresses a prescribed Gaussian trace, not the varying spherical weight or a state-to-trace estimate in dynamical curvature.

\newpage

## Checks and next test

- The original spinor tensors and direct geometry were evaluated independently of the differentiated characteristic amplitudes. All eleven source replays retained the prior launch data and evolved on the same causal collars. Across the most compact meshes the maximum phase-versus-tensor discrepancy decreased from \(7.23\times10^{-9}\) to \(2.84\times10^{-11}\). The finest phase-versus-geometry discrepancy was \(2.23\times10^{-8}\). No sampled near-margin ray improved past its launch inward slope while the outgoing slope was positive, although the weakest negative-stress interval can reduce the accumulated focusing. No run produced two-way expansion.
- The phase-rate magnitude bound is a useful weak-field screen; it was too loose in every near-margin phase. That failure is preserved rather than using the sampled magnitudes to declare an impossibility.
- Exact rational tests verify 1,000 derivative-jet signs and all six finite Gaussian certificates. High-precision recomputation also used the original kernel before diagonal factoring. Cancellation-sensitive example coefficients are diagnostics; use the exact certificate reconstruction, not rounded printed coefficients, to recover the negative sign.
- The phase-interference phenomenon is related to established quantum backflow and quantum inequalities, not a claimed refutation of them. [Eveson, Fewster and Verch](https://arxiv.org/abs/math-ph/0312046) and [Yearsley et al.](https://doi.org/10.1103/PhysRevA.86.042116) provide nearby precedent. This comparison does not establish novelty for the Gaussian trace result. The spherical paired spinor context follows [Ventrella and Choptuik](https://arxiv.org/abs/gr-qc/0304007).
- The next test should bound actual negative-frequency leakage from a curved positive-reference launch into the crossing trace, or compare it against the exact derivative budget before the outgoing deadline. Do not identify a finite-box positive spectral projector with a positive temporal frequency floor on the evolved ray.

This work does not demonstrate matter admissibility in a quantum state, naturally formed collapse reversal, sustained expansion, or geodesic completeness.
