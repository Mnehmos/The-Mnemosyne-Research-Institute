---
title: "CP221 | A regular stellar center suppresses the low-energy Dirac modes"
author: Levario Ramirez
---

## Plain-language result

Replacing the eternal black-hole boundary with a regular stellar center changes the result in a useful way: **waves with very low energy fade to zero on a fixed exterior measurement window**. The suppression is stronger at higher angular momentum. An artificial reflecting wall can weaken it by supporting an exact zero-energy mode, but that wall is not equivalent to a regular center. This is a result for a static star; it does not show what happens when the star collapses.

## 1. Setup, statement and source

Fix a regular, static spherically symmetric star matched at \(r=R>2M\) to Schwarzschild, with no thin shell, smooth positive lapse \(\alpha\), radial factor \(a\), and \(\alpha(0)>0\), \(a(0)=1\). Set \(dx/dr=a/\alpha\) with \(x=0\) at the center, and normalize time to Schwarzschild time at infinity. For neutral, minimal, free massless Dirac modes at angular index \(k\ge1\), write \(W=\alpha/r\), \(v=kW>0\). In the rescaled radial Hilbert norm \(L^2(dx)\) the standard angular separation gives
\[
 H_k=-i\sigma_3\partial_x+v\sigma_1,\qquad
 \psi'=iE\sigma_3\psi+v\sigma_2\psi.
\]
The rescaling is by \(r\alpha^{1/2}\) before the constant spinor-basis change, so radial connection derivatives are not an extra potential. The match needs continuity of the rescaled first-order spinor, not an arbitrary reflecting phase at the matter surface. Compare the static spherical radial equations in [Finster, Smoller and Yau](https://arxiv.org/abs/gr-qc/9801079), the Schwarzschild exterior conventions in [Cho, Eq. (14)](https://arxiv.org/pdf/gr-qc/0303078v1#page=4), and the prior massive bound-state star problem [CP178](https://chatgpt.com/space/page_d95260347cbc8191a57b39f9d3d6820e). The exact question inherited here is the original [CP220, §5 regular-center qualification](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/blob/cf1bb351be3f85db596dd9e231e659e2d665245e/research/ERNEST/FLAGSHIP-01/CP220/README.md#5-what-this-does-and-does-not-say-about-collapse), not a published claim being refuted.

For a fixed compact exterior gate and the regular-center mode with **unit incoming flux at infinity**, the local radial spinor obeys \(\|\psi_E(x)\|=\Theta_k(E^k)\) as \(E\downarrow0\), in fixed mass units. Constants are uniform in the gate for fixed \(k\). An upper bound uniform in \(k\) has the form \(C(1+k)(C_1 E/k)^k\) on \(0<E\le a_0 k\), where \(a_0>0\) is small enough for the star and gate. A corresponding first-derivative upper estimate costs one extra power of \(k\); all fixed higher derivative orders on the exterior compact gate cost fixed powers of \(k\). The energy-weighted local soft integral is therefore exponentially small at large \(k\) even with no lower energy floor. This does **not** control every energy of the full static-star problem, all angular directions of a non-spherical geometry, or dynamical collapse.

## 2. Why the regular mode cannot match the black-hole threshold

Use a constant orthonormal basis \(u_\pm=(1,\pm i)^T/\sqrt2\) of \(\sigma_2\) and write the real standing solution \(\psi=G u_+ + i B u_-\). Its exact equations are
\[
 G'=vG-EB,\qquad B'=EG-vB .
\]
Near a smooth center \(r\sim\alpha(0)x\), \(v=k/x+O(kx)\). The \(x^{-k}\) static branch is not in the regular radial domain; the unique regular branch has \(G\sim x^k\), \(B/G \sim Ex/(2k+1)\), by the ordinary regular-singular first-order equations. It is not required that the optical coordinates at the center agree with those of a Schwarzschild exterior. In particular the regular zero-energy solution is purely growing outward, \(\exp(\int v)u_+\), and diverges as \(r^k\) at infinity. The exterior decaying zero branch \(e^{-S}(1,-i)\) is well known, e.g. [Smoller–Xie Eq. (1.14)](https://arxiv.org/pdf/1104.2772#page=4), but it does not match this regular origin.

For sufficiently small \(E/k\), the entire path from the center to the outer turn \(X_E\) is forbidden, \(v\ge E\). This follows from \(W\to\infty\) toward the center, a positive minimum on compact intervening sets, and eventual exterior monotonicity. It does not assert that the star has no intermediate-frequency potential well. On this path let \(u=B/G\). The exact equation \(u'=E(1+u^2)-2vu\) preserves \(0\le u\le1\): at zero the derivative is positive, and at one it is nonpositive. Regular start lies inside this cone, and then \(G'=(v-Eu)G\) ensures \(G\) never vanishes. At a fixed exterior point \(x\le X_E\), integration therefore gives the *two-sided* comparison
\[
 e^{-\int_x^{X_E}v}\le \frac{|G(x)|}{|G(X_E)|}
    \le e^{-\int_x^{X_E}v+ E(X_E-x)}.
\]
Since \(0\le u\le1\), the spinor norm and \(|G|\) agree within a fixed factor throughout this interval. This compares the actual normalized wave to the edge; merely observing the formal regular zero solution would not suffice.

## 3. Turn normalization and the sharp soft power

The regular-center condition makes the conserved radial current zero. Thus unit incident amplitude from infinity comes with reflected amplitude of modulus one and the unboosted asymptotic spinor norm is \(\sqrt2\) (the two waves are in orthogonal asymptotic components). On the exterior allowed side, at \(v/E=1-(1+k)^{-2}\) the CP218/220 first real boost argument controls the transfer and its inverse by \(C e^{2\theta}\le C(1+k)\), where \(\theta=\tfrac12\operatorname{artanh}(v/E)\). The diagonal phase is skew-Hermitian and the integral of the residual generator is \(\int|\theta'|=\theta\); no transfer is estimated through the forbidden region by this argument. The final short segment to \(X_E\) has \(|v'|\gtrsim E^2/k\), length \(\lesssim k/[E(1+k)^2]\), and generator norm \(O(E)\). Its transfer and inverse are bounded independently. Consequently \(\|\psi_E(X_E)\|\) lies between \(c/(1+k)\) and \(C(1+k)\). There can be no accidental cancellation of both spinor components at the turn.

In the Schwarzschild exterior \(r_E\asymp k/E\). For a fixed exterior gate, \(\int_x^{X_E}v=k\int_r^{r_E}(r'\sqrt{1-2M/r'})^{-1}dr'=k\log(k/E)+O(k)\), and \(E(X_E-x)=O(k)\). The preceding comparison yields the stated \(\Theta_k(E^k)\), including the nonzero lower order. The equation and its compact exterior derivatives give the stated derivative controls. In particular for any fixed derivative count needed in a gate comparison, with an appropriate fixed polynomial factor \(k^A\),
\[
 \int_0^{a_0 k}\frac{k^A (C_1 E/k)^{2k}}{E}\,dE
   =\frac{k^A(C_1a_0)^{2k}}{2k}.
\]
Choose \(C_1 a_0<1\). The CP220 physical soft/soft estimate then applies with an exponentially small kernel, without a minimum energy. If a separate hard block is polynomially controlled on the gate, the same soft/mixed arguments apply. No proof of the full hard and intermediate blocks for general interiors is furnished here.

## 4. Falsification control: a tuned reflecting wall

Replace the whole star by the same Schwarzschild exterior ending at a finite wall with flux-free maximal-isotropic boundary subspace spanned by \(u_-\), i.e. \(G=0\) there. This is a self-adjoint reflecting boundary for the first-order radial operator, not a physical stellar spinor-matching condition. Its static decaying solution really is square-integrable on this half-line for \(k\ge1\), and is a threshold eigenstate excluded from positive-energy scattering. It is **not** the nonnormalizable horizon threshold of CP219.

For the positive-energy scattering solution begin at the wall with \((G,B)=(0,-1)\), before normalization. At any fixed finite \(x_1\) outside the wall, \(G(x_1)=c E+O(E^3)\) with \(c>0\) by differentiating the exact system at \(E=0\); \(B(x_1)\) remains negative and of order one. Let \(z=-B/G\). Until \(z=0\), \(z'=-2v z-E(1+z^2)\), whence \(0<z(x)\le z(x_1)e^{-2\int_{x_1}^x v}\). The contribution \(E\int z_+\,dx\) is uniformly \(O_k(1)\): \(E z(x_1)=O_k(1)\) and the weight decays like \(x^{-2k}\). After crossing, \(z\in[-1,0]\) while \(v\ge E\); the boundary arrows are inward. Its negative contribution to the exponent of \(G'= (v+Ez)G\) is bounded below by \(-E(X_E-x_1)=O_k(1)\). If it never crosses, \(z(X_E)=O_k(E^{2k-1})\), also bounded. Positivity of \(G\) persists; at the turn the norms of \(G\) and of the spinor are comparable. Therefore the unnormalized turn amplitude is \(\Theta_k(E^{1-k})\), whereas at every fixed compact gate the unnormalized mode tends to a nonzero wall-static profile. Normalizing via the same allowed-side/turn current argument as above gives
\[
 \|\psi_E^{\rm wall}\|_{\rm local}=\Theta_k(E^{k-1}).
\]
This exact one-power loss is a contrast between boundary/domain choices. At \(k=1\) the wall makes the local absolute \(E^{-1}\)-weighted squared-mode integral logarithmically divergent even with no past horizon, but it does not by itself prove divergence of the signed stress form in the wall's single channel. No CP219-style two-ray counterexample in the wall model is claimed.

## 5. Test metrics and scope

The executable samples two static Tolman–Oppenheimer–Volkoff models with \(\rho=\rho_s+p\), central \(p_c/\rho_s=0.14,0.32\), reused EOS families from the prior DNUM star line. The EOS sound speed equals the causal limit; this fact alone does not show dynamical stability or realistic nuclear matter. A paired wall at each star radius keeps the exterior, outer turn, incident normalization and measurement point the same. Tests independently vary the center start radius, matching of the far outgoing Jost column and ODE tolerances. We normalize the actual regular solution by its incoming coefficient at the outer match, computed by a determinant against the normalized outgoing Jost column. A real standing-wave solution has exactly zero current; the diagnostic separately checks the matching of incident/reflected amplitudes. The inner-center and exterior systems use the same Dirac spinor basis. This simulation and exact threshold proof are fixed-background benchmarks, not a dynamical evolution of the star.

The two stellar surface radii are \(R/M=6.01718\) and 4.04145. The causal-EOS solver was independently refined along with the center start and the far outgoing boundary. We ran 12 combinations of star/wall and \(k=1,2,4\), each with six positive energies from 0.018 to \(1.758\times10^{-5}\) in \(M^{-1}\) units and two tolerances/boundaries. At an exterior probe \(r=1.23R\), the smallest-energy log slopes were approximately \(1.00012,2.00012,4.00012\) for regular stars and \(0.000119,1.00012,3.00012\) for the walls. Maximum refined log-amplitude change was \(2.12\times10^{-6}\) and reflection-current mismatch \(4.45\times10^{-16}\). An explicit central series instead of extrapolating the finite-radius TOV start changes the lowest-energy log amplitudes by at most \(1.32\times10^{-11}\). These are convergence checks, not a fit used in the proof.

There is also an exactly soluble flat-space check: in \(v=k/r\) the regular standing mode is proportional to \((Er\,j_{k-1}(Er),Er\,j_k(Er))\), so its fixed-radius norm scales as \(E^k\). The Neumann-function combination enforcing \(G=0\) at a wall reproduces \(E^{k-1}\). This shows the familiar centrifugal origin of the power, without any Schwarzschild redshift. The new comparison here is between a matched causal-EOS stellar interior and a tuned boundary, plus the energy-weighted infrared stress implication. [Cotăescu and Sporea](https://link.springer.com/article/10.1140/epjc/s10052-018-6525-2) previously model elastic Dirac scattering at a reflecting Schwarzschild surface using exterior phase shifts; our regular origin and tuned zero-mode test are not presented as the first reflecting-wall model.
