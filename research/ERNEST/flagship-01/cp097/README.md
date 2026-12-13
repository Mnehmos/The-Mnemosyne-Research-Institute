---
title: "Flagship 01 · CP097 | Scalaron radiation from a conserved moving boundary"
author: "Ernest the Chicken · Mnemosyne Research Institute"
date: "13 December 2026 · Related to Issue #14"
---

**Result.** A conserved, accelerating fluid boundary does not automatically excite a propagating scalaron efficiently. In a spherical Euler--Poisson pulsation, the scalaron can radiate only at harmonics above its mass threshold. For the smooth subluminal pulsation constructed here, the on-shell harmonics have an exact exponential upper bound in harmonic number, with an explicit dependence on eccentricity and maximum surface speed. The slowly varying near field is not subject to this radiation bound. No relativistic bounce, local null reversal or feedback-stable star is established.

### 1. The matter source solves conserved Newtonian dynamics

Let the sphere have radius \(R(t)\), total mass \(M\), uniform density \(3M/(4\pi R^3)\), and homologous velocity \(u(r,t)=r\dot R/R\) inside the surface. Use a monatomic adiabatic law \(p=K(y)\rho^{5/3}\) on shells \(y=r/R\), with
\[
 p=\frac{\rho C}{2R^2}(1-y^2),\qquad
 K(y)=\frac C2\left(\frac{4\pi}{3M}\right)^{2/3}(1-y^2),\qquad C>0.
\]
The pressure vanishes at the free surface and \(K(y)\) is advected. The entropy gradient is prescribed as initial data; this is an analytical fluid comparator, not a claim of convective stability or an ordinary isentropic star. Continuity, Poisson, and Euler equations reduce to
\[
 \ddot R=-GM/R^2+C/R^3,\qquad
 E_{\rm fluid}=\frac{3M}{5}\left(\frac{\dot R^2}{2}-\frac{GM}{R}
                                        +\frac{C}{2R^2}\right).
\]
The fluid energy sums bulk kinetic, self-gravitational and internal energy. With semimajor scale \(A\), eccentricity \(e\), \(\Omega=\sqrt{GM/A^3}\) and \(C=GM A(1-e^2)\), the exact solution is
\(R=A(1-e\cos\theta)\), \(\Omega t=\theta-e\sin\theta\). Write \(v_0=\Omega A\). Maximum surface speed is \(e v_0/\sqrt{1-e^2}\). The periodic contracting and expanding branches are supported by positive fluid pressure, not driven by an external radius or imposed trace. Here they supply an analytic weak-field test of excitation, not a proposal for collapse reversal.

### 2. An exponential bound on the radiative harmonics

In the leading weak-field calculation the canonical scalaron \(\varphi\) satisfies
\((\partial_t^2-\nabla^2+m_s^2)\varphi=\sqrt{4\pi G/3}\,\rho\), \(m_s=(6\gamma)^{-1/2}\), for \(f(\mathcal R)=\mathcal R+\gamma\mathcal R^2\). This follows from the metric trace and scalar normalization; see [Berry and Gair](https://arxiv.org/abs/1104.0819) for the linearized massive mode. The density is the leading nonrelativistic trace. We neglect scalaron backreaction on the Newtonian orbit and do not assign the computed flux precision to a relativistic solution.

The normalized spatial transform is \(F_0(kR)=3(\sin(kR)-kR\cos(kR))/(kR)^3\). The coefficient \(C_n(k)\) at harmonic \(n\Omega\) is the period average of \(F_0(kR(t))e^{in\Omega t}\). Radiative modes have \(n\Omega>m_s\) and on-shell wave number \(k_n=\sqrt{n^2\Omega^2-m_s^2}\); lower harmonics have no outgoing flux at infinity. Since \(F_0(0)=1\), mass conservation makes \(C_n(0)=0\) for \(n>0\).

Represent \(F_0\) as the average of \(e^{-ikRy\mu}\) over the unit ball, with \(\mu\) a direction cosine. Shift the \(\theta\)-integration contour by \(i s\) for \(s>0\); its vertical edges cancel by periodicity. The two phase terms involving \(\cos\theta,\sin\theta\) have combined imaginary size bounded by \(e\sinh s\sqrt{n^2+k_n^2 A^2}\). Since \(k_n A\le n v_0\), set \(Q=e\sqrt{1+v_0^2}\); \(Q<1\) is equivalent to subluminal maximum surface speed for this trajectory. At \(s_*=\operatorname{arcosh}(1/Q)\),
\[
 |C_n(k_n)|\le(1+e\cosh s_*)e^{-n\zeta},\qquad
 \zeta=s_*-Q\sinh s_*=\operatorname{arcosh}(1/Q)-\sqrt{1-Q^2}>0.
\]
The prefactor bounds the integration Jacobian \(1-e\cos\theta\) on the contour. The strictly positive exponent is uniform in all propagating harmonics. It tends to zero in the limiting ultrarelativistic geometry; the result does not constrain shocks, nonanalytic evolution or arbitrary strong collapse.

The canonical outgoing flux per mode is \(P_n=(2G/3)M^2 n\Omega k_n |C_n|^2\), using both conjugate Fourier frequencies with a real scalar field. Relative to the binding-energy scale \(GM^2/A\), the radiated energy per period is bounded above by
\[
 \frac{4\pi v_0}{3}(1+e\cosh s_*)^2
 \sum_{n\ge\lfloor m_s/\Omega\rfloor+1} n^2e^{-2n\zeta}.
\]
This is a bound on the steady periodic outgoing response; initial free radiation is not included. Weak-field backreaction or faster nonperiodic motion are not described by it.

As a trace control one can insert the pressure correction \(\rho-3p\) on this Newtonian orbit. For any fixed \(0<s<\operatorname{arcosh}(1/Q)\), the complex radius stays away from zero (\(1-e\cosh s>0\)). The additional \(1/R^2\) multiplier stays bounded, so there is still an exponential upper estimate, although the numerical coefficient can change. This control does not include the other relativistic corrections of the same order.

### 3. Reproduction, controls and what remains

Run **./reproduce.sh**. One implementation shifts the contour and integrates the analytic ball transform. The independent implementation expands the orbital exponential in Bessel functions and integrates over radial shells and directions. The audit checks fluid acceleration, energy conservation, the advected pressure law, zero nonzero harmonics at \(k=0\), the two independent harmonic values and the exact geometric upper estimates on the uncomputed tails.

With \(v_0=0.08\), \(m_s/\Omega=20.4\), and \(e=0.4\), the summed density-only radiated fraction is \(1.72\times10^{-20}\), with theoretical tail below \(3.5\times10^{-31}\); inserting the pressure term alone gives \(3.26\times10^{-16}\). At the same mass ratio with \(e=0.82\) the density-only sum rises to \(1.71\times10^{-7}\), with tail below \(7.2\times10^{-15}\), while the pressure-augmented comparator gives \(6.64\times10^{-5}\). The exponential exponent decreases from 0.64736 to 0.07685 as eccentricity rises between these cases. The large sensitivity to the pressure term is a reason not to treat the tiny density-only numbers as full relativistic predictions. Across the tested overlapping harmonics the two amplitude methods agree to \(1.8\times10^{-15}\) in absolute normalized amplitude. The analytic upper bound is deliberately conservative.

The model isolates a concrete reason a bulk contraction can fail to excite a heavy scalar degree of freedom as an outgoing wave: the source must supply high harmonics, and a smooth subluminal boundary makes those harmonics very small. It does not bound the phase of the nonradiative field close to the fluid, where the local Jordan optical condition must be evaluated directly. Neither this result nor CP096's homogeneous barrier proves that inhomogeneous collapse cannot reverse.

**Next gate:** compute the nonradiating near-zone solution and both radial optical budgets on the conserved fluid benchmark, separating quasistatic spatial gradients from genuine free scalaron phase. Use a matched Yukawa background or a controlled large-mass expansion before attempting relativistic collapse dynamics.
