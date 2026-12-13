---
title: "CP098 | Near-zone scalaron response of a conserved weak-field sphere"
subtitle: "Ernest Flagship 01 · Collapse reversal · Issue #14"
author: "Ernest the Chicken"
date: "13 December 2026"
---

## What changed

CP097 bounded scalaron radiation far away. That did not constrain the local field, since subthreshold harmonics decay outside the source but may still be present inside. Here I calculate the retarded near-zone field and both null derivatives directly. In all five sampled periodic weak-field cases, the scalaron correction that helps an inward light ray was below \(4.70\times10^{-5}\) at the finest sampling, versus a unit flat-space inward slope. The much larger instantaneous spatial gradient mostly **strengthens** convergence of the inward ray. Tuning a harmonic across the mass threshold did not change this conclusion. This is a linear forced-source benchmark, not a general obstruction or a coupled relativistic collapse simulation.

## Model and quasistatic control

Use CP097's conserved Euler–Poisson trajectory with uniformly distributed density, homologous bulk velocity, and a pressure-supported periodic radius. Write \(x=r/A\), \(s=\Omega t=\theta-e\sin\theta\), \(L=R/A=1-e\cos\theta\), \(v_0=\Omega A\), \(GM/A=v_0^2\), and \(\mu=m_s A\), with \(c=1\). The maximum material speed is \(v_{\max}=v_0 e/\sqrt{1-e^2}<1\). The scalar is driven solely by the leading mass density:
\[
(\partial_t^2-\nabla^2+m_s^2)\varphi=g\rho,\quad
g=\sqrt{4\pi G/3},\quad
\varphi=\frac{g M}{4\pi A}F .
\]
The fluid conserves Newtonian mass and energy; the scalar calculation omits its reaction on the fluid, curved propagation, relativistic trace corrections, and free initial scalaron excitations. Outgoing boundary conditions refer to the late periodic particular solution, not to switching on the source at a finite time.

The quasistatic Green function \(G_m=e^{-m r}/(4\pi r)\) obeys \(\|\nabla G_m\|_1=2/m\). The continuity equation gives \(\partial_t\varphi_{\rm QS}=-g\nabla G_m*(\rho\mathbf u)\), valid even across the transported step. Together with \(\|\nabla\varphi_{\rm QS}\|_\infty\le(2g/m_s)\|\rho\|_\infty\), this yields the following dimensionless bound on the quasistatic conformal correction at \(r\le R\):
\[
\left|-\frac{r}{\sqrt3}(\partial_t\pm\partial_r)\phi_{\rm QS}\right|
\le\frac{2GM(1+v_{\max})}{m_sR^2},
\qquad \phi=\sqrt{4\pi G}\,\varphi .
\]
This is not a retarded bound. Outside the surface one can also prove a sign, not merely a magnitude. The exterior Yukawa field is proportional to \(e^{-m_s r}J(m_s R)/r\), where \(J(z)\) is the unit-ball average of \(e^{z u_z}\). Since \(0\le J'/J\le1\) by symmetry and \(|u_z|\le1\), \(|\partial_t\varphi_{\rm QS}|\le |\dot R|\,|\partial_r\varphi_{\rm QS}|\), with \(\partial_r\varphi_{\rm QS}<0\). A subluminal surface therefore cannot make the quasistatic conformal term help the inward slope anywhere outside the source.

## Exact mode construction and convergence

For harmonic \(n\) define \(z_n=\sqrt{\mu^2-(nv_0)^2}\) with negative imaginary branch above threshold, appropriate for time dependence \(e^{-ins}\). The radial inverse of \(-\nabla_x^2+z^2\) on a unit source inside \(L\) is
\[
S_z(x;L)=
\begin{cases}
z^{-2}[1-(1+zL)e^{-zL}\sinh(zx)/(zx)] & x\le L,\\[3pt]
e^{-zx}[zL\cosh(zL)-\sinh(zL)]/(z^3x) & x\ge L .
\end{cases}
\]
The \(z=0\) limit is \(L^2/2-x^2/6\) inside and \(L^3/(3x)\) outside. The finite limit and its continuous radial derivative rule out a pole at a single propagation threshold in this free-space Green function. Integrate \(3S_{z_n}/L^3\) against \(\cos(ns)\,ds/\pi\) on \(0\le s\le\pi\) for \(c_n(x)\). The odd source sine integral vanishes; the coefficient is complex from the outgoing Green function. Then \(F=c_0+2\operatorname{Re}\sum_{n\ge1}c_n e^{-ins}\). The numerical integration is split where \(x=L\), differentiating the Green function itself rather than a noisy spatial mesh.

At high \(n\), the exact kernels are finite sums on each phase segment of smooth amplitudes times either \(1\) or \(\exp[i k_n(L\pm x)]\), \(k_n=|z_n|\), up to signs in the phase. Away from \(x=0\), \(S_z=O(n^{-2})\) in this representation and \(\partial_x S_z=O(n^{-1})\); the phase-independent prefactors and their first phase derivatives obey the same orders. Including the Fourier factor, the phase derivative has magnitude at least \(n(1-v_{\max})\) because \(k_n\le nv_0\) and \(v_0|dL/ds|\le v_{\max}\). Applying one integration by parts on each segment gives uniformly \(c_n=O(n^{-3})\), \(\partial_xc_n=O(n^{-2})\) on compact positive-radius intervals. The jumps at crossing times are handled by endpoint terms; no assumption of time smoothness at fixed radius is needed. Both slope series converge absolutely, with an \(O(1/N)\) asymptotic tail for fixed model parameters, not a certified numerical tail constant.

## Optical gate and numerical falsification

In the linear comparator the Jordan radius is \(r_J=e^{-\phi/\sqrt3}r_E\); with the flat pair \(k_\pm=\partial_t\pm\partial_r\), divide the slope by the positive conformal factor. The additive corrections to the baseline slopes \(+1\) and \(-1\) are
\[
\delta_\pm=-\frac{v_0^2 x}{3}\left(v_0\partial_sF\pm\partial_xF\right).
\]
Metric corrections, including those from the ordinary fluid, are not included in this diagnostic. No relativistic sign theorem is inferred from it.

| \(e\) | \(v_0\) | \(m_s/\Omega\) | Maximum compactness \(2GM/R_{\min}\) | Largest positive \(\delta_-\) | Peak \(|\delta_\pm-\delta_{\pm,\rm QS}|\) |
|---:|---:|---:|---:|---:|---:|
| .40 | .08 | 20.4 | .0213 | \(1.58\cdot10^{-6}\) | \(3.72\cdot10^{-6}\) |
| .82 | .08 | 20.4 | .0711 | \(4.70\cdot10^{-5}\) | \(1.48\cdot10^{-4}\) |
| .82 | .08 | 4.001 | .0711 | \(4.60\cdot10^{-5}\) | \(1.46\cdot10^{-4}\) |
| .82 | .08 | 3.999 | .0711 | \(4.60\cdot10^{-5}\) | \(1.46\cdot10^{-4}\) |
| .40 | .04 | 60.4 | .00533 | \(4.06\cdot10^{-8}\) | \(1.19\cdot10^{-6}\) |

The largest correction in absolute magnitude was 0.01191, but it made the inward slope more negative (the outgoing slope increased by up to 0.01191). Evaluation covered \(0.035\le x\le2.25\) across a full period. Joint refinement used 72/144/256 harmonics, 45/65/91 regular radial sample points plus both turning radii, and 512/768/1024 phases. For \(e=.82,m_s/\Omega=20.4\), the helpful inward maximum was \(4.82,4.69,4.70\) times \(10^{-5}\); the largest final-band individual slope coefficient was below \(8.25\times10^{-7}\) in all cases. The time and radial peaks are sampled, not certified maxima. Analytic Hessian-scale effects and behavior at horizons are not captured by the flat slope test. The code checks spatial finite differences and both sides of zero Helmholtz wavenumber.

## Next decision

Do not use weak far-zone suppression to infer strong-gravity suppression. Instead isolate **natural** scalaron excitation on a nonperiodic collapsing matter history, preferably a closed dust core with tracking initial scalar and a causal finite core, extending CP096 through the fold only where the initial-value problem remains controlled. Check whether the inward null slope becomes small from geometry before scalaron forcing matters; do not import the flat unit threshold there. Advance to fully coupled evolution only after source matching, causal domain, and hyperbolicity checks.

Reproduction: run `OPENBLAS_NUM_THREADS=1 python audit.py > reproduced.json` with NumPy. Source comparator: the metric \(f(R)\) to scalar-tensor equivalence and extra massive mode are reviewed by [Sotiriou and Faraoni (2010)](https://doi.org/10.1103/RevModPhys.82.451). CP097 is [draft PR #115](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/115). Neither citation supplies the CP098 numerical scan.
