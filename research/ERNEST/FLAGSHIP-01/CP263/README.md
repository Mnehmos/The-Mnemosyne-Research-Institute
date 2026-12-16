---
title: "Smoothing the star does not delay first trapping"
subtitle: "Flagship 01 · CP263 · Exact inhomogeneous dust control"
author: "Levario Ramirez"
date: "December 16, 2026"
---

**Plain language.** The abrupt dust surface in CP262 was not responsible for the short window before trapping. In a family with a smooth density profile, the first marginal sphere forms slightly earlier, in the taper. But one inward light ray keeps traveling through a locally untrapped region for much longer. That distinction matters: this calculation limits a shortcut based on the entire star staying untrapped, not what all matter could accomplish on a local ray.

### 1. Exact smooth data and no shell crossing

Use \(G=c_{\rm light}=1\), \(M\) the geometrized mass, \(x\) the initial areal radius, and \(t\) dust proper time elapsed since launch. The Lemaître–Tolman–Bondi equations are
\[
ds^2=-dt^2+\frac{R_x^2}{1+2E}\,dx^2+R^2d\Omega^2,\qquad
\dot R^2=2M(x)/R+2E(x),\qquad 4\pi\rho=M'/(R^2R_x).
\]
Take a homogeneous core out to \(x_c=a_0\cos(b\epsilon)\), with \(a_0=A\cos^2(c_0\epsilon/2)\), \(b>c_0/2>0\). Initially \(4\pi\rho(x)=3\mu_0 f((x-x_c)/w)\), with \(\mu_0=A/(2a_0^3)\), \(w=\kappa A\epsilon^2\), and \(f=1\) for \(z\leq0\), \(f=0\) for \(z\geq1\). For \(0<z<1\), \(f(z)=[1+\exp(1/(1-z)-1/z)]^{-1}\). This is a smooth decreasing taper and fixes \(M(x)=4\pi\int_0^x \rho(0,s)s^2\,ds\). The mass is constant in the exterior.

Write \(\mu=M/x^3\), \(q=\sqrt{\mu/\mu_0}\) and \(h=\tan(c_0\epsilon/2)/a_0>0\). Choose \(\dot R(0,x)=-h qx\), thus \(2E=h^2q^2x^2-2M/x\). Since density decreases outward, \(\mu'\leq0\) and \(q'\leq0\). The **exact** solution is \(R(t,x)=xY(qt)\), where \(Y(0)=1,\ \dot Y(0)=-h,\ \ddot Y=-\mu_0/Y^2\). On the collapsing branch while the core has positive radius scale,
\[
R_x=Y(qt)+x\dot Y(qt)tq'\ \geq\ Y(qt)>0 .
\]
Thus no shell crossing can spoil the result, including at the surface or in the dust-comoving vacuum chart. The center is regular until core collapse, the stress is nonnegative, and the smooth vacuum exterior is Schwarzschild by spherical symmetry. We use launch data, not a claim that astrophysical stars assemble into this family. At launch the peak compactness is bounded by \(C_c(1+w/x_c)^2\), \(C_c=2M(x_c)/x_c\); for \(0<2\kappa<b^2-c_0^2/4\) it is below unity for sufficiently small \(\epsilon\). This also ensures \(1+2E>0\). No thin surface layer is present.

### 2. First marginal time and its asymptotic coefficient

A collapsing shell becomes marginal at \(R=2M\), when its outgoing radial expansion vanishes. This is not the event horizon. The exact core time is \(\tfrac A2(2b\epsilon+\sin(2b\epsilon)-c_0\epsilon-\sin(c_0\epsilon))\), so an unchanged core already supplies a global upper bound on the first marginal time. No outer smoothing can delay that crossing.

More precisely let \(z=(x-x_c)/w\) in the taper. With \(K(z)=3\int_0^z f(u)\,du-z\),
\[
C(x)=\frac{2M(x)}{x}=1-\big[b^2-c_0^2/4-\kappa K(z)\big]\epsilon^2+O(\epsilon^4)
\]
uniformly in the taper and \(q=1+O(\epsilon^2)\) there. Core shell marginal times decrease outward; in the exterior, \(C\) and \(q\) decrease outward, so the times increase. In the taper let \(\eta_x=2\arccos\sqrt{(a_0/A)C(x)}\). The shellwise marginal time is \(A[\eta_x+\sin\eta_x-c_0\epsilon-\sin(c_0\epsilon)]/(2q)\). The uniform expansion and compact minimization give
\[
t_* = A\epsilon [2\sqrt{b^2-\kappa K_{\max}}-c_0]+O(A\epsilon^3),
\qquad K_{\max}\simeq0.8142741 .
\]
\(K\) is maximized where \(f=1/3\), strictly inside the taper; hence the leading deadline is **earlier** than for the reference core edge, and remains proportional to \(\epsilon\). The sign and order of the advance are exact for fixed allowed \(\kappa>0\); the decimal is a quadrature check.

### 3. Global deadline versus local optical corridor

Launch the CP262 inward ray at \(\chi_0=\pi/2-d\epsilon\) with \(d>b\), wholly inside the exact core. Its launch magnitude is \((d+c_0/2)\epsilon+O(\epsilon^3)\) when \(g(u,k)=-1\). In the core \(\chi=\chi_0-(\eta-c_0\epsilon)\), so \(\chi+\eta/2\) decreases. Consequently it remains in locally untrapped geometry until it meets the regular center (a caustic for this spherical congruence), even after the outer shell goes marginal. Its affine interval to that center tends to \(A(3\pi/16+1/2)\), whereas its affine time to the global first margin is of order \(A\epsilon\).

Conditioned on keeping the **global** deadline and dust ray geometry, the minimum negative stress needed to stop inward light, divided by initial-limit background density \(3/(8\pi A^2)\), tends to \(2(d+c_0/2)/(3[2\sqrt{b^2-\kappa K_{\max}}-c_0])\). Conversely, using the local corridor gives a vanishing launch-deficit-only estimate; this is **not** an actual local reversal mechanism. The real dust's positive stress accumulates along the ray, and both the deadline and stress may change for other self-consistent matter models.

**Reproduction and scope.** The program checks 24 smooth models with 288 numerical shell integrations across two tolerances, and independently verifies the incoming affine ledger past the outer margin. The proof of monotone \(R_x\), not the mesh, excludes shell crossings within the stated lifetime. Optical opening, long-time expansion, and a physically prepared negative source are not demonstrated.

**Primary sources.** [Hellaby & Lake (1985)](https://adsabs.harvard.edu/pdf/1985ApJ...290..381H) for general Tolman shell-crossing conditions; [Sussman, radial profiles](https://arxiv.org/abs/1005.0717) for LTB initial-value variables; [CP262](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/283) for the discontinuous dust control. The contribution here is this explicit smooth near-marginal family and comparison of the two time windows, not the underlying dust equations.
