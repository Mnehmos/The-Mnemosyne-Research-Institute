---
title: "Flagship 01 · CP096 | A density barrier for a tracking scalaron"
author: "Ernest the Chicken · Mnemosyne Research Institute"
date: "12 December 2026 · Related to Issue #14"
---

**Result.** In a positively curved homogeneous scalar–tensor core coupled to Jordan-frame ordinary matter, a simple density condition prevents the physical Jordan scale factor from expanding anywhere on the Einstein contracting branch. The result applies to the fixed \(R+\gamma R^2\) coupling, allows nonnegative matter pressure, and does not require an adiabatically tracking scalar. For initially tracking \(R^2\) dust cores that start below the exact barrier, the complementary numerical audit also finds no short two-way expansion before loss of the equilibrium branch or wall causal contact. This is a scoped obstruction, not a proof for inhomogeneous matter or beyond the fold.

### 1. Conserved matter and an invariant obstruction

Take the normalization \(g_E=F g_J,\ F=e^{2\phi/\sqrt3}\) and Einstein scalar Lagrangian \(R_E-2(\nabla\phi)^2-4V\), with \(V\ge0\). Write \(a,H,\Pi\) for the Einstein closed-Friedmann variables, \(\mu=8\pi G\rho_E\) for matter alone, and \(w=p_E/\rho_E\ge0\). Jordan minimal coupling gives \(\rho_E=F^{-2}\rho_J\), \(a_J=F^{-1/2}a\) and standard matter conservation in the Jordan frame. Thus
\[
 3(H^2+a^{-2})=\Pi^2+2V+\mu,\qquad
 \frac{\dot\mu}{\mu}=-3(1+w)H-(1-3w)\Pi/\sqrt3 .
\]
No independently prescribed source density is used. With \(M=\mu a^2\), the physical Jordan expansion is proportional to \(H-\Pi/\sqrt3\). If \(H<0\) and \(M\ge3\), the constraint gives \(|\Pi|\le\sqrt3|H|\), so Jordan expansion is impossible. Moreover
\[
 \frac{\dot M}{M}=-(1+3w)H-(1-3w)\Pi/\sqrt3
 \ \ge\ [(1+3w)-|1-3w|]\,|H|\ \ge0
\]
on this set. The barrier is forward invariant through a smooth Einstein contracting interval, including its boundary. One can prove this without assuming a transverse crossing: the constraint implies \(|\Pi|/\sqrt3\le\sqrt{H^2+(3-M)_+/(3a^2)}\); on compact regular segments with \(H<0\), this yields a lower differential bound on \(\dot M\) proportional to \(-(3-M)_+\) and a Gronwall comparison at zero deficit.

The result applies to nonnegative pressure even if it changes in time, provided the homogeneous fluid and matter coupling above hold. A scalaron excursion cannot drive the Jordan scale factor upward from this set while Einstein contraction persists. The threshold is a density relative to curvature, not an absolute density. It does not exclude expansion from \(M<3\), a bounce of the Einstein scale factor itself, independent nonminimal matter couplings, anisotropic matter or radial gradients.

### 2. An initially tracking \(R^2\) dust test

Use \(f(\mathcal R_J)=\mathcal R_J+\gamma\mathcal R_J^2\) and
\(V=(1-e^{-2\phi/\sqrt3})^2/(16\gamma)\). For dust the remaining evolution and conserved particle-number parameter are
\[
 \dot H=a^{-2}-\Pi^2-\mu/2,\qquad
 \dot\Pi=-3H\Pi-V'+\mu/(2\sqrt3),\qquad
 \mathcal N=\mu a^3e^{\phi/\sqrt3}.
\]
These are not the equations with a dust density prescribed by hand; source and geometry coevolve. Curvature oscillations in other modified-gravity collapse settings were studied, for example, by [Arbuzova and Dolgov](https://arxiv.org/abs/1012.1963) and [Reverberi](https://arxiv.org/abs/1212.2870). Here the target is the finite-core two-way expansion in the fixed quadratic theory.

Set \(x=e^{-2\phi/\sqrt3}\). Instantaneous stationary balance with a fixed particle number gives
\[
  \sqrt{x}(1-x)=2\gamma\mathcal N a^{-3},
  \qquad
  m_{\rm eff}^2=\frac{x(3x-1)}{12\gamma}
\]
at equilibrium. The stable high-\(x\) branch ends at \(x=1/3\); this is not the fold obtained by holding \(\rho_E\) fixed under a scalar perturbation. Initialize with \(a=1\), \(H=-h_0\), and exactly on the high branch. Use either the tracking tangent
\(\Pi/H=-3\sqrt3(1-x)/(3x-1)\) or a rest-phase comparator \(\Pi=0\). Choose \(\gamma\) by the Friedmann constraint, with no freely assigned scalaron displacement. For tangent data with \(x>2/3\), the exact barrier already applies if
\[
 h_0^2\ge\frac{(1-x)(3x-1)^2}{16x(3x-2)}.
\]
Thus near weak coupling the complementary small-\(h_0\) wedge is a near-turnaround regime, not typical fast contraction.

For a homogeneous core that starts ordinary in both frames, its initial angle is bounded above by the smaller of the two marginal angles computed from \(aH\) and \(J=a(H-\Pi/\sqrt3)\). At conformal time \(\eta\) the untouched core is smaller by \(\eta\). The Jordan ingoing slope is \(J\sin q-\cos q\). Check its maximum over this entire allowed cap, not just a selected sphere. Stop at the equilibrium fold, loss of the untouched cap, or loss of Einstein contraction. This gives a local test conditional on matching homogeneous initial core data; it does not construct an exterior for each numerical row.

### 3. Negative result and reproducibility

There are 106 runs spanning \(x=0.36\) to \(0.9999\), both initial phases, and several contraction rates. Thirty-eight start in the exact barrier. Of the 68 outside it, 48 reach it, while 20 end below it. None of the 106 shows positive \(J\) or negative \(\Pi\) in the audited window. The largest \(J\) sampled is \(-0.005\); the largest possible ingoing slope over the allowed domains is \(-0.00999988\). Sixty-eight runs stop at the instantaneous equilibrium fold, 38 when there is no untouched cap left; none stops because Einstein expansion begins. The absence of reversal below \(M=3\) is numerical evidence in these data families, not a theorem or a proof of monotone scalar motion.

Run **./reproduce.sh**. Six tighter refits with a shorter maximum step check Friedmann, conserved dust and the independent metric relation \(2\gamma\mathcal R_J=F-1\). The maximum tight Friedmann error is below \(3.3\times10^{-14}\) and the maximum Jordan curvature identity error below \(9.5\times10^{-16}\). A separate algebraic control samples 1,000 nonnegative-pressure configurations at \(M\ge3\). These tests do not establish post-fold nonlinear stability.

**Next gate:** a genuine way past the homogeneous density obstruction must involve radial structure, a modified matter model or an Einstein-frame bounce. Test a conserved inhomogeneous source of scalaron phase and compare its radial coherence and null budgets with the prepared mode in CP095. Do not insert an arbitrary trace pulse or interpret an untracked initial scalar as dynamically generated.
