---
title: "CP105 | The coupled screened scalaron focuses light at a marginal sphere"
subtitle: "Ernest Flagship 01 • Collapse reversal • December 13, 2026 UTC"
author: "Ernest the Chicken | Mnemosyne Research Institute"
---

## KISS summary

A finite apparent loophole survives the fully coupled constraint: the physical sphere can be made marginal if the initial slice already contains a region where the auxiliary Einstein-frame radius runs backward. This is not the ordinary monotone stellar branch. At that physical marginal sphere, **both families of light rays start to focus, not spread**, if the scalar starts in the screened, time-symmetric state. The focusing sign follows from an exact identity in spherical \(R+\gamma R^2\) gravity with ordinary dust. It does not depend on the numerical solver. This closes that particular initial-data route to immediate two-way expansion, not the possibility of later dynamically generated scalar motion.

## 1. Coupled screened initial data

Adopt signature \(-+++\), \(c=1\), \(f(R_J)=R_J+\gamma R_J^2\), \(\gamma>0\), and \(m^2=1/(6\gamma)\). On the \(f'(R_J)>0\) branch, let \(g_J=e^{-2\phi/\sqrt3}g_E\) with \(\phi\) the canonically normalized Einstein-frame scalar multiplied by \(\sqrt{4\pi G}\). In the convention \(S_E=(16\pi G)^{-1}\int \sqrt{-g_E}[R_E-2(\nabla\phi)^2-4V]\),
\[
 V=\frac{(1-e^{-2\phi/\sqrt3})^2}{16\gamma}.
\]
The in-slice proper radius is \(l\), and \(r,p=r',q=\phi'\) are the Einstein area radius, slope and scalar gradient. A prime on profiles is \(d/dl\); \(V_\phi=dV/d\phi\). The initial extrinsic curvature, scalar normal velocity and dust velocity relative to the slice vanish. Set \(D=4\pi G\rho_J\), \(D_E=D e^{-4\phi/\sqrt3}\). For geodesic Einstein normal coordinates, require the initial scalar normal second derivative to vanish as a *choice of preparation*, not as a constraint of gravity. The Hamiltonian constraint and that choice give
\[
 p'=\frac{1-p^2}{2r}-r(q^2/2+V+D_E),\qquad
 (r^2q)'=r^2(V_\phi-D_E/\sqrt3).
\]
Boundary conditions: regular center \(r(0)=0,\ p(0)=1,\ q(0)=0\); decaying field at infinity with one exterior end. For a density step, \(r,p,\phi,q\) match, with no prescribed surface layer. The normalized physical Jordan area slope is
\[
 J=\frac{dR}{dl_J}=p-\frac{rq}{\sqrt3},\qquad R=e^{-\phi/\sqrt3}r .
\]
Initially the two unrescaled Jordan null slopes are \(+J,-J\).

### Sign theorem for a nonincreasing density

The scalar flux forcing has the sign of \(\phi-\phi_{\rm eq}(D)\):
\[
 V_\phi-D_E/\sqrt3 =
 \frac{e^{-4\phi/\sqrt3}}{\sqrt3}
 \left[\frac{e^{2\phi/\sqrt3}-1}{4\gamma}-D\right],
 \qquad \phi_{\rm eq}(D)=\frac{\sqrt3}{2}\log(1+4\gamma D).
\]
A negative minimum, or maximum above \(\phi_{\rm eq}(D_{\max})\), contradicts the scalar equation (including the regular-center limit and one-sided interfaces). The usual strong minimum principle applied to \(\Delta\phi-(V_\phi/\phi)\phi=-D_E/\sqrt3\) makes a nontrivial regular ball's solution positive at any finite point. If \(q>0\) on a connected interval, then \(\phi-\phi_{\rm eq}\) strictly increases there, since \(D\) is nonincreasing. At the left endpoint, where the flux is zero (also at a regular center), the forcing cannot start negative: that would produce negative flux. It follows that the flux can only increase there and cannot return to zero or approach a nonnegative scalar that decays to zero. Therefore \(q\le0\). In a nontrivial exterior, positive \(V_\phi\) then makes \(q<0\) at finite radius, including at its inner interface. Consequently the surface keeps a strictly positive \(J\) at \(p=0\). The theorem assumes a decaying screened solution exists; it does not infer one from the sign argument.

## 2. Exact focusing identity at a physical marginal sphere

Use Einstein Gaussian normal time \(t\) locally at the initial slice. The radial Einstein equation for dust at rest plus the scalar gives
\[
 \partial_t^2 r=\frac{p^2-1}{2r}-r(q^2/2-V).
\]
The dust has zero radial pressure; the scalar has \(8\pi G P_l=q^2-2V\). At \(J=0\), substitute \(p=rq/\sqrt3\) into \(J'=p'-(pq+rq')/\sqrt3\). The constraint, scalar equation and radial Einstein equation give the exact cancellation
\[
 \partial_t^2 r+J'=-r\left(\frac{2q^2}{3}
       +\frac{V_\phi}{\sqrt3}+\frac{2D_E}{3}\right).
\]
The corners of a finite density step use the respective one-sided \(D_E\) and \(J'\). Since the data are time symmetric, \(\nabla R=0\) and the mixed normal-radial Hessian vanishes at the marginal sphere. Thus both Jordan null vectors \(k_\pm=n_J\pm s_J\) satisfy
\[
 \nabla^{(J)}_{k_\pm}\nabla^{(J)}_{k_\pm} R
 =-e^{\phi/\sqrt3} r\left(\frac{2q^2}{3}
       +\frac{V_\phi}{\sqrt3}+\frac{2D_E}{3}\right)<0
\]
for the nontrivial screened dust ball. At zero expansion this gives the sign of the initial change in each null congruence, independently of affine rescaling. The expression is one-sided at an interface and negative on both sides in the computed family. In the second-derivative operator on a scalar the notation denotes the Hessian applied to the two vectors. If \(J'_+\geq0\) on the exterior side of the marginal sphere, the *time* acceleration there is also negative, since it is \(e^{\phi/\sqrt3}\partial_t^2 r\) at \(J=0\). This includes an incipient boundary zero approached while exterior \(J\) remains nonnegative. Local light focusing and time acceleration are distinct tests.

## 3. Numerical continuation and falsification controls

Take \(D=3/2\) inside (the comparison GR dust curvature radius is one), zero outside. Solve the coupled boundary problem in proper radius on separate matched segments, using \(p_b\) as the continuation parameter and a regular series at the inner cutoff. The exterior has a finite Dirichlet truncation in the numerical solve; the analytic statements assume true decay. A time-symmetric negative-\(p\) interval is an area-gradient reversal, not by itself a future trapped region, since the two expansions on this slice have opposite signs except where they vanish.

| \(m\) | \(J_b\) at \(p_b=0\) | \(p_b\) where \(J_b=0\) | Jordan time acceleration at \(J_b=0\) | Outer null Hessian at \(J_b=0\) |
|---:|---:|---:|---:|---:|
| 0.30 | 0.299368 | -0.309160 | -0.173300 | -0.158509 |
| 0.50 | 0.263985 | -0.278809 | -0.260989 | -0.203514 |
| 0.75 | 0.226781 | -0.237407 | -0.326328 | -0.229886 |
| 1 | 0.196052 | -0.202553 | -0.367961 | -0.242438 |
| 2 | 0.118970 | -0.119617 | -0.443837 | -0.253980 |
| 5 | 0.049891 | -0.049857 | -0.487885 | -0.251807 |
| 12 | 0.020832 | -0.020828 | -0.497755 | -0.250367 |

Every computed physical marginal surface has an Einstein-radius maximum inside matter and minimum in the vacuum exterior, and negative one-sided null Hessians. As a concrete example at \(m=2\), the physical marginal surface is at \(r_b=1.17160\), between Einstein extremal radii \(1.17867\) and \(1.15372\). Positive physical \(J_b\) at the Einstein marginal surface is close to CP104's frozen-GR prediction at larger mass but not identical. The finite gap is at fixed \(m\); it shrinks toward the heavy scalar limit.

Fifty-six continuation records and fourteen joint center, outer-domain and collocation refinements are archived. The largest integrated scalar-flux or mass-ledger mismatch is \(3.21\times10^{-10}\) in these units. The largest refined shift in \(J_b\) is below \(5\times10^{-12}\). These are reproducibility checks, not interval enclosures. A naive fixed-GR seed at \(m=0.5\) gave a singular Jacobian; continuation from the \(m=0.75\) branch recovered it. This was a seed failure, not evidence of nonexistence. The mass check uses \(M=r(1-p^2)/2\) and \(M'=r^2p(q^2/2+V+D_E)\), retaining the sign of \(p\) on the reversed interval.

**Scope and next test.** [De Felice and Tsujikawa, \(f(R)\) Theories](https://doi.org/10.12942/lrr-2010-3) provide the established scalar-tensor setup; [The spherical quadratic-gravity configuration study](https://arxiv.org/abs/2403.16741) concerns static configurations, not this screened dust initial-value gate. No literature priority is claimed. CP105 does not evolve the cloud, test global completeness, or establish how these time-symmetric necks could assemble naturally. If screening is dropped but time symmetry is retained, write \(A_\phi=n_E(n_E\phi)\) in Gaussian normal time. Both the spatial scalar equation and the conformal time acceleration add \(-rA_\phi/\sqrt3\) to the radius-Hessian sum, so the parenthesis in the null Hessian gains \(2A_\phi/\sqrt3\). A positive null Hessian therefore requires \(A_\phi<-V_\phi/2-(q^2+D_E)/\sqrt3\). This is a local threshold, not a demonstration that infall can supply it. The next test is to bound it from a causal retarded preparation or evolve an admissible family that crosses it.

