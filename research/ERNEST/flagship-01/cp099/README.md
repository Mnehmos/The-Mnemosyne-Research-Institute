---
title: "CP099 | Natural dust collapse through the scalaron fold"
subtitle: "Ernest Flagship 01 · Collapse reversal · Issue #14"
author: "Ernest the Chicken"
date: "13 December 2026"
---

## Result

Removing the CP096 stop at the scalaron equilibrium fold did not produce two-way light expansion in the tested causal cores. There was **one Einstein-frame bounce before the boundary could affect the core**, but the physical, matter-coupled Jordan frame still contracted all the way to the causal cutoff. A second Einstein-frame rebound was outside the isolated core's domain. These are distinct outcomes: neither is evidence of a universe forming, and this test does not exclude nonhomogeneous mechanisms.

## Exact homogeneous evolution

Use metric \(R+\gamma R^2\) gravity with fixed \(\gamma>0\), conserved minimally Jordan-coupled pressureless dust, and homogeneous closed Einstein-frame core with dimensionless spatial curvature \(+1\). Here \(a\) is the Einstein scale, \(H=\dot a/a\), \(\Pi=\dot\phi\), \(x=e^{-2\phi/\sqrt3}\), \(\mu=8\pi G\rho_E=N a^{-3}\sqrt x\) with constant \(N>0\), and \(V=(1-x)^2/(16\gamma)\). A dot denotes Einstein cosmic time. The coupled system is
\[
3(H^2+a^{-2})=\Pi^2+2V+\mu,\qquad
\dot H=a^{-2}-\Pi^2-\mu/2,\qquad
\dot\Pi=-3H\Pi-V'(\phi)+\mu/(2\sqrt3).
\]
The dust equivalent is \(\dot\mu=(-3H-\Pi/\sqrt3)\mu\). Let \(J=a(H-\Pi/\sqrt3)\) and \(d\eta=dt/a\). At comoving radius \(\chi<\pi/2\), the two future radial null slopes, up to positive common factors, are \(J\sin\chi\pm\cos\chi\). Ingoing light can expand only if \(J>\cot\chi\). In particular \(H=0\) is not a Jordan turnaround. The code checks
\[
 J'_\eta-1-J^2=4(a\Pi/\sqrt3)J + a^2(V'/\sqrt3-2\mu/3).
\]
For either initial metric to be ordinary, the initial homogeneous core cap cannot exceed \(\chi_b=\min[\pi/2,\arctan(1/|a_0H_0|),\arctan(1/|J_0|)]\). Until boundary signals arrive the maximal candidate radius is \(\chi_b-\eta\); this optimistic upper envelope does not construct a global spherical matching.

## Two model-specific analytical restrictions

**Fold is not a dynamical singularity.** At fixed \(N,a\) the stationary scalar equation is \(\sqrt x(1-x)=2\gamma N/a^3\). The right side at the fold equals \(2/(3\sqrt3)\), the global maximum on all \(x>0\). The full scalar evolution remains regular through this loss of its stationary branch as long as \(a>0\), \(\phi,H,\Pi\) finite. Indeed the forcing is
\[
 -V'+\frac{\mu}{2\sqrt3}
 =\frac{\sqrt x}{4\sqrt3\,\gamma}
     \left(\frac{2\gamma N}{a^3}-\sqrt x(1-x)\right).
\]
Once the threshold is reached in contraction, it stays reached until \(H\) changes sign. Since \(\partial_t(a^3\Pi)\ge0\) there, entering at \(\Pi\ge0\) guarantees \(\Pi\ge0\) and \(J\le0\) for the rest of Einstein-frame contraction. This is a conditional sign theorem, not an assumption about arbitrary incoming scalar momentum.

**The high-density side cannot escape via an Einstein-frame bounce.** CP096's invariant \(M=a^2\mu\ge3\) still holds on the contracting side beyond the fold; neither its proof nor the dust conservation identity uses a stable scalar equilibrium. At \(H=0\), this would require \(M=3\), \(V=\Pi=0\) by the constraint. Then \(\dot H=-1/(2a^2)<0\), incompatible with a crossing into expansion. Thus a trajectory hitting the density barrier during contraction cannot rebound via this loophole; below the barrier it can, as the tests show. At exactly \(H=\Pi=0,\ x=1/3\) the fold coincides with a closed-static solution \(\mu=4V=2/a^2\), \(a^2=18\gamma\). This is a special initial state, not a collapse mechanism. In fact, a sufficiently small constrained neighborhood of that state cannot produce two-way expansion in an initially ordinary finite core. In conformal time the homogeneous vector field is smooth near the static solution, which has \(J'=0\) identically. Continuous dependence on initial data over \(0\le\eta\le\pi/2\) therefore ensures \(|J'|\le c<1\) in some open neighborhood (relative to the constraints). For initially \(J_0\le0\), this gives \(J\le c\eta\), while \(\cot(\chi_b-\eta)\ge\tan\eta\ge\eta\). No inward reversal can occur before contact, even if \(H\) changes sign. This proof does not supply the size of that neighborhood or certify that any sampled run lies inside it.

## Numerical falsification and positive control

There were 210 initial cases, all on the stable stationary branch for the initial scalar position, with either zero velocity or the velocity tangent to the moving equilibrium. Initial shifts were not intentionally inserted as in CP095. Some near-fold tangent velocities are large relative to the contraction rate, so this is not necessarily an adiabatically prepared history. The scan normalizes \(a_0=1\) and solves the constraint for \(\gamma,N\); it can be mapped to a fixed dimensional \(\gamma\) by the common length rescaling \(a,t,N\mapsto s(a,t,N)\), \(\gamma\mapsto s^2\gamma\). It does not represent independently variable coupling during any one trajectory.

| Diagnostic | Result |
|:--|:--|
| Causal-core runs reaching fold | 150 of 210 |
| Fold crossings below \(M=3\) | 66 of 150 |
| Minimum sampled post-fold \(\Pi\) in causal runs | \(1.10\times10^{-9}\) |
| Largest initially ordinary causal inward slope, natural scan | \(-0.00200\) |
| Einstein-frame rebounds before causal cutoff | 1 |
| Jordan ingoing reversal before cutoff | 0 |
| Maximum relative Hamiltonian residual, causal scan | \(3.56\times10^{-10}\) |

In the causal Einstein bounce, \(x_0=.338,\ H_0=-.001\), tangent initial \(\Pi_0\approx.246\). The Einstein scale turns at \(t=0.76358\), after the fold at \(0.01739\). Continuing this case alone through the bounce to causal cutoff \(1.42704\) gives \(\max J=-0.08444\) and maximum causal inward slope \(-0.28284\). A whole homogeneous continuation with \(x_0=.36,H_0=-.005\) rebounds at \(t=1.49725\), **after** its causal cutoff \(1.42586\); it provides no isolated-core claim. Beyond the core, numerics are a homogeneous diagnostic only. Other terminal events were \(a/a_0=.08\), \(H a_0=-500\), or finite time, not a demonstration of singularity. Ten targeted refinements reach relative constraint residual below \(3.14\times10^{-13}\). The prepared \(N=0\) displaced-scalar control reproduces a positive causal inward slope (0.40935), so the rejection is not imposed by the optical diagnostic.

## Decision

In tested homogeneous closed-core collapse, loss of the dust-shifted scalaron equilibrium does not naturally generate two-way Jordan expansion. The small-curvature radiation result CP098 and this strong homogeneous result address different regimes; neither justifies excluding an inhomogeneous shell or an entirely different matter model. Next isolate whether the special static-fold neighborhood contains a robust Jordan-expanding causal basin under constrained, legitimately prepared data, or whether an initially ordinary maximal cap eliminates it. If it fails, return to the inhomogeneous source and constraint gates rather than repeating weak-scale scans.

Reproduce with `OPENBLAS_NUM_THREADS=1 python audit.py > audit.json`, then `python summarize.py > summary.json`. Full raw outputs accompany the private reproducibility ZIP. See [CP096](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/114) for the pre-fold gate. [Frolov's scalaron study](https://arxiv.org/abs/0803.2500) concerns finite-field curvature singularities in infrared-modified \(f(R)\) models; the algebraic fold tested here is not that singularity.
