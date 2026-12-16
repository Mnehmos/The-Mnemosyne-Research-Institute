---
title: "CP248 | Why matched phases bend light differently, but not everywhere"
author: "Levario Ramirez"
date: "16 December 2026"
---

## In plain language

In the torsion-free shell model, two configurations can start with the same geometry and stress and bend light differently later. The new proof explains why the difference was so hard to see: it starts at the **sixth power of time** for the radial light-ray slope. It also proves a tradeoff. A change that improves both light-ray slopes at one part of the shell must worsen them somewhere else at that leading order. This is a comparison between two model preparations, not a proof that any ray turns around.

## What is exact

Let \(\Delta\) mean the difference between the opposite, flux-compensated spinor phases of [CP247](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/268). For the null slope \(U_\pm\), derivatives zero through five agree initially. The same sixth derivative applies along either ray:
\[
L=D_\pm^6\Delta U_\pm
  = \frac{256\pi G\sin^2\theta\cos\theta\,\lambda^5}{R^2}
      \partial_x\!\left( a^2\alpha_x^3/\lambda^4 \right).
\]
Here \(R\) is areal radius, \(x\) starts as proper radius, \(a\) is the spinor envelope, \(\alpha\) is its radial phase angle, and initially \(\lambda=1/R\). The quantity inside the derivative vanishes at both edges of a smooth compact shell. If the phase varies where matter is present, it must rise and fall somewhere. That proves the positive-weight integral of \(L\) is zero and explains the two signs in the figure. The angular Ricci eigenvalue, an invariant curvature reading associated with the symmetry spheres, has a corresponding difference beginning at fifth order.

![The sign-changing phase (blue) has the largest effect. The zero crossing is not the zero of the phase itself; it is where the weighted phase-gradient term turns around. Uniform phase gives zero exactly.](balance.png){width=94%}

\newpage
## Independent checks

- **Exact algebra:** propagate the two-point spinor matrix in midpoint and separation coordinates. The compensation removes its first-order scalar difference in separation. A symbolic calculation with arbitrary common metric coefficient jets returns zero differences in the angular spin source through order four and the stated fifth-order coefficient.
- **Fully coupled Taylor replay:** independently propagate the two chiral fields and metric with 70 decimal digits, keeping time and spatial derivatives through total order 11. Four nonconstant tests and an additional radius for the sign-changing phase reproduce the formula, including the opposite signs at \(R=1.32\) and \(R=1.64\). The uniform control cancels. At \(R=1.32\) the analytic sixth derivative is 80.688945 in model units. At \(t=0.0001\) the two slopes differ by approximately \(1.12\times10^{-25}\), illustrating why the onset is invisible to ordinary double-precision time evolution.
- **Separate short evolution:** the unchanged CP247 finite-difference/RK4 engine, in extended precision on a constraint-solved local slab, gives slope differences \(1.094\times10^{-11}\) outward and \(4.127\times10^{-12}\) inward at \(t=0.02\), agreeing with the order-ten optical series to within 0.02% at the finest half-CFL run. At \(t=0.04\) the series differs by up to 2.3%; neither the sixth coefficient nor the truncated series is a late-time model.
- **Whole-shell sign budget:** for the strongest sign-changing phase the sixth derivative peaks at \(+212.51\) and \(-83.93\), crossing at \(R=1.50404\). Its integrated positive and negative pieces are \(+324.39437\) and \(-324.39437\) under the analytic weight \(R^2/\lambda^5\); the computed cancellation residual is below \(9\times10^{-12}\).

## What this does not establish

A positive slope difference can simply mean less convergence than the control. The theorem compares phases in smooth, initially geometrically time-symmetric, classical commuting massless shells with the contact interaction off. It does not establish a finite-time bound, a quantum preparation, a turnaround in either configuration, or a general prohibition on collapse reversal. [Ventrella and Choptuik](https://arxiv.org/abs/gr-qc/0304007) address critical Einstein-Dirac collapse; [Hayward](https://arxiv.org/abs/gr-qc/9408002) supplies the spherical trapping and mass benchmark. Neither result is contradicted.

**Next test.** Reconstruct constrained data that are already contracting as measured in the matter energy frame. Match incoming stress and geometry first; test both null directions, trapped-sphere diagnostics and density before any phase optimization.

**Replay.** THEORY.md gives the derivation. Run "bash replay.sh" for exact symbolic checks, coupled jets, the whole-shell test, and the unmodified parent solver short evolution. The archive includes the original CP247 input and solver files.
