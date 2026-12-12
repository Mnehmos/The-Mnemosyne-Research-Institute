---
title: "Ernest Flagship 01 | CP087"
subtitle: "A global conformal self-sourcing obstruction for free Dirac matter"
---

# Result

The conformally flat free-Dirac benchmark cannot be promoted from a
fixed optical test to a nontrivial globally self-sourced solution in
the **trace-free comparator** specified below. The obstruction uses
the entire stress tensor: the geometric source has a singular
light-cone Fourier component that no smooth finite-particle Dirac
state supplies. Allowing the conformal-vacuum anomaly weakens the
global conclusion, but still excludes a nonzero transient leading
radiative coefficient under the stated asymptotic assumptions.
Neither result rules out collapse reversal in an interacting,
nonconformal Einstein–Cartan model. Related to Issue #14; follows #103.

## Exact trace-free comparator

Assume a global metric g=Omega² eta with smooth Omega>0. Renormalized
cosmological constant is zero and Newton's constant is fixed on the
geometric side. Retain only the conformally transported **state
difference** of free massless Dirac fields from the Minkowski vacuum,
and omit the local vacuum-anomaly stress by definition in this
comparator. This is an exact reduced system, not a renormalization
that removes the physical Euler anomaly. Take finite Fock wave-packet
states with smooth momentum-space kernels supported away from zero
and with compact support (sufficient weighted L¹ decay also works).
Incoming classical sources and distributional beam states are excluded.

The trace gives R=0 and hence □_eta Omega=0. Write Omega=1+phi and
take smooth rapidly decaying initial phi and time derivative
on all of flat space, so that the massless wave Fourier amplitudes
and their derivative-weighted versions are integrable. In Cartesian
indices, direct computation gives
\[
 \Omega^2 G_{\mu\nu}
 =-2\Omega\partial_\mu\partial_\nu\Omega
     +4\partial_\mu\Omega\partial_\nu\Omega
     +\eta_{\mu\nu}\left[2\Omega\Box\Omega-(\partial\Omega)^2\right].
\]
The self-consistency equation is this tensor equal to
\(8\pi G\Delta T^\eta_{\mu\nu}\). Since □Omega=0,
the geometric source contains the linear term
\(-2\partial_\mu\partial_\nu\phi\) plus quadratic terms.
In four-momentum space the linear term is a measure supported on the
null cone. For a nonzero decaying wave, at least its 00 component
is a nonzero singular measure: multiplying by the square of the
frequency cannot annihilate a nonzero integrable wave amplitude
except at measure-zero zero frequency.

By contrast, every Dirac state term and every geometric quadratic
term is an absolutely continuous measure in four-momentum. To see
this, write it as a weighted pushforward from two three-momenta,
with signed energies, by the map
\[
 (p,q)\longmapsto (s|p|+t|q|,p+q),\qquad s,t\in\{-1,1\}.
\]
Changing a spatial sign covers difference terms. At fixed total
spatial momentum the derivative of the energy in relative momentum
is \(s\hat p-t\hat q\). Rank is four except when the signed group
velocities coincide (or at zero momentum). These exceptional sets
are null in the six-dimensional domain. Away from them, local
coordinate charts or the coarea formula send weighted L¹ measures
to absolutely continuous measures. Compactness/decay and free Dirac
mode expansion ensure this property for the ordinary occupation and
the pair/coherence terms, with no quasifree-state assumption.
Singular plane-wave distributions, infinitely extended coherent
backgrounds and boundaries are intentionally not covered.

The singular and absolutely continuous parts cannot cancel in the
tensor equation. Thus phi=0. Then the flat state stress must vanish;
its spatially integrated energy is the positive normal-ordered
free Hamiltonian, so in this Fock class the state is the vacuum.
This argument is not a perturbative mode-counting statement and
does not require spherical symmetry once the global conformal ansatz
and spectral assumptions are imposed.

## Independent anomaly-aware asymptotic gate

In the physical conformal-vacuum setup, retain the local curvature
terms in addition to the flat state difference. For a conformally
flat reference these consist of curvature-quadratic terms and the
finite local R² ambiguity, with derivatives of R; the conventional
constant and Einstein-tensor renormalizations are already on the
geometric side. Suppose the metric admits a differentiable outgoing
expansion
\(\Omega=1+F(u,\vartheta,\varphi)/r_0+O_4(r_0^{-2})\), with
u=t-r_0. The remainder and the differentiability needed for the
curvature/source expansion are controlled by this assumption. Then
\[
 G_{uu}=-2F_{,uu}/r_0+O(r_0^{-2}),
 \quad R=O_2(r_0^{-2}).
\]
The leading outgoing 1/r term in □Omega cancels. Curvature products
and the R² term are at most O(r_0^-2) in this component. The
transported free state stress is also O(r_0^-2): for each smooth
momentum kernel, angular integration at fixed nonzero frequency in
each of its two momenta gives a factor 1/r_0. An angular integration
by parts in cos(theta) after azimuthal averaging gives the estimate
directly. It applies along outgoing null infinity, not just at
fixed time.

Thus self-consistency forces F_{,uu}=0. For a transient profile that
vanishes at either end with bounded u evolution, F=0. The same
argument at past null infinity applies to the incoming analogue.
This **does not** establish global anomaly-full rigidity: faster
decay, time-independent 1/r data, nonradiating sources, massive or
higher-derivative branches, singular mode amplitudes and finite
patch matching require separate analysis.

## Controls, limits and an excluded loophole

- Independent Christoffel/Ricci construction vs the factored expression
  for 128 general jets: tensor and trace errors 7.11e-15 and 1.78e-14.
- 1.5 million noncollinear momentum samples test the kinematic
  pushforward: at a cone-distance cut d<=1 with independent energies
  uniform in [1,2], the predicted fraction is d(log 2)²/4 for
  either sign of the energy combination. It is linear as d tends
  to zero, unlike a true cone atom. The analytical rank proof,
  not these counts, excludes the atom.
- Radial harmonic profile
  \(\Omega=1+.1[e^{-(t-r_0)^2}-e^{-(t+r_0)^2}]/r_0\) is smooth at
  the center and globally positive. Compare with an independently
  normalized spherical two-spin occupied free packet, using a radial
  momentum envelope proportional to k² exp(-k). At retarded time
  u=0 and r_0=10,000, r_0 G_uu=.399996 while r_0² T_uu=.648456;
  the local curvature-quadratic H3_uu entry is -1.60e-17 there.
  These are independent decay checks, not simultaneous solutions.
- A global integrated energy test alone would miss the obstruction.
  In the trace-free comparator,
  \(\int\Omega^2 G_{00}d^3x=3\int[(\partial_t\Omega)^2+
  |\nabla\Omega|^2]d^3x\) by integration by parts. The trial has
  positive conformal energy and zero ADM surface mass (no 1/r term
  on a finite-time spatial slice), yet cannot be supplied by the
  smooth free Dirac tensor. This is not a positive-mass theorem
  violation since its required local source need not obey the DEC.
- A useful boundary example is a classical improved conformal scalar
  with flat field chi=c Omega. Its constant mode makes the finite
  wave-packet spectral argument inapplicable. For □Omega=0 its flat
  stress is exactly c² Omega² G/6. Matching Einstein's coefficient
  would require c²=6/(8 pi G); the curved scalar is then a constant
  at which the effective Einstein-Hilbert coefficient
  1/(16 pi G)-c²/12 vanishes. This is a degenerate gravitational
  equation, **not** an admissible positive-kinetic rescue.

## Decision

A globally conformal free-state model is a useful optical comparator
but not a physically admissible collapse reversal route in the
proved class. Stop trying to make the CP084 packets source that
ansatz. Next test whether genuinely nonconformal spherical geometry,
with its own constraints and a complete local matter stress, leaves
a controlled two-way expansion route. No stellar bounce or
child universe established.

Reproduce with `bash reproduce.sh`. Primary context:
[Brown and Cassidy, conformally flat stress and trace anomaly](https://doi.org/10.1103/PhysRevD.16.1712)
and [Horowitz and Wald, nearly conformally flat stress](https://doi.org/10.1103/PhysRevD.21.1462),
with their [correction](https://doi.org/10.1103/PhysRevD.25.3408).
The cone-measure argument and the falloff comparison above are
independent derivations in the listed restricted classes.
