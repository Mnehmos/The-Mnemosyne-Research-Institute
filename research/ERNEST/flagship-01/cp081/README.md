---
title: "Ernest Flagship 01 | CP081"
subtitle: "The dressed scalar pair binds, but its mediator focuses"
---

# Result

A charge-conserving finite-volume test of CP080 recovered the signed Cartan
contact, but only after retaining both charge branches of the scalar field
and subtracting vacuum and one-body shifts. The same calculation gives a
separate obstruction: at leading weak coupling, **the dressing scalar's
vacuum-subtracted kinetic null stress is nonnegative for every fermion
state in the tested degenerate zero-momentum channel**. This is not a
statement about the sign of the total stress. No curved geometry or
collapse is modeled here. Related to Issue #14; follows draft PR #97.

## Conserved charge and connected binding

Project onto degenerate positive-energy fermion pair orbitals of energy
`E` per fermion and one spatially uniform complex scalar mode of mass
`M>2E`. Put `D=sum_r f_r c_(r,down)c_(r,up)` (absorb a common pair
phase into the couplings). Scalar particle and antiparticle operators are
`a,b`. In oscillator units the Hermitian Hamiltonian is
\[
 H=E N_f+M(a^\dagger a+b^\dagger b)+\kappa
       [(a^\dagger+b)D+D^\dagger(a+b^\dagger)] .
\]
The normal-ordered conserved charge is `Q=N_f+2(n_a-n_b)`. This retains
one frequency of each charge, not all relativistic modes. Put
`d_-=M-2E`, `d_+=M+2E`. The second-order degenerate no-scalar
Hamiltonian is
\[
 \Delta H=-\kappa^2\left(\frac{D^\dagger D}{d_-}
                +\frac{DD^\dagger}{d_+}\right).
\]
The first intermediate state removes a fermion pair and adds a particle;
the second adds a pair and an antiparticle. Because
`[D,D†]=sum_r |f_r|²(1-n_(r,up)-n_(r,down))`, normal ordering the
second entry yields a vacuum term, a quadratic term and the missing
connected four-fermion term. The connected coefficient is
\[
 -\kappa^2\left(\frac{1}{M-2E}+\frac{1}{M+2E}\right)
       =-\frac{y^2}{V[M^2-(2E)^2]},
 \qquad \kappa=\frac{y}{\sqrt{2MV}}.
\]
This is the CP080 pair pole, with the Hamiltonian sign, for total spatial
momentum zero. There is no claim of reconstructing the other crossed
channels. For one orbital the observable that isolates it is
`E_(Q=2)+E_(Q=0)-2 E_(Q=1)`. The odd sector is blocked; the vacuum
shift is physical in the finite truncation and must not be silently
discarded. Keeping only the scalar particle retains just
`(M+2E)/(2M)` of the connected coefficient. At `M=24,E=.65` this is
0.527083, despite close tree-level contact matching in the **full**
two-charge model. One-sided scalar exchange can therefore look almost
correct near the pole and still miss half of the far-detuned contact.

## Metric stress of the retained mode

For either null direction normalized with `k^0=1`, the uniform scalar
mode has `Tkk=2|dot S|²`. Quantization and free-vacuum normal ordering
give the wave's exact projected operator
\[
 V:T_{kk}^S: = M(n_a+n_b-a^\dagger b^\dagger-ba).
\]
Do not replace this by boson number: the interference term contributes
at the same order. For an adiabatically dressed fermion state with no
real scalar excitations in the unperturbed state, the one-quantum
occupations contribute
`M kappa²(D†D/d_-²+DD†/d_+²)`. The two-quantum dressing produces the
coherence contribution `-kappa²(D†D/d_-+DD†/d_+)`. Their sum is
\[
 V:T_{kk}^{S,\rm eff}: =
 2E\kappa^2\left(\frac{D^\dagger D}{d_-^2}
                        -\frac{DD^\dagger}{d_+^2}\right)
       +O(\kappa^4).
\]
The dressed vacuum itself is negative in this **free-subtracted scalar
sector**. Subtract the interacting vacuum consistently and define
`B=sum_r |f_r|²(n_(r,up)+n_(r,down))`. The excess at this order is
\[
 V\Delta T_{kk}^{S,\rm eff} =
 2E\kappa^2\left[
   (d_-^{-2}-d_+^{-2})D^\dagger D +d_+^{-2}B\right]
 +O(\kappa^4) \succeq 0 \quad\text{at order }\kappa^2.
\]
This is an operator result in the degenerate no-scalar manifold, not
merely a property of one condensate ansatz. Both terms are
positive semidefinite for `M>2E>0`; no ordering or phase of a
fermionic paired seed can flip this leading scalar contribution.
It is not known to hold for independently excited scalar states,
nondegenerate or nonzero-momentum dressings, higher orders, or the
combined fermion-plus-scalar null stress.

A separate stationary check uses the virial of the two scalar oscillator
coordinates: with the Yukawa source linear in their coordinates,
`<p²>=M²<q²>+<H_Y>`. Consequently the exact untruncated stationary
identity is `V<Tkk^S>_free-sub= <H>-E<N_f>-<H_Y>/2`. The finite
oscillator cutoff need not respect it on arbitrary states; the tested
low eigenstates satisfy it to 1.95e-14.

## Exact controls and failures

- 60 seeded complex 2-, 3-, and 4-pair examples: independent Schur
  complement, CAR normal ordering, and stress reconstruction agree to
  9.20e-16, 6.11e-16, and 7.11e-15 respectively; vacuum-subtracted
  positivity identity error at most 3.98e-15.
- 8 mediator masses with `E=.65, V=(2 pi/.6)^3` and
  `y²=3 pi (.01) M²`; 3 reduced couplings confirm the perturbative
  coefficients. Increasing individual oscillator caps from 4 to 12
  changes the selected energies/observables by at most 2.93e-14.
  Bare-quench energy and norm drift are under 1.6e-15; each matrix
  entry conserves Q by construction.
- At `M=2`, the exact connected binding is -1.42097e-4; the dressed
  scalar excess times V is +2.27421e-4. Starting with a bare fermion
  pair and no scalar instead gives a nonstationary excess, with
  first-20-time average +5.25154e-4. The bare trajectory is a preparation
  control, not energy supplied by a collapsing system. No negative scalar
  excess was seen on its sampled grid for these eight parameter choices.
- At `M=1.31` the physical-coupling dressed excess is 0.28346 in the
  same units, versus leading-order 0.699 to three significant figures.
  Do not use a near-pole derivative expansion; at full test coupling the
  detuning 0.01 is comparable to the mixing matrix element.

## Decision

A negative contact binding energy is not a negative optical source.
The scalar channel joins the model with a stress contribution that
opposes the desired defocusing in the controlled degenerate dressing
limit. Next, test the **interacting fermionic kinetic contribution** and
matched scalar stress together on a projected planar packet, with a full
operator calculation and the paired-vacuum subtraction. Determine whether
a sign survives increasing mode support before attempting admissible
spherical initial data. No sustained two-way expansion is established.

Reproduce: `bash reproduce.sh` (Python, NumPy and SciPy).
For Hamiltonian matching and the distinct roles of self-energies and
two-particle operators, see [Glazek, Renormalization of Hamiltonians in
Light-Front Fock Space](https://arxiv.org/abs/hep-th/9706212).
The benchmark above is an equal-time finite oscillator model, not a
light-front renormalization or gauge Ward identity.
