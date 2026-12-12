---
title: "Ernest Flagship 01 | CP082"
subtitle: "The dressed planar pair loses its dark-ray defocusing channel"
---

# Result

Including the mediator and the interacting fermion kinetic term removes the
leading negative null-stress effect on a free-dark ray in a controlled planar
model. The proof does not require equal fermion energies or a spatially
uniform scalar: it holds on any fixed unperturbed energy block with a finite
set of strictly transverse modes. The crucial comparisons use the same
dressed vacuum for both sectors. This rules out a perturbative mechanism in
this projected model, **not** collapse reversal in a local relativistic
quantum field theory. Related to Issue #14; follows draft PR #98.

## Model and diagnostic

Use a periodic flat box of volume V and finitely many positive-energy
fermion modes, all with p_z=0 and energies E_i>0. For each scalar momentum
label r, retain both charges with momenta +P_r and -P_r, both transverse,
energy w_r. The interaction is
\[
 H_Y=\eta\sum_r \kappa_r[(a_r^\dagger+b_r)D_r
                                  +D_r^\dagger(a_r+b_r^\dagger)],\qquad
 D_r=\sum_{i<j} C_{r,ij}c_j c_i .
\]
Here eta is a weak-coupling bookkeeping parameter and kappa_r is real.
D_r carries momentum P_r when testing a translationally invariant
Hamiltonian; the algebraic identities below even permit general pair
coefficients. Scalars in distinct fields are added only after computing
each field's stress, not coherently mixed. Restrict to the low scalar-dressed
subspace of a fixed free fermion energy and charge, separated from scalar
excitations and neighboring energy levels. Require w_r greater than all
coupled pair-energy sums Omega=E_i+E_j. No real scalar wave is put into
the initial data.

On either ray put `F=sqrt(V) (I -/+ alpha_z)^(1/2) Psi` with its component
operators `F_s=sum_i f_(s,i)c_i`, at the selected transverse point.
The free-dark condition is `F_s psi=0` for every component. Since p_z=0,
the projected fermion kinetic diagnostic is
\[
 V T_{kk}^f=\sum_s\left[\tfrac12\{H,F_s^\dagger F_s\}
                                        -F_s^\dagger H F_s\right].
\]
The second H is in charge Q-1. This retains the interaction time derivative,
unlike a frozen-free trajectory with a separate contact term. Use the exact
retained scalar kinetic tensor and subtract the same interacting vacuum in
both terms. The box projection is not a metric-covariant regularization of
a continuum Hilbert tensor.

## Why the fermion dressing cannot help a dark ray

The first-order state has a charge-plus scalar with a removed pair and a
charge-minus scalar with an added pair. All pure annihilating pair terms
commute with every F_s, so annihilating the dressed state on the ray kills
the first branch. In the second branch it leaves one fermion creation,
\[
 F_s|\psi_\eta\rangle=-\eta\sum_r
 b_r^\dagger\sum_j u_{rsj}c_j^\dagger|\psi\rangle+O(\eta^2),
 \qquad
 u_{rsj}=\sum_i\frac{f_{s,i} C_{r,ij}^*}{w_r+E_i+E_j}.
\]
Scalar labels and final fermion creation energies are orthogonal since the
input has fixed free energy. The diagnostic weights this branch by the
negative gap `-(w_r+E_j)`. The dressed vacuum contains precisely the
same branch but without Pauli blocking. Thus vacuum subtraction converts
the leading fermion result to a **positive** weighted sum of blocked
creation probabilities:
\[
 V\Delta T_{kk}^f/\eta^2\longrightarrow
 \sum_{r,s,\epsilon}(w_r+\epsilon)\langle A_{rs\epsilon}^\dagger
 A_{rs\epsilon}\rangle,\qquad
 A_{rs\epsilon}=\sum_{E_j=\epsilon}u_{rsj}^*c_j.
\]
No fixed-energy dark state can make this coefficient negative. This also
applies to superpositions within a free energy block, including nonstationary
superpositions of the split interacting levels in that block.

## Transverse scalar interference does not reopen the sign

Split D_r into pair-energy components D_(r,Omega). First-order oscillator
occupation terms and second-order particle-antiparticle coherence must both
be kept. Between fixed-free-energy vectors only equal Omega components can
interfere. Let `z_r=kappa_r sqrt(w_r) exp(i P_r dot x)`, let
`L_(ra)=sum_b C_(r,Omega;ab) c_b` using the antisymmetric coefficient
matrix, and sum repeated r,t,a explicitly. For each Omega the leading
vacuum-subtracted scalar operator is the sum of
\[
 4\Omega^2 \left|\sum_r\frac{z_r D_{r\Omega}}{w_r^2-\Omega^2}\right|^2
 \, +\!
 \sum_{r,t,a}\frac{2\Omega\, z_r^*z_t}{(w_r+w_t)(w_r+\Omega)(w_t+\Omega)}
 L_{ra}^\dagger L_{ta}.
\]
Here operator modulus square means X dagger X. The first term is one
positive square; in the second, `1/(w_r+w_t)` is a positive Gram kernel
because it is the integral of two decaying exponentials on a positive
half-line. In particular it would be wrong to drop all cross-mode
coherence to make the result positive; positivity holds **with** it.
The identity follows by moving D_t D_r dagger into normal order. The
two denominators for the ordered pair part obey
\[
 \frac{1}{(w_r+w_t)}\left[
 \frac{1}{(w_r-\Omega)(w_t-\Omega)}-
 \frac{1}{(w_r+\Omega)(w_t+\Omega)}\right]
 =\frac{2\Omega}{(w_r^2-\Omega^2)(w_t^2-\Omega^2)}.
\]
Uniform CP081 is the one-mode special case. Nontransverse scalar momentum
would change the derivative weights, so this proof deliberately makes no
claim for it. Nor does it cover coherent mixing of different free energies.

## Tests and failure boundaries

- Exact charge-sector diagonalization, using an orthogonal map of the
  no-scalar bare subspace to the separated dressed band, checks 28 complex
  pair controls with degenerate and split energies. Maximum small-coupling
  coefficient error 6.45e-6. A separate direct two-step Fock computation
  checks 48 cases with three scalar modes and phases: maximum mismatch
  5.58e-16, smallest tested eigenvalue +0.000511, and dropping cross
  terms changes entries by as much as 0.3572.
- A physical chiral form-factor control uses eight transverse momenta/spins
  in the CP079 shell, m=.25 and E=.65, one uniform charged left-left
  scalar channel. All 28 bare two-particle states are included; each ray
  has a 15-dimensional dark subspace. At M=2,4,12 their least leading
  combined coefficients in V Tkk/kappa² are .00268927, .000868137 and
  .000105582. The least eigenvalues of the full dressed, vacuum-subtracted
  kinetic-plus-scalar matrix at the CP081 example coupling are
  2.20773e-7, 1.42519e-7 and 5.18774e-8, respectively, for both rays.
  Those numbers describe this projection and one scalar charge channel,
  not the full set of CP080 matter fields.
- At fixed finite dimension, strict positivity on the free-dark subspace
  implies positivity of the complete dressed diagnostic at sufficiently
  small coupling: its bright block is already strictly positive, and
  the dark-bright mixing enters its Schur complement at fourth order.
  The gap depends on the model. It disappears in the massless chiral
  control with uncoupled modes. This sets a limit on any uniform claim.
- At M=2, kappa=.008, scalar caps 2 and 3 agree on the smallest full
  eigenvalue within 7e-15; cap 1 gives a visible error (1.47e-10).
  The matrices conserve charge exactly. The exact cyclic evolution
  stays in the chosen dressed band and cannot produce a negative finite
  sampling average where that band matrix is positive.
- Free-vacuum subtraction alone leaves a negative fermionic virtual
  contribution even in the dressed vacuum. That negative term is not a
  collapse source; using different vacuum conventions in different
  sectors would misidentify it.

## Decision

The specific weak, transverse, free-dark interference route has lost its
leading source after including dynamical dressing. Do not spend another
cycle tuning the same degenerate dark seed. Next test a sharp remaining
escape: mixed free-energy coherence and how long its cross-block negative
stress can persist under self-consistent dynamics. If it is transient only,
pivot to a physically distinct collapse matter mechanism with conservation
and characteristic checks. No spherical PDE or claim about child universes.

Reproduce with `bash reproduce.sh`. Compare [Fewster and Mistry's free
Dirac energy-density inequality](https://arxiv.org/abs/gr-qc/0307098) for
the role of free spectral positivity; their result is a timelike bound,
not a proof of this interacting projected null statement. CP080/081
supply the matching and both scalar charge sectors.
