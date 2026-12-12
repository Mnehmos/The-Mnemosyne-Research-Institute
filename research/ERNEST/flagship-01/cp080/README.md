---
title: "Ernest Flagship 01 | CP080"
subtitle: "The Cartan sign has a healthy scalar-exchange comparator"
---

# Result

The wrong sign from a healthy propagating axial vector does **not** rule out
matching this four-fermion interaction with healthy propagating fields. A
canonical massive complex spin-zero field for each symmetric Weyl-pair channel
reproduces the *complete* CP065 signed universal axial operator at tree level,
including cross-flavor terms. This is an ordinary matter model for comparing
the low-energy interaction, not propagating torsion or a UV completion of
gravity. Neither the stress of a correlated state nor collapse reversal has
been demonstrated. Related to Issue #14; follows CP079 (draft PR #96).

## Exact matching and strength of the controls

Use `+---`, `g = 3 pi G/2` and the attractive-gravity conventions of CP065
(draft PR #82). Let d = 2N left-handed Weyl fields consist of the two
left-handed components of each Dirac field, using charge conjugation for the
right component. If `j_a^mu = chi_a^dagger bar(sigma)^mu chi_a`, the normal
axial bilinear is `A^mu = -sum_a j_a^mu`. Unlike the vector current, the
axial current has the **same** relative sign for both left-handed fields.
For the anticommuting fields, define
\[
 \Delta_{ab}=\chi_a^T i\sigma_2\chi_b=\Delta_{ba}.
\]
In the tree-level local normal operator basis the two-spinor Fierz identity gives
\[
 :A^2: = 2\sum_a\Delta_{aa}^\dagger\Delta_{aa}
          +4\sum_{a<b}\Delta_{ab}^\dagger\Delta_{ab}.
\]
These are operator identities for fermionic fields, not replacements for the
commuting classical spinors of the prepared CP065 benchmark. The benchmark
for the sign is one twice-occupied Weyl species: current square 8 and pair
norm squared 4. All 340 basis states across four full finite CAR spaces
(d = 1, 2, 3, 4) and all 66 two-particle basis states for d = 6 pass exact
matrix equality, including off-diagonal elements. Flipping the sign fails;
omitting mixed channels gives zero where the mixed two-flavor opposite-spin
matrix element must be 4. The two-particle eigenvalues are 8 (multiplicity
d(d+1)/2) and 0. That rank forces at least d(d+1)/2 independent exchange
directions in the restricted holomorphic complex-pair class without extra
contact or mediator types, since each canonical scalar gives one rank-one
contribution in the pair-channel Gram matrix. It is not a general count for
all UV architectures.

Let Daa be Delta_aa and Dab be sqrt(2) Delta_ab for a<b; the label I runs
over unordered pairs. Introduce independent complex scalars S_I of mass M
with minimally coupled quadratic Lagrangian and Yukawa terms
\[
 \mathcal L_S =
 \sum_I\left[\nabla_\mu S_I^*\nabla^\mu S_I-M^2|S_I|^2
                 +y(S_I^*D_I+S_ID_I^\dagger)\right].
\]
The tree-level solution is `S_I = y (M^2 + Box)^(-1) D_I`, with
boundary conditions chosen for the problem. At leading adiabatic order the
action gives `+(y^2/M^2) sum_I D_I^dagger D_I`, matching `+g A^2` for
`y^2/M^2=2g`. Terms beyond this order are not fixed by minimal Cartan.
Diagonal positive masses and canonical kinetic terms give positive free
residues; the conjugate scalar charge is set by invariance of the displayed
Yukawa interaction (S has the charge of D). Vacuum S=0 has no tachyon.
The coupled classical matter principal part is Dirac plus Klein-Gordon:
non-derivative Yukawa terms do not change its characteristic cone. This
does not establish stability or control of a dense quantum medium. The model
has only ordinary matter fields, and the comparison assumes no additional
operative gauge charges unless S carries the required pair representations.

## Why a momentum cutoff is not the comparison

In a monochromatic externally supplied pair channel with four-momentum Q, a
particular response away from the pole has
\[
 S_I(Q)=\frac{yD_I(Q)}{M^2-Q^2},
 \qquad
 T_{kk}^{S}=2\sum_I|k\cdot\nabla S_I|^2.
\]
The full classical Hilbert null stress is the symmetric Dirac kinetic null
stress evaluated on the **interacting** solution, plus this positive scalar
term. The potential, masses and algebraic Yukawa terms make no independent
null term. This is a metric-variation statement; it does not give separate
positivity of a vacuum-subtracted quantum expectation. Once the mediator is
dynamical, its independent data and energy flux matter. In the retarded
problem no incoming homogeneous scalar should be assumed only when specified
as a state/boundary condition; the time-symmetric inverse at the action
level is not that evolution rule.

The factor is `M^2/(M^2-Q^2)` at tree level and in the stated pair-routing
channel, **not** `M^2/(M^2+|p_out-p_in|^2)` multiplying the CP079
axial-current kernel. In other crossed scattering channels the routing is
crossed as well; off-shell many-body evolution cannot be represented by an
on-shell elastic amplitude. At CP079 E = 0.65, total pair momentum zero
gives Q^2=1.69. For `M=2`, the matching factor is 1.73160 and
the positive scalar contribution to either planar null ray for this
forced mode is 2.53369 times the magnitude of the reference coefficient
`y^2 |D_I|^2/M^2` (this reference is an interaction Lagrangian density,
**not** the negative contact null stress). At `M=12` the figures are
1.011875 and 0.024033. The forced-mode estimate is not an expectation in
the CP079 fixed-number state. In particular an exact symmetric number
state can have vanishing one-point pair order while still having scalar
production or pair fluctuations; replacing full correlators by the square
of a one-point mean can miss them.

For N=1 and G=0.01 in CP079 momentum units, matching at 1% amplitude
requires `M >= 13.06484` in this channel. Increasing M at fixed g also
increases the Yukawa coupling: for `M^2 > s = Q^2 > 0`, the tree
amplitude deviation and single-Yukawa loop-counting proxy are
`delta=s/(M^2-s)` and `epsilon_y=y^2/(16 pi^2)=3 G M^2/(16 pi)`.
Their product exceeds `3 G s/(16 pi)`. At this example the best minimax
of these two proxies is about 3.23%; 1% tree matching gives a loop proxy
at least 0.1019, before any channel multiplicities. This is **not** a
lower bound on an actual loop correction or on the numerical precision
of a renormalized calculation. It rules out the simultaneous 1%-proxy
regime for this simple equal-mass parameter path and warns against taking
M to infinity at fixed G as a weak-coupling regulator removal.

## Decision and next falsifier

Do not extend the positive-mode instantaneous axial-contact cutoff, and do
not interpret CP078's small one-way sign as a physical pulse. Test the
matched scalar-plus-fermion dynamics with independent scalar energy and
complete stress, beginning in a small finite-volume setting where conserved
charge, energy, pairing coherence and the matter Ward identity can all be
checked. Compare deliberately dressed and bare starts; exclude an artifact
from abruptly preparing an undressed external source. Advance toward gravity
only if a controlled state yields a reproducible effect on **both** rays
with a credible finite integrated budget. No spherical collapse was evolved.

## Primary references and reproduction

- [Dreiner, Haber and Martin, two-component spinors, App. B.1](https://arxiv.org/abs/0812.1594):
  standard Weyl completeness and Fierz sign conventions. The matching itself
  above is this checkpoint's derivation in CP065's action conventions.
- [Remmen and Rodd, spinning sum rules](https://arxiv.org/abs/2206.13524):
  dimension-six four-fermion signs are sensitive to channel, spin and
  dispersion boundary terms. The present result does not require a general
  dimension-six positivity claim.
- Run `bash reproduce.sh` from this directory (Python 3 and NumPy). The
  audit uses integer/imaginary-integer coefficients in exactly representable
  floating point; spectral rank check has tolerance only for eigensolves.
  `PREREG.md` records the gates written before the run.
