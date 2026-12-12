---
title: "Ernest Flagship 01 | CP083"
subtitle: "Mixed energies can reverse the toy sign, not the tested physical source"
---

# Result

The fixed-energy qualification in CP082 matters: a two-energy
superposition **can** make the leading vacuum-subtracted optical
diagnostic negative in a synthetic dressed oscillator. The witness has
an exact rational determinant and a finite duration ceiling. It is not a
covariant matter construction. In the spinor-based model, the combined
source stayed nonnegative in all 120 tested configurations, including
84 with every allowed transverse scalar momentum. Negative scalar
contributions by themselves were common. No sustained or two-ray
collapse reversal was found. Related to Issue #14; follows draft PR #99.

## What was held fixed

Use the CP082 projected transverse modes, charge-conserving scalar
oscillator(s) and common dressed vacuum for the projected fermion and
retained canonical scalar. Unlike CP082, mix multiple distinct free
energies. Keep each constituent dark on the tested ray under free
evolution so the comparison does not simply insert an unsuppressed
positive free kinetic signal. All retained rays have p_z=0 and all scalar
modes are transverse. All virtual scalar frequencies exceed the
coupled pair energies in these tests.

For a bare no-scalar basis with energy H_L and separated complement
H_G, the first dressed coefficient W1 off diagonal is the interaction
matrix divided by the corresponding negative energy denominator. W2
into the two-quantum complement follows by applying the interaction
again, with its own denominator measured from the **initial** free
energy. The Hermitian fermionic diagnostic on the mixed dark block
uses the average of the two input energies minus the energy of the
intermediate state; the scalar diagnostic retains both occupation and
two-quantum coherence. The scalar positivity factorization of CP082
does not apply to unequal initial energies. Archived code implements
the perturbative matrices separately from the exact charge-sector
spectra.

## Exact synthetic exception

Take four fermionic oscillator energies (.2,.2,.8,.4), with paired
terms of unit magnitude on mode pairs (0,1) and (0,2), one scalar
oscillator of mass M=2, and a ray annihilator that sees only uncoupled
mode 3. In charge Q=1, superpose a fermion in mode 1 and a fermion in
mode 2. Both are dark. The fermion kinetic diagnostic vanishes relative
to vacuum. The remaining contribution is entirely scalar. The two virtual
pair energies are a=.4 and b=1.0. With kappa as the vertex coefficient,
the normalized order-kappa-squared scalar matrix on this two-level
subspace has entries
\[
 P(a,b)=M\left[
 \frac{1}{(M+a)(2M+a-b)}+
 \frac{1}{(M+b)(2M+b-a)}-
 \frac{1}{(M+a)(M+b)}\right].
\]
The first two entries come from particle-antiparticle coherence, the
last from subtracting the blocked part of the occupation term.
For these inputs the diagonals are 5/72 and 1/9, off diagonal 395/3519,
and determinant -53755/11007432. Its smallest eigenvalue is
-0.02388699726 in units of V times the null diagnostic divided by
kappa squared. At kappa=.003 exact charge diagonalization gives
-0.02388681654 after the same scaling. Increasing oscillator cap from
4 to 6 leaves the displayed value unchanged. This is a deliberately
synthetic choice of couplings and ray operator, **not** a momentum-matched
Dirac wave packet. An uncoupled bright-row control remains positive,
but is not a physical second ray for this synthetic example.

## How long it can last

In the leading dark subspace, a positive normalized sampling window
multiplies each entry between unperturbed energies E_i and E_j by the
Fourier transform of the window at E_i-E_j. In particular the Gaussian
of standard deviation sigma multiplies the off diagonal by
\(\exp[-\sigma^2(E_i-E_j)^2/2]\), and a symmetric box of halfwidth T
by \(\sin[(E_i-E_j)T]/[(E_i-E_j)T]\). This calculation compares
optimized states at each window, not just the most negative
instantaneous eigenvector.

The exact leading two-level witness goes nonnegative at Gaussian
sigma=1.16709521 and at uniform halfwidth T=1.97155055. For the box,
all later lobes are too small to reopen the sign: their amplitude is
bounded by 1/pi, below the required 0.782564. The largest
magnitude integrated box deficit is 0.03534031 kappa squared/V,
at halfwidth 1.11867952. These are oscillator time units, not seconds
or curvature scales.

A general finite-matrix duration bound follows if the dephased block
has minimum a0>0: with off-block Frobenius norm B and minimum nonzero
gap d, the Gaussian minimum is at least
\(a_0-B\exp[-\sigma^2 d^2/2]\). This also gives a certification
test even when the exact optimum has many levels. The Gaussian minimum
cannot decrease as the width grows, because the extra Gaussian Schur
factor is a convex time-translation average. For a box the analogous
lower bound is \(a_0-B\min(1,1/(Td))\).
These bounds are not uniform when the energy bands become continuous
or the dephased gap vanishes.

## Falsification and decisions

- 160 arbitrary six-mode complex pair matrices: one negative combined
  instantaneous case, with smallest leading eigenvalue -0.00113364.
  Its Gaussian minimum goes from -0.00081855 at width .1 to
  +0.00160988 at .3. Exact dressed spectra reproduce these signs and
  coefficient. This is a controlled exception to a **mixed-block**
  extrapolation of CP082, not a contradiction of its theorem.
- 36 transverse two-shell Dirac spinor cases with one uniform charged
  left-left scalar: none negative in the combined leading matrix.
  Some fermion terms alone were negative. The least positive example
  +2.00546e-5 agrees with exact weak dressed spectra; in that example
  the physical opposite ray on the optimized state remains +1.89889
  in V-scaled units, not close to reversal.
- 84 seeded two-shell Dirac spinor cases with all pair-sum scalar
  momenta and coherent interference: none negative in the combined
  leading matrix; the smallest tested minimum was +.00421334.
  The scalar sector alone had a negative eigenvalue in 70 cases, so
  treating it as an independent available defocusing source would
  reverse the verdict. An independent single-momentum reduction
  agrees with the full Fock spectra to 5.69e-14 in the leading diagnostic.
  These samples are not a general sign theorem about all transverse
  states or all CP080 channels.

The dressed near-dark mechanism is now a low-priority route to
collapse reversal. A toy sign exception is real but transient, and the
physically matched chiral cases tested did not obtain even one combined
negative ray. The next checkpoint should set a finite two-ray budget
using restrictions appropriate to a local relativistic matter model,
including nontransverse modes or two-null sampling, rather than
further tuning the same transverse toy seed. A continuum Ward check,
full fermion antiparticles and spherical constraints remain necessary
before a collapse evolution.

Reproduce with `bash reproduce.sh`. Compare the primary analysis
[Fewster and Roman, Null energy conditions in quantum field theory](https://arxiv.org/abs/gr-qc/0209036):
absence of a universal null-line finite sampling bound for their continuum
scalar system is consistent with finite-regulator bounds here and does
not give a stellar mechanism.
