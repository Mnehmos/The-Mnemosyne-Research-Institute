---
title: "Ernest Flagship 01 | CP084"
subtitle: "A free-Dirac counterexample to double-null smearing at a transverse point"
---

# Result

Double-null smearing at a fixed transverse point does **not** give a
state-independent lower bound for the free Dirac null stress in 3+1
dimensions. A sequence of finite, smooth, positive-energy Slater states
makes the Gaussian expectation arbitrarily negative. For a massless
field, reflected copies make **both** Gaussian-smeared null stresses
arbitrarily negative in the same state. This contradicts the quoted
fermionic Gaussian bound in Fragoso and Guo, arXiv:2405.10228v2,
Eqs. (46) and (50), under their fixed-transverse-point setup. This is a
flat-spacetime counterexample, not a source for spherical collapse.
Independent review is warranted. Related to Issue #14; follows #100.

## One-particle construction, with physical Fourier normalization

Take v=t+z, u=t-z and work at fixed x_perp=0. For a positive-energy
plane wave write
\[
 a=(E-p_z)/2,\quad b=(E+p_z)/2,\quad
 p_z=b-a,\quad |p_\perp|^2=4ab-m^2,\quad E=a+b .
\]
Let A=(1-alpha_z)/2. In a normalized positive-energy Dirac spinor, one
can choose the good component with a fixed unit vector w in the range
of A. The entire spinor is
\[
 U(p)=\sqrt{a/E}\left[w+
 \frac{m\beta+\boldsymbol\alpha_\perp\cdot p_\perp}{2a}w\right].
\]
The two terms lie in opposite alpha_z eigenspaces. The mass shell
gives both the free Dirac eigenvalue E and U dagger U=1.
In canonical one-particle momentum normalization the plane-wave factors
carry (2 pi)^(-3/2) and the wavefunction norm is the ordinary d^3p norm.
Set p_perp angle to theta. The Jacobian is
\(d^3p=2(a+b)\,da\,db\,d\theta\). For a transformed wavefunction
of unit da db dtheta norm, multiply its coefficient by
\([2(a+b)]^{-1/2}\) in Cartesian momentum space.

Now take the two normalized a-bin envelopes I1=[.099,.101] and
I2=[.299,.301], one shared unit-width b bin J, and the constant
angular factor 1/sqrt(2 pi). Place J far enough above
\(m^2/(4\min I_1)\) that its entire support is physical. For unit
normalized Gaussian densities of standard deviation 1 in both u
and v, define
\[
 B_J=\int_J db\,db'\,e^{-(b-b')^2/2}.
\]
The exact vacuum-normal-ordered one-particle T_vv matrix is
\[
 K_{ij}=\frac{B_J}{4\pi^2\sqrt{|I_i||I_j|}}
 \int_{I_i} da\int_{I_j} da'\,
     (a+a')\sqrt{aa'}\,e^{-(a-a')^2/2}.
\]
This follows directly from the symmetrized Dirac stress
\(\mathrm{Re}\,\psi^\dagger A i\partial_v\psi\).
The averages (a+a')/2 and the spinor overlaps are both required.
The Jacobian and good-component factors exactly cancel all dependence on
the **center** of J and on the mass. Changing only the mass changes
where one must place J, not the value of this matrix. No cutoff,
negative-frequency state, vacuum subtraction mismatch, or
particle-antiparticle coherence is used.

For coefficients (3,-1)/sqrt(10), the result is
-2.222353804e-7 and the true two-bin minimum is -2.311783713e-7.
A strict analytic check uses a lower bound .172 on
\(\sqrt{.099\times .299}\), the lower bound 1-y on exp(-y)
and upper endpoint bounds on the diagonal integrands:
the trial expectation is at most
\(-1173005129/12500000000000000\).
Replacing the sharp bin envelopes by smooth compactly supported
approximants preserves a uniform negative margin, since the bounded
kernel in transformed coordinates is independent of b translation.
Six direct Cartesian Dirac quadratures (m=0,1,2,4,8, including different
boost ranges at m=0) agree with the reduced matrix to 1.87e-17.

## Why Pauli exclusion does not restore a bound

Use one packet per disjoint unit-width J bin, with the same two a
envelopes. Occupied orbitals are exactly orthogonal by b support.
The expectation of the normal-ordered quadratic tensor in the
Slater state is the **sum** of the one-particle contributions. All
finite members have finite positive total energy; smoothing preserves
orthogonality and gives smooth two-point-function differences from
vacuum. Thus the expectation tends to minus infinity as the number
of occupied bins increases. Already 8,192 box-envelope packets give
a certified upper value -0.000768741, below the paper's normalized
massless Gaussian lower bound -0.0003359535. The direct reduced
matrix gives -0.00182055. One smooth packet suffices to contradict
the large-mass suppression: at m=4 the reported integral with only
the mass-shell threshold corrected gives a magnitude 1.65e-12,
far below the observed 2.22e-7.

### Same state, both null directions (massless case)

At x_perp=0 the bad-component contribution in U is angular-odd when
m=0, so its angular integral is zero throughout the (u,v) plane.
The first family therefore has exactly zero T_uu at that transverse
point, not a large contribution in the opposite direction. Reflect
z to -z, swap the good projector, and use bins in the reflected
disjoint momentum region. Every member of the reflected family has
the same negative T_uu and zero T_vv. Occupying both families in one
massless Slater state makes both double-smeared expectations as
negative as desired. This does not assert negative ordinary energy
density; the mixed null component can contribute positive energy.

## Audit of the quoted proof

The threshold after Eq. (44) in arXiv:2405.10228v2 should be
ab >= m²/4 by its Eq. (42). Correcting it alone does not repair the bound.
There is also an independently testable gap at Eqs. (32)-(33):
with Eq. (26)'s unsymmetrized operator, the one-particle diagonal
on the half-line contains the shifted square
\(|\widehat g_-(\mu_- -b)|^2\). Its reflected average in the
next line is not the same half-line integral. For the Gaussian
used here, the proposed half-line identification gives a ratio
\(1+\operatorname{erf}(\sqrt{2}b)\), not 1, compared with the
correct full-line coefficient; at b=1 the ratio is 1.95450.
Averaging the operator over both signs restores the convolution,
but does not justify dropping the reflected contribution by the
same positivity argument. The counterexample is independent of
which step one repairs.

For comparison, factoring the printed Eq. (46) polynomial as
\((ab-m^2)^3/(6b^2)\) reduces the normalized Gaussian expression to
\((96\pi^3)^{-1}\) times
\(4\int_q^\infty ((s-q)^3/s)K_1(2s)ds\), where q=2m²
for the printed threshold and m²/2 for the shell-corrected one.
These numbers are forensic comparisons, **not** retained bounds.

## What this changes for collapse

The exact spherical optical transport still holds independently. In
\(ds^2=-e^{2\sigma}du\,dv+r^2d\Omega^2\), put
\(q_v=e^{-2\sigma}\partial_v r\). The radial null constraint is
\[
 \partial_v q_v=-4\pi G r e^{-2\sigma}T_{vv}.
\]
With an even unimodal longitudinal bump, integrate by parts to turn
its derivative into the final and initial edge averages of q_v;
smear separately over neighboring u rays. This is an exact
congruence identity before a caustic, with the same statement in
the u direction. It is not permissible to plug the failed
fixed-transverse-point bound into the right-hand side. A curved
application would also require the exact geometrical weight and a
curved-space state/renormalization prescription.

The counterexample consumes increasing positive total energy (quadratic
in the number of separately boosted bins for the explicit sequence),
has shrinking transverse coherence support, is not spherical and
neglects gravity. Adding a transverse Gaussian removes the negative
sign at sufficiently high boost **for this packet family**:
at b=1000 and transverse width .05 the optimized two-bin value is
+9.32e-8 instead of -2.31e-7. This is not a proof of a new
universal inequality. Next derive an energy-budget or transverse
area-smeared bound appropriate for spherical collapse, and test it
against this explicit counterexample before claiming an optical budget.

## Sources and reproduction

- [Fragoso and Guo, arXiv:2405.10228v2](https://arxiv.org/abs/2405.10228),
  fixed transverse point and separable double Gaussian, Fourier convention
  in Eq. (11). Its unnormalized squared Fourier sampler has coordinate
  standard deviation sigma/sqrt(2) and integral 1/(2 sqrt(pi));
  the normalized bound quoted here accounts for both factors.
- [Fliss, Freivogel and Kontou, arXiv:2111.05772](https://arxiv.org/abs/2111.05772),
  scalar double smearing. This fermion counterexample does not
  contradict the scalar inequality.
- Run `bash reproduce.sh` (Python, NumPy and SciPy). The derivation uses
  exact rational bounds; quadrature checks the numbers independently.
