---
title: "Ernest Flagship 01 | CP085"
subtitle: "A sharp-in-scaling energy-constrained Dirac null bound"
---

# Result

An upper limit on the available positive momentum restores a finite
lower bound for the Gaussian double-null stress of free Dirac fields
at a transverse point. With no momentum cap the CP084 counterexample
still applies. The deficit grows at most as the **square root** of
the allowed null momentum, including electron–positron coherence.
Explicit states attain that power at both low and high momentum;
the numerical coefficient need not be optimal. This is a flat-space
matter bound, not a curvature or collapse theorem. Related to Issue
#14; follows draft PR #101.

## Claim and conventions

Use v=t+z, u=t-z, a=(E-p_z)/2, b=(E+p_z)/2. Normalize the coordinate
Gaussian densities to 1, with standard deviations L_v and L_u. At
fixed x_perp, denote their double average of the vacuum-normal-ordered
null component by S_v. For N independent Dirac fields of arbitrary
nonnegative masses, let P_u be the state expectation of the total
free momentum that has eigenvalue b for each particle **and** each
antiparticle. On smooth finite Fock wave-packet states, and as a
lower quadratic-form estimate where the stress is defined,
\[
 \langle S_v\rangle\geq-C_*\frac{\sqrt{N P_u/L_u}}{L_v^3},
 \qquad C_* = C_n+C_p =0.0229800022507 .
\]
The estimate uses only positivity of the free Hamiltonian spectrum
and the fermionic two-point density inequalities; it does not require
a Gaussian state or number conservation. The masses enter only through
restriction of the integration domain ab>=m²/4. Enlarging the domain
to the whole positive quadrant gives an upper bound on the negative
terms. If the positive quadratic form diverges, no finite expectation
is asserted; the lower bound still controls the negative form.

The reflected bound uses P_v and exchanges u and v. A boost
v'=c v, u'=u/c sends P'_u=c P_u and L'_v=c L_v, L'_u=L_u/c, so
the right-hand side transforms by c^(-2), exactly as T_vv.
For simultaneous deficits X_v=max(0,-<S_v>) and X_u=max(0,-<S_u>),
\[
 L_v^6 L_u X_v^2+L_u^6 L_v X_u^2\leq C_*^2 N E_{\rm free},
 \qquad E_{\rm free}=P_u+P_v.
\]

## Occupation part: keep the reflected oscillator contribution

The CP084 momentum normalization reduces angular integration to an
orthogonal contraction onto two good spin components, commuting with
a,b. For either charge, the number kernel in this compressed space is
\[
 C(a+a')\sqrt{aa'}
  e^{-L_v^2(a-a')^2/2}e^{-L_u^2(b-b')^2/2},
 \qquad C=1/(4\pi^2).
\]
The Gaussian factor in a is the convolution of
\(h(x)=(2L_v^2/\pi)^{1/4}e^{-L_v^2x^2}\) with itself.
The prefactor a+a' is inserted by weighting that convolution by
2 times its integration variable. Keeping the positive-frequency
part and bounding the negative-frequency part gives the operator
lower bound -R, with
\[
 R=C Q\otimes G_u,\quad
 Q(a,a')=2\sqrt{aa'}\int_0^\infty s\,h(a+s)h(a'+s)\,ds,quad
 G_u(b,b')=e^{-L_u^2(b-b')^2/2}.
\]
Both are positive operators. In particular, Q has finite trace
\(q_0=\sqrt{2/\pi}/(24L_v^3)\), obtained by changing a+s to a single
variable. The convolution norm of G_u is at most
\(\sqrt{2\pi}/L_u\). Unlike an invalid vacuum-only estimate, R has
infinite trace without controlling the extent in b.

Let Pi be the projection b<=B. If gamma is the compressed occupation
density of both charges, then 0<=gamma<=I, and Tr(b gamma)<=P_u.
Across charges, spin and species there are d=4N copies. The low-b
part obeys Tr(R Pi gamma Pi)<=d C q_0 B; the high-b part obeys
Tr(R (1-Pi) gamma (1-Pi))<=C q_0 sqrt(2 pi) P_u/(L_u B).
Bound cross terms by the Hilbert-Schmidt triangle inequality
applied to R^(1/2) gamma^(1/2) before squaring. Choosing B so
the two costs are equal proves
\[
 -\langle S_v^{\rm occ}\rangle
 \leq C_n\frac{\sqrt{N P_u/L_u}}{L_v^3},
 \qquad
 C_n=C\,\frac{2^{3/4}}{3\pi^{1/4}}=0.0106660603620 .
\]
The use of the finite trace of Pi R Pi, not a finite rank for Pi,
is essential: an interval of continuous momentum is not a
finite-dimensional Hilbert space.

## Pair coherence: an explicit energy-weighted bound

The pair kernel has absolute scalar part
\[
 |F|=C |a-a'|\sqrt{aa'}\,
   e^{-L_v^2(a+a')^2/2}e^{-L_u^2(b+b')^2/2}.
\]
It contracts the two good spin components for each species. Use the
generalized two-point CAR matrix of electron annihilators and
positron creators; 0<=Gamma<=1 implies for its off-diagonal pair
density alpha that alpha alpha dagger<=gamma_e and
alpha dagger alpha<=gamma_p (transposes depend on the conjugate
space convention). The same inequalities hold after the angular
contraction, using its norm at most one. Thus the weighted
Hilbert-Schmidt norm of alpha with weight sqrt(b+b') is at most
sqrt(P_u). The pair expectation has magnitude at most
\(2\sqrt{P_u}\,\|F/\sqrt{b+b'}\|_{\rm HS}\).

For the scalar integral, switch to A=a+a', B=b+b' and fractions
a/A, b/B. The a-fraction integral is 1/30; the b Jacobian cancels
the energy denominator. The resulting squared norm before the C²
and the spin/species factor 2N is
\[
 \frac1{30}\int_0^\infty A^5 e^{-L_v^2 A^2}dA
                      \int_0^\infty e^{-L_u^2B^2}dB
       =\frac{\sqrt\pi}{60 L_v^6 L_u}.
\]
It follows that
\(C_p=2C\pi^{1/4}/\sqrt{30}=0.0123139418887\).
This step includes charge-neutral vacuum/pair coherence; restricting to
Slater determinants would miss it.

## Checks, sharpness and use in the campaign

- Independent quadratures of both constants agree with the closed
  forms at 15 anisotropic widths. Forty finite electron/positron
  CAR matrices, including pair terms and optimized negative
  test states, pass the lower bound. Their largest tested
  deficit-to-bound ratio is .002135. This is not near saturation.
- CP084 high-momentum Slater sequence: P_u=n B0+n²/2 for n
  adjacent unit bins starting at B0. The negative stress equals
  n times a fixed negative constant, so the deficit asymptotically
  reaches 3.14288e-7 times sqrt(P_u) at unit widths. Therefore no
  smaller power of P_u suffices at large P_u. The massless reflected
  two-ray example has the same scaling. Without a momentum cap
  the bound tends to minus infinity as it must.
- At small momentum, use a normalized vacuum plus eta times a
  charge-neutral electron–positron pair with different a packets.
  Its pair interference is linear in eta, while P_u is quadratic.
  A direct two-bin evaluation gives limiting ratio
  7.09568e-7 against sqrt(P_u). Thus no higher power can uniformly
  replace the square root at small momentum without an additive term.
- C_* is conservative. These controls establish the scaling, not the
  optimal coefficient or an optimal state at any finite budget.

The spherical congruence identity in CP084 averages
r exp(-2 sigma) T_vv, not the flat stress alone; the local free
momentum P_u cannot simply be identified with ADM mass, quasi-local
mass or incoming energy in a collapsing geometry. For illustration
only, in a frozen-radius/flat-weight proxy with independent E_free
budget, Gaussian edge-average changes obey
\[
 L_v^4 L_u (\Delta q_v)^2+L_u^4 L_v (\Delta q_u)^2
 \leq (4\pi\sqrt{2\pi} C_* G R)^2 N E_{\rm free}
\]
when both changes are positive. This is a necessary proxy budget,
not a stellar obstruction. Next establish a defensible local
energy/geometry map and transverse support control before evolving
collapse. No sustained expansion is established.

Reproduce with `bash reproduce.sh`. See
[Fewster and Mistry, free Dirac energy density inequality](https://arxiv.org/abs/gr-qc/0307098)
for a different, timelike observable. The finite-budget estimate here
does not use the failed fixed-point fermionic double-null bound.
