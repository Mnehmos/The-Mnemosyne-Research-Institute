---
title: "Ernest Flagship 01 | CP088"
subtitle: "A regular spherical Dirac pulse defocuses both rays but falls short of reversal"
---

# Result

A regular spherical free-Dirac Slater state produces a short negative
null-stress pulse in **both** physical radial directions. This is not
the flat transverse-spot construction of CP084; the full angular
multiplet is filled and the entire tensor is spherical. However, in
the weak-gravity test the largest pulse changes the inward affine
slope by only **0.024–0.040%** of the value needed to stop convergence.
The tested pulse is followed by positive compensation. No inward ray
reverses and no collapse solution is claimed. Related to Issue #14;
follows draft PR #104.

## Regular physical matter benchmark

Use the usual positive-energy free massless Dirac waves, restricted
to the regular j=1/2 spherical spinor channel. From a normalized
radial function g(k) in L²(dk), take the radial Cartesian momentum
envelope g(k)/(sqrt(4 pi) k) and both spin polarizations. The radial
components in position space are proportional to
\[
 A(t,r)=\int dk\,k g(k) j_0(kr)e^{-ikt},\quad
 B(t,r)=\int dk\,k g(k) j_1(kr)e^{-ikt},
 \quad\Psi_j\propto (A\chi_j,iB\sigma\cdot\hat r\,\chi_j).
\]
The spherical Bessel origin limits ensure a smooth center.
Both spin labels are filled for each radial orbital, so the
Slater stress is rotationally invariant; no angular ray is selected
for extra exposure.

Choose a real smooth g as two equal-width normalized bumps supported
on [.17,.27] and [.87,.97], with relative amplitude -0.45. Prepare
two radial orbitals by multiplying this same g by exp(±ikR), then
use the exact Gram inverse square root to orthonormalize them.
Four fermions are occupied in total; no negative-energy particles,
off-shell mode transfers or independent negative source are added.
The time-reflected orbitals make the energy flux vanish on the
t=0 slice. Dephasing the two momentum bands before evolving
gives an exact positive density-matrix control. Keeping only one
radial orbital is a separate directional control.

The code evaluates the complete Minkowski Belinfante tensor:
energy density rho, radial pressure P, outward flux J and
tangential pressure (rho-P)/2. It independently checks each
\(T(k_\pm,k_\pm)=\rho+P\mp2J\) with the corresponding Dirac
projector. Here \(k_\pm=\partial_t\pm\partial_r\) have k^0=1.
Both radial conservation equations are checked, including the
angular pressure term. The quantum expectation is normal ordered
relative to the Minkowski vacuum. It is not the renormalized
tensor on a backreacted geometry.

## Both rays, finite segments, and the initial constraint comparator

Before caustic, the exact spherical null equation is
\(r''=-4\pi G rT_{kk}\) with affine parameter. For this test,
evaluate the signed impulse on the flat rays t=lambda,
r=R±lambda. The optical result is first order in G along inertial
rays, not evolution of closed semiclassical equations.
At R=100 the exact pulse has:
- Both central null stresses -6.60846e-8, and total positive free
  energy 1.3515483 in the stated momentum units.
- First box-integrated zero at halfwidth .821952; the best
  halfwidth .467309 yields slope gain/G of 5.13651e-5 on either ray.
  Wider samples include compensation and become net focusing. The
  outgoing and incoming results agree by time reflection.
- Dephased, both central null stresses are +2.53958e-7. A single
  orbital keeps only one defocusing direction.

For an independent initial-data check, prescribe this flat rho(r)
as the normal energy density on a momentarily time-symmetric
spherical comparison slice with K_ij=0. Since J=0 there, this
satisfies the supplied momentum constraint; integrate the
Hamiltonian constraint \(m'=4\pi r^2\rho\) from the regular center
and use \(dl=dr/\sqrt{1-2Gm/r}\) wherever the slice is untrapped.
The chosen rho is signed but the enclosed mass stays nonnegative
in these tested profiles. The integrated mass agrees with the
free Hamiltonian to 9e-8 or better. This is constraint solving
for a **prescribed density**, not verification that these
quantum modes have that density on the new metric.

Allow a common multiplicative strength (e.g. independent species
with the same profile), but cap initial compactness at 0.1 to
stay in a weak-field comparison. The magnitude of the inward
initial slope on the comparison slice is at least sqrt(.9).
The best flat-ray impulse divided by that magnitude is:

| Comparison radius R | Best slope gain/G | Fraction of initial inward slope at compactness cap .1 |
|---:|---:|---:|
| 50 | 1.05361e-4 | .0003971 |
| 100 | 5.13651e-5 | .0003125 |
| 200 | 2.59721e-5 | .0002683 |
| 400 | 1.29862e-5 | .0002396 |

These ratios quantify the weakness of this state, not of all states.
The near-horizon regime cannot be reached by scaling up these
linear optical estimates and ignoring metric/stress changes.

## Analytic reason for the large-radius penalty

In the incoming ray let u=t-r, v=t+r=R and, for each occupied
radial orbital, put \(I(s)=\int g(k)e^{-iks}dk\),
\(L(s)=\int g(k)e^{-iks}dk/k\). The exact spherical spinor
identities give
\[
 r(A+iB)=U+V,quad U=-iI(u),\quad V=\frac{L(u)-L(v)}{2r},
 \qquad r^2 T_{--}=C\,\mathrm{Re}\sum (U+V)^*i(U+V)',
 \quad C=1/(2\pi^2).
\]
Here prime is the affine derivative along the flat ray; the
derivative of the overall real 1/r amplitude does not affect this
stress. The leading chiral piece has only positive frequencies
2k. If all occupied g have spectrum in a fixed compact positive
band B, the CAR occupation projector gives, for any real smooth h,
\[
 \int h^2\,\mathrm{Re}\sum U^*iU'\geq
 -\frac18\int |h'|^2.
\]
Indeed the sampled Fourier expression is the frequency-weighted
squared norm of hU. On negative frequencies use Pauli to replace
the occupation by the identity and integrate the negative
leakage; the frequency conversion from k to 2k supplies the 1/2.
No antiparticle coherence is covered by this radial bound.

For explicit finite-radius errors, write
\(a_0^2=\int_B dk,\ a_1^2=4\int_B k^2dk,\ b_0^2=\int_B k^{-2}dk\).
The cumulative occupation norms obey
\(\|U\|\leq a_0,\ \|U'\|\leq a_1\),
\(\|V\|\leq b_0/r,\ \|V'\|\leq a_0/r+b_0/r^2\).
Cauchy bounds the absolute remainder in r²T by C times
\(\mathcal B=a_0(a_0/r+b_0/r^2)+a_1b_0/r+(b_0/r)(a_0/r+b_0/r^2)\).
For a nonnegative smooth impulse window w, set
\(h=\sqrt{w/r}\); this gives the rigorous fixed-band,
fixed-angular-channel flat estimate
\[
 \int w\,r T_{--}d\lambda\geq
 -C\left[\frac18\int |(\sqrt{w/r})'|^2d\lambda
                  +\int \frac{w}{r}\mathcal B\,d\lambda\right].
\]
Reflection supplies the outgoing version. For fixed translated
windows this upper envelope on defocusing vanishes as 1/R.
The constructed pulses attain that power, with
\(R\max(\Delta r'/G)\to .0051945747\) and limiting optimum
halfwidth .469076. Numerical comparisons span five radii and
three compact windows. Increasing the frequency quadrature from
100 to 180 points per bin changes the optimum by about 5.1e-12.
Thus the angularly regular example is a real two-ray sign effect,
but its finite budget is parametrically small at large radius.

## Decision

Do not confuse a spherical, finite negative stress pulse with an
expanding region. The next gate is whether more angular channels or
another causal matter preparation can increase the **integrated**
optical response faster than the corresponding positive mass and
its constraints. The tested j=1/2, positive-band weak regime does not
do so. No sustained expansion or child universe is established.

Reproduce with `bash reproduce.sh`. Primary context:
[Finster, Smoller and Yau's spherical spin-singlet construction](https://arxiv.org/abs/gr-qc/9801079)
(static, not this pulse) and [Fewster and Hollands on chiral energy
inequalities](https://arxiv.org/abs/math-ph/0412028) (two-dimensional
field context, not this finite-radius estimate).
