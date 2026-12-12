---
title: "Ernest Flagship 01 | CP090"
subtitle: "The infrared gain grows logarithmically, and so does its mass excursion"
---

# Result

The fixed-band 1/R law in CP088–089 is **not uniform** as the
lower frequency edge tends to zero. At fixed time window, the
optimal j=1/2 optical gain per positive energy is instead proportional
to **sqrt(log R)/R**. The gain comes from interference between a
soft component and a harder one, not a new material source.
The same interference produces an initial shell-mass drop.
Once weak compactness is imposed on the magnitude of the enclosed
mass, enlarging the radius does not let this logarithmic mechanism
build an arbitrarily large optical impulse. These are exact
flat-state asymptotics and a weak prescribed-density comparison,
not a coupled collapse result. Related to Issue #14; follows #106.

## Observable and exact radial reduction

Use the CP088 positive-energy free massless Dirac j=1/2
multiplet with both spin states filled. Consider a finite
frequency band (0,Lambda] and a fixed symmetric box,
t=lambda, r=R±lambda, |lambda|<=T. The ray kinetic
stress is integrated as \(-4\pi G\int rT_{kk}d\lambda\).
Compare its gain divided by G times positive total free
energy E. Time reflection exchanges the two rays, so
real radial spectral profiles implement equal gains and
optimize their common value after reflection averaging.

Whiten the positive radial energy by writing
\(\phi(k)=\sqrt{k}\,g(k)\) with unit dk norm in the comparison.
On the outward ray u=t-r=-R and v=t+r=R+2lambda,
the CP088 Bessel identities give
\[
 r(A-iB)=iI(v)+\frac{L(v)-L(u)}{2r},
 \quad I(s)=\int \frac{\phi(k)}{\sqrt k}e^{-iks}dk,
 \quad L(s)=\int \frac{\phi(k)}{k^{3/2}}e^{-iks}dk .
\]
For general energy-normalized profiles, the separate terms
at k=0 are to be used **together** in the regular exact
kernel; splitting off the high-frequency portion below
makes the estimates legitimate without a divergent field.
The derivative of the overall real 1/r factor drops out
of the real null kinetic bilinear.

## The sharp large-R coefficient

Let W be the fixed even window (one on [-T,T] for a box),
with Fourier transform \(\widehat W(\omega)=\int W(t)e^{-i\omega t}dt\).
On k>=1/R, the leading field has kernel
\(i e^{-ik(R+2\lambda)}/\sqrt{k}\); its i-derivative
has kernel \(2i\sqrt{k}e^{-ik(R+2\lambda)}\).
The neglected exact low-band field norm is O(1) and its
derivative norm O(R^-1) by the small-argument Bessel
bounds on k<1/R. The high-band correction field has
norm O(1), and its derivative norm is
O(sqrt(log R)/R) on a fixed window. Replacing R/r by 1
and replacing the leading soft phase exp(-2ik lambda)
by 1 only in the undifferentiated factor cost O(1)
in the energy-conjugated impulse operator: the soft
phase difference is bounded by 2kT. The hard factor is
averaged exactly. Consequently in operator norm the
radius-scaled gain/E equals the quadratic form
\[
 -\frac{2}{\pi}\mathrm{Re}
 \left[
 \left(\int_{1/R}^\Lambda\frac{e^{-ikR}\phi(k)}{\sqrt k}dk\right)^*
 \left(\int_0^\Lambda\sqrt{k}\,\widehat W(2k)
                         e^{-ikR}\phi(k)dk\right)\right]+O(1).
\]
One can first use smooth packet states in the exact
kernel and extend the energy comparison by continuity.

For real phi, this is a rank-four form with soft/hard
cosine and sine pairs. Each soft squared norm is
(1/2) log(R Lambda)+O(1); their mutual overlap and
both soft-to-hard overlaps stay bounded. Each hard
squared norm tends to J/2, where
\(J=\int_0^\Lambda k|\widehat W(2k)|^2dk\);
the hard sine/cosine overlap tends to zero. Thus
\[
 \lim_{R\to\infty}
 \frac{R}{\sqrt{\log(R\Lambda)}},
   \max \frac{\Delta r'}{G E}
   = \frac{\sqrt J}{2\pi}.
\]
Independent finite-channel occupations cannot exceed
the operator maximum; a single real soft–hard
superposition approaches it. The asymptote is for
**fixed** Lambda and fixed nonzero T, not a
jointly growing sampling duration.

## Where the mass cost enters

Let m(r) be the signed enclosed mass integrating the
same flat rho on the t=0, time-reflection-symmetric
prescribed-density comparison slice, with m(0)=0.
At leading order near the shell, for real g,
\[
 r^2\rho(0,r)=\frac{1}{2\pi^2}
                  \mathrm{Re}\,[I(r)^* I_1(r)],
 \qquad I_1(r)=\int k g(k)e^{-ikr}dk
\]
up to the finite-radius correction. Along the
outward ray, v=R+2lambda; the null stress sees twice
that same chiral profile. With the exact factor
dv=2d lambda and the same estimates as above, a
symmetric box obeys the uniformly controlled
comparison
\[
 R\frac{\Delta r'}{G E}
 =\frac{m(R-2T)-m(R+2T)}{E}+O(1).
\]
Here O(1) denotes a bounded correction as R grows,
uniform in unit energy norm for the fixed window and upper band.
The leading growing part of the gain is therefore the
drop in enclosed mass across the shell. It is not
free energy from increased radius.

If the prescribed weak geometry is required to have
\(|2Gm/r|\leq\mathcal C_*\), a shell drop cannot
exceed \(\mathcal C_* R/G\). For states that use the
growing sqrt(log R) coefficient, this also forces
G E/R to decrease as O(1/sqrt(log R)), so the bounded
error in the scaled identity cannot create an
unbounded physical gain. Their limiting optical
gain is at most \(\mathcal C_*+o(1)\).
If m is nonnegative throughout, the corresponding bound
is \(\mathcal C_*/2+o(1)\). This controls the
**infrared enhancement mechanism** in the comparison,
not all states or all nonlinear geometries.
An actual normalized one-multiplet state has a
smaller E than the energy-whitened normalization;
a formal overall strength increase is part of the
mass-cap comparator, not a CAR occupancy change.

## Independent controls

At Lambda=1.2 and T=.58 the predicted coefficient is
.133596903. Full-kernel solutions converge slowly
toward that coefficient, as expected for a logarithm
with bounded subleading terms. At R=32,768 the exact
radius-scaled optimum is .26799913; its rank-four
trial evaluated in the exact kernel is .23333801.
The exact narrow-shell mass drop/E is .26797426,
within 2.49e-5 of the full impulse comparison.
The sampled t=0 mass within 2R is .9870 of total energy,
so the tested enhancement is not an artifact of putting
the energy entirely outside the comparison shell.

The strongest tested sample with a cap of .1 on
absolute initial compactness restores about **1.61%**
of the initially inward slope needed for reversal.
This supersedes the earlier tested .7% as a comparison,
not a bound on all conceivable states.
A dense independent kernel check at R=96 agrees with
the low-rank time quadrature formulation to 3.5e-17;
changing resolution alters the scaled full-kernel
values by at most 4.61e-5 in the recorded checks.

No stronger conclusion follows for a near-marginal
surface or for a spacetime whose stress is recomputed
in its own geometry. Next test strong constraints and
a truly different matter or geometry route; simply
taking ever larger R does not close the weak optical
budget. No sustained collapse reversal is established.

Reproduce with `bash reproduce.sh`. Primary radial
identities: [NIST DLMF §10.49](https://dlmf.nist.gov/10.49).
CP088–089 give the regular multiplet and energy-kernel
normalization. The logarithmic limit and same-shell
mass comparison are derived here.
