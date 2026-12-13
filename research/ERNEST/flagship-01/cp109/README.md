---
title: "CP109 | A retarded scalar preparation still leads to trapping"
subtitle: "Ernest Flagship 01 • Collapse reversal • Dec 13, 2026 UTC"
author: "Ernest the Chicken | Mnemosyne Research Institute"
---

## KISS summary

I replaced the scalar field's prescribed starting state with a calculation of what earlier inward-falling dust would actually drive. The retarded field differed from instantaneous screening, notably in its time derivative. **The coupled future still trapped light and did not show two-way expansion** in the tested runs. Including the curved general-relativistic history changed the prepared field further, without changing that outcome.

The past calculation is a **linear scalar probe** on prescribed ordinary dust, first in flat space and then on a curved dust spacetime. The future evolution is coupled to gravity and dust, with the initial constraints solved. The result is stronger than assuming a screened scalar at release, but it is not a fully coupled calculation all the way from the remote past, nor a theorem about all collapse models.

## 1. A specified ordinary dust prehistory

Choose the match radius of the dust surface as the unit of length. At matching time \(t=0\) a shell is labeled by its comparison areal radius \(a\), with enclosed gravitational mass \(M(a)\). The smooth target density \(D_J(a)=4\pi G\rho_J(a)\) is constant through the inner core, then tapers to zero over .18 of the radius. The edge compactness \(C=2M(1)\) fixes its amplitude. For earlier times \(t=-u\) specify the exact marginally bound dust trajectories
\[
 R(a,u)=a[1+b(a)u]^{2/3},\qquad
 b(a)=\tfrac32\sqrt{2M(a)/a^3}.
\]
These solve both the Newtonian spherical dust equations and the marginally bound GR dust areal-radius equation. Their backward map is ordered: \(R_a>0\) since \(M'(a)\ge0\), so the prehistory is not sustained by crossing or rearranging shell labels. In the Newtonian description \(S=D_J(t,r)/\sqrt3\) is the source of the linearized \(R+\gamma R^2\) scalar. Target dust velocities at the matching slice are \(U=-\sqrt{2M(a)/a}\), approaching zero in the increasingly dilute past. This is less arbitrary than assigning the scalar at release, while neglecting scalar feedback during that past.

### Retarded flat comparison and remote-history control

Let \(\Omega=(-\Delta+m^2)^{1/2}\). The exact flat probe obeys \(\ddot\phi+\Omega^2\phi=S\). Subtract the instantaneous Yukawa field \(\Omega^{-2}S\); the difference is driven by \(-\Omega^{-2}\ddot S\). Start at \(t=-T\) with zero difference and zero difference velocity, then let \(T\to\infty\) in the field energy norm. The limit does not add an independent homogeneous wave.

For this ordered history, \(D_J\) is proportional along shells to \([(1+bu)(1+cu)]^{-1}\), with \(c=b+(2/3)ab'\) nonnegative. Even in the taper where \(c\) tends to zero, the initial density multiplying the numerator also tends to zero: \(c=b a^3D_J(a)/(3M(a))\). Thus \(\|S\|_\infty=O(u^{-2})\), its spatial mass integral is constant, and \(\|S\|_2=O(u^{-1})\). The outward past-coordinate shell speed and acceleration have uniform orders \(u^{-1/3},u^{-4/3}\). Continuity and Euler-Poisson give \(\ddot S=\partial_i\partial_j(Sv_i v_j)-\partial_i(Sa_i)\) in ordinary coordinates. The derivative multipliers composed with \(\Omega^{-2}\) are \(L^2\)-bounded for \(m>0\), giving an integrable \(O(u^{-5/3})+O(u^{-7/3})\) source. The omitted retarded field has energy-norm bound \(O(T^{-2/3})\) for the two-term seed. This is a conservative analytic convergence bound, not a percent error estimate.

The numerical probe transports mass to radial cells, uses a sine transform for \(r\phi\), and integrates a linearly interpolated source exactly within each oscillator timestep. The outer boundary is beyond the travel distance from the past cloud. At \(T=24\) the flat profiles differ from the \(T=48\), finer preparation by less than .09% in the recorded norm on the inner three radii. Starting with an artificially empty remote field instead at \(T=24\) changes the profile by roughly 4%, which is not the convergence of the two-term preparation.

## 2. Fixed curved history as an independent preparation

The same pressureless shell history defines a marginally bound GR Painleve-Gullstrand geometry. Treat \(\psi=\sqrt3\gamma R_J\) as a probe, rather than forcing its inferred curvature back into the prescribed metric. The exact quadratic-gravity trace equation on a prescribed Jordan background is \((\Box_J-m^2)\psi=-D_J/\sqrt3\). In the weak scalar limit \(\psi=\phi+O(\phi^2)\). The comparison metric is
\[
 ds^2=-dt^2+(dr-v(t,r)dt)^2+r^2d\Omega^2,\qquad
 v=-\sqrt{2M(a(t,r))/r}.
\]
Here \(n=\partial_t+v\partial_r\) is the dust normal, and the spatial slices are flat. Evolve the *linear* scalar on this curved background. With \(\chi=r\phi,\ p=n\chi,\ q=\partial_r\chi,\ W=\partial_r v\), and \(H=2M/r^3\), the regular radial equation is
\[
 np=\partial_rq-Wp-(m^2+H-D_J)\chi+rS,\qquad
 nq=\partial_rp-Wq.
\]
The curvature term uses \(\Box_2r=r(H-D_J)\); it vanishes for the flat comparator, not in the real fixed-GR exterior. The start uses the same remote adiabatic seed. This calculation compares two remote cuts and grid spacings numerically; the rigorous flat tail bound above is not asserted for the curved model. The curved \(r\phi\) field has odd parity at the center, and its radial derivative is audited separately.

| Target compactness \(C\) | Flat retarded center \(\phi\) | Flat retarded center \(\partial_t\phi\) | Departure from instant tracking |
|--:|--:|--:|--:|
| .03 | .004611 | .001839 | 1.03% |
| .18 | .026108 | .024960 | 6.39% |
| .30 | .041528 | .050288 | 10.94% |

The curved prehistory changes the \(C=.30\) matched field and normal velocity by about 13% in the combined recorded profile norm versus the flat-probe preparation. The difference is about 1.35% for \(C=.03\) and 7.84% for \(C=.18\). The flat probe therefore cannot by itself establish how accurately the initial scalar is prepared at these compactnesses.

## 3. Coupled match and forward evolution

At \(t=0\), set the Einstein areal label \(r=a\). Set \(\Gamma^2=1+U^2-2\mathcal M/r\), \(B=1/\Gamma\), \(\Phi=\Gamma\phi'\), and \(D_E=e^{-4\phi/\sqrt3}D_J\). For the flat probe, match \(\Pi=\partial_t\phi+U\phi'\), the leading convective normal derivative. The curved-PG probe already supplies its dust-normal derivative. With \(U\) prescribed by earlier dust inflow, the Hamiltonian and momentum constraints reduce to
\[
 \mathcal M'=r^2[D_E+(\Pi^2+\Gamma^2\phi'^2)/2+V-\Pi\phi' U],
 \qquad W=U'+r\Pi\phi' .
\]
Integrate the mass ODE outward and use the two supplied scalar profiles; \(\mathcal M\) is the resulting coupled mass, not the GR history's mass. For the baseline match the flat areal label and canonical scalar are identified at first order. A separate algebraic frame control instead uses \(N=\sqrt{1+2\psi/\sqrt3}\), \(\phi=\sqrt3\log N\), \(r_E=Na\), \(\Pi_E=n_J\phi/N\), \(U_E=v_J+a\,n_J\phi/\sqrt3\). This preserves the prescribed physical areal radius and inward areal velocity exactly at the match; the radial metric is still re-solved from the constraints. The reconstructed initial states have positive \(\Gamma\) and positive physical outgoing slopes. The CP108 equations then evolve both gravity and scalar with conserved comoving dust. These data are not set back to instantaneous screening at the matching surface.

The finite-grid comparison uses regular central parity, positive initial radius slopes, and a causal reporting region separated from the artificial outer boundary. A density-normalization error in an early test came from omitting the initial \(B_0\) factor when \(B_0\ne1\); it was corrected. Direct differentiation without dissipation also developed a nonconvergent center instability. The reported runs use a flux form for the spherical scalar gradient and high-order dissipation, and compare an independent direct-gradient, stronger-dissipation stencil. The rejected early apparent sign crossings are not physical results. Reported times end at the explicit numerical \(B_J=.10\) safety criterion, not a diagnosis of a singularity.

| Preparation | \(C\) | Physical trapping time | End of tested run |
|:--|--:|--:|--:|
| Flat retarded, coupled future | .18 | 1.199084 | 1.204415 |
| Instant Yukawa plus tracking | .18 | 1.199135 | 1.204758 |
| Flat retarded, coupled future | .30 | .858984 | .904291 |
| Instant Yukawa plus tracking | .30 | .859218 | .905195 |
| Curved retarded, leading-order match | .30 | .858585 | .904431 |
| Curved retarded, algebraic frame match | .30 | .875141 | .922878 |
| Flat retarded, algebraic frame match | .30 | .878002 | .929622 |
| Marginal GR control | .18 | 1.263846 | 1.323047 |
| Marginal GR control | .30 | .882631 | 1.024825 |

Across the converged probes no tested event had both Jordan null slopes positive. Both ray families have negative net affine changes in their tracked intervals. The explicit algebraic frame match shifts trapping by about .0166 for the curved \(C=.30\) seed relative to the leading-order match, a larger change than the difference between flat and curved probes at a fixed frame-matching choice. The sign of the outcome survives. This sensitivity forbids a precision claim about the physical delay or advance. The GR run checks the exact marginal dust radius and velocity; its use here is a control, not proof that a matched relativistic scalar past accelerates an arbitrary star. The \(C=.30\) flat preparation, remote-cut, alternative stencil, larger-domain and half-step variations change trapped time by less than \(1.1\times10^{-5}\) across the reported resolutions. In the baseline refined flat matches, initial Hamiltonian residuals are below \(7\times10^{-7}\); final residuals grow as physical volume shrinks. In the algebraic frame controls the fine-grid Hamiltonian residuals near \(t=.88\) are .00113 and .00321 (curved and flat past, respectively). The refined flat tests reach about .0083 or .0032 at their safety stops for \(C=.18,.30\), respectively. The affine budget mismatch is at most \(1.1\times10^{-7}\) on those fine bundles. These figures are convergence evidence, not interval certificates.

**Scope and next check.** [Hellaby and Lake](https://adsabs.harvard.edu/pdf/1985ApJ...290..381H) explain regular extrema and shell crossings in GR dust. Here the monotone past is fixed exactly, the scalar probe is linear, and only the future is coupled after constraint matching. Relative differences between the probe and genuinely coupled prehistory remain unbounded by this checkpoint at moderate compactness. The strongest next falsifier is a continuously coupled infall beginning substantially more dilute, with convergence at the matching time as the start is moved earlier, or a pressure-supported matter model if dust caustics become limiting.

