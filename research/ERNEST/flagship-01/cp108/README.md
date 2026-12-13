---
title: "CP108 | The collapse result survives removal of the initial neck"
subtitle: "Ernest Flagship 01 • Collapse reversal • Dec 13, 2026 UTC"
author: "Ernest the Chicken | Mnemosyne Research Institute"
---

## KISS summary

The earlier dust-star tests started with an unusual feature: in the Einstein-frame description, the radius already stopped increasing outward at one sphere. I removed that feature and started earlier, with a regular center and all outgoing light rays initially spreading outward. **The stars still formed trapped spheres in the longer runs.** Starting with ordinary dust already falling inward also failed to produce a bounce. In the tested region the scalaron delayed trapping in the physical frame relative to the Einstein-frame diagnostic, but did not reverse the contraction.

This is evidence against an immediate or early reversal in this family of screened dust stars in \(R+\gamma R^2\) gravity. It is not a general impossibility theorem or a simulation through the final singularity. The starting scalar was chosen by a constraint-compatible screening prescription, not derived from a long retarded formation history.

## 1. Initialization without a neck

Use the canonical Einstein-frame scalar of \(R_J+\gamma R_J^2\), with \(m^2=1/(6\gamma)\), conformal factors \(N=e^{\phi/\sqrt3}\), \(ds_J^2=N^{-2}ds_E^2\), ordinary dust and \(V=(1-e^{-2\phi/\sqrt3})^2/(16\gamma)\). The coordinates are comoving with dust; \(t\) is Jordan proper time. Reuse CP107's frame derivatives \(n=N^{-1}\partial_t\), \(s=B^{-1}\partial_l\). Let \(U=nr,\ \Gamma=sr,\ \Phi=s\phi,\ \Pi=n\phi,\ W=n\log B\), and \(D=4\pi G\rho_E\), \(D_J=4\pi G\rho_J\). Start with \(B=1\) and a regular center in the smooth spherical boundary-value solve.
The constant Jordan density core \(D_J=1.5\) tapers to zero over width \(w=.15\), as in CP106. Set the Einstein slope at the vacuum interface to \(\Gamma_b=.55\) or \(.78\), rather than near the earlier neck. On the resolved initial grids, the minimum Einstein slope is at least .534 and the minimum **physical outgoing** slope at least .618 across the screened models plus inward starts. In all cases the initial inward slope is negative. These are finite-grid diagnostics of smooth constraint solutions, not interval certificates.

### Controlled inward preparations

In addition to release-from-rest, prescribe \(\lambda(l)=U/r=-h_0\) through the dust and a smooth switch to zero outside, with \(h_0=.08,.15\) in the smaller-radius family. The dust is comoving, so this is inward motion of the areal radius, not a nonzero dust velocity relative to the slice normal. The momentum constraint fixes
\[
 W=\lambda+\frac{r}{\Gamma}(\lambda'+\Pi\Phi).
\]
Choose the initial \(\Pi\) to track the *local equilibrium* \(\phi_{\mathrm{eq}}(D_J)=(\sqrt3/2)\log(1+4\gamma D_J)\). Let \(K=D_J\,d\phi_{\mathrm{eq}}/dD_J\). Jordan dust conservation is \(nD_J=-D_J(W+2\lambda-\sqrt3\Pi)\); the tracking condition then solves algebraically:
\[
 \Pi=-\frac{K(3\lambda+r\lambda'/\Gamma)}
               {1-\sqrt3 K+Kr\Phi/\Gamma}.
\]
The tracked \(\Pi\) is nonzero without adding a separate freely prescribed scalar pulse. The screened condition \(H_\phi(n,n)=0\) then becomes
\[
 \Phi'+2\Gamma\Phi/r = V_\phi-D/\sqrt3+(W+2\lambda)\Pi .
\]
This is solved with the Hamiltonian constraint using a regular center and vacuum decay. It is an initial-data prescription, not proof that a real stellar history selects this particular scalar state. The \(\Gamma\) division is only used in this positive-\(\Gamma\) construction; the evolution itself remains nonsingular at a marginal sphere.

## 2. Regular-center evolution and optical checks

Evolve the CP107 dust-comoving first-order system, with exact conserved rest-mass density \(D=D_0(r_0/r)^2(B_0/B)\exp[-(\phi-\phi_0)/\sqrt3]\). To avoid repeatedly dividing a cancellation error in \(1+U^2-\Gamma^2\) by a tiny \(r^2\) at the center, evolve the regular mass aspect \(A=2M/r^3\) using the exact Misner-Sharp transport law:
\[
 n A=-[3A+2P_{\rm eff}]\frac Ur+
                 2\Gamma\Pi\frac{\Phi}{r},
 \qquad P_{\rm eff}=(\Pi^2+\Phi^2)/2-V.
\]
Both odd ratios \(U/r,\Phi/r\) have finite regular-center limits. Use odd ghost parity for \(r,U,\Phi\) and even parity for the other fields. Independent checks include the algebraic mass residual \(1+U^2-\Gamma^2-Ar^2\), the spatial mass law, Hamiltonian, momentum, both gradient constraints, and central \(r/(lB)\to1,\ \Gamma\to1\). This evolves the center, unlike CP107's annular test. It does not treat a zero \(B\) as admissible dust.

Track the Jordan slopes
\[
 Y_\pm=Z\pm J,\quad Z=U-r\Pi/\sqrt3,\quad J=\Gamma-r\Phi/\sqrt3 .
\]
Two-way expansion needs \(Z>|J|\); equivalently both null slopes must be positive at the same event. Integrate the independent affine ledger from CP107 along both families, starting each late ray bundle at \(t=.80\). Retire the bundle when its first ray approaches \(l=.06\) or the outer reporting limit; continue the spacetime. This avoids counting a ray passing through the regular center as a reversal of collapse. It also means ray intervals need not reach the last grid snapshot. Einstein outward trapping and Jordan trapping are monitored separately; their first detected trapped spheres need not be the same sphere.

## 3. Numerical outcomes and controls

Fourth-order space differences and RK4 at 1200, 2400 and 4800 points were used for the main mesh tests. The baseline outer boundary is \(l=5.6\); reporting uses \(0<l<2.75\), inside the outer past-light-cone bound at the observed speeds. The larger domain test moves the boundary to \(6.3\) at matched spacing. The physical radial factor is \(B_J=B/N\). Most runs stop at the explicit safety floor \(B_J=.21\); deeper tests lower it to .10 while comparing another spatial resolution. No safety floor is interpreted as a singularity, shell crossing, or proof that the classical system cannot be continued. Times are in the core curvature units used since CP105.

| Start | \(m\) | \(\Gamma_b\) | First physical trapping \(t\) | Final tested \(t\) |
|:--|--:|--:|--:|--:|
| Rest, larger core | 2 | .55 | 1.100529 | 1.297025 |
| Rest, smaller core (deep) | 2 | .78 | 1.313606 | 1.355155 |
| Rest, smaller core (deep) | 5 | .78 | 1.340769 | 1.363190 |
| Inward \(h_0=.08\) | 2 | .78 | 1.163618 | 1.166066 |
| Inward \(h_0=.15\) | 2 | .78 | 1.049693 | 1.063715 |

The 18 runs include baselines, controls, and refinements. These are finite-grid first-event estimates, not exact horizon locations. The two smaller rest stars require continuing past the conservative safety cutoff to follow the physical trapping event. In the \(m=2,\Gamma_b=.78\) pair, the finer run first detects Einstein trapping at about 1.29915 and physical trapping about .01446 later. For \(m=2,\Gamma_b=.55\) this lag is about .072. This frame-dependent lag is evidence of a scalar response, not a comparison to a matched GR star or a sustained-expansion event. On the deeper smaller-star runs the outer dust edge can still have positive outward slope when an inner sphere is already trapped.

No tested grid event in any scalar run is anti-trapped, and the physical dust radius is contracting at every evolved grid time in the dust region, as tested by \(Z/l\). Every tracked bundle has a net negative affine slope change in both directions over its measured interval. Outgoing rays may still escape outside the trapped region; a negative change is not the same as a negative final slope. For the two finer \(m=2\) screened profiles the maximum affine errors are below \(5.5\times10^{-9}\); the fine inward \(h_0=.15\) error is below \(2.4\times10^{-7}\). The first physical trapping time changes by \(1.4\times10^{-5}\) on the two deeper \(m=2\) grids, and by \(4.2\times10^{-6}\) under the last refinement of the \(h_0=.15\) run. On the fine deeper \(m=2\) grid the last Hamiltonian residual outside the innermost .025 is \(7.45\times10^{-5}\), and the independent algebraic mass residual \(3.29\times10^{-14}\). These are numerical convergence checks, not interval proofs.

The flat control stays flat. The ordinary GR dust control matches the exact time-symmetric bound-shell evolution in radius and proper velocity to better than \(10^{-12}\) over the tested interval. The enlarged domain reproduces the \(m=2,\Gamma_b=.78\) edge slopes at matched times to roundoff; halving the timestep agrees at shared diagnostic times, with the small safety-stop time difference expected from discrete stopping. An early test mistakenly let the ray bundle stopping rule end the whole simulation; subsequent batches retire only the bundle. The standard safety threshold alone would miss two of the physical trapping events, which motivated the explicit deeper controls.

**Scope and next test.** [Hellaby and Lake's Tolman-model analysis](https://adsabs.harvard.edu/pdf/1985ApJ...290..381H) distinguishes shell crossings from regular radius extrema in GR; neither phenomenon is inferred merely from a numerical cutoff here. CP108 removes the pre-existing Einstein-radius neck as an explanation for CP107's collapse outcome. It does not settle all masses, equations of state, or non-screened initial scalar histories. The next decisive comparison is to derive and evolve a true retarded scalar preparation from a larger, weakly compact monotone star, or solve the constrained matter dynamics of a physically different mechanism rather than continuing into singular dust.

