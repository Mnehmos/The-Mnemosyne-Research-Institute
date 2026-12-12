---
title: "Ernest Flagship 01 | Checkpoint 060"
subtitle: "A continuum bound on an outgoing trapping threshold"
date: "12 December 2026"
---

## Result

The CP059 search tested finite sets of spinor profiles. CP060 removes that restriction: it excludes a local outward turn at the trapping threshold for **every square-integrable positive-frequency Dirac profile in the specified momentum band**, subject to the energy and flux conditions below. The stress ratio must exceed 1 to turn outward. The verified upper bound is 0.985.

| Free-energy cap | Certified target radii |
|---|---:|
| \(\|y\|^2\le R\) | \(0<R\le5.3\) |
| \(\|y\|^2\le0.75R\) | \(0<R\le7.5\) |

Radii are in reduced Compton wavelengths (\(m=1\)); the momentum band is \(0\le p/m\le4\). The comparison uses a proper-flat slice, the axial-neutral spherical Einstein–Dirac sector, and allows a canonical massless scalar. Only the **total** flux must be inward at the sphere: the result includes complex spinor phases and scalar counterflow. The bound on free comparator energy is an assumption, not a universal ADM bound.

## Why the proof is not a basis scan

Write \(y=\sqrt{2GE}\,c\) for the energy-weighted spectral coefficient. The local density \(d_D=8\pi G R^2\rho_D\) and the stress ratio \(z=4\pi G R^2(\rho-P_r)\) depend only on four exact evaluation functions, namely \(f,h,Ef,Eh\). At a tangent outgoing marginal sphere, \(d_{\rm tot}-j_{\rm tot}=1\) and \(n\theta_+=2(z-1)/R^2\). Inward total flux and nonnegative scalar density imply \(d_D\le1\); the massless scalar does not contribute to \(z\).

Subtract a nonnegative multiple of \(d_D\) from \(z\). What remains is a finite-rank quadratic form on the **full** space of momentum profiles. Anything orthogonal to the four evaluation functions can carry energy but cannot affect this local form. Bound its largest eigenvalue using interval-enclosed Gram integrals, not a fit in a finite profile basis. The integration proof bounds the complex-momentum Taylor remainder of the quadrature rule and the real-radius variation between interval centers. Positivity is checked using interval matrix pivots. A separate elementary estimate covers \(0<R\le0.2\). It follows that the outward null expansion decreases at the tested tangent, with \(n\theta_+\le-0.03/R^2\).

Relaxing the inward-flux assumption gives a second test: an upward turn within the interval-certified range would require total outward flux \(8\pi G R^2J_{\rm tot}>3/68\), even before imposing global collapse constraints.

## Where the proof stops

The two local constraints alone are not a general obstruction. Numerical witnesses in the enlarged local set reach \(z=1.01954\) at \(R=6,\Lambda=1\) and \(z=1.07615\) at \(R=9,\Lambda=0.75\). Both have negative density in sampled regions and a larger compactness peak outside the target radius. They are **not** admissible collapse reversals. Test the CP059 exterior mass cuts on continuous profiles next, rather than extrapolating this bound to larger radii.

A finite-radius geometric bridge is available if a flat interior and inward total flux extend beyond the target, and the comparator's energy outside that interior is controlled. The checkpoint derives the required tail allowance but has not established it for stellar data. No nonzero torsion, full stellar evolution, or sustained expansion is demonstrated.

## Reproduce and compare

Run the interval verifier and relaxed-witness controls in the linked Issue #14 research branch. The derivation records the exact inequality, quadrature error, arithmetic checks and failed coverage strategy. The principal literature comparators are [Ventrella and Choptuik's spherical Einstein–Dirac collapse](https://arxiv.org/abs/gr-qc/0304007) and [Fewster and Mistry's free-field quantum weak energy inequalities](https://arxiv.org/abs/gr-qc/0307098). Neither proves this specific local cap-dependent bound; our slice comparator is not a timelike quantum energy inequality. Novelty has not been established.
