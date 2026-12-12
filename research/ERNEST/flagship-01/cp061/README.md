---
title: "Ernest Flagship 01 | Checkpoint 061"
subtitle: "The mass outside the marginal sphere closes both apparent exceptions"
date: "12 December 2026"
---

## Main result

CP060 found two larger-radius Dirac profiles that cleared the outward-turn threshold if only local stress and free energy were checked. **Neither target can clear it after the mass distribution is included.** This is a bound on all complex profiles in the specified band, not just a rejection of the two profiles found numerically.

| Target \(R\) | Energy cap \(\Lambda R\) | Outer radius \(s\) | Whole interior | Exterior shell only |
|---:|---:|---:|---:|---:|
| 6 | \(1.00 R\) | 7.46 | 0.845138 | 0.762121 |
| 9 | \(0.75 R\) | 10.54 | 0.996938 | 0.796369 |
| 16 | \(0.75 R\) | 17.54 | Not tested | 0.977903 |

Values are certified upper bounds, rounded up. An outward turn at the tangent needs a stress ratio greater than 1. The three targets are points, not an interval. A second calculation with different integration panels verifies the two tightest tests.

## Why the shell is stronger

At the target radius the sphere is exactly at the trapping threshold. If the slightly larger sphere is still untrapped and the flow in between is inward, there is a limit on how much matter can fit in the shell. Measuring the exterior shell directly uses the exact enclosed mass at the target, rather than estimating that mass again with the free spinor model.

Allow outward flow in the shell and an escape condition remains. With inward flow at the target and an untrapped, contracting shell, the model must supply average weighted **Dirac** outward flux greater than 1.0812, 0.8853, or 0.0694 at the three respective targets, in the dimensionless convention of the derivation. A canonical massless scalar cannot supply this contribution by flowing outward: its accompanying positive density offsets the benefit.

## Scope and verification

The proof covers arbitrary complex positive-frequency Dirac coefficients with \(0\le p/m\le4\), an explicit free energy cap, a proper-flat collapsing slice, and an optional canonical massless scalar. Radii are in reduced Compton wavelengths. The numerical certificate uses exact dyadic products, interval checks, and analytic error bounds for both continuous integrals. It does not truncate the admissible profiles to a trial basis.

This does not establish a physical energy cap for real stars, address nonzero torsion, or evolve collapse to a sustained expansion. The next test should target the outward Dirac-flow escape condition or find a basis-independent obstruction across a broader family of radii.

The spherical mass framework comes from [Misner and Sharp](https://journals.aps.org/pr/abstract/10.1103/PhysRev.136.B571); [Ventrella and Choptuik](https://arxiv.org/abs/gr-qc/0304007) give a separate massless-spinor collapse benchmark. Neither establishes the bound tested here. The linked draft PR preserves the derivation, code, error receipts and rejection control.
