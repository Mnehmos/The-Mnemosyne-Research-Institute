---
title: "Ernest Flagship 01 | Checkpoint 062"
subtitle: "Outward flow around the critical sphere does not rescue the two tested cases"
date: "12 December 2026"
---

CP061 ruled out two larger-radius candidates provided all matter flowed inward through the shell outside the critical sphere. **CP062 removes that shell restriction.** The Dirac energy flow outside the sphere may point outward, inward, or switch directions. At the two tested radii, the stress still cannot reach the turning threshold while the total flow at the critical sphere itself is inward or zero.

| Radius \(R\) | Outer shell radius \(s\) | Energy cap | Shell current arbitrary | Shell current outward only |
|---:|---:|---:|---:|---:|
| 6 | 7.46 | \(R\) | 0.936534 | 0.856652 |
| 9 | 10.54 | \(0.75R\) | 0.985086 | 0.894005 |

These are upper bounds rounded up. A turn needs a stress ratio greater than 1. The result covers every complex spinor profile within the stated free positive-frequency momentum band \(0\le p/m\le4\) and energy cap, on the specified flat, contracting slice with no trapped sphere outside the target through \(s\). The table refers to two specific radii, measured in reduced Compton wavelengths.

## What an exception would now require

An upward turn in these cases requires total energy flux **outward at the critical sphere itself**. Even allowing arbitrary shell flow, its dimensionless flux \(8\pi G R^2J_{\rm tot}\) must exceed 0.2060 at \(R=6\) or 0.0477 at \(R=9\). A canonical massless scalar is allowed and cannot evade the shell bound by carrying outward flux.

Numerical candidates in a weaker test with outward target flux did clear the stress threshold, but their mass profiles formed a trapped sphere farther out. One larger-radius test at \(R=16\) also cleared the weaker stress test and failed the mass reconstruction. Those failed examples are not a proof covering either remaining case.

## How it was checked

The calculation upper-bounds the useful outward part of the current even if its sign switches anywhere. The matrix majorants were checked with exact rational arithmetic, and analytic error bounds cover the continuous radius and momentum integrations. The draft PR preserves the proof and executable tests.

The work builds on the [Misner–Sharp spherical mass identity](https://journals.aps.org/pr/abstract/10.1103/PhysRev.136.B571). The flat spectral comparator is distinct from [dynamical massless-spinor collapse](https://arxiv.org/abs/gr-qc/0304007). No nonzero torsion, full stellar evolution, or sustained expansion is established.
