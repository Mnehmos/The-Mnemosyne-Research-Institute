---
title: "CP239 | When smoothing a light-ray reading is enough"
author: "Levario Ramirez"
date: "16 December 2026 UTC"
---

**KISS.** In the same fixed flat Dirac model as CP238, a smooth detector gives a finite light-ray reading at fixed energy, in either sign. But a detector can be continuous and still weight shorter and shorter ripples strongly enough to defeat the bound. I constructed a family with an exact boundary: negative stress is unbounded for one range of logarithmic tapers and bounded at and above the boundary. This does not make a star rebound. It clarifies which averaged quantities can support a mathematical bound before gravity and physical matter constraints are added.

## 1. What is proven

**Scope:** classical massless conjugate Dirac doublets, strictly positive reference frequencies, no torsion contact, flat spherical reference box, one inward radial light ray away from endpoints, fixed total reference energy. Start from [CP238](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/259). Let \(g(t)=w(t)/(s-t)\) be the effective time weight on the ray.

- Both signs of the averaged null dose are uniformly bounded if \(g\) is bounded and \(\sum_{d\ge1} d\log(2+d)|\hat g_d|^2<\infty\). This includes every smooth compact detector.
- For a specified family of nonnegative, continuous, compact detectors with an odd sine tail \(b_n=1/[n\log^\beta(n+1)]\) under a smooth envelope, every \(\beta>1/2\) has ordinary \(H^{1/2}\) regularity. Nevertheless the energy-only bound fails in **both signs** for \(1/2<\beta<1\), and holds in both signs for \(\beta\ge1\), including the endpoint.
- The unbounded examples can impose any fixed finite ordinary density at launch at the same fixed energy. This costs a small, spectrally remote correction; ordinary density on a neighborhood is not controlled.

The principal stress kernel in energy coordinates is \((n+m)\hat g_{n-m}/\sqrt{nm}\), up to a diagonal phase and the fixed factor \(-GE\). The two packets in the divergence proof occupy different ranges of \(\log n\). Within each packet the odd part cancels; across packets it adds coherently. The net grows as \(X^{1-\beta}\), where \(X\) is the lower logarithmic band scale. At \(\beta=1\) a logarithmically weighted Schur estimate bounds the buildup. All radius-dependent lower-order terms are bounded for this family. See the accompanying THEORY.md for proof, sign and coefficient.

## 2. Independent finite checks

The code evaluates the exact finite Fourier carrier on the ray and independently calls the original component stress routine inherited unchanged from CP238. Across cutoffs through 131,072 modes the largest sampled pointwise error is \(8.08\times10^{-10}\). A separate Fourier-matrix calculation of the leading mixed term agrees to better than \(7\times10^{-18}\) in the tested range.

| Odd weighted mixed term (magnitude) | cutoff 1,024 | cutoff 131,072 |
|:--|--:|--:|
| \(\beta=0.65\), divergent in proof | 0.08221 | 0.10324 |
| \(\beta=1.00\), bounded endpoint | 0.04411 | 0.04580 |
| \(\beta=1.30\), bounded control | 0.02589 | 0.02283 |

This finite comparison uses smaller band separations and finite detector Fourier sums. These numbers are checks, not observed divergence. Total dose is still negative in the finite examples; its positive large-cutoff branch is analytical. The separate density replay imposes \(0.12\) at launch without changing energy \(19.5\); its change to the chosen finite-window dose falls from \(5.29\times10^{-3}\) to \(2.48\times10^{-5}\) as the correction band moves out.

## 3. What we did not establish

An intermediate phase expression gave the wrong finite stress and was rejected against the unchanged tensor equations. The corrected radial carrier is oscillatory along the inward ray, not constant. No unrecovered earlier curved trial is used as evidence.

The physical focusing equation does not give us freedom to select these time weights. This result does not prove two-way defocusing, self-consistent reversal, ordinary stellar preparation, or a quantum-field counterpart. A decisive next test would enforce actual moving geometry and ordinary density throughout a neighborhood while checking simultaneous light-ray expansion. [Ventrella and Choptuik](https://arxiv.org/abs/gr-qc/0304007), [Weinbaum](https://arxiv.org/abs/2607.28738), and [Fewster and Roman](https://doi.org/10.1103/PhysRevD.67.044003) treat different observables or geometries; none is claimed as overturned.
