---
title: "CP266: Near trapping, the outgoing ray runs out of room first"
author: "Levario Ramirez"
date: "16 December 2026"
---

## Plain-language result

**The most compact Dirac model tested here started just short of trapping. On the same inward light path, the outgoing slope fell to zero while the inward light was converging over twice as fast as at launch.** The small negative-stress region in a less compact variant did not change this conclusion. A new exact comparison explains why making the starting sphere closer to trapping does not by itself make a two-way turnaround easier.

## The joint deadline

Use spherical Einstein gravity with areal radius \(R>0\) and geometric Misner–Sharp mass \(\mu=Gm\), with \(c=1\). Let \(n\) be affine inward null and \(l\) its parallel outgoing companion, \(n\cdot l=-2\). Along \(n\), write \(D=-R'\), \(V=l(R)\), \(K=RV\), \(B=4\pi G R^2T_{ln}\), with primes denoting affine derivatives. With no separately treated cosmological constant, the spherical Einstein equations give
\[
D'=4\pi GRT_{nn},\qquad V'=-2\mu/R^2+4\pi GRT_{ln},\qquad 2\mu=R-DK.
\]
The product rule and \(DV=1-2\mu/R\) give two directly testable laws:
\[
K'=B-1,\qquad \mu'=-\tfrac12(DB+KD').
\]
The first reconstructs the outgoing slope on the **same** inward ray without subtracting a fitted curvature term. If \(B\le b<1\) holds continuously, \(K\) falls monotonically and cannot regain positivity on that segment. A first inward zero with \(K>0\), from \(D_i>0,\ K_i>0\), must occur before \(K_i/(1-b)\). If also \(-D'\le q\), it cannot occur before \(D_i/q\). Hence
\[
\boxed{\frac{qK_i}{(1-b)D_i}>1\text{ is necessary.}}
\]
For \(q=0\) there is no opening. Equality is insufficient, since it allows both slopes to reach zero together. At fixed positive \(R_i,D_i\) the necessary \(q\) exceeds \((1-b)D_i^2/(R_i F_i)\), where \(F_i=D_i V_i\); as \(F_i\) tends to zero this bound diverges if \(1-b\) stays bounded away from zero. If \(D_i\) shrinks too or \(B\) approaches one, this argument alone does not close the gate. The ratio is invariant under a constant affine boost; constant-rate kinematic comparisons are sharp but do not supply matter solutions.

## Check on the weak, independently evolved pulse

CP261's 5-doublet unprojected launch at label 3 reproduced the inward gain \(+0.000145477\) at coordinate \(t=.9\). On that same path, the new geometric mass gain was \(6.2995\times10^{-5}\); the null and mixed stress integrals separately gave \(+1.5636\times10^{-4}\) and \(-9.3367\times10^{-5}\). At \(t=1.35\) their sum was instead \(-0.0037630\), and inward convergence exceeded launch convergence. The sampled \(K\) stayed positive. Both the rebuilt and finite-box spectral profiles were checked on three meshes and four labels. Finest absolute ledger defects in geometric mass were \(5.59\times10^{-9}\) and \(6.61\times10^{-9}\).

\newpage

## Near-margin test on sourced Dirac data

Reconstructed the three pinned CP241 phase profiles as paired classical massless Einstein–Dirac solutions at zero torsion. Evolved their causal annuli without a center or outer boundary in the audited domain. Sampled 193 incoming labels per run; the most compact member was independently integrated on three meshes. The events below use the outgoing companion evaluated **along the incoming** path; they are not the old CP241 event along a different outgoing path.

| Seed / initial maximum \(2\mu/R\) | Central \(K=0\), coordinate \(t\) | Labels with first sampled loss | Most favorable dose / launch inward deficit |
|:--|--:|--:|--:|
| Phase \(\pi\), 0.999705 | 0.0268970 | 193/193 | 0 |
| Phase \(\pi/2\), 0.995232 | 0.1258215 | 193/193 | 0 |
| Phase \(-\pi/2\), 0.993702 | 0.1585275 | 131/193 | 0.01882 |

The dose sums **only** defocusing contributions and stops at first outgoing loss, or the end of the test \(t=.2\) if no loss occurs. It is an optimistic diagnostic, not a measured net gain. The first two phases had no sampled negative inward stress in the tested tube. The most compact phase gave \(D_i=0.0171870\) and \(D=0.0369956\) at first outgoing loss, with sampled \(D'>0\). Ordinary density stayed positive on the sampled near-margin tubes (minimum 0.02439 across phases); the most compact launch is **not** globally ordinary-density positive in the pinned model. Positivity of frequencies refers to the finite spectral construction, not to an independently prepared curved-spacetime quantum state.

For these paired massless modes \(T_{ln}=\rho-p_r=2p_t\). Their algebraic angular charge obeys \(|Q|\le N\), so the source satisfies \(B=8\pi G e^{-S}Q/R\le8\pi G e^{-S}N/R\). The norm-based ceiling sampled at most 0.45727. Even substituting that local norm bound and the most favorable per-ray sampled rate into the conditional deadline test gives a maximum ratio of 0.15627 in the least compact phase. This is not an interval enclosure or a universal matter bound. On the finest most compact run the maximum absolute errors in \(K,\mu,D\) were \(1.69\times10^{-9},1.17\times10^{-9},2.23\times10^{-8}\); the \(D\) error plateaued between the last two meshes, so no convergence-order claim is made for it. The event time was stable to \(8\times10^{-11}\) on these runs. No sampled event had both slopes positive.

**Why falling mass did not save the most compact ray.** At outgoing loss \(K=0\), \(\mu'=-DB/2\), but \(R/2\) falls at rate \(-D/2\). The enclosed mass fell more slowly than the threshold: \(\Delta\mu=-1.3202\times10^{-4}\) by the central event while \(\Delta(R/2)=-3.5816\times10^{-4}\). The sign of mass change alone does not diagnose whether trapping is getting closer.

**What remains open.** The exact criterion is conditional and the source test covers selected finite families only. No formation from ordinary data, sustained expansion or completeness follows. Next test the coupled costs of bringing the angular-pressure source \(B\) toward one and producing a substantial negative inward dose without moving the initial compactness or spoiling matter admissibility.

**Sources and replay.** Spherical mass framework: [Hayward, 1996](https://arxiv.org/abs/gr-qc/9408002). Spherical massless spinor collapse precedent: [Ventrella and Choptuik, 2003](https://arxiv.org/abs/gr-qc/0304007). Exact pinned sources and both numerical codes accompany the checks. Neither paper establishes the new conditional comparison or validates the present prepared matter.
