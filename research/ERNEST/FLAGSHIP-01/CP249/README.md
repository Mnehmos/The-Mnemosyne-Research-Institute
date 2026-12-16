---
title: "CP249 | Energy flow turns around while charge and light keep falling"
author: "Levario Ramirez"
date: "16 December 2026 | Collapse reversal research checkpoint"
---

### In plain language

**In a weakly contracting classical Dirac shell, the direction of energy flow briefly turns outward. The conserved charge keeps moving inward, and incoming light keeps converging.** These three measurements are not interchangeable. Tangential pressure redirects energy flow even though the radial pressure initially vanishes. The result is a local distinction in a model, not a mechanism for sustained expansion or universe formation.

### What was proved

The initial data share the areal density and enclosed mass of the matched CP247 phase pair, but now have genuinely inward energy-frame velocity. In a nondegenerate shell, the timelike eigenvector of the stress tensor gives an invariant local energy frame. Put $P=R_t$, $R_x^2=1+P^2-2Gm/R$ and $P=-\beta R(1+R^2/L^2)^{-3/2}$. For the free branch, $p_r=0$ and $p_t=\rho/2$ initially. Stress conservation gives the energy-frame proper acceleration $a_E=(1+P^2-3Gm/R)/R$ in areal radius, while the conserved spinor current has $a_N=-Gm/R^2-R_x^2\partial_R\log n$. At the shell center (R=1.5), these have opposite signs for (2Gm/R<2/3). Both null slopes *initially decrease* by the positive null stress. Smooth local evolution therefore ensures a short energy-flow turnaround from sufficiently small positive (β), without either null sign changing there. It does not prove a turnaround at finite arbitrary contraction speed.

### What actually ran

34 coupled local runs to (t=.56), including two phase signs, no-motion and expansion controls, free and contact sources, three grid spacings and a half-step control. Constraint-consistent areal profiles were remapped from the regular center separately for each contraction rate. For the free (β=.05) run, the energy-flow turn occurred at (t=0.067229, 0.066595, 0.066461) as spacing was halved, with a half-CFL value of (0.066461). It was contracting again by (t=.20). At (t=.070), the local light slopes along the energy-frame track were (+0.853) and (-0.921); the charge velocity on its own track was (-0.079). The stronger (β=.10,.35,.8) free cases did not turn outward on that energy-frame track. A near-zero reported crossing in one (β=0) diagnostic is roundoff on an initially stationary trajectory, not an inward-to-outward result.

![Finest weak-inflow control. The dashed time marker is the energy-frame turnover. Right: outgoing and incoming affine slopes measured along the energy-frame trajectory; these curves are not two individual ray histories.](flows.png){ width=90% }

No sampled trapped or anti-trapped sphere was found; minimum (1-2Gm/R=0.545). At finest spacing the largest sampled null-ledger discrepancy was below $9.6\times10^{-7}$, and the shrinking-domain charge error below $1.6\times10^{-7}$. Initial exact source and constraints were independently checked, and six phase/velocity time-reversal fixtures pass. The contact controls already contain negative null stress at initialization and later develop negative ordinary density. At (β=.35) and (.8), their best inward opening recovered only 2.54% and 1.93% of the required slope respectively. A failed frozen-endpoint pilot was corrected using exact vacuum traces; its outputs are not used as evidence.

### Scope and next falsifier

This is classical conformal Einstein–Dirac evolution on a finite causal annulus, not a physically prepared quantum source. The exact claim is local; the finite run is not a general no-go theorem. The next test should make the charge move outward too on the decreasing side of the density profile, then ask whether that materially improves the incoming null budget without preloading negative stress.

[Primary literature: Ventrella and Choptuik](https://arxiv.org/abs/gr-qc/0304007) and [Hayward](https://arxiv.org/abs/gr-qc/9408002). Related checkpoint: [CP248](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/269). AI-assisted derivation and computational verification; no external peer review or priority claim.
