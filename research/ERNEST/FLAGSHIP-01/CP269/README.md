---
title: "CP269 | Does propagation create the inward focusing?"
author: "Levario Ramirez"
date: "December 16, 2026"
---

## In plain language

The most compact tested Dirac pulse was already shaped to make inward light converge more strongly. Keeping the measured geometry and translating the launch profile without angular mixing accounts for **98.1%** of its net inward focusing at the first outward-expansion loss. Mixing adds a small amount of focusing in that run. It adds focusing in the other two compact preparations as well, but helps defocus light slightly in both weak controls. Neither effect reverses the inward light ray. This comparison locates the failure in these preparations; it is not a no-go result for other states.

**What is new?** An exact decomposition of the previously verified inward phase ledger, a bound on the transport correction from conserved number flux and derivatives, and an independent characteristic quadrature on the unchanged numerical histories. The decomposition alters neither the stress source nor the metric used in the actual solves.

## Exact characteristic comparison

Within the torsion-free, classical massless spherical paired-spinor reduction, let \(a,c\) be co-propagating and crossing chiral amplitudes on \(x=\ell-t\), with \(\gamma=e^S/R\). The PDEs are \((\partial_t-\partial_x)a=-\gamma c\) and \((\partial_t+\partial_x)c=\gamma a\). The real coefficient \(\gamma\) gives the angular mixing in this reduction, not a pure curvature effect: it is present even in flat spherical geometry. Along the outgoing characteristic from \(y=\ell-2t\), integration at fixed terminal \(t\) gives
\[
 b(t)=c(0,\ell-2t),\qquad
 e(t)=\int_0^t\gamma(s,\ell-2t+s)a(s,\ell-2t+s)\,ds,\qquad c=b+e.
\]
Inward radius slope deficit is \(D=-nR\). CP268 identifies \(D(0)-D(T)=16\pi G\, I[c]\), where
\[
 I[z]=\mathrm{Im}\int_0^T w z^\dagger z'\,dt,\qquad w=e^{-2S}/R.
\]
The same positive sampled weight is used for both traces. \(I[b]\) is a comparator in the same conformal coordinates and on the same metric, not a second Einstein–Dirac evolution. The difference is \(I[e]\) plus the two interference terms. Integrating \(b^\dagger e'\) once yields the alternative exact identity
\[
 I[c]-I[b]=\mathrm{Im}[w b^\dagger e]_0^T+
 \mathrm{Im}\int_0^T \{w e^\dagger(c'+b')-w' b^\dagger e\}\,dt.
\]
The sign in front of \(b'\) in the first integrand term is plus by complex conjugation. A sharp time prefix requires the upper endpoint term. Multiplying by a smooth gate uses the same identity with the gate folded into \(w\).

**Causal bound.** For the shrinking wedge bounded by the two characteristics from \(y,\ell\) at launch, \(\rho_N=\|a\|^2+\|c\|^2\), \(j_N=\|c\|^2-\|a\|^2\). Differentiate its spatial charge and apply \(\partial_t\rho_N+\partial_x j_N=0\): the left and right moving boundaries remove \(2\|a\|^2\) and \(2\|c\|^2\), respectively. At the tip the charge vanishes, so the summed two flux integrals are exactly \(P_*=\tfrac12\int_y^\ell\rho_N(0,x)\,dx\), assuming regularity over that wedge. Thus
\[
 E(t)^2=L_y(t)\!\left(P_*(t)-\int_0^t\|c(s,\ell-s)\|^2ds\right),
 \qquad L_y(t)=\int_0^t\gamma(s,y+s)^2ds,\qquad \|e(t)\|\le E(t).
\]
Triangle inequality makes the correction at most \(w(T)\|b(T)\|E(T)\) plus the integral of \(\{w(\|c'\|+\|b'\|)+|w'|\|b\|\}E\), in phase units. This bound retains a measured derivative budget; it is not a charge-only universal stress inequality. Exact identities assume a smooth solution on the wedge and \(R>0\) there.

\newpage

## Frozen runs and falsification

All five compact evolutions and six weak runs from CP268 were repeated with the same solver, labels, metric and gates. Interpolation of \(a,\gamma\) on an independent launch-coordinate grid followed by time quadrature reconstructs \(c-b\). The stress, geometric slope, transport, and integration-by-parts estimates are compared separately. Positive gain reduces inward focusing. Compact rows use each central ray's first \(K=RV=0\), where \(V\) is the outgoing radial slope; weak rows use label \(x=3\) at \(t=0.9\).

| Preparation | Actual gain | Launch comparator | Mixing correction | Causal correction cap |
|:--|--:|--:|--:|--:|
| Compact, phase \(\pi\), finest | −0.01980861 | −0.01943323 | −0.00037537 | 0.00373878 |
| Compact, phase \(+\pi/2\) | −0.08893218 | −0.07740138 | −0.01153079 | 0.03261562 |
| Compact, phase \(−\pi/2\) | −0.12659705 | −0.10379146 | −0.02280560 | 0.04879009 |
| Weak, unprojected, finest | +0.00014547 | +0.00012870 | +0.00001677 | 0.00168397 |
| Weak, finite-box spectral | +0.00013824 | +0.00012403 | +0.00001421 | 0.00165919 |

The causal cap includes the factor \(16\pi G\). Even if the correction in each compact central row took the most favorable sign permitted by its evaluated cap, it could not offset that row's launch focusing. This comparison conditions on the actual metric and derivative histories. In the most compact row the mixing-only gain is \(+9.81\times10^{-7}\), whereas interference contributes \(-3.76\times10^{-4}\). In the weak unprojected case, mixing alone instead contributes \(-2.61\times10^{-5}\) and interference contributes \(+4.29\times10^{-5}\). Interference, not the standalone transported component, determines the sign of both corrections.

The most compact reconstruction residual across all labels and sampled times decreases from \(2.62\times10^{-7}\) to \(6.19\times10^{-8}\) to \(1.53\times10^{-8}\) under successive refinement. Its worst discrepancy in the independently reconstructed phase budget decreases from \(1.49\times10^{-7}\) to \(3.44\times10^{-8}\) to \(8.51\times10^{-9}\). On the finest compact grid, the integration-by-parts residual is \(3.43\times10^{-12}\) and the number-flux equality discrepancy is approximately \(3\times10^{-9}\). These are convergence diagnostics, not interval enclosures. Two homogeneous constant-\(\gamma\) analytic controls verify opposite signs, Duhamel reconstruction, and number-flux equality.

## Scope and next test

The numerical observations are the eleven specified calculations, not new astronomical or laboratory observations. The compact runs have a finite-box spectral preparation caveat. None establish quantum preparation, dynamical torsion, geodesic completeness, sustained expansion, or a general obstruction. The closest published benchmark used paired massless Dirac fields for critical collapse, not the signed comparator used here: [Ventrella and Choptuik, gr-qc/0304007](https://arxiv.org/abs/gr-qc/0304007). The local characteristic identity is derived here without appealing to that paper's numerical results. No literature-priority claim.

**Next falsifier:** rebuild self-consistent compact data with altered launch crossing phase. Try to change the signed launch contribution while matching ordinary energy density, compactness, particle current and constraint checks, and test if the new inward benefit survives through the first outward-expansion loss. Changing data on a frozen metric alone does not count as a new collapse solution.

## Reproduction

The replay archive contains \(28\)-column ray traces, exact source pins, the observer patch, controls and saved receipts. Run `python recover.py`, then `OPENBLAS_NUM_THREADS=1 python run.py compact` and `OPENBLAS_NUM_THREADS=1 python run.py weak`, followed by `python verify.py`. Use a fresh copy to preserve the archived outputs. Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0. The source pins are to the CP268 commit and its recovered parents. This checkpoint is AI-assisted research and has not been externally peer reviewed.
