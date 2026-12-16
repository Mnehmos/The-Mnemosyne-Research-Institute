---
title: "CP241 | Near trapping, changing phase alone cannot beat curvature"
date: "16 December 2026 UTC"
---

**KISS.** I rebuilt the earlier nearly trapped sphere and reproduced its trapping event. In the surrounding tested region, curvature was at least three times stronger than the largest opposing term the existing spinor density could supply, even with the most favorable instantaneous phase. Changing phase while holding the measured density and geometry fixed would not reverse either conclusion about the inward slope. A different density distribution or geometry is still an open possibility.

## 1. An exact curvature-aware criterion

Continue [CP237](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/258) and [CP240](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/261) on [Issue #14](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/issues/14). Use the classical, spherical, massless, no-contact Dirac sector and the same conformal coordinates. Let \(B_\pm=R_t\pm R_x\), \(F=e^{-2S}(R_x^2-R_t^2)\), \(m=R(1-F)/(2G)\), \(n=|h_+|^2+|h_-|^2\), and let \(Q\) be the angular bilinear with \(|Q|\le n\). On an outward ray \(x=s+t\), the exact cross equation is
\[
(\partial_t+\partial_x)B_-
=\alpha Q-\gamma,\qquad
\alpha=\frac{8\pi G e^S}{R^2},\quad
\gamma=\frac{2G e^{2S}m}{R^2}.
\]
The sign of \(B_-\) is the sign of the affine slope \(D_-=e^{-2S}B_-\), but their derivatives on this ray are not interchangeable. If \(4\pi n\le e^S m\) on a segment, even substituting \(Q=n\) leaves \(B_-\) nonincreasing. It cannot cross from negative to positive anywhere on the segment. This statement is conditional on that solution's actual \(n,m,S\); changing physical initial phases can change all three and would need its own solved evolution. The threshold tests the cross-opening route and does not certify how \(B_+\) will evolve.

When that pointwise criterion fails, a stronger per-ray upper bound than counting positive stress alone is
\[
 \sup_{t\le T}[B_-(t)-B_-(0)]_+
 \le \sup_{t\le T}\left[\int_0^t(\alpha n-\gamma)\,du\right]_+ .
\]
It is a necessary test for crossing to compare this right-hand side with \(-B_-(0)>0\). Integrating over launches gives a total gain cap with the actual curvature retained. This cap remains meaningful when the old global charge budget is too large.

**A priori localized cap.** The current satisfies \(\partial_t n+\partial_x j=0, |j|\le n\). The past reach of the outward fan \([a+t,b+t]\) on the initial slice is \([a,b+2t]\). Apply the moving-interval balance to \([a+u,b+2t-u]\), \(0\le u\le t\). Nonpositive boundary contributions yield
\(\int_{a+t}^{b+t}n(t,x)dx\le\int_a^{b+2t}n(0,x)dx\).
Thus CP240's integrated gain cap without curvature can use the initial *causally reachable* norm at each time weighted by \(\sup_{x\in[a+t,b+t]}\alpha(t,x)\), not the total causal-box norm. A bound on this weight from geometry is still required. The mixed equation and norm inequalities apply to regular sourced geometry; the comparison is not an independent change of curvature by hand.

For prior context, [Hayward](https://arxiv.org/abs/gr-qc/9408002) distinguishes quasi-local mass and trapping from global horizons, and [Ventrella and Choptuik](https://arxiv.org/abs/gr-qc/0304007) treat massless Einstein–Dirac critical collapse. Neither is used as a source for the numerical claim here.

\newpage

## 2. Reconstructed initial data and numerical falsification

Fetched the exact CP237 source by Git blob hash. Reconstructed the same box \(L=36\), reference cutoff 36, 108-mode interval [0.6,10] and 0.10-window frozen witness, mixed it with the parent in each of the three recorded phases, and iterated the same Hamiltonian constraint and positive-reference projection to energy 19.5. The most compact phase is \(\pi\), with \(F=0.00029539231991\), within \(7\times10^{-15}\) of the old value. Its independently enriched negative-sector norm fraction is \(1.54\times10^{-13}\) or less in the tested basis; this is not a global frequency condition. The evolved tube remains at ordinary density above 0.0238 in the sampled region; the reconstructed initial slice elsewhere contains density down to −0.0321. It is not an ordinary stellar preparation.

Evolved 193 adjacent launch labels at offsets ±0.24 through \(T=0.20\), at three grids 0.005/0.0025/0.00125 and a wider annulus control. The central outgoing slope crosses zero at \(t=0.0328965682\), with **inward slope −0.037911955 at the same event**. No sampled outward ray enters two-way expansion. The largest sampled ratio \(4\pi n/(e^S m)\) is **0.32719**; enclosed mass is above 7.576 in the tested outgoing tube. Hence the phase-maximized term remains less than one third of curvature throughout these numerical samples, not merely at the central trapped event.

| Launch-integrated opening quantity | \(T=0.10\) | \(T=0.20\) |
|:--|--:|--:|
| Initial inward slope cost for the full fan | 0.0155871 | 0.0155871 |
| Global CP240 charge cap on standard annulus | 0.0349767 | 0.0710713 |
| Improved cap using causally reachable initial norm | 0.0058272 | 0.0123802 |
| Cap using actual evolved spatial norm | 0.0046757 | 0.0084618 |
| Positive gain cap retaining curvature | 0 | 0 |

The improved initial norm cap rules out a full-fan crossing under the corresponding exact cap values, while the original global estimate is too loose even for that question. The curvature-aware estimate explains the negative sign for each sampled launch. Values are numerical evidence, not interval enclosures of the continuum tube. On the finest grid, mixed-ray residual was under \(10^{-9}\), affine ledger defects were under \(2.3\times10^{-8}\), and mass-gradient residual was under \(3.7\times10^{-6}\). Constraint and mass residuals remain small but not monotonically decreasing, so no convergence order is claimed. The ratio and budgets are unchanged at displayed precision across resolutions and the wider domain.

![Center outgoing ray: the outward slope crosses while inward light continues converging. Angular term and maximum allowed at the measured norm remain below curvature.](cp241.png){width=96%}

**Next falsifier.** To challenge this result, increase the local norm-to-enclosed-mass ratio before optimizing stress phase. Use the Hamiltonian-constrained evolving geometry and nonnegative ordinary density over a real tube, not just a point. Test the full fan and sample clock before attempting a long evolution. This checkpoint gives no universal no-go, sustained expansion, or causal completion. Reproduce with the scripts and frozen source manifest in the ZIP.
