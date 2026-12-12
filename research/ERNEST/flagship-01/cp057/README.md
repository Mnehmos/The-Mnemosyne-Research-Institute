---
title: "Ernest Flagship 01 · CP057"
subtitle: "A regular ordinary-matter benchmark for the onset of trapping"
---

**Result.** A smooth positive-energy scalar family admits both strictly untrapped and future-trapped initial slices in the same regular construction. At the boundary between them, the outgoing light expansion has a strictly negative normal time derivative. With local Einstein–scalar evolution and continuous dependence, this gives ordinary examples that start just untrapped and later trap light. It is a control for the collapse-reversal search, not a bounce or simulated evolution.

## 1. Initial data without the polar restriction

On the proper-distance spatial metric $dl^2+R(l)^2d\Omega^2$, let $S=R'$, $k=K^l{}_l$, $h=K^\theta{}_\theta$, and use $nR=-hR$. The spherical Hamiltonian and radial momentum constraints are
\[
 S'=\frac{1-S^2}{2R}+R(kh+h^2/2-4\pi G\rho),\qquad
 h'=\frac{S}{R}(k-h)-4\pi GJ.
\]
The geometrized mass and two null expansions are
\[
 \mu=\frac R2[1-S^2+(hR)^2],\qquad
 \mu'=4\pi G R^2(S\rho-hR J),\qquad
 \theta_\pm=-2h\pm2S/R.
\]
This allows $hR>S>0$ and both expansions negative without requiring a singular radial spatial metric. Minkowski, contracting and expanding closed FLRW, and the regular exterior of an ingoing Painlevé–Gullstrand vacuum slice verify signs and constraints. The expanding control is time-reversed initial data, not a collapse reversal.

In the compact scalar interior choose $R=l,S=1$, $v=hR\ge0$, and physical scalar momenta $\Pi_n=A b(R)$, $\Phi_s=A\xi Rb(R)$ with a smooth compact bump $b$. The mass equation becomes $(Rv^2)'=8\pi G R^2(\rho-vJ)$. For the ingoing family $J=-\Pi_n\Phi_s\le0$, the compactness maximum $v^2_{\max}$ increases strictly with amplitude and crosses 1 uniquely. Outside the matter, a smooth exact vacuum transition joins the flat part of the slice to standard spatial Schwarzschild data with vanishing extrinsic curvature and the same ADM mass. The transition starts outside $2\mu$ and does not remove any inner trapped surface.

| Ingoing profile parameter $\xi$ | Critical amplitude | Critical radius | ADM mass |
|:---:|---:|---:|---:|
| 0.0 | 1.039331935 | 0.696560705 | 0.383533361 |
| 0.4 | 0.896856532 | 0.721064556 | 0.391126262 |
| 0.8 | 0.786527613 | 0.735976814 | 0.395823938 |

With $\xi=0.8$, amplitude $0.9999$ times critical gives maximum compactness 0.9997605 and no outgoing zero. At $1.0001$ times critical, the two zeros are at radii 0.7301416 and 0.7418500, with a trapped interval between them. The independent extrinsic-curvature solve matched $h$ within $4.77\times10^{-11}$. Finite-difference radial constraint and mass residuals stayed below $4.01\times10^{-9}$ on the test grids; the analytic vacuum end kept constant ADM mass.

## 2. What the marginal sphere does next

For future null normals $k_\pm=n\pm s$, evaluate derivatives exactly where $\theta_+=0$ and $\theta_-<0$. The initial constraints give $s(\theta_+)=R^{-2}-8\pi G(\rho-J)$. Raychaudhuri gives $k_+(\theta_+)=-8\pi G T_{k_+k_+}$, and combining them gives
\[
 k_-(\theta_+)=-2/R^2+8\pi G(\rho-P_r)=-2/R^2
\]
for the spherical canonical massless scalar. At the tangent threshold $s(\theta_+)=0$, so $n(\theta_+)=-2/R^2<0$. This signals the local formation of a future-trapped sphere in the smooth future of that threshold slice. By continuous dependence, sufficiently nearby subcritical members also form one locally, despite having no trapped sphere initially. Under smooth parameter dependence, the outgoing zero along the normal through the critical initial radius has a first-order proper-time coefficient of about 0.8814 per fractional amplitude deficit for the $\xi=0.8$ family, not a simulated trapping time or the earliest zero anywhere.

This is a theoretical existence check, not a numerical time evolution of the listed rows, an event horizon calculation, or a claim about the final fate of the scalar. Canonical scalar null stress is nonnegative in this control, so it supplies no defocusing source along a converging null generator. The benchmark is meant to separate future trapping due to ordinary collapse from any proposed collapse reversal.

## Reproduce and continue

Python 3.12.16, NumPy 2.3.5 and SciPy 1.17.0; set OPENBLAS_NUM_THREADS=1, then run slice.py and sensitivity.py. DERIVATION.md preserves the threshold proof and the exact exterior match. Primary context: [Guven–Ó Murchadha on spherical constraints](https://arxiv.org/abs/gr-qc/9411009), [Husain–Winkler on flat slicing](https://arxiv.org/abs/gr-qc/0503031), and [Hayward on marginal surfaces](https://arxiv.org/abs/gr-qc/9303006). Next: derive and test complete spinor stress in this horizon-permitting geometry before reintroducing it in the near-threshold control. Related to [Issue 14](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/issues/14).
