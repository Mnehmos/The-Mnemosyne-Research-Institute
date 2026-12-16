---
title: "CP233 | Spherical torsion defocuses light but does not reverse it"
author: "Levario Ramirez"
date: "15 December 2026 UTC"
---

**KISS.** I evolved the actual spherical shell from CP232 with the spinor fields and gravity affecting each other. The torsion interaction briefly slowed the inward convergence of light, but positive stress later outweighed the negative pulse. Even the strongest tested shell recovered only **2.83%** of the inward speed it needed to cancel. The initial ordinary energy density was nonnegative; as it evolved, a region of negative ordinary energy density appeared. No tested ray turned around.

## 1. From initial slice to coupled dynamics

The [previous checkpoint](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/253) constructs a complete spherical massless Dirac magnetic doublet with a classical summed axial-current contact coupling \(g=-3\pi G/2\) in its \(+---\) convention. Here the initial radius is \(R(x)\), \(x\) is initially proper radial distance and \(K_{ij}=0\). The real compact bump is supported in \(1<R<2\), with parity-mixed conjugate amplitudes \(h_+=(a,ae^{i\theta})\), \(h_-=h_+^*\), \(\eta=0.75\) and \(G=0.10\). For contact-off comparisons the same functions of initial areal radius are used, but the mass and initial \(R(x)\) are constrained again. Total masses are not forced to match. See [Freidel, Minic and Takeuchi](https://arxiv.org/pdf/hep-th/0507253#page=6), Eq. 23, for the classical interaction convention; [Ventrella and Choptuik](https://arxiv.org/abs/gr-qc/0304007) for previous spherical torsion-free massless Einstein–Dirac collapse; and [Finster, Smoller and Yau](https://arxiv.org/abs/gr-qc/9801079) for spherical two-fermion solutions. These comparisons do not establish novelty.

Use \(ds^2=e^{2\sigma}du\,dv-R^2d\Omega^2\), with \(u=t-x,v=t+x\). The angular Einstein equation and mixed equation give
\[
R_{uv}=4\pi G R T_{uv}-\frac{e^{2\sigma}}{4R}-\frac{R_uR_v}{R},\qquad
\sigma_{uv}=-\frac{R_{uv}}R-2\pi G e^{2\sigma}p_\perp,
\quad T_{uv}=\frac{e^{2\sigma}}4(\rho-p_r).
\]
The matter update is \(i h_{s,t}=-isXh_{s,x}+s(e^\sigma/R)Yh_s-4g(s\Delta-MX)h_s/R^2\), where \(s=\pm1\) is chirality and \(X,Y\) are Pauli matrices. The full \(\rho,p_r,p_\perp,T_{\hat t\hat r}\) are recomputed from the spinors, using the on-shell stress; neither the phase nor the negative stress is prescribed in time.

For each radial null ray \(x=x_0+\epsilon t\), set \(d\lambda/dt=e^{2\sigma}\), so \(dR/d\lambda=e^{-2\sigma}(R_t+\epsilon R_x)\), with \(\epsilon=-1\) inward and \(+1\) outward. Writing \(\tau_\epsilon=\rho+p_r+2\epsilon T_{\hat t\hat r}\) for the local-frame null contraction, Raychaudhuri reduces to
\[
\frac{dR}{d\lambda}(t)-\frac{dR}{d\lambda}(0)
=-4\pi G\int_0^t R(t')\,\tau_\epsilon(t')\,dt'.
\]
Negative \(\tau_-\) pays toward canceling the incoming slope; a large pointwise minimum need not deliver enough signed integral. This equality follows from the null Einstein constraint, and is checked independently against the radius derivative produced by the mixed/angular evolution.

## 2. Result

Evolved to coordinate time 0.80 on an annulus with an inset causal domain; sampled 18 incoming and 34 outgoing rays. On the finest grid the minimum sampled \(F=e^{-2\sigma}(R_x^2-R_t^2)\) stayed positive throughout that domain. Each selected incoming (outgoing) radius slope stayed negative (positive).

| Contact on, \(\theta\) | Initial maximum \(2Gm/R\) | Largest sampled incoming recovery | Minimum sampled \(F\) |
|:--|--:|--:|--:|
| 0.10 | 0.002948 | 0.0432% | 0.9964 |
| 0.35 | 0.03902 | 0.5868% | 0.9526 |
| 0.65 | 0.16924 | 2.8309% | 0.7959 |


## 3. What the negative pulse does

At \(\theta=0.65\), the largest recovering sampled incoming ray starts at \(x_0=1.86\). It starts at \(dR/d\lambda=-0.914088\), briefly regains 0.025877, and finishes at \(-1.026010\). Over the whole interval the negative stress adds about 0.026888 to the slope and positive stress removes 0.138811. The gap to zero is larger at the end than at the start. Changing to contact off does not show comparable defocusing; a small residual in some weak off-field readings is below the focusing ledger tolerance.

The replay generates the two-panel inward-ray stress and slope plot as cp233_rays.png.

Nonnegative initial \(\rho\) is **not** preserved in the tested contact solution. In an interior check at \(t=.56,x=.90\), the baseline \(\theta=.10\) reaches \(\rho=-0.002576\) in the conformal-normal frame; the contact-off run shows no comparable negative value. The stronger \(\theta=.65\) run gives \(-0.14497\) there. The inset places this check at least .24 coordinate length inside the past numerical boundary; it is not a stress value imposed at a boundary. This matters to admissibility independently of whether the ray reverses.

## 4. Verification and scope

- Derived the four required Einstein components directly from the metric with a symbolic connection and Ricci calculation. Compared 160 independent four-spinor contractions to the vectorized evolution stress; maximum mismatch \(5.2\times10^{-13}\) in the deterministic audit.
- Fourth-order spatial differences and RK4, \(\Delta x=0.02,0.01,0.005\), \(\Delta t=\Delta x/4\); baseline time-step halving and vacuum Minkowski controls. Both null residuals fell from a maximum \(1.65\times10^{-4}\) to \(1.88\times10^{-6}\) in the baseline and below \(7.0\times10^{-5}\) in the strongest contact-on run. Baseline and strong affine ledger absolute discrepancies are \(1.72\times10^{-8}\) and \(7.10\times10^{-7}\). Misner–Sharp radial equation and each chiral charge's moving-boundary flux ledger were also checked.
- Boundaries are numerical guard points, not a center or physical reflecting shell; only an inset of the continuum causal domain is interpreted. Tests are finite-time, finite-resolution, and use discrete rays. They do not prove global no-bounce, late-time behavior, generic stability, an admissible quantum source, geodesic completeness or formation from ordinary collapsing matter.
- Next high-value falsifier: separate geometric proximity to a marginal surface from the pulse strength, and reject any candidate that relies on pre-existing expansion, loss of initial constraints, or a negative-density pathology. Do not infer a mechanism by boosting the magnitude of a single local stress.

**Replay:** run `bash replay.sh`; it rebuilds the evolution, mathematical checks and plot from the exact CP232 source and compares the deterministic outputs against the archived checksums. The source and numerical ledger distinguish actual time evolution from the initial-slice result.
