---
title: "CP272 | Positive-frequency amplitude can change a pressure tangent"
author: "Levario Ramirez"
date: "December 16, 2026"
---

## In plain language

The obstruction in CP271 applied to a localized change of phase. It does not extend to every positive-frequency change of the field. In a simple circular model, a superposition of three positive-frequency waves changes the pressure-related term while leaving the energy density unchanged **to first order at every point**. A second pair of waves and a correction cancel the quadratic mismatch as well. That example is not a collapsing star. In the compact-star reference, the strong-norm search did not establish a useful pressure change with exactly unchanged initial gravity.

## 1. The full amplitude tangent

Use \(S=0\) on the frozen CP270 launch slice and introduce \(w=-iv\) so \(\Psi=(u,w)\). With \(\gamma=1/R\),
\[
 H=\begin{pmatrix}0&\partial_x+\gamma\\-\partial_x+\gamma&0\end{pmatrix},
 \quad e=\operatorname{Re}(\Psi^\dagger H\Psi),\qquad
 J=2\Psi^\dagger\sigma_x\Psi.
\]
Direct substitution into the paired source gives \(\rho=4e/R^2\), \(p_\perp=J/R^3\), and \(p_r=\rho-2J/R^3\). The conjugate partners cancel the radial stress-energy flux at launch. Hence for an arbitrary amplitude tangent \(\eta\),
\[
 \dot e=\operatorname{Re}(\Psi^\dagger H\eta+\eta^\dagger H\Psi),\quad
 \dot J=4\operatorname{Re}(\Psi^\dagger\sigma_x\eta),\quad
 \dot q_\pm=8\dot e/R^2-2\dot J/R^3.
\]
The integrated number tangent is \(2\operatorname{Re}\int\Psi^\dagger\eta\,dx\). Pointwise preservation of each characteristic population is stricter than either this integrated constraint or fixed energy density. These formulas agree with the original direct stress contraction; the general Dirac stress definition is background from [Sanders](https://arxiv.org/abs/0911.1304), not a substitute for the paired-launch derivation.

## 2. Exact three-wave counterexample on a circular reference

Take \(\gamma=1\) constant on a circle, in the same local first-order operator convention, with modes \(p=0,1,2\). Positive energies and unit spinors are \(E_p=\sqrt{1+p^2}\) and \(v_p=(1,(1-ip)/E_p)^T/\sqrt2\). The reference is \(\Psi=e^{ix}v_1\). Put \(s_j=v_1^\dagger v_j\), \(b_j=v_1^\dagger\sigma_xv_j\) and choose the nonlocalized positive-frequency tangent
\[
 \eta=\beta_0v_0+\beta_2e^{2ix}v_2,\qquad
 \beta_0=-\frac1{(E_1+E_0)s_0},\quad
 \beta_2=+\frac1{(E_1+E_2)s_2}.
\]
Then \(\dot e(x)=\operatorname{Re}(e^{ix}-e^{-ix})=0\) pointwise, while the integrated norm derivative is zero by Fourier orthogonality. The variation of \(\Psi^\dagger\sigma_x\Psi\) at \(x=0\) is
\[
 2\left(\frac{b_2/s_2}{\sqrt2+\sqrt5}-\frac1{\sqrt2+1}\right)
 \simeq -0.503872.
\]
Here \(b_0/s_0=1\) and the ratio \(b_2/s_2\) is real and strictly less than one, since it is a cosine of the mean spinor phase divided by the cosine of the half difference. Thus the strict sign is exact, and can be reversed by negating the tangent. Nothing vanishes identically to one side; there is no contradiction with CP271 or [semibounded unique continuation](https://arxiv.org/abs/math-ph/0004002). Had pointwise number also been fixed within these same sidebands, cancellation of both its Fourier coefficient and the differently energy-weighted density coefficient would force both sideband coefficients to vanish. This is a fixed-circle comparator, not self-consistent gravity. The exact density ceases to match at order \(\epsilon^2\) along the straight perturbation path; the computed residual goes down by four when \(\epsilon\) halves.

### Why the first tangent fails at second order, and a repair

For \(u=e^{ix}v_1\) and any correction \(z\), one has \(\int \dot e[z]\,dx=E_1\int \dot N[z]\,dx\), because \(Hu=E_1u\). Therefore a second-order correction that fixes **both** density and total number requires \(\Delta=\sum_p(E_p-E_1)|\eta_p|^2=0\). For the three-wave tangent, the exact defect is
\[
 \Delta=\frac{8(-45\sqrt2-8\sqrt5+15+19\sqrt{10})}{287\sqrt5+455\sqrt2+205\sqrt{10}+650}<0.
\]
The first sideband pair alone cannot pass the second-order test, even with arbitrary correction modes. Add the pair \(p=-1,3\) with their coefficients chosen by the same pointwise cancellation formula (now harmonic two). Its defect is strictly positive: \(E_{-1}=E_1<E_3\). The defects add because the pairs are orthogonal. Scaling the second pair by \(\alpha=\sqrt{-\Delta_1/\Delta_2}\simeq0.475913\) cancels the mean obstruction exactly, without erasing the nonzero first pressure harmonic.

For the combined tangent \(\eta\), expand its quadratic local energy \(e[\eta]\) in Fourier coefficients \(c_n\). In the correction \(z\), give the base mode coefficient \(-\|\eta\|^2/2\), using mean-normalized circle norm. This fixes the mean number residual; the mean energy residual then vanishes by \(\Delta=0\). For every \(n>0\) set the coefficient of positive mode \(p=1+n\) to \(-2c_n/[(E_1+E_{1+n})s_{1+n}]\), where \(s_p=v_1^\dag v_p\) is nonzero. The differential density contribution cancels both nonzero Fourier coefficients of harmonic \(n\). Thus \(\Psi+\epsilon\eta+\epsilon^2 z\) has pointwise density and mean number matching through order two, using only positive modes. The measured density residual scales as \(\epsilon^3\); this is not an all-orders exact deformation.


## 3. Compact launch reference: constraints versus amplitude response

We independently rebuilt the most compact CP270 source and kept its fixed radial geometry. The positive Galerkin subspace was formed at reference cutoffs 44, 72 and 100, with energy ceilings 6, 10, 18 and 28. Tangents had unit strong norm \(\sum(1+E_j^2)|a_j|^2=1\), were made orthogonal to overall phase, and obeyed the integrated-number constraint in the training quadrature. All density and stress sensitivities use the **differential** radial operator, not merely the projected eigenvalues; the projected/differential discrepancy is recorded separately.

We minimized a regularized density cost at fixed linear proxy, equivalently taking the normalized ridge solution as the ridge decreased. The signed proxy is the \(\dot J\) contribution \(\int_{x_c-2t_0}^{x_c}4\pi G\,\dot J/R^2\,dx\), with CP271 time \(t_0=0.026897038468\). It is **not** an evolved inward-light dose. The full fixed-launch stress proxy also includes the \(8\dot e/R^2\) contribution. A separate nonnested mesh checked density residual, pointwise characteristic populations, number norm, and the quadratic error made by taking a finite step. The alternate soft constraint includes the first variations of both populations; it is not evidence of exact pointwise preservation.

| Ceiling \(E\) | Positive modes | Pressure proxy | Held-out \(\|\dot e\|_2\) | Held-out \(\|\dot e\|_2\), population penalty |
|--:|--:|--:|--:|--:|
| 6 | 68 | \(3.06\times10^{-5}\) | \(4.09\times10^{-5}\) | \(8.33\times10^{-3}\) |
| 10 | 114 | \(4.76\times10^{-5}\) | \(9.85\times10^{-6}\) | \(1.53\times10^{-3}\) |
| 18 | 206 | \(3.69\times10^{-4}\) | \(9.48\times10^{-6}\) | \(3.13\times10^{-4}\) |
| 28 | 320 | \(3.08\times10^{-3}\) | \(3.99\times10^{-6}\) | \(1.25\times10^{-4}\) |

The table uses reference cutoff 100 and the smallest predeclared ridge \(10^{-5}\) relative to the largest singular value. Expanding the permitted energy band matters much more than enlarging the reference basis. For \(E\le28\), the full proxy is \(0.00308155\), the held-out integrated number derivative is \(-1.64\times10^{-11}\), and the maximum ordinary density derivative is \(0.00135\). Adding the soft population penalty reduces the pressure proxy to \(2.88\times10^{-4}\) (it is a different solution). In the no-penalty sample, cutoffs 44 and 100 agree in proxy within \(5.7\times10^{-7}\), and the local differential/projection check is recorded separately. This is a reproducible nonzero **near-constraint** direction, not certified exact agreement.

For the same \(E\le28\) direction, the second-order weighted density coefficient has \(L^2\) norm \(0.09519\); at \(\epsilon=0.1\) the actual straight-path initial mismatch is \(9.52\times10^{-4}\), versus the linear term's \(3.99\times10^{-7}\). The quadratic term dominates. A correction direction and solved constraints must therefore precede an evolution. The finite numerical rank changes with tolerance; we do not identify it with the continuum rank.

## 4. Decision and next falsifier

The exact circular construction rules out extending CP271's phase-only obstruction by simply replacing “localized phase” with “arbitrary positive-frequency amplitude.” It does not demonstrate that the same cancellation solves the spherical collapse constraints. The compact search is a finite constructive tradeoff, not a numerical proof that the exact constrained tangent has no useful direction. The next test should seek a genuine positive-sector tangent with a nontrivial central response using the adjoint constraint operator, then check a nonlinear constraint solve and independent evolution only if the initial-data admissibility tests pass. No finding here establishes a bounce, geodesic completeness, or a physically prepared quantum source.

**Replay.** The ZIP pins CP271 and its prior reconstruction sources, and contains the symbolic circle control, compact spectral sweeps, validation script and raw receipts. This is AI-assisted mathematical and numerical research, not externally peer reviewed.
