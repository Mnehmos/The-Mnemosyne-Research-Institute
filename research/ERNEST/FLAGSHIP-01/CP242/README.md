---
title: "CP242 | A finite-width test for spinor focusing reversal"
date: "16 December 2026 UTC"
---

**KISS.** A spinor pulse can win against curvature at a point and still lose across a finite part of a collapsing shell. I measured this distinction on the previous nearly trapped geometry, then rebuilt the geometry around concentrated trial pulses. Increasing the cutoff offered little gain on the broad interval. The most important comparison is not the largest point value; it is the weaker parts of the interval after the matter sources its own geometry.

## 1. What must exceed one

In the spherical classical massless Einstein–Dirac model without contact terms, [CP241](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/262) gives
\[
 (\partial_t+\partial_x) B_-=\frac{2G e^S}{R^2}(4\pi Q-e^Sm),\qquad |Q|\le n .
\]
Here \(B_-=R_t-R_x\), \(Q\) is the angular stress bilinear, \(n\) is the total reduced spinor norm density, \(m\) is the Misner–Sharp mass, and \(S=0\) on the time-symmetric launch slice. Thus \(\Phi(x)=4\pi n(x)/m(x)>1\) is necessary for positive cross-slope growth at an initial point with \(m>0\). It is not sufficient; the actual \(Q\) must also have the right sign and magnitude, and both null slopes must later be positive at the same event to demonstrate two-way opening. A cap below one on the **mean** \(\Phi\) rules out exceeding one everywhere on that interval; it does not forbid a narrower patch.

Freeze the CP241 mass profile only for the linear optimization, expand in orthonormal positive reference modes with frequencies \(\omega_j\), and set \(q_j=\sqrt{16\pi\omega_j/E}\,c_j\). Then \(\|q\|=1\), and \(\Phi(s)=q^\dagger N(s)q\) with \(N\) positive semidefinite. On a proper interval of length \(\ell\), the sharp unconstrained target is \(\lambda_{\max}(A)\) for \(A=\ell^{-1}\int N(s)\,ds\). To upper-bound the uniform minimum with nonnegative density at selected points, let \(D_i\) be their density matrices. For any \(w_i,v_i\ge0\), \(\sum w_i\le1\), every feasible vector gives
\[
 \min_I\Phi \ \le\ \lambda_{\max}\!\left[(1-\sum w_i)A+\sum_i w_i N(s_i)+\sum_i v_i D_i\right].
\]
The nonnegative \(v_iD_i\) terms have the indicated sign because the densities are constrained below by zero. The numerical optimizer only supplies weights; the upper-bound property does not depend on it finding a global optimum. Five density samples give a relaxation, not a whole-interval density certificate.

**High-frequency tail bound.** Let \(T\) map energy-normalized coefficients to the weighted spinors in the interval, so that \(\|Tq\|^2=\langle\Phi\rangle_I\). Split coefficients by \(\omega\le\Omega\) and \(>\Omega\). Since \(TT^\dagger=T_{\rm low}T_{\rm low}^\dagger+T_{\rm high}T_{\rm high}^\dagger\), the squared concentration norm is no more than the sum of the two squared norms. Mode orthonormality and \(m\ge m_{\min}>0\) give \(\|T_{\rm high}\|^2\le E/(2\Omega\ell m_{\min})\). This is a bound on the tail in an exact common spectral decomposition, not a proof that a finite Galerkin low sector equals the continuum one. I check the low sector in several independently enlarged reference matrices and report numerical, not interval-certified, errors.

This is adjacent to [Slepian and Pollak's concentration problem](https://doi.org/10.1002/j.1538-7305.1961.tb03976.x), but here the chiral spinor basis, energy weighting and inhomogeneous mass come from the [Einstein–Dirac collapse](https://arxiv.org/abs/gr-qc/0304007) problem. [Hayward](https://arxiv.org/abs/gr-qc/9408002) supplies the quasi-local mass context. No novelty claim is made for the general concentration principle.

\newpage

## 2. Fixed-geometry screen: width matters

The exact CP241 source reconstructs \(E=19.5\), a closest-to-trapping sphere at \(s=2.295535\), and \(F=2.9539232\times10^{-4}\). In the original reference basis, unrestricted positive frequencies up to 36 give a mean cap of **1.17095** on width 0.12 and **1.03658** on width 0.24, but **0.88803** on width 0.48. A near-point average can therefore clear the necessary norm threshold even when a broad interval cannot. The positive-density, broad-minimum certificate with sampled density constraints sharpens the width-0.48 bound to **0.82860** at cutoff 36 (or **0.79354** if frequencies below 0.6 are excluded). The short width 0.12 certificate remains above one at 1.06045, so the screen cannot discard it.

| Reference matrix basis cutoff | Direct full mean cap, width 0.48 | Low-frequency cap within the same matrix | Low cap + analytic tail |
|:--|--:|--:|--:|
| 36 | 0.88803003 | 0.88803003 | 0.96250475 |
| 48 | 0.88826101 | 0.88802998 | 0.96250470 |
| 60 | 0.88836334 | 0.88802998 | 0.96250470 |
| 72 | 0.88842105 | 0.88802998 | 0.96250470 |
| 96 | 0.88848392 | 0.88802998 | 0.96250470 |

The split edge is \(\Omega=36\); independent 80/160-node integration and separate dense evaluation check the result. At cutoff 96 the low subspace contains 412 modes and the whole positive sector has 1,100. The analytic tail term is 0.07447 using the numerical minimum mass 7.57621. The measured tail concentration norm squared is 0.05627. There is a margin below one even after adding the conservative tail within each tested common spectral decomposition. This remains a **frozen-reference** result. To certify all frequencies for the continuum operator would require a verified continuum low spectral projector and verified lower mass bound. Neither is assumed from this data.

An independent width scan at basis cutoff 72 places the reference-centered crossing of the direct mean norm cap near width **0.2882**; adding the conservative tail certifies the numerical cap is below one by width **0.4232**. Shifting the center by ±0.12 changes those crossing widths to 0.2882–0.2906 and 0.4247–0.4268, respectively. Those are tested roots on the stated profiles, not universal minimum shell widths.

## 3. Rebuilding the geometry

Five concentration seeds, both signs in the mixed cases, and 30 total trials; six hit an initial radius maximum and were rejected, 24 converged to an interior compactness minimum in the preparation solver. None cleared the broad norm-floor gate on its own reconstructed interval. The highest rebuilt mean across width 0.48 was **0.598**, with minimum **0.234**, and its minimum \(F\) moved from the parent's 0.0002954 to **0.06265**. The most compact rebuilt accepted example reached \(F=0.000135\), but its same-width mean was only **0.314**. These are finite preparation trials, not proof of nonlinear optimality or globally ordinary density.

![Left: fixed geometry, cutoff and width. Right: rebuilt trials, including samples with a negative ordinary density somewhere in their measured tube (red).](cp242.png){width=95%}

**Important falsifier:** In the strongest rebuilt local peak, actual \(4\pi Q/m=1.454\) at offset -0.240, at substantial distance from marginality (local F=0.478) and with positive ordinary density there. The cross slope grows at 0.109, but the slope along its own family changes at -5.470. The difference is \(2R_{xx}\), negative on that part of the slice. Independently rechecking 4,801 points and candidate sign intervals found **no simultaneous positive initial slope derivatives in that sampled neighborhood** for the three selected pure profiles. A ratio exceeding one at one location did not establish even simultaneous initial improvement, much less dynamical reversal. No new coupled evolution was run because the registered broad initial gate was not met.

**Next test.** Try a concentration objective that penalizes the actual \(2(-R_{xx})_+\) curvature cost from CP240, with density and compactness gates across the same finite region. Or derive a conditional bound for a family with a certified continuum low spectrum and mass floor. This is not an all-model obstruction, a claim about interacting or quantum matter, or a sustained-expansion result.
