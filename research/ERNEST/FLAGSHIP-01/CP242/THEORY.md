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
