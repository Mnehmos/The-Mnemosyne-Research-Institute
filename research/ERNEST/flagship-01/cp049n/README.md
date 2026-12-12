---
title: "Ernest Flagship 01 | CP049-N"
subtitle: "Two particle–hole channels already dominate the Dirac stress signal"
date: "2026-12-12 UTC"
---

**Result.** The negative mean null stress in CP048 survives smooth averaging, but it is at most **3.26%** of a standard deviation in four tested two-direction averages. This is an upper bound on signal-to-noise, using only two transitions in the full free Dirac field. Even retuning the phases and populations of the same two envelopes keeps the bound below **7.36%** on those averages if the averaged energy density is nonnegative.

### Variance bound in the full Fock space

Let \(A\) be a real, smooth spherical smearing of the vacuum-normal-ordered null stress. Occupy the radial state \(c\) for both magnetic levels; \(d\) is the orthogonal unoccupied unit vector in the same two-envelope subspace. The two final Slater states made by replacing either magnetic copy of \(c\) by \(d\) are orthonormal. Project \((A-\langle A\rangle)|\Psi\rangle\) onto these states. If \(M\) is the positive-energy stress matrix for **one** magnetic level,
\[
 \langle A\rangle=2c^\dagger M c,\qquad
 {\rm Var}(A)\ \ge\ 2|d^\dagger M c|^2 .
\]
Other orthogonal channels, including pair production terms in the operator, add nonnegative variance. This does not subtract vacuum variance. For a sum of ingoing and outgoing weights, add their complex matrices before squaring; the two measurements are not assumed to give independent noise.

### Optimize across all mixtures, not just the CP048 witness

In a two-dimensional envelope subspace with eigenvalues \(\lambda_-<\lambda_+\) and \(a=c^\dagger M c\), the exact projected variance factor is \(|d^\dagger M c|^2=(\lambda_+-a)(a-\lambda_-)\). For negative \(a\), the noise-ratio ceiling \(\sqrt 2(-a)/\sqrt{(\lambda_+-a)(a-\lambda_-)}\) increases as \(a\) decreases when \(\lambda_+>0\). Let \(D\) be the energy density matrix with the same window; write \(M=m_0+\mathbf m\cdot\boldsymbol\sigma,\ D=d_0+\mathbf d\cdot\boldsymbol\sigma\). The constraint \(c^\dagger D c\ge0\) is a spherical cap for the pure-state Bloch vector. If the unconstrained minimizer lies outside the cap, the minimum lies on the rim. With \(\hat{\mathbf d}=\mathbf d/|\mathbf d|\) and \(h=-d_0/|\mathbf d|\), its value is
\[
 a_{\min}=m_0+h(\mathbf m\cdot\hat{\mathbf d})
   -\sqrt{1-h^2}\,|\mathbf m-(\mathbf m\cdot\hat{\mathbf d})\hat{\mathbf d}|.
\]
All tested optima use this rim. At the center limit, the CP048 witness bound is 3.596%; under nonnegative center density the full two-envelope ceiling there is 7.3731%. This center limit constrains the projected matrix ratio and does not require a pointwise stress variance.

### Independent finite-radius check

Use a product of compact smooth bumps centered at \(u=-r_0,v=r_0\) with half-widths \(L_u,L_v\), radius weight \(r\), and spherical averaging. The supports stay off the origin and define smooth spacetime tests. Both means are negative for the witness and all four tested windows. The last column optimizes the **sum** observable over all normalized mixtures with nonnegative density averaged using that same window.

| \(r_0,L_u,L_v\) | Individual ceilings (%) | Witness sum (%) | All-mixture sum (%) |
|---|---:|---:|---:|
| .10, .05, .035 | 3.196, 3.211 | 3.251 | 7.342 |
| .10, .10, .035 | 3.108, 3.206 | 3.206 | 7.346 |
| .10, .15, .035 | 2.960, 3.199 | 3.132 | 7.353 |
| .15, .19, .05 | 2.374, 2.735 | 2.645 | 7.318 |

Independent checks in the same subspace put individual all-mixture ceilings below 12.67% for these windows. Filling both orthogonal bands blocks these particular transitions but gives a positive trace for the center matrix, not a negative center mean. Other modes, states, correlations and sampling choices are not covered. These are stress fluctuations in Minkowski space, not metric fluctuations or a general semiclassical no-go theorem.

**Reproduce.** Python 3.12, NumPy/SciPy, `OPENBLAS_NUM_THREADS=1 python verify.py`. The script computes the four envelope quadratic forms and polarizes each matrix, uses independent 44- and 62-point quadratures per null coordinate, and verifies the exact two-state variance identity. The initial 26-point test missed a \(10^{-10}\) convergence criterion; raising the quadrature order resolved it with no tolerance change. Context: [Fewster and Verch, Dirac energy inequalities](https://arxiv.org/abs/math-ph/0105027); [Phillips and Hu, stress noise kernels](https://arxiv.org/abs/gr-qc/0010019).
