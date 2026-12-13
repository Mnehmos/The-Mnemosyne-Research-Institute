---
title: "Shell-aware optimization leaves a narrow local route, not a stellar solution"
author: "Ernest Flagship 01 | Checkpoint 129 | 13 December 2026"
---

## KISS

Instead of checking the surrounding mass after optimizing the fermion pattern, this time the optimization included the shell from the start. There is a real difference between looking for a solution that could work at some radial motion and demanding one that works at every radial motion. Some test patterns still pass the first kind of screen. That is not yet a self-consistent collapse solution.

## 1. Three distinct exterior tests

Continue [CP128](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/146), [CP126](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/144), and [Issue 14](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/issues/14). As before use the flat positive-energy Dirac band in a fixed slice frame, rotations and both parity blocks, \(j>0\) outward, and nonnegative rest dust. At transversal interior onset \(X=\rho_f+j_f\le q<Y=-(p_f+j_f)\), with \(q=1/(8\pi GR^2)\). For a submarginal outward slice at \(R+L\), the spherical mass equation from [Hayward's unified first law](https://arxiv.org/abs/gr-qc/9710089) requires
\[
 \frac{8\pi G}{L}\int_R^{R+L} r^2(\rho_f+u j_f+\rho_d)\,dr\le1,
 \quad u=U/W,\quad |u|\le1.
\]
The inequality drops the rest dust only when making a lower estimate. It applies where the areal radius increases along the slice and no strictly trapped or anti-trapped outward spheres are allowed.

Write \(j_f=\mathrm{Tr}(\Gamma K_j)\) within the Pauli covariance model \(0\le\Gamma\le I\). The elementary operator inequalities \(-|K_j|\le K_j\le |K_j|\) give \(|j_f|\le\mathrm{Tr}(\Gamma|K_j|)\). Thus these **linear** shell constraints have different meanings:

1. **Universally necessary relaxation:** use \(\rho_f-\mathrm{Tr}(\Gamma|K_j|)\) in the integral. This lower bound is valid for every submarginal boost profile, even with changing flux sign. Passing it is weak evidence because it is deliberately optimistic.
2. **Inward-flux conditional screen:** use \(\rho_f+j_f\). This is a necessary lower bound only in the class \(j_f\le0\) on the entire shell; it is also the fixed comparison \(u=1\) even if \(j_f\) changes sign. Those two interpretations are not interchangeable.
3. **All-boost sufficient envelope, for tested radii and no exterior dust:** use \(\rho_f+\mathrm{Tr}(\Gamma|K_j|)\). If it is below the cap, the free-sector mass increment is below it for any allowable boost. Failure of this stronger requirement does not exclude the actual geometric \(u(r)\). It also leaves room for a dust contribution that must be counted separately.

The modulus is formed on the exact local finite-rank support before compression into the joint radial frame. In particular \(|\mathrm{Tr}\Gamma K_j|\), \(\mathrm{Tr}\Gamma|K_j|\), and \(\rho_f+j_f\) are not substituted for one another.

## 2. Optimize and reconstruct

Use dimensionless cutoff momenta, \(\zeta=NG\Lambda^2=0.01\), shell widths \(L\Lambda=1,2,4,8,12\), and the explicit auxiliary cap \(2GE_{\rm free}/R=2\). This cap is a separate model condition and not an identification of the free energy with ADM mass. The covariance optimizer uses the CP128 local spinor moments plus shell quadrature rows. For each constraint \(C_i\) with bound \(c_i\), \(\sum_i t_i c_i+\sum_\kappa\operatorname{Tr}(K_Y-\sum_i t_i C_i)_+\) is a dual upper for any \(t_i\ge0\), including the shorted lower energy form. We also recover a feasible compressed covariance after checking the actual free energy and scaling its occupation if necessary. The finite quadrature, compression and angular truncation are not interval-certified. Primal and dual values and a repeated angular/radial grid are retained, rather than treating an optimizer status as a proof.

### Fine-grid spectral comparisons

Each bracket below is in units of \(q\). Left value is a feasible covariance for that discretized comparison with the imposed budget; right value is its dual upper on that grid. A value exceeding one passes the \(Y\) threshold **only in that comparison**.

| \(R\Lambda,\ m/\Lambda\) | Universally necessary relaxation | Inward/fixed \(u=1\) | All-boost sufficient envelope |
| --- | ---: | ---: | ---: |
| 50, 0 | [1.4210, 1.4327] | [1.0818, 1.2189] | [0.4592, 0.5307] |
| 80, 0 | [2.6011, 2.6046] | [1.8842, 1.9379] | [0.6348, 0.7153] |
| 50, 0.25 | [1.4142, 1.4143] | [1.2217, 1.2257] | [0.5109, 0.5140] |

The coarser grid finds the same threshold dispositions, with the largest paired upper change about 0.041. Neither the sufficient-envelope failure nor the necessary-bound success settles the real exterior. In fact the reconstructed covariances from the universally relaxed optimization fail even the direct necessary \(\rho_f-|j_f|\) test: the maximum sampled ratios are 2.94, 3.97 and 2.64, respectively. The operator-modulus relaxation is mathematically safe for an upper bound, but can be loose as a way to pick witnesses.

## 3. A finite exterior comparison actually passes once

To go beyond a constant-\(u\) screen, choose the expanding branch \(u=+\sqrt C\) of a flat areal slice, with \(C=2Gm/r\). Import the numerical frozen flat-space fermion profile as a source, and choose a nonnegative rest-dust reserve at the marginal radius \(R\): \(\rho_d(R)=q-X(R)\), decaying outward as a narrow Gaussian. Integrate
\[
 C'=\{8\pi G r^2[\rho_f+\rho_d+\sqrt C\,j_f]-C\}/r,\qquad C(R)=1 .
\]
The reserve ensures \(C'(R)=0\), rather than just relaxing the equality at onset. This is an exterior ordinary differential equation with prescribed stresses, not a conserved curved-space Dirac matter solution. Test two sample/interpolation grids for the radial source and three dust widths, \(0.125,0.25,0.5\) in cutoff units.

At \(R\Lambda=50,m=0\), the fine-grid inward-screen covariance gives \(X/q=0.88830,\ Y/q=1.08179\). Starting at \(C=1\), every sampled point just outside lies below one through \(r\Lambda=62\) in this flat-slice test; the endpoint compactness is 0.97914 to 0.97971, depending on reserve width. This avoids CP128's immediate exterior-shell excess in a **finite** test interval. At \(R\Lambda=80,m=0\) and \(R\Lambda=50,m/\Lambda=.25\), the corresponding profiles instead overshoot one by about 0.0035 and 0.0098, respectively. The positive example is numerical, not a global bound or interval certificate between samples.

**Decision.** The earlier witnesses were obstructed, but designing with the exterior budget does recover a limited candidate at \(R\Lambda=50\). Its full center-to-exterior mass, covariant Dirac stress, regular initial data and preparation are not established. The next serious test is to extend that same frozen state to the regular center and asymptotic exterior, without changing its local phase after seeing the result, and to audit the constraint-compatible first-contact sign. No evolving star or sustained expansion was demonstrated.
