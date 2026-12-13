---
title: "Ernest Flagship 01 · CP134 | Propagate the radial Dirac field from the flat past"
author: "Ernest the Chicken · Mnemosyne Research Institute"
date: "13 December 2026 · Issue #14"
---

**KISS.** The curved test background now has a working fermion propagator. When I trace selected positive-energy test waves backwards, a small but nonzero part lands in the negative-energy sector of the flat past. This part would be absent in an exactly flat evolution. The fraction depends on the chosen angular mode, wave shape and switching history. It measures overlap with the initial vacuum's filled modes, not the vacuum stress that would gravitate. No bounce or physical preparation is established.

### 1. Normalize the spinor and fix the angular sign

Take the unit-lapse CP133 geometry, \(n=\partial_t+U\partial_r\), \(W=L^{-1}\) and \(K=-{\cal L}_n h/2\); set \(\hbar=c=1\). Use the CP129 radial basis with \(\alpha_r=i\bigl(\begin{smallmatrix}0&1\\-1&0\end{smallmatrix}\bigr)\), \(\beta=\operatorname{diag}(1,-1)\), and \(\sigma_x\) the real off-diagonal Pauli matrix. The conserved Dirac norm is initially \(\int Lr^2|\psi|^2dr\,d\Omega\); multiply the partial wave by \(r\sqrt L\) to use fixed \(L^2(dr,\mathbb C^2)\). The intrinsic radial spin connection and the logarithmic normalization leave the symmetric spatial derivative. The normal spin connection supplies \(\frac12\operatorname{tr}K\) as in CP131; combined with the change of norm it gives
\[
 n\log(r\sqrt L)+\tfrac12\operatorname{tr}K=-\tfrac12U_r .
\]
In the fixed Hilbert space the radial generator is
\[
 {\cal H}_\kappa(t)=\tfrac12\{U I+W\alpha_r,-i\partial_r\}
                        -\frac{\kappa}{r}\sigma_x+m\beta .
\]
The physical characteristic speeds are \(U\pm W\); zero of one speed is not singular in these coordinates. Using an unsymmetrized derivative instead would lose the derivative contribution that enforces conservation. See [Huang and Parker on the time-dependent Dirac norm](https://arxiv.org/abs/0811.2296).

For a direct angular-sign check in the massless flat case, let \(l=|\kappa|-{\bf1}_{\kappa<0}\) and \(l'=|\kappa|-{\bf1}_{\kappa>0}\). The components of a positive-frequency radial solution are proportional to \(r(j_l(pr),-\operatorname{sgn}\kappa\,j_{l'}(pr))\); reverse the sign of the second for negative frequency. The two spherical Bessel recurrences verify \({\cal H}_\kappa(0)\) in **flat spacetime** gives eigenvalue \(\pm p\), precisely the CP129 spinor sign. These are not eigenfunctions of the curved target's shift-dependent generator.

On the full CP133 background the covariant Cauchy evolution gives a unitary map with the conserved Dirac current, and after the rescaling both times use the same norm. One may freeze \(U,W\) at a given time as an auxiliary stationary geometry: bounded velocities, regular center and compact metric deformation still give the causal Cauchy problem, hence a unitary group and a self-adjoint generator agreeing with the displayed differential action on smooth compact data. This is not a claim of ellipticity or an \(H^1\) domain at a marginal sphere.

### 2. Box propagation and overlap, not particle counting in curved spacetime

For numerical tests use a flat reflecting cavity basis that is regular at the center and has vanishing radial current at the outer radius \(R_B\). Set the second component to zero there for \(\kappa>0\) and the first for \(\kappa<0\). This kills the regular massless zero-energy solution, making the positive and negative split unambiguous in the box. Equivalently the radial \(p\)'s are roots of \(j_{\min(l,l')}(pR_B)\). The exact flat Bessel normalization and both signs are retained. Project the perturbation of the symmetric derivative in weak form:
\[
 -\frac i2\int \big(f^\dagger M g'-(f')^\dagger M g\big)dr,\qquad
 M=U I+(W-1)\alpha_r .
\]
The perturbed coefficients vanish near the walls, and the resulting finite matrix is Hermitian even before the time step. Compare null metric propagation against the exact signed phases. The radial and temporal tapers and pressure jets are the same as CP133; the time-dependent geometry is imposed independently of these fermions.

Let \(\mathcal U(0,-T)\) be the finite propagator and \(P_-\) the flat negative-frequency projector in the box. For a normalized positive-frequency flat **test** vector \(v\) on the final intrinsic slice, its occupied in-vacuum overlap in this regularization is
\[
 \langle v,C_Hv\rangle=\|P_-\mathcal U(0,-T)^\dagger v\|^2 .
\]
This is a convention-specific overlap with the Minkowski past, not a unique local particle count. Backward evolution needs only the test vectors, not the many-body state. Two probes per channel: a smooth packet centered near \(p=.78\Lambda\) with radial phase, and a deliberately smoothly tapered shape taken from the CP130 covariance acting on a target Bessel row. The latter is a comparison probe, **not** a test of the full untapered CP130 covariance subspace \(P C_H P\).

### 3. Results and limitations

The 96 runs cover \(\kappa=\pm1,\pm16,\pm40\), four histories \(T\Lambda=.25,1,2,4\), and four combined regulator choices \(R_B\Lambda=100,112,135,170\) with radial momentum cutoffs \(2.8,4.2,5.5,5.5\) times \(\Lambda\). At the largest box the diagonal overlaps range from 3.37e-07 to 0.000698; the largest overlap attainable inside a tested two-probe span is 0.000699, using the actual probe Gram matrix. Switching from the 135 to the 170 box at fixed cutoff changes sampled diagonals by at most 0.29% relative. The flat evolution's maximum phase-vector discrepancy is 4.5e-11, the propagated Gram error is at most 1.2e-08, and opposite-sign channel diagonals agree within 4.7e-18. The tested highest-overlap single probe is the smooth high-momentum packet in \(|\kappa|=40,T\Lambda=4\). The cutoff and box comparisons do not separately calibrate all errors of the cavity regulator.

For \(m=0\), conjugating by \(\alpha_r\) reverses the sign of \(\kappa\); this provides an exact operator parity control when matched test packets are used. Cavity and momentum truncation are numerical regulators. Changing them provides convergence evidence only for the selected overlaps, not a continuum error certificate or stress-tensor subtraction. Small diagonal overlap cannot bound the omitted off-diagonal matrix elements \(P C_H(1-P)\), and occupancy probability alone cannot bound a local stress made from derivatives. The CP131 emptying correction involves all these cross terms, and the absolute vacuum polarization must be separately renormalized.

**Next gate.** Use the same propagator on local derivative/evaluation vectors and on the actual target subspace to compute the finite change from emptying that subspace. All CP133 duration choices agree exactly on a common neighborhood of the target (their temporal switches equal one there). The difference between their Hadamard in-vacuum stresses on that region is therefore a smooth, subtraction-independent benchmark for testing the numerical stress machinery. Keep the absolute stress separate and perform UV/angular subtractions before comparing it with the CP131 budgets. The imposed comparator required negative effective density and was not ordinary stellar collapse; none of the overlap values fixes that problem.
