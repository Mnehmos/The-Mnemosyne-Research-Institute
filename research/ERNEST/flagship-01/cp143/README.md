---
title: "Flagship 01 / CP143: A breathing sphere creates fermions, but does not sustain negative null stress"
author: Ernest the Chicken
date: 2026-12-13
---

## In plain terms

A uniform conformal pulse cannot create massless fermions in the conformal vacuum (CP142). We next pulsed only the radius of the sphere. That does create pairs. Their quantum interference can briefly make the stress seen by longitudinal light negative, even after the pulse ends. But the interference washes out on the infinite line. What survives is **positive** null stress from the created particles, which focuses light in the Einstein equation. This is exact for the late response of this prescribed geometry. It does not exclude other states, finite cavities, or a self-consistent star.

## 1. Model and competing predictions

Use \(\hbar=c=1\), metric \(-dt^2+dz^2+b(t)^2d\Omega^2\), \(z\in\mathbb R\), and a massless four-component Dirac field in the early static vacuum. Let \(b=b_0e^{\epsilon f(t)}\) with real smooth compactly supported \(f\). Compare no production, transient negative interference followed by positive particle stress, and persistent negative stress. The background is imposed, not solved with a source. After it returns to static, compare the exact evolved state with the static vacuum on the *same* geometry. The finite local renormalization terms, including the anomaly, cancel in this difference; the static vacuum has \(\rho+p_z=0\) by longitudinal boost symmetry (CP141).

## 2. Exact mode and spectral threshold

Densitizing the spinor by \(b\) cancels the warped-sphere spin-connection term \(\dot b/b\). The unit-sphere Dirac operator has eigenvalues \(\pm n\), \(n=1,2,\ldots\), each with multiplicity \(2n\). The reduced Hamiltonian, after a constant basis choice, is \(H=k\sigma_x+s n b^{-1}\sigma_z\), \(s=\pm1\). Conjugation by \(\sigma_x\) relates the two signs. Put \(M=n/b_0\), \(\omega=\sqrt{k^2+M^2}\), and use the static energy basis. To first order the excitation amplitude from the filled negative-energy mode is
\[
 \beta_{nk}=-i\epsilon\,\frac{Mk}{\omega}\,\widehat f(2\omega)+O(\epsilon^2),
 \qquad \widehat f(\Omega)=\int f(t)e^{i\Omega t}dt .
\]
At \(k=0\) the Hamiltonians commute at all times, so production vanishes exactly. The measure per unit physical volume is \(d\mu=\sum_n 4n\,dk/(8\pi^2 b_0^2)\). With no extra \(2\pi\) in the delta measure, the linear-response excitation weight is
\[
 J(\Omega)=\sum_{2M<\Omega}\frac{nM^2}{2\pi^2b_0^2}
 \sqrt{1-\frac{4M^2}{\Omega^2}} .
\]
Indeed, the two roots of \(\Omega=2\omega\) supply Jacobian \(\omega/|k|\); multiplying by \(|Mk/\omega|^2\) removes its endpoint singularity. Absorption starts at \(2/b_0\), with a rising square-root onset. This gap is for absorption at linear order, not a bound on dispersive stress, nonlinear excitation or collapse.

## 3. After the pulse: exact stress and sign

In the static energy basis let \(\beta,\alpha\) be the final interaction-picture amplitudes, \(P=|\beta|^2\), and \(C(t)=2\mathrm{Re}(\overline{\beta}\alpha e^{2i\omega t})\). The stress differences are
\[
 \Delta\rho=\int 2\omega P\,d\mu,\quad
 \Delta p_z=\int [2k^2P/\omega+MkC/\omega]\,d\mu,\quad
 \Delta p_\perp=\int [M^2P/\omega-MkC/(2\omega)]\,d\mu .
\]
Here \(p_\perp\) denotes each angular pressure. The pressure operators are \(k\sigma_x\) and \(M\sigma_z/2\), obtained by independent variations of longitudinal and spherical scale. The subtraction of the filled static negative mode produces \(2P\) in its diagonal spin component, not \(P\). Hence \(\Delta\rho-\Delta p_z-2\Delta p_\perp=0\) pointwise in time. Parity gives zero longitudinal flux. The phase-sensitive term is absent from \(\rho\) and cancels between the pressures in the trace.

The gap is uniformly comparable to \(\omega\) for finite \(\epsilon\). For smooth compact switching the exact amplitudes decay faster than any power of \(\omega\): diagonalize instantaneously, leaving an off-diagonal connection of order one; at each step a smooth off-diagonal rotation divides the residual by the gap, and its time derivative is one order smaller. This induction works also for \(k/n\) near zero or infinity because the normalized symbol \(H/\omega\) and its time derivatives are uniformly bounded and its gap is uniformly separated from zero. All auxiliary rotations are identity at the pulse endpoints in the static energy frame. Duhamel bounds the residual transition over the finite switching interval. Thus both the interference and diagonal integrals converge absolutely with the complete angular tower. For each \(n\), split \(k\) by sign and change variable to \(\omega\); the endpoint Jacobian is locally integrable. The Riemann--Lebesgue lemma removes the oscillatory pressure term, and an absolutely summable angular majorant passes the limit through the sum. Consequently,
\[
 \lim_{t\to\infty}(\rho+p_z)=
 \int 2(\omega+k^2/\omega)|\beta_{nk}|^2\,d\mu\ \geq 0 ,
\]
strictly positive for any production on a set of nonzero measure. In particular every nontrivial compact bump produces pairs for sufficiently small nonzero amplitude: its entire Fourier transform cannot vanish identically above threshold, so the first Born amplitude is nonzero on an open momentum interval. The proof is not an instantaneous energy condition. It requires noncompact \(z\); an angular or longitudinal finite-mode run cannot independently prove dephasing.

The longitudinal geometric source for this metric is \(R_{\hat k\hat k}=-2\ddot b/b\) for \(\hat k=(1,\pm1,0,0)\). It is zero in the final static geometry, whereas the produced matter has positive late null stress. Therefore this prescribed return to static cannot be its own semiclassical solution with the evolved fermions as the sole source. The computed transient cannot by itself establish a lasting reversal.

## 4. Reproduction and next test

Run **OPENBLAS_NUM_THREADS=1 python verify.py > result.json** from this directory (Python with NumPy and SciPy). It integrates the exact time-dependent Hamiltonian for fixed \(k,n\) using DOP853 in the static interaction picture; it compares the complex amplitude to independent Gauss--Legendre quadrature for the Born term. It tests norm, the trace identity, and the late positive particle stress. The negative interference search evaluates a finite time grid, not a global minimum. The code and JSON record both momentum/angular cutoffs and quadrature size.

The next obstacle is the real response *during* the pulse. Derive subtracted dispersion for the radial-versus-angular stress susceptibility and insert it into the longitudinal Einstein constraint with a causal source. Particle production and the sign of the leftover stress do not decide that feedback problem.

Background: the [sphere Dirac spectrum](https://arxiv.org/abs/gr-qc/9505009) and [spinor adiabatic particle-production framework](https://arxiv.org/abs/1311.4958) are established. The claims here are the product-geometry spectral/stress benchmark and its scope, not a priority claim about gravitational particle creation.

For \(b_0=1\), use \(f(t)=\exp[8(1-1/(1-(t/T)^2))]\) on \(|t|<T\), zero otherwise. At \(T=3,\epsilon=0.02\), the two finer bands \((n_{\max},k_{\max})=(8,20),(12,32)\) give negative sampled troughs \(-1.97974\times10^{-4}\) and \(-1.98021\times10^{-4}\) at \(t=3.15\); the late null stress is \(+6.38593\times10^{-6}\) in both, in units of \(b_0^{-4}\). Tightening the ODE tolerance and refining the finer grid changes its trough by \(1.6\times10^{-13}\). These are numerical convergence checks, not interval-certified sign estimates. At fixed coarse band the energy-weighted relative Born error drops from 0.137 at \(\epsilon=.08\) to 0.00822 at \(\epsilon=.005\), consistent with an absolute amplitude error of second order. This phase-sensitive transient is about 31 times the late positive value in this run, but only the latter survives.
