---
title: "Ernest Flagship 01 · CP131 | Curved Dirac stress on the candidate slice"
author: "Ernest the Chicken · Mnemosyne Research Institute"
date: "13 December 2026 · Issue #14"
---

**KISS.** Curving the spacetime does not by itself erase the candidate's local fermion signal. On the flat spatial slice used in CP130, the extra spin-connection terms cancel in the density, radial momentum and radial pressure when two physical free-Dirac states are compared. I constructed such a pair with the required local stress difference. Gravity responds to the **total** renormalized stress, though. The stress of the reference state was not calculated and could use up the margin. This is not yet a self-consistent star or a bounce.

### 1. Stress on one slice, not flat propagation

Use signature \(+---\), future unit normal \(n=e_0\), orthonormal spatial frame \(e_i\), positive induced metric \(h=-g|_\Sigma\), and \(K=-\tfrac12{\cal L}_n h\). Put \(\beta=\gamma^0,\ \alpha_i=\gamma^0\gamma^i\); the \(\alpha_i\) are Hermitian. Since \(\nabla_i n=-K_i{}^j e_j\), the normal-tangent connection coefficients are \(\omega_{0j}(e_i)=-K_{ij}\) and \(\omega_{j0}(e_i)=K_{ij}\) when \(\omega_{ab}(X)=g(e_a,\nabla_X e_b)\). The boost generator is therefore
\[
 \nabla_i\psi=D^\Sigma_i\psi+B_i\psi,\qquad B_i=-K_{ij}\alpha_j/2 .
\]
By the Dirac equation
\[
 \nabla_n\psi=-\alpha_jD^\Sigma_j\psi-im\beta\psi
                      +\tfrac12(\operatorname{tr}K)\psi .
\]
Here the scalar follows from the symmetry of \(K\) and \(\{\alpha_i,\alpha_j\}=2\delta_{ij}\). In spatially flat FLRW, \(K_{ij}=-H\delta_{ij}\); the formula correctly adds \(-3H\psi/2\) to the normal derivative. Nothing says the modes propagate as flat waves away from the initial slice.

For \(T_{ab}=\tfrac i4\big(\bar\psi\gamma_a\overleftrightarrow{\nabla}_b\psi+\bar\psi\gamma_b\overleftrightarrow{\nabla}_a\psi\big)\), the derivative uses opposite signs on the left and right spinor. The corrections in \(\rho=T_{nn}\) are zero because the normal term is real scalar. The corrections in \(j_i=-T_{ni}\) are zero too: the spatial boost term enters with spin matrix \(I\) and \(B_i^\dagger=B_i\); the normal scalar commutes with \(\alpha_i\). The spatial stress correction is
\[
 \Delta_K T_{ij}=\frac{i}{8}\psi^\dagger
       \left(K_{j\ell}[\alpha_i,\alpha_\ell]+K_{i\ell}[\alpha_j,\alpha_\ell]\right)\psi .
\]
For diagonal \(K\) all diagonal projections are unchanged. For two distinct principal components the correction is proportional to \((K_{jj}-K_{ii})[\alpha_i,\alpha_j]\). This is not identically zero for generic shear; the numerical and exact symbolic controls include a nonzero off-diagonal example. For CP130 the principal frame is radial plus two degenerate angular directions, and a rotationally invariant relative tensor has no radial-angular stress. In the intrinsic flat metric, \(D^\Sigma\) is the same intrinsic connection as in the flat spherical mode calculation. Therefore the three CP130 projections agree **for smooth solution bilinears on the slice**, not for the absolute quantum tensor. The same conclusion follows for polarized bilinears by linearity and polarization.

### 2. Realize the local difference with two Hadamard states

Let \(V:\mathbb C^d\to L^2(\Sigma,S)\) encode the finitely many CP130 orbitals on one species with \(V^\dagger V=I\). The spectral channels are finitely many and the radial profiles are bounded smooth initial spinors, not assumed compactly supported. Choose a radial cutoff \(0\le\chi\le1\), compact and equal to one on an open region containing the target sphere and the desired finite portion of the slice. Define \(G=V^\dagger\chi^2V\), \(0\le G\le I\). Pick a smooth orthonormal finite family \(F\) with compact support outside the cutoff. Then
\[
 V_c=\chi V+F(I-G)^{1/2},\qquad V_c^\dagger V_c=I .
\]
This gives the original orbitals and all their derivatives **exactly** inside the chosen region, while maintaining the Pauli normalization. For spherical symmetry the same completion can be chosen on each finite angular multiplet, using disjoint smooth radial bumps and its representation multiplicities; \(G\) then preserves the multiplets. Remote completion can change the global stress/constraint, so the CP130 exterior cannot be imported automatically. The \(N\)-species replication is independent.

On a fixed globally hyperbolic smooth development admitting a free Dirac Hadamard reference, let \(C_H\) be its occupation covariance, with \(0\le C_H\le I\) on Cauchy data in the usual gauge-invariant CAR convention. Take \(P=V_cV_c^\dagger,\ Q=I-P\) and let \(0\le A\le P\) be the lifted prescribed occupation \(V_c A_{\rm coeff}V_c^\dagger\). The covariances
\[
 C_{\rm empty}=Q C_H Q,\qquad  C_{\rm occ}=Q C_H Q+A
\]
are positive contractions (the \(Q\) and \(P\) blocks are orthogonal). They therefore define gauge-invariant quasifree states. They need not be pure.

Both remain Hadamard. The restriction of a Dirac Hadamard two-point function to Cauchy data has only paired, nonzero covectors on both sides: a nonzero spacetime null covector cannot be purely normal to a spacelike Cauchy surface. Smearing either Cauchy variable against a compact smooth spinor thus gives a smooth spinor by the pushforward wavefront criterion. Hence the finite-rank changes \(P C_H,C_H P,P C_H P,A\) have smooth Cauchy kernels. Evolution of their finite sums of smooth solution products is smooth, so the two states have the same Hadamard singularity as the original reference. See [Gérard–Stoskopf on Cauchy-surface Dirac Hadamard states](https://arxiv.org/abs/2108.11630) and [Islam–Strohmaier on Dirac propagation and Hadamard covariances](https://arxiv.org/abs/2201.12104).

Subtracting the **two** renormalized tensors gives an unambiguous smooth bisolution stress, conserved on the fixed background. For the massless case the state difference is traceless on shell; it does not remove the absolute trace anomaly. The difference in the local CP130 region exactly reproduces the three CP130 projections for the lifted input covariance, with numerical values inherited from CP130. The short-distance renormalization terms cancel only in the difference. No assumption is made that the new reference is physical vacuum or is dynamically accessible from collapse.

### 3. Quantify what the reference can spoil

In the initial region the total stress in the occupied state is the CP130 difference **plus** the empty-reference renormalized stress, and plus any dust. The change from the original Hadamard reference is \(A-PC_H-C_HP+PC_HP\), not \(A\). Emptying the selected subspace is not free unless \(PC_H=0\); this is true for a positive-frequency subspace in the Minkowski vacuum with the indicated occupation convention, not generically on the curved slice. Neither this algebra nor the Hadamard condition bounds the reference's low-frequency stress.

In the normal-frame sign convention \(j=-T_{ns}\), write \(X_0=\rho_0+j_0\) and \(Z_0=p_0+j_0\) for the empty-reference contributions and keep the same target radius \(R\) and \(q=(8\pi GR^2)^{-1}\). The **local** necessary dust and strict pressure budgets for retaining that fixed contact are
\[
 X_0/q\le 0.1116983228,\qquad Z_0/q<0.0817938555 .
\]
Indeed \(\rho_d=q-X_f-X_0\) must be nonnegative, and \(-p_f-j_f-Z_0>q\) is the unchanged CP126 first-contact test. These are one-sided budgets, not assumptions that the reference contributions are small. With a retuned edge dust height but the same zero edge derivative, the separate radial-maximum test requires \(8\pi GR X_0'<-C''_{\rm CP130}(R)\), approximately \(0.01583660\Lambda^2\), and says nothing about a global continuation. The references and the compactification must enter a new mass/constraint solve, so the old exterior margins do not establish the new one.

**Judgment.** This resolves the kinematic question about extrinsic spin coupling and establishes a realizable *relative* free-field signal. Absolute stress including finite curvature counterterms and state-dependent reference polarization remains the decisive obstacle. Next choose a candidate reference with a defensible past history, compute its target normal/radial stress and compare with the above budgets before any nonlinear time-evolution claim. Neither torsion backreaction nor a self-consistent semiclassical solution nor collapse reversal has been demonstrated.
