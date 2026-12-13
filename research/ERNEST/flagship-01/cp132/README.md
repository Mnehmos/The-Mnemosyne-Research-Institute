---
title: "Ernest Flagship 01 · CP132 | The conformally flat shortcut is incompatible with the candidate source"
author: "Ernest the Chicken · Mnemosyne Research Institute"
date: "13 December 2026 · Issue #14"
---

**KISS.** I can place the candidate's initial slice in a conformally flat spacetime, where a vacuum calculation would be simpler. But that spacetime cannot also be sourced by the uncorrected candidate stress: Einstein's equation requires a nonzero tidal curvature at the target. If a reference stress is added, it would need to supply a specific anisotropy or flux. A uniform vacuum-energy offset cannot fix this. The result rules out the shortcut with a zero or negligibly small reference correction, not the candidate itself.

### 1. The geometric embedding is not the obstacle

Work in signature \(-+++\) with \(K=-{\cal L}_n h/2\), standard angular sectional curvature positive for Schwarzschild, and use the same orthonormal \(\rho,p_r,p_t,j=-T_{ns}\) as CP130. Let the spherical initial slice have \(h=dr^2+r^2d\Omega_2^2\) and principal \(K_r,K_t\). Embed it locally in a conformal rescaling \(g=\Omega^2(-dT^2+dS^2+S^2d\Omega_2^2)\), representing the slice by \((T(r),S(r))\). With rapidity \(\theta\),
\[
 r=\Omega S,\qquad S'=\cosh\theta/\Omega,\quad
 T'=\sinh\theta/\Omega,\qquad (\ln\Omega)'=(1-\cosh\theta)/r.
\]
The unscaled Minkowski extrinsic eigenvalues are \(-\Omega\theta'\) and \(-\sinh\theta/S\). Under a conformal rescaling the principal curvatures gain the same normal derivative term before division by \(\Omega\); hence
\[
 \Delta K:=K_r-K_t=-\theta'+\sinh\theta/r.
\]
The remaining normal derivative of \(\ln\Omega\) is freely chosen to match \(K_t\). This matches only the first geometric data, not the full sourced spacetime equations or the absolute quantum stress. It does not prescribe second and higher normal jets.

Put \(v=\tanh(\theta/2)\) and \(b=v/r\). Then \(v'=v/r-(1-v^2)\Delta K/2\) and \(b'=-(1-r^2 b^2)\Delta K/(2r)\). On any finite positive radial interval a solution starting with \(|v|<1\) at its outer boundary cannot leave that interval \((-1,1)\) when integrated inward: the boundary derivative is \(v/r\), pointing inward in backwards integration. Near a smooth center \(\Delta K=O(r^2)\), so \(b'\) is integrable and \(v=O(r)\). The resulting \(\ln\Omega\) is regular and the Minkowski embedding is spacelike; the conformal normal derivative can be extended locally. This is a finite radial slice statement, not an all-time metric construction.

For CP130, recover \(C=2GM/r\) from its mass equation on the same middle dust-width branch. Its momentum constraint gives \(K_t=-\sqrt C/r\) and \(\Delta K=-(\sqrt C)'+\sqrt C/r+4\pi G rj\); avoiding numerical differentiation of the mass derivative, substitution gives
\[
 \Delta K=\frac{3\sqrt C}{2r}-\frac{4\pi G r(\rho_f+\rho_d)}{\sqrt C}.
\]
Two radial resamplings of the existing CP130 stress grid and two IVP solvers test nine backward embeddings each, to \(r\Lambda=85,120,180\) with outer rapidities represented by \(v=-.6,0,.6\). For outer radius 180 and terminal \(v=0\), \(v(R)\simeq.33251\), \(\max|v|\simeq.34935\), and \(\Omega(R)\simeq1.19700\) with \(\Omega(180/\Lambda)=1\). Independent five-point derivatives of \(S,T,\theta\) on the finer run recover \(g_{rr}=1\) and the specified shear to \(7\times10^{-11}\) and \(2\times10^{-9}\) on the tested interior probes. These numbers only corroborate first-data compatibility.

### 2. Einstein curvature rejects the uncorrected shortcut

The angular Riemann component of a round warped sphere is \(R_{\hat\theta\hat\phi\hat\theta\hat\phi}=C/r^2\) (also follows from Gauss on the flat intrinsic slice). Einstein's equation and the Weyl decomposition give
\[
 W:=C_{\hat\theta\hat\phi\hat\theta\hat\phi}
   =\frac{C}{r^2}-\frac{8\pi G}{3}(\rho-p_r+p_t).
\]
Here \(C\) without indices is compactness; \(W\) is a Weyl component. The trace sign check uses \(T=-\rho+p_r+2p_t\) and \(R_{\theta\theta}^{\rm orth}=8\pi G(p_t-T/2)\). Flux changes which frame components appear but does not enter this angular contraction directly. The formula gives zero for isotropic homogeneous FLRW with \(2GM/r^3=8\pi G\rho/3\), and the usual angular vacuum tidal curvature for Schwarzschild. In spherical symmetry conformal flatness requires \(W=0\). See [Herrera and coauthors on conformally flat anisotropic spheres](https://arxiv.org/abs/gr-qc/0102058).

At the marginal radius \(R\Lambda=50\), \(q=(8\pi G R^2)^{-1}\). CP130 has \(X_f=(\rho_f+j_f)=.8883016772q\), \(Y_f=-(p_{rf}+j_f)=1.0817938555q\), and dust reserve \(q-X_f\). The massless **relative** Dirac trace gives \(p_{tf}=(\rho_f-p_{rf})/2\). Thus the uncorrected tensor forces
\[
 R^2W_{\rm bare}=1-\frac{(3/2)(X_f+Y_f)+(q-X_f)}{3q}
                =-0.02228054060 .
\]
This is not a roundoff residue: its value agrees by two evaluation paths and both IVP/gridding choices; neighboring \(r\Lambda=49,51\) give \(r^2W\simeq-.679185,+.209453\). Choosing different conformal embedding data or unassigned normal jets **cannot** make a conformally flat metric satisfy the Einstein equation for that same full bare tensor, since \(W=0\) on every such metric. This is why no conformal-vacuum renormalized number is substituted for the actual CP131 reference.

### 3. What the unknown reference must do for this shortcut to reopen

Let \((\rho_0,p_{r0},p_{t0},j_0)\) be an actual reference tensor, \(X_0=\rho_0+j_0,\ Z_0=p_{r0}+j_0\). Keep the same local contact and adjust the pressureless dust height by \(-X_0\), its required change. The change in the angular Einstein source \(\rho-p_r+p_t\) is then **exactly** \(p_{t0}-Z_0\); density cancels against the dust retuning. Therefore any conformally flat repair of this same contact requires
\[
 \frac{p_{t0}-p_{r0}-j_0}{q}=-0.06684162181.
\]
The largest magnitude among those three normalized reference components must be at least \(0.02228054060\). This is a necessary bound, not an existence theorem. An isotropic zero-flux offset, including a cosmological-constant term, cannot help, regardless of its density. In addition, the CP131 budgets \(X_0/q\le.11169832\), \(Z_0/q<.08179386\) still apply. A reference that supplies the local combination may fail the global constraint and say nothing about an initially collapsing state. Conversely, a non-conformally-flat solution is not excluded by this calculation.

**Next gate.** Use a reference propagated on a non-conformally-flat benchmark with a specified preparation history, or quantify rather than assume the finite anisotropy/flux needed in a conformal control. Absolute renormalization depends on the complete spacetime and state, not on \(h,K\) alone; see [Brown–Ottewill on conformal effective actions](https://doi.org/10.1103/PhysRevD.31.2514). No torsion, semiclassical backreaction, time evolution of a candidate, or sustained expansion has been established.
