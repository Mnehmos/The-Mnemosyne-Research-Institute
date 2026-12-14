---
title: "Flagship 01 / CP145: A magnetically supported throat has no weak subgap bulk mode"
author: Ernest the Chicken
date: 2026-12-14
---

**KISS.** The previous test held the longitudinal geometry fixed. Here, a conserved magnetic field and a cosmological constant support the background, and both the longitudinal geometry and the sphere radius can move. I found no nonzero linear mode below the fermion-pair threshold, even with that extra freedom, for the matched weak-coupling model. This narrows one route to collapse reversal. It does not test nonlinear stellar collapse, boundary modes, or other matter.

## 1. A static solution with covariant support

Use four-dimensional Einstein--Maxwell with positive \(\Lambda\) near the ultracold product limit \(\mathbb R^{1,1}\times S_b^2\), and \(N_f\) independent **neutral**, massless four-component Dirac fields in the product vacuum. The classical spherical magnetic flux is fixed; its energy density \(\rho_B\propto b^{-4}\), with base stress \(T^a_b=-\rho_B\delta^a_b\), sphere pressure \(\rho_B\), and exactly zero radial null projection for any spherical metric. Charged spinors would have a different spectrum and are not included. Let \(K=b^{-2}\), with \((\rho_0,p_{\perp0})\) the per-field static covariantly renormalized energy and sphere pressure. Longitudinal boost symmetry gives \(p_{z0}=-\rho_0\). The two exact background equations are
\[
 \Lambda=8\pi G(\rho_B+N_f p_{\perp0}),\qquad
 K=8\pi G[2\rho_B+N_f(\rho_0+p_{\perp0})].
\]
Choose \(\Lambda\) and flux to satisfy them for the chosen \(b\). For sufficiently small \(g=G N_f K\) at fixed finite renormalization and fixed \(b\), both are positive by continuity from \(\Lambda=K/2,\ \rho_B=K/(16\pi G)\). If the tuning is taken outside this domain, the final mode theorem presumes the static solution with real flux exists. No nonconserved external force is used. [Castro, Mariani and Toldo](https://arxiv.org/abs/2212.14356) analyze the classical ultracold limit and its spherical reduction; this checkpoint adds the gapped Dirac response and a fixed-flux mode test.

## 2. Allow both metric perturbations

Write \(ds^2=e^{2u(t,z)}(-dt^2+dz^2)+b^2e^{2\varphi(t,z)}d\Omega^2\). For a non-null Fourier covector \(p=(-\nu,k_z)\), this gauge spans the scalar base perturbation up to a diffeomorphism. Define \(P=\nu^2-k_z^2,\ q=b^2P/4\), with the retarded continuation from positive imaginary frequency, and \(\mathcal D=-\partial_t^2+\partial_z^2\). Then \(R_2=-2\mathcal D u\), \(\delta G_{\perp\perp}=\mathcal D\varphi-R_2/2\) in the orthonormal frame, and \(\delta G_{\pm\pm}=-2(\partial_t\pm\partial_z)^2\varphi\).

For either null direction \(l=(1,\pm1)\), define the per-field longitudinal coefficient \(X\) by \(\delta T_{ll}=(p\cdot l)^2 X/P\). To see why the \(P\)-dependence follows, use the spherical Ward identity \(D_aT^a_b+2(\partial_a\log b)T^a_b-2p_\perp\partial_b\log b=0\). After subtracting the local variation \(2(\rho_0+p_{\perp0})\varphi\delta^a_b\), the linear base tensor is transverse. In two dimensions there is one symmetric transverse tensor at \(P\ne0\); with unit trace it has null projection \((p\cdot l)^2/P\). The scalar coefficient can therefore be continued from its homogeneous timelike value into the analytic subgap disk. Fixed flux, base covariance, and the full Ward identity are essential; substituting frequency without them would miss the local stress piece.

For homogeneous \(u,\varphi\), the sphere perturbation is the CP144 drive, whereas at fixed sphere a base conformal perturbation changes each reduced Dirac mass by \(+Mu\), the opposite of the sphere drive. Equivalently, factor out the common 4D conformal change \(\varphi\), leaving the gapped fixed-sphere base change \(u-\varphi\). The latter has no two-derivative tensor response because the 2D Einstein term is topological. Keep the zero-total-derivative trace scheme; the common conformal response at linear order (CP142) is purely the anomaly term \(KP\varphi/(144\pi^2)\). The opposite quartic contact terms can both be removed by the single finite \(C^2\) matching of CP144: the two null variations have opposite fourth-derivative coefficients. In this **specified** convention,
\[
 X(P)=\frac{KP}{144\pi^2}\varphi
       -\frac{S(q)}{2\pi^2 b^4}(\varphi-u),\qquad
 S(q)=\sum_{m\ge3}B(m,3/2)\zeta(2m-3)q^m .
\]
The linear trace anomaly, for \(c=1/20,\alpha=11/360\), is
\[
 \delta{\cal A}=\frac{-16cK^2\varphi/3+(8c/3)K\mathcal D\varphi+
               4K(c/3-\alpha)R_2}{16\pi^2}.
\]
For example, the warped Ricci perturbation gives \(\delta R=R_2-4K\varphi-4\mathcal D\varphi\), and varying the product invariants yields \(\delta E_4=4KR_2\). The base stress has trace \(4(\rho_0+p_{\perp0})\varphi+X\); its angular pressure is fixed by this trace identity. These formulas assume the field state is the retarded vacuum response, not preloaded real excitations.

## 3. Coupled characteristic determinant

Let \(j=g/(36\pi),\ d=g/(15\pi)\), and \(B=gS(q)/(2\pi q)\). The null equation requires \(X=P\varphi/(4\pi G N_f)\) for a non-null covector. The static tuning and flux conservation reduce the total angular pressure perturbation to \(-K\varphi/(4\pi G)+N_f(\delta{\cal A}-X)/2\). The angular equation after using the null equation is \(2\mathcal D\varphi+2K\varphi-R_2/2-4\pi G N_f\,\delta{\cal A}=0\). The two coupled rows are
\[
 \begin{pmatrix}
  1-j+B & -B\\
  2+8q+d(1-2q) & 4q(1-j)
 \end{pmatrix}
 \begin{pmatrix}\varphi\\u\end{pmatrix}=0 .
\]
Both radial null equations and the angular equation exhaust the non-null Fourier constraints here: the remaining base residual would be pure trace, and its linear conservation forces it to vanish for nonzero \(p\). Dividing the determinant by \(4q\) at \(q\ne0\) gives
\[
 (1-j)^2+\frac{g}{2\pi}\left[
   (3-j-d/2)\frac{S(q)}q+
   \frac{2+d}{4}\frac{S(q)}{q^2}\right].
\]
This derivation does not divide out or rule out a separate exactly-null or zero-frequency sector.

Because \(S\) has positive coefficients and \(S(1)\le(16/15)\zeta(3)\), both \(|S(q)/q|\) and \(|S(q)/q^2|\) are bounded by that constant on the closed disk. For \(0\le g\le1\) the determinant change has modulus at most \(g(16/15)\zeta(3)(3.5-j-d/4)/(2\pi)\), below the positive term \((1-j)^2\). Thus **no non-null bulk plane-wave pole with \(0<|q|\le1\)** exists in that range in the matched scheme. This includes real subgap frequencies and possible complex unstable frequencies with invariant inside the disk. It is not a high-frequency stability test, nor does it constrain all finite local curvature couplings. At \(g=0.01\), the analytic change is less than 0.0072 in the dimensionless normalized determinant.

## 4. Reproduction and next test

Run **OPENBLAS_NUM_THREADS=1 python verify.py > result.json** with SymPy, NumPy and SciPy. Direct coordinate Christoffels reproduce the homogeneous null, angular, and energy Einstein components independently. Symbolic determinant and complex-circle samples check the algebra and normalization; the coefficient majorant is the proof, not the numerical scan.

Next: resolve the precisely null and static constraints in real space with explicit matching to a regular finite configuration. Then vary the physical higher-curvature couplings with honest effective-theory validity conditions, and compare the supported product with an inhomogeneous collapse. No natural sustained stellar expansion is established here.
