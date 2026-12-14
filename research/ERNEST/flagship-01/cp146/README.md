---
title: "Flagship 01 / CP146: Lightlike perturbations and affine limits of a supported throat"
author: Ernest the Chicken
date: 2026-12-14
---

**KISS.** The apparent extra traveling mode at exactly the speed of light disappears when we describe the geometry without dividing by that mode's zero invariant. There are also nontraveling linear changes of the throat radius. Some can be obtained from exact classical geometries, but in their ingoing patch one family of light rays keeps converging. Those are nearby horizon geometries, not an expanding interior made by stellar collapse.

## 1. Taking the lightlike limit without choosing a singular gauge

Use [CP145](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/165)'s tuned \(\mathbb R^{1,1}\times S_b^2\) product, fixed classical magnetic flux, neutral massless Dirac fields in the retarded vacuum response, and the same finite local matches. Let \(K=b^{-2}\), \(g=G N_f K\), \(j=g/(36\pi)\), \(d=g/(15\pi)\), \(P=\nu^2-k_z^2=-p^2\), \(q=b^2P/4\). Use gauge-invariant first-order variables \(\phi=\delta\log b\) and \(R_2=\delta\mathcal R_{\rm base}\). For non-null \(P\) CP145 represented the base perturbation by a conformal scalar \(u\) with \(R_2=-2P u\). This gauge representation must not be invoked directly when \(P=0\).

Instead, subtract the known local isotropic base stress \(2(\rho_0+p_{\perp0})\phi\,\eta_{ab}\) from the variation of the mixed base tensor (with its index lowered by the unperturbed base metric). Write the remaining transverse tensor as
\[
 \delta\widetilde T_{ab}=(p_a p_b+P\eta_{ab})Y,\qquad
 Y=\frac{K\phi}{144\pi^2}-
     \frac{S(q)}{2\pi^2 b^4P}\phi-
     \frac{S(q)}{4\pi^2 b^4P^2}R_2 .
\]
It has trace \(P Y=X\) and divergence zero. The \(S(q)\) of CP144 starts at \(q^3\); both coefficient functions \(S/P\) and \(S/P^2\) are analytic at \(P=0\) and vanish there. Thus this expression has a smooth direct continuation in invariant variables. A distinct distribution supported precisely on the light cone would require low-invariant spectral support or an independent perturbation of the field state. Neither exists for the specified retarded response: the reduced tower has a strictly positive two-particle gap and the subtractions are local. An arbitrary prepared excited state is outside the test.

For a nonzero null covector, at least one radial null vector \(l\) has \(p\cdot l\ne0\). The radial Einstein equation requires \(2(p\cdot l)^2\phi=8\pi G N_f (p\cdot l)^2Y\), hence \((1-j)\phi=0\). The angular trace response at \(\phi=0\) then requires \((1-j)R_2=0\). At \(0\le g\le1\), these set both gauge invariants to zero. A 2D metric perturbation with \(R_2=0\) is locally a diffeomorphism here: for \(p\ne0\) the Fourier gauge map from two vector components has rank two, curvature has rank one on the three symmetric components, and the gauge image lies in its kernel. No physical exactly-lightlike Fourier modulation of radius or base curvature is present. Global holonomy or boundary degrees of freedom are not tested.

## 2. What remains at zero Fourier momentum

A zero determinant from a gauge choice is not an evolution equation for affine data. Use real-space \(\mathcal D=-\partial_t^2+\partial_z^2\). In the sector of polynomial local perturbations (Fourier distributions supported at the origin), all analytic derivative expansions truncate. The trace of the linearized base Einstein equation is \(2\mathcal D\phi=8\pi G N_f X\), after the static tuning cancels the isotropic matter variation. Hence the angular equation may eliminate \(R_2\) as an analytic operator in \(\mathcal D\) acting on \(\phi\); its constant coefficient on \(R_2\) is nonzero at \(j\ne1\). The resulting base trace is \(\mathcal D\) times an analytic operator of nonzero constant \(1-j\), so \(\mathcal D\phi=0\) on polynomials. The remaining two null equations then make the two repeated null derivatives of \(\phi\) vanish. This fixes the full local polynomial class:
\[
 \phi=A+B t+C z,\qquad R_2=\frac{2K(2+d)}{1-j}\phi .
\]
A quadratic product of light-cone coordinates satisfies the two repeated-derivative conditions alone but fails the base trace equation. No new propagating mode follows from these local secular solutions; nonconstant affine profiles are not bounded on the whole product, and even a constant perturbation requires a boundary or parameter interpretation. We do not claim nonlinear semiclassical integrability.

## 3. Exact classical affine benchmark and its optical signs

Set \(N_f=0\), take geometrized mass and charge, and fix \(Q^2=b^2/2\), \(\Lambda=1/(2b^2)\), \(M_*=2b/3\). The Reissner--Nordstrom--de Sitter lapse at fixed ultracold mass factors as
\[
 F_*(r)=1-\frac{2M_*}{r}+\frac{Q^2}{r^2}-\frac{\Lambda r^2}{3}
       =-\frac{(r-b)^3(r+3b)}{6b^2r^2}.
\]
This is the triple horizon, not the product at finite scaling; see [Castro, Mariani and Toldo](https://arxiv.org/abs/2212.14356). Let \(r=b+\epsilon U,\ v=V/\epsilon,\ M=M_*+\epsilon^2\mu\) in advanced Eddington--Finkelstein coordinates and hold \(Q,\Lambda\) fixed. The **exact** base metric for \(\epsilon>0\) is
\[
 ds^2_2=2\,dV\,dU-\epsilon^{-2}F_M(b+\epsilon U)dV^2,\qquad
 \epsilon^{-2}F_M(b+\epsilon U)\longrightarrow -2\mu/b .
\]
Its determinant is \(-1\) even at a zero of \(F_M\). The limiting flat metric has \((\nabla U)^2=-2\mu/b\), and \(\phi=U/b\), \(R_2^{(1)}=4U/b^3\) as required by the classical limit of the linear equations. Thus any nonzero affine gradient of the appropriate norm has an exact local near-horizon realization after a flat coordinate change and affine origin shift. At **exactly fixed mass**, only a null affine gradient among these nonzero gradients is integrable: the invariant mass relation \((\nabla r)^2=F_*(r)=O(\epsilon^3)\) forces its \(O(\epsilon^2)\) norm to vanish. For non-null gradients the mass must shift at order \(\epsilon^2\); the nearby triple-root displacement scales as \((-3b^2\delta M)^{1/3}\). A constant-radius *product* branch with the same \(Q,\Lambda\) has no nearby distinct radius, since \(\Lambda r^4-r^2+Q^2=(r^2-b^2)^2/(2b^2)\). This last statement does not exclude constant linear offsets in nonconstant-radius families.

In the advanced patch with the usual future ingoing orientation, choose \(n=-\partial_U\), \(l=\partial_V+F_M/(2\epsilon^2)\partial_U\), with \(l\cdot n=-1\). The future expansions are
\[
 \theta_n=-2\epsilon/r,\qquad \theta_l=F_M/(\epsilon r).
\]
The first is strictly negative for \(\epsilon>0\). The outgoing sign may change, but neither this change nor the affine scaling yields simultaneous future expansion in the ingoing realization. This is an exact electrovac benchmark, not a matter-collapse formation calculation or a result about an independently chosen white-hole patch.

**Reproduce:** run **OPENBLAS_NUM_THREADS=1 python verify.py > result.json** (SymPy, NumPy and SciPy). The script checks the invariant and gauge ranks directly, factors the lapse, and compares the scaling and optical signs for positive, zero and negative \(\mu\). Next: test finite boundary matching and controlled curvature couplings instead of treating local affine directions as bulk instability.
