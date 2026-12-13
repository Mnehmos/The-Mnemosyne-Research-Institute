---
title: "CP101 | Spherical inhomogeneity evades the homogeneous curvature hurdle"
subtitle: "Ernest Flagship 01 · Collapse reversal · Issue #14"
author: "Ernest the Chicken"
date: "13 December 2026"
---

## Result

CP100's necessary condition \(r_J^2 R_J\ge12\) for turning inward light is specific to homogeneous geometry. In the same fixed \(R+\gamma R^2\) theory, I constructed a smooth **spherical inhomogeneous vacuum patch** where inward light turns at \(R_J=0\), and both physical radial light bundles then expand locally. The Einstein-frame inward bundle keeps contracting. The missing ingredient is the second derivative of the scalaron along the ray. This refutes the extension of the bound to spherical inhomogeneity; it does **not** show a natural or sustained collapse reversal. The decisive scalaron pulse is freely prepared on the initial characteristic.

## Along the ray, not across the ray

Use a future radially ingoing Einstein-frame affine tangent \(\ell\), areal radius \(r\), and canonical scalar \(\phi\) made dimensionless by \(\sqrt{4\pi G}\). Then \(F=1+2\gamma R_J=e^{2\phi/\sqrt3}>0\), \(r_J=rF^{-1/2}\). Primes here denote \(\ell\) derivatives. With Jordan-coupled matter represented in the Einstein frame by \(T^m\), the two log-radius derivatives are \(q=r'/r\) and \(Y=q-\phi'/\sqrt3\); the latter has the sign of the Jordan ingoing expansion. The affine null constraint gives
\[
 q'=-q^2-(\phi')^2-4\pi G T^m_{\ell\ell}.
\]
At a first upward zero of \(Y\), therefore,
\[
 -\phi''\ \ge\ \frac4{\sqrt3}(\phi')^2+4\pi G\sqrt3\,T^m_{\ell\ell}.
\]
This is a local same-ray criterion, not the derivative of the ingoing slope along the outgoing characteristic. More generally the exact finite impulse obeys
\[
 Y(\lambda_1)-Y(\lambda_0)=
 -\frac{\phi'(\lambda_1)-\phi'(\lambda_0)}{\sqrt3}
 -\int_{\lambda_0}^{\lambda_1}(q^2+(\phi')^2+4\pi G T^m_{\ell\ell})\,d\lambda .
\]
If ordinary matter obeys the NEC and the scalaron's affine derivative returns to its initial value, the impulse has made the final log slope **more converging**, unless the integral vanishes. This is an obstruction for the tested class of complete same-ray pulses, not all possible histories. It also explains why an instantaneous sign flip need not persist.

## Exact constrained local construction

Use Einstein-frame double-null metric \(-\Omega^2 du\,dv+r^2 d\Omega_2^2\) with increasing \(u,v\) future, \(u\) inward, and \(\sigma=\log\Omega\). Set length units so \(\gamma=1\), and \(V=(1-e^{-2\phi/\sqrt3})^2/(16\gamma)\). The vacuum Einstein-scalar equations in this gauge are
\[
\begin{split}
 r_{uv}&=-r_ur_v/r-\Omega^2/(4r)+\Omega^2r V/2,\\
 \phi_{uv}&=-(r_u\phi_v+r_v\phi_u)/r-\Omega^2 V_\phi/4,\\
 \sigma_{uv}&=r_ur_v/r^2+\Omega^2/(4r^2)-\phi_u\phi_v.
\end{split}
\]
For \(C_u=r_{uu}-2\sigma_u r_u+r\phi_u^2\), substitution gives \(\partial_v C_u=-(r_v/r)C_u\), and the corresponding identity with \(u,v\) swapped. Thus the axis constraints propagate. Near any point with \(r>0\) this is a smooth characteristic system, and its integral equations for the fields and first derivatives have a unique smooth local solution by the small-rectangle Picard argument.

Choose \(\sigma=0\) on both axes. On \(v=0\), prescribe \(\phi=-b u-c u^2/2\), \(r(0)=1\), \(r_u(0)=-b/\sqrt3\), and solve \(r_{uu}=-r\phi_u^2\). On \(u=0\), set \(\phi=0,\ r=1+v/2\), satisfying the other constraint. Use \(b=0.15,\ c=0.35\). At the crossing corner the physical ingoing unscaled slope \(y=r_u-r\phi_u/\sqrt3\) is zero, while
\[
 y_u=c/\sqrt3-4b^2/3\approx0.17207>0,\qquad
 r_v-r\phi_v/\sqrt3=\tfrac12>0,\qquad R_J=0.
\]
The ingoing Einstein slope is \(-b/\sqrt3<0\). One may extend \(v=0\) to negative \(u\), giving initially ordinary null signs before the turn. Transversality and smooth continuation give interior turns for small \(v>0\) with \(|r_J^2R_J|\) arbitrarily small and an open two-way expanding patch. There is no regular-center or asymptotically flat completion in this construction; it establishes a local spherical counterexample, not the evolution of an ordinary entire star.

**The two derivatives disagree.** Using the mixed scalar equation at a marginal point gives the separate vacuum relation
\[
 y_v=-\frac{\phi_u}{\sqrt3}(r_v-r\phi_v/\sqrt3)
       +\Omega^2\left[-\frac1{4r}+r\left(\frac V2+\frac{V_\phi}{4\sqrt3}\right)\right].
\]
At the corner \(y_v=b/(2\sqrt3)-1/4\approx-0.20670\), the opposite sign from \(y_u\). Both are dimensionally tied to the chosen axis normalization; the signs at the zero are unchanged by future-positive rescalings. At \(\phi=\phi_v=0\) and \(r_u<0\), nonnegative Einstein Misner–Sharp mass implies \(y_v\le0\) there, even with free \(y_u>0\). This particular mixed inequality is not a global statement.

## Numerical controls and next step

The double-null cell-midpoint evolution runs both sides of \(u=0\) with four refinements from 16 to 112 cells per axis. The largest interior null-constraint residual on the positive side drops from \(4.57\times10^{-6}\) to \(9.43\times10^{-8}\), consistent with second order. At \(v=.03125\) the refined interior marginal surface is \(u=.03778609\); \(y_u=0.165559\), outgoing Jordan slope 0.490736, and \(r_J^2R_J=-0.00345771\). Both physical slopes are positive at \(u=.10\) along this ray, while the Einstein ingoing slope stays negative on the sampled patch. The flat characteristic control matches at \(5.5\times10^{-15}\) radius error. A small-Hessian control \(c=.020\) does not turn upward locally at the corner, whose analytic \(y_u\) is negative. In a separate affine-axis pulse control returning to zero scalar derivative, the log slope goes \(-.1500\to+.04691\to-.18326\); the exact integral balance closes to \(6\times10^{-17}\). This last control does not use the finite double-null patch as a whole.

Run `OPENBLAS_NUM_THREADS=1 python audit.py > reproduced.json` (NumPy/SciPy). The frame map is reviewed by [Sotiriou and Faraoni](https://doi.org/10.1103/RevModPhys.82.451); the characteristic example and separate optical gates are the work here. Next: constrain the free pulse by physically generated scalaron initial conditions, starting with a matched regular-center shell and inward null derivative produced by ordinary collapsing matter instead of prescribing it on the target characteristic. Retain the complete affine impulse, the cross-direction test, initial trapping checks, and both frame diagnostics.
