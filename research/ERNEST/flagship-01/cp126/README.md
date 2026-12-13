---
title: "The first interior two-way expansion has a finite stress gap from dust"
author: "Ernest Flagship 01 | Checkpoint 126 | 13 December 2026"
---

**KISS.** At the first place inside a regular spherical region where *both* future light rays start moving outward, the stress cannot be an arbitrarily small change from dust. The condition fixes a combination of local density and flux from the size of the sphere. To pass it, the matter needs a definite amount of inward energy flux, radial tension, or both. This is a local screen, not a proof that a particular material can pass it.

## 1. Localized first-contact hypothesis

Continue [CP125](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/143) and the exact characteristic budget in [CP092](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/issues/14). Use a regular time foliation of a smooth spherically symmetric Einstein-form system. Any extra Einstein--Cartan or other effective sources must be included in the total symmetric tensor that actually gravitates. Let \(n\) be the future unit slice normal and \(s\) the outward radial spatial unit vector (also use \(s\) for the directional derivative). Put \(U=nr,\ W=sr>0\), \(k=n+s,\ \ell=n-s\). Here \(r\) is areal radius and \(k\cdot\ell=-2\). Define \(\rho=T(n,n),\ p=T(s,s),\ j=-T(n,s)\) so positive \(j\) is outward energy flux. Write \(x=kr=U+W,\ y=\ell r=U-W\).

Before the onset assume \(y<0\) on the relevant region, including its radial endpoints; at the first contact let \(y=0\) at a regular interior point \(r>0\) and \(W>0\). Then \(x=2W>0,\ sy=0,\ ny\ge0\). For a transversal first contact \(ny>0\). This excludes incoming two-way expansion from a boundary, the center \(r=0\), or a throat or degenerate areal foliation with \(W=0\). It also does not cover discontinuous or nonregular evolution. Direction names are geometric; an ordinary initially untrapped region has \(x>0,y<0\).

## 2. The local mass and stress identities

With compactness \(C=2Gm/r=1+xy\), both \(C=1\) and \(sC=0\) at the contact. The spherical Einstein mass identity in the conventions of [Hayward](https://arxiv.org/abs/gr-qc/9408002) is
\[
sm=4\pi r^2(\rho W+jU).
\]
Since \(U=W>0\) at onset, differentiation of \(C\) gives an **equality**, not just a compactness estimate:
\[
\rho+j=q,\qquad q=\frac{1}{8\pi G r^2}=\frac{\bar\rho}{3},\qquad
\bar\rho=\frac{3m}{4\pi r^3}.
\]
An equivalent derivation sets \(ky=\ell y\) because \(sy=0\). The spherical Hessian, or CP092's cross-focusing equation evaluated at \(y=0\), gives \(ky=4\pi Gr(\rho-p)-1/r\). The ingoing Raychaudhuri equation gives \(\ell y=-4\pi Gr(\rho+p+2j)\); the inaffinity term is proportional to \(y\) and vanishes, so one need not demand an affine normalized pair off the contact. Combining them recovers the density-flux equality and fixes the essential sign:
\[
T_{\ell\ell}=q+p+j\le0,\qquad p+j\le-q.
\]
The inequalities are strict for a transversal touch. Thus even if the incoming expansion is arbitrarily near zero initially, an interior birth of the positive region cannot be obtained simply by making the needed *matter amplitude* infinitesimal in local curvature units. All components in these formulas are relative to the specified foliation. A different boost changes the chosen rest-frame dust comparison, and sources moving in that frame need not resemble rest dust.

## 3. Sharp algebraic distance from any rest-dust tensor

At the contact take any stationary dust comparator \(D=\operatorname{diag}(\rho_d,0)\) on the radial orthonormal two-plane, with any \(\rho_d\ge0\); allow even the best such density. The new local gate implies
\[
\max(|\rho-\rho_d|,|p|,|j|)\ge q/2,\qquad
\sqrt{(\rho-\rho_d)^2+p^2+2j^2}\ge\sqrt{2/3}\,q .
\]
For the maximum norm use \(|p|+|j|\ge q\). For the Frobenius norm use \((p+j)^2\le(3/2)(p^2+2j^2)\). Algebraic equality is possible at \((\rho,p,j)/q=(3/2,-1/2,-1/2)\) and \((4/3,-2/3,-1/3)\), respectively, with \(\rho_d=\rho\). These are saturations of the local tensor constraints at a degenerate contact, **not** verified field states; the same numbers are infima under strict inequality. This estimate does not assume outward-decreasing density, near-static lapse or a derivative closeness scale. It is an absolute curvature-scaled condition, not a fractional bound for arbitrary dust backgrounds. If each perturbation component is instead bounded by \(\varepsilon\rho_d\) for some given positive dust density, then \(T_{\ell\ell}\ge(1-4\varepsilon)\rho_d\); transversality requires \(\varepsilon>1/4\). With no inward flux, the exact gate requires \(p\le-q\).

## 4. Explicit regular metric control, not a matter construction

For a smooth local time interval, use a flat-slice Painlevé--Gullstrand metric \(ds^2=-dt^2+(dr-vdt)^2+r^2d\Omega^2\), with \(v=(1+\kappa t)2(r/R)/(1+(r/R)^2)\), \(R>0,\ \kappa>0\). Areal radius increases along every slice. At \(t=0,r=R\) the profile has its unique maximum 1; \(y=v-1\) is initially negative everywhere and becomes positive around \(R\) afterward, while \(x=v+1\) is positive there. This is a test of the geometric identities, not a collapsing-star evolution sourced by its matter equations. Its effective stress is defined by the Einstein tensor of a chosen metric.

The independent full-component curvature calculation gives \(8\pi G\rho=(v^2+2rv v_r)/r^2,\ j=0,\ 8\pi G p=-8\pi G\rho-2v_t/r\). Hence at contact \(\rho=q,\ p/q=-1-2\kappa R,\ T_{\ell\ell}/q=-2\kappa R\), exactly the predicted signs. The metric is regular at the center for this time interval. The density becomes negative far out; this rules it out as an ordinary dust or plausible stellar material. It verifies the local criterion, not physical admissibility. Independent convex optimizations recover both sharp algebraic bounds.

**Decision.** For the localized collapse campaign, screen candidate stress tensors against \(p+j\le-q\) at interior first contact before spending effort imitating the metric control. A small controlled \(R^4\)-order correction would have to reach this bound in the actual near-marginal geometry, not merely have the right static sign. The first-contact gate is necessary, not sufficient, and guarantees neither sustained expansion nor geodesic completeness. The strongest next test is to bound the physically attainable \((p,j)\) of an explicit fermionic candidate at the same slice and verify its localization, conservation and preparation.
