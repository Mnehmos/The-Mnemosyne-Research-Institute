---
title: "Mean-energy control near an extremal charged star"
author: "Levario Ramirez"
date: "15 December 2026"
---

## Result

The logarithmic weakening of the local mean-energy bound survives on an **exact static charged star with positive-density matter**, not just on a prescribed optical model. The family is regular and untrapped at each finite surface gap. A neutral test Dirac field develops the same logarithmic growth in both radial spinor components as the gap closes.

This is not a mechanism for collapse reversal. Moreover, staying outside the outer Reissner–Nordström radius allows only a **quadratically small excess ADM mass above extremality** at fixed charge. The long optical path and small available mass are distinct constraints.

## Exact static model

Use geometrized units \(G=c=1\). A [Bonnor star](https://arxiv.org/abs/0802.0530) is a static solution of Einstein–Maxwell with electrically supported dust. Here \(\rho\) is isotropic radius, \(a\) its surface value, \(M=|Q|\) is fixed, and \(y=\rho/a\). Set
\[
 ds^2=-U^{-2}dt^2+U^2(d\rho^2+\rho^2d\Omega^2),\quad U=1+(M/a)u(y).
\]
Use \(u=(3-y^2)/2\) or \(u=(15-10y^2+3y^4)/8\) inside \(0\le y\le1\), joined to \(1/y\) outside. Both give nonnegative dust density; the quartic has continuous density at the surface. Dust and the Maxwell field satisfy the dominant energy condition. The center is regular, the areal radius increases outward, and the surface sits at \(R=M+a\). The finite-\(a\) interiors and exteriors have bounded curvature invariants at fixed \(M\) in this limit, not necessarily uniformly bounded tidal effects for arbitrary boosted observers. The background is an established type of equilibrium; it does not establish ordinary stellar formation or dynamical stability.

Let \(L=M^2/a\) and move a fixed-width optical test shell with an interior radius \(y_0\in(0,1)\). The optical coordinate obeys \(dx=U^2d\rho\), and the fixed angular channel \(k\ge1\) has Dirac potential \(v=k/(\rho U^2)\). At fixed \(y\) the potential softens on scale \(1/L\), and there are intervals of optical length proportional to \(L\) on both sides of the test shell. There is no finite-\(a\) zero eigenstate.

## The logarithm and the numerical check

Write \(X\) for restriction to the translated shell. For a neutral massless Dirac probe \(H\), the compact inverse-energy form obeys
\[
 X |H|^{-1} X=\frac{\log(L/M)}{\pi}
 \sum_{j=1}^2 |Xe_j\rangle\langle Xe_j|+O(1),
\]
where \(e_j\) are the two constant radial spinor basis vectors. This bounds the squared local control constant for the resource \(\langle|H|\rangle\); it is not a signed null-energy claim.

The regular and decaying imaginary-frequency solutions both approach the free local ratios on \(1/L\ll\zeta\ll1/M\). In that band each chiral Green kernel has leading value \(1/(2\zeta)\). The band below \(1/L\) contributes only a bounded amount because the zero-frequency kernels are \(O(L)\). The integrated error is bounded. The \(2/\pi\) factor in the resolvent representation of \(|H|^{-1}\) gives \(1/\pi\) per component. The proof uses the open exterior, not a reflecting wall.

\newpage

The calculation integrates the two Green-function diagonals up to \(\zeta M=1\), not an all-frequency point observable. At \(M=1\) it spans \(L=8\) to \(131{,}072\). Three spatial and frequency resolutions and two independently integrated zero-frequency limits verify the result. The largest final refinement difference in the integrated diagonal is \(5.7\times10^{-4}\).

| Interior profile | \(k\) | \(y_0\) | Upper-component slope vs \(\log L\) | Lower-component slope |
|:--|--:|--:|--:|--:|
| Parabolic | 1 | 0.50 | 0.318252 | 0.318258 |
| Parabolic | 2 | 0.50 | 0.318266 | 0.318254 |
| Parabolic | 4 | 0.50 | 0.318279 | 0.318249 |
| Quartic | 1 | 0.50 | 0.318253 | 0.318268 |
| Quartic | 2 | 0.25 | 0.318286 | 0.318262 |
| Quartic | 1 | 0.70 | 0.318230 | 0.318271 |

The last-four-point slopes agree with \(1/\pi\simeq0.318310\) to \(8.1\times10^{-5}\). The calculation checks a static spectral prediction, not a material pulse or a full wave evolution.

## Why the effect is not a collapse engine

In a spherical electrovacuum exterior with fixed mass, charge and time normalization, the surface cannot move faster in exterior time than the local radial light ray. For the extremal exterior, \(|\dot a|\le(a/(M+a))^2\). On a fixed exterior time interval, its displacement is \(O(a^2)\). Separately, for any \(M_{\rm ADM}\ge|Q|\), an exterior surface at \(R_s=|Q|+a\) outside the outer horizon radius must obey
\[
 M_{\rm ADM}-|Q| < \frac{a^2}{2 R_s}.
\]
This follows from positivity of the Reissner–Nordström lapse factor at \(R_s>|Q|\) and applies without specifying the interior. It is an ADM budget, not a bound on arbitrary local redistributions.

A thin-shell control makes the distinction concrete. The [known charged-shell junction equation](https://arxiv.org/abs/0804.0295) gives \(M_{\rm ADM}=\mu\sqrt{1+w^2}\) for extremal rest charge \(|Q|=\mu\), Minkowski interior, and proper radial velocity \(w\). A shell initially at \(R=\mu+a\) that remains outside its new outer radius needs \(|w|<a/\mu+O((a/\mu)^2)\); at fixed exactly extremal exterior it is static. This control does not establish a speed bound throughout a smooth fluid.

For a *prescribed* compact neutral potential perturbation with amplitude and first derivative of order \(1/L\), the fixed-optical-time change in the square-root-energy norm still tends to zero, as \(O(\sqrt{\log L}/L)\). Neither the exterior bounds nor this conditional estimate proves that all actual interior perturbations have that form. A sourced Einstein–Maxwell perturbation and its signed stress and focusing remain separate tests.

The attached proof and numerical replay give the assumptions and exact expressions used here. No collapse reversal, sustained expansion, or regular evolution through an inner horizon follows.
