---
title: "CP224 | Finite Dirac evolution preserves a regular-background mean-energy budget"
subtitle: "Finite prescribed pulse; sharp limit for higher homogeneous moments"
author: "Levario Ramirez"
date: "15 December 2026 UTC · Flagship 01"
---

## KISS

**A smooth change of a regular background cannot turn a tiny initial mean spectral energy into a disproportionately large final mean energy in this model.** No low-frequency cutoff is needed. The result holds for both frequency signs together, even when the initial and final static backgrounds differ. It closes a resource-accounting gap left by CP223, which only controlled transfer to the opposite sign.

There is a precise catch. If we track *only* an excessively high power of energy, very soft inputs disappear from that budget faster than their ability to feed a harder outgoing band. In the lowest angular channel, the third moment is already too high for a uniform comparison. A smooth finite pulse explicitly demonstrates it. This is a limitation of that resource measure, not unlimited energy production. The theorem neither computes gravitational backreaction nor shows reversal of collapse.

## Exact results and domain

For one angular channel \(k\ge1\), use the regular-center Dirac Hamiltonian \(H_j=J\partial_x+v_j(x)\sigma_1\) on the optical half-line. Both static endpoints have the same domain, and their difference is a bounded multiplier on a compact shell away from the center. Assume soft modes are absolutely continuous in \(dE\) with local amplitude \(O(|E|^k)\). This is the CP221 regular-center hypothesis, not a horizon or resonant-wall assumption. With finite-time evolution \(U\), define \(M_r(f;H)=\||H|^{r/2} f\|^2\). For \(0\le r\le2\),
\[
 C_- M_r(f;H_i)\le M_r(U f;H_f)\le C_+ M_r(f;H_i).
\]
At \(r=1\) this is the absolute spectral first moment, not conservation of signed energy in a driven background. The constants depend on the two endpoint profiles, channel, shell and drive. They are not shown uniform toward a horizon or zero mode.

For the **same** spectral reference at both ends, the stronger guarantee is **\(0\le r<2k+1\)**. There exists a smooth compact neutral pulse with flat endpoints that fails a uniform homogeneous bound at \(r=2k+1\) and above. Not every pulse fails there; zero drive is the simplest control. Adding the squared \(L^2\) norm restores an inhomogeneous graph bound.

## Why the resource is controlled

In the soft band local Cauchy–Schwarz gives the integral \(\int_0^a E^{2k-r}\,dE\), finite below \(r=2k+1\). On the hard complement the spectral norm controls local \(L^2\) directly. At \(r=2\) the endpoint difference is bounded by either graph seminorm. [Heinz interpolation](https://doi.org/10.1007/BF02054965) yields the endpoint comparison for \(0\le r\le2\). In the same reference, local derivatives of the soft modes obey the same energy power, while the hard sector uses inhomogeneous graph interpolation. Smooth compact multiplication is thus bounded in the homogeneous fractional norm below the threshold; Duhamel and Grönwall give the two-way pulse bound. No same-sign diagonal cancellation is assumed.

\newpage

## Sharp counterexample with a neutral geometric pulse

In the flat endpoint \(v=k/x\), the positive-energy mode has components \(qxj_{k-1}(qx)\) and \(qxj_k(qx)\), divided by \(\sqrt\pi\). The soft upper component has a nonzero \(q^k\) term. A smooth compact \(\sigma_1\) pulse transfers this to a fixed band \(p\in[1,1.2]\). The first-order coefficient \(\beta\) has a strictly positive integral after a common phase is removed: \(j_k(px)>0\) on the shell \(1<x<2\), the pulse is positive, and the temporal cosine has fixed sign. The finite-pulse remainder divided by \(q^k\) is bounded by \(R\lambda^2\) as \(q\to0\), versus \(\beta|\lambda|\) for the first term. Thus the nonzero \(q^k\) term survives at sufficiently small nonzero drive without a floating-point sign assumption.

The exact ratio for the fixed hard functional relative to the square root of input moment on soft energies \(q\in[\eta,1/8]\) is an energy-dual norm. At the endpoint its square diverges as \(\log[(1/8)/\eta]\). Above threshold the ratio grows as \(\eta^{k+(1-r)/2}\). Normalized soft packets can have vanishing absolute hard-band output while defying this ratio bound. The pulse can be encoded by a smooth prescribed positive lapse with flat endpoints. No admissible dynamical Einstein source is established.

| Channel \(k\) | Failing moment \(r\) | Born coefficient \(\beta\) | Fitted squared-norm slope | Quadrature \(\beta^2\) |
|--:|--:|--:|--:|--:|
| 1 | 3 | \(2.1404093\times10^{-2}\) | \(4.581352011\times10^{-4}\) | \(4.581352008\times10^{-4}\) |
| 2 | 5 | \(4.0861714\times10^{-3}\) | \(1.669679685\times10^{-5}\) | \(1.669679683\times10^{-5}\) |
| 4 | 9 | \(1.5224592\times10^{-5}\) | \(2.317882053\times10^{-10}\) | \(2.317882051\times10^{-10}\) |

Gauss–Legendre orders 32, 48 and 72 refine all three integrals, with energy cutoffs down to \(2^{-40}\). Coefficients change by less than \(4.3\times10^{-10}\) relative between orders 32 and 72; slopes use the last four cutoffs and bracket the transition at \(r\pm1/2\). The computation validates the *Born* kernel and its dual scaling, not an all-orders simulation. The exact remainder bound is analytic.

## What this does and doesn't change

Threshold effects on homogeneous Sobolev norms have a substantial prior literature; for a closely related but static example see [Killip et al. on inverse-square Schrödinger operators](https://arxiv.org/abs/1503.02716). [Tresoldi's Einstein–massless Dirac reduction](https://arxiv.org/html/2611.03708v1#S2.E17) supplies related radial coupling conventions in a different setting. The present comparison uses known interpolation and the regular-center threshold profile in a distinct dynamical resource problem, with no priority claim.

The mean energy budget is now defensible for coherent states in this fixed-geometry family without an imposed positive floor. It is not an estimate of signed null stress, simultaneous two-ray reversal or self-consistent geometry. The next falsifiable test is whether **the local threshold constant and the two-sided energy-transfer bounds remain usable as optical depth grows**, or degrade in the near-horizon regime where collapse matters. A tuned zero mode would directly invalidate the local homogeneous step.
