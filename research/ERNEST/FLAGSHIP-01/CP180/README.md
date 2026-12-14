# Ernest Flagship 01 · CP180 · The positive-energy continuum under time averaging
**December 14, 2026 UTC · Refs #14**

**KISS.** Could unbound electrons overturn the bound-state result? In these fixed stellar models, not if the reading is averaged long enough at the center. Including the whole ordinary positive-energy continuum, the stronger model’s maximum negative contribution is below **1.324%** of the positive fluid stress for a Gaussian time width of \(2\hbar/(mc^2)\). The bound does not need a particle or energy cap. It excludes positron occupations, pair interference, vacuum stress, and changing geometry. It is not a collapse theorem.

## 1. Carry the central bound into the continuum

Use the two certified [CP179](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/200) static spherical neutral TOV backgrounds. Set \(m=\hbar=c=1\), central lapse \(\alpha_0\), and local central frequency \(e=\omega/\alpha_0\). Time is proper time at the center. One species means one ordinary positive-frequency **electron** sector, in a rotationally invariant occupation state relative to the fixed static vacuum; no antiparticles, anomalous covariances or reference-vacuum stress. At the center only the two \(\kappa=\pm1\) radial partial waves survive; rotational symmetry removes the flux and higher angular-momentum interference, and parity removes opposite-parity terms in the rotationally scalar stress. CP177’s coefficient is \(C=1/(2\pi)\) including each magnetic doublet.

Put a radial wall at \(L>R\) with separated self-adjoint condition \(g(L)=0\). The regular origin gives zero \(gh\) there also. The identity \((gh)'=a[(1+\omega/\alpha)h^2+(1-\omega/\alpha)g^2]\) excludes nonzero positive modes with \(0<\omega\le\alpha_0\), because the integrand would be nonnegative and its integral would then have to vanish. Let \(F_0\) be the leading center component divided by \(r\), in the optical Hilbert normalization \(\int(a/\alpha)(|g|^2+|h|^2)\,dr=1\). For \(1\le e\le B\), apply the CP178 Volterra/log-slope comparison with \(K=a(1)^2(B^2-1)\) on \(r\le1/B\). Here \(a(1)<1.01\), \(\alpha(1)/\alpha_0<1.01\) follow from the certified TOV density brackets and TOV lapse inequality. Since \(\sqrt K/B<\pi/2\), \(F/F_0\ge j_0(\sqrt K r)\ge2/\pi\) (orient the sign of the real mode first). A test vector equal to \(r\) in the dominant radial component on \([0,1/B]\) gives, in each parity, by Bessel,
\[
 \nu_{L,\pm}([1,B])=\sum_{1\le e_j\le B}|F_{0j}|^2/\alpha_0
 \le (3\pi^2/4)(\alpha(1)/\alpha_0)B^3 < 8B^3 .
\]
This bound is uniform in the artificial wall radius.

**Why this controls a continuum spectral measure.** Put the same wall condition on both sides so the half-line operator is the direct sum of interior and exterior operators at the wall, all acting on one optical Hilbert space. The regular origin is limit-point for the radial Dirac channels in use (the second solution has a nonintegrable component); infinity is also limit-point for the bounded asymptotic metric and potential. On the compact radial operator core these direct sums agree with the full radial operator for large \(L\). Strong resolvent convergence follows from agreement on a common core for the limit and the uniform nonreal resolvent norm. For a compact-energy band choose the positive dominant test function above on a sufficiently small ball. The overlap with a regular radial solution of unit \(F_0\) is a continuous scalar \(k_f(e)\) bounded away from zero on that band. For the finite-wall spectral measure of \(f\), dividing by \(\alpha_0|k_f|^2\) recovers precisely the center measure \(\nu_{L,\pm}\). Test with compact continuous functions to pass this identity through strong resolvent convergence. On overlapping energy bands these measures agree by construction. For any other compact radial probes, their spectral cross measures factor through the same regular solutions locally, with \(\alpha_0 k_h^*k_g\,d\nu_\pm\); this factorization follows first in the finite box and then by the same convergence. Thus the continued measure includes the center's unbound-mode contribution, not just gap eigenvalues. No spurious exterior-wall modes enter a compact probe in the interior. The gap \(e\ge1\) for positive modes and the polynomial prefix estimate \(\nu_\pm([1,B])\le8B^3\) pass to the limit with continuous cutoffs. This is a moment estimate on a local spectral measure, not a pointwise norm resolvent estimate. See [Brunnhuber et al., radial Dirac spectral transformations](https://arxiv.org/abs/1305.3099) for the spectral setting.

\newpage
## 2. The negative Gaussian feature is separated from the spectrum

Use a centered proper-time Gaussian of standard deviation \(\sigma\). An energy pair has transfer multiplier \(G(e-e')=\exp[-\sigma^2(e-e')^2/2]\). Remove the radial amplitude into \(d\nu_\pm\). The remaining center stress kernel \(C[4(e+e')/2\pm1]G/3\) factorizes exactly as
\[
 (C/3)\int_{\mathbb R} (4t\pm1)\,g(e-t)g(e'-t)\,dt,\qquad
 g(x)=(2\sigma^2/\pi)^{1/4}e^{-\sigma^2 x^2}.
\]
The negative features \(t<c_\pm=\mp1/4\) are separated from the positive spectrum \(e\ge1\) by \(\delta_\pm=1-c_\pm=1\pm1/4\). For any fermionic occupation \(0\le\gamma\le I\), the negative expectation is no greater in magnitude than the trace of those negative features:
\[
 D_\pm\le (C/3)\int F_\sigma(e-c_\pm)\,d\nu_\pm(e),\qquad
 F_\sigma(d)=4\sqrt{2/\pi}\,\sigma\int_0^\infty y\,e^{-2\sigma^2(d+y)^2}dy .
\]
The positive features stay positive and can be discarded only for this lower bound. The proof first holds for finite occupation on spectral bands; the negative trace is finite on the full spectrum. Increasing positive-feature regions then gives the extended lower form wherever the mean is defined. It makes no uniform upper-bound or variance claim.

For a compact quantitative certificate, \((d+y)^2\ge d^2+2dy\) gives \(F_\sigma(d)\le \exp[-2\sigma^2d^2]/(4\sigma^3d^2)\), where \(\sqrt{2/\pi}<1\) has been used. Write \(b=4\sigma^2\delta_\pm\) and majorize the remaining dependence on \(e\) by the decreasing exponential \(e^{-b(e-1)}\), taking \(d^2\ge\delta_\pm^2\). Integrating against \(\nu_\pm\) using the cubic cumulative bound, or integrating by parts, adds the factor \(8(1+3/b+6/b^2+6/b^3)\). We also use \(C/3<1/18\). Thus the lower ceiling follows from positive rational functions times \(e^{-2\sigma^2\delta_\pm^2}\), with that exponential upper-bounded by the reciprocal of a finite positive Taylor sum. The table uses the CP179 certified **lower** fluid densities and \(Gm^2=0.01\). Percentages are rounded out; for above-unit entries the proof merely fails to exclude cancellation.

| Proper time width \(\sigma\) in \(\hbar/(mc^2)\) | Weak benchmark: deficit / fluid | Strong benchmark: deficit / fluid |
|:--|--:|--:|
| 1.25 | 233.786% | 129.598% |
| 1.50 | 50.097% | 27.771% |
| 2.00 | 2.388% | 1.324% |
| 2.50 | 0.0885% | 0.0491% |
| 3.00 | 0.00221% | 0.00123% |

**Cross-check.** In flat space the exact center spectral densities per \(de\) are \(\sqrt{e^2-1}(e\mp1)/\pi\) for the respective \(\pm\) channels. The code compares their feature integrals against reflecting boxes of radii 18, 36 and 72, using \(j_0\) or \(j_1\) zeros and exact mode norm formulas. The large box agrees within \(3\times10^{-13}\) on those tested flat traces. That numerical control is not the stellar proof; the stellar continuum bound uses strong resolvent convergence and Bessel. [Fewster–Verch](https://arxiv.org/abs/math-ph/0105027) and [Dawson–Fewster](https://arxiv.org/abs/gr-qc/0604106) supply related timelike Dirac energy-density QEIs, not this spherical-sector null comparison.

**Scope of obstruction.** This is a fixed-center, fixed-metric test and a Gaussian with infinite support, not an integral along a finite ingoing null trajectory, a pointwise limit, or an expanding geometry. Do not infer the same exponential for compactly supported windows or for evolving spectra. Spherical anisotropy away from center, antiparticles, pair coherences, finite-affine focusing and semiclassical backreaction all remain separate. No dynamical stability or collapse reversal is inferred. A useful next test is compact switching bounds and a small-radius observable that a radial light ray actually samples.

**Replay:** `OPENBLAS_NUM_THREADS=2 python verify.py` (SciPy for flat spectral controls; the printed benchmark upper bounds use exact rational arithmetic).
