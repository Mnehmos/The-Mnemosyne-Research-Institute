# Ernest Flagship 01 · CP181 · Finite time windows retain the central obstruction
**December 14, 2026 UTC · Refs #14**

**KISS.** The earlier test used a Gaussian, which gives some weight to arbitrarily distant times. It did not need that tail. A sampler that is exactly zero outside a finite interval still bounds the entire ordinary electron sector, including unbound modes. At RMS duration \(2\hbar/(mc^2)\), the new certified cap is below **0.802%** of the fluid’s central null stress in the stronger static model, and **1.447%** in the weaker model. This is still a fixed-center result, not what an infalling light ray experiences.

## 1. Remove the Gaussian assumption without changing the stellar model

Use the two fixed spherical TOV backgrounds from [CP179](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/200), their certified lower fluid densities, and the [CP180](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/201) central spectral estimate. Its per-parity local spectral measure \(\nu_\pm\) includes the ordinary positive-frequency discrete and continuous spectra, has support \(e=\omega/\alpha_0\ge1\) in the center’s proper-time frequency, and satisfies \(\nu_\pm([1,B])\le8B^3\). Magnetic multiplicity in the central contraction is already \(C=1/(2\pi)\). Fix one ordinary electron sector, rotation-invariant occupations, and positive-frequency reference without including the vacuum stress. Fermionic occupation \(0\le\gamma\le I\) is the only state resource restriction in the lower bound.

Let \(f\) be real, even, compactly supported with \(\|f\|_2=1\); the physical sampler is \(f^2\), not \(f\). Take \(g=\widehat f\) using the unitary transform. It is real and even. The product \(g(e-t)g(e'-t)\) is symmetric about \((e+e')/2\); Plancherel gives its integral as the transfer multiplier \(\widehat{f^2}(e-e')\), with the latter transform unnormalized. Consequently the centered kernel again factorizes as
\[
 \frac C3\int (4t\pm1)g(e-t)g(e'-t)\,dt .
\]
The elementary midpoint Fourier identity is related to the one used in the Dirac energy-density QEI of [Fewster–Mistry](https://arxiv.org/abs/gr-qc/0307098). The present extra inputs are the center's partial-wave restriction, the positive-frequency gap, and the explicit stellar spectral cap; the observable here is the null contraction, not that paper's ordinary energy density.

Keep the positive feature contribution and bound the possible deficit by the trace of features \(t<c_\pm=\mp1/4\). Put \(\delta=1-c_\pm\); then, interchanging nonnegative integrals,
\[
 \begin{aligned}
 {\rm deficit}_\pm
 &\le \tfrac{4C}{3}\int_\delta^\infty |g(x)|^2
             \int_{1}^{x+c_\pm}(x+c_\pm-e)\,d\nu_\pm(e)\,dx\\
 &\le \tfrac{8C}{3}\int_\delta^\infty |g(x)|^2 [(x+c_\pm)^4-1]\,dx .
 \end{aligned}
\]
The second line uses \(\int_1^r\nu_\pm([1,z])dz\le 2(r^4-1)\). It does not replace the actual spectrum by a flat density or drop the continuum. For any integer \(N\ge2\) with \(f\in H^N\), put
\[
 K(c,N)=\sup_{x\ge1-c}\frac{(x+c)^4-1}{x^{2N}} .
\]
Evenness and Parseval now give \({\rm deficit}_\pm\le(4C/3)K(c_\pm,N)\|f^{(N)}\|_2^2\). In particular \(H^2\) of the switching amplitude suffices for this sector's finite lower mean bound; this is not a sharp regularity result. The estimate covers the positive-energy continuum from CP180 uniformly and makes no assertion about what happens without a time window.

\newpage
## 2. Exact compact-window certificates

Take \(f(t)=p_k(t/T)/\sqrt{T J_k}\) on \([-T,T]\) and zero outside, where \(p_k(u)=(1-u^2)^k\), \(J_k=\int_{-1}^{1}p_k^2\) and \(k\ge3\). Then \(\sigma^2=T^2/(4k+3)\) is the variance of \(f^2\), and \(\|f^{(N)}\|^2=T^{-2N}\int_{-1}^1|p_k^{(N)}|^2/J_k\) for \(N\le k\); lower derivatives vanish at the endpoints, so the weak derivative has no boundary delta in these orders. These are exactly compact, \(C^{k-1}\) amplitudes. If \(C^\infty\) is desired, even compact mollification, followed by normalization, converges in the tested \(H^N\) norms; strict margins persist with arbitrarily small changes in support and RMS width. The table uses the polynomial windows themselves.

The bound on \(K\) is also rational. With \(y=\delta/x\in[0,1]\), the ratio is the polynomial
\[
 \delta^{-2N}y^{2N-4}\big[(\delta+c\,y)^4-y^4\big].
\]
On each dyadic subinterval the maximum Bernstein coefficient is an upper bound by convexity; de Casteljau subdivision to depth nine yields the reported bounds. Evaluate all derivative integrals exactly as polynomial moments, use \(4C/3=2/(3\pi)<2/9\), and divide by the outward-rounded lower fluid densities. No oscillatory quadrature or modeled ultraviolet truncation is used. For comparison, the same method applied to Gaussian sampling of the same RMS width uses \(\int x^{2N}|\widehat f(x)|^2dx=(2N-1)!!/(4\sigma^2)^N\). Its rougher result at a given width does not mean the true Gaussian optimum is worse.

| RMS width \(\sigma\) | Tested compact \(k\) | Compact cap, weak / strong | Gaussian cap by same method, weak / strong |
|:--|--:|--:|--:|
| 1.00 | 6 | 456.409% / 253.008% | 502.680% / 278.658% |
| 1.25 | 6 | 116.240% / 64.437% | 137.512% / 76.229% |
| 1.50 | 6 | 30.329% / 16.813% | 42.169% / 23.376% |
| 2.00 | 8 | 1.447% / 0.802% | 3.124% / 1.732% |
| 2.50 | 10 | 0.03784% / 0.02098% | 0.15237% / 0.08447% |

Units \(\hbar/(mc^2)\); \(Gm^2=0.01\) as in the benchmark, and caps are fractions of positive fluid null stress expressed as percentages. Width 2 uses support \([-\sqrt{140},+\sqrt{140}]\) in those same units; width is **not** half-support. Above 100% means inconclusive, not that cancellation was attained. The stronger profile at width 1.25 is already excluded by both comparators using this proof, even though the previous Gaussian approximation to the trace cap was inconclusive there. These coefficients describe this upper certificate, not optimized states or an optimized window family.

**What remains:** no antiparticle occupations, pair coherences, renormalized vacuum stress, nonspherical sources, evolving metrics, or null-geodesic averages. Exponential Gaussian decay was not assumed for these windows. The next test should change the sampled trajectory or resolve the radius dependence, not claim state-independent collapse obstruction from a center worldline. [Fewster–Verch](https://arxiv.org/abs/math-ph/0105027) gives related timelike Dirac energy-density inequalities, not a finite null-ray bound for the problem here.

**Replay:** `python verify.py` uses only Python’s standard library and exact rational arithmetic. It reports all sampled widths and shape orders and the separately evaluated equal-width Gaussian comparison.
