---
title: "Ernest Flagship 01 · CP054"
subtitle: "Closing the late-time loophole for compact weak-gravity pulses"
---

**Result.** Allowing unlimited time does not make this first-order mechanism large enough. For the fixed CP049 radial spinor envelopes, an ordinary spherical massless scalar with compact support half-width at most 6, and a metric perturbation of at most 5% in the specified gauge, the complete continuum Born amplitude is at most about **0.163**, below the 0.248 benchmark. This does not settle nonlinear gravity, different incoming spinor states, or stellar collapse.

## 1. Why late time cannot accumulate freely

For the regular reflected scalar $\chi=f(t+r)-f(t-r)$, the distant pulse lives entirely at $r\ge |t|-W$ when $|t|>W$. Its interior lapse is spatially constant. That constant multiplies the free Hamiltonian $H_0$, which has no matrix element between disjoint free spectral bands. Subtract it exactly: only spinor tails exterior to the shell can transfer amplitude. The remaining lapse and radial metric terms are bounded by $K(t)$ and $K(t)/2$ respectively. The metric-strength fraction is bounded by $w(t)\le\min(1,W/(|t|-W))$ when the denominator is positive.

The high and low radial momentum envelopes are smooth with all derivatives zero at their endpoints. For the massive Dirac probe, $E(p)=\sqrt{1+p^2}$ and the maximum group speed $p/E$ is smaller than the scalar shell speed. The oscillatory radial integral has phase derivative of magnitude at least $r-v_{\max}|t|$ in the exterior. Repeated integration by parts then bounds each spinor component and its derivative; it also retains the lower radial component's sinc term. The applicable exterior $L^2$ identity is
\[
\left\|(r-v_{\max}|t|)^{-d}\right\|_{r\ge a}
 = \frac{(a-v_{\max}|t|)^{1/2-d}}{\sqrt{2d-1}}.
\]
Cauchy–Schwarz on the two exterior mode triples bounds the instantaneous transfer. Integrate monotone bounds against $w(t)$ and close the remaining tail analytically. At $T=128$ a single-block tail ratio is 1.0872; a shorter partition reduces it to 0.82016, including the contribution beyond $|t|=512$. A trial splitting at $T=72$ was too loose to conclude anything. Direct exterior-norm checks at five times and two resolutions stayed below their analytic comparison bounds; the code retains the raw control table.

## 2. Bridge the box rather than assume its limit

The finite-box momentum sum is a trapezoid rule for a compact continuum envelope, with a known normalization change. Poisson summation represents the difference by nonzero radial image phases $2kRp$. For $r\le R$ and $|t|\le T$, every image phase derivative obeys
\[
 |\Phi_k'|\ge |k|(R-Tv_{\max}).
\]
The same derivative recursion bounds the images, summed with $2\zeta(d)$. Sinc is handled as the average of $\cos(upr)$ over $0\le u\le1$, including at the origin. Interval arithmetic encloses the momentum derivative inputs and lower normalization integral on 1,536 panels in each momentum band. No continuum limit was inferred from agreement alone. Direct continuum quadrature separately cross-checks the kernel, and its omitted exterior radial part has an analytic allowance. Analytic time, radius, and phase grid margins follow CP053. The final floating-point sums and plotted margins do not constitute an end-to-end directed-roundoff certificate.

## 3. All-time budget

All contributions below are allowances on $|c|/(GK_{\rm peak})$. The signed finite-window phase maximum is evaluated before adding absolute tail allowances; phase alignment between error terms is not assumed favorable or unfavorable.

| Intermediate radial box | Finite window | Momentum aliases | Exterior radius | Late time | Final amplitude at 5% |
|:-----------------------:|--------------:|-----------------:|----------------:|----------:|----------------------:|
| $R=300$ | 2.22190 | 0.78066 | 0.000176 | 0.82016 | 0.19115 |
| $R=360$ | 2.05301 | 0.37646 | 0.000029 | 0.82016 | 0.16249 |

Both rows split at $|t|=128$ and bound the same continuum result. The larger box used a finer radial/time grid. The maximum discrepancy in the 32 independently quadrature-evaluated continuum versus finite-box kernel controls was $1.39\times10^{-8}$; the analytic bridge, not that observed discrepancy, supplies the table's allowance. The looser one-block construction for $R=360$ also stays below the threshold (about 0.207).

Here the bound is for the **absolute projection amplitude** onto the chosen high envelope from the chosen low one, at first order in $G$. CP049 requires $\sqrt{0.061513}\simeq0.2480$ and a suitable phase in its two-envelope construction. A different state could use different interference terms. Nor does this bound include higher orders in metric strength, self-gravitating backreaction of the spinors, or noncompact scalar driving. The wave support is bounded relative to the chosen free probe focus. The result is a reason to stop extending this *linear* compact-pulse route, not to rule out all collapse reversal.

## Reproduce

Use Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0, SymPy and mpmath. Set OPENBLAS_NUM_THREADS=1. Run tail.py, interval_constants.py 1536, bridge.py, finite_box.py, tight.py, control.py and combine.py. DERIVATION.md gives the inequalities; raw CSVs and interval inputs are included. Primary context: [Ventrella and Choptuik’s spherical Dirac system](https://arxiv.org/html/gr-qc/0304007v2) and [Finster et al. on massive Dirac propagation](https://arxiv.org/abs/gr-qc/0107094). The latter studies a different geometry; its rates are not used in the bound. Related to [Issue #14](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/issues/14).
