---
title: "Ernest Flagship 01 · CP055"
subtitle: "Higher-order probe evolution does not rescue the tested pulses"
---

**Result.** Solving the probe evolution beyond first order did not materially increase the interference. At nominal 5% peak metric scale, the optimized pulse generated amplitude **0.01803**, compared with 0.01757 at first order and 0.2480 needed for the earlier two-envelope construction. The finest alternate prescribed metric gave 0.01754. These calculations test two specified waveforms in an external field, not nonlinear stellar collapse.

## 1. What was held fixed

The sources are the width-2 scalar bump from CP052 and the width-4 optimized waveform from CP053. Both use regular incoming-then-reflected massless scalar data and the same fixed Dirac envelopes. Spherical radial Dirac modes include intermediate momenta outside both test bands and both signs of the free energy. The primary Hamiltonian is Hermitian, with weak perturbation
\[
 V=\tfrac12\{A-B,D\}+A M_\Omega,\qquad
 D(g,h)=(-h',g'),\quad M_\Omega=\sigma_z-\sigma_x/r .
\]
The geometry is prescribed. We solve this Hamiltonian exactly in time to numerical tolerance without truncating the probe's response as a series. A distinct kinematic metric with $\alpha=e^{GA}$ and $a=(1-2GB)^{-1/2}$ shares the first-order metric and supplies a check on higher-order dependence, not the coupled Einstein–matter correction. The primary $\epsilon=G K_{\rm peak}$ scale was also checked by independent central-density quadrature.

## 2. A remainder bound that follows the actual input state

Let $W_I$ be the interaction-picture perturbation divided by $K_{\rm peak}$. Independently integrate the Dyson vectors $u_j'=-iW_Iu_{j-1}$ from the low-band input. In this finite Hermitian model, unitarity and variation of constants give
\[
 \left\|y_\epsilon(t)-\sum_{j=0}^k\epsilon^j u_j(t)\right\|
 \le |\epsilon|^{k+1}\int_{-T}^{t}\|W_I(s)u_k(s)\|\,ds .
\]
We integrated the right-hand side alongside the probe. This inequality is exact for the finite model; the displayed integrals are numerical, not directed-interval certificates. It bounds projected errors using the evolved input rather than the worst possible initial state.

| Nominal 5% metric | Largest exact amplitude tested | Largest kinematic-completion amplitude | Largest bound after first term | After second |
|:----------------- | -----------------------------:| -------------------------------------:| -------------------------------:|------------:|
| Width-2 bump | 0.01290 | 0.01268 | 0.06319 | 0.02007 |
| Width-4 waveform | 0.01803 | 0.01755 | 0.14194 | 0.04475 |

Eleven joint comparisons vary box, time window, momentum cutoff, radial quadrature, and time tolerance. For the width-4 waveform at $R=152,T=40$, raising the momentum cutoff from 3.2 to 4 changed the exact amplitude from 0.018017 to 0.018025. The full benchmark high-band weight at the finest setting was only 0.07746%; its fixed coherent envelope accounted for 0.03249%. Corrections changed the complex phase noticeably, but hardly increased its magnitude. At nominal 10% the largest amplitude tested was still below 0.0374; this is a comparator, not an extension of the weak-field theorem. Positive and negative epsilon controls refer to the perturbation parameter, not negative-mass matter.

## 3. Controls and the wider stress check

- Restoring the time-integrated center-lapse phase made the two evolutions agree to $6.7\times10^{-12}$ in state norm. Direct evolution's largest norm drift was $7.3\times10^{-11}$. Independent unitary Cayley midpoint calculations converged at second order toward the direct complex amplitude, and a constant spatial lapse produced exactly zero transfer.
- Resolving the second Dyson term by intermediate channels, the summed complex coefficients matched to $2.4\times10^{-8}$. The largest contributions used positive-energy intermediate states. The negative-energy contribution to the second amplitude coefficient was below 0.00383 in the two matching tests; this is not a particle-production calculation.
- Full local Dirac stress was reconstructed on a separate positive prescribed metric. Over the scanned times $[-4,5]$ and radii $[.05,1.5]$, neither profile showed a sampled simultaneous negative radial null stress, even before adding the scalar's positive null terms. The finest combined minima of the larger projection were 0.01157 and 0.01379. The corresponding stress-trace residuals were at most $3.52\times10^{-4}$ and $1.06\times10^{-4}$. The scalar in this diagnostic is the flat driver evaluated in that frame, not a conserved second-order curved solution.

This is not an all-time higher-order bound or a uniform bound over arbitrary compact pulses. It does justify retiring further weak prescribed-pulse tuning for these benchmarks. Next: test exact spherical constraints and matter admissibility on stronger, initially untrapped slices rather than inserting a desired collapse outcome.

## Reproduce

Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0; set OPENBLAS_NUM_THREADS=1. Run probe.py with coarse, refine and independent, followed by controls.py, stress_probe.py, cap_control.py and summary.py. See DERIVATION.md for signs, clock, and error bounds. Primary context: [Ventrella–Choptuik’s spherical Dirac system](https://arxiv.org/html/gr-qc/0304007v2) and [Blanes et al. on unitary time-dependent evolution](https://arxiv.org/abs/0810.5488). Related to [Issue 14](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/issues/14).
