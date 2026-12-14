---
title: "Ernest Flagship 01 | CP171"
subtitle: "A finite reaction window separates a real sequence from its apparent excess"
date: "14 December 2026"
---

**KISS.** The same three-quanta outcome can come from a prompt reaction or from two reactions in sequence. Subtracting the dominant two-step contribution does not leave a standalone probability: even the two-step contribution has a smaller correction, and the two amplitudes can interfere. If the second reaction has to occur within a fixed overlap window, the leading two-step growth also changes. This makes a plane-wave pole unsuitable as a proxy for stress or conversion yield.

## 1. Finite causal ordered kernel

At CP170's physical pole write the two energy mismatches as \(\Delta_1,\Delta_2\) for \( \chi\chi\to f\bar f\) then \(\chi f\to\chi f\), with the intermediate fermion on its mass shell. Let \(\Sigma=\Delta_1+\Delta_2,\ \delta=(\Delta_2-\Delta_1)/2\). These are independent near the pole when final momenta are varied at fixed conserved spatial momentum: varying final CM radial momentum changes total energy, and changing the CM angle changes the intermediate on-shell mismatch. The replay's dimensionless local Jacobian determinant at \(m=1\) is \(0.29046045\). Thus in a finite window it makes sense to integrate both mismatches against a smooth packet/acceptance weight. This is not yet integrating the physical, normalized CP167 input states.

Use mean interaction time \(t\) and separation \(\tau=t_2-t_1>0\). The causal pole proxy \(K_T\) is the two-dimensional Fourier transform, with the positive sign in the exponential, of
\[
F_T(t,\tau)=\mathbf1_{\tau>0}\,
  g_1((t-\tau/2)/T)g_2((t+\tau/2)/T).
\]
Its vertex and spin coefficients are represented by local constants near the pole. Let \(P_T(\Sigma,\delta)=\widehat h_T(\Sigma)b(\delta)\) be a smooth prompt comparator with \(h_T(t)=h(t/T)\) and \(b\) smooth in the relative detuning. Use \(\int d\Sigma\,d\delta/(2\pi)^2\) and spectral acceptance \(w_s(\Sigma)w_d(\delta)\), positive near the pole. The example takes both weights Gaussian, centered and unit at zero; their widths are kept fixed as \(T\) changes. The weights are not a lifetime or imaginary mass inserted into the intermediate propagator.

## 2. Why subtracting \(T^2\) does not isolate prompt probability

On the full frequency plane, Parseval gives \(\|K_T\|^2=T^2 A\), \(A=\int_{s_1<s_2}|g_1(s_1)g_2(s_2)|^2ds_1ds_2\). A smooth nonzero acceptance retains this leading law by scaling both detunings. For real compact smooth envelopes or the explicit Gaussian case,
\[
\|K_T\|^2_w=T^2 A-T\,B+O(1),\qquad
B=\int |g_1(s)g_2(s)|^2ds\ \int_0^\infty u\,c_d(u)du,\qquad
c_d(u)=\int\frac{d\delta}{2\pi}e^{i\delta u}w_d(\delta).
\]
For Gaussian \(w_d=\exp[-\delta^2/(2\sigma_d^2)]\) the last integral is \(1/(\sigma_d\sqrt{2\pi})\). To see it, the relative-frequency loss equals half the integrated Gaussian-kernel weighted square \(|F_T(t,\tau)-F_T(t,\tau')|^2\). Same-side differences have a smooth derivative and give \(O(1)\); the two opposite sides of the ordering boundary see the jump \(g_1g_2\) at \(\tau=0\), giving the term proportional to \(T\). The Gaussian filter in \(\Sigma\) changes it only at \(O(1)\), by \(1-w_s\le C\Sigma^2\) and the bound on \(\|\partial_tF_T\|^2\).

Independently, \(\|P_T\|_w^2=T D+o(T)\), where \(D=\int|h|^2ds\,\int w_d|b|^2d\delta/(2\pi)\). The overlap begins at
\[
\langle P_T,K_T\rangle_w =
T\,\Big(\int \bar h\,g_1g_2\,ds\Big)
   \int_0^\infty du\int\frac{d\delta}{2\pi}e^{i\delta u}w_d(\delta)\bar b(\delta)+o(T).
\]
This follows by the time correlation kernel in \(t\) and the integrable relative-time inverse transform (Gaussian benchmark, or sufficiently smooth rapidly decaying spectral windows). It generally does not vanish. Phase, accepted bands and finite overlap matter; the coefficient of \(T\) in the total weight is not a probability for a prompt physical channel. With compact disjoint gates the ordered term is exactly zero if the second gate is earlier, and its leading coefficient is the product of the two isolated gate norms if correctly ordered; the local overlap terms vanish in both cases.

## 3. Check by Gaussian quadrature, and a spatial-overlap falsifier

For \(g_1=g_2=e^{-s^2/2}\), \(h=e^{-s^2}\), \(\sigma_s=0.85,\sigma_d=0.70,\ b=e^{-\delta^2/(2(1.05)^2)}\), exact Gaussian integration and an independent half-plane quadrature agree. The leading \(T^2\) coefficient is \(\pi/2\). The pure sequential linear residual is \(-0.714286T\); the prompt integral contributes \(0.254662T\), and the overlap contributes \(0.626657T\) before the factor of two and relative phase. Taking amplitudes \(K_T+P_T\) or \(K_T-P_T\) gives respective residual coefficients \(+0.793691\) and \(-1.712937\). These are **weights with the leading sequential term removed**, and the full positive weights remain positive. These phases are diagnostic, not a calculation of the actual torsion relative phase across phase space.

Now multiply the causal relative-time integrand by a fixed envelope \(\exp[-\tau^2/(2\tau_c^2)]\) to represent limited spatial overlap for a propagating intermediate particle. This is an explicit model, not a derivation of the true finite packet propagation. At fixed \(\tau_c\), use the relative-time dominated convergence limit: \(\|K_T\|_w^2\) is now \(O(T)\), with positive linear coefficient for the coincident Gaussian gates. If instead \(\tau_c\propto T\), the quadratic law survives with a different coefficient. At \(T=500\), the standardized sequential weights are \(392340.45\) (unlimited overlap), \(1268.45\) (fixed \(\tau_c=3\)) and \(130541.00\) (\(\tau_c=T/2\)). The units and normalization are benchmark choices. At large \(T\), actual probabilities would need weak coupling or a unitary treatment; these numbers are not event probabilities.

**Replay:** \texttt{OPENBLAS\_NUM\_THREADS=1 python verify.py > replay.json} (NumPy, SciPy). **Next:** propagate the real CP170 intermediate packet and form the conditional overlap with the third scalar pulse, then compute a conserved energy ledger and the complete timelike-region null stress. No sign or collapse claim from the finite-time benchmark.

**Primary comparison:** [King and Ruhl, arXiv:1303.1356](https://arxiv.org/abs/1303.1356), [Dinu and Torgrimsson, arXiv:1711.04344](https://arxiv.org/abs/1711.04344), and [King and Fedotov, arXiv:1801.07300](https://arxiv.org/abs/1801.07300) on analogous one-step, two-step and interference terms in a different strong-field QED process.
