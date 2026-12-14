# Ernest Flagship 01 | Checkpoint 175
## A zero-net fermionic pulse cannot leave a converging light ray expanding

**KISS.** A negative-stress pulse can briefly turn around an almost stationary light ray in the optical model. But when the entire pulse is counted, its positive and negative parts cancel, and the ray is converging again. A separate positive background can make the pulse leave *less* convergence than the background would by itself. That is not the same as leaving light rays expanding. This closes the tested free-pulse route to sustained reversal, not the larger collapse question.

### 1. Exact finite-interval obstruction

Normalize an affine tangent \(L\) and let \(R>0\) be the areal radius of its sphere, with \(h=R'/R\), \(\kappa=4\pi G\). In a spherically symmetric twist-free null congruence, the optical equation in the Einstein metric is \(h'=-h^2-\kappa T_{LL}\), where \(T_{LL}\) is the *effective total source* if spin/torsion is recast into a metric Einstein equation. Before any caustic, write \(T_{LL}=T_0+f\) with \(T_0\) a nonnegative-population model and \(f=F'\). Then for any finite interval,
\[
 h_b=h_a-\int_a^b h^2\,d\lambda-\kappa\int_a^b T_0\,d\lambda-\kappa[F(b)-F(a)] .
\]
The same sign argument holds with any background integral that is nonnegative and with additional shear squared in the budget. If the pulse starts and ends at equal primitive values, \(h_b\le h_a\), strictly unless both nonnegative integrals vanish. No initially converging ray can leave such an interval with \(h_b>0\). No small-\(G\) or prescribed affine baseline assumption is used for this identity, but its application needs an actual source with this signed integral *on the actual affine ray*. The same argument applies period by period if the anomalous affine integral is zero on every counted cycle, not if only a coordinate-time average vanishes.

For transient turnaround from \(h_a<0\), a necessary condition at \(t\) is
\[
 \kappa[F(a)-F(t)]>|h_a|+\kappa\int_a^t T_0\,d\lambda+\int_a^t h^2\,d\lambda .
\]
For CP174's *flat straight ingoing ray*, the anomalous Fourier measure has total variation bounded by \(A=0.0081m^4\) and gap at least \(2.15716m\), so the decaying primitive satisfies \(\sup |F|\le A/\omega_{\min}<0.003756m^3\). This is an upper limit on the available temporary kick after the early tail, not evidence that it is realized. A compact, smooth gapped Fourier density has all polynomial moments zero and all primitives rapidly decaying. For a general finite window retain the endpoint terms rather than silently setting them to zero. No physical affinely converging positive radius is needed on an infinite line.

### 2. Why a background comparison gives a different answer

For \(h_0=R_0'/R_0\) sourced by \(T_0\) alone, put \(\delta h=h-h_0\), \(W=R_0^2\). Then
\[
 (W\delta h)'=-W(\delta h^2+\kappa f),\qquad
 W'''=-4\kappa T_0 W'-2\kappa T_0'W .
\]
If the baseline is affine, \(W\) is quadratic. A complete smooth gapped pulse has zero linear weighted moment against that polynomial. A finite interval instead has a controlled residual plus the nonpositive quadratic focusing term. When the baseline is curved and \(f=g''\), \(\int fW=[g'W-gW']+\int g W''\); with \(H'=g\) the latter is \([HW'']-\int H W'''\). The signs are no longer protected in comparison to baseline. For smooth Fourier density, \(\|H\|_\infty\le A/\omega_{\min}^3\), yielding a bound by endpoint terms plus \((A/\omega_{\min}^3)\int(4\kappa T_0|W'|+2\kappa|T_0'|W)\) when \(T_0\ge0\) pointwise. For \(h_a=0\) and a fixed finite gate with \(g,g'\) zero at the ends, the surviving weak-coupling coefficient of \(\delta h_b/\kappa^2\) is \(2\int T_0g-\int (g')^2\). It allows either sign, even with \(T_0\ge0\). It never voids the separate inequality for the total \(h_b\).

\newpage
### 3. Exact-gapped prescribed comparison and attempted falsification

Use dimensionless Compton units, \(\bar\kappa=4\pi Gm^2\), \(g=C\cos(3.3\lambda)\,\mathrm{sinc}(0.09\lambda)^{12}\) and \(f=g''\), with \(C=0.0081/(3.3^2+4(0.09)^2)\). The support of the Fourier transform is outside \(|\omega|<2.22\). The even positive spectral probability of the sinc power has second moment \(4(0.09)^2\): it is a sum of 12 independent uniform distributions. Thus \(|f|\le0.0081\) and \(|g'|\le3.3C=0.00244726\) analytically. This waveform is algebraically decaying, not Schwartz; the proof only needs finite moments and exact endpoint derivatives. Use endpoints \(\pm 2\pi/0.09\), where \(g,g',f\) vanish, repeat at one and three multiples. Its cutoff affine moment residual is bounded by \(2|\int g|\) times squared initial affine slope; the bound on \(|\int_{-L}^L g|\) at the primary \(L\) is \(2.487\times10^{-12}\). No interpolation or smoothed cutoff was used to create a spurious low-frequency component. This is a prescribed test waveform scaled to the CP174 amplitude envelope, not a prepared fermion quantum state.

| Ingoing benchmark at \(\bar\kappa=0.1\) | Initial \(h\) | Peak \(h\) | Final \(h\) |
|:--|--:|--:|--:|
| Ordinary contraction, no background | −0.002 | −0.002 | −0.00277532 |
| Near marginal, no background | −0.000020 | +0.00022365 | −0.0000203503 |
| Initially parallel, no background | 0 | +0.00024367 | −0.000000293477 |
| Initially parallel, weak broad positive comparator | 0 | +0.00024311 | −0.00000128869 |
| Initially parallel, strong aligned positive comparator | 0 | +0.00023675 | −0.01227958 |

The weak Gaussian uses peak \(1.3233\times10^{-6}\) (the CP174 scalar reference scale, not its inferred waveform) with width 3. The intentionally strong positive Gaussian uses peak 0.12 and width 0.22. Against that latter background alone \(h_b=-0.01228119\), so the aligned pulse reduces convergence by \(1.607\times10^{-6}\). Reverse the phase and it increases convergence by \(3.592\times10^{-6}\). At \(\bar\kappa=0.001\) the relative \(\bar\kappa^{-2}\)-scaled change approaches the analytic coefficients \(+4.60365\times10^{-5}\) and \(-1.04731\times10^{-4}\), with numerical \(+4.64704\times10^{-5}\), \(-1.05699\times10^{-4}\). Removing the positive Gaussian gives the always-focusing coefficient \(-2.93471\times10^{-5}\). Exact finite budgets, independent integration by parts, time-step refinement and endpoint choices are recorded in the ZIP. Comparisons across endpoints include real extra propagation time, not mere numerical error; at fixed endpoint the signs are stable with steps halved.

### 4. What this does not establish

The finite-ray identity is standard optical evolution, not a new singularity theorem. The new checkpoint is its explicit normalization and falsification of this specific wash-through mechanism, including the counterexample to “always increases focusing relative to a positive background.” It does not solve the Einstein–Cartan initial-value problem, claim a state with those independent prescribed stresses, track an actual trapped sphere or prove anything after a caustic. It cannot exclude low frequencies generated by dynamical curvature or interactions, stress held in a finite region, or other matter models. The original flat spectral gap is not guaranteed when propagated in curved affine coordinates. A fresh branch should now test bound/confined or genuinely curved matter; any promising effect must include the binding source stress and show that recurrence, compensation or instability does not undo it.

**Primary context:** [Fewster & Galloway, weakened-energy singularity theorems](https://arxiv.org/abs/1012.6038), [Fewster & Kontou, index-form derivation](https://arxiv.org/abs/1907.13604). Neither paper is claimed contradicted. For the confinement pivot see [Finster, Smoller & Yau, Einstein–Dirac particlelike solutions](https://arxiv.org/abs/gr-qc/9801079).

**Reproduce:** OPENBLAS_NUM_THREADS=2 python verify.py (NumPy/SciPy). Inputs, prefit falsifiers, reference gates and all precision/refinement rows are in the companion ZIP. Refs #14; continues CP174, draft #194.
