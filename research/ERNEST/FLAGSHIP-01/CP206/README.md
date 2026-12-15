---
title: "CP206 | A full-spectrum bound on negative radial Dirac stress"
subtitle: "Flagship 01 · coherent turning, intermediate, and high-momentum sectors · Issue #14"
author: "Levario Ramirez"
date: "15 December 2026 UTC"
---

## KISS

Earlier bounds left a band of momenta untested. Waves in that band might have interfered with the other waves and evaded the bound. I kept all those cross terms in one calculation. In this exact flat-space model, the most negative stress averaged along either light ray still shrinks per unit wave energy, at least as fast as the inverse cube root of the angular index. The result covers all momenta in the same wavepacket. It does not prove positivity at finite angular index, or address a spacetime changing in response to the wave.

## 1. Statement

Work in the single-angular-index, positive-energy regular free-Dirac sector, with the spherical-mean normalization and radial modes in [CP205](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/blob/48cc59a9ffc42fe61494dadf22e4c3d72d4e3ca9/research/ERNEST/FLAGSHIP-01/CP205/README.md#2-a-regular-mode-envelope-that-includes-deep-decay). The null rays \(r=r_0\pm t\) stay in \([r_*,r^*]\subset(0,\infty)\) on the support of a fixed nonnegative \(g\in C_c^4\). Set \(k=|\kappa|\), \(L=k(k+1)\), \(\nu=k+1/2\), \(E_p=\sqrt{p^2+m^2}\) at fixed \(m\ge0\), \(F(p)=\sqrt{E_p}\alpha(p)\). Let \(H=\|F\|_2^2\) and \(P_\pm=\int g[-\operatorname{Im}(\bar W_\pm\dot W_\pm)]\,dt\).

**Theorem.** For all sufficiently large \(k\),
\[
 P_\pm\ \ge\ -C k^{-1/3} H .
\]
Both signs are bounded for the same input, with \(C\) independent of \(k\) and of the complex spectrum. There is **no spectral hole, lower edge, upper cutoff, or phase restriction**. This is a sufficient decay rate, not an optimal one. A time gate whose normalization grows with \(k\) is outside the uniform assertion.

## 2. Local split, single comparator

Let \(s(p,t)=1-L/(pr)^2\), and \(a=A k^{-2/3}\) for sufficiently large fixed \(A\). Choose a smooth nonincreasing \(f\) with \(f(x)=1\) for \(x\le1\) and \(f(x)=0\) for \(x\ge2\). Set \(\sigma_j=2^j a\) and select \(J\) with \(\sigma_J\) between two fixed, comparable small positive constants. Use the low cutoff \(f(s/a)\), the annuli \(f(s/\sigma_{j+1})-f(s/\sigma_j)\) for \(0\le j<J\), and the far cutoff \(1-f(s/\sigma_J)\). These add to one exactly. Each annular window has support \(\sigma_j\le s\le4\sigma_j\). The low window is precisely in the CP205 envelope class: its transition has \(pr-\nu\asymp_A k^{1/3}\), and its derivatives after changing variables to \((pr-\nu)/\nu^{1/3}\) are uniformly bounded through order five. The function there may depend on \(k\); the proof of CP205 uses only those uniform bounds and a fixed-width transition.

Keep the combined regular wave in the low window with phase \(E_p t\). In all other windows split into the two exact Hankel phases with instantaneous frequencies \(\lambda_f=E_p+p/w,\ \lambda_s=E_p-p/w\), \(w=(pr)^2(j_k^2+y_k^2)\). These are the CP204 quantities, using the [DLMF square series](https://dlmf.nist.gov/10.49.E18) and [Wronskian](https://dlmf.nist.gov/10.50.E1). Write each term as \(\int b_i(p,t)F(p)e^{-i\Phi_i(p,t)}dp\), including the time-dependent window in \(b_i\) and \(\dot\Phi_i=\lambda_i\); the low frequency is \(\lambda_L=E_p\).

Use **one** positive form
\[
 Q=\int g(t)\left|\sum_i\int \sqrt{\lambda_i(p,t)}\,b_i(p,t)F(p)e^{-i\Phi_i(p,t)}\,dp\right|^2\,dt .
\]
The pair error of \(P-Q\), before integration in \(t\), consists of the amplitude derivative and the frequency defect
\[
 \frac{(\sqrt{\lambda_i(p)}-\sqrt{\lambda_j(q)})^2}{2}\,\bar b_i(p)b_j(q)
 +\frac{i}{2}\big(\bar b_i(p)\dot b_j(q)-\dot{\bar b}_i(p)b_j(q)\big).
\]
There is a common unit-modulus phase factor (and \(g\)). The sign convention for the derivative term follows \(P=\operatorname{Re}\int g\,\bar W i\dot W\). No pair is discarded. The masks' time derivatives are part of the error estimate, not discarded boundary terms.

## 3. Comparable oscillatory annuli

For \(s\asymp\sigma\) on an annulus, \(p\asymp k\), \(w\asymp\sigma^{-1/2}\), and \(b_{f,s}\) and their \(h\)-th derivatives are bounded by \(C_h k^{-1/2}\sigma^{-1/4-h}\). These follow from the positive-series symbol estimates of [CP204 §2–3](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/blob/f00ce7170589820508a324f12f553d61728ca171/research/ERNEST/FLAGSHIP-01/CP204/README.md#2-exact-modulus-and-derivative-comparison); \(L\sigma^3\gtrsim A^3\). Both frequencies are comparable to \(k\) because these are small positive \(s\). At fixed \(t\) each shell covers \(O(k\sigma)\) in momentum; at fixed \(p\) its duration is \(O(\sigma)\). The same-branch \(p\)-derivatives of the frequencies have definite signs and magnitude \(\asymp\sigma^{-1/2}\) (use the slow reciprocal coordinate relationship in CP204), and their \(h\)-th time derivatives cost at most \(\sigma^{-h}\) relative to magnitude. These results apply on the interval joining the two momenta when their shells are comparable.

For comparable annuli of the same branch, \(\Delta=|p-q|\), hence the undifferentiated error is bounded by \(C[(k\sigma^{3/2})^{-1}+\Delta^2/(k^2\sigma^{3/2})]\). Four integrations by parts supply the factor \(\min(1,(\sqrt{\sigma}\Delta)^{-4})\): the gap is \(\gtrsim\sigma^{-1/2}\Delta\), inverse-gap derivatives cost \(\sigma^{-1}\) per derivative, and the other differentiated factors have the same cost. Time integration over \(O(\sigma)\), followed by the zeroth and second moments in \(\Delta\), gives Schur bound \(C[(k\sigma)^{-1}+(k\sigma)^{-2}]\).

For opposite branches the gap is \(\gtrsim k\sqrt{\sigma}\): \(p/w_p+q/w_q\asymp k\sqrt{\sigma}\) dominates \(|E_p-E_q|\lesssim k\sigma\) by choosing the common near-oscillatory ceiling sufficiently small. The absolute frequency defect, with both amplitudes, is \(O(\sqrt{\sigma})\); the derivative term is \(O(1/(k\sigma^{3/2}))\). Write \(K=k\sigma^{3/2}\gtrsim1\). The four integrations produce \(K^{-4}\). Multiply by the row volume \(k\sigma^2\); the two resulting bounds, divided by \((k\sigma)^{-1}\), are at most \(C[\sqrt{\sigma}/K^2+1/K^3]\). Thus the same bound holds. Comparable means the ratio of scales is bounded by a sufficiently large fixed constant, so each annulus has only finitely many such partners and constants are uniform.

## 4. Different-sized oscillatory annuli

Let \(\sigma\) be the smaller local scale and \(S\) the larger, with \(R=S/\sigma\) above the fixed comparable cutoff. At each fixed time both momenta are comparable to \(k\). Since \(w^{-1}\asymp\sqrt{s}\), the larger radial frequency \(\mu=q/w\asymp k\sqrt S\) dominates the smaller \(\asymp k\sqrt{\sigma}\) for sufficiently large fixed \(R\). The carrier difference is \(O(k S)\), smaller when the common ceiling is small. Thus the frequency gap for either branch pairing is \(\asymp k\sqrt S\), and \(h\)-th derivatives of the inverse gap cost \(C_h\sigma^{-h}\) relative to its reciprocal. The undifferentiated two error terms are bounded by
\[
 C\left[\sigma^{-1/4}S^{3/4}+(k\sigma^{5/4}S^{1/4})^{-1}\right].
\]
Here the frequency-average defect is \(O(k S)\) times the two amplitudes \(O(k^{-1}(\sigma S)^{-1/4})\). Each derivative costs at most \(\sigma^{-1}\), so four integrations gain \((k\sigma\sqrt S)^{-4}\).

The row volume is \(O(k\sigma S)\), whichever momentum is fixed. For example if the outer row variable is in the large-scale shell, the row's time duration is \(O(S)\), and at any such time the other momentum occupies \(O(k\sigma)\); with the smaller momentum held fixed these are interchanged. This row argument applies after integrating by parts, because the smooth cutoffs and their derivatives have the same supports. Thus relative to \((k\sigma)^{-1}\), the bounds are respectively
\[
 C\sigma^{1/2}K^{-2}R^{-1/4},\qquad CK^{-3}R^{-5/4},
 \quad K=k\sigma^{3/2}.
\]
Both powers of \(R\) are summable over dyadic \(S\); \(K\gtrsim1\). The sum over smaller scales is bounded by \(C/(ka)=O(k^{-1/3})\). This summation uses operator bounds, not orthogonality of the spectral inputs.

## 5. Joining to the genuinely regular low wave

For the low/low error use [CP205 §2–3](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/blob/48cc59a9ffc42fe61494dadf22e4c3d72d4e3ca9/research/ERNEST/FLAGSHIP-01/CP205/README.md#3-positive-comparison-and-the-small-crossing-time). In the mixed errors use \(b_L\) bounded by \(Ck^{-1/2}a^{-1/4}\mathcal W\), derivatives \(C_h a^{-h}\) times this, with \(\mathcal W=\exp[-c|pr-\nu|/k^{1/3}]\) (fixed \(A\) absorbed in constants). Uniformly, its effective \(t\) and \(p\) integrals are \(O(a)\) and \(O(ka)\), including \(p\) near zero. Multiplying \(\mathcal W\) by any fixed power of \(|pr-\nu|/k^{1/3}\) is handled by reducing \(c\).

For a comparable oscillatory scale \(S\asymp a\), take absolute values: \(|E_p-\lambda_j(q)|\lesssim k\sqrt a+|pr-\nu|\) and the frequency-defect denominator is \(\gtrsim k\) because \(q\) is in the annulus. The bounds of §4 at \(S\asymp a\) follow with the stated exponential weight and no IBP. The volume is \(ka^2\), and \(ka^{3/2}=A^{3/2}\) is fixed, so the Schur contribution is \(O(k^{-1/3})\).

For \(S/a\) larger than the fixed comparable cutoff, smoothly separate the low tail \(|pr-\nu|\ge c_1 k\sqrt S\), with fixed small \(c_1\). It is exponentially small even at the lowest \(S\gtrsim a\): the exponent is at least \(c k^{1/3}\). The other momentum ranges over \(O(k)\) and all prefactors have polynomial bounds, so absolute Schur suffices there. In the retained part \(|E_p-E_q|\le Ck S+C c_1 k\sqrt S\); choose \(c_1\) and the common oscillatory ceiling small enough that \(q/w\asymp k\sqrt S\) dominates. This gives the same gap \(k\sqrt S\) and derivative cost \(a^{-1}\) as the different-size calculation in §4. The additional cutoff's derivatives cost no more: its scale is \(k\sqrt{S}\) in \(pr\), while time derivatives of \(pr\) are \(O(k)\) where the cutoff varies. The row volume is now \(kaS\) by the same argument using the effective exponential integrals. Apply the summable §4 bounds with \(\sigma=a\). This covers low waves with massless \(p\downarrow0\) as well; the resonant far evanescent part was estimated rather than excluded.

## 6. Joining to the unbounded high-momentum tail

When both spectra being paired have a fixed local positive lower margin in \(s\), use CP204's fast \(p\) coordinate and slow \(u=k^2/p\) coordinate. At every overlap time the whole interpolation interval remains above this fixed margin. The changes here are smooth masks whose time derivatives are uniformly bounded on this region. Global bounds on its inputs are \(p\ge c k,\ u\le Ck\). For opposite branches at the same time, the local lower threshold \(Q_r=\sqrt L/(r\sqrt{1-s_{\min}})\) gives \(\lambda_s\le(1-\sqrt{s_{\min}})Q_r+O(k^{-1})\) by slow monotonicity, and \(\lambda_f\ge p\ge Q_r\); the gap remains at least \(c p\). The same-branch estimates in CP204 give \(O(k^{-1})\) for both; the opposite-branch error is also \(O(k^{-1})\) by CP204's two integrations and Hilbert--Schmidt estimate. Its added positive-comparator cross amplitude \(\sqrt{\lambda_f\lambda_s}\) obeys the same sum-of-frequency bound with its needed time derivatives. This applies to far/far and to the finitely many near or adjacent annuli with scale above any sufficiently small fixed threshold.

For the remaining small annuli against the far cutoff, the far fast frequency is separated from both near frequencies by \(c q\), and its far slow frequency by \(c k\). Indeed the near frequencies tend uniformly to \(\nu/r\) to within \(O(k\sqrt{\sigma})\), while both far branch edges are separated from \(\nu/r\) at the far cutoff's fixed lower margin by constants times \(k\): use \(\lambda_f\ge q\) and the slow monotone estimate just above. Take the small annulus criterion sufficiently small compared with that fixed margin. The low wave obeys the same mixed phase bounds after splitting off a far evanescent slow complement as in CP205, negligible exponentially; the fast gap holds on the entire low support.

The far amplitudes in the original momentum \(q\) are \(O(q^{-1/2})\) and \(O(kq^{-3/2})\), with uniformly controlled time derivatives. The near amplitudes are \(O(k^{-1/2}\sigma^{-1/4})\) with derivative costs \(\sigma^{-1}\); use \(\sigma=a\) and the exponential for the low wave. Bound the total cross-error amplitudes (including the positive term) by \(C k^{-1/2}\sigma^{-1/4}q^{1/2}\) (fast) and \(C k^{3/2}\sigma^{-1/4}q^{-3/2}\) (slow). The differentiated-amplitude term obeys this bound since \(\sigma^{-1}\lesssim k\). Four integrations, with gaps \(q\) or \(k\), and near-side duration \(O(\sigma)\) bound the kernels by \(Ck^{-1/2}\sigma^{-13/4}q^{-7/2}\) or \(Ck^{-5/2}\sigma^{-13/4}q^{-3/2}\). The near input spans \(O(k)\), and far momenta begin at \(q\gtrsim k\), so both Hilbert--Schmidt norms are \(O(k^{-3}\sigma^{-13/4})\). Sum the dyadic scales including \(\sigma=a\): \(O(k^{-5/6})\). The deep evanescent complement for the low/slow pair is negligible via the square-integrable \(q^{-3/2}\) tail, without requiring a gap there.

All component pairs are now controlled for the same \(Q\). At fixed \(k\) the low and finite annular comparators are bounded because their relevant inputs have bounded momentum support and their amplitudes have the stated bounds. The far comparator extends by the fixed-margin positive-square estimates of CP204. Its Hilbert-space sum with the finite pieces is also bounded. The stress form initially defined on compact smooth spectra extends in the energy norm, and the Schur and Hilbert--Schmidt bounds prove the theorem uniformly.

## 7. Numerical check and what remains

The replay directly integrates exact spherical Bessel modes and includes broad positive-energy superpositions from deep below turning through a high finite cap. It separately rebuilds the regular wave from a low mask and the two complex Hankel branches above that mask, checks equality, then constructs the single coherent comparator on the same inputs. It records the norm of its mixed terms, not just diagonal self terms. Across 20 broadband matrices (five angular indices 24 through 384, both ray signs and two masses), the maximum reconstruction error was 1.10e-17. The largest joint quadrature refinement discrepancy was 1.59e-9. The coherent comparator terms had matrix norms from 1.48e-4 to 2.93e-4 in these trials; simply removing them is not the tested method. The lowest sampled eigenvalue was -1.28e-5, and the largest full defect norm was 9.12e-5. This checks implementation and refinement; no numerical trial is required by the continuum proof. Numerical cutoffs and mask constants do not set the theorem's constants.

This closes the **flat-space, fixed-gate, single-angular-index, positive-energy** high-angular loophole. It neither proves pointwise or sharp-prefix positivity nor constrains pair-creation stress, changing metric, backreaction, or all material channels of stellar collapse. A mathematical next step is to test whether an energy-normalized deficit of this order is attainable; a physical next step is to identify which estimates persist under a demonstrably controlled curved radial evolution.

*Disclosure: AI-assisted derivation, computation and editing. No external validation or priority claim.*
