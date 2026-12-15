---
title: "CP218 | The Schwarzschild stress bound extends to a doubly exponential energy floor"
author: Levario Ramirez
---

## Plain-language result

The earlier proof covered waves near the photon-sphere barrier. The new calculation also covers much lower energies. On a fixed observation window outside a black hole, these waves have already tunneled into a region where their amplitudes are exponentially small. That suppression beats the cost of adding coherent waves down to an extremely small positive energy floor. **An exactly absent floor is not covered.** The result concerns free massless fermions on a fixed Schwarzschild exterior, not a self-gravitating star or a collapse reversal.

## 1. Statement

Use the conventions of [Cho, Eq. (14)](https://arxiv.org/pdf/gr-qc/0303078v1#page=4) and [CP217](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/238): \(x\) is tortoise radius, \(w=\sqrt{1-2M/r}/r\), \(v=kw\), and \(\Omega=\max w\). Fix either nonnegative compact \(C^5\) affine radial exterior gate, with fixed Schwarzschild units. For large angular index \(k\), let \(P_\pm\) be the corresponding gated null-stress form of a coherent free positive-frequency massless Dirac wave with both exact unit incoming flux channels and energy \(H=\int E(|\alpha_L|^2+|\alpha_R|^2)dE\). There are constants \(C,b>0\) depending on the fixed metric and gates, not on an ultraviolet lid, such that
\[
 P_\pm\ge-Ck^{-1/3}H,\qquad
 \operatorname{supp}\alpha\subset [\,\exp(-\exp(bk)),\infty).
\]
Collectively take the smaller \(b\) when using two fixed gates. This is a sufficient floor, not a sharp resource threshold. The argument gives a separate explicit penalty involving \(\log(k/\eta)\) for a general strictly positive floor \(\eta\). No claim is made for \(\eta=0\), for a horizon-touching gate, for masses or pair terms, or for quantum gravitational backreaction.

## 2. First widen the comparable-energy band

For any fixed \(a_*>0\) smaller than \(\Omega\), the CP217 result holds with \(D=k(\Omega-a_*)\). The only near-turn geometry that had been tied to a concave patch is recovered globally on the range \(E/k\in[a_*,\Omega]\). Near the maximum \(x_0\) retain the uniform nondegenerate quadratic geometry. Away from the maximum the two roots of \(w=E/k\) are simple and stay in a compact tortoise interval. The divided function
\[
 \frac{w(x)-E/k}{(x-x_-)(x_+-x)}
\]
extends to a strictly positive continuous function at both turns, including their limits via the separate near-peak estimate. Compactness gives comparable positive bounds. The turn separation is therefore \(\asymp\sqrt{\rho/k}\) with \(\rho=k\Omega-E\), and the comparable-energy action \(\int\sqrt{v^2-E^2}\,dx\) has the same near-turn lower bounds as CP217. On any fixed compact interval containing the turns, gate and portions with \(w\ge a_*/2\), \(|q'|\asymp\sqrt{kq}\) off the peak for \(q=k\Omega-v\): the ratio is continuous, positive except for its finite positive limiting values at the nondegenerate maximum. Higher derivatives used on these compact cells are bounded. Constants can depend on \(a_*\).

Follow the monotone allowed side outward from \(\delta=E-v\ge A(1+q)^{1/3}\). In the compact part, \(\partial_q(b_0/p)\) has the integrable upper bound \(C(q^{-1/2}\delta^{-3/2}+\sqrt q\,\delta^{-5/2})\) of CP215, since \(E\ge a_* k\) and \(p^2=(E+v)\delta\). The same integral estimate applies. On each far end \(w<a_*/2\) and \(p\gtrsim k\), so the smooth integrable derivatives of \(w\) give \(O(k^{-1})\) additional total variation. No outward transfer crosses the forbidden region. The two end caps, weighted scalar comparisons, six-order symbols and Schur sums now use uniform geometry on the enlarged compact part. In particular the potentially resonant set proof in CP217 uses \(E\asymp k\), \(0\le\rho\lesssim k\) and the two-root estimate, not strict concavity at each turn. The mixed fast/slow joins at \(E_h\gg k\) still have gaps of orders \(E_h\) and \(k\), respectively. The \(D\)-dependent bound thus gives \(O(k^{-1/3})\) for all partners at \(E\ge a_*k\), no upper cutoff. This step does not extrapolate constants uniformly in \(a_*\downarrow0\).

## 3. A different estimate below a fixed fraction

Let \(J\) be a *fixed* larger compact tortoise interval than the gate, with a positive collar on both sides. Choose \(a_*>0\) so small that \(w\ge 2a_*\) on \(J\) and the range \(w\le a_*\) on either asymptotic side avoids a fixed neighborhood of the maximum. For \(0<E\le a_* k\), pick the starting point on each allowed side \(v/E=1-(1+k)^{-2}\). In the original flux basis the first boost has \(\theta=\frac12\operatorname{artanh}(v/E)\). The diagonal part of the transformed generator is skew-Hermitian and the off-diagonal coefficient has size \(|\theta'|\). The integral of that size from the outward end to this starting point is exactly \(\theta\) by monotonicity. Hence unit incoming normalization and reflected/transmitted flux conservation bound the spinor norm by \(C e^{2\theta}\le C(1+k)\) there. This uses the uncorrected first boost, not a WKB connection or an energy derivative at zero.

The remaining segment to the true turn also costs only a constant: away from the maximum, \(|w'/w^2|=|3M-r|/(r\sqrt f)\) is bounded below on both outer branches under consideration. When \(v\sim E\), \(|v'|\gtrsim E^2/k\); the length of the last segment is at most \(Ck/[E(1+k)^2]\). Its exact first-order generator is \(O(E)\). Thus at both turning points each incident scattering channel is bounded by \(C(1+k)\), with no inverse power of \(E\). For \(x\) between the turns the rotated components obey the real scalar equations of CP213, \(a_{ss}=(v-E)/(v+E)\,a\) and \(b_{tt}=(v+E)/(v-E)\,b\). Maximum principles applied to each real phase projection imply that the same polynomial caps hold everywhere in the forbidden interval. This step uses endpoint continuity and comparison on the open interval, not differentiability of the singular \(t\)-coordinate at a turn.

On \(J\) the forbidden momentum is \(\kappa=\sqrt{v^2-E^2}\ge c_J k\), and the common relative derivative ratio \(E|v'|/\kappa^3\) is \(O(k^{-1})\), uniform down to \(E\downarrow0\). The two-sided CP213 scalar barriers on \(J\) give \(|\psi_E(x)|\le C(1+k)e^{-c k}\) on the gate, and on a small fixed neighborhood of it. The generator and its derivatives on this neighborhood cost only powers of \(k\). Thus the physical mode and each of its finitely many derivatives needed in the stress calculation satisfy \(C k^N e^{-c k}\), **uniform in all** \(0<E\le a_*k\). Small transmission at infinity alone would not imply this; the local action and the two-sided boundary normalization are both needed.

## 4. Coherence between soft and hard bands

Split the actual field into \(\eta\le E<a_*k\) and \(E\ge a_*k\). Keep all terms of the stress; the high-high block is the result of §2, not a separate assumption of positivity. In \(L^2(dE)\) after \(\sqrt E\) energy weighting, a soft mode or its needed derivatives has majorant \(Ck^N e^{-c k}E^{-1/2}\). Finite-energy space alone would therefore not support the following absolute estimate uniformly at \(E=0\).

The two-soft stress kernel is bounded in Hilbert-Schmidt norm by \(Ck^N e^{-2ck}\log(a_*k/\eta)\), integrating \(E^{-1}\) for each amplitude square. Soft versus \(a_*k\le E_h\le C_0k\) costs \(Ck^N e^{-ck}\sqrt{\log(a_*k/\eta)}\): hard modes on the fixed gate are polynomially bounded by the previous allowed, turn and forbidden estimates, and the hard band has \(O(k)\) measure. Both orientations follow by adjunction.

For soft versus \(V=E_h>C_0k\), use the **physical** CP210 fast/slow expression on the gate with amplitudes energy-normalized. The slow projected tail has amplitude \(O(kV^{-3/2})\) and phase speed \(O(k^2/V)\), both with fixed-gate relative derivative upper bounds. Its absolute mixed kernel is majorized by \(Ck^N e^{-ck}E^{-1/2}V^{-3/2}\), with no assumption of a slow frequency gap. The fast tail has amplitude \(O(V^{-1/2})\), phase speed \(\asymp V\) and a single stress derivative costs at most \(O(V)\), so the raw fast majorant has \(V^{1/2}\). The rapid phase speed is separated from the soft time carrier \(E\le a_*k\) by \(\gtrsim V\) for a large fixed \(C_0\); the remaining exact soft radial spinor is differentiated as an amplitude. Three integrations by parts against the compact gate give a \(V^{-5/2}\) majorant with only polynomial extra powers of \(k\). This handles both tails without mistaking the slow tail for a fast phase, and their squares are integrable. Together these bounds yield
\[
 P_\pm/H\ \ge\ -Ck^{-1/3}
   -C k^N e^{-ck}\sqrt{\log(a_*k/\eta)}
   -C k^N e^{-2ck}\log(a_*k/\eta)
\]
for \(0<\eta<a_*k\) (if no soft energies, the last two terms are absent). Choose \(b<c\); the exponential suppression wins at the stated floor for large \(k\). Finite spectral packets are dense and the bounded extra blocks extend to the established energy-form domain of the hard block. This bound is not a statement about observables at zero energy or about arbitrary negative local energy.

## 5. The remaining zero-floor question

The exact static first-order equation helps distinguish explanations. In the original two-component basis \(\psi'=iE\sigma_3\psi+v\sigma_2\psi\). At \(E=0\) its outward-decaying formal solution is proportional to the \(-1\) eigenvector of \(\sigma_2\) times
\[
 \exp[-\mathcal A_0(r)],\qquad
 \mathcal A_0(r)=2k\,\operatorname{artanh}\sqrt{1-2M/r}.
\]
Indeed \(d\mathcal A_0/dx=v\); the profile tends to a nonzero constant at the horizon and decays at infinity. It is not a normalizable zero-energy packet, and it does not prove convergence of incident scattering states or a negative mixed-stress matrix element. It does identify why introducing an extra factor \(E\) in the unweighted amplitude cannot be assumed. To remove the floor, test the low-energy exact incoming normalization and whether the stress cross term of its limit with a finite-frequency packet vanishes after smearing. If nonzero, an energy-space \(E^{-1/2}\) direction is a candidate for failure, but the soft-soft remainder and normalized packet limits must be audited independently. The present result alone neither proves nor disproves a strictly floorless inequality.

## 6. Numerical controls and relation to established scattering

The reproducibility package includes exact first-order finite-boundary propagation, normalized at intervals with log norms retained, across both separated turning points. It checks the physical flux, Wronskian invariance, attenuation and sensitivity to changed integration tolerances and far boundaries. The numerical results below test these inputs, not the entire continuum stress operator. [Cho and Lin](https://arxiv.org/abs/gr-qc/0411090) treat Dirac transmission across multiple barrier regimes; [Unruh](https://doi.org/10.1103/PhysRevD.14.3251) treats low-energy absorption. The result here concerns a coherent local stress form, not a new absorption coefficient or a claim of priority.

Twelve cases (\(k=64,160,320\) and \(E/(k\Omega)=0.68,0.21,0.025,0.003\)), each with two boundary/tolerance settings, retained both incident channels. The furthest right turn was at \(x=1744.57M\). The worst refined log-Wronskian drift was \(3.90\times10^{-10}\), flux error \(4.45\times10^{-16}\), and boundary/tolerance change in the tested log summaries \(1.86\times10^{-4}\). All tested central trimmed intervals qualified for the log-action comparator at \(\gamma=0.8\), with minimum derivative margin 0.272 and no positive measured log overshoot. The smallest \(\log_{10}|T|^2\) was -2178.53. At \(E/(k\Omega)=0.003\), the natural logs of the larger incident-mode amplitude at the test location \(x=1.4M\) were -81.60, -203.85 and -407.45 for the three \(k\)'s. This is a finite-fraction test of tunneling attenuation, not a simulation at the doubly exponential floor. The discarded near-horizon boundary pilot failed the convergence requirement even though its own flux was conserved.
