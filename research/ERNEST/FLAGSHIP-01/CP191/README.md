# Ernest Flagship 01 · CP191 · Static massive fermion bound at all angular orders
**December 14, 2026 UTC · Refs #14**

**KISS.** On the two static star models, capping the average total energy of ordinary massive Dirac particles keeps the radial null stress at a fixed sphere from becoming arbitrarily negative. The proof includes arbitrarily large angular momentum, bound states, and scattering states. It does **not** tell us whether the allowed stress is small enough to rule out a collapse reversal, or what moving light rays see in a collapsing star.

## 1. Theorem and assumptions

Use the two exact [CP179](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/200) TOV geometries with central pressure ratios .14, .32 and \(R=18\), regular center, smooth interior/exterior away from the surface, and asymptotically normalized lapse \(\alpha\). Fix a massive, ordinary positive-frequency Dirac sector (\(m>0\)), a noncentral static sphere \(r_*\ne R\), and Gaussian proper-time width \(\sigma>0\). With the radial null vectors normalized to have static-frame time component one, each sphere/time averaged expectation obeys
\[
 Q_\pm\ \ge\ -C_{m,r_*,\sigma}\,H_\infty,\qquad H_\infty=d\Gamma(\omega).
\]
The constant is finite but not optimized or certified small. No vacuum or anomalous pair terms, interactions, stress fluctuations, curvature response, or trajectory variation are included. The lower-mean core and extension are specified below. [CP189](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/210) treated the massless case.

## 2. Massive equation as a bounded perturbation of the monotone barrier

Set \(dx/dr=(\alpha\sqrt{1-2M(r)/r})^{-1}\), \(V=\alpha/r\), \(k=|\kappa|\). The negative angular index is rotated by \((g,h)\mapsto(h,-g)\), leaving the radial flux generator invariant, replacing the index by \(k\) and the signed mass by \(\mu=-m\); otherwise \(\mu=m\). For \(\omega>\max(W_0,3kV_*/4)\) take \(W_0\ge2m\), where \(V_*=V(x_*)\). Put \(B=\omega+\mu\alpha\) and
\[
 g_x=-kVg+Bh,\quad h_x=kVh-(\omega-\mu\alpha)g,\quad g=\sqrt B\,y.
\]
Then \(y_{xx}=(U-\omega^2)y\), with the *same monotone reference barrier* as in CP189:
\[
 U_0=k^2V^2-kV_x,\quad
 U=U_0+m^2\alpha^2+kV\frac{B_x}{B}-\frac{B_{xx}}{2B}
                  +\frac{3B_x^2}{4B^2}.
\]
This follows by eliminating \(h\) and removing the resulting first derivative. \(B,B_x\) are continuous at the fluid surface, so \(y,y_x\) match even if \(U\) jumps. The regular center has \(\alpha=\alpha_0+O(x^2)\), \(V\sim1/x\); thus \(V\alpha_x\) is bounded. Piecewise bounded \(\alpha_{xx}\), \(\omega/2\le B\le3\omega/2\), and \(k/\omega\le4/(3V_*)\) imply \(|U-U_0|\le C\) globally. This constant is allowed to depend on \(m\) and the probe. In the exterior it is false that \(U\) always decreases: at fixed \((\omega,k)\), \(U=m^2-2M_{\rm out}m^2/r+O(r^{-2})\) approaches \(m^2\) from below. We do not differentiate a false monotonicity assumption or ignore finite surface jumps.

\newpage

## 3. Continuum normalization with the Coulomb phase

Pick a fixed exterior \(x_R\) past the probe, with \(V(x_R)<3V_*/16\), enlarging \(W_0\) if needed. Throughout \(x\ge x_R\), the positive squared radial wave number \(q(x)^2=\omega^2-U(x)\) is \(\gtrsim\omega^2\): \(m^2\le\omega^2/4\), \(U_0\) is decreasing and small there, and the remaining derivative terms are bounded. In Schwarzschild all terms in \(U\) are piecewise explicit rational combinations of \(r,\sqrt{1-2M_{\rm out}/r},B^{-1}\). Differentiation on the exterior gives \(\int_{x_R}^\infty |U_x|dx\lesssim 1+k^2+m^2\lesssim\omega^2\), using \(V,V_x=O(r^{-1}),O(r^{-2})\), \(\alpha_x=O(r^{-2})\), and their next exterior derivatives. Set \(p=\sqrt{\omega^2-m^2}\).

For clarity, construct the outgoing solution \(z_+\) from the WKB comparison functions \(q^{-1/2}e^{\pm i\theta(x)}\), \(\theta_x=q\). Each is exact for \(z_{xx}+(q^2-\eta)z=0\) with \(\eta=3q_x^2/(4q^2)-q_{xx}/(2q)\). This residual is integrable at infinity. The outgoing Volterra equation for the exact problem, after dividing by the outgoing comparison function, has kernel proportional to \(\eta(s)[1-e^{2i(\theta(s)-\theta(x))}]/q(s)\). For spectral parameter in a sufficiently small upper-half-plane neighborhood of any real \(\omega>W_0\), the far-end choice has \(\operatorname{Im}q\ge0\) (its positive asymptotic branch persists by the Schwarzschild decay and \(\partial_\omega q^2=2\omega+O(1/r^2)\) at fixed channel). The integrable majorant, iterated Volterra series and its derivative give continuous real boundary values and \(z_+=q^{-1/2}e^{i\theta}(1+o(1))\) with the outgoing derivative. Propagate through any finite interval with the matching from §2. This incorporates the logarithmic Coulomb phase through the integral of \(q\); a free sine with just phase \(px\) is not assumed.

The spinor outgoing solution \(Y_+\) is obtained by \(g=\sqrt B\,z_+\), \(h=(g_x+kVg)/B\). The two-component Wronskian is preserved by this determinant-one conversion: \(W(\overline Y_+,Y_+)=2i\). For the real center-regular solution \(u=aY_++\bar a\,\overline Y_+\), \(a\ne0\). The radial resolvent uses the two endpoint solutions with denominator \(W(u,Y_+)=2i\bar a\). Its imaginary part on a compactly supported test is given by the real \(u u^T/(4|a|^2)\) kernel (for \(x<y\), take the imaginary part of \(-u(x)Y_+(y)^T/(2i\bar a)\)). The local continuity of the kernel and Stone inversion give the absolutely continuous measure \(d\omega\) with spinor mode \(u/(2\sqrt\pi|a|)\) on this high interval. The scalar \(y\) of that mode has asymptotic oscillation amplitude \(1/\sqrt{\pi p}\). This differs from normalizing to \(dp\) or placing an outer wall.

For the normalized real mode, \(J=y_x^2+(\omega^2-U)y^2\) on the exterior obeys \(|J_x|\le |U_x|J/(\omega^2-U)\), with limit \(p/\pi\). Thus \(J(x_R)\lesssim \omega\) uniformly in the high region, irrespective of whether \(U_x\) changes sign.

\newpage

## 4. A uniform estimate through the angular turn

Let \(a\) be the unique reference turn \(U_0(a)=\omega^2\), and \(J_0=y_x^2+(\omega^2-U_0)y^2\) on the allowed side. Because \(U_0\) is monotone and \(|U-U_0|\le C\),
\[
 (J_0)_x\ge - C\,J_0/\sqrt{\omega^2-U_0}.
\]
This follows from \((J_0)_x=-(U_0)_x y^2+2(U-U_0)yy_x\), holds almost everywhere through the material surface, and controls \(J_0\) inward from \(x_R\), where \(J_0\lesssim\omega\) by the exterior comparison. If \(\omega\ge2kV_*\), \(U_0(x_*)\le\omega^2/2\) using \(0<W\le1\) and \(U_0=k(k+W)V^2\); the entire path from \(x_*\) to \(x_R\) is deeply allowed and the integral of the reciprocal wave number there is \(O(1/\omega)\). We obtain \(|g|+|h-g|=O(1)\) at the probe.

In the remaining high band \(3kV_*/4<\omega<2kV_*\), \(a\) lies in a fixed compact optical interval bounded away from zero and infinity. On the compact interval joining all those possible turns, the probe and \(x_R\), CP189 gives \(- (U_0)_x\gtrsim k^2\asymp\omega^2\), piecewise through the surface, and an upper bound of the same order. Consequently \((\omega^2-U_0)^{-1/2}\lesssim 1/(\omega\sqrt{x-a})\) for \(a<x\le x_R\), an integrable singularity. Put \(\delta=\omega^{-2/3}\) (choose \(W_0\) large so the turn band remains in a slightly enlarged compact interval). At \(a+\delta\) we have \(|y|\lesssim \omega^{-1/2}\delta^{-1/2}\), \(|y_x|\lesssim\sqrt\omega\). On \([a-\delta,a+\delta]\) the system for \((y,\delta y_x)\) in scaled coordinate \((x-a)/\delta\) has bounded coefficients since \(\delta^2|U-\omega^2|\lesssim1\). So throughout that band \(|y|\lesssim\omega^{-1/6}\), \(|y_x|\lesssim\sqrt\omega\), also when the band intersects the surface.

Below \(a-\delta\), monotone \(U_0\) and the bounded correction give \(U>\omega^2\) globally for sufficiently large \(W_0\). The regular \(y\) starts positive and increasing as \(x^{k+1}\) and is convex all the way to that band. The derivative remains bounded by its value at \(a-\delta\). For a forbidden probe with \(t=a-x_*\ge2\delta\), on \([x_*,x_*+t/2]\) the barrier is at least \(c\omega^2 t\). The constant-coefficient convex comparison gives \(|y(x_*)|\lesssim \omega^{-1/6}\exp[-c'\omega t^{3/2}]\). For an allowed probe with \(t=x_*-a\ge\delta\), the \(J_0\) bound gives \(|y(x_*)|\lesssim\omega^{-1/2}t^{-1/2}\). Both bounds coexist with the turning-band amplitudes.

At the probe \(g_x/B=y_x/\sqrt B+(B_x/(2B^{3/2}))y\) and \(h-g=g_x/B+(kV_*/B-1)g\). In the comparable band \(|kV_*/B-1|\lesssim |x_*-a|+1/\omega\) by the reference turning equation. Combining the three regions shows, uniformly in angular order, mass sign, and all high frequencies,
\[
 f=(g+h)/2=O(\omega^{1/3}),\qquad d=h-g=O(1).
\]
For example \(\omega^{1/3}t\,e^{-c\omega t^{3/2}}\) is bounded below the turn; above the turn \(t\,|g|\lesssim\sqrt t\). This is a bound, not an Airy asymptotic or a measurement of a saturation coefficient.

\newpage

## 5. Stress form, low-sector correction, and the Hamiltonian budget

With local energy \(e=\omega/\alpha_*\), \(K=k/r_*\), and radial sign \(s\), the [CP182](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/203) null-stress kernel, apart from the common shell factor and Gaussian \(e^{-\sigma^2(e-e')^2/2}\), is
\[
 2(e+e'-K)ff'+\tfrac12(e+e'+K)dd'+is(e+e')(fd'-df')+\mu(fd'+df').
\]
Here primed legs are evaluated at \(\omega'\). The real mass term follows from \(\mu(hh'-gg')=\mu(fd'+df')\); it does not acquire an extra Killing-energy factor. For high-high terms \(A=2e-K\) is positive with \(A\ge2e/3\). Subtract the positive Gaussian Gram term with feature \(\sqrt{2A}f+is(2e/\sqrt{2A})d\), as in [CP188](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/209). The \(ff'\) remainder has coefficient \((\sqrt{A}-\sqrt{A'})^2\), the mixed imaginary remainder is \(O(|e-e'|)\) for comparable energies, and \(dd'\) costs \(O(e+e')\). The fixed \(\mu\) terms are unchanged. Dividing by \(\sqrt{\omega\omega'}\) and using the mode estimates makes each remainder no worse than a fixed polynomial in \(|e-e'|\) times the Gaussian. For noncomparable energies use \(e+e'\lesssim |e-e'|\) and the same polynomial growth estimates. Schur integration in \(d\omega\) is uniform in \(k\); angular diagonalization is a direct sum, not an angular series of constants. The feature is closable on the energy-weighted core: finite-angular, smooth compact time tests are dense and lie in the adjoint domain by Fourier decay against the polynomial energy leg. Thus the positive term can be extended as a closed quadratic form, allowing \(+\infty\); the bounded energy-weighted remainder has a well-defined trace at finite mean energy.

[CP190](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/211) bounds *all* terms with at least one low leg by a self-adjoint trace-class correction on the full one-particle space at this same cutoff. Its ordinary fermionic second quantization costs at most \(\|R\|_1\), even without an energy budget. For \(m>0\) there is also a simple global spectral gap: for the unrotated Hamiltonian and \(Z=\operatorname{diag}(1,-1)\), compact regular test spinors obey
\[
 \operatorname{Re}\langle H_\kappa u,Zu\rangle
       =\int m\alpha(x)|u(x)|^2dx
       \ge m\alpha_{\min}\|u\|^2 .
\]
The derivative and angular matrices anticommute with \(Z\); the identity extends on the regular domain by closure. Cauchy–Schwarz and the spectral theorem give \(|H_\kappa|\ge m\alpha_{\min}\) uniformly, so the positive-sector total Killing energy bounds \(m\alpha_{\min}N\). Use \(d\Gamma(R)\ge-\|R\|N\) to absorb the correction into the mean-energy budget, or the trace norm for an additive offset. This proves the announced pure mean bound, with no capped frequency assumption on the physical state. Zero mass is covered separately by CP189.

**Finite controls.** Independent direct first-order Prüfer integrations on floating-point reconstructions of the two geometries test 64 massive continuum cases at probes 4 and 12, with \(k=32,96\), both angular signs, and below/near/above-turn high frequencies. Sixteen reruns use tighter tolerance and a farther normalization radius; the largest absolute difference in either normalized leg or their difference is 0.000434 (rounded up). The maximum sampled absolute leg difference is 0.606. A separate Schwarzschild audit sees the upward approach to the mass threshold in all eight checked sign/background/order combinations between radii 100,000 and 1,000,000. These are numerical checks of the mode estimates, not an interval-integration proof, a global optimum, or a count of massive bound levels. The signed mass mixing was also checked in 300 exact rational examples. See the executable and output JSON for ranges and errors.

**Research decision.** The static, prescribed-background free ordinary-sector mean-bound dependency is closed. Next convert the nonsharp existence constant into a conservative finite estimate against the fluid stress and its physically justified energy budget, before moving the measurement onto a radial null ray or attempting coupled evolution. Neither a useful source nor a no-go theorem for sustained reversal follows from the present bound.

**Primary context.** Radial spectral-measure/Stone machinery: [Brunnhuber, Eckhardt, Kostenko and Teschl](https://arxiv.org/abs/1305.3099). Spinor variables in static spherical geometry: [Finster, Smoller and Yau](https://arxiv.org/abs/gr-qc/9801079). Related Dirac inequality on a different observable: [Fewster and Mistry](https://arxiv.org/abs/gr-qc/0307098). No priority or external acceptance claim.
