# Ernest Flagship 01 · CP182 · What a fixed sphere can prove about radial light
**December 14, 2026 UTC · Refs #14**

**KISS.** On a fixed sphere inside either model star, positive fluid stress outweighs the strongest allowed negative contribution from the two lowest angular channels when we average long enough and count both light directions together. At radius four electron Compton lengths and Gaussian time width three Compton times, those channels can cancel at most **0.66%** of the fluid contribution in the weaker star and **0.54%** in the stronger star. The same proof fails for only one light direction: retaining the flow of energy leaves a negative term at arbitrarily high frequencies. This is a limit of the proof, not evidence that a real light ray can turn around.

## 1. A local spectral count that includes unbound electrons

Fix a radius \(r_*>0\) strictly inside a regular neutral static spherical star. Set \(m=\hbar=c=1\) and write the metric as \(-\alpha^2dt^2+a^2dr^2+r^2d\Omega^2\). Use a single free ordinary positive-frequency **electron** sector, rotationally invariant, on the fixed background. Define \(e=\omega/\alpha_*\) with \(\alpha_*=\alpha(r_*)\). For radial Dirac channel \(\kappa\), write \(Y=(g,h)\) in optical norm \(\int |Y|^2 dx\), \(dx=a\,dr/\alpha\). Let \(s=\alpha_*(x-x_*)\); the proper framed values at the probe are \(y=Y(0)/(r_*\sqrt{\alpha_*})\). The ODE is
\[
 \frac{dY}{ds}=\left[
 e\begin{pmatrix}0&1\\-1&0\end{pmatrix}
 + \frac{\alpha(r)}{\alpha_*}\begin{pmatrix}-\kappa/r&1\\1&\kappa/r\end{pmatrix}\right]Y .
\]
Use a temporary self-adjoint radial wall at \(L>R\) with \(g(L)=0\). The regular origin and wall make the integral of \((gh)'=a[(1+\omega/\alpha)h^2+(1-\omega/\alpha)g^2]\) vanish; hence no nonzero positive wall eigenmode has \(\omega\le\alpha_0\) (strict positive integrand for nonzero solution away from the center). Let \(0<e_0\le\alpha_0/\alpha_*\). On a local interval \(|s|\le h_0\), suppose the coefficient norm for \(e_0\le e\le B\) is \(\le B+b\). Use \(h_0=1/[2(B+b)]\) or choose a larger \(b\) to keep the interval inside the star. The transfer matrix \(T_e(s)\) satisfies \(\|T_e(s)-I\|\le e^{(B+b)|s|}-1\), including backwards integration. Its interval average obeys \(\|\bar T_e-I\|\le 2(e^{1/2}-1)-1<0.30\). Thus sign changes cannot hide either spinor component from the two constant test vectors **together**.

In measure \(dx=ds/\alpha_*\), each of the two constant, unit-component test vectors has squared norm \(2h_0/\alpha_*\). Its projection on an eigenmode is \((2h_0/\alpha_*)\) times that component of \(\bar T_e Y(0)\). Apply Bessel and add the squares in both probes before using the minimum singular value 0.70. Summing the mode weights \(\|y\|^2\) yields
\[
 \nu_\kappa([e_0,B])\le \frac{200}{49r_*^2}(B+b)\equiv A(B+b).
\]
Close to the center the \(1/r_*^2\) constant is not useful; use the special central reduction in CP180 there.

**Continuum limit.** The interior/exterior direct sums with the same self-adjoint wall condition converge in strong resolvent to the uncut radial operator by agreement on its compact radial core for large \(L\). The regular origin is limit-point for these channels, as is the asymptotically flat infinity. On each compact energy neighborhood a regular solution \(\phi_e\) has a nonzero probe component on a sufficiently short interval, with scalar overlap \(k(e)\) continuous and bounded away from zero. First for the wall eigenvectors, the local spectral measure of that probe has weight \(|k(e)|^2\) times the norming measure of \(\phi_e\); division by \(|k|^2\) under a continuous compact spectral test passes to the limit. Multiply the limit by \(\|\phi_e(r_*)\|^2/(r_*^2\alpha_*)\) and patch overlapping energy neighborhoods. The underlying factorization for other compact probes passes by the same spectral cross-measure argument as [CP180](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/201). The finite-wall uniform bound therefore controls the complete positive radial spectrum, not just discrete or box modes. Related spectral framework: [Brunnhuber et al.](https://arxiv.org/abs/1305.3099).

\newpage

## 2. Both null directions together, averaged in time

Write \(N=(T_{++}+T_{--})/2=\rho+P_r\), with both null vectors normalized to unit time component in the static orthonormal frame. In the convention of [CP177](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/198), radial stress after the ODE gives the exact midpoint matrix \(2tI+M\) in the Gaussian factorization, where \(M=\begin{pmatrix}-1&-\kappa/r_*\\-\kappa/r_*&1\end{pmatrix}\), \(\mu=\sqrt{1+(\kappa/r_*)^2}\), and \(t\) is a frequency variable. The normalization including magnetic multiplicity is \(C_\kappa=|\kappa|/(2\pi)\). Here \(g_\sigma(x)=(2\sigma^2/\pi)^{1/4}e^{-\sigma^2x^2}\) and the exact Gaussian matrix kernel is \(C_\kappa\int g_\sigma(e-t)(2tI+M)g_\sigma(e'-t)\,dt\) between radial amplitudes. Phases away from a centered window are handled by unitary rephasing. Set \(c=\mu/2\). For \(t<c\), the negative part is bounded above in magnitude by \(2(c-t)I\). Pauli gives \(0\le\gamma\le I\), so trace this negative feature after dropping the positive one. Substituting \(x=e-t\), then integrating the prefix measure, gives
\[
 D_\kappa\le 2C_\kappa A\int_{\delta}^\infty |g_\sigma(x)|^2\big[(e_0+b)(x-\delta)+(x-\delta)^2/2\big]dx,\qquad \delta=e_0-c .
\]
This lower form is finite in each fixed channel even if \(\delta\le0\). On the continuum it follows by initially restricting energies and using the finite negative trace; the nonnegative part extends by increasing feature ranges. No upper or variance bound is implied. For an even real gate \(f\) with \(\|f\|_2=1\), use its unitary Fourier transform in place of \(g_\sigma\) to average with \(f^2\). The convolution is symmetric about the midpoint, so the same degree-two expression proves sufficiency of \(f\in H^1\) for a lower bound in each fixed channel. This is not a sharpness assertion or an angular sum.

**Certified examples.** In the CP179 radii-18 EOS models \(p=\rho-\rho_s\), write \(q=p_c/\rho_s\). Hydrostatic balance gives \(\alpha/\alpha_0\le\sqrt{1+2q}<1.30\) across the interior. On \(|s|\le h_0<1/2\) take \(b=1.30[1+|\kappa|/(r_*-0.65)]\) since \(dr/ds\le1.30\). Improve the global gap by integrating the TOV bound \((\log\alpha)'\le4\pi\rho_s[(1+q)/3+q]r/(1-8\pi\rho_s(1+q)r^2/3)\), using the minimum denominator on the interval and \(e^{-z}\ge1-z\). Round \(c\) up. For positive \(\delta\), use \(\beta=4\sigma^2\delta\) and bound the last integral by \(\sigma e^{-2\sigma^2\delta^2}[(e_0+b)/\beta^2+\beta^{-3}]\). The code uses exact rational bounds for \(\pi\), square roots and exponentials; fluid stress is bounded below by \(\rho_s\) in geometrized units. For both \(\kappa=\pm1\) combined, at \(Gm^2=.01\), one species, table entries are conservative percentages of that floor; greater than 100% is inconclusive.

| Radius | Weak, width 2 | Strong, width 2 | Weak, width 3 | Strong, width 3 |
|--:|--:|--:|--:|--:|
| 2 | 171.881% | 124.357% | 7.212% | 5.293% |
| 4 | 22.505% | 17.270% | 0.659% | 0.539% |
| 8 | 5.714% | 5.743% | 0.181% | 0.239% |
| 12 | 3.765% | 7.072% | 0.166% | 0.608% |

Additional scoped \(|\kappa|=2,4\) certificates are in the JSON, not all higher channels. CP179 profile ID and bounds are preserved. Width means proper-time Gaussian standard deviation, not a finite crossing time.

## 3. Why this is not a bound for one ray

Keeping the signed local flux replaces the feature matrix by \(2t(I\pm iS)+M\), with \(S=\begin{pmatrix}0&1\\-1&0\end{pmatrix}\); orientation convention only swaps the two signs. The eigenvalues are \(2t\pm\sqrt{4t^2+\mu^2}\). No matter how high \(t\) is, one is negative. In the flat regular \(\kappa=-1\) channel at fixed radius, the momentum-normalized real radial amplitude obeys \(\|y(p)\|^2\to1/(\pi r_*^2)\) from the exact \(j_0,j_1\) waves. The negative projector weights such real vectors by \(1/2+O(1/t)\), while the eigenvalue magnitude is \(\mu^2/(4t)+O(t^{-3})\). Even restricting \(|t-e|\le1\) gives a positive multiple of \(\int^{\infty}dp/p\) for the separately traced negative feature. The sampled octave integrals approach a nonzero constant; 300 independent radial bilinear trials reproduce both flux signs to \(<4\times10^{-14}\) in the units checked. The **full** directional operator may still have a finite lower bound via cancellation with positive features. This is a failed trace-splitting method, not a physical null-energy counterexample.

**Scope and next test.** No propagation, interacting matter, other angular channels beyond those counted, state-dependent gravitational response, antiparticles, pairs, or vacuum stress are evaluated. Real rays also move in radius. Test the full directional kernel without dropping all positive features; start with the exact flat \(j_0,j_1\) comparator before generalizing to the star. [Dawson–Fewster](https://arxiv.org/abs/gr-qc/0604106) concerns timelike-sampled Dirac energy-density inequalities and is not a theorem for this particular source or trajectory. Reproduce with `python verify.py`.
