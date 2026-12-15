# Ernest Flagship 01 · CP193 · An all-angular exclusion on two static spheres
**December 15, 2026 UTC · Refs #14**

**KISS.** At one sphere inside each model star, the positive fluid term is larger than the worst negative correction we can certify from ordinary positive-energy electrons, averaged over both radial light directions. This holds for sufficiently wide Gaussian time windows without any cap on electron energy or count. The same method does not settle the deeper sphere or the shortest windows. It does not show whether a real star can bounce.

## 1. Control the spectrum below the angular barrier

Use the exact [CP179 TOV stars](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/200), \(m=\hbar=c=1\), \(R=18\), \(Gm^2=.01\), \(p=\rho-\rho_s\), central ratios \(q=.14,.32\). At fixed probe \(r\), set \(s=\alpha(r)(x-x_r)\), \(dx=dr/(\alpha\sqrt F)\), \(F=1-2M/r\), \(e=\omega/\alpha(r)\), and \(k=|\kappa|\). On \([0,b]\) suppose the matrix potential of \(H_\kappa^2/\alpha(r)^2=-\partial_s^2+U\) satisfies \(U\ge u I\), with \(u>E^2\). In the [CP182 finite wall](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/203), stack the optical spinors with \(0<e\le E\) into one vector \(Z\). Its norm \(L=\|Z\|\) is positive in the interior unless the stack is empty, and vanishes at the regular center. By Cauchy--Schwarz,
\[
 L''=\frac{\|Z'\|^2-(L')^2+\mathrm{Re}\langle Z,Z''\rangle}{L}
       \ge (u-E^2)L .
\]
The hyperbolic-sine solution with the same endpoint values bounds \(L\) above; in particular \(L(s_r)\le L(s_b)e^{-(s_b-s_r)\sqrt{u-E^2}}\). This bounds the **whole spectral projection**. CP182's established local spectral-measure limit passes this bound to the complete open-star spectrum. This uses a forbidden-region comparison, not a general claim of novelty for exponential decay.

Define \(M_0=4\pi\rho_s[(1+q)/3+q]\), \(b_0=8\pi\rho_s(1+q)/3\), and use CP182's lower bound \(e_0\) on \(\alpha(0)/\alpha(r)\) and on positive \(e\). TOV gives \(\sqrt F(\log\alpha)_r\le M_0b/\sqrt{1-b_0b^2}\) for \(r'\le b\). By [CP189](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/210), \(V=\alpha/r'\) is decreasing and \(|V_x|\le V^2\). Using increasing lapse, the squared Dirac mass term \(B^2-|B_x|\) with \(B=\alpha\), and the lapse ratio bounded by 1.30, we obtain
\[
 u_b=\frac{k(k-1)}{b^2}+e_0^2\left(1-\frac{M_0b}{\sqrt{1-b_0b^2}}\right),\quad
 s_b-s_r\ge(b-r)/1.30 .
\]
The parentheses are positive for the tested collars. At \(b\) the local cutoff is \(E\alpha(r)/\alpha(b)\le E\). CP182 bounds the framed prefix there by \(A(b)(E+\beta_b)\), with \(A(r)=200/(49r^2)\) and \(\beta_b=1.30[1+k/(b-.65)]\). Converting the framed norms back to \(r\) multiplies by \(b^2\alpha(b)/(r^2\alpha(r))\). The resulting bound, for \(u_b>E^2\), is
\[
 \nu_{\kappa,r}([e_0,E])\le 1.30\,A(r)(E+\beta_b)
 \exp[-2(b-r)\sqrt{u_b-E^2}/1.30].
\]
Use its minimum over the collars and the direct CP182 bound. Omitting the framed area/lapse conversion incorrectly makes the bounds smaller.

\newpage

## 2. Certify the entire stress deficit

Let \(N=(Q_++Q_-)/2=\rho+P_r\), with unit time component for both null vectors. The [CP192 feature bound](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/213) drops positive features and uses the negative eigenvalue threshold \(c_k=\tfrac12\sqrt{1+(k/r)^2}\). Pauli counting, summing both signed harmonics, and integrating by parts give
\[
 D_k\le \frac{2k}{\pi}\int_{e_0}^{\infty}
 \overline{\nu}_k(E)\Pr[Z\ge 2\sigma(E-c_k)]\,dE,\qquad Z\sim N(0,1).
\]
Here \(\overline{\nu}_k\) bounds the prefix for either sign. The Gaussian probability is at most 1 below \(c_k\) and \(\tfrac12 e^{-2\sigma^2(E-c_k)^2}\) above. For interval enclosures take the high energy endpoint for the cumulative prefix (and its pointwise bound) and the low endpoint for the probability. Beyond the finite energy grid integrate the affine direct prefix against the Gaussian's exponential tangent. The probability envelope is nonincreasing in \(\sigma\), so a certificate at \(\sigma=4\) applies to all larger widths. No monotonicity is asserted for the exact spectrum.

For the angular tail \(k\ge129\), use \(b=5r/4\) and split the integral at \(E_s=3k/(5r)\). Below it \(u_b-E^2\ge k^2/(4r^2)\), giving attenuation at most \(e^{-k/6}\) in the squared norm. The integrated low prefix is at most \(2.60A(r)(k/r)^2e^{-k/6}\). Above \(E_s\), \(E_s-c_k\ge .097 k/r\); exponential-tangent integration gives a linear prefactor times \(e^{-2\sigma^2(.097k/r)^2}\) after angular multiplicity. The infinite sums are bounded by geometric ratios .88 and .93, respectively. The code uses rational endpoints, directed square-root rounding and a rational exponential table; no modal solver or truncation error is assumed.

## 3. Quantitative result

| Model/probe | Width 2 | Width 3 | Width 4 | Width 6 | Width 10 | Width 20 |
|:--|--:|--:|--:|--:|--:|--:|
| weak / r=4 | 13,117.56% | 5,086.51% | 3,199.26% | 2,144.77% | 1,648.79% | 1,400.35% |
| weak / r=12 | 1,483.00% | 138.49% | 24.05% | 6.53% | 3.71% | 2.77% |
| strong / r=4 | 9,639.20% | 3,776.63% | 2,381.16% | 1,598.78% | 1,229.75% | 1,044.73% |
| strong / r=12 | 1,793.55% | 275.44% | 63.02% | 13.90% | 7.18% | 5.22% |

The 1/20 grid independently encloses the width-four outer-sphere rows below 34.83% and 91.25%; the table uses the tighter 1/40 calculation. Ceilings are percentages of the conservative **fluid floor** \(\rho_s\), not measured cancellations. At \(r=12\), width 4 is shorter than the areal radius in units \(c=1\), but this comparison is not a transport or causal propagation argument. The bound at \(r=4\) is inconclusive; it does not certify large negativity. The next useful test retains the adverse spin projector in low and intermediate channels to see how much smaller the true bound can be.

No vacuum, pair or interacting terms, noise bound, directed observable separately, moving null trajectory, self-consistent backreaction or collapse. Related radial spectral background: [Brunnhuber et al.](https://arxiv.org/abs/1305.3099). [Dawson and Fewster](https://arxiv.org/abs/gr-qc/0604106) study Dirac energy-density inequalities, not this particular two-direction ordinary-sector bound.

**Replay.** Run python3 certify.py 1/20 and python3 certify.py 1/40 and compare the archived JSON.
