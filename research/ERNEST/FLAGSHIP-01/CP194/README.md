# Ernest Flagship 01 · CP194 · What survives when the electron waves interfere
**December 15, 2026 UTC · Refs #14**

**KISS.** The electron correction cannot cancel the fluid's radial stress at the **deeper** test sphere either, provided we average both radial directions over a Gaussian window of at least ten Compton times. Keeping the spin information is what made the new bound possible. A single stationary wave has positive even radial stress, but interference can still produce negative readings at short times. This is a result about two prescribed static stars and ordinary positive-energy electrons, not proof against collapse reversal.

## 1. A diagonal stress margin and a limit on spinor rotation

Use the two [CP179 static stars](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/200), \(m=c=\hbar=1\), \(R=18\), \(Gm^2=.01\), one ordinary positive-frequency free Dirac species. Probe \(r=4,12\), let \(s=\alpha(r)(x-x_r)\), \(dx=dr'/(\alpha(r')\sqrt F)\), and write the radial operator as
\[
 H_s=-J\partial_s + A,\qquad
 A=B Z+K X,\quad B=\alpha(r')/\alpha(r),\quad K=\kappa B/r',
\]
where \(J=\left(\begin{smallmatrix}0&1\\-1&0\end{smallmatrix}\right)\), \(Z=\operatorname{diag}(1,-1)\), and \(X\) swaps components. Let \(\mu(s)=\sqrt{B^2+K^2}\), \(\mu_*=\sqrt{1+(k/r)^2}\) at the probe, \(k=|\kappa|\), and \(e=\omega/\alpha(r)\). The real regular radial solution has local unit orientation \(u_e=(\cos\theta,\sin\theta)\). For \(\phi=\arctan(\kappa/r')\), \(\delta=2\theta-\phi\), define \(a=u_e^TAu_e=\mu\cos\delta\). The Dirac equation gives
\[
 \theta'=a-e,\qquad \delta'=2a-2e-\phi',\qquad
 a'=(\mu'/\mu)a-\mu\sin\delta(2a-2e-\phi').
\]
Primes denote proper optical coordinate \(s\) here. [CP182](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/203) gives positive gap \(e_0\ge.78\) in both benchmark inputs. For \(k\ge r\), the interval from the center to the probe has \(\mu(s)\ge\mu_*\): \(r'\alpha_{r'}/\alpha<1/2\) follows from the checked TOV density envelope, whereas \(k^2/(k^2+r'^2)\ge1/2\). Also \(|\phi'|\le1.30/k\); set \(\eta=.65/k\). 

For \(e\in[e_0,3\mu_*/4]\) use the phase with \(\delta\to\pi/2\) at the regular center. The two initial limits of \(a\) for \(\kappa=\pm k\) are \((2ke\mp B(0))/(2k+1)\), both positive and below \(e+\eta\). At \(\delta=0\) the vector field points inward since \(2(\mu-e)>|\phi'|\); at \(\delta=\pi/2\) it also points inward. At \(a=e+\eta\), \(\mu'\le0\) makes \(a'\le0\); equivalently the scalar equation for \(a\) has this constant upper barrier on the open phase interval. Thus \(0<a\le e+\eta\). The proof applies to continuous regular solutions in this energy range, not just eigenvalues. For energy interval \(e\le E_s\le3\mu_*/4\) we have
\[
 \sin\delta\ge S=\sqrt{1-((E_s+\eta)/\mu_*)^2},\qquad
 |\partial_e\theta|\le\frac1{2\mu_*S}.
\]
Indeed the differentiated scalar equation for \(\partial_e\delta\), initially zero, has damping at least \(2\mu_*S\) and forcing \(-2\). The constants ensure \(S>0\) for \(k\ge r\ge4\).

The diagonal even radial stress per local mode norm is \(2e-a\). In this low band it is at least \(e-\eta>0\); above it use \(2e-\mu_*\ge 2e/3\). For \(k<r\), \(2e-\sqrt2>0\) from the gap. None of these diagonal facts bounds the interference term by itself.

\newpage

## 2. Keep a positive feature and take its Schur complement

The exact [CP192](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/213) Gaussian feature matrix is \(B_t=2tI-A(r)\). Take \(c=\mu_*/2\). For \(t\ge c\) it is nonnegative. For \(t<c\) with \(t\ge t_0=(e_0+\eta+b)/2\) and \(0<b<e_0-\eta\), use the reference axis \(u_\tau\) with \(\tau=\max(t,e_0)\); then \(u_\tau^T B_t u_\tau\ge b\). Completing the square in this basis leaves a single adverse feature:
\[
 B_t\ \ge -\frac{\mu_*^2-4t^2}{u_\tau^TB_tu_\tau}P_{u_\tau^\perp}.
\]
For \(e\le E_s\), where \(E_s>c\) is selected below \(3\mu_*/4\), its spectral weight is diminished by \(|u_e\cdot u_\tau^\perp|^2\le (e-t)^2/(4\mu_*^2 S^2)\). The inequalities use \(\tau\le e\) when \(\tau=e_0\), and the spinor derivative bound on the segment between \(e\) and \(\tau\). At \(t<t_0\) keep CP193's scalar estimate, not a Schur complement with the wrong sign.

For each \(k\) account for the two signs by \(k/\pi\), use the [CP193 spectral prefixes](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/214), and exploit \(0\le\gamma\le I\). Below \(E_s\), \(\mu_*^2\) cancels the derivative denominator, and the Gaussian's second moment gives a bound \(\overline{\nu}_k(E_s)/(16bS^2\sigma^2)\) before this angular factor. Above \(E_s\), use perpendicular weight at most one and integrate the ordinary Gaussian tail using the direct affine prefix. For \(t<\min(t_0,c)\), use \(2(c-t)\) and apply the exponential tangent to \(|g_\sigma(e-t)|^2\) starting at the positive gap \(e_0-\min(t_0,c)\). The code encloses all three terms with rational arithmetic and selects the smallest valid bound among several \(b,E_s\). The CP193 tail covers every \(k\ge129\). All candidate upper envelopes decrease with width; statements at a named width hold for all larger widths.

**Long-window limit.** The same decomposition gives an \(O(\sigma^{-2})\) deficit bound as \(\sigma\to\infty\), with no claim of sharpness. Fix \(b=(e_0-\eta)/2\), \(E_s=.6\mu_*\) for large \(k\). The CP193 collar \(5r/4\) still gives \(u_b-E_s^2\ge k^2/(4r^2)\) for large \(k\); hence \(\sum k\overline{\nu}_k(E_s)<\infty\). The high-energy term above \(E_s\) has a gap \(.1\mu_*\) and an exponentially summable Gaussian tail. Up to a cutoff proportional to \(\log(2+\sigma)\), the low-\(t\) terms are bounded by a polynomial in that cutoff times \(e^{-c_0\sigma^2}\) for some \(c_0>0\). Beyond that cutoff, CP193's geometric tail is \(O(\sigma^{-2})\) or smaller with a sufficiently large logarithmic coefficient. This does not require pointwise spectral normalization at a turning point.

## 3. Numerical counterexample to the diagonal shortcut

Independent numerical angle integrations cover both signs and 24 curved-star channel/probe cases. A floating-point continuum-packet check at the stronger star's \(r=4\), \(k=8\), Gaussian width .1 finds a **negative even reading** although all retained diagonal entries are positive. The same coarse-grid packet gives \(N/H_\infty=-9.2774\times10^{-4}\) on 64 nodes and \(-9.3944\times10^{-4}\) on 96 nodes with a larger outer normalization radius (1.26% change). This reproduces a finite-packet interference effect, not a negative stationary mode or a measurement. Small numerical near-zeros are not positivity certificates.

## 4. Quantitative consequence and limitations

| Model/probe | Width 8 | Width 9 | Width 10 | Width 12 | Width 16 | Width 20 |
|:--|--:|--:|--:|--:|--:|--:|
| weak / r=4 | 262.00% | 141.37% | 88.90% | 43.64% | 15.47% | 8.43% |
| weak / r=12 | 7.82% | 3.59% | 1.63% | 0.45% | 0.12% | 0.07% |
| strong / r=4 | 194.31% | 105.21% | 66.03% | 32.36% | 11.41% | 6.25% |
| strong / r=12 | 18.05% | 8.92% | 4.13% | 1.01% | 0.24% | 0.10% |

Percentages are conservative ceilings relative to the model fluid floor. Wider windows do not simulate a radial light path; at \(r=4\) the ten-Compton-time width is longer than the probe radius in these units. The result does not cover instantaneous stress, unsampled directions, moving light rays, vacuum/pair or interacting contributions, noise or self-consistent backreaction. The next useful test is shorter-time or moving-probe control rather than treating the cap-free static result as a collapse obstruction.

**Replay:** python3 certify.py reproduces optimized.json; python3 conservative.py reproduces result.json, the fixed-parameter control. Run python3 audit.py for the independent angle and continuum packet checks using SciPy and NumPy. Related primary spectral background: [Brunnhuber et al.](https://arxiv.org/abs/1305.3099) and [Schmidt on Dirac Prüfer variables](https://orca.cardiff.ac.uk/id/eprint/1696/1/Schmidt%202005.pdf).
