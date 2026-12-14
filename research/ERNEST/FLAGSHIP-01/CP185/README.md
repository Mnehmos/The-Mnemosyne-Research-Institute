# Ernest Flagship 01 · CP185 · A single-channel light-direction bound inside a static star
**December 14, 2026 UTC · Refs #14**

**KISS.** Ordinary electrons in one fixed angular channel cannot make either radial null-stress reading arbitrarily negative at a fixed radius inside the model stars, if the reading is Gaussian-averaged over time. This holds even without an energy budget. Fast radial waves accumulate a phase set by the light travel time through the star. Keeping that phase lets the positive part of the stress control the dangerous negative term. This is a static sampling theorem. It does not bound the stress along a falling light ray or establish or rule out collapse reversal.

## 1. Optical phase from a regular center

Fix a static, neutral spherical star as in [CP179](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/200) and [CP182](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/203), with smooth interior and positive regular lapse \(\alpha\), radial metric coefficient \(a\), and any fixed interior \(r_*>0\). Use one minimally coupled free Dirac electron species, \(m=\hbar=c=1\), one nonzero angular index \(\kappa\) with its finite magnetic multiplicity, and the CP182 positive-frequency ordinary-electron sector. Assume the CP182 local spectral prefix estimate, which includes the continuum for these isolated stars. The matter holding up the star is kept fixed. Define the optical radial coordinate and the tested proper-time frequency by
\[
x(r)=\int_0^r\frac{a(q)}{\alpha(q)}\,dq,\qquad e=\omega/\alpha_* .
\]
The reduced real radial column \(Y=(g,h)^\top\), in the optical radial norm, obeys
\[
 Y'=\left[\omega J-\frac{\kappa}{x} Z+V(x)\right]Y,\qquad
 V=m\alpha\,X-\kappa(\alpha/r-1/x)Z,
\]
where prime is \(d/dx\), \(J=\begin{pmatrix}0&1\\-1&0\end{pmatrix}\), \(Z=\mathrm{diag}(1,-1)\), and \(X=\begin{pmatrix}0&1\\1&0\end{pmatrix}\). At the center \(r=\alpha_0 x+O(x^3)\), \(\alpha=\alpha_0+O(x^2)\); smooth regular parity makes the divided difference \(\alpha/r-1/x\) of class \(C^1\) there. Thus \(V\) is bounded \(C^1\) on the fixed interior interval and anticommutes with \(J\).

**Match at the center, not at a fixed radius.** Let \(z=\omega x\), \(n=|\kappa|\), and order components so the regular indicial exponent \(+n\) is second. Write \(Y=z^n F\) after normalizing the regular solution. On \(0\le z\le1\), \(F\) satisfies
\[
 F_1(z)=z^{-2n}\int_0^z t^{2n}[B_\omega(t)F(t)]_1dt,\qquad
 F_2(z)=1+\int_0^z[B_\omega(t)F(t)]_2dt,
\]
with \(B_\omega=J+V(z/\omega)/\omega\) in the reordered basis. The expression for \(F_1(0)\) is its regular limit zero. The kernels have absolute weights at most one. Gronwall bounds the solution uniformly and, by subtracting the free integral equations, gives \(O(1/\omega)\) vector error at \(z=1\). Normalize the free regular column the same way; the scalar factor relating it to Bessel conventions is fixed, real, and nonzero. This avoids applying a large-\(z\) asymptotic at the singular origin.

**Propagate to the probe.** Let \(\ell=\kappa\) for positive \(\kappa\) and \(\ell=-\kappa-1\) otherwise. In the original basis, take the exact free fundamental columns \((z j_\ell,\operatorname{sgn}\kappa\,z j_{\ell-\operatorname{sgn}\kappa})^\top\) and the same with spherical Neumann functions. Call the matrix \(U(z)\). The determinant is a nonzero constant by the Wronskian, and \(U,U^{-1}\) are bounded on \(z\ge1\) for fixed \(\kappa\). Fixed-order asymptotics give \(U(z)=e^{zJ}C+O(1/z)\) with constant invertible \(C\). Writing \(Y=U(\omega x)b\) gives
\[
 b'=U^{-1}VU b,\qquad U^{-1}VU
 =C^{-1}Ve^{2\omega xJ}C+O\big((\omega x)^{-1}\big).
\]
Because \(U,U^{-1},V\) are bounded, \(b,b'\) are bounded on \([1/\omega,x_*]\) by Gronwall and the origin match. Integrate the displayed oscillatory term by parts using an antiderivative of \(e^{2\omega xJ}\) of norm \(1/(2\omega)\). The differentiated amplitude contains only bounded \(V'\) and \(b'\). The remaining term integrates to \(O(\log\omega/\omega)\). Consequently the probe column differs from a fixed real multiple of the free regular Bessel column at \(z=\omega x_*\) by \(O(\log\omega/\omega)\). The free column has asymptotically constant nonzero norm; this controls the ratio as well as the vector.

The relevant local chiral entries \(c,\bar c\) satisfy, for either direction,
\[
 \bar c/c=R(e)=e^{i\theta}e^{-2ide}+\epsilon(e),\quad
 d=\pm\alpha_*x_*,\quad |\epsilon(e)|\le C_\eta (1+e)^{-\eta},\quad 0<\eta<1 .
\]
The constant phase is fixed by the angular index and the chiral convention. At finite frequencies the modulus of the ratio is one for real radial modes; after increasing \(C_\eta\) the error bound holds on the full positive-frequency support. Global normalization may be energy dependent, but cancels from the ratio. A vanishing local spectral weight need not be assigned a ratio.

\newpage

## 2. Transfer the phase theorem to the continuum lower bound

At the probe the full ordinary-electron directional midpoint matrix is \(2t(I\pm iJ)+M\), following [CP183](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/204), with \(M_{11}=-m\), \(M_{22}=m\), \(M_{12}=M_{21}=-\kappa/r_*\). Here \(t\) is the intermediate frequency, not time. In the chiral basis the positive entry is \(4t\) and the off-diagonal entry of \(M\) is a constant \(\zeta\). Absorb the common radial amplitude into the measure \(d\nu(e)\) as in CP182 and the finite magnetic factor once. CP182 gives \(\nu([0,B])\le A(1+B)\).

The exact Gaussian midpoint identity in [CP184](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/205) applies in this spectral representation. Split the proper-time variance \(\sigma^2=\sigma_0^2+\sigma_1^2\) with positive widths. Write \(w_0(u)\) for the normalized Gaussian of width \(\sigma_0\) in time \(u\), and \(g_1(e-t)=(2\sigma_1^2/\pi)^{1/4}e^{-\sigma_1^2(e-t)^2}\). Let \(F(t,u)\) be the rank-one feature of a test packet using \(g_1\), the normalized chiral first leg and phase \(e^{-iue}\); \(G(t,u)\) has one extra leg multiplier \(\epsilon\). Between frequencies \(e,e'\), the leading cross symbol has the phase factor \(e^{id(e-e')}\) times a cosine of the midpoint. Gaussian integration translates \(w_0\) by \(d\) and introduces the inverse midpoint attenuation \(e^{d^2/(2\sigma_1^2)}\). Thus the diagonal plus leading cross term is the integral of
\[
 \left[4t\,w_0(u)+2e^{d^2/(2\sigma_1^2)}\operatorname{Re}
 (\zeta e^{i\theta-2idt})w_0(u-d)\right]|F|^2 .
\]
The exact residual cross term is \(2\operatorname{Re}(\zeta\bar F G)w_0\).

**Remainder.** For \(t\ge1\), spend half of \(4t|F|^2w_0\) to absorb the residual, leaving a negative majorant \(|\zeta|^2|G|^2 w_0/(2t)\). Its trace is finite: first integrate in \(t\), using
\[
 \int_1^\infty \frac{|g_1(e-t)|^2}{t}\,dt\le C/(1+e).
\]
This follows at large \(e\) by splitting at \(e/2\), bounding the lower region by its Gaussian tail and the upper region by \(2/e\). Then \(\int |\epsilon(e)|^2(1+e)^{-1}d\nu(e)<\infty\), since on each dyadic interval \([2^j,2^{j+1})\) the prefix bound makes its contribution \(O(2^{-2\eta j})\). No uniform unit-width spectral count is required.

**Leading symbol.** The retained symbol can be negative only if \(w_0(u-d)/w_0(u)>2t/K\), with \(K=2|\zeta|e^{d^2/(2\sigma_1^2)}\). Its negative magnitude is at most \(K w_0(u-d)\) there. Under this shifted Gaussian, the ratio has \(N\)th moment \(\exp[N(N+1)d^2/(2\sigma_0^2)]\), so its weighted tail is \(O(t^{-N})\) for any fixed \(N>0\). The trace of the \(F\) feature at fixed \(t,u\) is \(O(1+t)\) for \(t\ge1\), by integrating the Gaussian against the prefix bound (split \(e\le2t+2\) and the tails). Choose \(N>2\). At \(t<1\), both \(F\) and \(G\) traces have Gaussian decay for large negative \(t\), because \(e\ge0\); all omitted negative terms there are finite, even with linear \(|t|\). Thus the reformulated kernel is bounded below by a positive trace-class cost \(-D\) in each chosen electron channel.

**Result.** Pauli exclusion implies \(\mathrm{Tr}(\gamma D)\le\mathrm{Tr}D\) for \(0\le\gamma\le I\). Either directional Gaussian stress at the fixed sphere therefore has a finite state-independent lower bound without a particle-count or total-energy cap in this sector. The core inequality extends on the natural feature form by monotone exhaustion of the positive terms after adding the finite negative cost, allowing \(+\infty\), not divergent negative expectation. No closure, sharp constant, variance bound, or uniform bound in \(\kappa\), \(r_*\) or \(\sigma\) is asserted.

\newpage

## 3. Falsification checks and scientific boundary

The replay checks the fixed-order Bessel differential system and Wronskian for six signed angular indices, and reconstructs both radius-18 TOV profiles using the CP179 EOS \(p=\rho-\rho_s\) and central ratios 0.14 and 0.32. These ODE integrations are numerical, not new interval certificates. At \(r_*=4\), compare areal-radius solutions in Prüfer angle and separately in Cartesian components with changed tolerance and origin seed. The latter check agrees to within \(10^{-7}\) on selected frequencies. The optical lengths are 5.54384 and 7.21233 in the chosen units.

| Model | Largest optical ratio error at \(\omega=8\) | At \(\omega=512\) | Largest error using \(\omega r_*\) at 512 |
|:--|--:|--:|--:|
| Lower central pressure | 0.3920 | 0.005014 | 1.8892 |
| Higher central pressure | 0.3179 | 0.004354 | 1.9923 |

The table uses \(\kappa=\pm1,\pm3\). A high-frequency phase taken from areal radius does not recover the observed ratio. These finite sweeps test the conventions and can expose a false phase, but the trace-class conclusion comes from the analysis above.

**Implication for Issue #14.** The previously divergent estimate obtained by retaining only the instantaneous negative branch cannot establish unbounded negative stress at a fixed sphere even in these curved stars. That is a correction to a proof strategy, not a no-go theorem for matter sourcing collapse reversal. No all-channel sum, compact time gate, moving observer or ray, vacuum or pair sector, interacting matter, focusing integral, or gravitational backreaction is bounded here. A quantitative angular sum would require estimates uniform in the angular barrier, including where \(|\kappa|\) is comparable to the local frequency times radius. A first falsifier is to test whether the fixed-angle phase comparison fails in this turning-point regime; it should not be extrapolated there.

**Primary context:** [Brunnhuber, Eckhardt, Kostenko and Teschl](https://arxiv.org/abs/1305.3099) develop the singular Dirac spectral transform and perturbed radial estimates; we use related spectral ideas, not their theorem as a null-stress bound. [Dawson–Fewster](https://arxiv.org/abs/gr-qc/0604106) bounds ordinary Dirac energy density along timelike trajectories; this is a restricted radial null contraction. No priority claim.

**Replay:** `OPENBLAS_NUM_THREADS=1 python verify.py`; requires NumPy and SciPy. See the preregistration and ledger for the proof, numerical, and open boundaries.
