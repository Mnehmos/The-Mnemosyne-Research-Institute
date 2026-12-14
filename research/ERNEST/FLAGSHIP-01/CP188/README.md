# Ernest Flagship 01 · CP188 · Mean energy restores the directional floor
**December 14, 2026 UTC · Refs #14**

**KISS.** The arbitrarily negative reading in CP187 costs energy. In this flat free-electron test, capping average total energy restores a lower bound for either radial null-stress reading. Every weaker positive energy moment can still be defeated by making an increasingly energetic electron increasingly rare. For the first-node limiting packet family, the other light direction carries at least 13.93 times as much positive stress as the chosen direction carries negative stress. This is not a model of a collapsing star.

## 1. Observable and theorem

Use the sphere-averaged radial null contractions \(Q_s\) for \(s=\pm1\) at a fixed Minkowski sphere \(r>0\), with unit local time-component null vectors. Average in static proper time with a normalized Gaussian of width \(\sigma>0\). Use the ordinary positive-frequency **electron-only** term of the normal-ordered free Dirac stress (mass \(m\ge0\)), with all angular and magnetic channels. Let \(H=d\Gamma(E)\) denote total free electron energy.

**Sharp exponent.** For \(U>0\) and \(t>0\) the lower bound under \(\langle H^t\rangle\le U\) is finite for either sign if and only if \(t\ge1\). Specifically, \(Q_s\ge-C_{m,r,\sigma}H\) in lower quadratic-form order. This is an expectation-value bound, not a fluctuation or finite upper-mean statement. Set \(r=1\) in the calculation, so dimensionless momentum, energy, mass and width are \(pr,Er,mr,\sigma/r\); restore \(r^{-4}\) for stress.

In the conventions of [CP184](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/205) and [CP187](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/208), suppress \(1/(4\pi^2)\) at \(r=1\). Set \(z=p\), \(E=\sqrt{z^2+m^2}\), and \(\ell=\kappa\) for \(\kappa>0\) or \(-\kappa-1\) otherwise. With \(k=|\kappa|\), \(\eta=\operatorname{sgn}(\kappa)\), \(\tilde s=\eta s\), define
\[
 G=\sqrt{1+m/E}\,zj_\ell(z),\qquad
 V=\sqrt{1+m/E}\,\frac{z}{E+m}\,zj_{\ell-\eta}(z),\qquad
 f=(G+V)/2,\quad d=V-G .
\]
The lower component sign is changed by \(\eta\), so the angular cross term is \(-k\) on both branches. A prime in the bilinear below means evaluation at \(p'\), not differentiation. The exact midpoint matrix gives the kernel \(M e^{-b^2(E-E')^2/2}\), where \(b=\sigma/r\) and
\[
 M=2(E+E'-k)ff'+\tfrac12(E+E'+k)dd'
   +i\tilde s(E+E')(fd'-df')+m(fd'+df').
\]
The angular blocks are diagonal after averaging the sphere; the magnetic multiplicity is not a multiplier on a single electron's expectation.

## 2. Uniform estimates on the exact radial legs

With constants allowed to depend on fixed \(m\), but uniform in momentum and angular index, we need
\[
 |f|\lesssim (1+E)^{1/6},\quad |d|\lesssim1,\quad
 (|f|+|d|)/\sqrt E\lesssim_N(1+k)^{-N}
 \quad\text{if } E<1\ \text{or } E<3k/4 .
\]
Write \(g=zj_\ell(z)=\sqrt{\pi z/2}\,J_\nu(z)\) with \(\nu=\ell+1/2=k\pm1/2\). On compact positive intervals in \(z/\nu\) containing the turn, the [uniform Airy expansions for value and derivative](https://dlmf.nist.gov/10.20) give envelopes
\[
 |g|\lesssim\nu^{1/6}(1+\nu^{2/3}|z/\nu-1|)^{-1/4},\quad
 |dg/dz|\lesssim\nu^{-1/6}(1+\nu^{2/3}|z/\nu-1|)^{1/4}.
\]
They also give exponential decay on fixed subturning fractions. The turning coordinate is smooth with nonzero derivative at the turn, so locally its magnitude is comparable to \(|1-z/\nu|\). The Airy derivative term is subleading in the value expansion, and the Airy value term is subleading in the derivative expansion on these compact intervals. Differentiating the conversion factor \(\sqrt z\) adds \(g/(2z)\). Above the compact interval [CP186's uniform oscillatory estimate](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/207) gives bounded \(g,dg/dz\). By the exact adjacent-order recurrence, \(V/\sqrt{1+m/E}=(z/(E+m))(\eta\,dg/dz+(k/z)g)\). For \(z\ge\nu/2\), the difference \(d\) is thus bounded by a derivative, \(|k/z-1||g|\), and \(O_m((1+z)^{-1})(k/z)|g|\), each uniformly bounded.

For \(z\le\nu/2\) use the absolute series bound \(|J_\nu(z)|\le(z/2)^\nu e^{z^2/[4(\nu+1)]}/\Gamma(\nu+1)\). It works for adjacent orders too since \(z\le0.55(\nu\pm1)\) for large \(k\); Stirling gives exponential suppression. At \(z\le1\), retaining the small-\(z\) power gives \(zj_\ell\) and the adjacent \(zj_{\ell-\eta}\) of order \(O_N(z(1+k)^{-N})\), which handles \(1/\sqrt E\) even for \(m=0\). On the compact remaining region \(\nu/2\le z\le3k/4\), the Airy estimate is exponentially suppressed for sufficiently large \(k\). Finitely many small channels follow from their regular spherical modes and fixed-order asymptotics. These estimates justify both angular signs and the low-energy limit.

\newpage

## 3. Positive square and the mean-energy bound

On a high leg \(E\ge\max(1,3k/4)\), put \(A=2E-k\), so \(2E/3\le A\le2E\). Define
\[
 u(p)=\sqrt{2A}\,f + i\tilde s\,\frac{2E}{\sqrt{2A}}d ,
\]
and put \(u=0\) on low legs. Subtract the positive kernel \(\overline{u(p)}u(p')e^{-b^2(E-E')^2/2}\) from the exact kernel. Positivity is the Gaussian's Fourier representation against a nonnegative time weight. It remains to bound the residual after division by \(\sqrt{EE'}\).

For comparable high legs, the \(ff'\) coefficient of the subtraction remainder is \((\sqrt A-\sqrt{A'})^2\lesssim\Delta^2/(E+E')\), where \(\Delta=E-E'\). The \(dd'\) coefficient is \(O(E+E')\). The coefficient of \(i\tilde s fd'\) is bounded by
\[
 |E+E'-2E'\sqrt{A/A'}|
 \le |\Delta|+2E'|A-A'|/A'\le7|\Delta| ,
\]
and its conjugate analogue for \(df'\) has the same bound. Mass terms are unchanged. The uniform radial bounds now give \(C(1+|\Delta|)^2\) before the Gaussian. When high legs are not comparable within a factor two, \(E+E'\le3|\Delta|\) and \(k\lesssim E+E'\), allowing the same polynomial bound on the unsimplified energy-normalized terms. In particular \(f/\sqrt E,d/\sqrt E\) are bounded and \(u/\sqrt E=O((1+E)^{1/6})\). With any low leg there is no subtracted feature; if \(1+E,1+E'\) are comparable, both energies are \(O(1+k)\) and the low leg's divided amplitude absorbs every polynomial in \(k\). Otherwise both energies are \(O(1+|\Delta|)\) and the same decay absorbs the independent \(k\). Hence
\[
 |R_\kappa(p,p')|\le C_m(1+|\Delta|)^2 e^{-b^2\Delta^2/2}.
\]
The symmetric absolute row/column bound integrates uniformly in \(dp'\): use a bounded interval for \(p'\le m+1\), then \(dp'/dE'\le\sqrt2\) and Gaussian integrability for larger \(p'\). Schur's test bounds the normalized residual on the angular direct sum by a common constant, not by summing channel constants. Restoring the two \(\sqrt E\) weights and keeping the positive Gram term gives \(-CE\) as a one-body lower bound. Second quantization bounds the total by \(-CH\). Jensen gives \(\langle H\rangle\le U^{1/t}\) for \(t\ge1\).

The starting core consists of smooth compact radial packets and finitely many occupied channels. If \(\langle H\rangle\) is finite, \(E^{1/2}\gamma E^{1/2}\) is positive trace class for the one-particle density, so the weighted residual trace is unambiguous. The energy-normalized Gaussian feature map is closable: smooth compact time tests lie in its adjoint domain because their Gaussian-weighted Fourier transforms decay rapidly against the polynomial mode leg. These tests with finite angular support are dense. The positive Gram form can have value \(+\infty\); adding the bounded energy-weighted residual still defines an extended lower mean. No everywhere-finite operator assertion is made.

## 4. Strict failure below the mean

Take \(\kappa=\ell>0\) and a zero \(z_*\) with \(q_*=\sqrt{1-\ell(\ell+1)/z_*^2}\) in a fixed compact interval \(0<q_0\le q_*\le q_1\). The radial Bessel ODE at fixed offsets \(x=z-z_*\), with initial slope scaled to one, gives the following limiting legs after dividing by \(g'_*=(dg/dz)(z_*)\):
\[
 G\ \leadsto\ \frac{\sin(q_* x)}{q_*},\qquad
 V\ \leadsto\ \cos(q_*x)+\sqrt{1-q_*^2}\,\frac{\sin(q_*x)}{q_*}.
\]
The errors vanish uniformly on fixed compact offset support and uniformly in the band: the ODE coefficient differs from \(q_*^2\) by \(O(1/\ell)\), \(\ell/z\) approaches \(\sqrt{1-q_*^2}\), \(m\) is fixed, and energy differences approach \(x-x'\). For the exact zero count, the \(z\) band has length proportional to \(\ell\). Sturm comparison gives gaps at most \(\pi/q_0\) and at least \(\pi/q_1\) inside it, with at most \(O(1)\) end effects in the lower count. [CP186](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/207) gives \(g=q^{-1/2}\sin\phi+O(1/z)\) and \(dg/dz=q^{1/2}\cos\phi+O(1/z)\); thus \(|g'_*|^2=q_*+o(1)\) at a zero in the fixed band.

The compact-packet full kernel is continuous down to \(q_*=0\), where it is the strict negative CP187 test. For each \(b\), first choose that compact frequency packet; then choose a sufficiently small closed positive band \([q_0,q_1]\) where its reading stays strictly negative. The normalized form is multiplied by \(z_*|g'_*|^2/(4\pi^2)\) at \(r=1\), so an exact packet gives \(Q_s\le-c\ell\), with moment \(M_{\ell,t}=\langle H^t\rangle\asymp\ell^t\) from its spectral support. Equal probability across its magnetic substates gives rotational invariance. Use the conjugate packet for the other sign. Mix that one electron with vacuum at probability \(U/M_{\ell,t}\) for sufficiently large \(\ell\): the exact budget is \(U\), the stress diverges below as \(-c'\ell^{1-t}\) for \(t<1\), and the mixture is charge-block-diagonal, not coherent between different charges. At a hard large energy cap in the one-electron sector, this construction and the lower bound give a linear-in-cap negative scale.

\newpage

A many-electron control is also possible: shrink \(q_1\) so the minimum node spacing exceeds the compact packet's momentum support width. Fill the orthogonal packets at disjoint radial nodes, and all magnetic substates in \(\ell\in[L,2L]\). There are order \(L^3\) occupied orbitals, each with stress \(\le-cL\) in the chosen direction and energy \(\le CL\). The rotationally invariant Slater state has deficit at least \(cL^4\) and energy at most \(CL^4\), consistent with the linear law. This is not needed to defeat the weaker moments.

## 5. Same-packet cost in the first-node limiting family

For the CP187 limiting packet let \(B=\int w_b|\psi|^2\), \(D=\int w_b|\psi'|^2\). The two readings, divided by \(2\pi\), are \(S\pm C\), with \(S=2D+(3/2)B\) and \(|C|\le4\sqrt{BD}\) by Cauchy–Schwarz. At \(D/B=3/4\) the ratio \(|C|/S\) has upper limit \(2/\sqrt3\). Whenever one reading is negative, its deficit divided by the positive other reading is at most
\[
 (2-\sqrt3)/(2+\sqrt3)=7-4\sqrt3\simeq0.0717968.
\]
For fixed \(b>0\), the profiles \(\psi_L\propto e^{-c\tau-\tau^2/(2L^2)}\), \(c=\sqrt3/2\), approach \(\psi'=-c\psi\) in the Gaussian-weighted relative norms by dominated convergence on the unnormalized profile. Ordinary \(L^2\) normalization leaves the ratio unchanged; signal strength can become tiny. For each finite \(L\), smooth compact-frequency approximation preserves the ratio to arbitrary accuracy. This proves sharpness in the **first-node limiting family only**, not a general two-direction law.

## 6. Falsification controls and what matters for collapse

Exact spherical Bessel tests include both direction readings, masses 0 and 1, angular orders through 65536, and five Gaussian widths. For \(q_*\in[.12,.18]\) the exact zero counts at \(\ell=4096,8192,16384,32768,65536\) are \(1,4,7,15,30\). At \(b=2\), the last tested node gives massless physical stress −0.000707 at order 4096 and −0.01270 at 65536, \(r=1\). First-node quadrature refinement changed the scaled forms by at most \(2.84\times10^{-12}\). The exact Gaussian directional-cost integral is used when the signal is too small for direct finite quadrature. An independent Schur subtraction samples positive and negative \(\kappa\), masses 0 and 1, low energy including \(p\to0\), and turning and far-oscillatory momenta. Its maximum sampled normalized residual row integrals, before the common radial factor, are 8.8641, 2.5104 and 1.3023 at widths .3, 1 and 2. These are numerical diagnostics, not certified constants.

**Issue #14 implication.** Uncapped flat negative readings do not establish an economical source for a star. Next check whether curved radial modes retain the uniform difference bound and how the spectral measure and local redshift affect the square subtraction on the certified static stars. No interacting matter, full field with pair sectors, moving-ray, simultaneous expansion, backreaction or formation result is claimed. The benchmark says nothing yet about sustained expansion.

**Primary context.** [NIST DLMF turning expansions](https://dlmf.nist.gov/10.20), [spherical Bessel recurrences](https://dlmf.nist.gov/10.51). [Fewster–Mistry](https://arxiv.org/abs/gr-qc/0307098) controls Dirac \(T_{00}\), not this contraction; [Fewster–Roman](https://arxiv.org/abs/gr-qc/0209036) concerns scalar null stress. No priority or external validation claim. See the ledger and environment for the replay.
