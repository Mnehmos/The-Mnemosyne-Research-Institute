# Ernest Flagship 01 · CP183 · The cost of negative stress in one light direction
**December 14, 2026 UTC · Refs #14**

**KISS.** Keeping the flow of energy stopped the previous proof from bounding a single light direction with no budget. A budget restores a bound for ordinary electrons in each chosen angular channel: each doubling of the available energy adds only a fixed amount to the upper bound on the deficit. Even an arbitrarily small positive moment of total energy is enough to make the reading finite below. In a flat benchmark, the full stress can be much less negative than its isolated negative term. Neither result bounds a moving light ray or demonstrates a bounce.

## 1. A directional bound at a fixed sphere

Use the continuum and conventions of [CP182](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/203). Fix a nonzero radius strictly inside the static star, a fixed nonzero radial Dirac angular index \(\kappa\) (including its magnetic multiplet), and one species of ordinary rotationally invariant positive-frequency electrons. Define local frequency \(e=\omega/\alpha_*\) in units with particle mass, \(\hbar\), and \(c\) equal to one. The spectral measure \(d\nu(e)\) already includes the squared local amplitude of the two radial components and satisfies \(\nu([e_0,B])\le A(B+b)\) for fixed \(A,b,e_0>0\). In the spectral Hilbert space let \(u(e)\) be the corresponding unit column; on amplitude zeros its choice is irrelevant. This is an ordinary-electron source relative to the reference vacuum, not the total renormalized stress. For a Gaussian or an even real smooth compact gate \(f\) with average weight \(f^2\), write \(g\) for the real even Schwartz feature (normalized convolution square root in the Gaussian case, the unitary Fourier transform of \(f\) otherwise).

At fixed radius each signed radial null contraction has exact Hermitian midpoint feature \(L_\pm(t)=2t(I\pm iS)+M\) with \(S=\begin{pmatrix}0&1\\-1&0\end{pmatrix}\), \(M=\begin{pmatrix}-1&-\kappa/r_*\\-\kappa/r_*&1\end{pmatrix}\). The frequency midpoint identity follows from reflecting \(t\) about \((e+e')/2\) in the product \(g(e-t)g(e'-t)\). It holds before any cutoff. The negative part \([L_\pm(t)]_-\) means the positive semidefinite matrix of magnitudes of negative eigenvalues for the chosen sign. Its norm is
\[
 h(t)=\sqrt{4t^2+\mu^2}-2t,\qquad \mu^2=1+\kappa^2/r_*^2.
\]
Thus \(h(t)\le\mu^2/(4t)\) for \(t>0\), and \(h(t)\le4|t|+\mu\) for \(t\le0\). Its trace divergence in the unweighted flat case is real, but does not yet say what the **whole** directional form does.

**Energy bands before counting particles.** Partition the positive spectrum into a low block below 2 and disjoint dyadic intervals \(I_j=[B,2B)\) with \(B=2^j\ge2\). Let \(F_j(t)=\int_{I_j}g(e-t)u(e)\phi(e)d\nu(e)\). Apply Cauchy–Schwarz to \([L_\pm(t)]_-^{1/2}\sum_jF_j\) with positive weights \(w_j(t)=(1+\operatorname{dist}(t,I_j))^{-2}\). Their row sum is uniformly bounded: at most two intervals straddle a point or its nearest boundary, and on either side further intervals have at least unit spacing. Include the low interval at finite cost. The single negative form is bounded by the direct sum of positive block forms \(D_j\) obtained by inserting \(w_j^{-1}\) inside that block's squared feature integral. In each block \(w_j^{-1}\le(1+|t-e|)^2\) for each energy on its diagonal. Let \(C_\kappa=|\kappa|/(2\pi)\). Then
\[
 \operatorname{Tr}D_j\le C\int_{I_j}d\nu(e)\int_{\mathbb R}h(t)(1+|t-e|)^2|g(e-t)|^2\,dt.
\]
The constants absorb the magnetic normalization if it is not already included in the Hilbert-space representation; the comparison uses it once. For \(t\ge e/2\) the inner integral is \(O(1/e)\) at hard \(e\). For \(t<e/2\), use the linear bound on \(h\) and \(|e-t|\ge e/2\), which gives faster-than-power decay. Therefore \(\operatorname{Tr}D_j\le K\) uniformly, including the low block by direct integration. This proof does not require a uniform unit-cell occupancy estimate or ignore cross-band terms.

\newpage

## 2. From band costs to a logarithmic energy budget

By Pauli, \(d\Gamma(D_j)\) is at most \(K\) in an occupied band and zero if the band is empty, regardless of the number of radial modes in it. For the hard bands use the commuting coarse energy \(\widetilde H=\sum_j BN_j\le H_*\), where \(H_*=d\Gamma(e)\) and \(N_j\) is the band count. Each block cost commutes with all band counts. At a **fixed configuration value** \(M\) of the coarse energy, there are at most \(O(1+\log\Lambda)\) bands up to energy \(\Lambda\); the occupied bands above that each cost coarse energy at least \(\Lambda\), so cost at most \(KM/\Lambda\) in total. Choose \(\Lambda\asymp2+M\) *before* the expectation:
\[
 Q_\pm \ge -C_{r_*,\kappa,f}\,[1+\log(2+H_*)]
\]
as an inequality of forms. A finite total moment \(\langle H_*^s\rangle\le U\), any \(s>0\), now bounds the mean below. For \(0<s\le1\), \(\langle\log(1+H_*)\rangle\le s^{-1}\log(1+U)\); for \(s>1\) use \(\log(1+U^{1/s})\). Killing-energy budgets are equivalent here up to the fixed positive lapse. This is not an inequality for \(d\Gamma(e^s)\). On compact feature-center intervals the positive part is a finite trace by rapid decay and the prefix measure estimate. Exhaust those intervals monotonically, while the negative form is finite by the logarithmic bound. This defines the lower form on the stated state domain and does not imply any uniform upper bound or small fluctuations.

## 3. Keep both feature signs in a flat falsification test

At \(m=1,r_*=2,\kappa=-1\), use exact regular radial \(j_0,j_1\) waves with \(e=\sqrt{1+p^2}\), counting the magnetic multiplicity once. The matrix at two momenta is the signed Hermitian midpoint feature between their radial spinors times the Gaussian in transferred frequency; this computes the **full** operator rather than subtracting all negative features. Quadrature eigenvalue sums give candidate optimal filled-occupation deficits on the tested grid. Check both signs by complex conjugation, two grid refinements and reported rounding diagnostics. Relevant samples (finer grid):

| Gaussian width | Momentum cutoff | Full negative eigenvalue sum | Separated negative feature trace |
|--:|--:|--:|--:|
| 0.35 | 8 | 0.008244 | 0.018598 |
| 0.35 | 64 | 0.012443 | 0.022749 |
| 1.00 | 8 | 0.003312 | 0.007383 |
| 1.00 | 64 | 0.004823 | 0.011506 |

A separate moving **fixed-width** band \([B,B+16]\) diagnoses whether high-energy negative directions simply follow the isolated feature. At width 1, \(B\) times the full deficit falls from 0.00516 at \(B=32\) to 0.00000717 at \(B=8192\), while the scaled isolated trace rises from 0.0257 to 0.0316. At width 0.35 the scaled full result changes only from 0.0247 to 0.0280 on the same span. At higher long-gate energies the negative eigenvalues become comparable to the numerical threshold; do not infer exact positivity from a returned zero. The full operator and the isolated trace do not even show the same finite-band trend. These grids are not nested certified Galerkin bounds. They do not decide finiteness without a budget, or sharpness of the logarithmic ceiling. A single finite-width band does not represent all coupled dyadic shells.

**Scientific decision.** Resource control now resolves the directional fixed-radius bound in each selected electron channel, not focusing along a moving ray. For the no-budget question test a time-domain comparison in the exact flat radial basis: opposite chiral phases at large momentum behave like translated time envelopes that overlap the same Gaussian very differently. A rigorous estimate must control broader windows, band cross terms, and the finite-mass remainder, or exhibit a certified sequence of orthogonal negative states. Higher angular modes, pair terms, vacuum stress, stellar stability and formation are all separate. No collapse reversal is demonstrated.

**Primary context:** [Fewster–Roman](https://arxiv.org/abs/gr-qc/0209036) gives a null-contracted *scalar* inequality on a timelike trajectory; [Dawson–Fewster](https://arxiv.org/abs/gr-qc/0604106) concerns timelike Dirac energy density; [Bostelmann–Fewster](https://arxiv.org/abs/0812.4760) supplies related Hamiltonian-weighted operator inequalities. None is assumed to prove this partial-wave logarithmic bound. **Replay:** \texttt{OPENBLAS\_NUM\_THREADS=2 python verify.py}.
