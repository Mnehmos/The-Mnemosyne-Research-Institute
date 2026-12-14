# Ernest Flagship 01 · CP184 · The full flat directional stress has a floor
**December 14, 2026 UTC · Refs #14**

**KISS.** The previous proof gave an infinite trace after throwing away the positive part of the stress. Keeping that part changes the answer. In flat spacetime, at a fixed radius and in any one fixed angular channel of ordinary electrons, either radial null stress has a finite lower bound after Gaussian time averaging, even with no energy budget. The large negative contribution that seemed possible is pushed into the Gaussian's far tails. This is not yet a result for a star, a moving light ray, or collapse reversal.

## 1. Exact radial wave and a shifted Gaussian

Use Minkowski spacetime, natural units, mass \(m\ge0\), fixed \(r>0\), one rotationally invariant ordinary positive-frequency electron sector and fixed radial Dirac index \(\kappa\ne0\) (including magnetic multiplicity). Take \(k_\pm=(1,\pm\hat r)\) in the fixed spherical orthonormal frame. Evaluate each on the static sphere and average over proper time with a normalized Gaussian of width \(\sigma>0\). This is a timelike sampling trajectory of a null contraction, not a null-trajectory average. The observable has no anomalous, antiparticle or vacuum component in this restricted setting. Pauli is \(0\le\gamma\le I\).

Let \(E=\sqrt{p^2+m^2}\), \(\ell=\kappa\) for \(\kappa>0\), and \(\ell=-\kappa-1\) otherwise. The real momentum-normalized regular waves may be taken as \(g=\sqrt{(E+m)/(\pi E)}\,pr j_\ell(pr)\), \(h=\operatorname{sgn}\kappa\sqrt{(E-m)/(\pi E)}\,pr j_{\ell-\operatorname{sgn}\kappa}(pr)\), before the common physical \(1/r\) and magnetic factor. The lower sign follows from \(h=(g'+\kappa g/r)/(E+m)\). At large \(p\), \(g,h\) approach \(1/\sqrt\pi\) times \(\sin(pr-\ell\pi/2),\cos(pr-\ell\pi/2)\), with \(O_{r,m,\kappa}(1/E)\) remainders, by the fixed-order spherical Bessel asymptotics and \(p=E+O(1/E)\). The functions are bounded for fixed radius and channel, including \(p\downarrow0\).

The directional midpoint matrix from [CP182](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/203) is \(2t(I\pm iS)+M\), now with \(M_{11}=-m,M_{22}=m,M_{12}=M_{21}=-\kappa/r\) and \(S=\begin{pmatrix}0&1\\-1&0\end{pmatrix}\). The chiral basis diagonalizes \(I\pm iS\) with eigenvalues 2 and 0; \(M\) is off-diagonal with entry \(\zeta\) of modulus \(\sqrt{m^2+(\kappa/r)^2}\). The corresponding mode legs are \(c,\bar c\), with \(c=(g\pm ih)/\sqrt2\) and the fixed physical and magnetic factors absorbed in the legs. Their ratio is
\[
 R(E)=\frac{\bar c}{c}=R_0(E)+\epsilon(E),\qquad R_0(E)=e^{i\theta}e^{-2idE},
 \quad d\in\{-r,r\},\qquad |\epsilon(E)|\le C/(1+E).
\]
The previous asymptotic gives this bound at large \(E\); at finite energy ratios have modulus one, and a choice at amplitude zeros is immaterial.

Write \(\delta=E-E'\), split \(\sigma^2=\sigma_0^2+\sigma_1^2\) with each positive, and use \(w_0(u)\), the normalized time Gaussian of width \(\sigma_0\), and \(g_1(E-t)=(2\sigma_1^2/\pi)^{1/4}e^{-\sigma_1^2(E-t)^2}\). The product integral in \(t\) gives the Gaussian transfer for \(\sigma_1\), centered at \((E+E')/2\) with variance \(1/(4\sigma_1^2)\); the \(u\) integral gives the transfer for \(\sigma_0\). Denote by \(X(t,u)\) the wavepacket amplitude against \(g_1(E-t)e^{-iuE}c(p)\), and by \(Y(t,u)\) the same amplitude with the extra leg multiplier \(\epsilon(E)\). The exact sum of the diagonal and the leading cross term then has **scalar** symbol on \(|X|^2\)
\[
 4t,w_0(u)+2e^{d^2/(2\sigma_1^2)}
 \operatorname{Re}[\zeta e^{i\theta}e^{-2idt}]\,w_0(u-d).
\]
This follows from \(\zeta R_0(E')+\bar\zeta\bar R_0(E)=2e^{id\delta}\operatorname{Re}[\zeta e^{i\theta}e^{-id(E+E')}]\). The displayed exponential in the symbol exactly undoes Gaussian attenuation of the cosine; no plane-wave truncation or finite-band approximation is made in this step.

\newpage

## 2. Keep positive frequencies while bounding both errors

The remaining cross term is \(2\operatorname{Re}(\zeta\bar X Y) w_0(u)\). For \(t\ge1\) bound it below by \(-2t |X|^2w_0- |\zeta|^2|Y|^2 w_0/(2t)\). This spends half of the positive \(4t\) term. For \(t<1\) use the fixed-weight inequality \(-(|X|^2+|\zeta|^2|Y|^2) w_0\) instead. The negative terms thus replaced are positive trace-class operators after changing sign. To see this, the rank-one \(X\) feature norm squared is
\[
 N(t)=\int_0^\infty |c(p)|^2 g_1(E-t)^2\,dp .
\]
It is bounded uniformly in \(t\), with a Gaussian tail as \(t\to-\infty\): on bounded \(p\) use bounded amplitude; for \(p\) large \(dp/dE\) is bounded. The analogous \(Y\) norm is \(O((1+t)^{-2})\) at high positive \(t\), by splitting \(E\ge t/2\) from its Gaussian complement and using the exact phase-error bound. Hence its high integral with \(1/t\) converges. For \(t<1\), the Gaussian at large negative \(t\) integrates every linear symbol prefactor. These estimates include \(m=0\) and do not invoke an occupation-energy inequality.

It remains to control the leading scalar symbol at \(t\ge1\) with the retained \(2t\,w_0(u)\). Put \(K=2|\zeta|e^{d^2/(2\sigma_1^2)}\). The symbol is negative only where \(w_0(u-d)/w_0(u)>2t/K\), and its negative magnitude is bounded by \(K w_0(u-d)\) on that set. Directly for every \(N>1\),
\[
 \int w_0(u-d)\mathbf1_{w_0(u-d)/w_0(u)>b}\,du
 \le b^{-N}\exp[N(N+1)d^2/(2\sigma_0^2)] .
\]
This is Markov's inequality applied to the exponential-linear Gaussian ratio, under the probability measure with shifted mean \(d\). Since the rank-one \(X\) norm is uniformly bounded and \(\int_1^\infty t^{-N}dt<\infty\), the negative part of the *retained full symbol* has finite trace. The earlier divergent negative eigenbranch arose from discarding a positive part before making the translation comparison.

**Theorem.** For every fixed \(r>0,\sigma>0,m\ge0\) and \(\kappa\ne0\), the flat Gaussian-sampled individual radial null contraction has a finite state-independent lower bound in the ordinary positive-electron channel. More explicitly, on the test core the operator is bounded below by \(-D\) with \(D\ge0\) trace class in the radial one-body Hilbert space. Second quantization and Pauli give \(\langle Q_\pm\rangle\ge-\operatorname{Tr}D\), independent of electron count or energy. The lower form also extends via monotone exhaustion of positive features and the bounded negative trace, allowing \(+\infty\) on states outside a finite-positive-mean domain. There is no claim of a sharp constant or a full angular sum. The rough constants may grow very quickly at small \(\sigma/r\); CP183's slow turnover at small width is not contradicted by this existence result.

## 3. Checks and the next falsifiable step

The replay computes both signs of the exact chiral change of basis and the Gaussian midpoint phase identity on random momentum pairs, checks the shifted Gaussian ratio moment, and uses exact spherical Bessel modes for 36 fixed \((m,r,\kappa)\) choices. The worst combined basis/midpoint residue was \(2.8\times10^{-13}\) rounded up; the ratio moment agreed within \(1.2\times10^{-15}\) relative. The exact phase error decreases as bounded by \(C/E\) in the test windows. The finite trace theorem follows from the displayed estimates, not from those finite numerical windows.

**Next in Issue #14.** For a prescribed star, replace flat phase \(pr\) by a high-energy optical phase. Check regular-center matching and whether the exact local chiral ratio is a fixed-delay affine frequency phase plus an inverse power of local frequency, with quantitative bounds on the spectral measure. This would test this proof's physical scope before any varying-radius trajectory. No claim about dynamics, matter admissibility in a collapsing star, or a new expanding region follows from this fixed-sphere free-particle comparator.

**Primary context:** [Fewster–Roman](https://arxiv.org/abs/gr-qc/0209036) concerns the scalar null-contracted stress sampled in time; [Fewster–Mistry](https://arxiv.org/abs/gr-qc/0307098) treats Dirac ordinary energy density. The exact flat spherical solutions and Gaussian moment identities used here are standard mathematical ingredients. No priority claim. **Replay:** \texttt{OPENBLAS\_NUM\_THREADS=2 python verify.py}.
