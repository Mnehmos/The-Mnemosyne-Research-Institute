# CP061: continuum density constraints and a quantitative outward-flow escape test

## Geometry and proposed falsification

Use the CP057–060 conventions. The regular contracting proper-flat radial slice has areal radius \(r\) equal to proper distance from the center, \(v=-n(r)\ge0\), and \(q=2\mu/r=v^2\). Here \(J\) is positive outward, \(d=8\pi G r^2\rho\), \(j=8\pi G r^2J\), and \((rq)'=d_{\rm tot}-v j_{\rm tot}\). At an outgoing marginal tangent \(R\), \(q(R)=1\), \(d_{\rm tot}(R)-j_{\rm tot}(R)=1\), and the upward-turn test is \(z=4\pi G R^2(\rho-P_r)>1\). The canonical massless scalar has \(d_s\ge |j_s|\) and \(\rho_s-P_{r,s}=0\). Let \(q\le1\) through \(s>R\), i.e. no strictly trapped sphere on the tested contracting slice through that outer radius. The proofs are necessary conditions for an upward-going tangent, not a claim about every possible bounce path.

With inward total current from the center through \(s\), \((rq)'\ge d_D\), so the first candidate cut is \(q_D(s)=s^{-1}\int_0^s d_D\,dr\le1\). At the tangent, inward total current also gives \(d_D(R)\le1\). For the second cut, use the exact \(R q(R)=R\) rather than relaxing the enclosed mass at \(R\). It gives
\[
 \bar d_D=\frac{1}{s-R}\int_R^s d_D\,dr\le 1+\overline{v j_{\rm tot}-d_s},
\]
where the overbar averages across that exterior shell. Only the shell current (and the target's local condition) needs to be inward for \(\bar d_D\le1\). This condition is not a global nonnegative Dirac-density assumption. For any canonical massless scalar counterflow with \(0\le v\le1\), \(\overline{v j_{\rm tot}-d_s}\le\overline{v j_D}\). Also \(d_D(R)-1\le j_{\rm tot}(R)\) without a sign assumption.

In all tests the auxiliary free Dirac comparator has \(m=1\), arbitrary complex \(y=(2GE)^{1/2}c\in L^2([0,4],dp)\) with \(\|y\|^2\le H=\Lambda R\) and its local radial amplitudes coincide with the slice on the tested region. This includes the axial-neutral singlet sector and optional independent canonical **massless** scalar. It does not identify the auxiliary free-energy cap with stellar ADM mass. See CP060 for the finite-volume bridge under a bounded spectral tail outside a flat interior.

## Dual test

The evaluation operator \(F(r):\mathbb C^4\to L^2\) has columns \(f,h,Ef,Eh\) with
\[
 f=\frac{\sqrt{E+1}}{\sqrt\pi E}\sin(pr),\qquad h=\frac{p}{\sqrt\pi E\sqrt{E+1}}[\cos(pr)-\operatorname{sinc}(pr)],\qquad E=\sqrt{1+p^2}.
\]
At radius \(R\) the nonzero block of \(B\) is \(\begin{pmatrix}1&-1/R\\-1/R&-1\end{pmatrix}\) in positions 1 and 2. \(D\) has identity off-diagonal \(2\times2\) blocks and zeros on the diagonal. The target score is \(z=\langle y,F(R)BF(R)^*y\rangle\); \(d_D(r)=\langle y,F(r)DF(r)^*y\rangle\). Let \(Q_{a,s}=(s-a)^{-1}\int_a^s F(r)DF(r)^*dr\), for \(a=0\) or \(R\). If \(H T\preceq (z_c-t-u)I\) for \(t,u\ge0\), \(z_c>t+u\), and
\[
 T=F(R)(B-tD)F(R)^*-u Q_{a,s},
\]
then \(z\le z_c+t(d_D(R)-1)+u(\langle y,Q_{a,s}y\rangle-1)\). To infer this, use the positive upper bound on \(T\) together with the cap, not a normalized ansatz. This works for complex profiles and positive trace-class mixtures with the same cap. The two necessary density inequalities give \(z\le z_c\). For the shell cut, more generally the proof gives
\[
 z \le z_c + t j_{\rm tot}(R) + u\,\overline{v j_D}.
\]
Thus, if flux at the tangent is inward but a larger shell is allowed to carry outward flow, a turn would still require \(\overline{v j_D}>(1-z_c)/u\). Scalar outward flux cannot pay this bill because its contribution \(v j_s-d_s\) is nonpositive. This is a necessary lower bound, not a constructed outgoing solution.

## Rigorous operator approximation

Use the six-point Gauss–Legendre nodes on each of \(N\) equal momentum panels. A polynomial of degree at most five on each panel is represented by its values at those six nodes times square roots of the positive quadrature weights. Exactness through degree 11 makes this an isometry into \(\mathbb C^{6N}\). Replace each evaluation column by its polynomial interpolant, without restricting the admissible \(y\). For real momenta every column of \(\partial_r^k F\) is bounded pointwise by \(4^k\) times the corresponding prefactor bounds \(0.8,\,2/\sqrt{4\pi},\,1.28,\,2\). For \(k\ge1\) the sinc cosine-integral representation gives the same envelope. Hence \(\|\partial_r^k F\|\le 6\cdot 4^k\).

For a uniform interpolation error, center a complex p disk of radius \(1/3\) at each real \(p\in[0,4]\). \(2/3\le|E|\le4.5\), \(\operatorname{Re} E>0\), and the square root of \(E+1\) is analytic with \(|E+1|\ge1\). Bound the four analytic column functions by \(e^{r/3}(2,8,1.4,5)\) using \(|p|\le13/3\), \(|\sin|,|\cos|\le e^{r/3}\), and the sinc integral. Cauchy's derivative bound and the real interpolation remainder multiply these by \((6/N)^6\cdot16/231\) since the monic nodal polynomial is the \(P_6\) rescaling, with \(|P_6|\le1\) on \([-1,1]\). Taking the four-column \(L^2\) sum, the uniform operator error is bounded by
\[
 \delta=20e^{\max(R,s)/3}\,(16/231)\,(6/N)^6 .
\]
All columns are real on the real interval. Consequently \(\|F A F^*-\tilde F A\tilde F^*\|\le (12+\delta)\delta\|A\|\) for each needed real constant matrix \(A\).

Use six-point Gauss–Legendre on each of \(M\) equal radial panels, normalized by \(s-a\). For any unit \(y\) the 12th derivative of its radial quadratic form for \(Q\) is bounded by \(36\cdot8^{12}\), from the product rule and the above derivative bounds. The summed, normalized Gauss remainder therefore obeys
\[
 \epsilon_r \le 36\frac{(6!)^4}{13(12!)^3}\left(\frac{8(s-a)}{M}\right)^{12}.
\]
Since the radial weights are positive and sum to one, replacing the columns at the radial nodes and at the target contributes only the stated single-column error, not a factor of the node count. Overall score repair is
\[
 H\left[(1+1/R+t+u)(12+\delta)\delta+u\epsilon_r\right].
\]
The finite matrix's zero action outside the polynomial space is safely covered by the strictly positive raw spectral threshold. This error repairs the full infinite-dimensional operator: it is not a convergence heuristic.

## Finite arithmetic proof

Enclose all six roots of \(P_6\) by checked disjoint sign-change intervals (its degree proves completeness). Check every transformed Gauss coefficient with interval square roots and trigonometric evaluations; round it into a dyadic grid of step \(1/Q\), verifying the error of each entry. In code \(X\) contains the local evaluation columns and the radial columns scaled by square roots of normalized weights; the exact multiplier matrix is symmetric block diagonal, with \(B-tD\) for the local block and \(-uD\) for the radial blocks. Form a separate dyadic center for the product of \(X\) with that multiplier. The exact Gram product of the two centers is symmetrized, and a Frobenius bound uses the per-entry errors and exact squared sums of the dyadic centers. Integer matrix multiplication is used only under a bound preventing overflow in any partial sum.

At the chosen raw score subtract a small rational margin from the spectral residual and ask binary64 LAPACK merely to propose a Cholesky factor. Quantize that candidate factor and compute its exact integer product, and compare to the intended rational matrix using exact maximum absolute row sums. If this residual plus the interval matrix evaluation error is smaller than the reserved margin, the exact finite matrix is positive without trusting numerical eigenvalues or LAPACK rounding. Finally add the continuum correction above, and accept only a bound below 1. With \(N=96,M=32\), all five tests passed. At the two tightest cases use independent partitions \(N=112,M=24\) as an audit, not as a substitute for proof. A deliberately too-low threshold is rejected.

## Results, boundaries, and literature

The two preregistered whole-volume cuts independently exclude the CP060 relaxed witness targets. Their counterparts using only the exterior shell are stronger. Pure Dirac outward flux, if allowed, has a new quantitative necessary integrated threshold, not a realizability claim. There is no certified radius interval here: all targets and outer radii are listed explicitly. No finding about wider bands, unbounded free energy, non-flat slices, general energy exchange, nonzero torsion, the global existence of smooth data, or sustained two-way expansion follows. The local positive-free-energy comparator is not invariant under arbitrary changes of slicing.

[Misner and Sharp](https://journals.aps.org/pr/abstract/10.1103/PhysRev.136.B571) supply the established relativistic spherical mass framework, not this Dirac spectral bound. [Ventrella and Choptuik](https://arxiv.org/abs/gr-qc/0304007) study massless spherical spinor critical collapse numerically, not this massive band-limited tangent test. Novelty and publication priority remain unestablished.
