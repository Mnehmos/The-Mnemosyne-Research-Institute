# CP062: all-sign shell current and a necessary outward tangent flux

## Faithful relaxation

Use the CP057–061 proper-flat contracting slice conventions \(q=2\mu/r=v^2\), \(v=-n(r)\ge0\), \(d=8\pi G r^2\rho\), \(j=8\pi G r^2J\) (outward positive), and \((rq)'=d_{\rm tot}-v j_{\rm tot}\). At the target outgoing marginal tangent \(R\), \(q(R)=1\), \(d_{\rm tot}-j_{\rm tot}=1\), and the test for an upward turn is \(z=4\pi G R^2(\rho-P_r)>1\). The shell \(R\le r\le s\) is contracting and has no strictly trapped sphere, hence \(0\le v\le1\), regardless of whether mass is monotone. Define shell means with the factor \(1/(s-R)\). For optional canonical massless scalar, \(d_s\ge|j_s|\), \(\rho_s=P_{r,s}\). Integrate the mass constraint to obtain
\[
 \overline{d_D}-1\le \overline{v j_{\rm tot}-d_s}\le\overline{v j_D}\le\overline{\max(0,j_D)}.
\]
The last bound imposes no sign pattern or smoothness on \(j_D\) and no proxy substitution for \(v\). For one-signed outward Dirac flux on the shell, the last term can be replaced by \(\overline{j_D}\) (numerically much sharper). At the target, the same exact tangent constraint and scalar cone give
\[
 d_D-j_D\le1,\qquad d_D+j_D\le1+2j_{\rm tot}(R).
\]
The second identity follows by subtracting \(d_s+j_s\ge0\) from \(d_{\rm tot}+j_{\rm tot}=1+2j_{\rm tot}\), even if the total target flux is outward.

## Operators on the full momentum band

Set \(m=1\), \(p\in[0,4]\), \(E=\sqrt{1+p^2}\), \(y=\sqrt{2GE}\,c\), and \(H=\Lambda R\) with \(\|y\|^2\le H\). See CP061 for the flat comparator radial kernels \(f,h\). Write \(F=[f,h,Ef,Eh]\) and \(G=[f,h]\); real functions form columns of the Hilbert-space operators. At each r,
\[
 D(r)=F(r)D_0 F(r)^*,\qquad
 J(r)=-i\{G(r)G'(r)^*-G'(r)G(r)^*\}.
\]
Here \(\langle y,Jy\rangle=2\,{\rm Im}(\tilde g^*\tilde g'+\tilde h^*\tilde h')\) is the **energy** flux rather than the Dirac probability or charge current. \(D_0\) and local stress operator \(Z_R=F(R)B_RF(R)^*\) are as in CP060–061. \(J\) is Hermitian despite being imaginary in the real momentum basis. Denote the numerical-proof majorant for the average positive scalar current by \(A_{\rm shell}\), with a separate uniform error margin. For exact notation absorb that remainder into the operator. Set
\[
 T=Z_R-t_+(D_R+J_R)-t_-(D_R-J_R)-u\,(\overline D-A_{\rm shell}),\quad t_\pm,u\ge0.
\]
If \(H T\preceq(z_c-t_+-t_--u)I\) with strictly positive threshold, applying the cap and the three inequalities above yields the key bound
\[
 z\le z_c+2t_+ j_{\rm tot}(R).
\]
The derivation is independent of the radial sign or even self-consistency of the admissible exterior current. In particular if \(j_{\rm tot}(R)\le0\) it excludes the tested upward turn for **all** shell current profiles. Even when local outward flow is allowed, any upward turn requires \(j_{\rm tot}(R)>(1-z_c)/(2t_+)\). The argument uses the geometry and free-comparator assumptions; it is not a result about a general collapse trajectory.

## Proving the positive-current majorant

At an endpoint \(a\) of a shell subinterval let \(F_J=[f,h,f',h']\) and \(K=\begin{pmatrix}0&-I_2\\I_2&0\end{pmatrix}\); \(J=F_J iK F_J^*\). Construct a real symmetric dyadic \(C_a\) so that \(C_a+iK/2\succ0\). By conjugation \(C_a-iK/2\succ0\), thus \(F_J(C_a+iK/2)F_J^*\) dominates both 0 and \(J\), and its expectation dominates \(\max(0,j_D)\). Near-optimal candidates use the absolute value of the operator compressed with its numerical local Gram matrix; those numerical matrices are used only for proposing \(C_a\). Each realification of \(C_a+iK/2\) is checked by exact rational LDL pivots, independently of the numerical Gram. Hence the result holds in the full momentum space before interpolation.

For an interval of length \(h\), convexity of \(x_+\) and linear interpolation give an integrated majorant equal to the trapezoidal mean of the two endpoint majorants plus \(\|y\|^2\sup\|J''\| h^2/12\). For clarity, the norm error at a distance \(x\) into a cell is at most \(\sup\|J''\|x(h-x)/2\), and the error on the scalar positive part is no greater. Here \(\|\partial_r^k G\|\le2\cdot4^k\) from the CP061 real-column envelope and the cosine-integral sinc representation. Since \(J'=-i(GG''{}^*-G''G^*)\), \(\|J''\|\le2(\|G'\|\|G''\|+\|G\|\|G'''\|)\le1024\). Equal cells give an exact integrated-remainder term \(1024 h^2/12\). The one-sign outward comparator instead integrates \(J\) itself via Gauss6 (bound on its 12th derivative is \(32\cdot8^{12}\)). The average density uses the CP061 Gauss6 bound with derivative \(36\cdot8^{12}\).

## Exact arithmetic and continuum repair

As in CP061, use a five-degree interpolant on each momentum panel, whose coordinates are the six Gauss-node values times square roots of the weights. Exact inner-product integration for polynomials gives an isometry. It does not constrain the actual spectral profiles. In a complex p disk of radius 1/3 about any real momentum, the magnitude envelopes on \(f,h,Ef,Eh,f',h'\) are \(e^{r/3}(2,8,1.4,5,9,26)\); for the last two use \(|p|\le13/3\) and the differentiated cosine integral when bounding the sinc contribution. The sum of such pointwise remainders in \(L^2([0,4])\) gives norm error at most \(20C,60C,64C\) for \(F,F_J,[F,f',h']\), respectively, \(C=e^{s/3}(16/231)(6/N)^6\). Their corresponding norm bounds are \(6,9,10\). Taking outer product differences yields errors \((2b+\delta)\delta\|A\|\) for each coefficient matrix \(A\); the code adds each density, shell current, and target contribution with the exact dual multipliers and cap. Matrix norms use conservative maximum absolute row sums.

Each node evaluation and each exact dyadic rounding error is enclosed with intervals. Nonoverflowing integer products and an exact rational row-sum bound validate the proposed complex Cholesky factor in the shifted finite spectral matrix. The proposed LAPACK factor, quadrature guesses and numerical eigenvectors are never decision oracles. A common conjugation in the implementation (transpose instead of adjoint on a real evaluation block times a complex coefficient block) does not change semidefinite ordering; all imaginary terms are conjugated together. Pure-current signs themselves were checked independently in numerical direct profile controls. Exact interval comparison verifies both main limits below 1 after all functional errors (see JSON receipts). The benchmark at R=9 is also repeated with independent panel counts. The real 4-by-4 majorant construction uses exact PSD checks irrespective of input profile phase; no smooth current sign needs to be sampled.

## Interpretation of the numerical non-passes

At R=6 and 9, when also allowing outward **at the target**, optimized eigenmode witnesses for a weaker spectral relaxation reached \(z=1.53529,\,1.66485\), but both hit strictly trapped compactness (>1) in direct spherical mass reconstruction anchored at \(q(R)=1\) (peaks 1.14927, 1.12269). At R=16 even with inward/nonpositive target flux the looser numerical outer bound permits \(z=1.26933\); the displayed witness likewise exceeded compactness 1 (peak 1.07813). These are sampled counterchecks, not general exclusion at R=16 or with outward target flux. The drive is not an actual regular initial-data construction. An independent canonical scalar adds a nonnegative source \(d_s-vj_s\) while \(q\le1\); for a *fixed spinor and same anchor*, scalar ODE comparison implies it cannot remove a strict no-scalar crossing of \(q=1\) on that shell. This does not hold if the spinor profile itself responds or changes.

The [Ventrella–Choptuik massless Einstein–Dirac simulation](https://arxiv.org/abs/gr-qc/0304007) provides distinct dynamical context; [Misner–Sharp](https://journals.aps.org/pr/abstract/10.1103/PhysRev.136.B571) supplies the spherical mass framework. [Melloy–Bracken](https://onlinelibrary.wiley.com/doi/abs/10.1002/andp.199851007-818) discuss sign reversals of probability current, not the energy-current bound here. Not a nonzero-torsion result, stellar ADM cap, or proof of general dynamical obstruction.
