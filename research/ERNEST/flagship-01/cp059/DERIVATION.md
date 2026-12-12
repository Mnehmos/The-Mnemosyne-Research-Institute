# Positive free-spectrum optimization and dual certificates

Use the CP058 flat-interior proper-distance slice with \(G=m=1\) in numerical units. For one real coefficient vector \(c\), each radial amplitude is linear in \(c\) with smooth positive-frequency momentum basis \(b_j(p)\) only. For the two canonical components, use the continuum basis \(\sqrt{2/\pi}\sin(pr)u(p)\) and \(\sqrt{2/\pi}(\cos(pr)-\operatorname{sinc}(pr))\,d_f(p)\), \(E=\sqrt{1+p^2}\), \(u=\sqrt{(E+1)/(2E)}\), \(d_f=pu/(E+1)\). Here \(\operatorname{sinc}(z)=\sin z/z\). The basis \(b_j\) is an orthonormalized compact bump times real Legendre polynomials on \([.05,P_{\max}]\). In particular, signs and nodes of the coefficients need not be equal; this is not a single shape test.

As functions of \(r\), with \(g,h\) row vectors and \(g_E,h_E\) the rows with an additional factor \(E\) under their transforms, the symmetric matrices are
\[
 D=4\{\operatorname{sym}(g^Tg_E)+\operatorname{sym}(h^Th_E)\},\quad
 P=4\{\operatorname{sym}(h^Tg')-\operatorname{sym}(g^Th')\},\quad
 Q(r)=r^{-1}\int_0^r D(s)\,ds .
\]
They give \(d=8\pi r^2\rho=c^TDc\), \(p_r=8\pi r^2P_r=c^TPc\), and \(q=2\mu/r=c^TQc\) for zero flux. Directly, \(D-P=4[m(g^Tg-h^Th)-2\operatorname{sym}(g^Th)/r]\), a useful independent trace check. For complex coefficients the Hermitian current matrix giving \(j=8\pi r^2J\) is \(J=-2i(g^Tg'+h^Th'-(g^Tg'+h^Th')^T)\). For real coefficients \(j=0\); that does not impose time symmetry on the contracting spatial geometry.

At a first outgoing tangent of the pure real family, \(q(r_*)=d(r_*)=1\), and the necessary stress ratio is
\[
 z(r_*)=4\pi r_*^2(\rho-P_r)=\tfrac12 c^T[D(r_*)-P(r_*)]c .
\]
To turn upward requires \(z>1\). The conditions \(d\ge0,\ q\le1\) everywhere imply their sampled versions. Using only those sampled necessities **enlarges** the feasible set. Lifting \(X=cc^T\) (Hermitian \(cc^\dagger\) when complex) and later allowing any PSD \(X\) enlarges it again. The result is an upper bound on a single real singlet within the represented basis, even when a relaxed point is a mixture; no rank-one witness is inferred from a near-pure PSD vector.

## Inward-current necessary relaxations

For the proper-flat contracting branch with \(v=\sqrt q\ge0\), the exact mass integrand is \(\rho-vJ\). If the Dirac current is inward at all radii, the integrated density-only compactness \(q_D=8\pi\int_0^r s^2\rho_D ds/r\) is no greater than the full \(q\). The pure inward complex tangent condition is \(d_D-j_D=1\); replace the actual mass equality by \(q_D\le1\), impose \(j_D\le0,d_D\ge0\) at sample radii, and retain the same objective \(z\). In a mixed benchmark where each component has inward current and the scalar is canonical radial massless, still \(q_D\le q\le1\). Since \(d_s-j_s\ge0\), the tangent requirement now only imposes \(d_D-j_D\le1\). We drop stand-alone Dirac density positivity entirely in this mixed relaxation, allowing scalar compensation, and impose sampled \(j_D\le0\). These are necessary conditions only; outward profile currents are not covered by these two relaxations.

## Why the repaired dual is an upper bound

Write exact finite matrices \(E_i,A_j,Z\), with equalities \(\operatorname{tr}(E_iX)=e_i\), inequalities \(\operatorname{tr}(A_jX)\le b_j\), and \(\operatorname{tr}(Q_{\rm ref}X)\le1\) where \(Q_{\rm ref}\succ0\). For unrestricted \(y_i\) and nonnegative \(u_j\), define
\[
 B=\sum_i y_i E_i+\sum_j u_j A_j-Z .
\]
If \(B+\delta Q_{\rm ref}\succeq0\), then every feasible \(X\) has objective at most \(y\cdot e+u\cdot b+\delta\). Numerical primal/dual gap does not certify this; the residual repair does, for the represented matrices. Whitening with \(Q_{\rm ref}\) makes its smallest eigenvalue close to 1. The algorithm searches for multipliers with a linear program using rank-one direction inequalities, adds the most negative residual eigenvectors as cuts, and repairs the remaining deficit with
\(\delta=\max(0,-\lambda_{\min}(B)+{\rm margin})/\lambda_{\min}(Q_{\rm ref})\).
Multipliers are clipped nonnegative before repair. This method can return a conservative upper bound without solving the PSD problem to optimality. The finite-column primal is a sampled lower comparator, not an admissible density at every continuous radius. The reported integrations/eigenvalues are not interval-rounded.

## Between-target check

For the single stated benchmark basis, all matrices are stored as common-knot piecewise cubics. Hold one set of dual multipliers fixed on a target interval; only the target equalities and objective change. At each polynomial subinterval endpoint compute the least residual eigenvalue. Linearly interpolating endpoint matrices keeps the eigenvalue at least the smaller endpoint value. The error between the interpolation and the cubic is at most \(h^2/8\) times the supremum of the Frobenius norm of its second derivative. That derivative is affine on each piece, so its endpoint norms bound it throughout. Repair with \(Q_{\rm ref}\) as above. This covers all target points in the claimed interval for **that interpolated matrix model**, not an exact continuum-operator or end-to-end certified arithmetic bound. The dual audit uses a separately finer momentum/radial grid and Gauss mass evaluations at selected targets; agreement is not an interval certificate for the underlying integrals.

## Exterior current cuts and counterflow

For a contracting untrapped slice that reaches its first tangent at \(r_*\), \(\mu(r_*)=r_*/2\). If total density is nonnegative and total flux is inward, \(\mu'\ge0\), and \(v(r)\ge w(r)=\sqrt{r_*/r}\) for \(r\ge r_*\). Therefore
\[
 \int_{r_*}^r (d_D-w j_D)\,ds\le r-r_* .
\]
In the pure case substitute \(v\ge w\) with \(j\le0\); in the mixed case use it on the total and drop the nonnegative scalar \(d_s-wj_s\). This is an exact missing necessary cut, linear in the lifted state, not a redefinition of the objective.

One can also allow the Dirac part to flow outward while the scalar makes the **total** inward. Since \(d_s\ge |j_s|\) and \(j_s+j_D\le0\), then \(d_s\ge j_D\), \(d_s-j_s\ge2j_D\), and \(d_s-w j_s\ge(1+w)j_D\). Thus use both \(q_D\le1\) and \(r^{-1}\int_0^r(d_D+j_D)\le1\), both tangent inequalities \(d_D\pm j_D\le1\), and the exterior cuts with \(d_D-wj_D\) and \(d_D+j_D\). No Dirac density sign is imposed in this mixed compensating relaxation. The exterior-weighted integral in the computations uses a shared-grid spline.

The relaxed boundary witnesses were also reconstructed independently. Their exact sampled mass solves \((rq)'=d-\sqrt q\,j\). We located the largest compactness over the refined sampled radius range, renormalized to unity there, and evaluated the stress ratio at that actual peak. The dominant eigenvector of a mixed covariance was tested independently. In additional mixed diagnostics an inward CP057 scalar of fixed shape and target-scaled width supplied positive mass after reducing the spinor amplitude to specified fractions; these are not a general optimization over scalar compensation.
