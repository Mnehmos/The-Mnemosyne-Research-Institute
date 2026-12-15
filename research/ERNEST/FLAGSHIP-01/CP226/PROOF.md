# Mean-energy control inside an extremal charged star

## Exact globally regular backgrounds

Use G=c=1. In isotropic radius ρ, the static Majumdar–Papapetrou solution with extremal charged dust has metric
\[
 ds^2=-U^{-2}dt^2+U^2(d\rho^2+\rho^2d\Omega^2),
\quad
 \Delta_{\mathbb R^3}U=-4\pi\rho_d U^3,\quad A_t=\pm(U^{-1}-1)
\]
with charge density of magnitude equal to the dust density; the sign choice must match the charges. This is Einstein–Maxwell with neutral *test* Dirac fields on top, not a model for the charged dust from Dirac matter. Let \(a>0\) be the isotropic surface radius, \(M=|Q|>0\) fixed ADM mass and charge, \(\alpha=a/M,\ y=\rho/a,\ L=M^2/a\). Put \(U=(\alpha+u(y))/\alpha\), where \(u(y)=1/y\) for \(y\ge1\). For \(0\le y\le1\), use either \(u_P=(3-y^2)/2\) or \(u_Q=(15-10y^2+3y^4)/8\). Both positive profiles give continuous \(u,u'\) with matching values \(1,-1\) at the surface; the quartic also matches \(u''=2\). No distributional matter or surface charge layer is required. Their Euclidean dimensionless Laplacians are \(-3\) and \(-15(1-y^2)/2\), so \(\rho_d=-\Delta_y u/[4\pi M^2(\alpha+u)^3]\ge0\). The Maxwell stress tensor and positive dust obey DEC, and so does their sum. In the interior the static orthonormal field magnitude is \(|u'|/[M(\alpha+u)^2]\). With \(\tau=\alpha t\), the interior metric has coefficients controlled on a proper scale \(M\); its scalar curvature invariants stay bounded as \(\alpha\to0\). The exterior is extremal Reissner–Nordström cut off at \(R=M+a>M\), with bounded scalar curvature invariants. A claim about all boosted tidal components in the limiting geometry would be different and is not made.

The areal radius is \(R=M\,y(\alpha+u)\). Its proper outward derivative in the interior is \((\alpha+u+y u')/(\alpha+u)>0\), since \(u+y u'=(3/2)(1-y^2)\) or \((15/8)(1-y^2)^2\). Hence the finite-\(a\) geometry has a regular center, exterior normalization, no horizon, and no trapped sphere in its static foliation. As \(\alpha\to0\) the redshift grows while \(M\) remains fixed. This is a known charged-dust quasi-black-hole construction class, used here for a different spectral estimate. The stated DEC and static regularity do not certify dynamical stability or formation from generic data.

## Optical form and exact zero-frequency check

Define \(dx=U^2d\rho=L(\alpha+u)^2dy\) and \(x(0)=0\). The neutral massless probe has one angular radial operator \(H=J\partial_x+v\sigma_1\), with \(J=[[0,1],[-1,0]],\ v=k/[L y(\alpha+u)^2]\), regular center and open exterior. The lapse and areal radius obey the standard optical coefficient \(v=k U^{-1}/R\). Critically, \(v\,dx=k\,dy/y\) exactly throughout. The zero modes \((y^k,0),(0,y^{-k})\) are not globally normalizable obeying the center condition. The mass gap is not positive; infinity is open.

Fix \(y_0\in(0,1)\) and a translated shell \(K_a=x_a(y_0)+K\) of fixed optical size. Write \(X=1_{K_a}\) and \(\mathcal P_K=\sum_{j=G,B}|X e_j\rangle\langle X e_j|\), the sum of constant-component rank-one kernels (not normalized unless \(|K|=1\)). Uniformly for \(x\in K_a\), \(y(x)\) stays in a fixed compact interval in (0,1). The zero-resolvent diagonal bounds for the factorized Sturm–Liouville problems are
\[
 D_G(x)=L y^{2k}\int_y^\infty z^{-2k}(\alpha+u(z))^2 dz,\qquad
 D_B(x)=L y^{-2k}\int_0^y z^{2k}(\alpha+u(z))^2 dz.
\]
These follow by factoring the second-order operators, using the zero powers \(y^{\pm k}\) and the Green kernel with end conditions. Equivalently their upper bound on the positive resolvent diagonal follows directly by weighted Cauchy–Schwarz for the first-order inverses: \(G=y^k\int_x^\infty y^{-k}(v-\partial_x)G\,dx\) and \(B=y^{-k}\int_0^x y^k(v+\partial_x)B\,dx\) on suitable compactly supported form cores. Extension by closure and resolvent positivity keeps the bound for ζ>0. Both integrals are at most \(C_{k,y_0}L\). For G the exterior contribution is exactly \(\alpha^2/(2k-1)+2\alpha/(2k)+1/(2k+1)\) before multiplying by \(L y^{2k}\). Low imaginary frequencies ζ≤1/L therefore contribute only \(O_K(1)\) after integrating the compactly restricted resolvent.

## Two-component logarithm

Use the imaginary frequency first-order reduction \(b=-i B\),
\[
 G'=vG+\zeta b,\quad b'=\zeta G-vb.
\]
With left regular ratio \(\ell=b_-/G_-\) and right decaying ratio \(r=-b_+/G_+\), the chiral resolvent diagonals are \(R_G=[\zeta(\ell+r)]^{-1}\), \(R_B=\ell r/[\zeta(\ell+r)]\). The ratios are nonnegative; the regular ratio obeys \(\ell'=\zeta(1-\ell^2)-2v\ell\), and the decaying ratio in the outward-to-inward direction obeys the same equation with \(+2vr\). Solutions at infinity decay for ζ>0; the bond to nonnegative ratio follows from the decaying asymptotic and backward cooperative evolution in \((G,-b)\).

Choose a fixed interior interval in y on both sides of \(y_0\). For sufficiently small \(a\) its two optical half-intervals from \(K_a\) each have length at least \(c L\), and on them \(0\le v\le C/L\). By scalar comparison between the constant coefficients \(v=0,C/L\), the two half-line ratios in the shell obey, for \(1/L\le\zeta\le 1/M\),
\[
 \ell=1+O((\zeta L)^{-1}+e^{-c\zeta L}),\quad
 r=1+O((\zeta L)^{-1}+e^{-c\zeta L}).
\]
For example the constant-coefficient Riccati roots of \(\eta'=\zeta(1-\eta^2)+2sv\eta\), \(s=\pm1\), are \((sv\pm\sqrt{v^2+\zeta^2})/\zeta\), one positive and one negative; forward evolution multiplies the cross-ratio by \(e^{-2d\sqrt{v^2+\zeta^2}}\). Starting from any nonnegative initial value gives the claimed bound and a uniform positive lower bound at \(d\ge cL,\,\zeta L\ge1\); where \(\zeta L\) is bounded use the same explicit solution at initial zero and arbitrarily large initial value. For the off-diagonal Green functions use the regular left ratios \(G_-(x)/G_-(x')\), \(b_-(x)/b_-(x')\) for \(x\le x'\), with logarithmic derivatives \(v+\zeta\ell\) and \(-v+\zeta/\ell\). On a shell of fixed size these ratios differ from one by \(O_K(\zeta+L^{-1})\). Thus both kernels are \(1/(2\zeta)\) plus integrable error \(O_K(1+(L\zeta^2)^{-1}+e^{-c\zeta L}/\zeta)\), scaled with M fixed. Factorization makes the resolvent diagonal in chiral components, with no mixed term. Finally the large-ζ spectral resolvent norm is ≤ζ^-2, bounding its integral on the shell. Integrating the intermediate kernels with \(2/\pi\) yields the operator-norm expansion
\[
 X |H_a|^{-1} X = \frac{\log(L/M)}{\pi}\,\mathcal P_K + O(1).
\]
The uniform remainder uses a fixed-width shell and fixed M and k. This is a two-chirality coefficient \(1/\pi\) each, rather than CP225's single \(2/\pi\) coefficient near a short core boundary. Actual \(\|X|H_a|^{-1/2}\|^2\) grows like \(|K|\log(L/M)/\pi\). The spectral result is on an admissible exact static geometry, not merely a kinematic lapse with negative mass.

## Causal surface control, not an interior dynamical model

While the exterior is spherical electrovacuum with fixed \(M=|Q|\), the normalized exterior time satisfies
\[
 |\dot R|\le F(R)=(1-M/R)^2,\quad
 |\mathrm d(1/a)/\mathrm dt|\le (M+a)^{-2}\le M^{-2},\quad R=M+a.
\]
It is the light-cone bound for a causal material surface. On a fixed asymptotic time interval \(T\), if \(a_0T/M^2\le1/2\), then \(|a-a_0|\le2a_0^2T/M^2\). Along the *static shape sequence* at fixed interior y, \(\partial_a v\) stays finite, so a hypothetical surface-driven quasistatic change in this family changes v by \(O(a_0^2 T)\) with M fixed. It cannot be substituted for a causal time-dependent perturbation theorem for the dust. An interior signal from y to the surface also takes \(L\int_y^1(\alpha+u)^2 dz\) in the static optical time, order L. There is no claim that every oscillation within the core is driven by the surface.

A separate conditional probe consequence does not need the surface law: for any finite optical-time \(O(1)\) smooth compact multiplier of amplitude and first derivative \(O(L^{-1})\) on the translated fixed shell, the finite-pulse change in the homogeneous half-power norm is \(O((1+\sqrt{\log L})/L)\). This follows from the local estimate above plus the CP225 bounded graph multiplication argument: split at \(|H|=1/M\), use local derivative control in the soft sector, use uniform inhomogeneous graph-domain multiplication in the hard sector, and apply right-free Duhamel with uniform inhomogeneous propagation. If optical time grows like L or the perturbation changes the metric/optical chart dynamically the hypotheses need new analysis. No assumption is made that every physically possible internal drive must shrink this way. An imposed fixed-size multiplier is a different, non-sourced question; the mere static logarithm cannot alter focusing without constrained dynamics.

## Numerical test

Set M=1 and integrate in \(\log y\) using the exact hyperbolic transfer for each midpoint-constant two-component cell. The diagonal generator is ±k and the off-diagonal is \(q y(\alpha+u)^2\) for \(q=\zeta L\). Left truncation begins at tiny y with the regular ratio near zero. Right truncation is in the asymptotically decaying regime, with \(q\alpha^2 y_{\max}\ge20\) and varied to 48. Re-evaluate in progressively finer physical-coordinate and quadrature grids. Independent integral for the two ζ=0 diagonal limits is checked. Integrate point diagonals only for \(0<\zeta M<1\) (the all-frequency kernel at a point is not the bounded compact operator). This tests the asymptotic coefficient, not an Einstein evolution, dynamical stress computation, or vacuum wavepacket preparation.

## An exact junction check on radial forcing

For comparison, replace the smooth interior by a thin spherical charged dust shell with Minkowski inside, on the ordinary initially untrapped outward-normal branch. Let the rest mass be \(\mu\), charge magnitude \(|Q|=\mu\) and proper radial velocity \(w=dR/d\tau_{\rm sh}\). The Israel equation is
\[
 \sqrt{1+w^2}-\sqrt{F_{\rm ext}(R)+w^2}=\mu/R .
\]
It yields \(M_{\rm ADM}=\mu\sqrt{1+w^2}+(Q^2-\mu^2)/(2R)=\mu\sqrt{1+w^2}\). Thus a shell with fixed \(M_{\rm ADM}=|Q|=\mu\) has \(w=0\) and a positive-speed perturbation necessarily changes exterior mass relative to charge. This is the known neutral equilibrium of the extremal ordinary branch (see Gao and Lemos, https://arxiv.org/abs/0804.0295). If a perturbed shell is at \(R=\mu+a\) and is outside its new outer RN horizon, one needs
\[
 \sqrt{1+w^2}+|w| < 1+a/\mu,\qquad
 |w| < \frac{(1+a/\mu)^2-1}{2(1+a/\mu)}=a/\mu+O((a/\mu)^2).
\]
This is a constraint on admissible initial shell speed, not the same as the coordinate-speed limit on a fixed extremal exterior, and not a proof of a corresponding bound for all smooth charged dust. On this shell branch \(|w|\) is constant at fixed ADM mass and charge, so an inward nonzero speed does not turn around before reaching the outer horizon. The result cannot be extrapolated beyond the ordinary branch or used to justify continuation across inner horizons.

More generally the exterior algebra alone yields a useful excess-mass budget, independent of a shell model. At radius \(R_s=|Q|+a>|Q|\), on the branch outside the outer RN radius with \(M_{\rm ADM}\ge|Q|\), \(F_{\rm ext}(R_s)>0\) is equivalent to
\[
 0\le M_{\rm ADM}-|Q|<\frac{(R_s-|Q|)^2}{2R_s}.
\]
The inner untrapped RN region cannot satisfy \(R_s>|Q|\) since \(r_-\le |Q|\). Thus at fixed charge and accessible surface only \(O(a^2)\) of extra ADM mass is compatible with remaining outside the outer radius. The thin-shell velocity bound is the special consequence when all added mass is radial kinetic energy on the ordinary branch. This bound says nothing by itself about the local energy or a redistribution of energy at fixed ADM mass in a general fluid.
