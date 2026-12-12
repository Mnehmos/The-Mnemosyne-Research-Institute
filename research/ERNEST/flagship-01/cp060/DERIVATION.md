# An exact finite-rank dual for all band-limited coefficients

## Assumptions and normalization

Set c=ℏ=1; measure lengths in 1/m, momenta in m and set m=1 in the formulas. The proper-distance slice is intrinsically flat in a neighborhood of a contracting marginal sphere at radius \(R\), with the \(\theta_+\) tangent condition \(s\theta_+=0\). Use the spherical Einstein–Dirac **axial-neutral comparator** of CP057–059, with a spinor pair in the \(j=1/2\) singlet geometry and no nonzero torsion or self-interaction. Allow an independent canonical **massless** radial scalar; its radial energy density equals its radial pressure. No global q-profile constraints are needed for the main exclusion. Flux \(J\) has the CP057–059 sign convention (inward \(J\le0\)).

The comparator data near \(R\) agree with an auxiliary free positive-frequency spinor on a flat radial slice. Its momentum coefficient \(c(p)\) is arbitrary complex \(L^2([0,4],dp)\), not restricted to an analytic envelope, a finite coefficient basis, zero current, or a trial-function rank. Define \(E=\sqrt{1+p^2}, y(p)=\sqrt{2GE}\,c(p)\) and assume \(\|y\|^2 \le \Lambda R\). This is a prescribed bound on the *flat comparator's* total positive free energy in geometrized units. It is not a general bound on stellar data or an identification with ADM mass.

Define the real functions
\[
 f(p)=\sqrt{\frac{E+1}{\pi E^2}}\sin(pR),\qquad
 h(p)=\sqrt{\frac{E-1}{\pi E^2}}\big[\cos(pR)-\operatorname{sinc}(pR)\big],
\]
with continuous extension at \(p=0\). Let \(F:\mathbb C^4\to L^2\) have columns \(f,h,Ef,Eh\); then \(F^*y=(\tilde g,\tilde h,\tilde g_E,\tilde h_E)^T\). Here tildes are the physical radial amplitudes times \(\sqrt{2G}\), and the E subscript inserts \(E(p)\) in the mode transform. The flat radial identities are \(g_E=g-h'-h/R\), \(h_E=-h+g'-g/R\) for the unscaled amplitudes as well. They follow using \(h_r+h/R=-p\,d_f\sin(pR)\), \(g_r-g/R=p\,u\,(\cos-\mathrm{sinc})\), \(u=\sqrt{(E+1)/(2E)}\), \(d_f=p u/(E+1)\).

In CP058 notation \(z=4\pi G R^2(\rho-P_r)\), \(d_D=8\pi G R^2\rho_D\). The scalar adds nothing to \(z\), and
\[
 z=\langle y,FBF^* y\rangle,\quad d_D=\langle y,FDF^*y\rangle;\quad
 B=\begin{pmatrix}1&-R^{-1}&0&0\\-R^{-1}&-1&0&0\\0&0&0&0\\0&0&0&0\end{pmatrix},\quad
 D=\begin{pmatrix}0&0&1&0\\0&0&0&1\\1&0&0&0\\0&1&0&0\end{pmatrix}.
\]
The tangent identity gives \(d_{\rm tot}-j_{\rm tot}=1\), where \(j_{\rm tot}=8\pi G R^2J_{\rm tot}\). With **total** inward flux at the sphere and nonnegative scalar density, \(d_D\le d_{\rm tot}=1+j_{\rm tot}\le1\). Neither \(d_D\ge0\) nor \(j_D\le0\) is assumed. In particular, this applies to phase-varying complex coefficients and Dirac-outward/scalar-inward counterflow when the total is inward. The exact tangent time derivative is \(n\theta_+=2(z-1)/R^2\). An outward turn requires \(z>1\).

## Why there is no basis truncation

For any \(t\ge0\), \(z\le t+\Lambda\,\max(0,\lambda_{\max}[F S F^*])\) with \(S=R(B-tD)\). Every direction in \(L^2\) perpendicular to the four exact evaluation functions lies in the kernel of \(F S F^*\), even though it can store free energy. For \(H=F^*F\) and any positive definite \(H_+\succeq H\), \(FH_+^{-1/2}\) is a contraction. If \(S_+\succeq S\) and \(H_+\ell-\Lambda H_+S_+H_+\succ0\) with \(\ell=z_{\rm limit}-t>0\), it follows by congruence and contraction that \(\Lambda F S F^*\le \ell I\). The finite matrix is not a restriction on \(y\). The argument extends by linearity to any positive trace-class spectral mixture with the same total energy cap and the same total local density condition.

## Arithmetic and continuous radius coverage

Gram integrands are products of \(\sin(pR)\) and \(\cos(pR)-\operatorname{sinc}(pR)\) with one of \((E+1)E^{k-2},(E-1)E^{k-2},pE^{k-2}\), divided by \(\pi\), for integer \(0\le k\le2\). The apparent singularity of sinc at zero is removable; use its integral representation \(\int_0^1\cos(tpR)\,dt\). In the complex p disk of radius 1/4 about every panel center, \(|p|\le4.25\), \(3/4\le |E|\le4.4\) (factor \(E^2=(p-i)(p+i)\)), and the positive-root branch is analytic. Thus the integrand magnitude is at most \(13e^{R/2}\). The first R derivative is bounded there by nine times that magnitude bound via differentiating sin and the cosine integral; each product gets at most a \(2|p|\) factor relative to the same trig envelope. The 9-node closed Newton–Cotes rule is checked exact for polynomials through degree 9. On 64 equal panels, evaluation lies within \(1/8\) of the p-disk radius about each center. The Taylor tail contribution is at most \((1+\sum |w_i|)\,4M(1/8)^{10}/(1-1/8)\), with unit-sum rational panel weights and \(M\) the relevant complex bound. This encloses the exact continuous integrals; the arithmetic also encloses error from interval evaluation of the quadrature itself.

For a real radius interval centered on \(R_c\) of half-width \(\delta\), calculate \(H(R_c),H'(R_c)\) by that rule. A real-axis bound \(|H''_{ij}|\le700\) follows from prefactors of absolute value at most 2, a trigonometric product second derivative bounded by \(16p^2\), and \(\int_0^4 32p^2dp<700\). Widen by \(350\delta^2\) entrywise. Pick a dyadic matrix at the midpoint of the enclosure and add a diagonal inflation greater than the maximum absolute residual row sum, as checked with intervals. This yields \(H_+\). Since \(S\) is affine in radius with derivative row-sum norm at most \(1+t\), add \(\delta(1+t)I\) to \(S(R_c)\) to obtain \(S_+\). Verify positivity of both matrices using interval LDL pivots; no numerical eigenvalue enters acceptance. The two interval sets partition their claimed domains by exact rational endpoints, including endpoints. The older direct determinant and naive radius-interval methods are retained as failed efficiency controls, not relied on.

For \(0<R\le1/5\), use \(|\sin x|\le|x|\), \(|\cos x-\operatorname{sinc}x|\le x^2/3\), \(u/\sqrt E\le1\), \(d_f/\sqrt E\le p/2\). Then \(\|f\|^2\le A R^2,\|h\|^2\le H_0R^4\), \(A=2\cdot4^3/(3\pi)\), \(H_0=2\cdot4^7/(252\pi)\). Ignoring the negative diagonal term gives \(z\le\Lambda R^3(A+2\sqrt{AH_0})<64\Lambda R^3\le0.512\). No Gram conditioning near zero is used.

## Outward-flux escape threshold

The certified operator inequality, before imposing the inward-current density bound, gives \(z\le0.985+t(d_D-1)\) with \(0<t\le0.34\) on the interval-arithmetic domain. For a tangent to turn upward, it must have \(d_D-1>0.015/0.34=3/68\). The massless scalar has nonnegative density and \(d_\text{tot}=1+j_\text{tot}\), so this requires \(j_\text{tot}>3/68\), i.e. a strictly outward *total* flux at the threshold. This is only a necessary escape condition; it does not guarantee an admissible state or reversal. Where the small-radius analytic bound applies, even outward flux does not help under the same energy cap.

## A finite-volume geometric bridge, and what remains unproved

Let \(L>R\) be in an intrinsically flat proper-distance interior, with total flux inward through \(L\), nonnegative scalar density, and radial matter data agreeing through \(L\) with the free spectral comparator. The spherical mass equation gives \(\mu(L)=G\int_0^L4\pi s^2(\rho_\text{tot}-vJ_\text{tot})ds\ge G\int_0^L4\pi s^2\rho_D ds\). The full free Dirac integral is \(\|y\|^2\) in those geometrized units, by radial Parseval including the signed density contributions inside and outside. If the exterior comparator's integrated signed density is at most \(\eta\|y\|^2\), with \(0\le\eta<1\), then \(\mu(L)\ge(1-\eta)\|y\|^2\). In particular \(\mu(L)\le(1-\eta)\Lambda R\) suffices for the cap. A sufficient tail check is Cauchy–Schwarz:
\[
 \frac{|G\int_L^\infty 4\pi s^2\rho_Dds|}{\|y\|^2}\le
 \sqrt{\frac{\sqrt{17}\int_L^\infty (|g|^2+|h|^2)ds}
 {\int_0^4 E|c|^2dp}}.
\]
Here the unscaled radial amplitudes have norm \(\int |c|^2dp\), and their E-weighted counterparts have square norm \(\int E^2|c|^2dp\le\sqrt{17}\int E|c|^2dp\). This bridge does not assume compact physical support for a band-limited function or compute \(\eta\) for a star. Matching to an asymptotically flat stellar metric, quantum stress variance, curvature-dependent frequency, other matter terms, nonzero torsion and full causal evolution remain open. No result about sustained two-way expansion follows.

## Literature boundary

[Finster, Smoller and Yau](https://arxiv.org/abs/gr-qc/9801079) derive the static spherical singlet Einstein–Dirac system, and [Ventrella and Choptuik](https://arxiv.org/abs/gr-qc/0304007) evolve massless spherical spinor collapse numerically. [Fewster and Mistry](https://arxiv.org/abs/gr-qc/0307098) constrain timelike-smeared quantum Dirac energy density; their observable is not the local classical-comparator stress ratio here. These sources motivate and delimit the comparator, not a claim of publication priority.
