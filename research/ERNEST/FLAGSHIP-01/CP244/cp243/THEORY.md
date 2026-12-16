# CP243 exact identities and finite-cutoff certificates

## Scope and hypothesis

The matter model is the spherical classical, massless, no-contact Einstein–Dirac system in the CP233/237 conventions, not a renormalized Dirac field or a dense ordinary star. All proposed statements below are necessary conditions at a time-symmetric lapse-one launch. Positive derivatives are not positive expansion. The frequencies belong to the self-adjoint instantaneous positive-reference radial Dirac operator, not to a stationary solution of the coupled geometry. Assume the regular radial realization of this operator and a state in its domain (finite second spectral moment); at a finite outer box one may impose the regular-center condition and vanishing first component at the outer edge. The local formulas concern an interval away from the center. No result below excludes delayed opening of a pulse with initially negative slopes.

## Both slopes and the density constraint

Write \(B_\pm=R_t\pm R_s\), \(F=R_s^2\) on the launch, and \(m=R(1-F)/(2G)\). In the sign conventions of the inherited RHS the mixed direction derivative is
\[
d_{\rm cross}=8\pi GQ/R^2-(1-F)/R,\qquad
d_{\rm own}=d_{\rm cross}+2R_{ss}.
\]
The Hamiltonian constraint gives \(8\pi GR^2\rho=1-F-2RR_{ss}\). With \(Q/R^3=(\rho-p_r)/2\) this implies
\[
d_{\rm own}={8\pi G\over R^2}(Q-R^3\rho)=-4\pi GR(\rho+p_r).
\]
Thus simultaneous strict improvement requires both \(4\pi Q>m\) and \(Q>R^3\rho\); the latter is an own-ray null-stress condition, not positivity of the angular flux alone. With \(C=(1-F)/R>0\), the normalized weaker derivative is
\[
 {4\pi Q\over m}-c(s),\qquad c(s)=\max(1,8\pi GR\rho/C)=1+2(-R_{ss})_+/C.
\]

## Exact spectral-variance budget

In the lapse-one initial gauge, remove the fixed factor \(i\) from the second radial component. Denote the two complex reduced radial amplitudes by \(h=(a,b)\), and use
\[
H_R=\begin{pmatrix}0&\partial_s+1/R\\-\partial_s+1/R&0\end{pmatrix},\quad
n=2h^\dagger h,\quad Q=4\operatorname{Re}(\bar a b),\quad
R^2\rho=4\operatorname{Re}(h^\dagger H_Rh).
\]
The density identity follows directly by inserting \(B=2\operatorname{Re}(-\bar a b_s+\bar b a_s)\), \(Q=4\operatorname{Re}(\bar a b)\) into \(\rho=-2B/R^2+2Q/R^3\). Cauchy–Schwarz gives \(|Q|\le n\).

Take any measurable qualifying region \(A\) with \(R\ge R_0>0\) and let \(\omega_0=1/(2R_0)\). Wherever \(d_{\rm own}>0\), \(Q>R^3\rho\) implies
\(\operatorname{Re}(h^\dagger H_Rh)<\omega_0\|h\|^2\).
Let \(N=\int n\,ds\), \(\mu=\langle H_R\rangle\) and \(v=\langle(H_R-\mu)^2\rangle\) for the normalized radial state. For any \(\Omega>\omega_0\), on \(A\),
\[
(\Omega-\omega_0)\|h(s)\|<\|(H_R-\Omega)h(s)\|,
\quad
{\int_A n\,ds\over N}\le{v+(\mu-\Omega)^2\over(\Omega-\omega_0)^2}.
\]
For \(\mu>\omega_0\), minimizing at \(\Omega=\mu+v/(\mu-\omega_0)\) yields the exact bound
\[
 {\int_A n\,ds\over N}\le f={v\over v+(\mu-\omega_0)^2}.
\]
In particular an exact single mode with \(\omega\ge1/(2R)\) cannot give strictly positive own derivative there; equality follows directly from the strict local requirement, even when the global formula's denominator vanishes. This does not exclude broadband coherent packets. If also \(d_{\rm cross}>0\) throughout \(A\) then \(m<4\pi n\), so
\[
 \int_A m\,ds \le 4\pi N f={E_{\rm ref}\over2\mu} f,
 \qquad E_{\rm ref}=8\pi \mu N .
\]
This is a mass-weighted breadth condition with no ultraviolet cutoff within its assumptions, not an ADM energy theorem. For an interval with required fraction \(\eta=(2\mu/E_{\rm ref})\int_A m\,ds<1\), \(v\ge\eta(\mu-\omega_0)^2/(1-\eta)\) is necessary. If \(\eta\ge1\) and \(\mu>\omega_0\), no finite \(v\) suffices. Charged matter, contact terms, massive modes and a time-dependent gauge were not derived from this version.

For an entire fixed positive frequency band \([a,b]\) with \(a>\omega_0\), the spectral variance satisfies \(v\le(b-\mu)(\mu-a)\) by taking the expectation of \((b-H_R)(H_R-a)\ge0\). Inserting this and maximizing in \(\mu\) gives a phase-independent class bound
\[
 f\le \left(\frac{b-a}{a+b-2\omega_0}\right)^2,\qquad
 \int_A m\,ds\le {E_{\rm ref}\over 2a}\left(\frac{b-a}{a+b-2\omega_0}\right)^2 .
\]
To see the maximizer, set \(x=a-\omega_0,\ y=b-\omega_0,\ z=\mu-\omega_0\). Then \(f\le1-z^2/[(x+y)z-xy]\); the minimum of the subtracted fraction is at \(z=2xy/(x+y)\). The mass bound uses \(\mu\ge a\) separately and need not be sharp. This excludes narrow bands without assuming coherence arrangements. For the approximate benchmark values \(R_0\) corresponding to \(\omega_0=0.327\), \(E_{\rm ref}=19.5\), the entire \([0.8,1.0]\) band is limited to an integrated mass about 0.371 (versus 0.918 across the width-0.12 parent interval). These numerical inputs are a fixed-geometry example, not a bound on a rebuilt family's \(R_0\).

The factor is algebraically sharp given just this local test and the two moments. In an abstract two-sample space use \(h=(a,b)\), \(a,b>0,\ a^2+b^2=1\), and take the Hamiltonian matrix in the orthonormal basis \(\{h,(-b,a)\}\) to be \(\begin{pmatrix}2&1\\1&4\end{pmatrix}\). Its exact mean and variance on \(h\) are 2 and 1, and both eigenvalues exceed 1 (positive leading minors of \(H-I\)). At the first sample the local quotient is \(2-b/a<1\) for \(a<b\). Rational Pythagorean pairs with \(a\uparrow b\) make the qualifying probability \(a^2\) tend to 1/2, equal to the bound for \(\omega_0=1\). This refutes a stronger local-frequency-floor inference in the abstract only; it is not a Dirac solution.

For a Galerkin modal expansion let \(h_G\) retain the physical reference envelope and \(r=H_Rh-Ge h\) be the actual differential-action defect relative to the modal action \(Ge\). If the modal norm is exact, the triangle bound lets one replace \(\sqrt v\) by \(\sqrt v+\|r\|/\|h\|\); the same proof applies with its square. The sampled defect in the executable uses numerical quadrature; it is not an interval-enclosed error. No pointwise mode equations were silently imposed on Galerkin output.

## Frozen density-matched relaxation and tail

For mode coefficients normalized by the reference energy, write \(q^\dagger q=1\), \(q^\dagger A(s)q=4\pi Q/m\), and \(q^\dagger D(s)q=8\pi GR\rho_{\rm spinor}/C\). The frozen geometry sets \(d_i=8\pi GR\rho_{\rm geom}(s_i)/C\) and \(B(s)=A(s)-c(s)I\). For any simplex of nonnegative weights comprising the mean and the selected sample values, let \(B_w\) be the weighted matrix. Under any pointwise error budget \(|q^\dagger D_iq-d_i|\le\tau_i\),
\[
 \min_I q^\dagger B(s)q \le
 \lambda_{\max}\!\left(B_w+\sum_i y_iD_i\right)-\sum_i y_i d_i+\sum_i|y_i|\tau_i.
\]
For any real signed weights \(y_i\), this follows by adding and subtracting the density forms and bounding their scalar residual. The program optimizes candidate weights but then recomputes their bound by an independent full eigenspectrum; solver success is not required for the formula. This is an upper bound on the rank-one problem; the top vector of the certificate isn't necessarily a feasible physical spinor. Exact equality is checked only at sampled nodes in this finite-basis relaxation; the inherited target density is reconstructed from the parent state, with independent constraint ODE checks.

For a cutoff-free mean comparison on the same frozen geometry, \((n+Q)/2=|a+b|^2\) and \(Q\le(n+Q)/2\). Split the weighted linear evaluation operator for \(a+b\) at frequency \(\Omega\). Output Gram operators add across disjoint inputs. Its high part is bounded by the total-norm tail \(E_{\rm ref}/(2\Omega\ell m_{\min})\), as in CP242. Subtracting the mean \(c\) gives the analytic expression in the exact reference spectrum. The numerical low spectrum and mass minimum here are not interval certified; the reported numbers are convergence evidence, not a certified continuum cap.

## Literature boundary

The [Ventrella–Choptuik massless Einstein–Dirac collapse model](https://arxiv.org/abs/gr-qc/0304007) is the closest dynamical comparator. The [Finster–Smoller–Yau static spherical equations](https://arxiv.org/abs/gr-qc/9801079) are a different, static singlet setting and do not provide a dynamical interpretation for this positive reference. [Hayward](https://arxiv.org/abs/gr-qc/9408002) supplies the spherical quasi-local mass framework. The proof's algebra is a one-sided second-moment optimization; novelty is not claimed for the underlying probability inequality or for the model.
