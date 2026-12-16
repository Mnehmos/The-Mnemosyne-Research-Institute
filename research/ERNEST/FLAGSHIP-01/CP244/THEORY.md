# CP244 | Current and action budgets on a moving slice

## Conventions and what is tested

Use the spherical massless classical no-contact Einstein–Dirac RHS preserved in CP233/237, \(ds^2=e^{2S}(-dt^2+dx^2)+R^2d\Omega^2\), \(P=R_t\), \(B_\pm=P\pm R_x\), \(D_\pm=e^{-2S}B_\pm\), \(L_\pm=\partial_t\pm\partial_x\). Let \(m=R[1+e^{-2S}(P^2-R_x^2)]/(2G)\). Let \(f\) be the orthonormal radial **stress** flux in that RHS, not the Dirac number current \(J\). Two requirements for a *joint derivative-positive event* are \(\min(L_+D_+,L_-D_-)>0\) and \(W=L_+B_-=L_-B_+>0\); these are stricter than having one derivative positive. Neither requirement defines an anti-trapped sphere (which has actual \(D_+>0,D_->0\)), nor is their failure a theorem excluding eventual opening.

The constraint equations give
\[
L_\pm D_\pm=-4\pi GR(\rho+p_r\pm2f),\qquad
W=\frac{2Ge^S}{R^2}(4\pi Q-e^Sm).
\]
The first equality can be checked by substituting the full RHS for \(R_{tt}\), then eliminating the Hamiltonian and momentum residuals. The second follows directly from the mixed equation and \(\rho-p_r=2e^{-S}Q/R^3\). At general \(S,P\), use affine variables for the own-ray statement and unrescaled \(B\) for the mixed one; their derivatives cannot be exchanged.

## Physical number-current restriction

The two reduced chiral spinors form \(c\). Write \(X=\sigma_x,Y=\sigma_y\) on its internal doublets, \(\Sigma=\operatorname{diag}(+1,-1)\) on chirality, \(n=c^\dagger c\), \(J=c^\dagger\Sigma Xc\), \(Q=c^\dagger\Sigma Yc\). The term \(-i\Sigma X\partial_x\) in the Dirac generator yields \(\partial_t n+\partial_x J=0\), and the term \(\Sigma(e^S/R)Y\) is Hermitian and drops out of this local conservation equation. Because \(\Sigma X\) and \(\Sigma Y\) are Hermitian involutions that anticommute,
\[
J^2+Q^2\le n^2.
\]
One line of proof: \(u\Sigma X+v\Sigma Y\) has operator norm \(\sqrt{u^2+v^2}\); evaluate on \(c\) and choose \((u,v)=(J,Q)\). It is possible to attain equality locally as spinor algebra, for example one populated chiral block \((1,(4+3i)/5)/\sqrt2\), giving \(n=1,J=4/5,Q=3/5\). This is not a self-gravitating solution. It illustrates why a positive mixed derivative requiring \(Q>0.7n\) would fail in that local state, despite passing a norm-only screen. A purely one-way null current (\(|J|=n\)) has \(Q=0\); it cannot pay a positive mixed mass cost.

For any measurable qualifying set \(A\) with \(m>0\), positive \(W\) therefore implies
\[
\frac{1}{4\pi}\int_A e^S m\,dx\;<\;\int_A\sqrt{n^2-J^2}\,dx\;\le\;
\sqrt{\left(\int_A(n+J)dx\right)\left(\int_A(n-J)dx\right)}.
\]
The strict comparison presupposes a nonzero measure. The last step is the integral Cauchy–Schwarz inequality applied to the two nonnegative characteristic current densities. It uses the **local** current before combining; opposite currents may cancel in the rightmost, weaker bound. This is a Pauli-matrix norm identity coupled to a spherical focusing equation, not a new probability inequality.

## Local action restriction without a global spectrum

Let \(Hc=-i\Sigma X c_x+\Sigma(e^S/R)Yc\) denote instantaneous reduced Hamiltonian action, \(a=\operatorname{Re}c^\dagger Hc\) and \(h=e^S/(2R)\). Then \(\rho=2e^{-2S}a/R^2\). Simultaneous positive affine own-ray derivatives give \(\rho+p_r+2|f|<0\), hence
\[
a<hQ-\tfrac12e^{2S}R^2|f|,\qquad
\frac{a}{n}< h_{\mathrm{pol}}:=h\sqrt{1-(J/n)^2}-\frac{e^{2S}R^2|f|}{2n}\le h ,
\]
where \(n>0\) (at \(n=0\) the bilinear sources and flux vanish). If \(\Omega>\sup_A h\), then pointwise Cauchy–Schwarz gives
\[
n(\Omega-h_{\mathrm{pol}})^2\le\|(H-\Omega)c\|^2 .
\]
Combining with the mixed condition yields, for \(A\subseteq I\) on the same time slice with \(m>0\),
\[
\int_A \frac{e^S m}{4\pi}(\Omega-h_{\mathrm{pol}})^2\,dx
\le \int_I\|(H-\Omega)c\|^2\,dx .
\]
One can strengthen the integrand's mass weight to \(\sqrt{(e^Sm/(4\pi))^2+J^2}\). The numerical comparison in this checkpoint does not use that last strengthening. For the conservative geometry-only threshold use \(h\) instead of \(h_{\mathrm{pol}}\), or \(\sup_A h\) at further loss. This proof needs smooth enough local fields and a finite action norm on \(I\), **not** self-adjointness on a truncated interval, a boundary condition for \(H\) on that interval, or conservation of a global spectral variance.

Writing \(N=\int_I n\), \(a_I=\int_I a\) and \(b_I=\int_I\|Hc\|^2\), the denominator in the cost-to-supply diagnostic is \(N\Omega^2-2a_I\Omega+b_I\). The exact geometry-only numerator is likewise quadratic in \(\Omega\), since \(h(x)\) is known on the slice. Optimize the ratio by real roots of its quadratic derivative numerator and the two endpoint limits. A ratio above one disproves the hypothesis that the *whole tested interval* qualified with these diagnostic values. It is not independent proof of time evolution; the action on the right must be supplied by each slice. The refined current-plus-stress ratio is evaluated at the same geometry-optimized frequency, not reoptimized. At \(t=0\) CP243's global frequency-moment formula is recovered only if the reference Hamiltonian and global modes are used and one integrates over its full domain; the local action variance here is not that global spectral variance.

## Moment-matched bands on the initial geometry

Let frequencies be \(\omega_j>0\) and normalize by reference energy to \(\sum|q_j|^2=1\). Fixing particle-weighted mean \(\mu\) and variance \(v\) is equivalent to
\[
q^\dagger\operatorname{diag}(1/\omega_j)q=1/\mu,\quad
q^\dagger\operatorname{diag}(\omega_j)q=(v+\mu^2)/\mu .
\]
Both are affine over density matrices, as is the frozen Hamiltonian density. Linear programming verifies feasibility of the two moment conditions *alone* and gives attainable bounds on the fraction of reference energy in the low band. Arbitrary signed multipliers for these moments and density follow CP243's dual bound. Weights are constrained to a simplex on tested margin functionals; a separately reconstructed full eigenvalue certifies the reported finite-dimensional upper expression even if the numerical optimizer does not converge to the best one. When using zero objective, any negative upper certificate instead proves the relaxed density-and-moment set empty. This is why a very negative dual value should not be read as a feasible physical slope. The dephased comparison zeroes the low/high off-diagonal blocks in the *observables*, equivalent to block-dephasing the density matrix before testing the same constraints. It is a different admissible relaxed set, so comparing upper bounds does not prove a physical phase gain.

## Related work and boundary

[Ventrella and Choptuik](https://arxiv.org/abs/gr-qc/0304007) give a dynamical massless spherical comparator; [Hayward](https://arxiv.org/abs/gr-qc/9408002) provides quasi-local mass and trapping conventions. As a different class, [Blázquez-Salcedo and Knoll](https://doi.org/10.1140/epjc/s10052-020-7706-3) study multi-spinor spherical systems, including examples whose nonzero radial flux forces time dependence. None of those citations is used as a claim of priority for CP244. Contact terms, realistic materials, full exterior evolution, gauge-independent global positivity, and future completeness are outside the verified result.
