# CP067: connected exchange, complete stress, and the cold-gas instability

## Model and observable

Use the CP065 sign fixed by attractive Newtonian gravity and the stated \(+---\) action: \(L_{\rm int}=+g A_\mu A^\mu\), \(g=3\pi G/2>0\), \(A^\mu=\sum_i\bar\psi_i\gamma^\mu\gamma^5\psi_i\). This checkpoint restricts to homogeneous particle-only Slater/quasifree occupations, flavor diagonal, no sea, no antiparticles, no anomalous pairing or temporal coherence, sharp physical \(|\mathbf p|\le\Lambda\). Mean-field stationarity is tested at fixed occupation functions \(0\le f_{ih}(\mathbf p)\le1\), not presumed thermal equilibrium. First use isotropic distributions; a separate even-anisotropic test shows a boundary. This is normal-ordered HF for the stated contact, not a renormalized curvature-dependent QFT. The number of Dirac species is \(N\), \(\zeta=NG\Lambda^2\).

Define \(W_i=\sum f_{ih}\,u_{ih}\bar u_{ih}\) per flavor (positive particle density matrix times \(\gamma^0\); specifying this avoids a minus ambiguity in the notation for normal ordering). Rotational invariance gives
\[
 W_i=\frac14(\sigma_i I+n_i\gamma^0+D_i\gamma^5\gamma^0-i\varpi_i\gamma^5),\qquad D=\sum_i D_i .
\]
Here \(\sigma_i=\langle\bar\psi_i\psi_i\rangle\), \(n_i=\langle\psi_i^\dagger\psi_i\rangle\), \(D_i=\langle\bar\psi_i\gamma^0\gamma^5\psi_i\rangle\), and \(\varpi_i=\langle\bar\psi_i i\gamma^5\psi_i\rangle\). Wick contraction, with the flavor off-diagonal propagators absent, gives
\[
 C=\langle:A_\mu A^\mu:\rangle=D^2-\sum_i{\rm tr}(\gamma_\mu\gamma^5 W_i\gamma^\mu\gamma^5 W_i)
 = D^2+\sum_i[\sigma_i^2+\varpi_i^2+(n_i^2+D_i^2)/2].
\]
The direct term contains cross-flavor products, the exchange trace does not. For a single occupied particle the exact normal-ordered quartic expectation is zero before the homogeneous reduction. The sign was checked by exact Clifford matrices and independent creation/annihilation operators on explicit one- and two-flavor Slater states. Positive exchange in \(C\) lowers the contact energy \(-g C\), but this alone is not the optical result.

## The same functional fixes the fields and the stress

The energy functional is \(\rho=\sum_{ih}\int\langle H_{0i}\rangle f_{ih}-g C\), \(H_{0i}=\boldsymbol{\alpha}\cdot\mathbf p+m_i\beta\). Its first variation gives the one-particle Hamiltonian
\[
 H_i=\boldsymbol{\alpha}\cdot\mathbf p+M_i\beta+\widetilde M_i\,i\beta\gamma^5-B_i\gamma^5-V_i I ,
\quad M_i=m_i-2g\sigma_i,\ \widetilde M_i=-2g\varpi_i,\ B_i=2gD+gD_i,\ V_i=gn_i .
\]
On the upper reduced helicity branch \(E_{ih}=\varepsilon_{ih}-V_i\), \(\varepsilon_{ih}^2=M_i^2+\widetilde M_i^2+(p-hB_i)^2\). The pseudoscalar obeys \(\varpi_i=\widetilde M_i\int f_i/\varepsilon_i\), so \(\widetilde M_i=0\) on this branch. Likewise \(0\le M_i\le m_i\) follows from \(\sigma_i=M_i\int f_i/\varepsilon_i\). These are *complete* mode frequencies \(E\) with the same Hamiltonian zero as the fixed normal-ordered vacuum. A reduced-plus label \(\varepsilon>0\) does not logically imply \(E\ge0\). We do not impose global stability merely from that latter sign, nor declare every fixed-number negative-frequency state impossible.

For given occupations, the reduced field equations are the unique stationary point of the strictly convex function
\[
 \Phi=\sum_{ih}\int f_{ih}\sqrt{M_i^2+(hp-B_i)^2}
       +\sum_i (M_i-m_i)^2/(4g)+\tfrac12 B^T[gI+2g\mathbf1\mathbf1^T]^{-1}B .
\]
This is an auxiliary function for the self-consistency equations, not a minimization over occupations or a many-body stability proof. For exactly helicity-balanced occupations, \(D_i(B_i)\) at fixed \(M_i\) has sign opposite \(B_i\); \(\sum B_iD_i=2gD^2+g\sum D_i^2\ge0\) then implies no timelike mean from those fixed occupations. This does not prohibit a phase transition that changes the occupations themselves.

Put \(x=p-h B_i,\ \varepsilon=\sqrt{M_i^2+x^2}\). Then \(a_{ih}=h x/\varepsilon,\ v_{ih}=x/\varepsilon\) and \(D_i=\int a_{ih}f_{ih}\). The pair of energy and pressure expressions is
\[
 \rho=\sum_{ih}\int E_{ih} f_{ih}+g C,\qquad
 P=\frac13\sum_{ih}\int p v_{ih} f_{ih}-g C.
\]
The \(+gC\) in the energy corrects the double count in the dressed eigenfrequencies. For the pressure, rescale a finite homogeneous comoving box at fixed occupations and fixed microscopic couplings. At fixed spinors the density of every bilinear scales as inverse volume, so the contact energy contributes \(-gC\) to pressure. The momentum derivative of \(H_0\) gives \(\langle\alpha_{\hat p}\rangle=v_{ih}\), and variation of stationary spinor orientations cancels by the envelope property. This is a derivative at fixed mode labels, not an unphysical change in occupation at a moving cutoff. For comparisons of neighboring states leave slack in the common physical cutoff. The code compares this pressure independently to centered finite differences of the full energy after self-consistently redressing.

## Optical theorem and conservative weak bounds

The identity \(p v=x^2/\varepsilon+B_i a_{ih}\) yields
\[
 \rho+P=\sum_{ih}\int E_{ih} f_{ih}+\tfrac13\sum_{ih}\int\frac{x^2}{\varepsilon}f_{ih}
      +\tfrac13(2gD^2+g\sum_iD_i^2).
\]
Thus the isotropic NEC holds at every coupling if the sum of occupied complete frequencies is nonnegative, in particular if every occupied \(E_{ih}\ge0\). No free positive-energy state was used to infer exchange sign; both quasiparticle energy and virial are part of this inequality. The corresponding SEC identity differs:
\[
 \rho+3P=\sum_{ih}\int(\varepsilon+x^2/\varepsilon) f_{ih}
      -2g\sum_i(n_i^2+\sigma_i^2)
      =2\sum_{ih}\int E_{ih} f_{ih}-\sum_i m_i\sigma_i .
\]

For a result not requiring the complete-frequency condition, put \(K=\sum_{ih}\int p f_{ih}\). Pauli filling the two-helicity ball gives \(g\sum n_i^2/K\le(2/3\pi)G\Lambda^2\). Also \(\sum_i |B_i|n_i\le (2N+1)g\sum_i n_i^2\) and \(\epsilon+\frac{x^2}{k\epsilon}\ge(1+1/k)|x|\) for \(k=1,3\) since \(\epsilon\ge|x|\). Therefore sufficient cutoffs for isotropic NEC and SEC, respectively, are
\[
 \zeta\le\frac{3\pi}{2(2+7/(4N))},\qquad
 \zeta\le\frac{3\pi}{2(2+3/N)}.
\]
For even anisotropic occupation, the helicity-positive projector has its only direction dependence in \(I+h\boldsymbol\Sigma\cdot\hat p\). Even integration removes the odd pieces from \(W_i\), leaving the same local HF fields while the momentum pressure is directional. Here the mean spatial axial current and energy flux vanish, \(T_{kk}=\sum\int [E_{ih}+p v_{ih}t^2]f\), \(t=\hat p\cdot\hat n\). With \(\epsilon\ge p-|B_i|\), and a negative v group term possible only at \(p<|B_i|\), a conservative further sufficient bound is \(\zeta\le3\pi/[2(4+3/N)]\), independent of individual frequency sign. These cutoffs are mathematically sufficient conditions in this no-sea model, not quantum-gravity thresholds or necessary onsets.

## Counterchecks, including a mechanical obstruction

A massless isotropic unpolarized filled ball with \(gn=1.2p_F\) has positive \(\varepsilon=p\) but \(E\le-.2p_F\); the model gives \((\rho+P)/n=-.2p_F\) and positive \(\rho/n=.15p_F\). It refutes a no-go based only on the reduced-plus label. It is not a positive-complete-frequency example or evidence of a stable phase.

A **massive** unpolarized isotropic Fermi ball can instead have all occupied complete frequencies positive and negative SEC. In units \(M=1\), take \(p_F=1,\ gn=.9\), determine the bare \(m=M+2g\sigma\), and let \(N=1\). Then \(E\ge.1\). With bars denoting ball averages, \((\rho+3P)/n=2(\bar\varepsilon-.9)-m\overline{1/\varepsilon}\le 2\sqrt2-1/\sqrt2-2.7<0\). Numerical \(\rho+3P=-.0414802,\ \rho+P=.0173669\), and \(\zeta=1.8\pi\) at minimal cutoff \(p_F\) (a 5% cutoff slack gives \(\zeta\simeq6.23\)). This is not a stable negative-pressure route:
for any single-species cold unpolarized filled ball with negative SEC,
\[
 4g n^2\ge 2g(n^2+\sigma^2)>\int(\varepsilon+p^2/\varepsilon)f\ge 2\int p f=\tfrac32 n p_F,
\]
so \(gn>3p_F/8\). At fixed bare m and g, \(\mu=\epsilon_F-gn\) and
\[
 M'=-\frac{2g(M/\epsilon_F)}{1+2g\int p^2\epsilon^{-3} f}\le0,\qquad
 n\,\mu'=\frac{p_F^2}{3\epsilon_F}+\frac{nM}{\epsilon_F}M'-gn<-p_F/24.
\]
Mechanical equilibrium compressibility is negative, \(dP/dn=n\,d\mu/dn<0\). This excludes ordinary stable cold Fermi-ball matter on that SEC-negative branch; it is not an independent collisionless growth-rate/RPA calculation or a statement about nonthermal configurations. The massless case uses the limiting zero derivative for M.

Finally an **even anisotropic** massless countercheck with all complete frequencies positive prevents extending the all-coupling isotropic theorem. In units \(V=1,B=2\) take only h=+, a lower shell \(.8\le p\le.9\) with polar caps \(|t|\ge.95\), and an upper shell \(3.02\le p\le3.05\) with an equatorial belt \(|t|\le7750/118431\). Occupy these finite regions at unit density. The upper population is five times the lower, so \(D/n=2/3\), and selecting \(g=1/n\) fixes \(V,B\). Both spatial A and energy flux vanish by angular parity. The minimum complete occupied frequency is .02. Exact rational angular/momentum moments give negative \(T_{kk}\) along the axis and positive transverse \(T_{kk}\), but \(\zeta\simeq1795.68\). This is an explicitly strong-coupling comparison, not a controlled anisotropic collapse mechanism.

The comparison to [Diakonov, Tumanov and Vladimirov](https://arxiv.org/abs/1104.2432) uses their direct/exchange contraction structure for a broader derivative-order EFT. [Lucat and Prokopec](https://arxiv.org/abs/1512.06074) consider backreaction and Fock terms with generalized torsion coupling and dynamical fermion propagators. The present no-sea, normal-ordered stationary state results neither reproduce nor negate their bounce model. No curved shell, dynamical phase selection, stable two-way reversal, or sustained expansion has been shown.
