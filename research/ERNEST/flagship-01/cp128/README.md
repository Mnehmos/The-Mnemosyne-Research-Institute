---
title: "Spherical averaging cuts the local fermion onset credit"
author: "Ernest Flagship 01 | Checkpoint 128 | 13 December 2026"
---

**KISS.** A fermion pattern optimized at one point loses more than half of its useful stress when it has to work over an entire sphere. A rotationally invariant state can still pass the local test at a larger radius, but the amount and placement of its energy become a separate obstacle. This is a comparison of frozen free-field sources, not an evolving star.

## 1. Impose rotation before optimizing

Continue [CP127](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/145) and [Issue 14](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/issues/14). In the inertial free positive-frequency Dirac comparator let \(X=\rho_f+j_f,\ Y=-(p_f+j_f)\). Addition of nonnegative rest dust allows the local first-contact gate only when \(X\le q<Y,\ q=1/(8\pi G R^2)\). Here \(j\) is positive outward, \(p\) is radial pressure. These are same-slice rest-frame components. The theory has no torsion interaction, antiparticle coherences, full dynamical geometry or state preparation.

A rotationally invariant covariance acts identically on every magnetic mode of each \(j\), with a radial covariance for the two parities. Since all three radial observables are parity even, parity-twirling the state preserves their values; retaining both diagonal parity blocks loses nothing for this optimization or the scalar free-energy budget. This is different from averaging a pointwise optimizer and assuming that its extremal value survives. The relevant reports on angular decomposition are the [Dirac central spin-singlet construction](https://arxiv.org/abs/gr-qc/9801079) and [free spherical spinors in the partial-wave basis](https://doi.org/10.1140/epjc/s10052-018-6525-2).

Use CP074's spinor convention \((U\Omega_\kappa,-iV\Omega_{-\kappa})/r\). With \(K=|\kappa|,\ g_K=2K\), let \((l,l')=(K-1,K)\) for \(\kappa<0\), reversed for \(\kappa>0\), and \(E=\sqrt{p^2+m^2}\). With measure \(dp\) on the unit cutoff interval, the physical radial evaluation rows are
\[
 V(p)=\sqrt{2/\pi}\,p\begin{pmatrix}
 \sqrt{(1+m/E)/2}\,j_l(pR)\\
 -\operatorname{sgn}(\kappa)\sqrt{(1-m/E)/2}\,j_{l'}(pR)
 \end{pmatrix},\quad D=\partial_R V,\quad F=VE .
\]
Write \(A_r=\begin{pmatrix}0&i\\-i&0\end{pmatrix}\), representing the radial velocity matrix in this convention. The three radial kernels, up to the common \(g_K/(4\pi)\) multiplier, are
\[
 K_\rho=\operatorname{Sym}(V^\dagger F),\quad
 K_p=\operatorname{Sym}(V^\dagger A_r(-iD)),\quad
 K_j=\tfrac12\operatorname{Sym}[V^\dagger(-iD+A_r F)] .
\]
Complex radial phases are retained. For a real radial covariance the last trace would vanish, wrongly restricting the inward-flux route. Independent controls reproduce the known radial trace \(\rho-p=m(|U|^2-|V|^2)/r^2-2\kappa\,\mathrm{Re}(U^*V)/r^3\) with its angular factor, and the full-band signed ideal-gas values of density and pressure, with zero total flux.

At each angular block the operators have rank at most six. For a positive contraction covariance the maximum of a linear form is its positive spectral trace. The local joint supremum for \(X\le Y\) is found with \(\inf_{t\ge0}\sum_\kappa\mathrm{Tr}[K_Y+t(K_Y-K_X)]_+\), checked with primal covariances. A finite fixed-energy comparison instead uses the exact operator inequality \(E\ge Q(Q^\dagger E^{-1}Q)^{-1}Q^\dagger\), where \(Q\) is the orthonormal basis of the local frame; it follows by minimizing the unrestricted energy at fixed frame projection. For an **imposed** free matter budget \(2GE_{\rm free}/R\le2\) and \(X\le q\), any nonnegative two dual multipliers give the corresponding upper bound on \(Y\). The budget is not an exact statement about ADM mass during collapse.

## 2. Spherical local optimum versus one point

All units in the table are one cutoff momentum for \(m\), the inverse cutoff for \(R\), and \(N\Lambda^4\) for \(Y\). Every row was repeated with a larger radial quadrature and angular cutoff (maximum angular label from \(R\Lambda+35\) to \(R\Lambda+50\)); local suprema agree within \(10^{-10}\) in these units. Signed gas completeness agrees within \(2\times10^{-10}\). The observed convergence is not an interval certificate of the angular tail or a proof uniform in \(R\).

| \(R\Lambda\) | Massless local joint supremum | \(m/\Lambda=0.25\) | \(m/\Lambda=1\) |
| ---: | ---: | ---: | ---: |
| 12 | .00236058 | .00253008 | .00296666 |
| 25 | .00268797 | .00285461 | .00324948 |
| 35 | .00277057 | .00293553 | .00331382 |
| 50 | .00282876 | .00299209 | .00335657 |
| 80 | .00287491 | .00303653 | .00338837 |
| 128 | .00289996 | .00306039 | .00340446 |

The largest massless value in this table is only about 45% of CP127's exact one-point optimum, \(0.00645847\). The finite-\(j\) witness at \(R\Lambda=50\) or 80 uses a slight shift from the local dual optimum to achieve strict \(X<Y\), then scales the occupation to place \(q\) between \(X\) and \(Y\) for \(\zeta=NG\Lambda^2=0.01\). Adding nonnegative rest dust can match the local equality. The two states are normalized finite-rank covariances with complex radial phases. Their trace against the *actual* free energy, not the shorted lower bound, gives scaled \(2GE_{\rm free}/R=1.514\) and 0.833. A simple total-free-energy cap of 2 does not obstruct these cases. As a separate dual screen with that cap, the \(R\Lambda=35\) massless case has \(Y/q\le0.870\) numerically, but the analogous dual bounds at 50 and 80 exceed one.

## 3. A local winner still fails an outward mass budget

At a marginal sphere \(2Gm(R)=R\). If there are no strictly trapped **or anti-trapped** round spheres outward up to \(R+L\), and the areal radius is strictly increasing along the slice, then \(2G[m(R+L)-m(R)]\le L\). Here \(L\) is an areal-radius increment. More precisely the argument needs \(|U/W|\le1\) there, with \(U=nr\), \(W=sr>0\); this follows when \(C=2Gm/r\le1\). The spherical mass identity gives
\[
 \frac{dm}{dr}=4\pi r^2(\rho+(U/W)j)\ge 4\pi r^2(\rho-|j|).
\]
Consequently the lower shell ratio
\[
 \frac{8\pi G}{L}\int_R^{R+L}r^2(\rho_f-|j_f|)\,dr
\]
must not exceed one. This is a necessary condition even if the sign of the flux changes inside the shell. A nonnegative rest-dust reserve cannot improve it. The comparison treats the reconstructed flat free-field tensor as the frozen source, not a solution of the curved Dirac equations.

Both witnesses fail this stronger spatial test. At \(L\Lambda=4\) the lower shell ratio is about **2.34** at \(R\Lambda=50\) and **2.28** at \(R\Lambda=80\); halving the radial integration step independently preserves the large excess. Their local scaled \(X/q,Y/q\) values are \((0.96154,1.03846)\) and \((0.96251,1.03749)\). The outward failure does not follow from the total free energy or the local gate alone. It is a property of these reconstructed witnesses, not a bound on all spherical covariances. There is no interval numerical proof, and no attribution of the effect to physical torsion.

**Decision.** The independent two-point contradiction comes before any dynamical evolution: these two local winners cannot also leave the tested exterior submarginal. Next impose outward shell conditions *during* the all-angular optimization or find a physical source that redistributes the positive mass. For constraints valid for every admissible radial boost one can exploit \(\rho-|j|\) or bound the allowed flux sign; a constraint evaluated only with one chosen lapse or shift would not settle the question.
