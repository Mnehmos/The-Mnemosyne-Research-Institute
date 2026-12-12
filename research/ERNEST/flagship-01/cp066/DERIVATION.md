# CP066: positive-energy occupation, Pauli ceiling, and timelike optical bounds

## Model fixed before testing

Use CP065's attractive-gravity normalization in \(+---\), \(L_{\rm int}=+g A_\mu A^\mu,\ g=3\pi G/2\), with \(N\) equal-mass Dirac species and classical Hartree mean current \(A^\mu=(D,\mathbf0)\). Occupied modes are in the positive **dressed** quasiparticle branch, diagonal in momentum and helicity. Arbitrary \(0\le f_a(\mathbf p)\le1\) is allowed for each species and helicity; no assumption of thermodynamic equilibrium. Only particle branch occupations are counted, with \(|\mathbf p|\le\Lambda\). No sea, antiparticles, Fock contractions, pairing, coherence, renormalized vacuum terms, or curved-shell identification. Write \(\zeta=NG\Lambda^2\); a parametric weak species regime means \(\zeta\ll1\), not a claim of a universal numerical cutoff. Reverse all helicity labels if \(D<0\), so \(D\ge0,\ b=2gD\ge0\).

The positive eigenvalue of \(H_b=(h p-b)\gamma^5+m\beta\) in helicity \(h=\pm1\) is \(\varepsilon_h=\sqrt{m^2+(p-hb)^2}\). Its axial expectation is \(a_h=(hp-b)/\varepsilon_h\) and radial group factor \(v_h=h a_h\). Its spatial axial expectation is \(h\hat p\). Angular-odd sums vanish in an isotropic state. \(D=\int a_h f\), with integrals over occupied species and phase space \(d^3p/(2\pi)^3\). Since \(\partial_b a_h=-m^2/\varepsilon_h^3\le0\), fixing occupations makes the axial field reduce positive D relative to the undressed occupations. The fixed-occupation equation \(b-2gD(b)=0\) has at most one solution since its left side is strictly increasing, and for a nonnegative bare \(D\) it has one nonnegative root, \(b<\Lambda\) for any nonzero solution. For \(m=0\) this continues with the branch kink on the measure-zero sphere \(p=b\) and monotone occupation integral. No claim that a distribution dynamically remains in its stationary branch.

## Sharp Pauli contact budgets

In the free undressed basis \(E=\sqrt{m^2+p^2}\), positive signed axial charge comes only from one helicity per species. Each favored mode carries axial weight \(p/E\le \Lambda/\sqrt{\Lambda^2+m^2}\). Discard the unfavorable helicity for an upper bound on \(D^2/\rho_{\rm free}\). The minimum kinetic density at fixed favorable number \(n_+\) is bounded below by the massless filled Fermi ball, \(\frac34(6\pi^2/N)^{1/3}n_+^{4/3}\), by filling the lowest momenta, while \(n_+\le N\Lambda^3/(6\pi^2)\). Thus
\[
 \frac{gD^2}{\rho_{\rm free}}\le\frac{\zeta}{3\pi}\,\frac{\Lambda^2}{m^2+\Lambda^2}.
\]
The massless bound is attained by the fully polarized single-helicity ball. For a massive comparator one can optimize without assuming a ball: \(D^2/\rho=\sup_{w\ge0}(2wD-w^2\rho)\); the maximizing occupation for any w is precisely unity where \(E^2/p<2/w\), zero elsewhere. Momentum dilation shows that an optimal nonempty interval reaches the upper cutoff (under dilation the axial weight grows, \(E\) grows at most linearly, and phase space scales cubically). The audit compares a shell root to a separately sorted 4000-node occupation optimization at 10 masses; these numerical massive results are diagnostics, not needed for the analytic ceiling. A 40% contact fraction like CP065's local prepared comparator already requires \(\zeta\ge6\pi/5\) in the most generous undressed model.

In the dressed model, favorable positive axial charge is only from \(h=+,\ p>b\); its occupancy count is at least D, and \(\varepsilon\ge p-b\) there. An exact kinetic split on the dressed state is \(\rho_{\rm kin}=\int\varepsilon f+bD\), \(\rho=\rho_{\rm kin}-gD^2\). Fill the smallest momenta above b to supply count D, since \(p-b\ge0\); define \(p_*=b y,\ y^3=1+6\pi^2 D/(N b^3)=1+2\pi/(NG b^2)\). This proves
\[
 \rho_{\rm kin}\ge\frac{N(p_*^4-b^4)}{8\pi^2},\qquad
 \frac{gD^2}{\rho_{\rm kin}}\le\frac{2(y^3-1)}{3(y^4-1)}.
\]
The capacity condition is \(p_*\le\Lambda\); it also gives \(b/\Lambda\le\frac{\zeta}{2\pi}[1-(b/\Lambda)^3]\). The universal \(\zeta/(3\pi)\) ceiling follows alternatively by comparing the minimal shell \(\int p\,f\) to the minimal massless ball at count D. The displayed stronger ratio decreases for \(y>1\), since \(y^4-4y+3>0\); to reach \(2/5\) requires \(y\le y_*\), the nontrivial root of \(3 y_*^4-5y_*^3+2=0\). By \(\zeta\ge (NG b^2)y^2=2\pi y^2/(y^3-1)\) and monotonicity, \(\zeta\ge6.4891628698\ldots\). The massless filled shell \(b<p<\Lambda\), favorable helicity only, saturates this bound at threshold, but need not be an equilibrium of an interacting quantum theory. These energy ratios compare homogeneous models to the *order of effect* in CP065, not its prescribed local curved jets to an isotropic gas.

## Exact optical signs in the self-consistent isotropic model

From CP065's complete Hilbert stress, the on-shell metric term contributes \(+gD^2\) to energy and \(-gD^2\) to pressure in this split; use dressed rather than free frequency for the time derivative. With \(x=p-hb\), self consistency \(bD=2gD^2\), and \(p v_h=x^2/\varepsilon_h+b a_h\),
\[
 \rho=\int\varepsilon_h f+gD^2,\qquad
 P=\frac13\int p v_h f-gD^2,
\]
\[
 \rho+P=\int\left(\varepsilon_h+\frac{x^2}{3\varepsilon_h}\right)f+\frac13 bD\ge0,\qquad
 \rho+3P=\int\left(\varepsilon_h+\frac{x^2}{\varepsilon_h}\right)f\ge0.
\]
These are exact for the stated homogeneous isotropic stationary occupations at **any coupling**; a ratio comparison with the prepared classical data is not required for the result. There is no radial null defocusing and no negative perfect-fluid acceleration source from this channel. No assertion about terms outside the Hartree model follows.

## Directional test and explicitly allowed failure at strong coupling

Allow angular anisotropy, retain \(\mathbf A=0\) and total energy flux \(\mathbf J=0\). Even occupations are a sufficient realization of both; the calculation below only needs the two vanishing vector sums. For \(t=\hat p\cdot\hat n\),
\[
 T(k,k)=\rho+P_{nn}=\int (\varepsilon_h+p v_h t^2)f .
\]
The \(h=-\) contribution is nonnegative, as is \(h=+,p\ge b\), both for any t and m. Only \(h=+,b/2<p<b\) can contribute a negative term. There it is bounded below by \((b-2p)|a_h|\), from \(\varepsilon_h=(b-p)/|a_h|\) and \(t^2\le1\); at \(p\le b/2\) it is nonnegative. Let the magnitude of axial charge in that potentially harmful region be \(Q\ge0\). Then favorable positive count is at least \(D+Q\). In the angular relaxation, maximize the negative contribution by filling from b downward at effective occupation \(|a_h|f\le1\). Bound the favorable energy by filling from b upward at unit occupancy. Allow all angular phase space in these bounds, even though their preferred ray angles cannot simultaneously fill all directions. In \(Nb^4/(2\pi^2)\) units the lower bound is
\[
 P(y)-M(c),\quad P(y)=y^4/4-y^3/3+1/12,\quad M(c)=1/6-c^4/2+c^3/3,
 \quad y^3=1+\chi+1-c^3,\quad c\in[1/2,1],\quad\chi=\frac{D}{Nb^3/(6\pi^2)}=\frac{2\pi}{NG b^2}.
\]
If the favorable fill cannot fit under the cutoff then that Q is infeasible; dropping this restriction only weakens the lower bound. At fixed \(\chi\) minimize over \(\xi=1-c^3\). The derivative is \((y-2c)/3\), strictly increasing with \(\xi\). If \(\chi\ge7\), the optimum is at \(\xi=0\) and nonnegative; otherwise \(y=2c,\ c^3=(\chi+2)/9\), with lower bound \((54c^4-36c^3-1)/12\). Let \(c_*\) be the unique root of this numerator in \((1/2,1)\). The directional NEC is proven if \(NGb^2\le\eta_*=2\pi/(9c_*^3-2)\simeq4.7732\). From the occupation capacity, \(\zeta\ge (NGb^2)(1+2\pi/(NGb^2))^{2/3}\), a strictly increasing function of \(NGb^2\). Therefore \(\zeta\le8.356\) is a conservative explicitly certified sufficient bound, not a sharp onset or a universal gravity cutoff.

An exact massless falsifier prevents extending the isotropic all-coupling sign to all anisotropy. Use favorable-band helicity \(h=+\) throughout, \(b=1\), unit occupations in the upper shell \(p\in[1.02,1.10], |t|\le.10\) and lower shell \(p\in[.90,.98], |t|\ge.95\). These have finite measure and make \(\mathbf A=\mathbf J=0\) by evenness. Fix G by the exact positive net D. The normalized axial-direction null stress in \(Nb^4/(2\pi^2)\) units is \(-89103439/37500000000\), while the transverse and isotropized stress are positive. The example requires \(\zeta=464.437\ldots\), far outside the weak regime; boxed exact rational phase-space integrals and supplementary massive quadrature controls are archived. This is not a stable quantum state construction or a result that the relaxation's sufficient threshold can be saturated.

[Diakonov, Tumanov and Vladimirov](https://arxiv.org/abs/1104.2432) derive a broader derivative expansion and explicitly average four-fermion terms in a fermion medium. [de Cesare, Mavromatos and Sarkar](https://arxiv.org/abs/1512.06074) include generalized coupling, Fock terms, quantum production and backreaction; our stationary positive occupied-branch Hartree result does not test those bounce mechanisms. Positive sea subtraction, coherent phase mixing, unequal spinor pairings and spatial derivatives in a spherical Cauchy evolution are not present here. No natural collapse reversal or sustained expansion follows.
