---
title: "Waiting cannot overcome the weak contact stress budget"
author: "Ernest Flagship 01 | Checkpoint 121 | 13 December 2026"
---

**KISS.** Even if fermions have enough time to pair, the resulting attraction still has to compete with their motion. In the weak cutoff model, Pauli exclusion limits that attraction for **every** many-body state, including states that cannot be described by ordinary pairing theory. The bound also holds on an actual round closed spatial slice, with its discrete Dirac modes. In the weak test, the complete homogeneous matter stress still decelerates expansion and cannot turn contraction into a bounce. An inhomogeneous star, particle production, and vacuum effects remain outside the result.

## 1. A contact-energy ceiling without a Wick assumption

[CP120](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/138) limited linear pairing growth; the next question for [Issue #14](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/issues/14) is whether arbitrarily long dwell could nevertheless generate enough stress change. Use the signed local minimal Einstein–Cartan contact of [CP065](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/82), $\mathcal L_{\rm int}=+g A_\mu A^\mu$, $g=3\pi G/2$, in the same **particle-only**, positive-free-band cutoff model. Include all connected correlations within that model. No mode at exactly zero kinetic energy belongs to the band. In flat space this is automatic in the continuum; on a compact flat regulator box choose a spin structure without zero modes or explicitly omit them.

For $N$ Dirac flavors and physical cutoff $\Lambda$, let $K=d\Gamma(h)$ be the free Hamiltonian on the retained positive modes. Let $a_i(x)$ be their projected, bounded annihilation fields (one index includes spin and flavor). Let $C(r,x)=\sum_i\|a_{i,\le r}(x)\|_{\rm op}^2$ be the diagonal trace of the point evaluation projector. The regulated local interaction is the ordinary normal-ordered contact on this Fock space. Using the axial matrices $\Gamma_0=\gamma^5$, $\Gamma_i=\Sigma_i$ in an orthonormal frame, put $B=-2(\Gamma_0\otimes\Gamma_0-\sum_i\Gamma_i\otimes\Gamma_i)$. Its norm is 8, also with flavor labels. For the ordered tensor $Y_{ij}(x)=a_j(x)a_i(x)\Psi$,
\[
 \langle V\rangle_\Psi=\frac g2\int \langle Y(x),B\,Y(x)\rangle \,dx,\qquad
 |\langle V\rangle_\Psi|\le4g\int\|Y(x)\|^2dx .
\]
The factor $1/2$ is for ordered slots; no additional direct-minus-exchange term is inserted. This is an exact CAR operator identity on the finite-particle core rather than a Wick factorization. The proof below yields extension by continuity on the kinetic form domain.

**Separate by the higher momentum, not particle number.** Fix $0<\beta<1$ and let $r_j=\Lambda\beta^j$ define shells $(r_{j+1},r_j]$. In curved space use the absolute comoving Dirac spectral parameter converted to physical momentum; $h\ge p$. Split each pair according to its highest shell. In one term the other leg is below $r_j$; in the second it is below $r_{j+1}$. By anticommutation move the softer annihilation to the left. Its norm is bounded by its one-particle point-evaluation norm. Let $K_j$ be the expectation of kinetic energy in shell $j$, and $C(r)=\sup_x C(r,x)$. Orthogonality of retained modes and $h\ge r_{j+1}$ give
\[
 \|Y\|_{L^2(x)}\le \sum_j[\sqrt{C(r_j)}+\sqrt{C(r_{j+1})}]
                 (K_j/r_{j+1})^{1/2},\qquad
 |\langle V\rangle|\le 4g\,K\sum_j
       \frac{[\sqrt{C(r_j)}+\sqrt{C(r_{j+1})}]^2}{r_{j+1}} .
\]
In the sums $K$ without an operator argument means its expectation. In a compact chamber one may omit empty high shells and use the exact minimum energy of each nonempty shell in place of its lower edge. This is the step that avoids any divergent total-number assumption for soft, massless particles. No first/second density-matrix factorization is used. Mixed states follow by linearity of the form bound.

\newpage

## 2. Exact flat and closed spectral constants

In the flat continuum the two positive spin states give $C(r)=Nr^3/(3\pi^2)$ even at nonzero mass when the cutoff uses $|\mathbf p|$. Thus
\[
 |\langle V\rangle|\le B_{\rm flat}\,\zeta K,\qquad
 \zeta=NG\Lambda^2,\qquad
 B_{\rm flat}=\frac2\pi\min_{0<\beta<1}
       \frac{(1+\beta^{3/2})^2}{\beta(1-\beta^2)}
       =2.9744531\ldots .
\]
The minimizing $\sqrt\beta$ solves $2(\sqrt\beta)^3+3(\sqrt\beta)^4=1$. These are sufficient constants of the proof, not exact best operator constants. A flat antiperiodic torus supplies the density-level homogeneous limit: disjoint unit cells give a finite-volume count majorant at most eight times the continuum estimate for every nonempty shell (the smallest nonzero momentum is the distance from the nearest lattice point to the origin). For fixed $\Lambda$, each shell count tends to its continuum value and this uniform majorant sums geometrically, justifying the limit. The finite-volume exact counts are tested separately.

For a round three-sphere of physical radius $R$, the intrinsic two-component Dirac eigenvalues are $\pm(n+3/2)/R$ with multiplicity $(n+1)(n+2)$ per sign, by [Camporesi and Higuchi](https://arxiv.org/abs/gr-qc/9505009). A four-component massless Dirac field has two positive-energy chiral blocks using opposite intrinsic signs. Sphere transitivity makes the diagonal trace constant. If $n$ is the highest retained level at radius $r$,
\[
 C_R(r)=\frac{N(n+1)(n+2)(n+3)}{3\pi^2 R^3}
        \le\frac{16}{9}\frac{Nr^3}{3\pi^2}.
\]
At the threshold $rR=\nu=n+3/2$, the ratio is $(1-1/(4\nu^2))(1+3/(2\nu))$, decreasing for $\nu\ge3/2$ and highest at the first shell. Thus one rigorous all-radius coefficient is $B_{S^3}=(16/9)B_{\rm flat}=5.2879166\ldots$. Exact counts and actual shell floors give stronger ceilings at selected cutoffs (e.g. 1.13177 at $R\Lambda=1.5$ and 2.92838 at 50.5). This uses actual closed spatial harmonics, not a flat momentum spectrum with a closed clock. It does not extend to arbitrary curved spaces by name alone: an appropriate local spectral-projector bound is needed.

**Why connected correlations matter.** Four positive-energy chiral modes are two opposing momenta for each of two flavors. The equal mixture of the two same-flavor opposite-spin pairs and the equal mixture of the two different-flavor parallel-spin pairs have identical one-body density matrices, occupation $1/2$ per mode, no anomalous covariance and the same $K$. The first has contact energy $-8g/\mathcal V$; the second has zero, where $\mathcal V$ is the box volume. They are not both described by Wick reconstruction from those densities. Exact finite CAR matrices reproduce these values and the normal-ordering convention independently. The bound above covers both and coherent generalizations without first reconstructing the interaction from their one-body densities.

**Zero-mode adverse control.** If one artificially admits two exactly zero-energy periodic massless modes in one chiral singlet and uses the corresponding normal ordering, their free energy is zero while this contact is $-8g/\mathcal V$. This genuinely defeats a relative bound in that enlarged convention, not the stated positive-band estimate. There is no such eigenmode on the round three-sphere. Do not extrapolate an exact zero mode in a box to a continuum star.

**Spatially weighted version.** With a nonnegative window $w(x)$ the same argument works in $L^2(w\,dx)$, replacing $K$ on the right by
$\mathcal K_\beta[w]=\sum_j r_{j+1}\int w\,\sum_i\langle a_{i,j}^\dagger a_{i,j}\rangle dx$.
This is a positive, band-resolved localized quantity, not the signed Dirac energy in the window. It gives a bridge toward stellar shells only after proving an additional localization comparison, not a pointwise null-energy theorem.

\newpage

## 3. Complete homogeneous scale response and the closed dwell bound

For massless matter take a flat or a round closed spatial metric with a homogeneous scale factor. Keep the projected modes and cutoff **fixed in comoving coordinates**. The conformally rescaled fermions furnish a fixed one-particle basis, including the exact $S^3$ spectrum in the closed case. The matter Hamiltonian in proper time has the scale dependence
\[
 H(a)=a^{-1}K_c+a^{-3}V_c,\qquad
 \rho=\rho_K+\rho_V,\qquad P=\rho_K/3+\rho_V ,
\]
where each $\rho$ is the corresponding energy divided by the physical volume $a^3\mathcal V_c$. Pressure is the response to varying the physical volume at fixed quantum state and comoving cutoff. It includes the matter energy response, not a claim that the algebraic axial vertex alone gives a direct null projection. In finite mode volume, arbitrary correlated states obey unitary evolution; $\operatorname{tr}(\dot\rho_{\rm state}H)=0$ and $d\langle H\rangle/dt=\dot a\langle\partial_a H\rangle$ give exact continuity $\dot\rho=-3H_{\rm Hub}(\rho+P)$ in this model. Use invariant states or the density-level homogeneous limit for the homogeneous equations. This is a projected, regulated model, not a covariant renormalization of the sea stress or a claim about its full spatial characteristic structure.

Let $\delta=B\zeta$ and suppose $\rho_K>0$. Regardless of how long correlations have formed,
\[
 \rho\ge(1-\delta)\rho_K,\qquad
 \rho+P\ge(4/3-2\delta)\rho_K,\qquad
 \rho+3P\ge(2-4\delta)\rho_K .
\]
At terminal $\zeta=.01$ the interaction is at most 2.975% of flat-continuum kinetic energy and 5.288% on every round closed slice. These are rigorous ceilings, not measured fractions. The null and strong energy signs remain positive; a flat massless homogeneous bounce is impossible, and in the closed model with no extra cosmological constant a hypothetical $H_{\rm Hub}=0$ is a maximum of scale, not a minimum. Thresholds from this proof for strict positive $\rho+3P$ are $\zeta<0.168098$ flat and $\zeta<0.094555$ rounded down on the sphere. They are not generally valid EFT cutoffs. For a massive field the fixed-slice energy inequality also holds when $h\ge p$, but changing its projection with scale can alter the stress derivative; no massive homogeneous pressure inference is made here.

**A finite exact-geometry dwell ceiling.** On the closed homogeneous solution choose $a$ as physical radius, start from rest at $a_i$, restrict the entire segment to $\delta\le\delta_*<1/2$, and write $\eta=(1-2\delta_*)/(1-\delta_*)$. Then $\rho+3P\ge2\eta\rho$. The Friedmann constraint without a cosmological constant gives $\ddot a\le-\eta(1+\dot a^2)/a$. On the contracting branch integrate $d\log(1+\dot a^2)/da$ to obtain
\[
 \dot a^2\ge(a_i/a)^{2\eta}-1,\qquad
 \frac{t(a_i\to(1-d)a_i)}{a_i}\le
       \int_{1-d}^1\frac{dy}{\sqrt{y^{-2\eta}-1}} .
\]
Here $d$ stands for fractional contraction, not a density. No stationary waiting point is inserted and the clock is for actual closed spherical harmonics with projected stress. At $\zeta_f=.01$, the first ten percent contraction takes at most $0.449023\,a_i/c$ (restoring $c$); radiation without contact takes exactly $0.435890\,a_i/c$. This is a bound in the stated homogeneous gravitating model, not a bound on the lifetime of a hydrostatic stellar core. Even if a different forcing allowed dwell, it would not defeat the instantaneous all-state stress bound within this model.

\newpage

## 4. Controls and research decision

![Left: exact mode counts tighten the universal curved interaction bound. Right: upper dwell curves after closed release from rest. The clock is a comparison bound, not an isolated stellar simulation.](all-state-bound.png){width=91%}

Eight-mode full Fock controls include off-diagonal scattering and all particle-number blocks. The calculated signed contact-to-free operator norms are below their exact finite-mode shell ceilings. Independently evaluating the local normal-ordered charges agrees with the antisymmetric two-body matrix to $5.6\times10^{-17}$ in the four-mode control. The same calculation exposes the zero-mode failure when the excluded modes are deliberately admitted. The sphere count is checked against the exact polynomial multiplicities and approaches the flat coefficient for large $R\Lambda$. Closed dwell quadrature agrees with independent integration of the saturated comparison ODE to $6\times10^{-12}$ in radius units, including the exact radiation result. These checks do not certify a smaller continuum coefficient than the proof.

**Decision for the collapse campaign.** Within the massless particle-only projected homogeneous model, even unlimited pairing and other many-body correlations cannot overturn the weak-contact energy and pressure budget. This settles the proposed dwell loophole for that model more directly than trying to wait for a gap. It does **not** show general Einstein–Cartan collapse is singular, or bound the full stress of an inhomogeneous star, real antiparticle production, or strong-cutoff physics. The weighted localization estimate is a starting point for an exterior shell audit using positive-energy projectors and controlled window commutators. The remaining physically important loopholes require a local, conserved stress treatment that does not assume a closed no-sea particle sector after violent evolution.

**Literature scope.** [Freidel, Minic and Takeuchi](https://arxiv.org/abs/hep-th/0507253) describe torsion-mediated contact; our sign is fixed in CP065. [Bach, Lieb and Solovej](https://arxiv.org/abs/cond-mat/9312044) place generalized Hartree–Fock and quasifree states in context; the bound here does not impose their state ansatz. [Lieb and Thirring](https://doi.org/10.1103/PhysRevLett.35.687) give a different kinetic-energy result underlying fermionic stability of matter. This argument is a cutoff-dependent contact relative form bound, not their unrestricted inequality. Neither this comparison nor the prior pairing checks establish novelty priority.
