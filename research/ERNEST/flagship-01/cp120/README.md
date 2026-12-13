---
title: "Pauli blocking confines the moving Cooper instability"
author: "Ernest Flagship 01 | Checkpoint 120 | 13 December 2026"
---

**KISS.** Letting a pair move through the collapsing fermion gas does not open a fast pairing channel in this model. The two fermions must both lie inside or both lie outside the Fermi sea. At nonzero pair momentum that requirement cuts away most of the phase space that drives the instability. Moving modes still grow if the momentum is exponentially tiny. I derived the boundary, checked both sides, and bounded transient growth even during contraction. This rules out a proposed loophole in one weak-coupling model, not all collapse reversal mechanisms.

## 1. Kinematics and the unblocked pairing operator

This continues [CP119](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/137) for [Issue #14](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/issues/14): massless, balanced, particle-only Dirac Fermi balls, equal flavors, normal exchange included, no renormalized sea or additional interactions. With the action audit's sign $\mathcal L_{\rm int}=+g A_\mu A^\mu$, $g=3\pi G/2$, the Hamiltonian is $-g:A_\mu A^\mu:$. Keep the same fixed comoving cutoff on **each** constituent. Use conformal time in units of the comoving Fermi momentum and work in the homogeneous momentum-space model (exact flat-space occupations; curvature below only changes the comparison clock).

Let $q=|\mathbf Q|/(2q_F)$ denote half the total comoving momentum in Fermi units, $x$ relative momentum in those units, $l_\pm=|\pm\mathbf x+q\mathbf e_z|$, and $l_\pm\le\lambda$. In the normal state $f_\pm=1_{l_\pm<1}$. In a pure quasifree tangent, the anomalous covariance $u_{ij}$ between an occupied and an empty orbital vanishes: differentiating $\Gamma^2=\Gamma$ at $\Gamma=\mathrm{diag}(f,1-f^T)$ gives $(f_i-f_j)u_{ij}=0$. Thus there is no freely chosen forcing from a blocked sector. The unblocked generator is
\[
  i\dot u=(D+S V)u,\qquad D=l_++l_--2,\qquad
  S=1-f_+-f_-\in\{+1,-1\},\quad SD=|D|.
\]
A dot here is conformal-time evolution after scaling by $q_F$. The common normal exchange shift cancels relative to the Fermi energy. For $q\ge1$ no two occupied particles have that total momentum, so $S=+1$ almost everywhere on the unblocked support, and the generator is self-adjoint even while the coupling changes. For $q\ge\lambda$ there is no band of pairs. Mixed-temperature or nonequilibrium occupation laws are outside this pure filled-ball proof.

**Exact prolate measure.** Put $\sigma=(l_++l_-)/2$, $d=(l_+-l_-)/2$. The azimuth-averaged relative measure is $(\sigma^2-d^2)/(2q)\,d\sigma\,dd$, with $q\le\sigma\le\lambda$ and $|d|\le d_*=\min(q,|\sigma-1|,\lambda-\sigma)$. This follows from $x_z=\sigma d/q$ and $x_\perp^2=(\sigma^2-q^2)(1-d^2/q^2)$. In particular, the admissible width in $d$ shrinks linearly as $\sigma\to1$ at each fixed $q>0$. At exactly zero total momentum this phase-space loss is absent.

**Chirality audit.** In chirality slots $\chi_\pm=\pm1$, the signed two-body spin matrix in units of $g$ is $\Gamma_\chi=-2(\chi_+\chi_- I-\sum_i\sigma_i\otimes\sigma_i)$, where $\sigma_i$ here are Pauli matrices. The normalized positive-energy helicity projectors give singlet overlap $(1-\chi_+\chi_-\,\widehat k_+\cdot\widehat k_-)/4$. Thus same chirality has one attractive singlet with eigenvalue $-8$ before spin projection and zero triplet. Opposite chirality has singlet $-4$, triplet $+4$. Pauli flavor antisymmetrization cannot enlarge these bounds. There is no coherent multiplication of an eigenvalue by $N$. For same chirality the singlet overlap cancels the prolate Jacobian denominator, leaving the exact scalar radial weight
\[
 \mu_s(\sigma)=\frac{(\sigma^2-q^2)d_*}{2q}.
\]
For the possibly attractive opposite-chirality singlet the corresponding weight is
$\mu_o=(q^2d_*-d_*^3/3)/(2q)$. In that channel the repulsive triplet cannot spoil a positive-energy lower bound.

\newpage

## 2. Frozen stability and an exponentially narrow exception

For a frozen band, $L=|D|+V$ is the quadratic form conserved by $i\dot u=SLu$. Strict form positivity excludes complex-frequency eigenvectors by conservation; because $V$ is finite rank in each channel and the finite-band diagonal operator has real spectrum, nonreal spectrum would have to consist of such eigenvalues. Positivity need not imply a gap in $|D|$, nor monotone norm in an arbitrary metric. Write $r=g p^2/(2\pi^2)$ using **physical** Fermi momentum $p$. The attractive same-chirality eigenvalue is rank one with coefficient $-8r$ times the scalar measure, so the exact sufficient stability test is $8r I_s(0)<1$, where
\[
 I_s(z)=\int_q^\lambda
 \frac{\operatorname{sgn}(\sigma-1)\mu_s(\sigma)}{2(\sigma-1)-z}\,d\sigma .
\]
For a nonreal root the exact determinant is $8r I_s(z)=1$. For opposite chirality, $4r I_o(0)<1$ suffices after dropping the repulsive triplet. These tests use the positive form and do not assert the converse at arbitrary coupling.

**Uniform weak exclusion.** For $0<q<1$, bound $d_*/q$ by $\min(1,|\sigma-1|/q)$. Direct integration bounds $2 I_s(0)\le \log(1/q)+C(\lambda)$, where
\[
 C(\lambda)=1+\tfrac12\log_+(\lambda-1)+(\lambda^2-1)/4+(\lambda-1)/2\le\lambda^2 .
\]
The constant piece of $\sigma^2$ gives the logarithm; the positive-side excess $(\sigma^2-1)/(\sigma-1)=\sigma+1$ gives the polynomial. For opposite chirality the estimate is $4r I_o(0)\le r q^2[2+2\log(1/q)+\log_+(\lambda-1)]$. Using $\sup 2q^2\log(1/q)=1/e$ and the physical bound $r\le3\zeta/(4\pi N\lambda^2)$ with $\zeta=NG\Lambda_f^2$, opposite chirality is safely stable for $\zeta/N<4\pi/[3(2+1/e)]$. In the same weak range, the frozen mode test for both chiralities in particular rules out growth whenever
\[
 q>\exp[1-\pi N/(3\zeta)]\qquad (q<1).
\]
At $\zeta=0.01,\ N=1$ the threshold is $9.02\times10^{-46}$. This is a conservative sufficient exclusion, not a claim about physical stars with this many resolvable modes or a prediction that the exact edge equals this number.

**Sharp asymptotic for the remaining sliver.** Fix $\lambda>1$, set $\kappa=4r$, and let $\kappa\to0^+$. For $q=0$ the CP119 growth scale in dimensionless frequency is
\[
 \gamma_0=\exp(C_0-1/\kappa),\qquad
 C_0=(\lambda^2-2)/4+(\lambda-2)/2+\tfrac12\log[4(\lambda-1)] .
\]
The actual zero-momentum growth is $\gamma_0[1+o(1)]$. For $q\to0$, direct integration of the exact weight gives $2I_s(0)=C_0+1-\log(2q)+o(1)$. To see the unstable side, keep $R=2q/\gamma_0$ fixed. Off the real axis, subtract the $q=0$ integral. Away from $|\sigma-1|<q$ the difference is $o(1)$, including the band ends; inside, relative to the zero-momentum weight the missing factor is $1-|\sigma-1|/q$. At $z=2iqy$, $y>0$, the leading difference of the doubled susceptibilities is
\[
 2[I_s^{q=0}(2iqy)-I_s^q(2iqy)]
  =\int_0^1(1-v)\frac{v}{v^2+y^2}\,dv+o(1).
\]
Combine this with $2I_s^{q=0}(i\gamma)=C_0-\log\gamma+o(1)$. The root condition becomes
\[
 -\log R=G(y),\quad
 G(y)=\tfrac12\log(1+y^2)-1+y\arctan(1/y),\quad G'(y)=\arctan(1/y)>0.
\]
Since $G(0)=-1$, there is precisely one positive limiting $y$ for fixed $0<R<e$. The integral expansion is locally uniform for complex $z/(2q)$ near $iy$ in the upper plane, by the same split and dominated convergence. The limiting equation has a simple zero, so Rouché's theorem preserves an actual upper-half-plane pole with $\operatorname{Im}z/(2q)\to y$. For each fixed $R>e$ the static positive-form criterion holds at small enough $\kappa$. Thus the asymptotic edge is $q_c\sim e\gamma_0/2$ in this sense; no claim at exactly $R=e$ or of sharp equality at arbitrary finite coupling. In physical momentum units this is $|\mathbf Q|_{\rm phys}\sim e\,p\,\gamma_0$.

\newpage

## 3. Dynamic all-momentum bound during normal contraction

A frozen absence of complex spectrum would not bound transient amplification. Return to the CP119 normal clock with $p=q_F/a$, $\rho_r=Np^4/(4\pi^2)$, $\rho=\rho_r(1-cp^2)$, $P=\rho_r(1/3-cp^2)$, $c=G/(3\pi)$. These obey continuity and the weak reference normal NEC. Use fixed $\lambda=\Lambda_f/p_f$ and terminal $\zeta=NG\Lambda_f^2$. Let $B$ denote the fixed finite-rank spin map from pair wavefunctions by multiplying by positive-energy isometries and integrating relative momentum. Then $V=r B^\dagger\Gamma B$, $\|\Gamma\|\le8$. Define $W=|D|+2$, $M=W+V$. For $|\mathbf x|\le1$, $W\ge2$; for $|\mathbf x|>1$ and on the unblocked support, $W\ge2|\mathbf x|$ since $\sigma\ge|\mathbf x|$. Hence
\[
 I_-^W\le1/6,\quad I_+^W\le\lambda^2/4,\quad
 I_-^W+I_+^W\le\lambda^2/4,\qquad I_\pm^W=\int_{S=\pm1}\frac{d^3x}{4\pi W}.
\]
The spin maps weighted by $W$ have norms at most $\sqrt{I_\pm^W}$. Set $u=8r(I_-^W+I_+^W)\le u_*=3\zeta/(2\pi N)$. Then $M\succeq(1-u)W$. In contrast to the purely attractive CP119 subchannel, $\dot V$ need not be negative; it is bounded in relative form by $\dot u W$ because $r$ increases and the band/spin map in comoving variables are constant. The exact identity
\[
 \frac d{ds}\langle u_{\rm pair},M u_{\rm pair}\rangle
   =\langle u_{\rm pair},\dot V u_{\rm pair}\rangle
      +2\langle u_{\rm pair},i[V,S]u_{\rm pair}\rangle
\]
then bounds log norm gain by $-\log(1-u_f)+2\sqrt{I_-^W I_+^W}\int8r\,ds/(1-u_f)$. In the first term, integrating $\dot u/(1-u)$ and converting the two endpoint norms gives $\sqrt{1-u_i^2}/(1-u_f)$, bounded by $1/(1-u_f)$.

Using the flat Friedmann clock and the longest allowed comparison clock from CP119 (positive-curvature release from rest), $\int8r\,ds$ is bounded by twice that checkpoint's strongest-channel integral. Inserting $p_f=\sqrt{\zeta/(NG)}/\lambda$ yields the uniform finite-time bound
\[
 \frac{\|u_f\|_W}{\|u_i\|_W}\le
 \exp\!\left[-\log(1-u_*)+
 \frac{6\sqrt{3/(2\pi)}\,\sqrt{1/6}\sqrt{\zeta}}
 {N(1-u_*)\sqrt{1-2\zeta/(3\pi N)}}\right].
\]
At $\zeta=.01$ the maximum permitted factor is 1.19129 for one flavor and 1.01757 for ten. This is an all-momentum bound, less sharp than CP119 at zero momentum, and covers nonnormal gain without a modal approximation. The curved comparison bounds elapsed time for the *same local planewave pairing model*: the closed normal Friedmann clock is exact, but the analysis does not solve global Dirac harmonics or their mode coupling on a closed three-sphere. No causal or stability statement about a finite star follows just from that clock.

**Numerical controls.** In the flat comparison, six parameter families over three refinements check the exact-split same-chirality equation in the prolate measure. At reference $\zeta=.01$, $\lambda=2$, one flavor and $p_i/p_f=.2$, sampled gains are 1.002476 at $q=.015$ and 1.000633 at $q=.5$. At $\zeta=.1,\lambda=4,q=1.1$ unweighted gain is 1 to $2.4\times10^{-12}$ as predicted, though the weighted gain is 1.00536. The indefinite-norm residual across runs is below $5.3\times10^{-12}$. These are checks of the finite-grid propagator, not proofs of a smaller continuum upper bound. The uniform bound is analytic.

\newpage

## 4. What fails and what remains

![A moving pair grows only inside the exponentially narrow weak-coupling band. Above the indicated edge the markers denote positive-form exclusions, not failed root searches. The momentum is normalized by the very small arrested-gas growth rate.](moving-pair-edge.png){width=89%}

An exact piecewise-polynomial prolate integral (with principal logarithms below the real integration variable's pole) and independent high-precision quadrature agree on 12 frozen form checks. Thirty-six complex-pole solves and 18 above-edge positive-form checks span three bandwidths and couplings; determinant residual below $1.7\times10^{-86}$ at solver precision. Nine calculated positive-form edges lie within 0.10% of $e$ in the plotted normalization. For $\lambda=2,\ \kappa=.045,\ R=2$, $\operatorname{Im}z/(2q)=0.2091763045$, versus the asymptotic 0.2091763050. This is a counterexample to an absolute statement that no moving pair grows, but places those exceptions on the tiny scale already set at zero momentum.

**Research decision.** Finite total momentum does not provide a rapid weak-coupling bypass in the stated model. Neither does adding identical flavors at fixed $\zeta$. The finite-time test does not forbid quasi-static dwell, a prepared condensate, species imbalance, center gradients, nonzero mass, vacuum correlations, or fundamentally different matter. It does not compute a negative null stress, defocusing, or an expanding region. Next test whether an admissible stellar core can dwell long enough for tiny weak-coupling pairing to matter, and whether the *complete* condensed stress could change both radial focusing budgets. Do not extrapolate a momentum distribution from a homogeneous box to stellar formation without a matched model.

**Prior literature.** [Pekker et al.](https://arxiv.org/abs/1005.2366) use finite-momentum poles and Pauli blocking in a nonrelativistic quench; [Fulde and Ferrell](https://doi.org/10.1103/PhysRev.135.A550) use spin imbalance to favor nonzero momentum in a different equilibrium problem. Neither justifies transferring that advantage into the balanced contact model. [Freidel, Minic and Takeuchi](https://arxiv.org/abs/hep-th/0507253) give the torsion contact starting point; the sign and normal exchange checks here follow CP065 and CP067. The phase-space calculation and gravitational clock benchmark are stated with their assumptions. Independent literature priority for the scaled edge is not claimed.
