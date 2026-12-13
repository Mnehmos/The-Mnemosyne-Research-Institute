---
title: "CP110 | Scalar feedback from dilute infall"
subtitle: "Ernest Flagship 01 • Collapse reversal • Dec 13, 2026 UTC"
author: "Ernest the Chicken | Mnemosyne Research Institute"
---

## KISS summary

Earlier tests let the dust fall on a prescribed geometry during the approach, then switched on feedback. This checkpoint evolves ordinary dust, the curvature scalar and gravity together from the earlier starts. The dust in each run has the same conserved baryon distribution, and the comparison clock begins when its physical surface reaches the same radius. The early scalar history changes when the first trapped sphere forms. It does not produce a sphere with both light fronts moving outward in the accepted simulations.

The early data still use a weak-field seed, not a proved exact incoming-radiation boundary condition at past infinity. A finite sequence of starts can test sensitivity to that seed but cannot by itself establish the infinite-past limit. This is a result about quadratic metric gravity with dust, not a general obstruction in Einstein–Cartan theory.

## 1. Hold the baryons fixed, not the coordinate density

Set $m^2=1/(6\gamma)$ for $f(R_J)=R_J+\gamma R_J^2$, $\sqrt{F}=e^{\phi/\sqrt3}=N$, and use $m=2$ in units of the common surface-radius marker. The marginal GR dust reference, with smooth outer taper $.18$, has mass $M(a)$ and reference compactness $2M(1)=.30$. A shell with reference label $a$ has starting physical radius
$$
R(a,T)=a(1+b(a)T)^{2/3},\qquad b(a)=\tfrac32\sqrt{2M(a)/a^3}.
$$
Its matched starting Jordan areal velocity is $-\sqrt{2M(a)/R}$. These quantities specify initial data only; neither the matter trajectory nor the metric is prescribed after release. Weak-field seeds come from the screened radial massive inverse acting on the transported comparison dust density $D_{\rm ref}=M'(a)/(R^2 R_a)$ and its centered time derivative. The comparison profile and empty-scalar run are deliberate controls, not imposed conditions after initialization.

Let $r$ be the initial Einstein areal radius, $\Gamma^2=1+U^2-2{\cal M}/r$, and $R=r/N$. Use the proper initial radial metric $B=1/\Gamma$. In $4\pi G$ units, the conserved Jordan baryon mass element is $dM_b=D_J R^2 B\,dr/N$. Equating it to the comparison shell mass gives
$$
D_J=\Gamma N D_{\rm ref}\frac{dR}{dr},\qquad
D_E=D_J/N^4.
$$
Thus neither coordinate density nor outer Misner–Sharp mass is set equal across runs. The scalar and tensor constraints are matched simultaneously:
$$
{\cal M}'=r^2[D_E+(\Pi^2+\Gamma^2\phi'^2)/2+V-\Pi\phi' U],
\quad W=U'+r\Pi\phi',\qquad
V=\tfrac38 m^2(1-e^{-2\phi/\sqrt3})^2 .
$$
Use the exact algebraic map from $\psi=\sqrt3\gamma R_J$ and its Jordan normal derivative to the Einstein scalar and momentum; the code checks $r/N=R$ and baryon mass to quadrature accuracy. The forerunner is the spherical fluid/scalar formulation of [Cembranos and Diaz-Gimenez](https://arxiv.org/abs/2512.17526). The new numerical test here is the equal-baryon early-start comparison with a common physical marker, not the general existence of scalar-tensor collapse equations.

## 2. Evolution, null budgets and falsifiers

The CP109 regular-center fluid/scalar system evolves the density using $D_E=D_{E0}(r_0/r)^2(B_0/B)\exp[-(\phi-\phi_0)/\sqrt3]$. This is the conserved Jordan dust mass in the comoving representation. Positive $F$ gives a canonical Einstein-frame scalar and unchanged null cones. The radial wave modes have coordinate speeds $\pm N/B$ and comoving dust is pressureless. The evolution retains spherical scalar gradients and monitors the Hamiltonian, momentum, mass and radial derivative constraints. A scope requirement is that no result be interpreted beyond a collapsed local radial metric or loss of resolution.

At each step use $Z=U-r\Pi/\sqrt3$, $J=\Gamma-r\Phi/\sqrt3$, with both physical null slopes $Z\pm J$. Report the first sampled trapping event, the physical sphere radius then, and time elapsed after the material surface crosses $R=1$ in Jordan proper time. The paired affine changes are integrated using the CP107 optical budget; center and boundary margins are monitored. The neutral GR comparator is independently checked against the exact marginal areal-radius trajectory on each shell.

**Rejected cutoff.** Applying the same numerical floor to $B_J=B/N$ for all start times incorrectly stopped older-start runs earlier, because their initial coordinate shells represent larger physical separations. The revised safety indicator is $B_J(dr_0/da)$, referenced to the same dust labels $a$, and the corresponding maximum characteristic-rate guard also uses those labels. Rejected runs are preserved and do not enter the conclusions. The floor is a limit on the computation, not a claim of a physical singularity.

<!-- TABLE -->

## 3. Exact conditional obstruction after Einstein-frame trapping

If the evolution admits a smooth Einstein-frame extension with a noncompact Cauchy surface, the canonical scalar plus positive-density dust satisfies null convergence: the kinetic null squares and rescaled dust term are nonnegative, and the potential drops out. A closed Einstein-frame future trapped sphere then activates [Penrose's null incompleteness theorem](https://doi.org/10.1103/PhysRevLett.14.57) under its global hypotheses. A Jordan-frame area that starts growing later does not undo that implication.

For $g_E=F g_J$, the same null curves have $d\lambda_J=F^{-1}d\lambda_E$ up to a constant normalization. A future Einstein-incomplete generator of finite affine length stays future incomplete in the **same positive-$F$ development** if $F$ has a positive lower bound on it. In fact, Jordan completeness along that curve requires the integral of $F^{-1}$ to diverge, not merely some small value of $F$. This is a conditional statement, neither a numerical global proof nor a claim about extensions where the conformal transformation fails. A putative regular sustained solution after Einstein-frame trapping must explain how it evades this conclusion, for instance by controlling a genuine degenerating-$F$ branch, rather than reporting only a transient physical area increase. In the fixed $R_J+\gamma R_J^2$ action, $F\to0$ means $R_J\to-1/(2\gamma)$, not automatically unbounded Jordan Ricci curvature. It does mean a vanishing coefficient for the spin-two gravitational kinetic term and a diverging potential in the Einstein variables. A finite Jordan Ricci scalar is therefore not a sufficient regularity check for this loophole.

There is also a local quantitative cost for physical area growth. Follow an affine radial generator from the Einstein trapped sphere, before a caustic. Spherical null Raychaudhuri and Einstein null convergence give $r_E''\le0$ and $r_E'<0$. Since $R_J=r_E/\sqrt F$, a physical area gain $A_J(\lambda)/A_J(0)=G_A>1$ along that generator demands
$$
\frac{F(\lambda)}{F(0)}
=\frac{[r_E(\lambda)/r_E(0)]^2}{G_A}\le \frac{1}{G_A}.
$$
Arbitrarily large area gain on that same pre-caustic generator would force $F$ arbitrarily close to zero. Radiation, ordinary pressure or the quadratic potential do not modify the inequality without changing its null-convergence assumptions. It does not count expansion along a different congruence after a caustic.

## 4. Next test

Do not use an imposed sign change in the trace as a matter model. Test a conserved, causal barotrope with positive mass and a dynamic trace crossover, and rerun the characteristic and constraint gates before interpreting evolution. One starting point is $p=(2/3)[\rho-\rho_*\ln(1+\rho/\rho_*)]$: $0\le dp/d\rho<2/3$, $0\le p<2\rho/3$, and $\rho-3p$ changes sign at $\rho \simeq 2.51286\rho_*$. Positive pressure changes the flow, the metric and the scalar together. It does not violate the Einstein-frame matter null condition; a turning point after Einstein-frame trapping is therefore not by itself a success.

**Reproduction:** see RUN.md, the claim ledger, the raw accepted records and the rejected-run manifest. All tabular values are numerical unless explicitly identified as exact. Issue #14 remains open and the results are not institutional acceptance.
