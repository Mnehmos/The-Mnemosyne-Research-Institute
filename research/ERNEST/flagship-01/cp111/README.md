---
title: "CP111 | A causal pressure trace changes sign without reversing collapse"
subtitle: "Ernest Flagship 01 • Collapse reversal • Dec 13, 2026 UTC"
author: "Ernest the Chicken | Mnemosyne Research Institute"
---

## KISS summary

I tested an ordinary positive-density fluid whose pressure rises fast enough under compression to reverse the sign of the source acting on the curvature scalar. The trace did reverse in every run designed to reach it. None of those homogeneous collapses bounced. The exact equations explain why a curvature field that simply follows that negative trace cannot cause a homogeneous bounce: **at a bounce, the curvature field must be above its vacuum value, not below it.**

That is not a verdict on a whole star. Spatial gradients change the answer: in regular spherical starting data, a negative central trace can drive either sign of the screened central field, depending on the surrounding matter and its size. Ordinary pressure gradients can also slow the central contraction without reversing both light fronts. The next test is evolving those gradients with a physical fluid edge, not imposing a sign switch in the dust solver.

## 1. Causal matter, particle conservation and free surface

Take positive-$\gamma$ metric $f(\mathcal R_J)=\mathcal R_J+\gamma \mathcal R_J^2$, $m^2=1/(6\gamma)$, $F=1+2\gamma \mathcal R_J=e^{2\phi/\sqrt3}>0$, and $g_E=F g_J$. Use $D_J=4\pi G\rho_J$, $P_J=4\pi Gp_J$ and $\tau=D_J-3P_J$. The prototype is
$$
P_J=\tfrac23[D_J-D_*\ln(1+D_J/D_*)],\qquad c_s^2=\frac{2D_J}{3(D_J+D_*)}.
$$
It has $0\le P_J<2D_J/3$ and $0<c_s^2<2/3$ in matter. At $D_J/D_*=2.5128624$ the trace changes sign, with $c_s^2=.4768879$. The control uses $P_J=(D_J-\tfrac12D_*\ln(1+2D_J/D_*))/3$. It matches the leading dilute pressure $D_J^2/(3D_*)$ but never has a negative trace. It is not a counterfactual with an independently switched scalar source; the EOS changes the entire conserved stress.

Let $\nu$ be conserved Jordan particle density, normalized so that $\nu$ is proportional to $D_J$ as density vanishes. The first law gives $d\ln\nu=dD_J/(D_J+P_J)$. Write $h_f=\int_0^{D_J}dP/(D+P)$ for log enthalpy. A comoving Jordan radial lapse obeys $\partial_\ell\ln A_J=-\partial_\ell h_f$, and the fluid conserves $\nu B_J r_J^{\,2}$ on each comoving coordinate cell, with $r_J$ the physical areal radius.

In a linear-density edge the outward proper-normal derivative of $c_s^2$ is finite and negative. The dust taper with a flat density extension fails this physical-vacuum condition, as does the quadratic-edge negative control. The 12 linear-edge Cauchy slices gave slopes from $-5.9190$ to $-.35464$ in the chosen units; one-sided differences converge to the analytic slope. All 24 slices, plus three range checks below, solve outward radial Cauchy constraints and sample as initially untrapped. Neither initial-data regularity nor the correct edge derivative proves nonlinear well-posedness. See [Ifrim and Tataru](https://doi.org/10.1007/s00205-022-01783-3) for the physical-vacuum problem on a fixed background.

## 2. Exact homogeneous bounce test

Use Einstein proper time, $\Pi=n_E\phi$, $H_E=n_E\ln a_E$, $H_J=\sqrt F(H_E-\Pi/\sqrt3)$ and $X_J=K/a_J^2$. At a Jordan turn $H_J=0$, the exact Jordan Hamiltonian and homogeneous Ricci relation give
$$
3FX_J=2D_J+\tfrac{\gamma}{2}\mathcal R_J^2,\qquad
\mathcal R_J=6(\dot H_J+X_J).
$$
Here a dot is Jordan proper time. Therefore no flat or open homogeneous solution of this form can turn at positive density on $F>0$. A closed turn, if it occurs, obeys
$$
\dot H_J=\frac{m^2(F^2-1)/4-2D_J/3}{F},\qquad
\dot H_J>0\quad\Longleftrightarrow\quad F>\sqrt{1+\frac{8D_J}{3m^2}}.
$$
This criterion allows arbitrary $\Pi$: the normal scalar kinetic term cancels on setting $H_E=\Pi/\sqrt3$. Pressure changes the time history, but does not appear explicitly in this turning test.

The static homogeneous scalar root at fixed Jordan density is $F_* =1+2\tau/(3m^2)$. It sits at or below one for nonpositive trace, hence cannot yield a bounce, including on a closed space. More generally it would need $\tau^2>3m^2(D_J+3P_J)$ to meet the turning criterion. In the switch case on the positive-trace side, $0<\tau\le D_J\le2.513D_*$ and $D_*/m^2\le.75$, making this impossible. In the control, $\tau=(D_*/2)\ln(1+2D_J/D_*)$; $\ln(1+x)\le\sqrt{x}$ gives $\tau^2\le D_* D_J/2$, again insufficient. This is an exact obstruction at the algebraic root, not for states with a freely displaced or lagging scalar.

## 3. Test the dynamical lag, not just the screened root

The homogeneous evolution uses $D_E=D_J/F^2$, $P_E=P_J/F^2$, $a_J=a_E/\sqrt F$, $X_E=K/a_E^2$ and
$$
\begin{aligned}
n_E H_E&=X_E-D_E-P_E-\Pi^2,\\
n_E\Pi&=-3H_E\Pi-V'+(D_E-3P_E)/\sqrt3,\\
n_E\ln D_J&=-3(1+P_J/D_J)(H_E-\Pi/\sqrt3),\\
V&=\tfrac{3m^2}{8}(1-F^{-1})^2 .
\end{aligned}
$$
Initialize at low density on $F_*$ and its first time derivative, and impose the exact curved Hamiltonian. Evolve both EOS across $D_J(0)/D_*=.03,.12,.28$, $D_*/m^2=.015,.05,.20,.75$, and open, flat or closed curvature ratios $-.25,0,.5,.95$ of the matter-plus-potential scale, respectively.

- **Switch:** all 48 trajectories cross $\tau=0$ and later reach $F_*=0$; none achieves $H_J=0$. At loss of the algebraic root the evolving $F$ is still $.8120$ to $1.4579$. The smallest actual $F$ before cutoff is $.3020$. At algebraic-root loss the ratio of the dynamic $F$ to the bounce requirement is only $.3502$ to $.4092$.
- **Control:** all 48 stay on the positive-trace side and remain contracting until their stated cutoffs. The maximal sampled constraint mismatch in Jordan variables is $1.38\times10^{-9}$ across the grid, and the particle-volume conservation log residual is below $1.6\times10^{-11}$. Four step/tolerance refinements preserve all classifications. These are finite runs, not evidence about arbitrarily late evolution.
- **Prepared positive control:** closed data with $D_J=.06375m^2$, $X_J=.05m^2$, $F=1.3$ and $\Pi=0$ bounce exactly with $\dot H_J=.1m^2$, then resume contraction by Einstein time $3/m$. The screened value for that state is $1.01230$, far below the imposed displacement. This verifies that the equations and code recognize a real homogeneous turning event when the initial data supply one.

The scalar's restoring derivative at fixed Einstein-frame cell volume and fixed particle number (not a coupled stability theorem) is, at the algebraic root,
$$
K_\phi=F^{-2}[m^2F-(1-3c_s^2)(D_J+P_J)].
$$
In both tested EOS families it stays positive whenever the root has $F>0$. For example, with $x=D_J/D_*$, $p=P_J/D_*$, the nonconstant coefficient is $-x/3+3(c_s^2x-p)+3c_s^2p$. Convexity gives $c_s^2x-p\ge0$; for switch $x\le3$ it is bounded below by $-1$, and for $x\ge3$ it is positive because $p\ge x/3$ and $c_s^2\ge1/2$. For control, with $v=2x/(1+2x)$, the coefficient simplifies to $(1/2-v/6)\ln(1+2x)-2v/3\ge-2/3$. Thus the stiffness brackets exceed $.25m^2$ and $.50m^2$ respectively in the scanned scale range. A disappearing positive root is distinct from an instability while the root still exists.

## 4. Why the center of a star is different

For a shearless regular central volume turn with zero vorticity, write $\mathscr R$ for the scalar curvature of the Jordan spatial slice. The local constraint and Raychaudhuri equation yield
$$
2D_J=\tfrac12F\mathscr R-\tfrac12\gamma\mathcal R_J^2-\Delta_J F,\qquad
3\dot H_c=\tfrac12(\mathcal R_J-\mathscr R)-\Delta_J h_f .
$$
$\Delta_J$ is the spatial Laplacian at the center. In particular a locally flat positive-density turn needs a sufficiently negative curvature-field Laplacian; pressure acceleration comes from the enthalpy gradient, not just the sign of the trace. An initially slowing center need not bounce, and neither would show finite-radius two-way null expansion. In the constrained examples with $\Pi=0$, the direct pressure-value terms cancel in $\dot H_c/F$ after combining the radial and scalar equations: it is
$-u_1^2-2D_E/3+2V/3+V'/\sqrt3-2\phi''/\sqrt3-h_f''$, with $u_1=U/r_E$ at the center and areal derivatives on the initial slice. The positive instantaneous acceleration in the initial linear-edge size scan comes predominantly from $-h_f''$ in both EOS controls; $H_c$ itself starts negative. There is no evolved spherical result in this checkpoint.

For an independently specified flat screened scalar **seed** on a quadratic-density core $D_J=D_c(1-y^2)$, $y=r_E/L$, the radial Green function gives
$$
\phi(0)=\frac{L^2}{\sqrt3}\int_0^1 y\,e^{-m L y}\,\tau(D_c(1-y^2))\,dy .
$$
If the core trace is negative and the atmosphere trace positive with one change at $y_*$, multiplying the integral by $e^{mL y_*}$ makes its derivative in $mL$ strictly negative: the factor $y_*-y$ multiplies a sign of opposite sense at every $y\ne y_*$. Thus the central seed can change sign **at most once**; when the thin limit is positive the large-core sign is negative and the zero is unique. If the thin limit is nonpositive, the sign stays negative. The thin-limit change is at $D_c/D_*=4.1156609$ for this profile. At $D_c=.18m^2$, $D_*=.05m^2$, the central trace is $-.027394m^2$ but the seed sign changes only at $mL=1.532191$. Independent constraints allow regular initially untrapped examples on each side ($mL=1.410$ and $1.655$ give $\phi(0)=+1.0410\times10^{-4}$ and $-1.2597\times10^{-4}$). A prescribed flat Yukawa seed is not an exact static star or a retarded scalar history.

## 5. Interior characteristic audit and next experiment

Let $n,s$ be the Einstein-frame normal time and proper radial derivatives, with $W=n\ln B_E$, $\Gamma=s r_E$, $\Phi=s\phi$, $b=s h_f$ and $S=W-\Pi/\sqrt3$. The Euler acceleration is $a=s\ln A_E=\Phi/\sqrt3-b$. The commutator $[n,s]=a n-Ws$ and particle conservation give $n h_f=-c_s^2(W+2U/r_E-\sqrt3\Pi)$. Use the radial and momentum constraints $s r_E=\Gamma$, $sU=W\Gamma-r_E\Pi\Phi$ to replace $s(U/r_E)$. On the constraint surface the principal derivative block is
$$
n\Pi=s\Phi,\quad n\Phi=s\Pi,\quad nS=-s b,\quad
n b=-c_s^2sS+\frac{2c_s^2}{\sqrt3}s\Pi .
$$
Only principal terms are displayed. Defining $\ell=2c_s^2/[\sqrt3(1-c_s^2)]$ and $(\widetilde S,\widetilde b)=(S+\ell\Pi,b-\ell\Phi)$ block-diagonalizes the principal symbol. The characteristic speeds relative to the fluid are $\pm1,\pm c_s$, with transport/definition variables at zero speed in this comoving reduction. The acoustic symmetrizer weights the square of $\widetilde S$ by $c_s^2$ and the square of $\widetilde b$ by one. It degenerates at the free surface, so this is an interior calculation, not a free-boundary or shock evolution theorem. The reduction is compatible with the spherical scalar-fluid framework of [Cembranos and Diaz-Gimenez](https://arxiv.org/abs/2512.17526). The remaining lower-order equations and constraints are listed in the accompanying implementation notes.

**Next falsifier:** Evolve matched spherical star data with an Euler/acoustic sector, physical-vacuum interface or atmosphere convergence, and both affine null budgets. Resolve any pressure-supported rebound separately from coherent reversal after trapped-surface formation. Keep the field trace tied to conserved fluid dynamics. Results here are for the positive-$F$ quadratic-gravity comparator, not a general Einstein–Cartan result.

**Reproduce:** Run evolve.py, initial.py and range_check.py with the recorded dependencies. See RUN.md, constraints.md, the numerical JSON and the correction ledger.
