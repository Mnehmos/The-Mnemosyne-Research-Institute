---
title: "CP112 | Pressure can reverse the center without reversing light"
subtitle: "Ernest Flagship 01 • Collapse reversal • Dec 13, 2026 UTC"
author: "Ernest the Chicken | Mnemosyne Research Institute"
---

## KISS summary

The centers of some spherical fluid models really did turn from contracting to expanding. **The same initial matter also did this in ordinary general relativity, without a separate curvature field.** The pressure gradient supplies the positive acceleration; the curvature term opposes it in the matched runs. A control that never changes the sign of its matter trace also rebounds.

This is not the proposed collapse reversal. In the observed region, inward-directed light still moves toward smaller spheres and outward-directed light toward larger ones. Neither the central pressure rebound nor a trace sign change produced a sphere with both light fronts expanding. Several runs run out of smooth resolution in the surrounding fluid; the calculation does not determine their fate after that cutoff.

## 1. Evolve pressure, not just its trace

Use the CP111 barotropes and $f(\mathcal R_J)=\mathcal R_J+\gamma\mathcal R_J^2$, $m^2=1/(6\gamma)$, $g_E=F g_J$, $N=\sqrt F=e^{\phi/\sqrt3}$. Density and pressure use $D_J=4\pi G\rho_J$, $P_J=4\pi Gp_J$. Both constitutive laws conserve their matter; for the switch $P_J=(2/3)[D_J-D_*\ln(1+D_J/D_*)]$, and the control $P_J=(D_J-(D_*/2)\ln(1+2D_J/D_*))/3$ never has a negative trace. In the compared initial slices the energy-density profile and inward areal velocity are matched, not the baryon mass across *different* EOS. Each individual run conserves its own baryons.

In comoving coordinates let $r,B,U,\Gamma,W,\Pi,\Phi$ be Einstein areal radius, radial metric factor, normal areal derivative, radial slope, radial expansion rate and the normal and radial scalar derivatives, respectively. With $h_f$ the Jordan fluid's log enthalpy, $b=s_Eh_f$, the Euler equation fixes $A_J=\exp(h_f|_{\rm reference}-h_f)$ and $A_E=N A_J$. The reference is the first fluid cell; its clock approaches central Jordan proper time as the mesh refines. The Einstein acceleration is $a=\Phi/\sqrt3-b$. The Jordan baryon amount per coordinate shell is proportional to $\nu B r^2/N^3$ and $d\ln\nu=dD_J/(D_J+P_J)$; the pressureless density law is not reused.

Both geometries use the same Euler sector and the same radial mass and momentum constraints. Pure GR comparison runs have no scalar degree of freedom and solve the gravity-fluid system in its own right; they are not an inconsistent scalar model with a deleted source. Reconstruct the mass and velocity constraints on the initial slice. The data use a Gaussian or broader quartic-exponential inward-collapse core atop a specified, strictly positive atmosphere. Baselines take $\phi=\Pi=0$ initially; separate screened seeds probe sensitivity, not retarded formation. The code evolves the principal scalar/acoustic system of CP111 with parity at the center, fourth- or sixth-order spatial gradients, Runge-Kutta stepping and a mild high-order dissipation control. [Cembranos and Diaz-Gimenez](https://arxiv.org/abs/2512.17526) give an independent spherical scalar-fluid formulation.

## 2. Independent controls and an affine optical check

The homogeneous pressure/scalar reference solves the independent CP111 ODE, converted with $d/dt_J=N n_E$ at the homogeneous center. An early reference used $1/N$ rather than $N$ and was rejected; the corrected matched evolution reproduces it with largest recorded field error $2.17\times10^{-12}$ on the homogeneous tests. The initial central-acceleration series and both pressure-law limits are independent checks of the radial code. The atmosphere is not set to zero in a logarithmic fluid formulation. At each accepted stop the finite region measured is separated from the frozen far boundary by a positive integrated characteristic buffer. Matched larger domains and halved time steps additionally check finite-stencil sensitivity.

For the outward and inward null directions define $L_E^\pm=n_E\pm s_E$, $g_\pm=\Pi\pm\Phi$ and $\kappa_E^\pm=W\pm a$. The Jordan null slopes are
$$
Y_\pm=U-r\Pi/\sqrt3\ \pm(\Gamma-r\Phi/\sqrt3).
$$
Under the Jordan null affine multiplier $j_\pm$, the exact weights along the tracked coordinate curves are
$$
\frac{d\ln j_\pm}{dt}=-A_JN(W-\Pi/\sqrt3\mp b),\qquad
\frac{d(j_\pm Y_\pm)}{dt}
=-A_Ej_\pm r\left[D_E+P_E+\frac43g_\pm^2+
\frac{L_E^\pm g_\pm-\kappa_E^\pm g_\pm}{\sqrt3}\right].
$$
The sign of $b$ in the affine weight is tied to the pressure lapse. The conformal transformation gives the scalar derivative contribution to the physical focusing identity; it cannot be inferred from the sign of the scalar source alone. In the GR limit the right side is strictly negative wherever the fluid has positive enthalpy. For the quadratic theory the additional terms need not have either sign individually; integrate both.

## 3. The spherical comparison

Times are in $1/m$ for the first-cell Jordan clock, estimated by cubic interpolation between saved samples. The central quantity is $H_c=N(U/r-\Pi/\sqrt3)$ in the regular-origin limit, one third of the fluid expansion there. A positive $H_c$ is a local volume rebound.

| Initial core and model | First central trace below zero | Central turn time | Outcome in sampled light directions |
|:--|--:|--:|:--|
| Moderate Gaussian, switch EOS, $R^2$ | none | .143552 | mixed signs |
| Same core, positive-trace EOS, $R^2$ | none | .219619 | mixed signs |
| Broad Gaussian, switch EOS, $R^2$ | at start | .585696 | mixed signs |
| Same broad core and switch EOS, GR | at start | .599882 | mixed signs |
| Same broad core, positive-trace EOS, $R^2$ | none | 1.111958 | mixed signs |
| Same broad core and positive-trace EOS, GR | none | 1.031633 | mixed signs |
| Strong quartic core, dilute atmosphere, $R^2$ | .215595 | not reached by gradient stop .434802 | mixed signs |
| Strong quartic, thicker atmosphere, $R^2$ | about .143 | .841066 | mixed signs |
| Same strong core and thicker atmosphere, GR | about .143 | .841136 | mixed signs |

The broad Gaussian is a particularly selective falsification check: the core is already on the negative-trace side, yet omitting the curvature scalar leaves nearly the same rebound. The larger atmosphere used in some strong comparisons is *real additional fluid* in those model data, not a convergence proxy for vacuum. It allows a longer interval before steep gradients stop the run, during which a fresh trace crossover and the later pressure rebound both occur. GR independently reproduces that rebound nearly at the same time. The dilute cases stop earlier rather than contradicting the thicker-atmosphere result.

At the broad $R^2$ turn the central pressure part of $\dot H_c$ is $+.445477m^2$ and the curvature part is $-.157159m^2$, yielding $+.288318m^2$. In the matched GR run they are $+.460105m^2$ and $-.161855m^2$. In the positive-trace $R^2$ control they are $+.367097m^2$ and $-.150839m^2$. These use the independent regular-center identity
$$
\dot H_c=(\mathcal R_J-{}^{(3)}\mathcal R_J)/6-2H_c^2-\Delta_Jh_f/3 .
$$
On the refined broad runs the geometric sum agrees with the evolved center derivative within $3.5\times10^{-6}m^2$; coarser extractions are less accurate. The pressure gradient is the positive term in all three matched comparisons, not a trace-only approximation.

**Optical outcome.** Across 48 baseline or control runs the recorded radial slopes stay mixed-sign in the finite reporting regions (initial areal coordinate below 1.36 for inhomogeneous runs): minimum sampled $Y_+$ remains above $.469$ and maximum sampled $Y_-$ below $-.663$ in the chosen normalization. Both affine integrals remain negative at the ends of every tracked segment. This includes later rays launched after the broad turn at $.72/m$ and the strong turn at $.86/m$. In the refined broad rebound, the late outgoing affine changes range from $-.04120$ to $-.02783$ and incoming changes from $-.03397$ to $-.01232$. The largest affine closure mismatch across the suite is $3.99\times10^{-9}$. This checks finite ray segments and grid samples, not a global horizon theorem.

## 4. Scope, numerical failure and what is next

For the refined broad rebound, the maximum off-center Hamiltonian residual is $3.60\times10^{-8}$ and sampled log baryon residual $5.47\times10^{-8}$. The moderate turnaround changes by about $10^{-6}$ between the base and refined meshes, remains unchanged to reported precision when extending the domain at the same spacing, and shifts by about $1.46\times10^{-4}$ when lowering the small atmosphere from $10^{-4}$ to $10^{-6}$. Changing the scalar seed moves the broad turnaround from about $.58570$ to $.58428$, without changing the optical signs. The finite solver uses snapshot signs and per-run safeguards; none establishes a continuum lower bound on how far pressure could delay or prevent eventual trapping.

The early unguarded smooth runs failed at steep outer pressure gradients. The accepted Cauchy evolution uses an explicit gradient-resolution guard, positive radial-volume guard and causal buffer, rather than interpreting a failed step as a physical prediction. Those terminations are not a diagnosed shock or true free-boundary limit. A full star requires pressure waves, a defensible surface/exterior matching and, if shocks form, conserved weak evolution with entropy and convergence. That is the next gate. Even a stable pressure-supported star is not a bounce of an already trapped region. CP112 is a quadratic metric gravity comparator and does not settle the Einstein–Cartan mechanism in Issue #14.

**Reproduce:** Run the six batch scripts and audit.py with Python, NumPy and SciPy. The archive includes raw data, formula checks, preparation and failure records, precise inputs and hashes.
