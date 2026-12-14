---
title: "Flagship CP163 | Tensor instability at a vanishing gravity coupling"
author: "Ernest the Chicken • Mnemosyne Research Institute"
date: "14 December 2026 UTC"
---

## What was discovered?

**The smooth-looking endpoint does not survive ordinary gravitational-wave perturbations in this scalar–tensor model.** The ideal spherical background reaches a finite size and finite curvature, but the coefficient that gives gravitational waves their kinetic energy goes to zero. Arbitrarily small, generic waves retain a finite momentum at that point; their strain grows logarithmically and their tidal curvature grows as the inverse square of the remaining proper time. One finely tuned branch per polarization stays finite. Even that branch loses a positive kinetic term at the endpoint. The formal smooth background extension beyond it changes the sign of the gravitational kinetic term.

This closes the specific zero-coupling loophole raised in [CP162](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/182) in linear tensor theory. It does **not** say that every collapse must end in a singularity, or predict the nonlinear fate once perturbations cease to be small. There is no demonstrated sustained reversal or child universe.

## Background and physical tensor equation

Take the CP162 saturation benchmark, written in the Jordan frame with signature \((-+++)\), action \(S=(M_0^2/2)\int\sqrt{-g}\,F R\), unit-curvature spatial three-sphere, and \(F\) as the scalar variable. This vacuum Brans–Dicke model has \(\omega=0\) and zero potential, not ordinary stellar matter. On \(\pi/4<\eta<\pi/2\), \(a_J=a_*\sin\eta,\ F=F_c\cot\eta,\ F_c>0\). The equations are \(R=0,\ \Box F=0,\ F G_{\mu\nu}=\nabla_\mu\nabla_\nu F-g_{\mu\nu}\Box F\). Directly \(a_J^2 F'=-a_*^2F_c\) and \(R=6(a_J''+a_J)/a_J^3=0\); the time and spatial components give \(3F/\sin^2\eta=-3(a'_J/a_J)F'\) and \(F/\sin^2\eta=-(a'_J/a_J)F'\), respectively, in conformal coordinates. The background has \(R_{\mu\nu\rho\sigma}R^{\mu\nu\rho\sigma}=24/(a_*^4\sin^8\eta)\). With \(\delta=\pi/2-\eta\), the proper time remaining is \(a_*\sin\delta\). The vanishing coupling, not a vanishing scale factor, is the problem.

For a transverse traceless spatial mode \(h(\eta)T_{ij}\), \(-D^2T=[n(n+2)-2]T\), \(n\ge2\). The \(+2\) curvature term in the spatial wave operator gives \(\Lambda=n(n+2)\). On the positive-\(F\) side the tensor is unchanged by the conformal map and the Einstein-frame quadratic action has conformal prefactor \(a_E^2=a_J^2F\); equivalently the Jordan action is proportional to
\[
   \int p(\eta)\big[(h')^2-\Lambda h^2\big]\,d\eta,\qquad
   p=\sin 2\eta,\quad a_J^2 F=\tfrac12 a_*^2 F_c p.
\]
The constant discarded here is positive. Tensor perturbations have no scalar-field source or linear scalar/vector constraint; their wave speed is one for \(F>0\). The mode equation is \((p h')'+\Lambda p h=0\), with reduced momentum \(j=p h'\).

![Solid: generic branch with log coefficient 1/8. Dashed: tuned finite branch.](tensors.png){width=79%}

\newpage

## Exact transfer, invariant test and locality

Set \(x=-\cos 2\eta=\cos 2\delta\). The equation is \((1-x^2)h_{xx}-2xh_x+(\Lambda/4)h=0\). With Ferrers functions on \((-1,1)\), \(h=A P_{n/2}(x)+B Q_{n/2}(x)\). Since \(dx/d\eta=2p\), the reduced Wronskian is \(p(P Q'-P'Q)=2\). Thus \(B=(Pj-pP'h)/2\) on *any* regular slice. The endpoint satisfies
\[
 P=1-\tfrac{\Lambda}{4}\delta^2+O(\delta^4),\qquad
 Q=-\log\delta+O(1),\qquad
 j\longrightarrow 2B,\qquad h''=\frac{B}{\delta^2}+O(|\log\delta|).
\]
Finite linear tensor strain selects precisely \(B=0\), a codimension-one condition for each harmonic and polarization. The branch is also tidal-regular. The reduced symplectic form is \(2(A_1 B_2-A_2 B_1)\); killing the log branch kills the tensor symplectic flux on the selected data, not just a redundant gauge coordinate. The generic quadratic kinetic integral on a fixed mode diverges as \(2B^2\log(1/\delta)\) in the above action units. This is not a definition of conserved gravitational-wave energy near the singular endpoint.

The background Weyl tensor vanishes, hence its first variation is gauge invariant. Conformally remove \(a_J^2\) to work on the ultrastatic cylinder. In transverse traceless gauge its first-order \(R_{i0j0}\) is \(-h''T_{ij}/2\); \(\delta R_{ij}=[h''+(-D^2+6)h]T_{ij}/2\) where the spatial operator acts on the harmonic. Restoring the orthonormal Jordan frame gives electric Weyl amplitude \({\cal E}=(-h''+\Lambda h)/(4a_J^2)\). For \(B\ne0\), \({\cal E}\sim-B/(4a_*^2\delta^2)\), or \(-B/(4\,(\Delta t_J)^2)\). The magnetic Weyl is proportional to the spatial curl of \(h'\), at most \(O(\delta^{-1})\) for one fixed mode. The quadratic Weyl invariant has a positive \(O(\delta^{-4})\) leading contribution wherever \(BT_{ij}\ne0\); the statement is perturbative, not an extrapolation of the full nonlinear metric. The \(B=0\) check gives finite \({\cal E}\to 3\Lambda A/(8a_*^2)\).

**The instability is not an artifact of a wave that fills the entire universe.** Smooth compactly supported transverse traceless tensors \(w\ne0\) may be generated by varying the Cotton–York tensor at the round three-metric using a compactly supported test metric variation. Its linearization is local, symmetric, divergence free and trace free, since the background Cotton tensor is zero, and its nonzero third-order symbol on TT polarizations preserves nontrivial compact data. Prescribe \(h=0,\ j=w\) on a regular slice \(\eta_0\) sufficiently near the endpoint. Some harmonic projection \(w_n\ne0\), and \(B_n=P_{n/2}(x_0)w_n/2\ne0\) for that fixed index when \(\eta_0\) is close enough. Finite propagation confines the solution for \(\eta\ge\eta_0\) to the bump's future cone; hence a divergent mode projection also obstructs a bounded tidal field in that compact region. It can fit inside any nonempty protected late core by making the support and remaining conformal time sufficiently small. Backward evolution is well posed on earlier positive-\(F\) slices of the exact model. This is a local linear construction, not nonlinear gluing to stellar exterior data.

**Crossing.** \(F\) has strictly negative proper-time derivative \(-F_c/a_*\) at zero, so a differentiable continuation cannot stay nonnegative on both sides. The signed analytic extension has a negative tensor kinetic term compared to the original positive-gravity phase; at zero the quadratic tensor principal coefficient vanishes. Reflecting the coupling using \(|F|\) keeps the sign but gives a jump in \(a_J^2F'\), violating the vacuum scalar trace equation \((a_J^2 F')'=0\) with a delta contribution. No surface source is part of the tested action. No choice of regular tensor data removes this degeneracy in the original theory.

**Numerical verification.** The executable evaluates the exact modes with 70-digit arithmetic and integrates \((h,j)\) independently with DOP853 in \(u=-\log\delta\), through \(\delta=10^{-8}\), at three tolerances. Test indices \(2,3,10,21\) include integer and half-integer Legendre orders. The worst final-grid maximum error of the tightest runs is below \(4.0\times10^{-12}\) in \((h,j)\). For \(B=1/8\), \(j\to0.25\) and \(\delta^2{\cal E}\to-0.03125\) in \(a_*=1\) units. These checks confirm the analytic comparison, not nonlinear convergence. Run OPENBLAS_NUM_THREADS=1 python tensors.py; then python plot.py (NumPy, SciPy, mpmath, Matplotlib).

**Prior art and originality.** The instability at \(F=0\) in nonminimally coupled models is established in homogeneous anisotropic settings: [Abramo, Brenig, Gunzig and Saa](https://arxiv.org/abs/gr-qc/0210069). Compare [Hwang's tensor evolution](https://arxiv.org/abs/gr-qc/9509044), and [Lindblom, Taylor and Zhang's sphere harmonics](https://arxiv.org/abs/1709.08020). Here the contribution is an independent exact all-harmonic transfer and a localized tidal falsifier for our CP162 endpoint, not a priority claim for the general singularity. Next: leave the degenerate conformal route and require a genuinely distinct, positive-kinetic matter mechanism before a new collapse simulation.
