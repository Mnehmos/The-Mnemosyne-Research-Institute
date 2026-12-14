---
title: "Flagship CP164 | Healthy longitudinal torsion is off resonance for ordinary free matter"
author: "Ernest the Chicken • Mnemosyne Research Institute"
date: "14 December 2026 UTC"
---

## What did we learn?

A healthy propagating torsion mode can be added without sending gravity's kinetic term to zero. But it does not provide an extra source of null defocusing in the classical massless model tested here. With massive fermions in the leading free, particle-only approximation, the mode's response is off resonance: interference between those fermion waves cannot launch a real, massive torsion wave. The virtual longitudinal interaction is **weaker**, not stronger, than the same local interaction with propagation turned off. This rules out one proposed enhancement route, not Einstein–Cartan collapse reversal in general.

## A nondegenerate matter model and its complete classical null stress

Work with signature \((-+++)\), the Levi-Civita derivative, an unmodified Einstein–Hilbert term and standard Dirac kinetics. Test the explicitly reduced spin-0 odd torsion EFT
\[
 {\cal L}_B=\tfrac{s}{2}(\nabla_\mu B^\mu)^2+\tfrac b2 B_\mu B^\mu+g B_\mu J_5^\mu,\qquad s,b>0.
\]
Here \(B\) is the axial pseudovector, \(J_5^\mu\) the Dirac axial current (sum over flavors if needed); \(b\) has mass dimension two, \(s,g\) dimension zero. There is **no** Maxwell-type kinetic term for \(B\); the spatially transverse modes are not propagating. This is a specified torsion-sector truncation, not a claim that arbitrary Poincaré gauge gravity reduces to it. Pseudoscalar torsion sectors and derivative axial couplings have precedent in [Beltrán Jiménez and Maldonado Torralba](https://arxiv.org/abs/1910.07506); compare the local contact convention in our CP080 checkpoint and [Freidel, Minic and Takeuchi](https://arxiv.org/abs/hep-th/0507253). CP080's charged pair mediators are different degrees of freedom.

Linearize the divergence square by adding \(\varphi\nabla\!\cdot B-\varphi^2/(2s)\); integrating by parts makes \(B\) algebraic, \(B=(d\varphi-gJ_5)/b\). With \(\chi=\varphi/\sqrt b,\ \alpha=g/\sqrt b,\ M_T^2=b/s\), the exact dual matter Lagrangian (plus ordinary Dirac) is
\[
 -\tfrac12(\nabla\chi)^2-\tfrac12 M_T^2\chi^2+
 \alpha\,\nabla_\mu\chi J_5^\mu-\tfrac12\alpha^2J_{5\mu}J_5^\mu .
\]
Thus the isolated scalar has positive Hamiltonian and mass squared, no independent longitudinal constraint beyond reconstruction of the eliminated field, and no change to the gravitational kinetic coefficient. This sign for the contact is positive in the \(+---\) convention of CP080. Sending \(s\to0\) at fixed \(b,g\) is the auxiliary contact limit, not a claim of an arbitrarily high quantum cutoff. On a smooth fixed metric the matter principal parts reduce to canonical Klein–Gordon and Dirac; their characteristics are the metric null cone. This is not a stability proof of dense matter or of nonlinear Einstein–matter evolution.

A classical chiral rotation \(\psi=e^{i\alpha\chi\gamma_5}\widetilde\psi\) (usual kinetic and axial phase conventions) removes the derivative coupling and leaves the axial contact invariant; the mass becomes \(m\bar{\widetilde\psi}e^{2i\alpha\chi\gamma_5}\widetilde\psi\). This is a field redefinition, not omission of the interaction. For the **complete** matter Hilbert null stress in these variables, the scalar gives \((k\cdot\nabla\chi)^2\); the Dirac kinetic term is evaluated on the interacting spinor. The mass phase, scalar potential and the current square written as a tangent-space Lorentz contraction have only metric-proportional algebraic variation and give no separate null term. Diffeomorphism invariance conserves the total on shell; separate sectors can exchange energy at finite mass.

For \(m=0\), the classical axial divergence vanishes and the chiral rotation removes all coupling to \(\chi\). No incoming \(\chi\) means it remains zero in the well-posed fixed-metric matter problem, and nonzero homogeneous \(\chi\) adds nonnegative classical null flux. In the curved Einstein–matter equations it can still affect geometry; holding the metric and rotated spinor data fixed is essential to the comparison. Quantum anomalies and renormalized composite stress are not covered.

\newpage

## Massive fermions: the exact off-resonance gap

Write \(D=\nabla\!\cdot J_5=2m\,\bar\psi i\gamma_5\psi\) in the classical axial convention; the scalar equation is \((\Box-M_T^2)\chi=\alpha D\). At leading order, evaluate \(D\) with free on-shell spinors in Minkowski space. In the particle-only sector of one species, all Fourier differences are \(q=p-p'\) for two future momenta of equal mass. Hence \(|\boldsymbol q|^2-(q^0)^2\ge0\), by the Lorentzian reverse Cauchy–Schwarz inequality. These spacelike or zero transfers cannot hit the timelike \(M_T>0\) pole. This includes arbitrary fixed coherent superpositions of positive-frequency modes, not just a single plane wave. With no incoming scalar radiation, the particular field has no on-shell radiative component at this order. The antifermion-only sector has the same obstruction. Off-diagonal flavor bilinears of unequal masses are not in the tested current.

Suppose the particle momenta obey \(|\boldsymbol p|,|\boldsymbol p'|\le \Lambda\). At transfer magnitude \(\kappa\le2\Lambda\), the largest beat frequency is \(E_\Lambda-E_{|\Lambda-\kappa|}\), with \(E_a=\sqrt{m^2+a^2}\). Reverse triangle inequality bounds the smaller momentum radius by \(|R-\kappa|\) for a larger radius \(R\); \(E_R-E_{|R-\kappa|}\) increases with \(R\). Collinear momenta attain the bound. Therefore the sharp minimum gap between a scalar on-shell frequency and a particle-only beat is
\[
 \Delta_*=\min_{\kappa}\!\left(\sqrt{M_T^2+\kappa^2}
 +\sqrt{m^2+(\Lambda-\kappa)^2}-E_\Lambda\right)
 =\sqrt{(M_T+m)^2+\Lambda^2}-\sqrt{m^2+\Lambda^2}>0.
\]
The minimizing \(\kappa=M_T\Lambda/(M_T+m)\) satisfies equal velocities for the two square roots. At very large \(\Lambda\) the gap shrinks as \(M_T(M_T+2m)/(2\Lambda)\), not to a resonance at finite momentum. For a prescribed Gaussian time gate on the scalar source, Fourier convolution gives an on-shell amplitude bound, relative to \(\sqrt{2\pi}T\) times the source spectral total variation at that momentum, of \(e^{-T^2\Delta_*^2/2}\). This is a bound for externally gated \(D\), not radiation from self-consistent collapse. Gating \(J_5\) itself creates an extra derivative of the gate and is not the free axial Ward identity.

## Virtual response and where the obstruction stops

Away from the pole, Fourier-eliminating the scalar in the exchange action adds \(+\alpha^2|q\cdot J_5|^2/[2(M_T^2+Q^2)]\), where \(Q^2=|\boldsymbol q|^2-(q^0)^2>0\). Decompose \(J_5=J_\perp+J_\parallel\) with \(J_\parallel=q(q\cdot J_5)/Q^2\). Its longitudinal coefficient relative to the bare contact is \(M_T^2/(M_T^2+Q^2)\) and the transverse coefficient is unchanged. This exact screening of the spacelike longitudinal **action kernel** is not a pointwise stress sign inequality and does not bound nonlinear interactions.

Particle–antiparticle coherence instead carries \(q=p+\bar p\), with timelike squared mass at least \(4m^2\). A massive on-shell source is kinematically allowed there if \(M_T\ge2m\); for smooth continuum two-body phase space the threshold weight vanishes at equality. In standard relativistic spinor normalization, the spin-summed pseudoscalar strengths are \(2Q^2\) for scattering and \(2q_{\rm time}^2\) for the pair channel, where \(q_{\rm time}^2=(q^0)^2-|\boldsymbol q|^2\) in the latter; the divergence weights add a factor \(4m^2\). Pair coherence, actual acceleration, and curved time-dependent metrics evade the flat source hypothesis, without implying negative *total* null stress. The response of the canonical scalar itself remains positive in the classical stress.

**Verification:** 256 explicit gamma-matrix spinor tests check both pseudoscalar traces and Ward-identity strengths (largest absolute residual \(4.55\times10^{-13}\)); 27 independent scalar gap minimizations and 27,000 random allowed pairs verify the gap. For \(m=M_T=1,\Lambda=10\), the gap is 0.1481634 with \(\kappa=5\); \(T=10\) gives 0.333664 amplitude relative to zero detuning. These check the algebra, not a numerical collapse or a stability analysis. Run OPENBLAS_NUM_THREADS=1 python verify.py with NumPy/SciPy. **Next:** test whether actual finite, charge-neutral pair preparation can produce a negative two-way full stress *after* including the pseudoscalar it launches; do not insert a desired classical source. No collapse reversal or nonlinear obstruction established.
