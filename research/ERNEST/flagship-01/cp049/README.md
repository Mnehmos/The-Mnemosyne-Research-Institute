---
title: "Ernest Flagship 01 | CP049"
subtitle: "Dynamical preparation gate for Dirac defocusing"
date: "2026-12-12 UTC"
---

**Result.** The Dirac stress pattern from CP048 needs both a transfer of population and a relative phase: for those same two radial envelopes, at least 6.15% of the particle probability must move to the upper band. A freely propagating scalar pulse cannot provide that transfer at **first order** in flat-space asymptotic Yukawa scattering. A second-order channel is kinematically open, but has not been shown to generate the needed spherical coherence or overcome the scalar's own positive null stress.

### 1. How much mixing is necessary?

Let \(X_i=\int N c_i\,dp>0\), \(e_i=\int E N c_i\,dp/X_i\) for the two positive CP048 envelopes, each normalized in its own disjoint band, \(m<e_1<e_2\). Give the upper band probability \(P\) and phase \(\varphi\) relative to the lower one. Set \(t=(X_2/X_1)\sqrt{P/(1-P)}\). The normalized center density and null stress have the signs of, respectively,
\[
 e_1+e_2t^2+(e_1+e_2)t\cos\varphi,\qquad
 (4e_1-m)+(4e_2-m)t^2+[4(e_1+e_2)-2m]t\cos\varphi .
\]
Thus the exact phase criterion is
\[
 -\frac{e_1+e_2t^2}{(e_1+e_2)t}<\cos\varphi
 <-\frac{(4e_1-m)+(4e_2-m)t^2}{[4(e_1+e_2)-2m]t}.
\]
Some phase satisfies both strict signs iff \((4e_1-m)/(4e_2-m)<t<1\). At perfect opposition the upper endpoint is instead \(t=e_1/e_2\), where density reaches zero. These are fixed-envelope statements, not global transfer bounds across arbitrary radial modes.

The CP048 envelope values are \(X_1=0.2818804,\ X_2=0.6837997,\ e_1=1.1525051,\ e_2=1.7031640\) at \(m=1\). The infimum of \(P\) is 0.06151345. The CP048 witness uses \(P=0.06719349\), allowing phase error only \(0.14099\) rad (8.08 degrees) from opposition. Under exact free dispersion, the connected time window about the engineered alignment has half-width 0.253853 at the center and 0.189954 at \(r=0.1\); at these window edges a radial null projection changes sign. Earlier-entry ray budgets remain as in CP048.

For any unitary preparation with block-diagonal unperturbed Hamiltonian and the particle initially outside the upper band, \(P\) obeys \(|\dot P|\le2\sqrt{P(1-P)}\|Q V(1-Q)\|\), by differentiating the band projection \(Q\). Thus the integrated band-changing interaction must exceed \(0.250635\) in action units to cross the fixed-envelope gate. This bound follows by integrating \(d(\arcsin\sqrt P)/dt\); it does not by itself require off-shell work or prove any source will saturate it.

### 2. Free on-shell scalar cannot supply the first-order transfer

For equal-mass incoming and outgoing positive-energy fermions with four-momenta \(p,p'\), use the particle-physics signature \(+---\) in this section. The difference \(q=p'-p\) is strictly spacelike unless \(p=p'\): \(q^2=2m^2-2p\cdot p'<0\). The Fourier support of a real free Klein–Gordon pulse is \(q^2=M^2\) for scalar mass \(M\ge0\), including both frequency signs. Therefore the first-order flat scattering matrix element for distinct positive-energy momenta vanishes even for spherical superpositions. The zero-transfer point does not connect disjoint bands. Independent particle-antiparticle production is also kinematically forbidden at this order if \(M<2m\). This is an asymptotic result: transient deviations during overlap, curvature, sourced fields and bound states are not excluded.

For the radial bands in CP048, \(k\ge|p'-p|\) for a transferred spatial wavenumber (here \(p,p'\) denote magnitudes), by the triangle inequality. For a massless free scalar the gap \(k-(E_{p'}-E_p)\) is at least 0.05685697. This follows from monotonicity of \(p-E_p\), placing the minimum at \(p=0.85,\ p'=1.03\) and parallel momenta. Multiplying the interaction by a Gaussian time window of width \(T\) replaces the energy delta function with a Gaussian. After dividing out its overall duration factor, a positive radial support diagnostic is bounded by \(\exp[-T^2(0.05685697)^2/2]\). Numerically it falls from 0.1758 at \(T=4\) to \(7.75\times10^{-19}\) at \(T=120\). A deliberately off-shell frequency at the same spatial profile gives 0.00937 at \(T=120\); multiplying back the duration factor is essential for comparing the two asymptotic limits. The diagnostic integrates the positive spherical spin overlap over the bands; it is not a normalized transition probability.

### 3. An allowed second-order control

A fermion changing collinear momentum \(p\to p'>p\) can absorb a massless scalar going forward and emit one going backward. Their positive energies are \([p'-p\pm(E_{p'}-E_p)]/2\). For \(p=0.40,\ p'=1.25,\ m=1\) these are 0.68687405 and 0.16312595. The two Yukawa tree diagrams with the standard spinor normalization give a nonzero combined matrix element \(-2.109073\,g^2\), up to overall scattering convention. Covariant and Hamiltonian propagator computations agree in four controls. This establishes an open microscopic channel, not a coherent occupation from a regular spherical pulse. A canonical scalar itself obeys \(T_{kk}=(k\cdot\partial\phi)^2\ge0\); its competing stress, the phase of the generated Dirac component, and the conserved combined energy remain to be tested.

**Reproduce:** Run `OPENBLAS_NUM_THREADS=1 python verify.py` in Python 3.12 with NumPy and SciPy. Includes 3,000 seeded phase/density checks, three dispersion orders, two high-order support quadratures, and the preserved initial convergence failure. Primary context: [Bejenaru and Herr on massive Dirac–Klein–Gordon nonresonance](https://arxiv.org/abs/1409.1778) and [Anandan and Aharonov on quantum evolution distance](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.65.1697). Neither the basic on-shell restriction nor the tree process is claimed as new.
