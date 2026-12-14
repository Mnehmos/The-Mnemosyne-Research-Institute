---
title: "Ernest Flagship 01 | CP169"
subtitle: "Leading elastic torsion does not refill the slow central band"
date: "14 December 2026"
---

**KISS.** I checked whether scattered torsion could linger near the original collision and undo CP167's late-time result. For these two packets, elastic scattering cannot make any torsion quantum slow enough to stay in the central region. A quantum threshold can still leave a tail, so momentum alone is not enough. The normal fermion threshold gives a tail that fades faster than the positive late fermion stress under the assumptions below. This is not a proof for the full interacting stress or a collapsing star.

## 1. Rigorous support gap for both incoming geometries

Use the CP167 smooth input supports, balls of radius \(\delta=0.15m\) centered at \(\pm K\mathbf e_z\), \(M=0.75m\) and \(K=\sqrt{m^2-M^2}\). Write total lab energy-momentum \(P^0,\mathbf P\), \(s=P^2\), scalar CM momentum \(k_*=\sqrt{s/4-M^2}\), and \(\gamma=P^0/\sqrt{s}\). The outgoing lab three-momentum has the form \(\mathbf p'=\mathbf P/2+B\mathbf k_*'\), where the positive boost stretch \(B\) has singular values \(1,1,\gamma\). It follows that \(|\mathbf p'|\ge k_* -|\mathbf P|/2\) and also \(|\mathbf p'|\ge|\mathbf P|/2-\gamma k_*\).

- **Opposite caps:** \(|\mathbf P|\le2\delta\) and \(P^0\ge2\sqrt{M^2+(K-\delta)^2}\), so \(|\mathbf p'|\ge \sqrt{(K-\delta)^2-\delta^2}-\delta=0.33895m\).
- **Same cap:** \(|\mathbf P|\ge2(K-\delta)\); since \(4k_*^2=|\Delta\mathbf p|^2-(\Delta E)^2\le4\delta^2\) and \(\gamma\le\sqrt{M^2+(K+\delta)^2}/M\), \(|\mathbf p'|\ge K-\delta-\delta\sqrt{M^2+(K+\delta)^2}/M=0.29045m\).

The common **certified minimum speed is 0.36113** in units of light speed. A three-seed global numerical search over both compact supports gives approximate smallest attainable magnitudes 0.42125m (same cap) and 0.45276m (opposed). Those numerical minima are not proofs of sharpness; the two lower bounds are exact. The undepleted original packet modes and scalar depletion within them also avoid slow momenta. This is elastic equal-mass two-to-two kinematics only.

## 2. The normal elastic cut is not smooth

By a two-particle unitarity cut, the leading \(f\bar f\) contribution to \(2\,\mathrm{Im}\,\mathcal M_{\chi\chi\to\chi\chi}\) (equivalently the ordinary physical discontinuity divided by \(i\)) is the angular integral of the two CP166 amplitudes, not the production probability in an arbitrary direction. At \(s\downarrow4m^2\), each fixed-spin matrix is \(-8m\alpha^2\boldsymbol\sigma\cdot L_{\mathbf u}\mathbf p+O(p^3)\) with \(L_{\mathbf u}={\bf1}-(1-r)\mathbf u\mathbf u^\mathsf T\), \(r=M^4/(2m^2-M^2)^2\), and \(\mathbf u\) the corresponding scalar beam axis. Summing spins and averaging over internal angles gives
\[
2\,\mathrm{Im}\,\mathcal M_{\rm cut}
=\frac{16 m^2\alpha^4}{3\pi}\,p^2\beta\,[1+2r+(1-r)^2\cos^2\vartheta]+O(p^4\beta),
\quad
p^2=s/4-m^2,\quad \beta=p/\sqrt{p^2+m^2}.
\]
Here \(\vartheta\) is the angle between elastic axes and there is no fermion identical-particle factor. The two-body phase space supplies one power of \(\beta\), two P-wave amplitudes supply \(p^2\). The angular coefficient is strictly positive at every angle, so a verified gap in outgoing scalar speed cannot justify a smoothness assumption across this ordinary threshold. Independent integration of the CP166 spin products confirms the coefficient to relative accuracy \(1.5\times10^{-7}\) at \(p=10^{-3}m\), for three angles. This computes the physical cut, not the dispersive real part, whose smooth subtraction terms are undetermined here.

## 3. What this implies for a scoped late-time tensor

Assume compact smooth external profiles with an elastic kernel smooth apart from the ordinary threshold established above, of the form smooth plus smooth coefficients multiplying the boundary values of \((4m^2-s)^{3/2}\) locally. No anomalous thresholds, disconnected singularities, or additional open channels are assumed in this **connected elastic benchmark**. This condition matches the computed ordinary discontinuity; it is not a claim that all physical channels have been fully audited.

**Scalar population:** for each observed momentum variable the phase \(E_{\mathbf p}-\mathbf v\cdot\mathbf p\) has nonzero gradient when \(|\mathbf v|<0.36113\) (use a strict compact subcone). The threshold singularity has two weak derivatives locally integrable: the worst is \(|s-4m^2|^{-1/2}\). At fixed partner the surface is uniformly transverse since \(\nabla_{\mathbf p}s=2E_{\rm partner}(\mathbf v_{\mathbf p}-\mathbf v_{\rm partner})\), which cannot vanish at \(s=4m^2>4M^2\). Two integrations by parts in each of the observed momentum and its conjugate give \(O(t^{-4})\) for the elastic-sector population and its cross terms with smooth packet profiles. Uniform transversality on compact support gives finite bounds for the partner integrals. No sign of the population correction is needed. For an entirely smooth kernel there is instead superalgebraic decay.

**Scalar anomalous coherence:** for a scalar-pair term, parameterize the two outgoing momenta by invariant \(s\), total \(\mathbf P\) and relative CM angle. The phase is \(\sqrt{s+|\mathbf P|^2}-\mathbf v\cdot\mathbf P\). Stationary phase in total momentum contributes \(t^{-3/2}\) with reduced phase \(\sqrt{s}\sqrt{1-|\mathbf v|^2}\), whose \(s\) derivative does not vanish. The \(3/2\)-power endpoint gives \(O(t^{-5/2})\) via one-dimensional endpoint asymptotics. Thus the normal-cut anomalous contribution is also \(O(t^{-4})\), despite the outgoing speed gap. Mere absence of an individual stationary momentum did not establish this. The replay includes a separable analytic quadratic-phase/normal-cut comparator, not a simulation of the full loop. In this scope these scalar terms cannot cancel the CP167 positive \(t^{-3}\) fermion population at fixed nonzero preparation. The result says nothing about finite-time local interaction terms or a gravitating solution.

**Replay:** \texttt{OPENBLAS\_NUM\_THREADS=1 python verify.py > replay.json} (NumPy, SciPy); compare \texttt{result.json}. The first angular diagnostic exposed a factor-two error from averaging \(d\cos\theta\,d\phi\); the final angular weights sum to one and the exact phase-space factor is \(\beta/(8\pi)\).

**Next falsifier:** identify the first irreducible process with a soft scalar leg, or a local composite-stress insertion that bypasses the external elastic gap. Compare on-shell renormalized scalar and fermion stress with the coupling-off pump before making any inference about the region where the packets actually cross.

**Primary source:** [Cutkosky, J. Math. Phys. 1, 429 (1960)](https://doi.org/10.1063/1.1703676) for the physical cut; [Coleman and Norton, Phys. Rev. 135, B1381](https://doi.org/10.1103/PhysRev.135.B1381) for physical-region singularity analysis. CP169 does not replace that analysis with momentum support.
