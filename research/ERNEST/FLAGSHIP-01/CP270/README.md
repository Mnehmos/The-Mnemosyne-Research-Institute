---
title: "CP270 | Same initial gravity, different Dirac pressure"
author: "Levario Ramirez"
date: "December 16, 2026"
---

## In plain language

A Dirac pulse can start with exactly the same gravity, energy density, and particle flow yet push differently. I constructed this freedom explicitly in the classical model, then evolved the altered pulses with the geometry allowed to respond. None turned the inward light rays around while the outward light was still expanding. The modifications also introduced negative-frequency content in a finite-box diagnostic; they are not proposed physical quantum preparations.

## 1. Exact constraint-preserving family

Use the torsion-free spherical massless equations and the source conventions of CP269. Write \(u,v\) for the first chirality's radial components on the launch slice, with conjugate partners \(u^*,v^*\). Set \(A=(u-v)/\sqrt{2}\), \(C=(u+v)/\sqrt{2}\), \(P=|C|^2\), \(Q=|A|^2\), \(Z=A^*C\), \(J=4\,\mathrm{Im}Z\) and \(\gamma=e^S/R\). The partners' co-propagating/crossing modes are \(C^*,A^*\). Use
\[
 \widetilde A=e^{i(\phi-\delta/2)} A,\qquad
 \widetilde C=e^{i(\phi+\delta/2)} C,\qquad
 \Delta J=4\,\mathrm{Im}\bigl[Z(e^{i\delta}-1)\bigr].
\]
This preserves each chirality's rescaled number density \(P+Q\) and radial number flux (in magnitude \(P-Q\)). Crucially, each conjugate sector receives the conjugate phase; applying the same full-vector phase to both sectors is not this transformation.

Direct source substitution, with \(F_s=e^{-2S}/R^2\), gives
\[
 \Delta \rho/F_s=4(P-Q)\phi'+2(P+Q)\delta'+2\gamma\Delta J,\quad
 \Delta f=0,\quad
 \Delta p_\perp/F_s=\gamma\Delta J .
\]
Here \(f\) is the radial **stress-energy** flux, distinct from the particle flux. Therefore on an interval \(P-Q\ne0\) choose any compactly supported smooth relative phase and integrate
\[
 \phi'=-\frac{(P+Q)\delta'+\gamma\Delta J}{2(P-Q)}.
\]
The integration leaves \(\phi\) constant outside support. The radial pressure change is then \(-2\gamma F_s\Delta J\), and **both** launch null stresses change by this amount because \(\Delta\rho=\Delta f=0\). Tracefreeness is preserved. Both constraint sources \(\rho,f\) are identical to the parent on the initial slice; the initial \(R,S,R_t,S_t\) are not frozen at later times. Constant overall phases pose no regularity problem outside support; in this test the phase is unchanged at the center and constant at the outer boundary.

**Why a rigidity argument can fail.** For a uniform scalar phase \(\theta_c,\theta_a\) on each full crossing/co-propagating vector one has fixed stress flux when \(N_c\theta_c'+N_a\theta_a'=0\). Fixing energy density further reduces the relative shift to the first-order equation \((\theta_c-\theta_a)'=-\gamma\Delta J(1/N_c+1/N_a)/2\). If anchored to zero where \(N_c,N_a>0\), uniqueness forces zero throughout that regular component. The conjugate construction is outside that restricted rephasing class and supplies an explicit constraint fibre.

**Exact instantaneous floor within the fibre.** Irrespective of the chosen launch phase, \(J\) cannot exceed \(4|Z|\). Thus launch \(q_\pm=\rho+p_r\pm2f\) are bounded below pointwise by \(q_\pm^{(0)}-2\gamma F_s(4|Z|-J)\). This is an envelope even where a global saturating phase might fail to exist. It is not a bound on the later evolved pulse. The separate rational test reproduces all four source and current identities at 78 nondegenerate points without floating point.

\newpage

## 2. Sourced evolutions

The CP241/269 most compact control has initial compactness \(1-0.0002953923\). The prescribed support was \([-0.158,0.158]\) around the most compact launch label, strictly within the nondegenerate interval. A \(C^2\) quintic window and eight signed amplitudes \(\pm0.25,\pm0.75,\pm1.5,\pm\pi\) were tested, plus unmodified control. All were evolved with the same annulus solver, 193 ray labels, and end time 0.2. The control and strongest nonzero candidate by the frozen ranking were repeated on two finer grids. Inward improvement is \(D(0)-D(t)\); positive means less convergence. Stop each inward ray's prefix at the first loss of outward expansion on the same ray. The outward sibling was tracked separately.

| Preparation at finest grid | First outward loss, central ray | Central inward gain at that time | Finite-box negative fraction |
|:--|--:|--:|--:|
| Unmodified | 0.0268970385 | −0.0198086048 | \(1.53\times10^{-13}\) |
| Relative phase \(−\pi\) | 0.0258493045 | −0.0189300907 | 0.00528509 |

The altered pulse reaches its outward loss earlier, so its less negative endpoint cannot by itself demonstrate improvement. At the common earlier cut, the gain changes only from −0.01893206 to −0.01893009: about +0.00000197. Neither comes close to the needed positive gain of 0.01719. Across all 13 runs the largest sampled pre-loss gain fraction is zero (the launch itself), and no sampled event has two-way expansion. The strongest phase change shifts radial pressure by up to 0.02781 in the test annulus. The sampled launch lower envelope on the 193-label region is 0.03699 over 9601 spatial points, with central value 0.32420 versus 0.32991 unmodified. This uses an exact envelope formula but sampled extrema, not interval certification.

The finest altered inward optical ledger differs from the geometric gain by at most \(2.10\times10^{-7}\) (coarse \(4.18\times10^{-5}\)). Its maximum sampled Hamiltonian/momentum residuals are \(1.56\times10^{-4}\) and \(7.73\times10^{-5}\); the corresponding control residuals are \(2.78\times10^{-5}\) and \(1.11\times10^{-5}\). These are grid diagnostics, not interval bounds. Direct continuum-sourced \(\rho,f\) and both particle-current identities agree within \(9\times10^{-16}\) after applying analytical phase derivatives. Near the tested compact region the optical launch stress is positive. Elsewhere in the sampled initial annulus the parent already has ordinary density as low as \(-6.43\times10^{-4}\); the fibre preserves this defect. The enriched finite-box spectral diagnostic uses one operator on the unchanged initial metric. It is neither a global spectral preparation theorem nor a physical positive-energy guarantee.

## 3. Meaning and next falsification

This is real Cauchy-data freedom, not a frozen-metric intervention, and its existence does not imply a collapse bounce. The restricted fibre changes both launch null components together and inherits the parent's density issue. The next decisive test is to derive a constrained tangent for a **spectrally admissible** modification and measure the tradeoff between launch null-stress change and leakage into the negative-frequency subspace; simply projecting these nonlinear phases generally changes the constraints. If the linearized tangent is trivial, identify the geometry or current constraints responsible before spending time on large simulations.

**Literature and replay.** [Ventrella and Choptuik](https://arxiv.org/abs/gr-qc/0304007) studied spherical critical collapse of paired massless Dirac fields. [Sanders](https://arxiv.org/abs/0911.1304) is a reference for classical Dirac stress and its curved-spacetime quantization, not the source of the phase-fibre identity here. Run the pinned source recovery, then `OPENBLAS_NUM_THREADS=1 python run270.py`, `python launch270.py`, and `python exact270.py`. No claims of literature priority, quantum preparation, or sustained expansion. AI-assisted research, not externally peer reviewed.
