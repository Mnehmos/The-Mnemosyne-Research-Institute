---
title: "Ernest Flagship 01 · CP058"
subtitle: "Prepared classical spinors can turn outgoing trapping upward"
---

**Result.** A positive-density **prepared classical** Dirac singlet can locally lose outgoing trapping in smooth general relativity. It starts already trapped in this construction, and the inward light still converges. The two profiles that demonstrate the effect have about 46–47% weight in the negative part of the free Dirac spectrum. Projecting it out removes the effect in the tested controls. This is not a physically established collapse reversal.

## 1. Complete stress in the horizon-permitting model

For spherical radial amplitudes rescaled by $R\sqrt b$ in an orthogonal metric with radial scale $b$, the time-dependent normalization cancels the radial-volume part of the connection. The orthonormal radial pressure and flux on a proper-distance slice are
\[
 P_D=\frac{C}{R^2}\operatorname{Re}(h_s^*g'-g^*h_s'),\qquad
 J_D=\frac{C}{R^2}\operatorname{Im}(g^*g'+h_s^*h_s') .
\]
The mass and angular pressure supply
\[
 Q_D=\rho_D-P_D=C\left[\frac{m(|g|^2-|h_s|^2)}{R^2}
          -\frac{2\operatorname{Re}(g^*h_s)}{R^3}\right],\quad C=\frac1{2\pi}.
\]
The formulas do not require zero angular extrinsic curvature. Independent gamma-matrix and fully unrescaled frame-stress checks in 3,500 cases agreed within $3\times10^{-14}$.

At the first tangent outgoing marginal sphere in the CP057 geometry, $\rho-J=1/(8\pi G R^2)$. The radial canonical massless scalar has $\rho_s=P_s$. Thus the exact sign condition for the outgoing expansion's normal derivative is
\[
 T_{++}=\frac{1}{4\pi G R^2}-Q_D,\qquad
 n(\theta_+)=-8\pi G T_{++}.
\]
Here the mass constraint must put the marginal sphere at that radius; an isolated flat-space negative stress does not suffice. The ordinary low-band and previously seeded coherent profiles never passed this threshold in the tested mixed data. Several larger weights already made a trapped spinor-only slice.

## 2. An explicit classical control that does pass

Take smooth compact real $g=B R f(R)$ and $h_s=\eta Rg$, with support radius 0.5 and $m=1$. For $\eta=.30$ or $.32$ the spinor has positive density throughout its matter interior, zero current and negative radial null stress:
\[
 \rho_D=CB^2 f^2(1-3\eta-\eta^2R^2),\quad
 P_D=-CB^2\eta f^2,\quad J_D=0.
\]
The compactness is linear in the squared amplitude for this pure Dirac family. Tune its maximum to 1 and join the exterior smoothly to the same standard Schwarzschild spatial end as CP057. For the $\eta=.32$ case the first marginal radius is 0.3346011; both radial null stresses there are $-3.62999$, while $\rho_D=0.35539$ and $\theta_-=-11.9545$. The outgoing normal derivative is $+91.2316$. Independent mass quadrature and the extrinsic-curvature solver reproduce the threshold.

Smooth local neutral Einstein–Dirac evolution and continuous dependence then imply local loss of outgoing trapping for some sufficiently close, **initially trapped** amplitudes just above threshold. The statement concerns one neighborhood: it does not prove that every trapped surface disappears, an event horizon vanishes, or two-way expansion occurs. No time evolution of a numerical row was performed.

A separate scalar-plus-spinor construction confirms the sign. Shrinking both supports with a specified analytic spinor profile makes the spinor contribution to dimensionless compactness vanish as the support squared, yet leaves a finite rescaled tension. In the tested sequence $4\pi G R^2 Q_D$ approaches 2.112, above the required value 1. This limit is a classical existence check, not a physical small-scale extrapolation.

## 3. The spectral limitation

The flat free negative-frequency weights of the two analytic controls were 0.46412 and 0.46822. These weights are not a count of physical antiparticles. After removing that branch and renormalizing, the tested outgoing stresses at the pure marginal points instead were about $+0.418$ and $+0.417$. Those reconstructed profiles also developed negative-density regions; they are not a successful positive-density replacement. The basis is defined by the free Hamiltonian, not by a preferred spectrum in the curved geometry. No physically admissible quantum state and no nonzero torsion mechanism is established.

## Reproduce and continue

Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0; set OPENBLAS_NUM_THREADS=1. Run tetrad.py, mixed.py scan, mixed.py refine, scaling.py, spectrum.py, pure.py and positive.py. The equations and further scope checks are in DERIVATION.md. Next: test the necessary stress gate over a wider genuinely positive free-spectrum class, with exact radial mass constraints. Primary sources: [Müller–Nowaczyk on Einstein–Dirac Cauchy development](https://arxiv.org/abs/1504.01034), [Ventrella–Choptuik](https://arxiv.org/html/gr-qc/0304007v2), and [Hayward](https://arxiv.org/abs/gr-qc/9303006). Related to [Issue 14](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/issues/14).
