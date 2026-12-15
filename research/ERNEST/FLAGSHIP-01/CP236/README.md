---
title: "CP236 | Positive-frequency preparation does not reproduce the turnaround"
author: "Levario Ramirez"
date: "15 December 2026 UTC"
---

**KISS.** About **32%** of the spinor norm in the earlier reversing shell lies in the negative-frequency sector of the chosen starting geometry. Removing it does not erase every pocket of negative stress, but it does change where the stress sits and where the mass accumulates. I rebuilt two initially untrapped, positive-frequency control shells and evolved them. Neither reversed the tested inward ray; the more compact one instead formed a sphere where light converged in both directions. This narrows the mechanism, not what all positive-energy matter could do.

## 1. Define the preparation test

We use the exact torsion-free, radial-phase-matched initial data from [CP235](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/256), which briefly reverse a radial incoming ray in classical evolution. Let \(s\) be proper distance from the regular center and \(R(s)\) areal radius. The lapse-one reference extension of that starting spatial slice has reduced right-chiral Hamiltonian
\[
H=-iX\partial_s+Y/R,\qquad
H=\begin{pmatrix}0&-i A\\i A^\dagger&0\end{pmatrix},\qquad A=\partial_s+1/R .
\]
The left chirality is the complex conjugate partner and preserves the positive/negative labels, since its Hamiltonian is \(-H=H^*\). This is an initial spectral definition, not a time-independent particle notion on the later evolving metric. It uses a reflecting outer sphere with first component \(a(L)=0\); the central regular behavior is \(a=O(s),b=O(s^2)\). The wall is varied, not interpreted as a physical surface.

Use orthonormal flat cavity partners \(a_n=\sqrt{2/L}\sin(k_ns)\), \(b_n=(-a'_n+a_n/s)/k_n\), \(k_n=n\pi/L\); in the flat case \(A b_n=k_n a_n\). The curvature matrix is the integral of \(a_i(1/R-1/s)b_j\). The radial basis avoids checkerboard eigenmodes and includes arbitrarily soft modes as \(L\) grows. After rotating the second coefficient by \(i\), the off-diagonal block has a real singular decomposition; the paired singular vectors give positive and negative spectral coefficients directly. Analytic flat eigenfunction and projected sign checks agree within \(4.1\times10^{-14}\). The reconstructed initial shell agrees with the earlier code to \(8.4\times10^{-9}\) in coordinates/amplitudes up to an irrelevant global chiral phase.

## 2. The projection changes the stress and the constraint

Varying the outer wall from 12 to 72 and the radial wavenumber cutoff from about 24 to 48 gives a negative spectral norm fraction \(0.31733\) (the sampled high-cutoff spread is less than \(7\times10^{-6}\)). On the original geometry, removing that sector leaves **4.01 times** the original *signed proper energy* at unchanged amplitude, because opposite signs originally canceled. This is \(\int4\pi R^2\rho\,ds\), not ADM mass. The minimum initial radial null stress remains negative in the projected data, but its most negative point moves from \(R=1.495\) to approximately \(R=1.093\). The integrated negative part \(\int R\max(0,-T_{kk})\,ds\) over \(1\le s\le3.4\) drops to **22.3%** of the original. This is a slice diagnostic, not a causal light-ray integral.

The old spatial metric cannot be retained. With \(K_{ij}=0\), new mass obeys \(m_s=4\pi R^2\rho R_s\) and \(R_s^2=1-2Gm/R\). I integrated a separate regular second-order form,
\[
R_{ss}=\frac{1-R_s^2}{2R}-4\pi G R\rho ,
\]
which confirms that the three one-pass normalizations below reach their first **areal-radius maximum** before the original most compact sphere. At \(R_s=0\) both initial expansions are zero, not strictly future-trapped. This rules out using those projected spinors as monotone, strictly untrapped initial slices under the test's constraint prescription, not every possible continuation of those spatial data.

| Normalization of projection | Field multiplier | First \(R_s=0\): proper \(s\) | Areal \(R\) there |
|:--|--:|--:|--:|
| Raw positive projection | 1.0000 | 1.37554 | 1.34954 |
| Match original norm | 1.2103 | 1.34028 | 1.34541 |
| Match signed proper energy on reference metric | 0.49928 | 1.87885 | 1.51084 |


## 3. Solve preparation and geometry together, then follow light

I alternated positive projection of the original seed in the current metric with solving the constraint from the regular center for the new spinor. For trial amplitude multipliers .45 and .475, both converged in five iterations and stayed initially untrapped in the full tested box. The relative spinor update was below \(9\times10^{-9}\); independently re-expanding in a larger UV basis bounds the observed negative spectral fraction at roughly \(6\times10^{-14}\) within that finite-box comparison. The .45 case also agrees across box sizes 24, 36 and 48 and cutoff choices; the .475 case was checked at two cutoffs. These are numerical fixed points, not a continuum existence proof. Positivity of the initial reference Hamiltonian does not imply pointwise NEC or WEC.

Using the coupled torsion-free equations, I traced radial rays from each control's most compact initial sphere. The more compact control starts closer to marginality than CP235’s \(F_{\min}=.01\). Its positive projection contains negative stress and some negative ordinary density locally but still does not reverse the sampled incoming ray.

| Finite-box preparation | Initial minimum \(F\) | Largest incoming-ray slope through \(t=.52\) | Outgoing slope at \(t=.52\) on outgoing ray |
|:--|--:|--:|--:|
| Multiplier .45 | 0.04009 | −0.200202 | +0.096327 |
| Multiplier .475 | 0.00773 | −0.087927 | −0.028872 |

For the .475 case the outgoing radius slope reaches zero at **\(t=.3291843\)**, and the incoming slope at that **same event** is **−.253141**. A future-trapped sphere follows in this local evolution. Three spatial resolutions and a larger annulus agree on the sign change. Finest widened-tube null-constraint residual is \(3.5\times10^{-5}\); signed affine ledgers for the two rays agree within \(1.1\times10^{-7}\) across the two wide-annulus controls. A narrower pilot annulus had larger constraint errors and is not used for that conclusion. No assumption of spectral positivity was imposed at later times.

Replay generates spectral_rays.png with the frozen initial stress comparison and the two same-event affine slopes of the compact control.

**Scope.** A specific projection and two initial-state fixed points do not settle whether a different positive-frequency preparation could drive a reversal. None gives a sustained expansion mechanism, a quantum state with controlled fluctuations, or a global horizon/completeness result. This separates spectral admissibility, local negative stress, and enough signed stress along the ray. Compare [Ventrella and Choptuik](https://arxiv.org/abs/gr-qc/0304007) on spherical classical Einstein–Dirac collapse, and [Weinbaum](https://arxiv.org/abs/2607.28738) on positive-frequency restrictions in a different, static wormhole problem; no theorem from the latter is assumed here.

**Next falsifier:** optimize a properly positive-frequency radial shell against the *same-ray* signed stress requirement rather than projecting a profile tuned in the larger classical space. Impose the initial constraints, a meaningful proper-energy budget, and an untrapped margin before evolving any promising result.

**Replay:** `bash replay.sh` rebuilds the modal projection, both spatial constraint solvers, fixed-point preparation, and causal-annulus evolutions. Exact source hashes, numerical output, and intermediate diagnostics are archived.
