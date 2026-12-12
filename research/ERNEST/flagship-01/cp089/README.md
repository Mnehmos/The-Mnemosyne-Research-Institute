---
title: "Ernest Flagship 01 | CP089"
subtitle: "Higher angular momentum improves the optical budget, not enough to reverse the tested rays"
---

# Result

Higher angular momentum does more than add mass: a partly grazing
Dirac mode delivers about 2.6 times more simultaneous defocusing
per positive energy than the optimized lowest angular channel in
the tested band. Softer radial frequencies improve the ratio further.
But after reconstructing the weak initial-density constraint, the
strongest tested example still recovers **less than 0.7%** of the
inward slope it would have to overcome. This is a calibrated
failure for these states, not a universal no-bounce theorem.
Related to Issue #14; follows draft PR #105.

## Regular angular modes and a global-in-state comparison

In each positive-energy massless angular channel put K=j+1/2.
The two radial components of one parity are the spherical Bessel
orders K-1 and K, with the relative i from Fourier transformation
of the spinor harmonics. Full magnetic filling gives degeneracy
2K and a spherical stress. The opposite parity has the same massless
kernel after chirality rotation. Cross-parity entries of the
spherical scalar stresses vanish by parity. The free kinetic
energy for one normalized radial orbital in a full multiplet
is 2K times its mean positive frequency.

Test the impulse along the actual inertial radial rays t=lambda,
r=R±lambda, with a symmetric finite box. For the outward ray,
define the radial coefficient and its null derivative
\[
 f=j_{K-1}(kr)-i j_K(kr),\qquad
 \mathrm{i}\,\partial_\lambda(e^{-ik\lambda}f)
 =\mathrm{i}k e^{-ik\lambda}(f_{,kr}-if).
\]
These are the Dirac null projector and derivative, not just the
sign of a component of the spinor. The inward test is related by
time reflection and complex conjugation. Therefore a real radial
occupation matrix gives equal impulses in both directions.
More generally, the smaller impulse is at most their
average, and replacing any occupation by its average with
the complex conjugate preserves energy and makes the impulses equal.

In a radial band [a,b], conjugate the symmetric-ray-average
impulse operator by the inverse square root of the energy
operator k. Its largest eigenvalue gives the maximum common
Born gain divided by G times positive energy, for that band,
duration and angular channel. Positive occupation and Pauli
constraints do not loosen it: trace the operator inequality
against the energy-weighted occupation. The single maximizing
real orbital (rescaled to unit particle norm) attains the
finite-channel optimum. Distinct angular multiplets contribute
additively to the rotationally symmetric stress and to energy,
so their mixtures cannot beat the best channel's ratio.
You can still improve the ratio by finding a better channel.

The integral kernels are compact in a fixed band and the reported
eigenvalues come from converged Nyström discretization. This
proof of the optimization criterion is separate from the sampled
scan of angular channels, band ends and durations. Electron–
positron anomalous coherences are not included.

## Results

At fixed band [.10,1.20], the low angular channel has
R times its optimum gain-per-GE approaching .0233. The strongest
sampled channels instead have K/R close to .10, i.e. grazing
the lower end of the permitted band locally. Representative
refined points:

| R | K | optimum halfwidth | R times gain/(G E) | fraction of initial slope, weak cap .1 |
|---:|---:|---:|---:|---:|
| 48 | 5 | .57354 | .05657 | .003788 |
| 96 | 10 | .57577 | .05888 | .003656 |
| 192 | 19 | .57785 | .05920 | .003566 |
| 384 | 40 | .58 | .06161 | .003456 |

The highest impact parameters do not improve the effect. For
example, R=384 and K=192 gives R-scaled gain about .00861 across
the sampled durations, and K=468 outside the turning zone of
almost the whole band gives less than 2e-11. These values are
not a proof covering unsampled K or all durations.

Lowering the band edge while holding the upper edge 1.20,
at R=96, increases the best observed gain:

| minimum k | best sampled K | R times gain/(G E) | fraction at weak cap .1 |
|---:|---:|---:|---:|
| .10 | 10 | .05888 | .003656 |
| .075 | 8 | .06890 | .004256 |
| .050 | 5 | .08276 | .005346 |
| .025 | 3 | .10455 | .006912 |

The grazing peak moves with the lower end rather than to very
large angular momentum. This identifies a remaining infrared
loophole: at fixed R, regular Bessel behavior makes the
energy-conjugated kernel square-integrable down to k=0, but the
simultaneous large-R/low-frequency limit need not be uniform.

## Initial mass check and limits

For the maximizing real mode, reconstruct the complete
normal-ordered flat stress: rho, J, radial P and tangential
(rho-P)/2. J vanishes at t=0; using this rho as a **prescribed**
time-symmetric normal density, integrate m'=4 pi r²rho. Do not
identify this step with verifying the same quantum state on the
new metric. The selected low-band optima have 97.8–99.0% of E
inside 2R; the refined high-R optimum has 99.7% there.
The finite-domain integral and the independent free energy agree
to about 1% or better. Tiny local negative enclosed masses in
some numerical controls are retained rather than set to zero.

Choose a common positive amount of the profile so that the maximum
initial compactness is .1. The inward comparison slope then has
magnitude at least sqrt(.9). The table divides the first-order
inertial-ray gain by that value. Its largest value .006912 means
0.6912%, **not** a reversal. This weak cap is a test choice,
not a physical upper bound. A near-trapped initial slice, curved
renormalized stress, anomalous coherence, or a different matter
model is not decided by these data.

Direct wave integration on both rays agrees with the optimized
kernel at the retained numerical precision; full stress Ward
checks remain below 4e-13 in the scaled diagnostics. The CP088
lowest-channel pulse is reproduced independently to 5.29e-19
in the gain-per-energy ratio. Across the additional soft-edge
scan, raising quadrature order changes chosen ratios by less
than 1e-15. All cavity or broad-band limits not checked remain open.

## Next decision

The earlier 0.04% gap was not a hard obstruction: radial
optimization and grazing modes improve it to about 0.7% in the
same weak comparison. More duplicates of an angular channel
cannot fix the budget. The sharp next test is the joint
large-radius/low-frequency limit, while monitoring how much
energy actually stays near the shell. If the best ratio remains
too small under finite localization, shift to a different causal
matter mechanism rather than equating more modes with reversal.
No sustained expansion or child universe is established.

Reproduce with `bash reproduce.sh`. Primary basis context:
[Finster, Smoller and Yau on spherical spinor stress](https://arxiv.org/abs/gr-qc/9801079)
and the [published spherical-spinor identities](https://doi.org/10.1103/PhysRevB.101.094101).
