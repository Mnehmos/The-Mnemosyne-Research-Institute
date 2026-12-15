# CP237 | Frozen turnaround fails when the matter must source its own geometry

**Flagship 01 • Independent research checkpoint • 15 December 2026 UTC**

## KISS

**The best frozen-background pulse did not reverse real coupled collapse in this test.** In the frozen calculation it appeared to give the inward light ray 129% of the slope change it needed. After recalculating the initial geometry, the same launch needed over six times as much change. The pulse still supplied almost as much defocusing, but now covered only about 20% of the requirement. The compactest sphere had also moved, and the pulse aimed at the old location did not defocus it in the frozen replay.

A different prepared mixture began closer to a trapped sphere. Instead of helping the inward light flare outward, it made **outgoing light start converging** while the inward slope was already negative. This is a local trapping result, not a global event horizon. None of the tested, numerically audited rays shows simultaneous two-way expansion. These are not ordinary stellar states or a general impossibility proof.

## Research question and exact finite-matrix calculation

Continue [CP236 / draft #257](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/257) against [Issue #14](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/issues/14). Assume a classical massless Einstein–Dirac lowest spherical doublet in each chirality, no contact term, reflecting reference box, and a time-symmetric conjugate pair at launch. Initial positive frequencies are defined by the lapse-one reference Hamiltonian, not a quantum notion of vacuum through collapse. Related but distinct: [Ventrella and Choptuik](https://arxiv.org/abs/gr-qc/0304007) on critical massless Einstein–Dirac collapse, and [Finster, Smoller and Yau](https://doi.org/10.1103/PhysRevD.59.104020) on static massive states, where fermion energy and ADM mass also differ.

Freeze the CP236 compact reference metric for a **surrogate** only. Propagate right modes with \(e^{-i\omega_j t}\); the left companion equals the conjugate right field evaluated at \(-t\). Hold the ray at \(s=s_0-t\). Set \(D_\pm=e^{-2\sigma}(R_t\pm R_x)\) and \(\tau_\pm=\rho+p_r\pm2T_{\hat t\hat r}\) in the code's sign convention. The signed opening budget \(J_-(t)=-4\pi G\int_0^t R\tau_-\,dt\) is a Hermitian quadratic form \(z^\dagger K(t)z\). Reference proper energy is \(z^\dagger Wz\), \(W_{jj}=16\pi\omega_j\). The exact finite-dimensional upper gain per energy at a fixed sampled time is the largest eigenvalue of \(W^{-1/2}K(t)W^{-1/2}\). Independent direct stress evaluation after correcting a preflight conjugation error agrees to better than \(3\times10^{-15}\) on the stated sample controls. Neither frozen metric evolution nor this sampled-time finite-band optimum solves the coupled problem.

| Reference band upper edge | Best sampled gain / energy | Time | Needed reference energy |
|---:|---:|---:|---:|
| 6 | 0.0029331 | 0.228 | 29.98 |
| 10 | 0.0044378 | 0.140 | 19.81 |
| 14 | 0.0051630 | 0.108 | 17.03 |
| 18 | 0.0058255 | 0.088 | 15.09 |

The band lower edge is 0.6 for this table. Values are in model units, for box length 36, parent basis cutoff about 36 and 0.004 time spacing. At upper band edge 18 the threshold is 14.98–15.33 across tested boxes 24, 36 and 48. Parent cutoff 48 changes the box-36 value by less than 0.002 model energy units. Halving the time sampling changes 15.0933 to 15.0865. The earlier pointwise-negative stress tests are not this signed-budget calculation.

\newpage

## A constraint identity explains what to optimize next

Let \(F=R_s^2\) on the initial time-symmetric slice and write \(Q=4\,\mathrm{Im}(\bar a b)\) for the angular bilinear. The no-contact stress gives \(\rho-p_r=2Q/R^3\). At an interior stationary point of \(F\) with \(R_s>0\), the constraint
\[
R_{ss}=\frac{1-R_s^2}{2R}-4\pi G R\rho
\]
implies \(8\pi G R^2\rho=1-F\). Therefore with zero initial flux and \(F<1\), both initial slope derivatives along their own rays equal
\[
\left.\frac{dD_\pm}{dt}\right|_0=-\frac{1-F}{R}(1-\Lambda),\qquad
\Lambda=\frac{8\pi G Q}{R(1-F)}.
\]
**Immediate defocusing at the compactness maximum needs \(\Lambda>1\)**. Since \(|Q|\le2(|a|^2+|b|^2)\), it also needs local reduced norm density strictly above \(R(1-F)/(16\pi G)\). This is an exact local criterion, not a dynamical no-go. The verified numerical extrema in the tested families had \(\Lambda<1\); the largest over the sampled local minima was 0.940.

![Left: best signed early gain versus the required gain on two frozen geometries for the upper-edge-18 witness at energy 19.5. Right: actual coupled slopes on the outgoing ray of the separate near-marginal mixture. Shading marks the local trapped interval shown.](cp237.png){width=96%}

## Re-solving the constraints changes the outcome

Repeatedly project the trial spatial profile onto the positive sector of the updated reference Hamiltonian, renormalize to the requested proper energy, and solve the radius constraint from the regular center. Reject first radius maxima and nonconverged seeds. For the upper-edge-18 witness, the old launch at \(s=2.02509\) needs 0.08793 and receives 0.11361 in the frozen surrogate. The new geometry at the **same** proper coordinate needs 0.53607; the freeze-on-new-geometry calculation gives 0.10531, while the new compactest launch at \(s=2.34083\) receives no net opening credit in that frozen test. The initial negative-sector norm fraction is \(3.82\times10^{-20}\) in the self-consistency basis. The coupled run on this reconstructed slice recovers at most 19.64% of the initial inward slope across seven launches near the old point, not a reversal. Some optimized slices have negative ordinary density; the preset total energy does not certify physically ordinary matter.

The near-marginal mixture reaches \(F_{\min}=2.9539\times10^{-4}\) with \(\Lambda=0.02780\). Its outgoing ray from that sphere crosses at \(t=0.03289657\) with \(D_-\simeq-0.037912\) on the **same event**. On three grid spacings and widened annuli the signs are unchanged. Across 39 screened fine runs, maximum affine ledger error is \(8.6\times10^{-7}\); the strongest mixture's widened tube null residual is \(2.36\times10^{-5}\). Earlier longer pilots had unacceptable broad-tube residuals and are not used to establish the result. No sampled finite-radius anti-trapping is found in the audited windows.

**Next falsifier.** Optimize an actual positive-reference-frequency profile against both the signed causal dose and the geometry it sources. First ask whether \(\Lambda>1\) can be made to hold where compactness is maximal, with positive \(F\), while controlling ordinary density and initial energy. Then test simultaneous outward slopes, persistence, and preparation. Finite-box numerical controls do not establish the full continuum, dynamical vacuum, stability or formation of a new universe.
