---
title: "CP244 | A radial-current limit on helping light rays open"
subtitle: "Moving-slice action bounds and a moment-matched two-band test"
date: "16 December 2026 UTC"
---

**KISS.** In this spinor-collapse model, a pulse can carry particles strongly in one radial direction or supply a large part of the angular stress that helps the light rays open. It cannot maximize both at the same location. A perfectly one-way pulse supplies none of that angular contribution. Splitting the spectrum into well-separated bands at the same reference energy, mean and variance also failed the initial test. The known nearly trapped benchmark still crosses into trapping on the tested ray.

## 1. What a moving pulse must supply

Use the spherical massless classical Einstein–Dirac equations without contact terms, and let \(n\) be reduced spinor norm density, \(J\) its conserved radial number current, and \(Q\) the angular bilinear that appears in the mixed null equation. The two spin matrices anticommute, giving the exact pointwise condition
\[
Q^2+J^2\le n^2.
\]
Thus \(|J|=n\) forces \(Q=0\). A positive mixed derivative at enclosed mass \(m>0\) needs \(4\pi Q>e^Sm\), where \(S\) is the conformal metric factor. For mixed improvement throughout an interval, the integrated mass weight divided by \(4\pi\) must therefore fit under the integral of \(\sqrt{n^2-J^2}\), not merely under integrated \(n\). A second, independent requirement for improving both *own-ray* affine derivatives is \(\rho+p_r+2|f|<0\). Here \(f\) is radial stress flux, not the number current \(J\).

Combining both requirements gives a local Dirac-action bound using \(\int\|(H-\Omega)c\|^2dx\) over a chosen interval, with the local frequency threshold reduced by radial polarization and stress flux. It applies at a non-time-symmetric snapshot without claiming that global frequency moments are conserved. \(H\) here means an instantaneous differential action on the actual field; no artificial self-adjoint boundary condition is imposed at the ends of a diagnostic interval. The two derivatives tested are not the two expansions themselves. See THEORY.md for the exact forms and the distinction between affine own-ray and unrescaled mixed derivatives.

## 2. Separate bands at the same moment budget

I pinned reference energy 19.5, mean frequency 2.214906 and variance 3.074867 to the [CP243](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/264) parent values. A probability linear program first verified spectral feasibility without geometry. I then imposed the frozen Hamiltonian density at 11 nodes and upper-bounded the weakest initial slope improvement. Each reported bound follows from its signed moment/density weights and an eigenvalue calculation, not a claim to have found a physical optimizer.

| Same moments, width 0.12 centered | Moments only | Density within 5% | Exact sampled density |
|:---|---:|---:|---:|
| 0.18–0.52 and 2.80–5.50 | −1.1583 | −5.8684 | −10.4891 |
| 0.18–0.52 and 1.25–5.50 | −0.9800 | −1.1720 | −3.0386 |
| 0.60–7.00 only | −0.5569 | −0.9665 | −1.0453 |
| 0.18–12.00 broad control | −0.4210 | −0.9319 | −0.9826 |

All rows are finite-mode upper bounds, in units of \((1-F)/R\) for the near-marginal initial slice. The 5% means tolerance in geometric density units, not a measurement error. In the narrowest separated pair, only 3.27–10.70% of reference energy can lie in the low band if the two moments are pinned. A zero-objective check separately rules out even the relaxed density match for that pair at 5% tolerance, so −10.4891 is **not** an attainable slope. With coherence removed between the low and high bands, its exact-density upper bound is −12.7099, also on an infeasible test. A three-mode witness with phase varied explicitly while keeping the moments fixed changed a frozen mean margin from −1.076 to −1.055 but never made it positive. These are limited proof-of-concept spectral controls; broader spectra outside the tested cap or with different moments remain open.

\newpage

## 3. Test on moving data without moving the goalposts

I replayed the previous near-marginal parent evolution, rather than evolving an unqualified new trial. At grid spacings 0.008, 0.004 and 0.002 the outgoing affine variable crosses zero **from positive to negative** at \(t=0.03289657\). The ingoing value at the same event is about −0.037912. This is entry into trapping on that ray, not reversal. The algebraic density and mixed equations agree with the unchanged RHS to \(8\times10^{-16}\) on the finest tested grid. The own-ray identity carries the evolved constraint residual; its largest discrepancy over these checks is \(7.2\times10^{-6}\). The integrated Dirac number-current residual drops from \(5.4\times10^{-10}\) to \(2.2\times10^{-12}\) under refinement. The finest areal mass-gradient residual was 6.34×10⁻⁶; it did not decrease monotonically on the final two grids.

On the moving coordinate interval of width 0.12, the charge-only requirement already exceeds its supply by a factor of 6.30–8.64. At \(t=0.12\) the stronger local-action test gives 11.27 without a polarization/flux correction and 15.82 with it at the same test frequency. Using the variable geometric threshold rather than its maximum changes far less in this narrow tube. These diagnostics tell us **why** the same replay fails; they do not assert that these numerical values bound every initial state. No new band-limited trial was evolved because the preregistered matching and initial margin gate did not pass.

![Left: both null variables on the same outgoing ray, with trapping at the sign change. Right: nested diagnostic ratios for that replay; ratios above one fail the respective necessary test for the whole interval.](cp244.png){width=91%}

**Decision.** Stop pursuing this particular separated-band launch at the matched moments. Next test whether the direct spin contact term can change the current/pressure tradeoff without losing a causal, constraint-consistent evolution; first rederive that stress term instead of assuming the no-contact action bound survives. No conclusion here about ordinary stellar matter, sustained expansion, or geodesic completeness.

**Primary context:** [Ventrella and Choptuik, massless Einstein–Dirac collapse](https://arxiv.org/abs/gr-qc/0304007), [Hayward, gravitational energy in spherical symmetry](https://arxiv.org/abs/gr-qc/9408002), and [Blázquez-Salcedo and Knoll, spherical multi-spinor systems](https://doi.org/10.1140/epjc/s10052-020-7706-3). These establish model context, not a priority claim for the new bound.
