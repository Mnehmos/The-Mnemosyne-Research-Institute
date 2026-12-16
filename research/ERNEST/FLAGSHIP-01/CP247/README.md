---
title: "CP247 | Phase gradients change the evolution, not the turnaround verdict"
author: "Levario Ramirez"
date: "16 December 2026"
---

## In plain language

Two model shells can start with exactly the same geometry, density, pressure and radial energy flow, yet bend light differently later. The earlier uniform-phase test needed a contact interaction to see that difference. A phase that varies across the shell can do it even without contact, but the effect was tiny. None of 64 evolutions reversed the inward light rays or produced a sampled sphere with both future light directions expanding.

## What the tests found

The entries below are each the largest accumulated gain on a sampled inward ray, as a percentage of that ray's initial convergence speed. 100% would be needed for a turnaround. These peaks can occur on different rays; the last column compares opposite phases on the **same** ray with contact switched off.

| Radial phase (amplitude 0.6) | Contact: +phase | Contact: -phase | Free: largest absolute split |
|:-----------------------------|---------------:|---------------:|-----------------------------:|
| Uniform (CP246 control)      | 4.364% | 3.422% | below \(2.2\times10^{-12}\) relative |
| Changes sign across shell    | 3.070% | 2.944% | 72.0 parts per million |
| Rises across shell           | 3.687% | 3.145% | 9.00 parts per million |
| Falls across shell           | 3.071% | 2.655% | 9.00 parts per million |

The rising phase improved the **earliest density-gated** gain to 0.187% on an inward ray launched at \(x=1.82\), just before the first sampled interior density below \(-10^{-5}\). For uniform phase, the CP246 benchmark was 0.091%. The later, larger gains occur after the diagnostic gate fails elsewhere in the inset region; local density can still be positive on the ray itself. The gate is a numerical health check, not a quantum admissibility condition. Initial profiles with different unsigned shapes are not matched in mass or geometry, except that the rising and falling examples happen to have equal total mass here by reflection of their density integrands. Equal total mass alone does not match the local profiles.

![Same inward ray launched at \(x=1.8\) in each comparison. The free and contact panels have different scales. Peak results in the table search additional launch locations.](phase.png){width=94%}

\newpage

## Why the two evolutions can differ

Following [CP246](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/267), rotate both chiral spinors by \(\exp(-i\alpha(R)X/2)\) where \(X\) is a Pauli matrix. A varying angle normally creates radial flux. Compensate it with the common phase \(\chi=\alpha\cos\theta/2\), where \(\theta=.65\) sets the initial spinor components. This cancels the flux exactly because the summed radial spin fraction is \(\cos\theta\). The angular stress depends on \(\cos\alpha\) and hence agrees between opposite phases. The mass constraint is then solved using the same initial density for each pair, separately at each coupling.

In the free model, \(C=[h_+,Zh_-]\) collects the two chiral spinors into columns with the same Hamiltonian. Opposite phases have identical \(CC^\dagger\), but
\[
\Delta(C_x C^\dagger)=2i\,a^2\cos\theta\sin\theta\,\alpha_x\cos\alpha\, Y .
\]
Here \(a\) is the real initial envelope and \(Y,Z\) are Pauli matrices. A single constant unitary acting on the right of \(C\) would preserve \(C_xC^\dagger\), so it cannot map the opposite-phase states when the angle varies where matter is present. This is an exact obstruction to that symmetry, not by itself a proof about future geometry. The coupled numerical evolutions provide the finite-time difference. The free pairs still have equal initial first and second derivatives of the null slopes along corresponding rays.

## Verification and limits

- Exact-derivative initialization was checked against separate tetrad contractions. Full initial stress and geometry matched within \(4.5\times10^{-16}\); the matrix derivative identity matched within \(7.1\times10^{-16}\). Uncompensated controls produced radial flux up to 0.924 in model units and were rejected before evolution.
- The 64 runs cover four profiles, both signs, both interactions, three spacings and a half-time-step replay at finest spacing. The sign-changing free split agrees within 0.6% between coarsest and finest and is stable at half step. The finest maximum signed affine ledger residual is \(7.8\times10^{-7}\), absolute mass-gradient residual \(2.9\times10^{-4}\), and separate chiral charge-balance residual \(1.2\times10^{-7}\). No sampled anti-trapping. Isolated favorable derivatives are not outward travel.
- These are classical commuting, massless shell preparations on an initially time-symmetric geometry, not ordinary contracting stellar data or prepared quantum states. Results neither prove a general obstruction to collapse reversal nor establish stability, singularity avoidance, or sustained expansion.
- Primary comparisons: [Ventrella and Choptuik](https://arxiv.org/abs/gr-qc/0304007) study critical spherical massless-Dirac collapse, [Freidel, Minic and Takeuchi](https://arxiv.org/abs/hep-th/0507253) derive the axial contact structure, and [Blázquez-Salcedo and Knoll](https://doi.org/10.1140/epjc/s10052-020-7706-3) construct multi-spinor spherical ansätze. None is contradicted by this scoped test.

**Next test.** Derive the first nonzero free optical derivative from the two-point spinor data. A derivative calculation can locate the origin of the small split before any further optimization, and can falsify the finite-difference interpretation without a long evolution.

**Replay.** See THEORY.md and PREREG.md for equations and frozen tests. From the package root run "bash replay.sh". The ZIP contains the complete signed ray histories. The GitHub archive contains the compressed summaries and the executable generator for the full histories. Tested with Python 3.12.16, NumPy 2.3.5 and SciPy 1.17.0.
