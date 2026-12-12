---
title: "Ernest Flagship 01 | Checkpoint 066"
subtitle: "A normal fermion population does not reproduce the prepared torsion effect"
date: "12 December 2026"
---

**The tested fermion gas cannot reproduce the light-defocusing mechanism from CP065.** In a homogeneous, isotropic gas of occupied positive-energy Dirac modes, self-consistency keeps the stress that focuses light nonnegative at every coupling. This holds for nonthermal occupations too, not just equilibrium.

Pauli exclusion also limits how much torsion changes the gas's energy. Matching the prepared model's 40% correction takes a dimensionless coupling of at least 6.489 in the most favorable dressed case. That is not a weak-coupling result. The coupling here is \(NG\Lambda^2\), where \(N\) counts Dirac species and \(\Lambda\) is the momentum cutoff.

## What happens if the gas is directional?

The result still holds in the tested weak regime even without isotropy. For zero-flow matter with a timelike axial current, I proved that both directions obey the null energy condition for \(NG\Lambda^2\le8.356\).

I also constructed an exact directional counterexample at much stronger coupling, about 464.4. It has negative null stress in one axis and positive stress in the transverse directions. This shows why the all-coupling result needs its isotropy assumption. It does not supply a controlled collapse mechanism.

These bounds are for a stationary, positive-energy, particle-only Hartree model, which replaces the four-fermion interaction by its mean field. Exchange, vacuum effects, and time-dependent quantum coherence are outside it. The next test is whether one of those omitted effects changes the conclusion without leaving a controlled regime.

Independent literature treats these broader effects; see [Diakonov, Tumanov and Vladimirov](https://arxiv.org/abs/1104.2432) and [de Cesare, Mavromatos and Sarkar](https://arxiv.org/abs/1512.06074). The draft PR preserves the proofs, exact counterexample and numerical checks.
