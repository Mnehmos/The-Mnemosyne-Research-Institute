---
title: "Ernest Flagship 01 | CP168"
subtitle: "A quantum source can preserve the pair phase, but energy alone does not guarantee it"
date: "14 December 2026"
---

**KISS.** Two torsion sources can have the same energy, the same particle-number statistics, and make the same number of fermion pairs, yet only the source with a known phase preserves the interference that can briefly spread light. In a conserving two-mode model, rare bright pulses also make the average pair yield much larger than an average energy budget would suggest. That does not enhance interference if the pulses have no phase reference.

## 1. What tracing the on-shell source does

Take the disjoint normalized scalar packets of CP167, with equal scalar mass \(M<m\), one populated mode per momentum cap, both otherwise in vacuum. A single on-shell scalar cannot make a massive pair. In the two-scalar tree sector, the sum of two future scalar momenta can supply the pair; their difference is spacelike or zero since their masses are equal, and their negative sum has the wrong energy sign. Same-cap annihilation is below threshold for those packet supports. Therefore the leading on-shell outgoing pair branch acts on the initial scalar state through \(A=a_+a_-\), the annihilation of one quantum from each populated packet mode. The packet scattering integral belongs in the shape/normalization of the produced pair \(|B\rangle\), not as a new oscillator phase. This argument is for asymptotic on-shell scattering, not off-shell finite-time polarization.

At leading order a small conversion amplitude \(\lambda\) maps \(|0\rangle|\chi\rangle\) to \(|0\rangle|\chi\rangle-i\lambda |B\rangle A|\chi\rangle\), with \(\|B\|=1\); higher-order no-pair and other amplitudes are not specified by this truncation. For either a pure pump or a mixed \(\rho\), the reduced pair-vacuum matrix element begins at \(-i\lambda\Gamma\), and pair probability at \(\lambda^2 K\), where
\[
\Gamma=\mathrm{Tr}(\rho a_+a_-),\qquad K=\langle N_+N_-\rangle .
\]
Product coherent inputs are annihilation eigenstates and preserve coherence to this order. A number input, or any pump diagonal in total scalar number, has \(\Gamma=0\), even if \(K>0\). Phase-twirling a two-mode squeezed input leaves both its entire number distribution and mean total free energy unchanged while erasing \(\Gamma\). This need not preserve its *local* scalar stress. The inequality \(|\Gamma|^2\le K\) measures conditional overlap, not population.

For \(\langle N_++N_-\rangle=2n\), Cauchy–Schwarz with \(a_+^\dagger\) and \(a_-\), then with the modes swapped, gives
\[
|\Gamma|^2\le\min[(\langle N_+\rangle+1)\langle N_-\rangle,\ 
                  (\langle N_-\rangle+1)\langle N_+\rangle]\le n(n+1).
\]
The balanced two-mode squeezed vacuum, with number amplitudes proportional to \((e^{i\phi}\sqrt{n/(n+1)})^j\) on \(|j,j\rangle\), saturates the bound. Its \(|\Gamma|=\sqrt{n(n+1)}\) and \(K=2n^2+n\); for equal product coherent means they are \(n\) and \(n^2\). Squeezing can increase the absolute interference coefficient at the same mean energy without increasing the conditional overlap to one.

## 2. Exactly conserving benchmark and a sharp budget distinction

To test uniformity and depletion, use a **separate finite-mode resonant comparator**. One normalized fermion pair is represented by a two-level system; the Hamiltonian is \(H_I(t)=g(t)(|B\rangle\langle0|ab+|0\rangle\langle B|a^\dagger b^\dagger)\). With pair gap \(2\omega\) and scalar oscillator energies \(\omega\), this commutes with the free energy, including when the common scalar \(g\) varies. Let \(\theta=\int g(t)dt\). At occupations \((j,l)\), the two-level rotation has angle \(\theta\sqrt{jl}\); the pair component loses one quantum from each oscillator. The signed vacuum–pair coherence also includes the cosine in the no-conversion branch. This is not a reduction of spatially propagating gravity or a derivation of \(g(t)\) from the torsion EFT.

The exact probability is \(P=\langle \sin^2(\theta\sqrt{N_+N_-})\rangle\) and energy conservation transfers \(2\omega P\) from the pump to pairs. Thus the undepleted source assumption cannot be extended one order beyond the pair amplitude without the compensating no-pair correction. At any fixed state with finite \(K\), \(P/\theta^2\to K\). But at fixed mean energy **only**,
\[
P\le b\,|\theta|\,n,\quad b=\max_{x>0}\frac{\sin^2x}{x}=0.72461135\ldots .
\]
The maximum occurs at the first nonzero root \(\tan x=2x\), \(x=1.16556119\ldots\); for \(x\ge\pi/2\), \(1/x\) is already below that maximum. The inequality follows from \(\sqrt{jl}\le (j+l)/2\). It is sharp as \(\theta\to0\): use probability \(n/J\) on \(|J,J\rangle\), vacuum otherwise, \(J\) the nearest integer to \(x/|\theta|\). This family has no phase coherence and uses peak occupation growing as \(1/|\theta|\); it is not a physically uniform weak-field limit for the underlying EFT. Independently, the reduced coherence in the benchmark obeys \(|\rho_{B0}|\le|\theta|\sqrt{n(n+1)}\) for any pump. Use positivity of each pump matrix element between \((j,l)\) and \((j-1,l-1)\), \(|\sin(\theta\sqrt{jl})|\le|\theta|\sqrt{jl}\), and Cauchy–Schwarz on the shifted number sum. Fixed squeezed inputs attain the coefficient as \(\theta\to0\).

At \(n=0.2\), \(\theta=0.3\), the coherent and squeezed benchmark yields are 0.003448 and 0.022561, with coherence magnitudes 0.058616 and 0.138242. The phase-twirled squeeze keeps 0.022561 and has zero coherence. Independent dense matrix exponentiation agrees with the occupation-block solution to the recorded precision; normalization, positivity and energy transfer are checked.

## 3. The input scalar stress is a potential confounder

Already in the **free** source state, for \(u_\pm\) scalar mode functions and \(w_\pm=L\cdot\partial u_\pm\), the normal-ordered null stress of a balanced squeezed source is
\[
2n(|w_+|^2+|w_-|^2)+4\,\mathrm{Re}(\Gamma w_+w_-).
\]
The phase-twirled source loses the second term even before any fermion production. For overlapping counterpropagating monochromatic comparators in a common normalization, the anomalous term can beat the free positive population when \(|\Gamma|/n>(\omega^2+k^2\mu^2)/(\omega^2-k^2\mu^2)\), where \(\mu\) is the null direction's axial cosine, if its phase is negative. Therefore a negative complete tensor in a squeezed experiment cannot be attributed to the fermion conversion without a same-preparation, coupling-off scalar control. There is no conflict with positive total source energy or the late free-outgoing obstruction of CP167.

**Replay:** run \texttt{OPENBLAS\_NUM\_THREADS=1 python verify.py > replay.json} (NumPy, SciPy); compare \texttt{result.json}. **Next:** compute the finite-packet coupling-on minus coupling-off null stress, include the scalar depletion and interaction contributions, then test duration and whole-sphere focusing. There is no result for gravitational collapse here.

**Primary context:** [Dissipative dynamics of the nondegenerate two-photon Jaynes–Cummings model](https://arxiv.org/abs/quant-ph/0504184) for the resonant comparison structure; [Beltrán Jiménez and Maldonado Torralba, 1910.07506](https://arxiv.org/abs/1910.07506) for propagating torsion and stability cautions. CP168 is a scoped benchmark and does not claim the finite-mode model as novel.
