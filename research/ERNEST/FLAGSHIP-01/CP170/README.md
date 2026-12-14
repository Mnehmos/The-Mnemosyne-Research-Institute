---
title: "Ernest Flagship 01 | CP170"
subtitle: "Inelastic torsion can escape the elastic speed gap"
date: "14 December 2026"
---

**KISS.** The previous speed limit applies to elastic collisions of two torsion quanta. With three incoming quanta, a collision can produce a fermion pair and leave one torsion quantum at rest. I verified that the amplitude is genuinely nonzero away from any pole. There is also a separate case where the same outcome can happen in two ordinary steps. This opens a channel that the elastic calculation did not include, but it does not establish negative stress or collapse reversal.

## 1. A slow scalar is physically allowed and couples

Use the CP164 reduced interaction \(\alpha\partial_\mu\chi\,\bar\psi\gamma^\mu\gamma_5\psi\), signature \(+---\), neutral canonical scalar of mass \(M=3m/4\), and one ungauged Dirac species of mass \(m\). The CP167 incident balls have radius \(0.15m\) around momenta \(\pm K\mathbf e_z\), \(K=\sqrt7\,m/4\). Two quanta in those balls have total energy below \(2.21m\), hence cannot produce a pair and a scalar (rest threshold \(2.75m\)) or three scalars (rest threshold \(2.25m\)). With three incoming quanta, the channel \(\chi\chi\chi\to\chi f\bar f\) is already open.

In units \(m=1\), take \(\chi\) energies \(1,1,1\), momenta \(+K,-K,+K\) along \(z\), and an outgoing \(\chi\) of four-momentum \((3/4,0,0,0)\). The remaining pair has \(P=(9/4,0,0,\sqrt7/4)\), \(P^2=37/8>4\); on-shell choices are
\[
p=(9/8,\sqrt{10}/8,0,\sqrt7/8),\qquad
\bar p=(9/8,-\sqrt{10}/8,0,\sqrt7/8).
\]
All diagrams here are off their fermion poles by \(|Q^2-m^2|\ge m^2/2\). With conventional relativistic spinor normalization the exact derivative-basis spin sum is
\[
\sum_{s,\bar s}|{\cal M}_{s\bar s}|^2
=\frac{44730558016}{39340125}\,m^4\alpha^8 .
\]
It is explicitly nonzero, not a rate: this is a spin-summed invariant amplitude at a point with equal central momenta for two labeled incoming bosons. Continuity gives nonzero nearby phase space including distinct momenta in the same caps and arbitrarily slow but nonzero outgoing scalar velocities. No statistics factor for an integrated rate is being inferred.

## 2. Independent field parametrizations

Take all four external scalar momenta incoming for the rules, i.e. negate the outgoing scalar momentum. In the derivative basis each labeled ordering contributes the four vertices \(\alpha\not k_j\gamma_5\) and three propagators \(i(\not Q+m)/(Q^2-m^2+i0)\). The equivalent chiral mass phase is \(-m\bar\psi\exp(2i\alpha\chi\gamma_5)\psi\). Its vertex for a block of \(n\) labeled external scalars is \(-im(2i\alpha\gamma_5)^n\), with factorial canceled by identical-leg derivatives. Include all 75 ordered partitions of four labels, treating within-block permutations as the same contact. Keeping just the 24 orderings of four linear pseudoscalar vertices is not equivalent. The relevant sector is tree level in flat spacetime; anomalies, the complete gauge/gravity EFT and loops are outside the calculation.

The exact fraction above uses direct gamma traces in the derivative basis. Both parametrizations agree for all complex spin amplitudes at the witness and 120 random nearby crossing cases (max relative Frobenius error below \(1.3\times10^{-14}\) under the replay's normalization). Omitting multi-leg contacts dramatically changes the answer. Agreement is a convention and completeness check, not a new general field-equivalence theorem.

## 3. An allowed sequential alternative

Take the opposing incident scalar momenta along the axis with magnitudes \(0.75m\) (still within the caps), the third \(+Km\) in the same units, and the outgoing scalar at rest. The opposing-quantum pair has lab energy \(2\sqrt{M^2+(0.75m)^2}>2m\) and can make a real \(f\bar f\). It admits an intermediate fermion \(Q=p-k_3+k_{\rm out}\) satisfying \(Q^2=m^2,\ Q^0>0\) at final CM cosine about 0.79044725. The remaining step is ordinary \(\chi f\to\chi f\), including the slow scalar. The amplitude residue uses \(\not Q+m=\sum u(Q)\bar u(Q)\). Explicit multiplication of the independently built two-leg pair-production and scattering spin matrices gives the same complex residue as the full four-leg sum with the pole denominator removed. Also \( (Q^2-m^2)i\mathcal M\) approaches the residue as the angle approaches the pole; relative difference \(8.9\times10^{-6}\) at cosine shift \(10^{-6}\). This is a physical sequential process, not a basis artifact. Do **not** square it as an isolated plane-wave pole and call the integral a conversion probability. Finite propagation time, packet preparation and the iteration of already-produced particles must enter a rate or stress ledger.

## 4. Consequence for the research question

The CP169 elastic momentum gap cannot be promoted to an all-channel statement. Slow inelastic scalar modes, if populated in a finite outgoing state, can contribute ordinary positive scalar population stress at late time. Neither the size of that contribution nor its interplay with vacuum–pair coherence, depleted pump, and local interacting stress has been calculated here. The perturbative amplitude does not specify the abundance of a three-quantum configuration in a collapsing star. No sustained defocusing or collapse reversal has been established.

**Replay:** \texttt{OPENBLAS\_NUM\_THREADS=1 python verify.py > replay.json} (NumPy, SymPy); compare \texttt{result.json}. **Next falsifier:** use finite wavepackets or a finite real-time regulator to separate the on-shell iterative channel from nonresonant transfer and test the complete tensor against a coupling-off source. \(\chi\chi\chi\to f\bar f\) also merits a separate spin/phase threshold test.

**Primary context:** [Kamefuchi, O'Raifeartaigh and Salam](https://doi.org/10.1016/0029-5582(61)90056-6) on local field equivalence; [Coleman and Norton](https://doi.org/10.1007/BF02750472) on physical on-shell sequences and singularities; [Quevillon et al.](https://arxiv.org/abs/2112.07645) for axial chiral-rotation caveats beyond the tree model.
