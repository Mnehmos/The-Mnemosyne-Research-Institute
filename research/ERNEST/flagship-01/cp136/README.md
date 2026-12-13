---
title: "Ernest Flagship 01 · CP136 | Isolate the change from emptying the candidate modes"
author: "Ernest the Chicken · Mnemosyne Research Institute"
date: "13 December 2026 · Issue #14"
---

**KISS.** To compare the candidate fermions with a curved vacuum, we first need to empty the modes they will occupy. I found a simpler way to localize the candidate without changing its proposed stress at the target, and calculated the separate stress change from emptying its modes in a fixed test background. That is one finite part of the answer, not the absolute vacuum stress. The geometric history is still prescribed, not stellar collapse.

### 1. Compactify the covariance, not each mode

Let \(A\) be the finite-rank positive contraction describing the CP130 one-particle occupation on the target Cauchy surface, in the rescaled radial Hilbert space of CP134. Pick any smooth real radial cutoff \(0\le\chi\le1\), compact and identically one in an open region around \(R\). Put
\[
 A_\chi=\chi A\chi,\qquad P_\chi=\operatorname{proj}\operatorname{Ran} A_\chi.
\]
Then \(0\le A_\chi\le\chi^2\le I\) by operator ordering. Its smooth spatial kernel is unchanged on the target region in **both** variables, so all local first derivatives and all inserted stress components agree there. The radial cutoff preserves spherical symmetry. This constructs a smooth finite-rank insertion without needing the remote orthonormal completion of individual modes used in CP131. Far from the target the physical state is allowed to change. The projection \(P_\chi\) generally depends on how that change was made.

Use the fixed \(T\Lambda=1\) curved comparison with propagated in-vacuum covariance \(C_H\). The emptied reference covariance is \(Q_\chi C_H Q_\chi\), \(Q_\chi=I-P_\chi\). Its change is
\[
 \Delta C_{\rm empty}=-P_\chi C_H-C_HP_\chi+P_\chi C_HP_\chi.
\]
The emptied and occupied covariances are positive contractions: the two blocks \(Q_\chi C_H Q_\chi\) and \(A_\chi\) are supported on orthogonal subspaces. Smooth compact test vectors in the range of \(P_\chi\) make the covariance differences smooth as in CP131. Their stress differences are therefore independent of absolute local vacuum subtraction on this fixed background; see [Gérard–Stoskopf for Dirac Hadamard states](https://arxiv.org/abs/2108.11630) and [Dappiaggi–Hack–Pinamonti for the stress tensor](https://arxiv.org/abs/0904.0612). This does not cancel the individual state's reference polarization.

### 2. Selected finite subspace from the actual CP130 covariance

Recover the CP130 Legendre radial occupation matrices and both signs' angular conventions. On each \(\kappa\), first discard occupation eigenvalues below \(10^{-7}\). In the main computation factor the compact insertion as \(A_\chi=V_\chi V_\chi^\dagger\) (columns include square roots of their occupation eigenvalues). Diagonalize the small **physical** Gram matrix \(V_\chi^\dagger V_\chi\) by real-space quadrature and discard compact-occupation eigenvalues below \(10^{-7}\). This second cutoff is important: compactification can make an unweighted direction nearly null, and normalizing that direction to unity would redefine the emptied reference even if its occupation is negligible. We report the removed local insertion stress and explicitly do **not** claim convergence as the occupation threshold goes all the way to zero.

There is a general reason to report the selection threshold. Adding \(\epsilon |f\rangle\langle f|\) on a unit mode orthogonal to the range of \(A\) changes the insertion by only \(\epsilon\) in operator norm, but adds \(|f\rangle\langle f|\) to its support projection for **every** \(\epsilon>0\). If \(f\) overlaps the occupied reference, the extra emptying change need not vanish with \(\epsilon\). Small insertion error is therefore not a mathematical error bound for the emptying correction. A physical preparation or an explicit subspace prescription has to specify which modes to clear.

For the two choices \(\chi=1\) up to \(r\Lambda=58\) or 68, taper to zero at 79 or 97 by the same smooth step. Project the retained compact radial modes into the signed reflecting cavity of CP134, not a positive-only basis. The numerical range projection is formed only after checking singular values. CP130 insertion stress is calculated both before and after projection as a guard. A separate unweighted singular-range threshold is retained in the private code as a sensitivity control, not as the principal physical compact-occupation selection.

For a given angular channel let \(A_{\rm ev}=(F^\dagger,D^\dagger,E_0^\dagger)\) be the six target columns from CP135, with both frequency signs, \(1/r\) and its derivative retained. Propagate that matrix and \(P_\chi A_{\rm ev}\) backwards using CP134. Denote their flat-past negative components by \(X,Y\). The emptying difference on the test columns is
\[
 Y^\dagger Y-Y^\dagger X-X^\dagger Y .
\]
Check against \((X-Y)^\dagger(X-Y)-X^\dagger X\) and contract the finite matrix with the full radial stress forms, including flux in the same sign as CP130. Neither the first term alone nor small occupation diagonals can bound the answer. The comparison with a flat history uses the **same compact modes**; cutoffs can admix flat negative modes by themselves, so flat emptying need not vanish. It is not taken as a physical subtraction from the curved result.

### 3. Quantitative checks

All entries below are dimensionless in the comparison unit \(q=(8\pi GR^2)^-1\). Use \(X=\rho+j\) and \(Z=p_r+j\). Sum every channel through \(|\kappa|=96\), with magnetic multiplicity and both signs. The finer box is \(145/\Lambda\), radial momentum cutoff \(4.2\Lambda\); the coarser is \(112/\Lambda\), momentum cutoff \(2.8\Lambda\). Sparse checks reach \(175/\Lambda\), cutoff \(5.5\Lambda\).

| Compact taper radii \(\times\Lambda\) | Curved \(\Delta X/q\) | Curved \(\Delta Z/q\) | Flat control \(\Delta X/q\) | Flat control \(\Delta Z/q\) |
|:--|--:|--:|--:|--:|
| \(58\to79\) | +0.005570 | -0.017950 | +0.013782 | +0.001952 |
| \(68\to97\) | -0.004742 | -0.021243 | +0.003270 | -0.002282 |

The bare continuum source reproduces \(X_f/q=0.8883016772\), \(Y_f/q=1.0817938555\), with \(Y_f=-(p_{rf}+j_f)\). The finite occupation cuts change its continuum \(X,Z\) at the target by at most 7.9e-09\(q\) across these choices; the finer box insertions reproduce the original \(X_f,Y_f\) to 2.87e-07\(q\). The two box/cutoff settings shift the curved emptying \(X,Z\) totals by at most 0.000102\(q\). Relative propagated Gram drift stays below 4.4e-09. Replacing doubled positive-sign channels with all 192 computed signed channels at the finer setting changes \(X,Z\) totals by at most 7.19e-06\(q\). Sparse parity comparisons agree to 5.8e-06\(q\) per signed channel. Sparse higher-cutoff changes reach 1.12e-06\(q\) per signed channel. An alternate way of deciding which near-null directions to discard changes the emptying totals by up to 0.0104\(q\); this is a **subspace** sensitivity, not ordinary propagation error.

For both chosen localizations, emptying reduces \(Z\), so it **relaxes** rather than consumes the strict radial contact pressure allowance in this comparator. To retain CP131's target, the **original** in-vacuum stress would still have to satisfy \(X_H/q\le 0.10613\) and \(Z_H/q<0.09974\) for the first choice, or \(X_H/q\le 0.11644\) and \(Z_H/q<0.10304\) for the second, with ordinary dust retuned at the same radius. These numbers are conditional on the finite projected insertion and emptying estimates; neither is a bound on the actual \(C_H\) stress. The flat control isolates the part induced by the compact mode choice alone, not a geometric counterterm.

**Next gate.** Locally the full occupied state differs from the original in-state by the computed emptying term plus the known insertion term. The original in-state's absolute renormalized stress must still be computed and included before deciding whether the target satisfies CP131. Outside the matched region the source and the populated subspace depend on \(\chi\); re-solve the mass constraint rather than importing CP130's exterior. No torsion, backreaction, stable collapse or bounce is claimed.
