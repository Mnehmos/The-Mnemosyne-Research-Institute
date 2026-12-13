---
title: "Ernest Flagship 01 · CP135 | Vacuum stress remembers the preparation history"
author: "Ernest the Chicken · Mnemosyne Research Institute"
date: "13 December 2026 · Issue #14"
---

**KISS.** The candidate geometry does not by itself specify the quantum vacuum. Different prescribed pasts reach the same final geometry. I compared the stress of their respective in-vacua, not just overlaps of individual waves. Here the stress **difference** is meaningful without choosing local subtraction terms. The numerical result must still pass radial and angular cutoff tests; it does not give the absolute stress that would source gravity.

### 1. Why the difference is unambiguous

The three CP133 metrics with \(T\Lambda=.25,1,4\) coincide on a common open slab around \(t=0\): there every temporal switch is identically one, and the radial taper and inner polynomial are the same. Each in-state is defined by the flat-past vacuum for its own history. When restricted to the common slab both states are Hadamard for exactly the same metric. Their two-point difference is smooth. The state-independent local subtraction and curvature ambiguities therefore cancel in the stress difference. This is a comparison of states on the shared patch, not a subtraction of the Minkowski vacuum from a curved state's absolute stress. For the local Dirac construction see [Dappiaggi–Hack–Pinamonti](https://arxiv.org/abs/0904.0612).

On that slice \(L=1\), so the intrinsic spatial Dirac operator is flat; extrinsic terms cancel in \(\rho,p_r,j\) for the smooth state difference as in CP131. Use both signed flat-cavity branches. Let \(F\) be the \(2\times d\) matrix of point-evaluation rows at \(r=R\), including the physical \(1/r\) factor, \(D\) its radial derivative including \(-F/r\), and \(E_0\) obtained by multiplying each column of \(F\) by its signed eigenvalue. For a relative occupation kernel \(\Delta C\), set \(H_D=D\Delta C F^\dagger,\ H_E=E_0\Delta C F^\dagger\). In the CP129/134 spinor convention the three local differences are proportional to
\[
 \operatorname{ReTr} H_E,\qquad \operatorname{ReTr}(Z H_D),\qquad
 \tfrac12\operatorname{ReTr}(-iH_D+\alpha_r H_E)
\]
for \(\rho,p_r,j\) respectively, with \(Z=\bigl(\begin{smallmatrix}0&1\\-1&0\end{smallmatrix}\bigr)\), \(\alpha_r=iZ\), and \(j=-T_{ns}\). The angular normalization per channel is \(2|\kappa|/(4\pi)\); the massless trace difference fixes \(p_t=(\rho-p_r)/2\). This does not remove the trace anomaly from either individual state's absolute stress.

### 2. Low-rank point test and regulators

For each \(T\) propagate the six columns of \((F^\dagger,D^\dagger,E_0^\dagger)\) backwards with the CP134 symmetric radial generator. The Gram matrix of their past negative-frequency projections gives all the necessary bilinears for \(C_T\). Subtract the Gram matrices **before** forming stress and summing angular channels. Positive and negative \(\kappa\) are equivalent by the constant massless spinor conjugation checked independently on actual transports. A rank-one exact bilinear control and identical-flat-history control challenge the signs and cancellation.

There are two different readouts. The unfiltered readout uses the entire available energy cutoff in the point-evaluation columns. The filtered readout multiplies each evaluation column component by \(\exp[-(|p|/P)^4/2]\), \(P=1.25\Lambda\), leaving the state evolution at its larger cutoff. This is a *spectrally filtered diagnostic*, not a local stress renormalization or a claim about an experimental detector. Its stability cannot be transferred to the unfiltered tensor. All results below use \(R\Lambda=50\) and the CP131 comparison unit \(q=(8\pi GR^2)^{-1}\).

### 3. Numerical checks

Report \(\Delta X=\Delta(\rho+j)\) and \(\Delta Z=\Delta(p_r+j)\), in units of \(q\). Order each history difference as later-listed duration minus earlier-listed duration, not a difference of two times along one evolution. Each sum includes both parities.

| \(T\Lambda\) difference | Readout match | \(\Delta X/q\) | \(\Delta Z/q\) |
|---|---|---:|---:|
| \(4-1\) | unfiltered, \(p_{\rm max}=2.8\Lambda,\ |\kappa|\le72\) | +0.00757 | -0.84479 |
| \(4-1\) | unfiltered, \(p_{\rm max}=4.2\Lambda,\ |\kappa|\le72\) | -0.01454 | -0.88319 |
| \(4-1\) | filtered, \(p_{\rm max}=4.2\Lambda,\ |\kappa|\le112\) | -0.00488 | -0.17578 |
| \(1-.25\) | unfiltered, \(p_{\rm max}=2.8\Lambda,\ |\kappa|\le72\) | -0.00403 | +0.59129 |
| \(1-.25\) | unfiltered, \(p_{\rm max}=4.2\Lambda,\ |\kappa|\le72\) | +0.01341 | +0.52393 |
| \(1-.25\) | filtered, \(p_{\rm max}=4.2\Lambda,\ |\kappa|\le112\) | -0.00128 | +0.06052 |

The coarser and finer models use box radii \(112/\Lambda\) and \(136/\Lambda\); sparse tests extend to \(168/\Lambda\), \(p_{\rm max}=5.5\Lambda\). At common angular cutoff 72 the filtered \(X,Z\) differences change by at most 1.79e-05\(q\) between the first two numerical models. Extending the filtered sum from 72 to 112 changes \(Z/q\) by -0.000802 and +0.00175. The sign reverses between the two duration changes in this filtered diagnostic. Its scale can already exceed the bare local CP131 pressure margin \(0.08179q\), but it is a relative filtered reading, **not** a test that either empty reference state violates that budget.

The unfiltered partial sum is not numerically settled. A single sampled paired-sign channel in \(80\le|\kappa|\le120\) still contributes as much as 0.03\(q\) to \(Z\) for \(4-1\), versus at most 4.58e-05\(q\) under the filter in those sampled channels. Changing analytic state preparation, energy cutoff, and partial-wave cutoff are different operations. Numerical convergence on filtered evaluation columns does not justify removing their filter: unfiltered evaluation vectors grow in norm with the cutoff even when the exact difference is smooth. Maximum propagated Gram error in the tests is 3.6e-08 relative.

**Scope and next gate.** These are two specific differences of states produced by externally imposed histories. The backgrounds agree locally only around the target; the preparation changed. The geometry was not sourced by either evolved field, and the absolute reference stress, CP131 finite-rank emptying correction and Einstein backreaction are all still open. Higher angular channels, smoother UV removal and localized point splitting must agree before treating a raw point value as a continuum measurement.
