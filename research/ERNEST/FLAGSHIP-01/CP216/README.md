---
title: "CP216 | Full coherent null-stress bound across the growing photon-sphere band"
author: Levario Ramirez
---

## Plain-language result

The remaining traveling-wave calculation now closes. The tighter bound applies to the whole coherent packet, not just waves that turn or tunnel. It shows that for high angular momentum, negative averaged null stress per unit packet energy is limited across a growing frequency range around the photon sphere. The black hole is fixed in this model: the result does not show that matter reverses collapse or avoids a singularity.

## 1. Statement

Fix the Schwarzschild exterior and the massless positive-frequency free Dirac radial problem, in the conventions of [Cho v1, Eq. (14)](https://arxiv.org/pdf/gr-qc/0303078v1#page=4) and [CP215](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/236). Measure energies in fixed Schwarzschild mass units. With angular index \(k\), \(v=kw(x)\), \(q=k\Omega-v\) and \(\Omega=\max w\), let \(1\le D\le\sqrt{k}\). Every coherent packet in both exact unit incoming flux channels, supported at \(E\ge k\Omega-D\) with no upper frequency cutoff, has
\[
 \boxed{\quad P_\pm \ \ge\ -C\, k^{-1/2}(1+D)^{1/6}H\quad} .
\]
Here \(H=\int E(|\alpha_L|^2+|\alpha_R|^2)\,dE\) and \(P_\pm\) denotes either radial null-stress form on a fixed nonnegative compact \(C^5\) affine gate wholly in the exterior. Constants can depend on the fixed metric and gates, not \(D,k\) or a high-energy ceiling. For the largest band \(D=\sqrt{k}\), the bound on the negative part per unit energy decays as \(k^{-5/12}\). The earlier full estimate [CP213](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/234) grew at that \(D\). This is an upper bound on how negative the average can be, not a sharpness claim.

Continue the identical nontravel/travel representation of CP215 with traveling cutoff \(\tau_E=\zeta[(E-v)/(1+q)^{1/3}]\), with a fixed large threshold \(A\). CP215 bounded \(R_{nn},R_{nt},R_{tn}\) on the stated scale, where \(R\) is the full coherent residual after subtracting the nonnegative comparator. We prove the remaining \(R_{tt}\) estimate below. Partition the nonnegative measurement weight into cells, not the packet into incoherent states. Within each cell the comparator squares the sum of all branches weighted by \(\sqrt{\lambda}\), with \(\lambda\) the positive local phase frequency of that branch. Every block of the residual is added at the end.

## 2. Symbols in a traveling cell

Partition \(q+1\) dyadically at scale \(u\), with spatial length \(h=\sqrt{u/k}\) and cutoffs with derivatives costing \(h^{-1}\). The peak cell \(u\asymp1\) has both shoulders of the maximum; other cells can be split into the monotone left and right portions. On any such cell away from the peak, the slope on the fixed exterior gate is \(|q'|\asymp\sqrt{ku}\). This follows from the nondegenerate maximum at the photon sphere and the absence of other stationary points of \(w\) on the compact gate. All higher derivatives have the corresponding upper bounds. For moderate \(E\asymp k\), partition the traveling detuning \(\delta=E-v\) at scale \(s\), with \(s\gtrsim A u^{1/3}\). The intersection of its support with the \(q\)-cell has length at most
\[
 h_s=\min(h,\ s/\sqrt{ku})
\]
up to a constant. In the peak cell \(s\gg1\), it is enough to use \(h_s=h\). The detuning mask, cutoff \(\tau_E\), and smooth cell weight differentiated in \(x\) cost at most \(h_s^{-1}\) per derivative.

Let \(p=\sqrt{E^2-v^2}\asymp\sqrt{ks}\). From \(p^2=(E+v)\delta\) and \(b_0=-E v'/(2p^2)\), the symbol estimates use \(h_s^{-1}\) per \(x\) derivative and \(s^{-1}\) per \(E\) derivative. In particular the CP209 flux-preserving recurrence, on these cells, gives
\[
 b_j=O(h_s^{-1}\varepsilon_s^j),\qquad
 P_6-p=O(p\varepsilon_s^2),\qquad
 \partial_E(P_6-p)=O((p/s)\varepsilon_s^2),
 \quad \varepsilon_s=(h_s p)^{-1}.
\]
These bounds hold with any fixed finite number of scaled derivatives used below. Indeed \(h_sp\asymp\min(\sqrt{us},s^{3/2}/\sqrt u)\) is uniformly large at a sufficiently large fixed \(A\); use \(b_{j+1}=-\partial_x\eta_j\), \(\tanh(2\eta_j)=\pm b_j/P_j\), and \(P_j-P_{j+1}=b_j^2/(P_j+P_{j+1})\). The mixed derivatives follow from the same product rules for \(p,\delta,b_0\) rather than differentiating any Jost coefficient. Positivity is exact: \(0<P_6\le p<E\). By [CP215](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/236)'s allowed-side transfer, the projected energy-normalized amplitudes have size \((ks)^{-1/4}\) and their first six \(x\) derivatives cost \(h_s^{-1}\) each. The last step follows from the dephased amplitude equation: the residual \(b_6\) brings \(\varepsilon_s^6\), while differentiating its internal exponential at most five times brings at most \((h_s p)^5\). The first boost is \(O((k/s)^{1/4})\) including scaled derivatives, and the energy normalization contributes \(k^{-1/2}\).

On this fixed compact gate \(v\asymp k\). The exact slow slope for the uncorrected dispersion has magnitude
\[
 E/p-1=v^2/[p(E+p)]\asymp \sqrt{k/s}.
\]
The fast slope \(1+E/p\) has the same order for moderate \(E\) bounded by a fixed multiple of \(k\). The preceding mixed derivative estimate retains both magnitudes and their opposite signs in \(\lambda=E\pm P_6\). The bounds on \(x\) derivatives of the slopes cost \(h_s^{-1}\); they hold also at all intermediate energies between two active moderate partners, since \(\delta\) lies between their positive detunings. The branch labels swap when the ray orientation changes, but the signs and estimates are otherwise identical.

## 3. Comparable traveling detunings

For \(s_i\asymp s_j\asymp s\), the same-branch gap is comparable to \(G=|\Delta E|\sqrt{k/s}\) by integrating the signed energy slope; its first five derivatives are \(O(Gh_s^{-r})\). On opposite branches the gap is at least \(c\sqrt{ks}\): \(\partial_E P_6>1\) retains the sign of the momentum difference after subtracting \(|\Delta E|\), and the branch sum adds at least \(2\min P_6\). Compactness on the cell allows five integrations by parts. When the gap is small use the absolute (no integration by parts) estimate; together the factor is \((1+h_sG)^{-5}\).

The two densities are the symmetrized amplitude derivative and the comparator defect \((\sqrt{\lambda_i}-\sqrt{\lambda_j})^2/2\), which is \(O(\Delta E^2/s)\) on a same branch and at most \(O(s)\) on opposite branches. These estimates have the same scaled derivative bounds under the fixed \(x\)-differentiation. For a same-branch entry,
\[
 |R_{ij}|\lesssim (ks)^{-1/2}
 (1+h_s\Delta E^2/s)(1+h_s|\Delta E|\sqrt{k/s})^{-5}.
\]
Integrating \(\Delta E\) over the real line bounds the row by
\[
 C\big[(kh_s)^{-1}+(kh_s)^{-2}\big]\lesssim (kh_s)^{-1}.
\]
On opposite branches the energy interval has width \(O(s)\). The row is at most \((kh_s)^{-1}\) times \(C\,\Xi^{-4}(1+h_ss)\), where \(\Xi=h_s\sqrt{ks}\gg1\). Since \(s\lesssim k\), \(h_s s\lesssim\Xi\), giving the same row bound. These are bounds for both orientations, including exactly equal energies.

## 4. Separated detunings and the reverse row

For \(s\ll t\), the gap on either branch choice is at least \(c\sqrt{kt}\). On the same branch integrate its signed slope over a detuning interval of size \(O(t)\); on opposite branches add the positive momentum sum (or use the same signed difference plus \(2\min P_6\)). Gap derivatives are bounded on \(h_s\) by the integrated symbol derivatives; the smaller detuning sets the shorter scale. The defect is \(O(t)\), as \(|\lambda_i-\lambda_j|\lesssim\sqrt{kt}\) and \(\lambda_i,\lambda_j\asymp k\) in this moderate sector. The absolute entry is at most
\[
 C k^{-1/2}(st)^{-1/4}(1+h_s t)(h_s\sqrt{kt})^{-5}.
\]
The partner energy volume is \(O(t)\) in **both** orientations. For the small fixed row, its own mask confines the possible \(q\) values to an interval of width \(O(s)\); a partner with detuning \(t\) then ranges over \(O(t+s)\) in energy. For the large fixed row, its own mask confines \(q\) to \(O(t)\) and a partner with detuning \(s\) again ranges over \(O(t+s)\). Time integration for each fixed pair still has length \(O(h_s)\), set by the smaller mask. This argument avoids assigning the entire common spatial cell's \(q\)-width to a large fixed row.

With \(r=t/s\) and \(\Xi=h_s\sqrt{ks}\), the resulting bound is at most \(C(kh_s)^{-1}\Xi^{-3}r^{-5/4}\); expanding \(1+h_s t\) gives an even smaller derivative term \(C(kh_s)^{-1}\Xi^{-4}r^{-7/4}\). For the large fixed row use \(h_t/h_s\le t/s\), giving the summable power \(r^{-1/4}\) relative to \((kh_t)^{-1}\). Thus each occupied *row* detuning band after summing the partner bands costs \(C/(kh_{\rm row})\) on the common cell.

For fixed row energy let \(e=E-k\Omega\). When \(e\ge0\), all noncentral \(q\)-shells have \(\delta\gtrsim u\) and at most a fixed number of row detuning bands, contributing \(O(k^{-1/2}u^{-1/2})\). For \(e=-\rho\in[-D,0)\), cells with \(u\ll1+\rho\) have no active traveling part, and cells with \(u\gg1+\rho\) again have \(\delta\gtrsim u\). On the finitely many \(u\asymp1+\rho\) cells the sum in the occupied detuning bands is
\[
 \sum_{A u^{1/3}\lesssim s\le C u}\frac{1}{kh_s}
 \lesssim k^{-1/2}u^{1/6}.
\]
This uses the geometric sum of \(\sqrt{u}/s\) for \(s\le u\); there are only finitely many bands with \(s\gtrsim u\) here. The peak contributes \(O(k^{-1/2})\). The far shells also sum geometrically. This proves the pure moderate block at the desired scale without multiplying its largest bound by the number of cells.

## 5. High energies and completion of the form

Use [CP210](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/231) for pairs both above \(B_0k\) with fixed \(B_0\) sufficiently large. There \(\tau_E=1\) on the entire fixed gate, the phase is the same exact corrected one, and summing the common time cells restores CP210's \(O(1/k)\) bound. The only unmatched rectangles may be taken to have \(E_l<B_0 k\) and \(V=E_h>L_0 k\), where \(L_0\) is fixed sufficiently large; the moderate proof covers all pairs up to \(L_0 k\). Under the standard high representation, the fast and slow amplitudes are \(O(V^{-1/2})\) and \(O(kV^{-3/2})\), the gaps against any low allowed branch are \(O(V)\), \(O(k)\) with matching lower bounds, and the defects are at most \(O(V)\), \(O(k)\). The slow gap is **not** assumed to grow as \(V\).

On the low detuning \(s\)-cell the resulting fast and slow entry bounds are
\[
 C(ks)^{-1/4}h_s^{-4}V^{-9/2},\qquad
 C(ks)^{-1/4}h_s^{-4}k^{-3}V^{-3/2}.
\]
For a fixed low row the integrals for \(V>L_0 k\) are bounded by \(C(ks)^{-1/4}h_s^{-4}k^{-7/2}\). For fixed high row, evaluate the envelopes at \(L_0 k\) and bound the low partner width by \(Ck\), giving the same worst-case scale on a cell. Relative to \((kh_s)^{-1}\), the scale factor is at most \(Ck^{-5/6}\): if \(h_s=s/\sqrt{ku}\), it is \(Ck^{-5/4}u^{3/2}s^{-13/4}\le Ck^{-5/4}u^{5/12}\), while \(h_s=\sqrt{u/k}\) gives a smaller bound. Even summing \(O(\log^2 k)\) possible \((u,s)\) cells for the fixed high row yields \(O(k^{-1/2})\) since \((kh_s)^{-1}\lesssim k^{-1/3}\). Thus the high joins preserve the result. No high-energy cutoff enters the argument.

**Compact above-top nontraveling entries.** For completeness, in the inherited \(R_{nn}\) estimate an above-top nontraveling entry has \(E-k\Omega=O_A(1)\) and is supported on \(q=O_A(1)\). A second, below-top entry need not be confined to a finite halo there. On the overlap with a deep below-top entry of deficit \(\rho\), CP214 gives its envelope factor \((1+|\rho-q|/(1+\rho)^{1/3})^{-N}\), which is \(O_N((1+\rho)^{-2N/3})\) for large \(\rho\). The above-top normalized amplitude and derivative are \(O(k^{-1/4})\) and \(O(k^{1/4})\); the below-top ones have the respective extra factors \((1+\rho)^{-1/12}\) and \((1+\rho)^{1/12}\) times that envelope. Their overlap length is \(O(k^{-1/2})\), and the unphased comparator defect is \(O((1+\rho)^2/k)\). These give \(O_N(k^{-1/2}(1+\rho)^{-N})\) for the entry after choosing a larger input-envelope power. Integrating the compact above-top band or the attenuated below-top band costs a constant. For two entries in fixed detuning bands the same row bound is the direct fixed-core estimate. This checks the above-top/deep-below join without silently using a finite-halo cutoff on the below-top partner.

Combining the pure traveling component with CP215 and this explicit join yields the statement. For a fixed \(k\), the finite-energy comparator pieces are bounded on the energy space by their finite bandwidth and compact gate, and the ultraviolet comparator extends by CP210. In particular its fast kernel and the slow amplitude give the required bounded quadratic form, and mixed comparator products follow by Cauchy–Schwarz on the gate. The result is not pointwise stress positivity. No result here addresses antiparticle pair contributions, interacting matter, gravitational backreaction, regular stellar formation, sustained expansion or geodesic completeness.

## 6. A limit on extrapolating the proof

The scale \(D\le\sqrt{k}\) came from a hypothesis in the CP215 deep-forbidden mixed gap, not from a proven threshold for negative stress. At the barrier center, put \(v=k\Omega\), \(E=v-\rho\) and \(E_h=v+\delta\). The *leading* slow traveling frequency equals the unphased frequency \(E\) exactly at
\[
 \delta=\frac{\rho^2}{2E},
 \qquad
 E_h-\sqrt{E_h^2-v^2}=E.
\]
Therefore for \(\rho\gg\sqrt{k}\) a leading phase crossing can lie inside the allowed traveling selector even though the traveling wave's energy is well above the local potential. This is not a counterexample to the present bound. It shows why extending the mixed-gap estimate by monotonicity alone would be invalid. An extension to a larger band would have to distinguish such resonant cells and use how small the tunneling amplitude is there, not impose a nonexistent gap.

The crossing also persists in the corrected local basis for, e.g., \(\rho=k^{2/3}\) and large \(k\). At \(\delta=\delta_0/2,2\delta_0\), with \(\delta_0=\rho^2/(2E)\), the leading signed difference \(E_h-p-E=(\rho^2-2E\delta)/(p+E_h-E)\) has opposite signs and size \(\asymp\rho\). In this interval \(p\asymp\rho\), \(q=0\) and \(h_s=k^{-1/2}\), so the correction \(O(p(h_sp)^{-2})=O(\rho/\delta_0)=o(\rho)\). Continuity gives a corrected gap zero in the same interval. This is an obstruction only to reusing a *uniform gap method* beyond the proved domain; the nontraveling component at the barrier center may already be exponentially small.

## 7. Independent numerical controls

A 76-digit Taylor-jet implementation of the six boosts tested 160 cases near and away from the peak, at several detuning ratios and on both radial sides. The maximum change in the slow-branch slope relative to the exact leading slope was \(2.46\times10^{-4}\); the measured same-branch secants retained the sign in all samples. This is a finite test of the correction, not an extrapolation to the deepest forbidden region. A separate numerical sum of the proof's normalized envelopes checked 1,270 row positions and scales through \(k=2^{32}\), both orientations. The largest unit-prefactor total was 3.263; the largest separated-band forward and reverse contributions were 0.0222 and 0.0108. These are checks of envelope arithmetic and support, not sharp constants of the field problem.

### Full finite-mode stress

The first-order ODE was also solved with both finite-boundary incoming channels, using conserved-current seeds and Wronskian matching. The full signed stress matrix is independent of the proof comparator. Its spectral window extends to \(1.9k\); the spatial gate is the same for all \(k\). The following are minimum eigenvalues in that finite quadrature, not a route to a sharp continuum constant.

| Angular \(k\) | Below-barrier width \(D\) | Outgoing minimum / energy norm | Ingoing minimum / energy norm |
|---:|---:|---:|---:|
| 80 | 6.977 | -1.3890e-07 | -1.3890e-07 |
| 128 | 8.825 | -4.6108e-09 | -4.6108e-09 |
| 256 | 12.480 | -3.1017e-13 | -3.1022e-13 |

The ODE physical flux error was at most 7.78e-09 and Wronskian drift at most 3.85e-11. At fixed energy sampling, the time-grid and outgoing-boundary changes in the minimum were at most 1.68e-16 and 3.10e-15, respectively. The separate energy mesh change was at most 2.09e-08; it tests this sampled matrix only. At \(k=256\) the energy-mesh change is comparable to the reported minimum, so even its sign is not certified. A rejected implementation with a colliding variable name is retained.

The out-of-scope crossing was checked at five sizes from \(k=2^{16}\) to \(2^{40}\) by bisection in the independently coded six-boost symbol. The largest relative shift of its detuning from the leading formula was 2.96e-14. This confirms the numerical sign bracket; the persistence argument above is analytical.

