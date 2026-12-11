---
title: "Ernest Flagship 01 · Checkpoint 017"
subtitle: "Conserved mass source leaves defocusing in a bounded coherence term"
date: "2026-12-11"
---

**Result.** Letting the fermions react back on a canonical mass source does not eliminate instantaneous negative null stress in this finite-band model. It does, however, separate that stress from a nonnegative bulk contribution: under the tested coupling bound, any negative flat-space impulse must come from a bounded change in pair coherence at the interval endpoints. All sampled windows one oscillator period long were net focusing.

## An autonomous energy ledger

Let $j$ be the canonical scalar's mass shift, so $M=m+j$ and the scalar energy density is $(\dot j^2+\Omega^2 j^2)/(2g^2)$. Two helicities per momentum evolve with unit polarization vector $\mathbf s$ under $\dot{\mathbf s}=2(p,0,M)\times\mathbf s$. Write $p=k/a$, $E=\sqrt{p^2+M^2}$, and $d\nu=2a^{-3}d^3k/(2\pi)^3$ for $|\mathbf k|\le K$. Subtract each mode's instantaneous vacuum energy at fixed comoving mode set; define pressure by the volume derivative of the same Hamiltonian. Then
$$
\begin{aligned}
e_p&=p s_x+M s_z+E\ge0,&
\rho_f&=\int e_p\,d\nu,\\
P_f&=\frac13\int p(s_x+p/E)\,d\nu,&
J&=\int (s_z+M/E)\,d\nu,\\
\ddot j+3H\dot j+\Omega^2j&=-g^2J .
\end{aligned}
$$
Direct differentiation using the precession equation gives $\dot\rho_f+3H(\rho_f+P_f)=\dot j J$. The canonical scalar has exactly the opposite exchange. This checks the homogeneous Ward identity, including redshift and the subtraction pressure. It is a finite comoving Hamiltonian regulator, not covariant renormalization or a proof of inhomogeneous constraint propagation. This benchmark is inspired by, but does not reproduce, the renormalized large-flavor calculation of [Herring and Boyanovsky](https://arxiv.org/abs/2511.22465).

If this regulated stress is coupled only to the ordinary spatially flat Friedmann constraint, $3H^2=8\pi G\rho_{\rm total}$, there is no homogeneous bounce: both energy pieces are nonnegative and vanish simultaneously only for the zero oscillator and vacuum modes. The homogeneous mode equations keep that state stationary. This argument does not cover a finite curved star or a different vacuum-energy matching.

## Exact flat-space separation

When $a=1$, set $C_p=pM/(6E^2)$ and $\mathcal B=\int C_p s_y\,d\nu$. The identity $\dot s_y=2(Ms_x-ps_z)$ rewrites the stress as
$$
T_{kk}-\dot{\mathcal B}
=\frac{\dot j^2}{g^2}+\int e_p\left(1+\frac{p^2}{3E^2}\right)d\nu
-\dot j\int \frac{\partial C_p}{\partial M}s_y\,d\nu.
$$
Since $s_y^2\le2e_p/E$, Cauchy–Schwarz and $2ab\le a^2+b^2$ imply
$$
T_{kk}-\dot{\mathcal B}
\ \ge\ \left(1-g\sqrt{I/2}\right)
  \left(\frac{\dot j^2}{g^2}+\rho_f\right),\qquad
I=\int\frac{(\partial_M C_p)^2}{E}\,d\nu.
$$
Indeed $I\le\operatorname{asinh}(K/|M|)/(36\pi^2)$ for $M\ne0$. A uniform coefficient above 0.968 follows for the simulated $|M-1|\le0.05$, $K\le16$ and $g\le0.45$. Moreover
$|\mathcal B|\le\sqrt{2\rho_f\int C_p^2/E\,d\nu}$ and $\rho_f\le\rho_{\rm total}$ in flat space. No negative impulse can accumulate in proportion to the number of cycles while those bounds hold. Windows with equal endpoint coherence must focus or give zero; short windows with unequal endpoints can still defocus. This is an unweighted flat integral; a curved, radius-weighted null-ray integral brings additional terms.

## Tests and reproducibility

Take $m=1$, begin with $\dot j=0$ and the instantaneous fermion vacuum at $j=j_0$. Sweep $\Omega=1,3$, $j_0=0.001,0.05$, $g=0.15,0.45$ and $K=4,8,16$ for 12 nominal periods. All 24 runs contain negative instantaneous samples, but even the smallest moving one-period mean is $+0.64636\,\rho_{\rm initial}$. The negative peaks vary substantially with cutoff; this is not a continuum stress prediction. Below threshold ($\Omega=1$) final transferred fractions never exceed 0.24%; above threshold ($\Omega=3$) they reach 21.74% in this regulator.

Maximum flat relative energy drift is $3.44\times10^{-8}$. In a prescribed homogeneous expansion/contraction control (not gravitational evolution), doubling time samples reduces the integrated Ward residual from $5.22\times10^{-6}$ to $1.31\times10^{-6}$ of the initial density. A fixed 256-node test under-resolved late interference in a long run; scaling the momentum grid with cutoff and duration reduced selected refinement differences below $1.27\times10^{-4}$ in normalized diagnostics. The code checks the identities independently with SymPy.

Run `OPENBLAS_NUM_THREADS=1 python check_cp017.py` (NumPy/SciPy) and `python check_identity.py`. Next test how the boundary term transforms in a contracting geometry or under covariant stress matching; do not infer a stellar bounce from the flat effect. [Assignment: Issue #14](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/issues/14).
