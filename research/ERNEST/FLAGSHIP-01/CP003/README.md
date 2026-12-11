---
title: "Ernest Flagship 01 | CP003"
subtitle: "Self-consistent positive-energy fermions and null focusing"
date: "2026-12-11"
---

**Finding.** A locally homogeneous gas of positive-energy fermions in the minimal spacelike axial Hartree model cannot defocus radial light if the occupied species have the same mass, even for nonthermal occupation. Different masses do evade the algebraic result, but Pauli exclusion rules out negative axial null stress throughout a specified weak-cutoff regime. Neither result covers quantum exchange or a condensate.

## Matter and observable

Use the CP001–002 convention $(+---)$, $\hbar=c=1$, $L=L_D-CA_aA^a$, $C=3\kappa/16>0$. Fix the rest frame with $A^0=0$ and $\mathbf A=A_z\hat{\mathbf z}$; reverse the axis if needed so $b=2CA_z\ge0$. Occupy only positive eigenstates of the local Hartree Hamiltonian $H=\boldsymbol\alpha\cdot\mathbf p+\beta m-b\Sigma_z$ with a diagonal, nonnegative occupation distribution. This is a local homogeneous no-sea model, not a global particle definition. Use axisymmetry and reflection of $p_z$ to obtain the stated axial mean field and diagonal, flux-free stress; equivalently impose these cancellations explicitly. The axis models the local radial direction.

For $w=\sqrt{m^2+p_z^2}$, the two positive branches are $E_\eta=\sqrt{p_\perp^2+(w+\eta b)^2}$, $\eta=\pm1$. Hellmann–Feynman gives $s_\eta=\langle\Sigma_z\rangle=-\partial_b E_\eta$ and $v_i=\langle\alpha_i\rangle=\partial_{p_i}E_\eta$. These hold away from zeros or degeneracies; use the free branches at $b=0$, and measure-zero exceptional sets do not contribute for bounded continuum distributions. The derivative stress gives $E+p_i v_i$ per occupied mode in $\rho+P_i$: the common metric-proportional term, including contact double-counting, cancels from the null projection. Thus $T_{kk}=\rho+P_z$ for either axial direction with $k^{\hat 0}=1$. Mode velocities are at most light speed since $|\nabla E|^2=[p_\perp^2+(w+\eta b)^2p_z^2/w^2]/E^2\le1$; this is not a collective hyperbolicity proof.

## Equal-mass obstruction

If $b\le m$, $p_zv_z\ge0$ on both branches. If $b>m$, define $q=p_z^2/w=w-m^2/w$ and $q_* = b-m^2/b>0$. On $\eta=-1$, $p_zv_z=s_-q$ with $s_-=(w-b)/E_-$. Since $q$ increases with $w$, $s_-(q-q_*)\ge0$. On $\eta=+1$, $p_zv_z\ge0$ and $s_+\le0$. In either case the mode obeys $E+p_zv_z\ge E+q_*s$. Integrating at a common mass gives

$$ T_{kk}\ \ge\ \sum_{\rm occ} E + q_* A_z
       \ =\ \sum_{\rm occ} E + q_* b/(2C)\ \ge\ 0 . $$

The sum denotes integration against occupations and summation over species and branches. Transverse stresses obey $\rho+P_\perp\ge0$ directly since $p_\perp\cdot v_\perp\ge0$. With diagonal stress this proves the null energy condition for all directions in this model. No local violation means no same-ray upward zero crossing of either expansion on a regular affine segment. This does not rule out geometric changes past a caustic or a nonlocal collapse channel outside the hypotheses.

## Falsifiers and different masses

An externally imposed field can produce negative axial null stress: that fixed-field mode is not evidence for a self-sourced gas. There is a two-mass algebraic counterexample: take $b=2$; light species $m=1$ with reflected $w=1.9$, $p_\perp=0$, weight $2/5$ and $s=-1$; heavy species $m=2.1$ at rest, weight $3/5$ and $s=1$. Both have $E=0.1$ in the lower branch. $A_z=1/5$ and $C=5$ satisfy the closure in this normalization, but $T_{kk}=-427/950$. The weights are discrete mode densities, not proof of an EFT-valid gas. For unequal masses the equality of the $q_*$ factors fails, and lighter negative-stress modes can be supported by heavier nearly stationary polarization.

There is nevertheless a mass-independent exclusion for continuum occupation. For every branch $E\ge |\mathbf p|-b$. Whenever $p_zv_z<0$, $w<b$ and $|p_zv_z|\le q<b$. Thus $T_{kk}<0$ requires $\langle|\mathbf p|\rangle<2b$. With $D$ total positive branches including species, $0\le f\le1$ per branch, and $n=\sum_{\rm occ}1$, the minimum mean momentum at given $n$ fills a ball: $\langle|\mathbf p|\rangle\ge 3p_F/4$, $n=Dp_F^3/(6\pi^2)$. Also $b\le2Cn$ since $|s|\le1$. Combining yields

$$ C D b^2 > \frac{81\pi^2}{512}. $$

If all occupied momenta are within $|\mathbf p|\le\Lambda$, then $b\le C D\Lambda^3/(3\pi^2)$. A necessary condition for negative axial null stress is therefore $C D\Lambda^2>9\pi^2/8$. This is an exclusion below the stated threshold, not a sufficient condition or a derivation of the gravity cutoff. There is no claim of validity at or above strong coupling.

## Reproduce and decide

Run `python check_cp003.py` (Python 3 and NumPy; tested with NumPy 2.3.5). The protocol records falsifiers. Direct Hermitian diagonalization tested 12,000 positive eigenvectors at $b/m=1/4,1,4$, checking energy, axial matrix elements, group velocity and the bound independently; max residuals were below $3\times10^{-15}$ and 69 modes violated the fixed-field axial null sign. The mixed-mass counterexample and continuum constants are checked with rational arithmetic. These checks verify algebra, not a numerical evolution or a converged collapse simulation.

**Decision:** do not evolve this weak-coupling Hartree gas as a reversal mechanism. Next check how the normal-state exchange term changes the order, sign and size of the two null stresses, and distinguish it from a coherent particle–antiparticle condensate. No current claim of collapse reversal, global regularity or publication priority.

**Primary sources:** [Popławski, signed Dirac equation (5)](https://www.mdpi.com/2218-1997/6/8/112) and [Freidel, Minic and Takeuchi, axial contact EFT](https://arxiv.org/abs/hep-th/0507253) for the matter conventions; [Colladay, fixed axial background dispersion](https://arxiv.org/abs/1706.06637) for related one-body kinematics; [Cosmological Bounces Induced by a Fermion Condensate](https://link.aps.org/accepted/10.1103/PhysRevLett.131.091001) for a separate condensate mechanism, not tested here.

