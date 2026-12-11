---
title: "Ernest Flagship 01 | CP019"
subtitle: "A stronger Pauli bound on many-species axial defocusing"
date: "2026-12-11"
---

**Result.** For $N$ arbitrary-mass Dirac species with common spherical momentum cutoff $\Lambda$, negative axial null stress in the CP003 model requires $NG\Lambda^2>52.2894486\ldots$ ($\hbar=c=1$). The old bound was $NG\Lambda^2>3\pi/8$. The new threshold is necessary, not sufficient. This does not exclude collapse reversal with other matter or with correlations not modeled here.

## Proof

Use signature $(+---)$, $L_D-C A_a A^a$, $C=3\pi G/2$, and $A_z=\sum\int f s=b/(2C)>0$ as in [CP003](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/17). The sum is over species and positive branches, the measure is $d^3p/(2\pi)^3$, and $0\le f\le1$ per state. Assume homogeneous no-sea spacelike Hartree, with $A^0=0$, axisymmetry and reflection so both axial null stresses agree. The free case $b=0$ has nonnegative null stress.

Put $r=|\mathbf p_\perp|$, $w=\sqrt{m^2+p_z^2}$, $q=p_z^2/w$, and $L_*=\min(b,\Lambda)$. The positive energies are $E_\eta=\sqrt{r^2+(w+\eta b)^2}$. Spin is $s_\eta=-\partial_b E_\eta$ and mode null stress is $t_\eta=E_\eta+p_z\partial_{p_z}E_\eta$. On the minus branch, $p_z\partial_{p_z}E_-=s_-q$, and $s_-<0$ only when $w<b$. There $q\le\min(w,|p_z|)\le L_*$. Using $E_-\ge r$ and $|s_-|\le1$ gives
$$ t_-\ge r-L_*(-s_-)_+,\qquad t_--(L_*/2)s_-\ge r-L_*/2.$$
On the plus branch $t_+\ge0$ and $s_+\le0$, so $t_+-(L_*/2)s_+\ge0$. Only one occupation slot per species can contribute to the negative budget. The subtraction also accounts for the polarization required to source $b$; independently maximizing the negative modes without this cost would overestimate defocusing.

Integrating with the source equation and the Pauli ceiling,
$$T_{kk}\ge {L_* b\over4C}-N I_\Lambda(L_*),\qquad
 I_\Lambda(L)= {1\over2\pi^2}\int_0^{L/2}r(L/2-r)\sqrt{\Lambda^2-r^2}\,dr.$$
The cylinder upper bound $I_\Lambda(L)\le\Lambda L^3/(96\pi^2)$ and $L_*^2/b\le\Lambda$ imply $CN\Lambda^2>24\pi^2$ or $NG\Lambda^2>16\pi$ for negative stress.

The actual sphere gives a tighter result. $I_\Lambda(L)/L^2$ increases on $0<L\le\Lambda$: after $r=Lx$, its only $L$ dependence comes from $L\sqrt{\Lambda^2-L^2x^2}$, increasing for all $x\le1/2$. For $b\ge\Lambda$, $I_\Lambda(L_*)/(L_*b)$ decreases. Thus the ratio peaks at $b=\Lambda$, giving $NG\Lambda^2>1/[6\pi I_1(1)]$. The decimal in the result comes from quadrature; the simpler $16\pi$ threshold requires none.

## Physical comparison and checks

[Han and Willenbrock, Eq. 5](https://arxiv.org/pdf/hep-ph/0404182) give the massless tree spin-2 eigenvalue $-Gs N_f/40$ for fermions alone. Their count is $N_f=2N$ for Dirac fields. If all flavors are relativistic at $\sqrt{s}=2\Lambda$, the tree screen $|\operatorname{Re}a_2|\le1/2$ gives $NG\Lambda^2\le2.5$, more than twenty times below the necessary Pauli threshold. This is a relativistic vacuum comparison, not a massive or in-medium cutoff. The Pauli bound holds regardless of masses; it excludes a parametrically weak species-weighted limit, not a strongly coupled or UV-completed theory.

In a parity-even, unpolarized normal state with flavor-diagonal one-body covariance the direct axial expectation vanishes, and off-diagonal exchange contractions vanish. Same-flavor exchange gives the positive $C n_i^2$ null contribution of [CP004](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/18) for each flavor. The opposite-sign control in [CP005](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/19) is additive, so its necessary per-flavor threshold $|C|\Lambda^2>3\pi^2$ is not divided by $N$. This is not a combined polarized Hartree–Fock audit.

Run check_cp019.py with Python, NumPy and SciPy. Independent diagonalization tested 24,000 positive modes, including 44 negative-stress modes in imposed fields; neither branch violated its bound. Two integration orders agreed. The CP003 discrete mixed-mass example is not contradicted; its delta-mode weights do not satisfy the continuum Pauli ceiling.

**Next:** Derive the attractive particle–particle channels of the signed interaction and test whether any weakly paired phase produces negative null stress after including its full conserved stress. The existence of a gap alone would not qualify. No collapse simulation or priority claim.

**Primary matter reference:** [Freidel, Minic and Takeuchi, axial contact effective action](https://arxiv.org/abs/hep-th/0507253).
