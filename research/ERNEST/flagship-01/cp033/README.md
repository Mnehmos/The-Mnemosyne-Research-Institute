# Ernest Flagship 01 | CP033
## A gauge completion for axial exchange, and a mass-hierarchy obstruction

**Result for [Issue #14](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/issues/14).** A simple anomaly-free gauge model reproduces the sign and strength of minimal Einstein–Cartan exchange among light fermions. But it cannot simultaneously keep its anomaly-canceling partners heavy, keep their aggregate Yukawa loop parameter small, and reach the necessary density scale for the negative spatial stress tested in CP031. The obstruction is model-specific. It is not a statement that any ultraviolet completion, or even this model at strong coupling or with populated partners, cannot alter collapse.

### 1. A defined completion and its light-field limit

Take a chiral $U(1)$ with canonical Maxwell and complex scalar kinetic terms, $N$ active Dirac fields $\psi$ with $(q_L,q_R)=(-1,+1)$ and $N$ mirror fields $\chi$ with $(+1,-1)$. Use a scalar $\Phi$ of charge $-2$, potential $\lambda(|\Phi|^2-v^2/2)^2$, and Yukawa terms $-y\Phi\overline\psi_L\psi_R-\widetilde y\Phi^*\overline\chi_L\chi_R+\mathrm{h.c.}$ with the minus sign applying to both terms and their conjugates. The left Weyl charge sums $(\sum q,\sum q^3)$ are $(-2,-2)$ per active Dirac particle and $(2,2)$ per mirror, so the mixed gravitational and cubic gauge anomalies cancel. The scalar does not cancel an anomaly. Yukawa terms are charge-neutral. In unitary gauge $\Phi=(v+h)/\sqrt2$, and
$$
M=2gv,\quad m_\psi=yv/\sqrt2,\quad m_\chi=\widetilde y v/\sqrt2,\quad
m_h=\sqrt{2\lambda}\,v .
$$
For $v,\lambda>0$ the vacuum has three massive vector polarizations and one positive-energy radial scalar; the Goldstone is not a fourth observable polarization. In a regular hyperbolic gauge the bosonic vacuum principal symbols are wave operators and the fermion symbol is Dirac. The gauge constraint propagates classically using the conserved **combined** Higgs-plus-fermion gauge current, not conservation of the fermion axial current alone. This is a vacuum/tree audit, not a finite-density characteristic or stability proof. The model is a gauge-mediated analogue; the vector is not an independent demonstration of propagating geometric torsion.

At tree contact order, axial exchange gives $+g^2(J_\psi-J_\chi)^2/(2M^2)$ in signature $-+++$. Same-sign active currents match the CP030 minimal Einstein–Cartan coefficient if $g^2/M^2=3\pi G$, hence $v=(12\pi G)^{-1/2}=\sqrt{2/3}\,\overline M_{\rm Pl}$. The mixed active-mirror contact has the **opposite** sign to a universal Einstein–Cartan current. The longitudinal coupling of each Dirac species is $2gm/M=m/v$, equal to its Yukawa coupling divided by $\sqrt2$. Radial Higgs exchange also produces $+(y\sum\overline\psi\psi+\widetilde y\sum\overline\chi\chi)^2/(4m_h^2)$ at leading order in derivatives, independently of the axial matching. It cannot be silently omitted in a quantitative full-model calculation.

The heavy partners can be absent as populated matter, but simply deleting them from a gauge EFT leaves an anomalous light spectrum. Their integrated-out effective action must retain anomaly matching through the Higgs phase and local terms (the [D'Hoker–Farhi](https://www.sciencedirect.com/science/article/pii/0550321384905868) and [Preskill](https://preskill.caltech.edu/pubs/preskill-1991-effective.pdf) mechanism). This does not imply a nonzero local anomaly density in an exactly spherical electric configuration. It is a consistency condition when defining the quantum theory and its departures from symmetry.

### 2. The density and decoupling requirements do not overlap

Use $\zeta=NG\Lambda^2$, with $\Lambda$ the positive-energy cutoff of the active particles in the CP031 planar mean-field comparator. When axial exchange is the relevant interaction, a negative complete static two-ray volume average needs $\zeta>9\pi/20$ by CP031. This is necessary, not sufficient, and is not a threshold for a local curved-space null sample. Define $r_\chi=m_\chi/\Lambda$, $r_A=M/\Lambda$, and use the flavor-enhanced loop counting parameters
$$
\epsilon_\chi=\frac{N\widetilde y^2}{16\pi^2}
       =\frac{3\zeta}{2\pi}r_\chi^2,\qquad
\epsilon_A=\frac{Ng^2}{16\pi^2}
       =\frac{3\zeta}{16\pi}r_A^2 .
$$
These are diagnostics for a perturbative calculation that includes the partners, not physical sharp cutoffs or exact loop coefficients. At the necessary density threshold the diagnostics imply:
- Even $r_\chi\ge1$ requires $\epsilon_\chi\ge0.675$, and $r_\chi\ge2$ requires $\epsilon_\chi\ge2.7$.
- With the prospective control $\epsilon_\chi\le0.1$, $r_\chi\ge1$ allows at most $\zeta\le\pi/15\simeq0.209440$, well below $9\pi/20\simeq1.413717$.
- $r_A\ge2$ (only the start of separating from all momentum transfers through $2\Lambda$) requires $\epsilon_A\ge0.3375$. At $r_A=10$ it requires $\epsilon_A\ge8.4375$. A light mediator can fix this gauge diagnostic, but not the mirror Yukawa inequality.

Adding species while holding $\zeta$ and the mass ratios fixed does not improve either diagnostic. Different mirror masses obey the same Yukawa lower bound if every mirror remains above $\Lambda$: replace $r_\chi^2$ by the mean of their squared mass ratios. This obstruction concerns simultaneously isolating the light universal-sign sector and calculating its parent model perturbatively. A low-energy theory with unknown nonperturbative matching, a different anomaly-canceling sector, a density-dependent Higgs expectation value, or negative stress from other interactions is outside the proof. The CP019 Hartree criterion is a distinct restricted state calculation, not a universal UV cutoff.

**Reproduce.** \texttt{python verify.py} tests charge sums, contact matching and the exact hierarchy inequalities, and reconstructs 1,000 sampled parameter choices from masses (relative discrepancy $1.2\times10^{-15}$ or less). See \texttt{hierarchy.csv}. Next test whether high density changes the scalar expectation value before the axial-only stress bound can even be applied.
