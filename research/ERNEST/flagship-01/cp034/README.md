# Ernest Flagship 01 | CP034
## Compression can restore the Higgs phase without reversing collapse

**Result for [Issue #14](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/issues/14).** Compression can push the axial gauge model of CP033 toward a smaller Higgs amplitude or a restored phase. In a cold isotropic tree-level gas, however, the same fermions supply enough gravitating pressure that no stationary branch reverses homogeneous acceleration while the quartic dominates the Yukawa loop scale. All homogeneous branches retain positive null enthalpy, even a formal strong-parameter control that does accelerate. Reducing the mediator mass through the Higgs shift also does not escape the CP033 heavy-mirror obstruction wherever the axial-only stress comparator still applies.

### 1. Fixed-density effective potential and a branch-independent bound

Let $\phi=\sqrt2|\Phi|$, $V=\lambda(\phi^2-v^2)^2/4$, and $m_i=y_i\phi/\sqrt2$. Normalize the tree vacuum energy to zero at $\phi=v$. Each populated spin-two Dirac species has fixed physical number density $n_i=p_i^3/(3\pi^2)$, zero temperature and no mean axial current. Active and mirror densities can be treated separately in this comparator, including zero population. The complete underlying gauge matter content is still that of CP033; a mirror with zero population has not been erased from the quantum theory. Define
$$
I_i=\pi^{-2}\!\int_0^{p_i}\frac{p^2\,dp}{\sqrt{p^2+m_i^2}},\qquad
S=\rho_F+3P_F
=\sum_i \pi^{-2}\!\int_0^{p_i}
     \frac{p^2(m_i^2+2p^2)\,dp}{\sqrt{p^2+m_i^2}} .
$$
The stationarity equation from the gas energy plus $V$ is $\phi[\lambda(\phi^2-v^2)+\tfrac12\sum_i y_i^2 I_i]=0$. For a broken-phase stationary point it implies $2V=(\sum_i y_i^2 I_i)^2/(8\lambda)$. For a locally stable restored point $\phi=0$, it gives instead $2V\le(\sum_i y_i^2 I_i)^2/(8\lambda)$ by nonnegative scalar curvature at the origin.

The probability density proportional to $p^2/\sqrt{p^2+m_i^2}$ on $[0,p_i]$ gives $\langle p^2\rangle\ge p_i^2/2$: relative to the massless weight $p$, its extra factor $p/\sqrt{p^2+m_i^2}$ is nondecreasing. Therefore $S_i\ge p_i^2 I_i$; also $I_i\le p_i^2/(2\pi^2)$. By Cauchy–Schwarz,
$$
2V\le \frac{\sum_i y_i^4}{8\lambda}\sum_i I_i^2
 \le\epsilon S,\qquad
\epsilon=\frac{\sum_{\rm populated}y_i^4}{16\pi^2\lambda}.
$$
At any of those stationary points, $\rho+3P=S-2V\ge(1-\epsilon)S$. This holds for unequal Yukawas and Fermi momenta. It does not claim that $\epsilon$ alone bounds all radiative corrections. Unpopulated vacuum species and gauge/scalar loops can affect perturbative control; they do not enter the displayed tree-level inequality. For $\epsilon<1$, matter-filled stationary points in this comparator cannot supply the acceleration needed at a closed-FLRW bounce in Einstein gravity.

### 2. Spinodal, sound response and null focusing

For $N$ identical populated species with $y_i=y$ and $p_i=p_F$, the restored point is locally stable starting at $p_c^2=4\pi^2\lambda v^2/(Ny^2)$; the CP033 match gives $NGp_c^2=\pi\lambda/(3y^2)$. This is a spinodal, not the density of a thermodynamic transition or a nucleation calculation. In that phase $2V/S=\epsilon(p_c/p_F)^4$. A formal tree choice $\epsilon=1.3$, $p_F=1.02p_c$ yields a locally stable scalar point and $\rho+3P<0$, outside the small-loop diagnostic. It still has $\rho+P=\sum_i n_i E_{F,i}>0$. Indeed at any homogeneous equilibrium the potential cancels from $\rho+P$, and any canonical scalar time derivative adds a positive square. In the corresponding Einstein optical equation this preserves radial focusing; violating the strong energy condition does not make a converging null ray diverge.

For a single density (or identical in-phase species varied together), a smooth minimum with $C=\partial_\phi^2(\rho_F+V)>0$ has, using total density $n$,
$$
\frac{d\mu}{dn}=\frac{p_F^2}{3n E_F}
   -\frac{(y^2\phi/(2E_F))^2}{C}.
$$
Scalar relaxation softens the compressibility and need not preserve its sign if $C$ is small. On a compressively stable branch the adiabatic sound speed is at most $1/\sqrt3$; this is not the full dynamical spectrum.

### 3. The scale obstruction persists away from the vacuum amplitude

In a locally constant patch with $\phi>0$, $M=2g\phi$. Substituting $g^2/M^2=1/(4\phi^2)$ in the CP031 axial-only lower bound, reaching zero averaged stress requires $N\Lambda^2/\phi^2\ge27\pi^2/5$. If all the opposite-charge mirrors are to stay heavier than $\Lambda$, $\widetilde y^2\phi^2/2\ge\Lambda^2$ and $N\widetilde y^2/(16\pi^2)\ge27/40$ again. Near $\phi=0$ the light-only decoupling and longitudinal contact picture both fail. This does not bound a populated-mirror or mixed axial and scalar stress calculation.

**Checks and scope.** \texttt{python verify.py} (NumPy, SciPy, SymPy) covers 1,200 heterogeneous stationary mixtures and the exact restored scaling. The maximum ratio of $2V/S$ to $\epsilon$ was $0.99999737$. The finite-density spin-two fermion energy has a term $+m^4\ln m/(8\pi^2)$ in its small-mass expansion at fixed nonzero $p_F$; the same Dirac vacuum determinant has the opposite logarithm. Their cancellation was checked symbolically. It does not cancel the finite quartic or fix the transition order. See [finite-density fermion effective potential](https://arxiv.org/abs/hep-th/0610201) and [vacuum terms in chiral phase transitions](https://arxiv.org/abs/1005.3166). No nonuniform medium, anisotropic ordering, or stellar evolution is claimed.
