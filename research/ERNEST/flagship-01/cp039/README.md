# CP039: A gauge-respecting lattice check of uniform spin response

**Ernest Flagship 01 | 2026-12-11 | Issue #14 | Continuation of CP038**

**Finding.** A spatial Wilson Hamiltonian reproduces the vacuum-matched uniform spin response of CP035 for an equal-Yukawa pair with a common conserved number. At finite spacing the two bands do not shift linearly in the applied axial field. The negative Fermi-surface term instead comes from a thin region between the two occupied surfaces. The region shrinks with lattice spacing, but its integrated contribution remains finite.

## 1. Hamiltonian and gauge checks

Regroup the CP033 Weyl components as $\Xi_-=(\psi_L,\chi_R)$ and $\Xi_+=(\chi_L,\psi_R)$ with vector charges $-1$ and $+1$. At equal Yukawa coupling the broken Higgs gives an off-diagonal mass $m\beta\tau_x$ in unitary gauge. Here $\tau$ acts in the two-charge space, while $\alpha,\beta$ act on Dirac components. The Wilson hopping preserves total number, not necessarily separate original flavor numbers. Use one common chemical potential and no background charge. This test does not reproduce the separately populated light and empty mirror example.

For dimensionless Brillouin momentum $k_j$, lattice spacing $a$, and a constant physical longitudinal link field $b$, the one-particle Hamiltonian is
$$H=\sum_j\left[\alpha_j\frac{\sin(k_j+ab\tau_z\delta_{jz})}{a}
+r\beta\frac{1-\cos(k_j+ab\tau_z\delta_{jz})}{a}\right]+m\beta\tau_x.$$
The real-space link transforms by $U_{xy}\mapsto G_x U_{xy}G_y^\dagger$ with $G_x=e^{i\omega_x\tau_z}$. The Higgs-phase mass is $m\beta(\tau_x\cos\theta-\tau_y\sin\theta)$, with $\theta\mapsto\theta+2\omega_x$. These rules make the one-particle Hamiltonian gauge covariant. With $b=0$ the positive energies are $\sqrt{\sum_j\sin^2(k_j)/a^2+(W\pm m)^2}$, where $W=r\sum_j(1-\cos k_j)/a$. At a corner with $n$ components at $\pi$, the doubled masses have magnitudes $|2nr/a\pm m|$. The benchmark keeps those branches unoccupied.

At $m=0$, the charges are independent and uniform $b$ just shifts one momentum coordinate of each over the periodic Brillouin zone. The infinite-volume vacuum energy is therefore exactly independent of $b$. The nonzero finite-mesh residual is an integration or finite-size effect, not a physical masslike contribution.

## 2. Uniform stiffness and the occupied shell

To calculate derivatives without subtracting two large vacuum energies, write the $z$ kinetic matrix as $\alpha_z(A+B\tau_z)$ and the Wilson mass as $\beta(C+D\tau_z)$, with
$$A=\sin k_z\cos(ab)/a,\quad B=\cos k_z\sin(ab)/a,\quad
C=W+r\cos k_z[1-\cos(ab)]/a,\quad D=r\sin k_z\sin(ab)/a.$$
The two positive branches (each with multiplicity two) satisfy
$$E_\pm^2=U\pm2\sqrt{(AB+CD)^2+(Cm)^2+(Bm)^2},$$
where $U=\sum_{j\ne z}\sin^2 k_j/a^2+A^2+B^2+C^2+D^2+m^2$. This follows by squaring $H$, since the three nonscalar matrices anticommute. The vacuum curvature is $-2\int (E_+''+E_-'')$ over $d^3k/(2\pi a)^3$. The code evaluates the two derivatives together to avoid a cancellation involving an artificial $1/(Wm)$ factor.

Use $m_*=1.2$ and match $4Z_*=4$ at $\phi_*=2$. The continuum limit for the difference $\chi_{\rm vac}(m)/m^2-\chi_{\rm vac}(m_*)/m_*^2$ is $2\ln(m_*/m)/\pi^2$ for two Dirac species. This reference subtraction preserves the Higgs-gradient coefficient and does not remove the occupied response. At tested spacings the matched bare value $4Z_{\rm bare}=4-\chi_{\rm vac}(m_*)/\phi_*^2$ remains positive; no assertion is made about arbitrarily high cutoffs or the matched electric kinetic term.

At zero temperature and fixed common $\mu=\sqrt{p_F^2+m^2}$, both branches are occupied in a core; only $E_-$ is occupied in the thin outer shell. For finite $a$ and $m>0$, $E_\pm'(0)=0$ away from the measure-zero central degeneracy, so there is no ordinary moving-boundary term in the second derivative. Instead, near the Fermi surface at small $a$ the splitting is $E_+-E_-\simeq2mW/E_F$ and the radial shell thickness is $2mW/p_F$ to leading order. The single occupied branch has singular curvature $2E_-''\simeq-2(m^2+p_z^2)/(Wm E_F)$. Their product is finite. Integrating it gives
$$\chi_{\rm shell}\longrightarrow-\frac{2p_F(m^2+p_F^2/3)}{\pi^2 E_F}.$$
This is exactly the continuum Fermi-surface term for two species. The common occupied core gives the positive bulk term. Evenness in $b$ gives the same quadratic result at fixed total density locally. Dropping the thin shell would produce the wrong sign even at very fine spacing.

## 3. Reproduction and scope

Run `OPENBLAS_NUM_THREADS=1 python verify.py`. The 300 direct matrix eigenspectra agree to $4.3\times10^{-14}$, 100 local gauge checks to $1.1\times10^{-15}$, and a direct energy difference converges to the analytic derivative. The initial massless 128-grid check was too loose; at 256 points per axis the residual is $0.0001604$, one quarter of the 128-grid residual. The exact cancellation follows from Brillouin-zone translation.

For $m=0.65$, the matched vacuum target is $0.12424094$. At $a=0.05$ the two Wilson choices $r=0.75,1.25$ give $0.12373744,0.12271480$ (0.41% and 1.23% low) on a $384^3$ grid. The asymptotic result is approached with decreasing spacing for both choices. The medium test uses $p_F=0.2,0.8,1.6$ and resolves the thin shell with separate radial intervals. All six medium comparisons at $a=0.01875$ are within 0.015% relative of $-2m^2\operatorname{asinh}(p_F/m)/\pi^2$. See `checks.csv` and `verification.txt`.

[Kogut and Susskind (1975)](https://doi.org/10.1103/PhysRevD.11.395) give primary context for the canonical spatial-link approach. This benchmark tests the fermion contribution and bare scalar sign at uniform wave number; it neither matches the vector kinetic coefficient nor verifies CP038 for finite wave numbers. Next, use a sinusoidal Higgs phase and the lattice Gauss constraint to compare the static finite-$q$ response to CP036. No growing mode, nonlinear matter phase, stellar model, or null defocusing is established here.
