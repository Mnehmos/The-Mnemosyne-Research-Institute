# CP035: Does dense matter spontaneously align its spins?

**Ernest Flagship 01 | 2026-12-11 | Issue #14 | Continuation of CP034**

**Result.** The cold Fermi sea favors axial spin polarization at quadratic order, but the vacuum contribution removes the apparent logarithmic enhancement as occupied fermions become light. In the tested one-loop fermion model, lowering the Higgs amplitude at fixed species densities actually *raises* the axial stiffness divided by the amplitude squared. This rejects the proposed weak-coupling, uniform restoration trigger, not spin order in general.

## 1. Setup and dispersion

Use the anomaly-free CP033 Abelian Higgs model, in flat space with constant Higgs amplitude $\phi>0$, fixed per-species rest number densities, zero temperature and zero temporal axial background. Write the complex Higgs as $\Phi=\phi e^{i\theta}/\sqrt{2}$; in the convention $D=\partial+2igA$, the spatial gauge-invariant combination is $b=g A_z+\partial_z\theta/2$. In unitary gauge $\theta=0$. The Higgs kinetic energy at prescribed $b$ is $2\phi^2 b^2$ at tree level, since the Higgs charge has magnitude two. The corresponding stiffness is $4\phi^2$.

For one Dirac fermion, $m=y\phi/\sqrt{2}$ and $H=\boldsymbol\alpha\cdot\mathbf p+\beta m-b\alpha_z\gamma^5$. The squared Hamiltonian is $(p^2+m^2+b^2)\mathbf1-2b(p_z\gamma^5+m\beta\alpha_z\gamma^5)$. The two matrices in the parentheses anticommute and square to unity. The trace of $H$ within each two-dimensional squared-energy eigenspace is zero, so the energies occur in opposite pairs with positive magnitudes
$$E_\pm=\sqrt{p_\perp^2+(\sqrt{m^2+p_z^2}\pm b)^2}.$$
An opposite axial charge exchanges the bands, not their curvatures. At $m=0$, the Weyl spectra are momentum translations: a shift-invariant regulator gives zero vacuum response to uniform $b$. Here all derivatives are taken at $b=0$ for $m>0$ before taking any light-mass limit.

## 2. Cold matter: letting the Fermi surface move changes the sign

At fixed chemical potential, $\Omega_{\rm mat}=-\sum_\pm\int d^3p\,(\mu-E_\pm)_+/(2\pi)^3$. At $b=0$ set $E_F=\sqrt{p_F^2+m^2}$ with $n=p_F^3/(3\pi^2)$. Evenness in $b$ gives zero $\Omega_{b\mu}$, so the Hessian entry is the same after Legendre transformation to fixed density. The cross derivative with respect to $\phi$ also vanishes: relaxing a nonsingular scalar minimum does not alter this quadratic entry. These statements do not address a degenerate critical scalar minimum.

Differentiation produces a positive bulk term and a negative Fermi-surface term:
$$\chi_{\rm mat}=\frac{1}{\pi^2}
\left[\frac{2}{3}\int_0^{p_F}\frac{p^4\,dp}{(p^2+m^2)^{3/2}}
-\frac{p_F(m^2+p_F^2/3)}{E_F}\right]
=-\frac{m^2}{\pi^2}\operatorname{asinh}(p_F/m).$$
The integral reduces to the last form by differentiating $p^3/E$. Frozen occupations miss the surface term and give the wrong sign for equilibrium. Keeping only the finite-density term makes its fractional reduction of the tree stiffness grow as $y^2\ln(2p_F/m)/(8\pi^2)$. The *absolute* matter stiffness correction still vanishes at zero mass.

## 3. Vacuum matching: the same log with the opposite sign

Use a shift-invariant Euclidean proper-time determinant. Apart from a $b$-independent subtraction, $-\sum\int E_\pm$ equals an integral with measure $ds/s$ over $\sum\int d^4p_E\, e^{-s(p_0^2+E_\pm^2)}/(2\pi)^4$. At $b=0$ its second derivative inserts $4s^2(p_z^2+m^2)-2s$ on each branch. The Gaussian $p_z^2$ mean is $1/(2s)$, so only $4s^2m^2$ survives. With two branches and the four-dimensional Gaussian normalization, this gives
$$\chi_{\rm vac}(m;\Lambda)=\frac{m^2}{2\pi^2}
\int_{1/\Lambda^2}^\infty e^{-sm^2}\frac{ds}{s}.$$
Here $\Lambda$ is a regulator, not the positive-band cutoff of CP031. Its logarithmic divergence is proportional to $\phi^2$ and is matched by the local Higgs kinetic counterterm. A spherical three-momentum cutoff instead gives a spurious $-\Lambda^2/(3\pi^2)$ at $m=0$; subtract that artifact before matching. The two corrected regulators differ by a constant times $m^2$, which disappears in reference matching. In particular, the sharp-cutoff normalized constant is $-5/6$ in units $m^2/\pi^2$ after extracting $\ln(2\Lambda/m)$.

Define $4Z_* = \chi_{\rm total}(\phi_*,0)/\phi_*^2$ for the empty stable broken reference, with $m_{i*}=y_i\phi_*/\sqrt{2}$. Including all fermion species, tree plus one-loop fermions gives
$$\frac{\chi_{\rm total}(\phi,\{p_i\})}{\phi^2}
=4Z_*+\sum_i\frac{y_i^2}{2\pi^2}
\ln\!\left(\frac{m_{i*}}{p_i+\sqrt{p_i^2+m_i^2}}\right).$$
No arbitrary deletion of the $m^2\ln m$ term was used. A species with $p_i>0$ tends to the finite log $\ln(m_{i*}/(2p_i))$; a species with $p_i=0$ instead contributes $\ln(\phi_*/\phi)$ with stabilizing sign at this order. Mirrors still enter the vacuum even when not occupied. Large vacuum logs may require running couplings and higher orders.

At fixed $p_i$, the derivative of the normalized stiffness with respect to $\ln\phi$ is $-\sum_i y_i^2(1-p_i/E_{F,i})/(2\pi^2)\leq0$. Thus reducing $\phi$ cannot take a positive uniform stiffness through zero at fixed densities in this truncation. Its absolute value can still vanish as $\phi\to0$; the unitary-gauge description degenerates there. Increasing density is a distinct path: writing $Q=\max_i[(p_i+E_{F,i})/m_{i*}]$, negativity requires $\sum_i y_i^2\ln Q>8\pi^2 Z_*$, conditional on the positive reference. This requires an order-one logarithmic correction relative to the reference, not a controlled weak correction; it is not an all-orders exclusion.

## 4. Reproduction and interpretation

Run `python verify.py` (tested versions are recorded in `verification.txt`). The 500 matrix diagonalizations agree to $2.5\times10^{-14}$ in absolute energy units. For seven mass/density pairs and four step sizes, direct finite differences of independently integrated fixed-$n$ and fixed-$\mu$ energies agree to $1.22\times10^{-5}$ relative at the finest step, with roughly second-order convergence. These integrals use moving endpoints and integrate transverse momentum analytically. Matched proper-time and corrected spherical-cutoff tests (60 rows apiece) approach the same expression through $m=10^{-20}$; empty and occupied cases were tested separately. `protocol.md` captures the prior falsifiers and `checks.csv` records the controls.

[Maruyama and Tatsumi, *Symmetry* 16, 1642 (2024)](https://doi.org/10.3390/sym16121642) provide related axial dispersions, massless momentum-shift cancellation and proper-time quark-matter expressions (section 2.3, appendix B). The result here is a vacuum-matched stiffness test in the CP033 gauge-Higgs model, not a priority claim or a comparison of strong-coupling phases.

**Next decision.** Test the static, finite-wave-number longitudinal response. A constant spin vector cannot itself describe smooth radial alignment through a spherical center. A finite-wave-number mode could evade the uniform check; it must satisfy the Higgs-phase Ward identity and include the vacuum matching, before testing gradient energy, real-time characteristics or complete radial null stress. No stellar evolution, instability at finite momentum, or change of either null expansion has been demonstrated.
