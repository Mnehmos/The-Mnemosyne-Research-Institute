# CP042: Homogeneous spin equilibrium cannot defocus light

**Ernest Flagship 01 | 2026-12-11 | Issue #14 | Continuation of CP041**

**Result.** Even if a uniform spin-polarized phase exists in the tested axial gauge-Higgs model, it does not supply negative null stress when its axial field is dynamical and in homogeneous equilibrium. The anisotropic term in the total stress is proportional to the axial field equation and vanishes on shell. The remaining null stress is the nonnegative chemical enthalpy of the occupied states. This closes the homogeneous equilibrium route in this model, not collapse reversal in general.

## 1. Mechanical stress, including the axial field

Let $f(n,b,\phi)$ be the complete rest-frame energy density, with fixed conserved total number $N$, homogeneous scalar $\phi$, and physical axial field $b=B_z/L_z$ along one direction of a finite box. $B_z$ is its covariant component in unit-period box coordinates. In a virtual strain keep $N$, $\phi$ and $B_z$ fixed, while $n=N/V$. In the large-volume limit $E=V f$. Hence
$$P_\perp=n f_n-f,\qquad P_\parallel=n f_n-f+b f_b.$$
The check on the anisotropic sign is a bare static gradient with $f=2Z_s\phi^2 b^2$: $P_\perp=-f$, $P_\parallel=+f$. Holding the locally measured $b$ fixed while straining the box instead would omit the axial work term. The physical variation holds the covector fixed before applying its field equation.

When the homogeneous field is free to respond and has zero field strength, its equation gives $f_b=0$, or equivalently $\Omega_b=0$ at the matching chemical potential. Neither a fixed imposed axial field nor stationarity of the scalar phase alone gives that equation. The Legendre transform gives $f_n=\mu$; CP041 has a common conserved number and nonnegative quasiparticle energies, so $\mu n\ge0$. With no rest-frame flux, for a null vector $k=(1,\hat{\mathbf k})$,
$$T_{\alpha\beta}k^\alpha k^\beta=\mu n+b f_b\cos^2\vartheta
\quad\longrightarrow\quad \mu n\ge0,$$
where $\vartheta$ is the angle to the axial field. Vacuum and scalar potential offsets cancel. The result holds at any stationary $b$, regardless of whether the stationary point minimizes the energy. For several equilibrated charges in the same rest frame, replace $\mu n$ by $\sum_i\mu_i n_i$ and check its sign.

## 2. Independent co-metric variation

At homogeneous, zero-derivative order consider the full matched pressure functional $p(\mu,X,Y,\phi)$, with $\mu=\sqrt{-\xi^2}$, $u_\alpha=\xi_\alpha/\mu$, $X=B^2$ and $Y=u\cdot B$. Here $\xi$ is a chemical covector. Vary the inverse metric holding both covectors fixed. Then $\delta\mu=-\mu u_\alpha u_\beta\delta g^{\alpha\beta}/2$, while the $Y$ derivative uses $u_{(\alpha}B_{\beta)}+(Y/2)u_\alpha u_\beta$. The field equation is $2p_X B^\alpha+p_Y u^\alpha=0$ in the absence of external currents and field-strength terms. If $B$ has a nonzero spatial component, it implies $p_X=p_Y=0$. If instead $B^\alpha=-Y u^\alpha$, it implies $p_Y=2Yp_X$, and the two metric terms cancel. In either case
$$T_{\alpha\beta}=p g_{\alpha\beta}+\mu p_\mu u_\alpha u_\beta.$$
This reproduces the mechanical result for a spacelike axial field and clarifies that varying a timelike projection does not by itself provide a negative null source. The sign claim still needs nonnegative chemical enthalpy. This derivation does not include hydrostatic gradient terms, external currents, or curvature-dependent stress.

## 3. Numerical and periodic checks

Run `python verify.py`. The standalone code solves the fixed-number condition, computes the analytic total axial derivative from the CP041 sea-subtracted determinant, and differentiates total energy independently under strain. In 120 seeded cases the largest scaled pressure discrepancy is $1.81\times10^{-9}$. Direct longitudinal quasiparticle momentum flux also equals the negative medium grand potential by integration by parts. It does not account for the separate covector-work term. A formal nonzero axial stationary control gives $\rho+P_\perp=\rho+P_\parallel=0.00256592$; its admissibility is not asserted. The CP041 artificially held vacuum field gives a negative longitudinal matter-only result $-0.02510744$, but has $f_b\ne0$ and needs an external source. Raw checks are in `checks.csv`.

For a static planar periodic phase with a well-defined mean energy $f(n,k)$, after stationarity in its microscopic shape, a fixed number of periods during virtual axial strain gives $P_\parallel-P_\perp=kf_k$. If the system can freely select an interior wavelength, $f_k=0$ and the cell-averaged null stress is again the chemical enthalpy, assuming no average flux. This is not a pointwise result, does not apply to externally pinned or fixed-winding wave numbers that are not stationary, and does not give a weighted null average in a collapsing geometry. A three-point strain control checks that distinction. [Armas and Jain (2020)](https://arxiv.org/abs/1908.01175) give primary context for equilibrium strain terms in relativistic crystalline and smectic hydrodynamics.

**Decision.** Do not pursue homogeneous equilibrium spin alignment as the defocusing mechanism in this model. In the effective Einstein equation with the complete source, its null stress cannot reverse focusing. The next useful question is whether localized, spatially varying stress gives a negative enough ray integral despite the nonnegative cell or bulk mean. Local curvature response, constrained gradients, and nonequilibrium collapse remain open.
