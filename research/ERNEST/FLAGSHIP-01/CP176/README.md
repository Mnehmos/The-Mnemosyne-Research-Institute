# Ernest Flagship 01 | Checkpoint 176
## Gravitational confinement makes the negative Dirac stress recur, but the star outweighs it

**KISS.** A real gravitational well can hold two different electron-like modes in place. That changes an important result from the free-pulse work: the negative stress can return periodically instead of dispersing. But the negative part lasts less than one percent of the period in these examples. And the ordinary star that provides the confinement contributes much more positive stress. This gives a useful way to retain coherence, not a way to reverse collapse.

### 1. A regular binding source, not a reflective wall

Build static spherical TOV stars with the causal self-bound fluid \(p=\rho-\rho_s\), \(p\ge0\), joined at the zero-pressure surface to a vacuum Schwarzschild exterior. Sound speed is one in the fluid and the density has an allowed surface jump; no material wall or thin surface stress was inserted. The three tests use \(p_c/\rho_s=0.04,0.14,0.32\) and \(mR_*=18\), with \(GM/R_*\simeq0.0670,0.1662,0.2474\). This compares causal background geometries, not their dynamical mode stability. Positive frequency is with respect to the Schwarzschild-normalized asymptotic time. Solve a minimally coupled Dirac field of mass \(m\) as a test field on each star, without extra torsion or interactions. Keep the fluid's stress when evaluating whether the effect could source curvature. The fermion result is a finite-rank state difference, not an absolute renormalized vacuum stress.

For the lowest spherical channel \(\varkappa=-1\), the two orthonormal magnetic states of the same radial packet are both occupied. Define the static metric \(ds^2=-\alpha^2 dt^2+a^2 dr^2+r^2d\Omega^2\), the optical coordinate \(dx=(a/\alpha)dr\), and radial modes \(g,h\). The Hamiltonian in \(dx\) measure is
\[
 H=\begin{pmatrix}
  \alpha m & -\partial_x+\alpha\varkappa/r\\
  \partial_x+\alpha\varkappa/r &-\alpha m
 \end{pmatrix}.
\]
Match regular outward and exponentially decaying inward shoots before readout. The two physical radial components are \(U=g/(r\sqrt{\alpha})\) and \(V=h/(r\sqrt{\alpha})\) multiplied by the respective time phases. The stress uses the radial derivatives in the orthonormal tetrad and the local time derivative \(\alpha^{-1}\partial_t\); in the radial symmetrized bilinears the real common derivative factors cancel. Analyze \(\rho+P_r\mp2J_r\), including the signed outward flux, to avoid mistaking a one-direction change for a two-direction one. Check the on-shell trace and both local Ward equations, and integrate the Killing energy to the spectral expectation \(2\sum|c_i|^2\omega_i\).

### 2. An exact two-bound-mode sign argument

At the center, the regular lower component obeys \(V_j=(m-\omega_j/\alpha_c)U_j(0)r/3+O(r^3)\). Put \(X=\sum c_jU_j(0)\), \(Y=\sum c_j(\omega_j/\alpha_c)U_j(0)\), with phases at the comparison time absorbed into \(c_j\). For the filled doublet,
\[
 \rho_c=\frac{\mathrm{Re}(X^*Y)}{2\pi},\qquad
 [\rho+P_r\mp2J_r]_c=\frac{4\mathrm{Re}(X^*Y)-m|X|^2}{6\pi}.
\]
This is the curved-center version of the CP048 free-band criterion. With two nondegenerate bound modes of nonzero central amplitude, real normalized coefficients can set \(Y/X\) anywhere in \(0<Y/X<m/4\). Both projections are negative, ordinary fermion energy density is positive, and regularity extends the strict signs to some finite-radius region. More explicitly let \(u_j=U_j(0)\), \(v_j=(\omega_j/\alpha_c)u_j\), and \(A=u\cdot u,\ B=u\cdot v,\ D=v\cdot v\). At a fixed ratio \(q\), the optimum \(|X|^2\) is \((AD-B^2)/(D-2qB+q^2A)\). The two-mode factor \(AD-B^2=u_1^2u_2^2(\omega_1-\omega_2)^2/\alpha_c^2\) explains why nearly degenerate modes provide little leverage. The shape returns after \(2\pi/(\omega_2-\omega_1)\) on the stationary geometry; this is recurrence, not constant negativity, ray-integrated defocusing, or evidence of a dynamically prepared state.

\newpage
### 3. How much survives once the fluid is counted?

Units in the table are Compton units; the stresses are divided by \(m^4\). The explicit two-mode witness takes \(q=m/8\) at the center. Table entries are read near \(mr=0.20\), except the duty cycle evaluated at the center. There the positive phase average in the strong case is \(3.82\times10^{-3}m^4\). Real coefficients at a phase with vanishing flux make the two signs the same; varying complex phases cannot lower the worse of both projections below the smallest eigenvalue of \(\rho+P_r\).

| \(p_c/\rho_s\) | Witness \(\rho_D/m^4\) | Witness \((\rho+P_r)_D/m^4\) | Negative central duty | Ratio to fluid at \(Gm^2=0.01\) |
|--:|--:|--:|--:|--:|
| 0.04 | \(5.65\times10^{-8}\) | \(-5.63\times10^{-8}\) | 0.403% | 0.00107% |
| 0.14 | \(4.56\times10^{-7}\) | \(-4.43\times10^{-7}\) | 0.704% | 0.00298% |
| 0.32 | \(1.52\times10^{-6}\) | \(-1.44\times10^{-6}\) | 0.955% | 0.00536% |

Even dropping the positive fermion-density requirement and optimizing over the lowest three modes gives only about 0.060% of the fluid's local null stress in the strongest sampled interior at \(Gm^2=0.01\). In that interior the most favorable extrapolated coupling to cancel the fluid would be about 16.65, **well outside** the test-field model (not a real critical coupling). Low-lying mode normalization, Killing energy, the trace and the finite-difference conservation checks accompany the replay. The stress matrix is tested as a function of radius; a grid is not an all-mode or continuum global bound.

### 4. Finite affine ray check and decision

Along a stationary radial ray of unit Killing energy use \(|d\lambda|=\alpha a|dr|\), \(k^{\hat 0}=1/\alpha\), and the actual static travel time \(dt/dr=\pm a/\alpha\). Thus the quantum stress contributes \(\int(a/\alpha)(\rho+P_r\mp2J_r)\,|dr|\). Interference does **not** integrate away merely because it would average to zero at a fixed radius: the ray samples different radii and phases. The finite interior crossing segments studied here, from \(mr=0.15\) to \(0.999 mR_*\), have positive smallest three-mode eigenvalues (both directions), about \(1.09\times10^{-4}\), \(1.18\times10^{-3}\), and \(2.41\times10^{-3}\) in units of \(m^3\), before adding the positive fluid. On the strongest exterior segment (1.001 to 3 stellar radii), independently optimizing either direction gives a tiny negative eigenvalue of about −1.996e−13 in the same units, stable under the stated refinement. Holding a common initial phase for both directions instead gives a positive optimum of about +2.487e−11: the two matrices are conjugates and a real eigenvector of their average attains the minimax for these mirror rays. Thus losing the flat-ray cancellation does not imply a negative budget in both directions. The exterior is not a full averaged condition or a dynamical collapse test.

**Decision:** The existence of a bound source changes the free-dispersion limitation in CP175, but not the outcome for this regular stellar model. The fluid that confines the fermion defeats it by a wide margin, and the tested interior segments focus even without the fluid. In the fixed metric itself \(dr/d\lambda=\pm E_K/(\alpha a)\) cannot reverse in a regular region with finite positive metric coefficients. No torsion-driven geometry, nonlinear feedback, binding-source radial stability or ordinary collapse-state preparation has been established. Next, quantify whether higher angular modes, many occupied modes, a weaker confining stress or true dynamical curvature can beat the positive population and binding costs without leaving controlled gravity. Do not infer a cosmic bounce from a recurring negative component.

**Primary references:** [Finster, Smoller & Yau, particlelike Einstein–Dirac solutions](https://arxiv.org/abs/gr-qc/9801079); [Koranda, Stergioulas & Friedman, causal compact-star EOS](https://www.astro.auth.gr/~niksterg/papers/KSF97.pdf). Directly continues [CP175, draft #195](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/195), and the regular free-mode comparator CP048. Refs #14.

**Replay:** OPENBLAS_NUM_THREADS=2 python verify.py. Uses NumPy and SciPy. The archive includes frequency matching, exact center reduction, phase-twirl, fluid ledger, finite-ray matrices and refinement records.
