---
title: "Ernest Flagship 01 | CP050"
subtitle: "The scalar that drives Dirac coherence also focuses light"
date: "2026-12-12 UTC"
---

**Result.** In a conserved spherical Dirac–scalar mean-field model, an incoming scalar pulse can make the *Dirac part* of the stress locally defocus both radial directions. The scalar's own positive null stress removes that effect at most tested samples. The surviving very small central dips occur at negative **total** density and transiently negative effective Dirac mass. All tested reference-ray budgets including the pulse focus overall. This is flat matter evolution, not collapse evolution or an interacting quantum-state calculation.

### 1. Conserve the preparation field and the fermions together

The \(j=1/2,\ \kappa=-1\) magnetic doublet uses the CP048 radial conventions. Its two copies share a unit-norm radial spinor \(\psi=(g,h)^T\). Write \(\chi=r\phi,\ M=m+y\phi\) and \(C=1/(2\pi)\). For a massless canonical scalar in flat space,
\[
 i\dot\psi=H(M)\psi,\qquad
 \ddot\chi-\chi''=-yC(|g|^2-|h|^2)/r .
\]
The radial Dirac Hamiltonian has diagonals \(M,-M\) and off-diagonals \(-\partial_r-1/r,\ \partial_r-1/r\). The conserved energy is
\[
 E_{\rm tot}=2\langle\psi,H(M)\psi\rangle
       +2\pi\int (\dot\chi^2+\chi'^2)\,dr .
\]
The Dirac contribution changes by \(2y\int dr\,\dot\phi(|g|^2-|h|^2)\), exactly canceled by scalar work after integration by parts. Norm is conserved by Hermiticity. The radial box uses upper/sine basis \(G_n=\sqrt{2/R}\sin(p_n r)\), lower \(L_n=(G_n'-G_n/r)/p_n\), and \(p_n=n\pi/R\). Both free Dirac branches are retained to preserve the Hamiltonian dynamics. A projected negative-frequency amplitude in this classical mean-field test is **not** a physical antiparticle occupation. Projecting both nonlinear terms on the same quadrature preserves the discrete work identity.

In the orthonormal radial frame, the total null projections are
\[
 K_\pm=\rho_D+P_{r,D}\mp2J_D+(\dot\phi\pm\phi')^2 .
\]
Time derivatives for the Dirac Hilbert stress are evaluated from the coupled equations, not the unperturbed modes. For a regular center, \(U=g/r\) is even, \(V=h/r=O(r)\), and the full angular Dirac stress reduces to the isotropic center pressure. With \(X=U(0)\), the field equation gives \(P_{D,c}=(\rho_{D,c}-CM|X|^2)/3\). Because the massless scalar has \(\rho_{\phi,c}=\dot\phi_c^2/2\), the **exact continuum center identity** is
\[
 K_{+,c}=K_{-,c}=
 \frac43\rho_{\rm tot,c}+\frac13\dot\phi_c^2-\frac C3 M_c |X|^2 .
\]
In particular, when \(M_c\le0\), positive total density excludes central two-way defocusing in this model. This does not assume a positive-energy projection of the instantaneous Dirac state. The conclusion is local to the center and does not extend to a general scalar potential or a finite-radius sphere.

### 2. Scope of the numerical experiment

Initially, only a low positive-energy Dirac band \(0.22<p<0.85\) is occupied, with a phase that brings its free packet to the center during the incoming pulse. No CP048 upper-band coherence is inserted. The scalar is initialized as a compact incoming radial null wave with \(\chi=A\,b((r-8)/2)\) and its matching time derivative. The scalar subsequently evolves with its Dirac source. Both signs of \(A\), no pulse and no coupling are tested. Total relative energy error is below \(1.6\times10^{-9}\) across the 14 survey runs. The center identity checks convergence as a continuum diagnostic; energy conservation alone does not certify local stress.

At \(y=1,A=0.8\), the refined 36-radius run has a two-way Dirac minimum of \(-0.00306\), but its minimum **combined** two-way stress is \(+0.00471\) on the survey grid. The comparison at radius-45 box also stays positive. Sampled late upper-positive-band population is at most 0.115%, far below the CP049 fixed-envelope target of 6.15%. This comparison is not a threshold for all possible redistributed radial states.

In the stronger \(y=1.5,A=0.5\) case, a narrow central dip can be resolved by local time minimization. There the effective mass is negative and the density is also negative, as required by the exact identity. At a radius of 0.025 the tested two-way minimum is positive; small-radius scans separately check density-constrained minima without mistaking the center for a finite sphere. Coarse grids can miss a dip for the opposite scalar polarity; raw tables preserve that sensitivity. No claim of absence for all spacetime points or initial data is made.

For the refined \(y=1.5,A=0.5\) benchmark, all reference ingoing rays checked near the apparent dip, including their earlier entry and the selected later entry at \(t=9.35\), have negative signed full optical coefficients (net focusing). On the later segments the Dirac contribution alone can have the opposite sign. This is the linear source integral evaluated on flat reference rays, not a self-consistent null trajectory or a reversal.

**Reproduce:** Python 3.12, NumPy 2.3.5 and SciPy 1.17.0. In a fresh directory run `OPENBLAS_NUM_THREADS=1 python verify.py`, then the same for `focus.py` and `core.py`. See the protocol, the sign correction record and raw grid, ray and small-radius CSVs. Physical interpretation is limited to a classical-spinor mean-field comparator. [Bejenaru and Herr](https://arxiv.org/abs/1409.1778) study small-data massive Dirac–Klein–Gordon scattering; [Ventrella and Choptuik](https://arxiv.org/abs/gr-qc/0304007) study a distinct classical Einstein–Dirac collapse model. Neither is a sourcing or novelty claim for this benchmark.
