---
title: "Ernest Flagship 01 · CP051"
subtitle: "Finite-radius Dirac–scalar stress and the kinetic cost of a driver"
---

## Question

Can a canonical scalar pulse, evolved with its backreaction from ordinary low-band classical Dirac data, generate negative stress in **both** radial light directions at a finite radius while the total energy density and effective Dirac mass are positive? This is a source diagnostic for [Issue 14](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/issues/14), not a curved collapse simulation. CP050 established the conserved spherical flat comparator; CP051 isolates an exact finite-radius gate and varies the initial driver and relative phase.

## Exact finite-radius gate

Use signature $(-+++)$, $C=1/(2\pi)$, $M=1+y\phi$, regular radial spinor amplitudes $U=g/r,V=h/r$, and two magnetic copies in the $\kappa=-1$ sector. Let $J=T^{0r}$ and define the future null vectors $k_\pm=(1,\pm1,0,0)$ in the local Minkowski orthonormal frame. The Dirac radial equations give
\[
 i U_t=MU-V_r-2V/r,\qquad iV_t=U_r-MV.
\]
Thus, substituting into the stress density and using the angular pressure of the singlet,
\[
 P_{rD}=C\operatorname{Re}(V^* U_r-U^*V_r),\qquad
 P_{\Omega D}=-C\operatorname{Re}(U^*V)/r,
\]
\[
 \rho_D-P_{rD}= CM(|U|^2-|V|^2)-2C\operatorname{Re}(U^*V)/r.
\]
For a canonical scalar with potential $W_s$, $P_{r,s}=\rho_s-2W_s$ and $J=J_D-\phi_t\phi_r$, so the exact gate at every $r>0$ is
\[
 \max(K_-,K_+)=2\rho-2P_{\Omega D}
 -CM(|U|^2-|V|^2)-2W_s+2|J|.
\]
Both radial stresses are negative exactly when the right side is negative. This formula distinguishes an angular spinor interference term from a local mass shift, scalar potential, and the flux penalty. For smooth fields at the center, $P_{rD}=P_{\Omega D}$; the massless-scalar central identity of CP050 follows. The companion derivation in CURVED.md extends the local gate to torsion-free spherical metrics: the angular warp part of the spin connection cancels in each diagonal angular stress. The numerical results below remain flat only.

## A sharp local driver budget

Regardless of scalar potential, neither canonical-scalar null projection is negative: $K_\pm=K_{D,\pm}+(\phi_t\pm\phi_r)^2$. If either Dirac projection is nonnegative, adding this scalar cannot make both projections negative while holding the spinor stress fixed. Otherwise put $a=\sqrt{-K_{D,-}}$, $b=\sqrt{-K_{D,+}}$. The exact derivative window is
\[
 |\phi_t-\phi_r|<a,\qquad |\phi_t+\phi_r|<b .
\]
This yields the sharp **pointwise** bounds
\[
 \rho < W_s+\frac{\rho_D-P_{rD}}{2},\qquad
 |\mathcal{P}_{D,\rm source}|< |yC(|U|^2-|V|^2)|\frac{a+b}{2},
\]
where the last inequality is non-strict if its source prefactor vanishes; the work rate is the matter exchange per unit volume, not $\partial_t\rho_D$, which also contains a flux divergence. The two suprema are approached together by taking $(\phi_t-\phi_r,\phi_t+\phi_r)\to(a,b)$ from inside. The derivative choice need not extend to a field solution. In particular, a massless canonical scalar cannot lift the density at a two-way negative point above a threshold $\rho_{\min}$ unless the Dirac contrast $\rho_D-P_{rD}>2\rho_{\min}$. This is a necessary gate and a sharp local algebraic limit, not a spacetime obstruction. A constant shift of $W_s$ changes $\rho$ but not either null projection in this flat comparison; it is not a way to improve the optical budget. In gravity that shift also changes the geometry.

## Numerical check

The coupled Galerkin model updates the scalar and spinor using matched source quadratures. The independent checks compare the two direct null stresses to the trace gate and apply centered differences to
\[
 \partial_t\rho+\partial_rJ+2J/r=0,\qquad
 \partial_tJ+\partial_rP_r+2(P_r-P_\Omega)/r=0.
\]
Finite projection can violate these local identities even while total energy is well conserved. The main screen varies the pulse width, polarity, coupling, and phase, and includes two controls. A weaker amplitude checks the regime with positive *sampled core-history* effective mass. The local gate requires $r\ge .05,\rho\ge10^{-4},M\ge .15$. This is not a continuous-parameter scan or proof of all-space mass positivity. The code independently verifies the scalar kinetic/work bounds on 20,000 point configurations, including simultaneous saturation controls.

All **54 initial evolutions** (38 main including controls; 16 weaker) produced zero admitted negative points. Even before the density and mass cut, the minimum sampled larger null stress was positive. The stronger coupled pulses all crossed zero monitored mass somewhere in the core; both controls did not. All 16 weaker pulses kept the minimum sampled core mass between 0.4066 and 0.5117. The best weaker result had a still-positive $\max(K_-,K_+)=0.007045$ at $r=.05$, with $\rho=0.005761$ and $M=0.4173$. The coarse scans sampled 181 times and nine radii per run; a finite grid cannot rule out events between samples.

The selected weak-pulse run stayed positive at all three refined boxes/cutoffs. Its minima at $(R,N)=(36,230),(45,320),(45,420)$ were 0.007225, 0.007305, and 0.006571, respectively; the finest minimum had $\rho=0.005634$ and $M=0.4182$. At that finest endpoint the flat radius-weighted budget, with negative meaning focusing, was −1.537 for the ingoing ray from the initial slice, −0.009710 for its last 0.2 time units, and −0.0001027 along the outgoing ray from the regular center. The three sampled maximum trace errors fell from $4.07\times10^{-6}$ to $2.97\times10^{-7}$; energy and radial-momentum Ward residuals at the finest setting were $7.91\times10^{-6}$ and $4.71\times10^{-6}$. These diagnostics do not certify continuum errors.

The two selected stronger histories remained positive after refinement despite crossing zero sampled core mass earlier. At the highest resolution their admitted minima were 0.007053 and 0.006998. Their finest early ingoing optical integrals were −39.35 and −39.32; both narrower ingoing and outgoing windows at the selected endpoints also focused. The negative result applies to the screened generation mechanism, not to spinor states prepared with two bands: the free CP048 prepared witness is a counterexample to a general pointwise prohibition. Across the two original screens the maximum relative total-energy drift was below $2.43\times10^{-9}$. At coarse resolution the worst local Ward residual reached about $5\times10^{-3}$; near-winning refined cases are therefore material to the sign check.

**Next decision:** Retire this compact flat Yukawa driver as the primary line. Test gravitational bandwidth transfer from constraint-sourced ordinary matter, beginning in a controlled weak-field expansion with the driver included in the optical budget. The metric field of a conserved source is not subject to the on-shell-support assumption of the free Yukawa driver. See NEXT.md.

## Scope and reproduction

Ventrella and Choptuik's [Einstein–massless–Dirac collapse study](https://arxiv.org/abs/gr-qc/0304007) provides a primary two-spinor spherical comparator with a dispersal/black-hole threshold. Their result does not include this massive, Yukawa-coupled source or establish our stress findings. Bejenaru and Herr’s [massive Dirac–Klein–Gordon small-data analysis](https://arxiv.org/abs/1409.1778) supplies continuum context, not a validation of these large-pulse tests or of gravitational evolution. Finster, Smoller, and Yau provide [massive static Einstein–Dirac singlet solutions](https://arxiv.org/abs/gr-qc/9801079), a candidate control for a future curved calculation, not evidence of dynamical reversal. No assertion of publication priority, a controlled semiclassical state, or sustained expansion.

Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0. Set `OPENBLAS_NUM_THREADS=1`. Run `python verify.py`, `python verify.py refine`, `python low.py`, `python low.py refine`, and `python driver_gate.py` in the checkpoint directory. Read PREREG.md for gates and the registered follow-up. CSVs preserve resolutions, locations, constraint diagnostics, and signed flat optical budgets.
