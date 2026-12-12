# Probe Hamiltonian and error bounds

Use the polar-areal line element \(ds^2=-\alpha^2dt^2+a^2dr^2+r^2d\Omega^2\), signature \((-+++)\), mass \(m=1\), and the spherical \(\kappa=-1\) singlet. Rescale the radial spinor by \(r\sqrt a\) to use the time-independent radial norm. For \(D(g,h)=(-h',g')\) and \(M_\Omega=\sigma_z-\sigma_x/r\), the regular radial Hamiltonian has kinetic form \(\{v,D\}/2\) with \(v=\alpha/a\), and \(\alpha M_\Omega\). The corresponding Galerkin perturbation is Hermitian even on the real varying metric. Keep both signs of the free spectrum \(E=\pm\sqrt{1+p^2}\). Project \(D\) by integration by parts; the regular and outer boundary terms vanish since both upper sine test functions vanish at the boundaries. At a spatially constant common perturbation of lapse and radial velocity the projected perturbation is exactly that scalar times \(H_0\), independently checked.

The primary model is \(\alpha=1+GA,\ v=1+G(A-B)\) at the Hamiltonian level, with \(A,B\) from the CP052 conserved flat scalar source. It is solved without any expansion of the **probe** evolution. A separate prescribed-metric kinematic completion is \(\alpha=\exp(GA), a=(1-2GB)^{-1/2}\). This supplies a tested \(O(G^2)\) difference in the probe operator, not the solution of the second-order Einstein–scalar/Dirac equations. Source and metric are not dynamically recomputed in either test.

We normalize \(\epsilon=G K_{\mathrm{peak}}\) with the peak sampled center-lapse coefficient from the chosen source. The first-order normalized interaction operator is \(W_I(t)=e^{iH_0t}V(t)e^{-iH_0t}/K_{\rm peak}\). The Dyson vectors are initialized with \(u_0\) the prepared low envelope and \(u_j(-T)=0\) for \(j>0\). They obey
\[
 \dot u_j=-i W_I(t)u_{j-1},\qquad y_\epsilon(t)=U_\epsilon(t,-T)u_0 .
\]
Substituting the truncated state into the exact evolution leaves the residual \(i\epsilon^{k+1}W_I u_k\) up to a conventional overall sign. Variation of constants and the operator norm of the unitary exact finite-dimensional propagator give the state-specific remainder inequality
\[
 \left\|y_\epsilon(t)-\sum_{j=0}^k\epsilon^j u_j(t)\right\|
 \le |\epsilon|^{k+1}\int_{-T}^{t}\left\|W_I(s)u_k(s)\right\|ds .
\]
This avoids a loose operator norm over every permitted starting state. The finite model inequality is exact; in the tables the integral is numerically evaluated via an augmented state with time/grid convergence, not interval-certified. It bounds every final unit-envelope projection for this initial state in the chosen finite interval, not arbitrary compact profiles or the true coupled nonlinear problem.

A constant interior lapse drops out of the *first-order off-diagonal* matrix element, but cannot simply be discarded at higher order. In the clock control, use
\(\tau(t)=t+\epsilon\int_{-T}^t A(s,0)/K_{\rm peak}\,ds\), compute interaction phases at \(\tau\), and subtract \(A(0)H_0/K_{\rm peak}\) from the interaction. Undo the same diagonal phase at the final time before comparing complex coefficients. Artificial negative epsilon checks the perturbation algebra only. The long-time phase of the gravitational monopole can be logarithmic for these finite-energy sources; we do not assert an unmodified all-time nonlinear scattering coefficient.

## Local stress comparator

In the specified kinematic completion, the physical radial amplitudes are \(U=g/(r\sqrt a)\), \(V=h/(r\sqrt a)\). Take the time/radial derivatives in the orthonormal frame and the Hilbert tensor of the two magnetic states. Derivatives of the shared real rescaling cancel from the real or imaginary antisymmetrized stress combinations. The boost spin connection does not contribute to these components of the symmetric tensor: its generator is proportional to \(\gamma^{\hat0}\gamma^{\hat r}\) and anticommutes with either factor individually. Check \(\rho_D-P_{rD}-2P_{\Omega D}=C(|U|^2-|V|^2)\), where \(C=1/(2\pi)\) and \(P_{\Omega D}=-C\operatorname{Re}(U^*V)/r\). The code evaluates the on-shell time derivative from the projected dynamics, so departures from the local trace identity diagnose residual numerical projection rather than a new source. The additional physical scalar contribution along each radial null direction is the square of its corresponding frame derivative. It is a diagnostic field, not a solution of the full curved wave equation with backreaction. No claim of actual anti-trapping follows from a local sign test.
