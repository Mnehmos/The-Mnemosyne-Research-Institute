---
title: "A curvature field shifts trapping without reversing it"
subtitle: "Ernest Flagship 01 | CP118 | 13 December 2026"
---

**KISS.** We started ordinary general relativity and metric \(R^2\) gravity on the same collapsing slice, with no preloaded curvature field. The field that developed delayed the first physically trapped sphere for one pressure law and brought it forward for another. In both cases trapped spheres still formed. Changing when light stops moving outward is not the same as making trapped light expand again.

# 1. Exact equations carried through the horizon-penetrating chart

In Einstein-frame ingoing flat-slice Painlevé–Gullstrand (PG) coordinates, write \(\zeta=\sqrt{2m/r}\), lapse \(\alpha\), normal \(n=\alpha^{-1}\partial_t-\zeta\partial_r\). Use \(c=4\pi G=m_{\rm scalar}=1\), \(g_J=A^2g_E\), \(A=e^{b\phi}\), \(b=-1/\sqrt3\), \(V=3(1-A^2)^2/8\). Let \(\Pi=n\phi,\ \Phi=\phi_r,\ \tau=\rho_E-3p_E\) for matter. The scalar obeys
\[
 \phi_t=\alpha(\Pi+\zeta\Phi),\qquad
 \Pi_t-r^{-2}\partial_r[r^2\alpha(\Phi+\zeta\Pi)]
       =-\alpha(V'+b\tau).
\]
Matter has \(n_E=A^3 n_J,\ (\rho_E,p_E)=A^4(\rho_J,p_J)\) and \(f_\nu=-b\tau\partial_\nu\phi\). The constraints \(m_r=r^2(E-\zeta S)\), \(\alpha_r/\alpha=rS/\zeta=\ell\), \(K_r=rE/\zeta-\zeta/(2r)\) use **total** energy \(E\) and momentum \(S\). The scalar contributes \(E_\phi=(\Pi^2+\Phi^2)/2+V,\ S_\phi=-\Pi\Phi,\ P_{\phi r}=E_\phi-2V,\ P_{\phi t}=P_{\phi r}-\Phi^2\). The total energy flux is \(\alpha(S-\zeta E)\) with spherical \(r^2\) weights and source \(\alpha(P_r K_r+2P_t\zeta/r-S\ell)\). The independent matter-only energy equation includes \(+\alpha b\tau\Pi\); matter momentum includes \(-\alpha b\tau\Phi\). The mass flux is checked against \(-r^2(F_E-\zeta F_S)\) using total fluxes. PG horizon penetration as a method is standard; see [Ziprick and Kunstatter](https://arxiv.org/abs/0812.0993).

Along the **same** radial null curve in both frames (\(s=+1\) outgoing, \(-1\) incoming), \(r_t=\alpha(s-\zeta)\), \(g=\Pi+s\Phi\), \(Y_E=e(s-\zeta)\) for positive local Einstein ray energy \(e\). With \(r_J=Ar\), \(d\lambda_J=A^2d\lambda_E\),
\[
 Y_J= \frac{e}{A}(s-\zeta+b r g),\quad
 \dot Y_J=A^{-1}[\dot Y_E+b e r(\dot g+g\,\dot{\ln e}-\alpha b g^2)].
\]
Here \(\dot{\ln e}=\alpha K_r-s\alpha_r\); the canonical Einstein-frame budget is \(\dot Y_E=-\alpha er[(\rho_E+p_E)W^2(1-sv)^2+g^2]\). These are separate sign tests, not two different trajectories. Apparent horizons depend on area convention even though an everywhere regular positive conformal rescaling preserves local null curves. The curvature-weighted area \(F\,4\pi r_J^2=4\pi r^2\), \(F=A^{-2}\), recovers the Einstein area; see [Faraoni and Nielsen](https://arxiv.org/abs/1103.2089).

# 2. Numerical controls and the measured shift

The conservative HLL/SSPRK3 solver uses metric-aware steps and the same initial matter and geometry in each pair, \(\phi=\Pi=0\). The scalar gradient is reconstructed from the evolved field. No temperature floor was used. Scalar-off evolution matches the CP117 GR trapping benchmark. For a finite homogeneous contracting FLRW domain, the exact comparison gives \(Y_{E,+}/e=1+Hr\), \(Y_{J,+}/e=[1+r(H+b\Pi)]/A\). On a wide homogeneous domain the outermost observed cell becomes marginal at exact center times \(t_E=0.59780345\) in Einstein area and \(0.50508495\) in Jordan area (1,024 cells); numerical times agree within \(9\times10^{-7}\). This is a finite-window calibration, not global first trapping in homogeneous spacetime. It also checks that ordinary matter plus a canonical scalar cannot yield homogeneous Jordan anti-trapping on this contracting branch: \(|b\Pi|\le|H|\) by the flat Friedmann constraint and nonnegative remaining energy.

For every comparison below the clock is proper time at the **physical** center, \(dt_{J,c}=A_c\,dt_E\). Einstein area in the \(R^2\) runs is also reported on that clock. A first marginal sphere is the zero of the minimum outgoing slope on the sampled slice, with incoming slope still negative.

| Matched profile | GR first marginal | \(R^2\) Einstein area | \(R^2\) Jordan area |
|---|---:|---:|---:|
| Trace switch, nominal | 0.59265 | 0.60898 | 0.64074 |
| Positive-trace control | 0.72867 | 0.72431 | 0.71109 |
| Lower initial compactness, switch | 0.69056 | 0.71970 | 0.74843 |
| Higher initial compactness, switch | 0.44728 | 0.45303 | 0.48017 |

At the \(R^2\) trace-switch Einstein marginal slice, the minimum Jordan outward slope is still \(+0.04443\) per unit Einstein ray energy. By the first Jordan marginal slice the corresponding Einstein minimum is already \(-0.07430\). The two coordinate times in the **same** \(R^2\) run are 0.59213 and 0.61862, so the separation is not merely relabeling the center clock. In the positive-trace control the ordering reverses. The changes cannot be summarized as a universal delay.

![Same-slice GR and metric R² trapping comparisons. A negative outward slope here means a trapped sphere, since the inward slope is negative.](trapping-clock.png){width=91%}

# 3. Focusing survives and the late limits remain open

For the nominal profile, an outward ray launched at \(t_E=0.56,r=0.62\) is traced through a zero of its radius slope. Late-pair Jordan integrals are approximately \((-0.14353,-0.34753)\), versus \((-0.12867,-0.55197)\) in matched GR. The field changes the two budgets by different amounts, but neither turns positive. In the 2,048-zone nominal run the all-ray check has maximum affine closure error about \(5.29\times10^{-5}\). The nominal radial grid sequence gives first Jordan times \(0.64063,0.64071,0.64072,0.64074\). A wider outer domain, half timestep and a separately evolved matter-energy control do not remove the sign separation. The outer reconstructed mass-flux residual decreases with mesh refinement; it is not identical to the near-roundoff baryon flux ledger.

More compressed, longer runs encounter thermal inversion or late coordinate guards. They are kept as censored, not interpreted as a physical singularity. The fraction \(b r(\Pi-\Phi)/(1+\zeta)\) of the ingoing reversal threshold reaches about 0.29 in the nominal completed run; some longer censored runs exceed 0.7 without sampling a positive ingoing expansion. Once a Jordan trapped region appears, no later saved slice in these comparisons loses it. The first marginal sphere and paired-ray findings are in the regular, resolved region and are not extrapolated past those stops.

**Decision.** Metric \(R^2\) modifies local optical trapping times, but no sustained expansion, trapped-light reversal, or removal of a global horizon is demonstrated. The result is a comparator, not the microscopic Einstein–Cartan mechanism sought in [Issue #14](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/issues/14). A stronger test needs a regular later evolution or a different causal matter mechanism, not merely a shift in the first marginal-sphere time. Late loss of primitive recovery is not evidence that curvature approaches a global conformal or null-completeness obstruction.
