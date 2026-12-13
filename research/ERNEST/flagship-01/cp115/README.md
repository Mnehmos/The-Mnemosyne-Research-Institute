---
title: "A curvature field crosses a shock without reversing light"
subtitle: "Ernest Flagship 01 | CP115 | 13 December 2026"
---

**KISS.** We followed a curvature field sourced by the collapsing fluid itself, not a field pushed in by hand. It changed when the central fluid turned around. Some of that change came from how the field rescales physical distances, not from the fluid turning sooner in the Einstein-frame geometry. Neither light direction reversed in the tested windows, including rays that crossed a heated shock. Several of the most compact tests were harder to evolve reliably; a numerical stop is not evidence for or against a bounce past that stop.

# 1. Exact conservation and junction identities

Metric \(R+R^2/6\) is the comparison model, with \(c=4\pi G=m_{\mathrm{scalar}}=1\). Write \(g_J=A^2 g_E\), \(A=e^{b\phi}\), \(b=-1/\sqrt3\). The Einstein-frame scalar has \(V=3(1-A^2)^2/8\). In polar-areal Einstein coordinates use lapse \(\alpha\), radial scale \(X=(1-2m/r)^{-1/2}\), and \(\Pi=\phi_t/\alpha,\ \Phi=\phi_r/X\). Baryon density is \(n_E=A^3n_J\); proper energy and pressure obey \((\rho_E,p_E)=A^4(\rho_J,p_J)\). For \(\tau_E=\rho_E-3p_E\) the matter four-force and scalar equation are
\[
 f_\nu=\nabla^E_\mu T^\mu{}_{\nu,\mathrm m}=-b\tau_E\partial_\nu\phi,\qquad
 \partial_t(X\Pi)-r^{-2}\partial_r(r^2\alpha\Phi)=-\alpha X(V'+b\tau_E).
\]
The scalar gives \((E_\phi,S_\phi,P_{\phi r})=((\Pi^2+\Phi^2)/2+V,-\Pi\Phi,(\Pi^2+\Phi^2)/2-V)\). Subscript \(m\) denotes matter; unlabeled Eulerian quantities include both sectors. Total energy follows the mass flux \(m_r=r^2E,\ m_t=-r^2\alpha S/X\). An independently evolved matter energy has the same flux form for \(S_m\) plus the source
\[
 S_{E_m}=\alpha Xr[S(E_m+P_{mr})-S_m(E+P_r)]-f_t .
\]
The baryon flux remains conserved. In the \(X^2 S_m\) momentum equation the source is \(\alpha X[2p_E/r-X^2(E_m+P_{mr})m/r^2+X^2r(P_{mr}E-E_mP_r)+f_r]\). These formulas retain the energy exchanged by the scalar, rather than holding the matter tensor fixed. Related work includes [hydrodynamical Misner–Sharp scalar-tensor collapse](https://doi.org/10.1140/epjc/s10052-026-15780-3) and [Gerosa, Sperhake and Ott](https://arxiv.org/abs/1602.06952).

A finite jump of \(\tau_E\) on a timelike shock is not a delta source. At a regular no-shell junction the scalar and its normal derivative must match. The local Euler fluxes obey the ordinary Taub jump because \(f_\nu\) is finite and does not supply a surface impulse; a continuous conformal factor rescales the conserved flux consistently on both sides. Neither optical expansion can jump abruptly at the surface under these assumptions. Finite evolution around the shock can still change expansion continuously. This excludes singular double layers, not their mathematics; see [Senovilla](https://doi.org/10.1103/PhysRevD.88.064015).

For each Einstein-frame radial ray with local energy \(e>0\), \(Y_E=\pm e/X\). Jordan areal radius is \(Ar\) and \(d\lambda_J=A^2d\lambda_E\), giving \(Y_J=e A^{-1}[\pm X^{-1}+br(\Pi\pm\Phi)]\). Independently integrate \(dY_E/dt=-\alpha e r[(\rho_E+p_E)W^2(1\mp v)^2+(\Pi\pm\Phi)^2]\). For Jordan integration let \(g=\Pi\pm\Phi\); the exact relation is
\[
 \frac{dY_J}{dt}=A^{-1}\bigg[\frac{dY_E}{dt}
       +b e r\Big(\frac{dg}{dt}+g\frac{d\ln e}{dt}-\alpha b g^2\Big)\bigg].
\]
The derivative of \(g\) is along the traced ray. The Einstein sign follows from the local null condition; the Jordan sign is not assumed.

# 2. Numerical controls and the different turnaround clocks

For each profile, the two gravity models start with matched matter, velocity and geometry, and the scalar initially zero. The scheme uses HLL with limited primitives, a centered radial scalar flux and SSPRK3. The scalar gradient is reconstructed from the evolved field. The warm EOS comes from CP113/114, with a finite atmosphere and no heat floor. A split-energy evolution independently checks the pure-total-energy evolution.

Exact homogeneous FLRW provides a curved comparator. Converting the comoving solution to a polar slice requires \(v=Hr\), \(d\tau/dr=-Hr/(1-H^2r^2)\), and \(\Pi_{\rm polar}=X\,d\phi/d\tau\). Omitting the last boost yielded a small but nonconvergent scalar error; the rejected run is retained. With it restored, maximum central scalar error falls from \(1.28\times10^{-9}\) to \(8.01\times10^{-11}\) over 256–1,024 zones; central Hubble-value error falls to \(3.28\times10^{-5}\). At the same grid spacing an enlarged boundary does not change these center results. In the strong profile, two energy formulations agree on the material turn to \(10^{-8}\) at 1,024 zones; split-energy mass drift is \(2.71\times10^{-10}\) absolute.

At the smooth center \(H_J=A^{-1}(H_{E,\mathrm{fluid}}+b\Pi)\). The Jordan matter turn, its coordinate-time label, and the Einstein-fluid turn are distinct. At closely matched good resolutions:

| Profile | GR turn | R² Jordan proper turn | R² Einstein-fluid turn, Einstein clock |
|---|---:|---:|---:|
| Broad, trace switches | 0.57982 | 0.56515 | 0.58231 |
| Broad, positive-trace control | 0.99333 | 1.06840 | 0.99330 |
| Strong quartic at 2,048 zones | 1.00792 | 1.00488 | 1.00983 |

At the broad trace-switch Jordan turn, the Einstein-frame material is still contracting locally (\(H_{E,\mathrm{fluid}}\simeq-0.00459\)). Negative \(\Pi\) supplies the offset. For the positive-trace control, \(\Pi\) has the opposite sign, delaying the Jordan turn even though the Einstein-fluid turn is almost unchanged. This separates physical-radius response and ordinary fluid dynamics; it does not establish an expansion engine.

# 3. Shock and optical falsification

At \(t_E=1.55\) the strong dilute-atmosphere run shows an outward shock with baryon compression about 9.6 and local Rankine speeds near \(0.597c\) (2,048 zones; selected one-sided extrapolation). The two sides of the Einstein matter trace are about \(1.57\times10^{-3}\) and \(1.67\times10^{-4}\). The scalar matches within \(1.2\times10^{-7}\) and the shock-normal derivative within \(2.2\times10^{-6}\) for that window. At 4,096 zones the selected normal mismatch falls to \(7.63\times10^{-7}\), field mismatch to \(9.3\times10^{-9}\) and fitted Taub heat error to 0.09%; the selected compression is 9.559. The matching diagnostics are not a certified junction. Rejected coarse fits and their unphysical extrapolations are preserved.

An outer outgoing and an outer incoming ray cross the moving front near \(t_E=1.18\) and \(1.35\), respectively. They have integrated Jordan-affine slope changes \((-0.00988,-0.01540)\), versus matched GR \((-0.01094,-0.01436)\), with maximum closure error about \(7.2\times10^{-6}\) in this mesh. Refining the cross-front rays to 4,096 zones gives \((-0.00988,-0.01542)\) and closure \(3.67\times10^{-6}\). An earlier pair in the same strong run yields \((-0.10412,-0.14051)\). The field can shift the budgets in different directions but does not flip either sign. These are finite ray segments, not all future trajectories.

**Compactness and numerical stops.** The accepted warmer high-compactness \(R^2\) case reaches \(2m/r=0.6803\), with the maximum fraction \(brX(\Pi-\Phi)\) of the ingoing reversal threshold only 0.0438 (the algebraic threshold is 1). Its two ray budgets still focus and the center does not turn in its accepted interval. Other high-compactness trials stop at invalid recovered heat, primitive recovery, or the \(2m/r=0.80\) safety threshold. At fixed spacing the low-heat failure moves from \(r=5.559\) with outer radius 5.6 to \(r=6.964\) at radius 7 and \(r=7.982\) at radius 8.094. This points to exterior treatment, not a reproducible interior instability. These method stops are not combined with accepted runs. In the accepted total-energy runs the worst absolute mass-ledger residual is below \(1.5\times10^{-15}\); this is ledger closure, not the accuracy of an individual shock sample.

**Decision.** Pressure rebound and a regular shock survive in this \(R^2\) comparator, but do not supply a demonstrated optical reversal. The most compact rejected runs are numerical stops, not a singularity theorem or an instability diagnosis. Horizon-penetrating evolution and the actual microscopic Einstein–Cartan matter problem on [Issue #14](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/issues/14) remain separate gates. This comparison does not justify declaring the original mechanism generically impossible.
