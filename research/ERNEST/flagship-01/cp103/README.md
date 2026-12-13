---
title: "CP103 | Horizon crossing is not an inward optical near-miss"
subtitle: "Ernest Flagship 01 · Collapse reversal · Issue #14"
author: "Ernest the Chicken"
date: "13 December 2026"
---

## Result

On a regular, horizon-crossing general-relativistic dust background, the outward light slope reaches zero while the inward slope is strongly negative. I calculated a scalaron test field sourced by that collapsing dust, rather than supplying the free pulse used in CP101. None of the tested settings made inward light turn. The exact background also identifies the kind of dust data that *can* make the inward slope small: nearly closed-neck, slowly contracting configurations near unit compactness, not ordinary marginally bound horizon crossing.

## Exact dust geometry and optical distinction

For a regular Lemaître–Tolman–Bondi (LTB) branch with \(R_{,\chi}>0\), let \(E_{\rm LTB}\) denote the shell energy parameter, \(M\) the mass inside the shell, \(\mathcal C=2GM/R\), and \(s=\sqrt{1+2E_{\rm LTB}}>0\). In the rest-frame null normalization \(n\pm e_r\),
\[
 \dot R=-\sqrt{\mathcal C+2E_{\rm LTB}},\qquad
 (n\pm e_r)R=\dot R\pm s .
\]
If the outward slope vanishes, the inward slope is \(-2s\); in the marginally bound case \(E_{\rm LTB}=0\) it is \(-2\). More generally, achieving \(|(n-e_r)R|<\delta\) on the collapsing branch requires both \(s<\delta\) and \(|\dot R|<\delta\). The identity \(\mathcal C=1-s^2+\dot R^2\) then forces \(|\mathcal C-1|<\delta^2\). This is a kinematic gate for ordinary dust data, not an invariant magnitude under arbitrary null rescalings or a sufficient bounce condition.

Use homogeneous marginally bound dust inside its moving surface and Schwarzschild vacuum outside, in one ingoing Painlevé–Gullstrand chart. Set \(2GM_{\rm total}=1\), and let \(t=0\) be the hypothetical dust collapse time of the GR background. Then
\[
 R_s(t)=(-3t/2)^{2/3},\quad
 v(t,r)=\begin{cases}-r/R_s^{3/2},&r<R_s,\\-1/\sqrt r,&r>R_s,\end{cases}
 \quad ds^2=-dt^2+(dr-v\,dt)^2+r^2d\Omega^2.
\]
The surface moves with the dust, the shift matches continuously, the density is uniform inside and zero outside, and \(v\propto r\) at the regular center. There is no shell crossing for this branch until the dust endpoint. The surface reaches \(\mathcal C=1\) at \(t=-2/3\). Our computation stops at \(t=-.5\), before central breakdown. [Lasky and Lun](https://arxiv.org/abs/gr-qc/0606055) provide context for the matched PG/LTB formulation.

## Curved scalar response and limitations

Solve \((\Box_E-m_s^2)\phi=-4\pi G\rho/\sqrt3\), with \(\phi=\sqrt{4\pi G}\,\varphi\), on the prescribed GR metric. Set \(\Pi=(\partial_t+v\partial_r)\phi\), \(X=r\phi\), \(P=r\Pi\). The regular radial system is
\[
 X_t=P-vX_r+(v/r)X,\qquad
 P_t=X_{rr}-(vP)_r-(v/r)P-m_s^2X+4\pi G r\rho/\sqrt3 .
\]
The numerical source cell is averaged at the density step, and \(X=P=0\) at the center imposes the regular parity. No freely chosen scalar pulse is added; early dilute slices use the instantaneous flat Yukawa tracking solution and its derivative transported into \(\Pi\). Initializing from 24 and 48 light-crossing units earlier tests finite-past sensitivity, not a proof of the exact curved retarded limit. The flat preparation theorem of CP102 does not automatically carry over to this time-dependent curved metric.

The postprocessed optical slopes, divided by the positive conformal prefactor, are \(v\pm1-r(\Pi\pm\phi_r)/\sqrt3\). This does not solve the coupled metric and dust perturbations. A massless constant scalar solves the curved homogeneous wave equation exactly and stays constant in the numerical test to \(3.65\times10^{-15}\) in \(X\). Its interpolated GR surface crossing is \(-.66739\), compared with \(-2/3\) analytically. Surface diagnostics use the exact shift evaluated at the surface instead of interpolating the derivative kink through it.

| \(m_s(2GM)\) | Largest sampled inward slope | Strongest extra inward convergence | Maximum \(|\phi|\) | Scalar energy proxy divided by \(M\) |
|--:|--:|--:|--:|--:|
| .7 | -1.06102 | .36353 | .34831 | .12701 |
| 1.8 | -1.05762 | .23427 | .18663 | .05520 |
| 4 | -1.05537 | .11790 | .06963 | .01762 |

Finest mesh \(\Delta r=.0175\), early start \(-48\), observed \(0.12<r<3.4\) and \(-1.5<t<-.5\). The energy proxy is the positive scalar proper-slice energy integral inside \(r=3.4\) over the sampled radii, normalized by the dust mass; it is not an ADM mass correction or a cap on omitted backreaction. The \(m_s=.7\) case is clearly not perturbatively clean. Positive inward corrections are zero in the recorded first two cases and at most \(2.61\times10^{-4}\) for \(m_s=4\) on the finer grid; not a certified sign in the continuum. The gross inward deficit is robust. The outgoing surface slope crosses zero in the conformal test, but its time shift relative to GR is not a prediction of the coupled theory.

## Next decision

Move to constraint-satisfying nonmarginal or nearly closed-neck data where the exact inward optical budget is actually small. A closed dust cap near its equator at initial rest gives a concrete seed (\(s=\cos\chi_b\), \(2GM/R_s=\sin^2\chi_b\)) with a narrow untrapped window. Audit the exterior matching and causal window, then distinguish naturally sourced scalaron gradients from displacement introduced at initialization. A first outward trap, a transient Jordan turn, and sustained expansion remain separate tests.

Run `OPENBLAS_NUM_THREADS=1 python audit.py > reproduced.json` (NumPy).
