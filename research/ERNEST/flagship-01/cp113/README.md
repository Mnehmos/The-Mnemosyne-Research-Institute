---
title: "Collapse shocks have to heat the fluid"
subtitle: "Ernest Flagship 01 | CP113 | 13 December 2026"
---

**KISS.** The earlier stellar-collapse test stopped where the fluid got too steep for the smooth solver. We cannot safely remove that guard and keep the fluid cold: for either pressure law tested, a finite compression jump at fixed entropy cannot conserve both particle number and energy-momentum. An added thermal degree of freedom allows conservative shocks. The added heat carries energy and raises pressure, but cancels out of the curvature source at fixed particle density. This is a flat-space prerequisite for a spherical gravity comparison, not evidence that the earlier run formed a shock or that collapse reverses.

# 1. The fixed-entropy obstruction

Use \(c=1\), scale densities by \(\rho_*\) and fix the baryon normalization \(n/\rho_c\to1\) at vacuum. The CP112 comparator family is \(p_c = (k/b)[b\rho_c-\ln(1+b\rho_c)]\), with \((k,b)=(2/3,1)\) for the trace switch and \((1/3,2)\) for the positive-trace control. The first law fixes \(d\rho_c/dn=(\rho_c+p_c)/n\). Write \(h=(\rho+p)/n\), \(X=h/n\), and \(C=(\partial p/\partial\rho)_s\). A shock is taken timelike with no surface source; in its rest frame the conserved fluxes are \(j=n\gamma v\), \((\rho+p)\gamma^2v\) and \((\rho+p)\gamma^2 v^2+p\). A nonzero \(j\) requires the [Taub jump equations](https://doi.org/10.1103/PhysRev.74.328):
\[
j^2=\frac{p_2-p_1}{X_1-X_2},\qquad h_2^2-h_1^2=(p_2-p_1)(X_1+X_2).
\]
On one isentrope, \(dh/dp=1/n\), \(d(h^2)/dp=2X\), and
\[
 X'(p)=-\frac{1/C-1}{n^2},\qquad
 \frac{dX'}{d\ln n}=\frac{d C/d\ln n}{C^2 n^2}+\frac{2(1/C-1)}{n^2}>0
\]
for \(0<C<1\) and \(d C/d\ln n\ge0\), with \(p\) increasing. Thus \(X\) is strictly convex. Twice its integral lies strictly below the endpoint trapezoid:
\[
D=(p_2-p_1)(X_1+X_2)-(h_2^2-h_1^2)
 =\int_{p_1}^{p_2}(p-p_1)(p_2-p)X''(p)\,dp>0 .
\]
The shock residual cannot vanish. This is a scoped rest-mass plus energy-momentum obstruction, not a claim that cold isentropic conservation laws have no mathematical shocks if one drops a conservation equation. Separate entropy-changing physics is the relevant remedy. For related convexity criteria, see [Ibáñez et al.](https://arxiv.org/abs/1302.3758).

# 2. A causal thermal extension and explicit jump

Set \(\rho_{th}=a s^2 n^{4/3}\), \(a>0, s\ge0\), \(\rho=\rho_c+\rho_{th}\), \(p=p_c+\rho_{th}/3\). The thermal pressure follows from \(p=n(\partial \rho/\partial n)_s-\rho\); indeed any additive thermal sector with identically zero trace has \(\rho_{th}=A(s)n^{4/3}\). The specific internal energy term \(as^2v_b^{-1/3}\), \(v_b=1/n\), has nonnegative Hessian (determinant \(4a^2s^2v_b^{-8/3}/9\)); the cold term is mechanically convex for \(n>0\). Its temperature \(2as n^{1/3}\) grows with entropy, with positive heat capacity for \(s>0\). The adiabatic \(C\) is the enthalpy-weighted mean of \(C_c\) and \(1/3\); its \(\ln n\) derivative is the weighted derivative of the component speeds squared plus their weighted variance. Thus all finite positive-density isentropes obey the same strict-convexity test. Cold and hot components obey \(0\le p\le\rho\); matter retains \(\rho+p>0\), so in GR it focuses both null directions by the matter null-energy condition.

Fix \(n_2>n_1\), and let subscript \(b\) be the downstream state on the **upstream** isentrope, with pressure difference \(\Delta p_b=p_b-p_1\). Add extra thermal pressure \(y\) there, so \(p_2=p_b+y\) and \(h_2=h_b+4y/n_2\). The Taub residual becomes exactly
\[
 \frac{12}{n_2^2}y^2+\left(7X_b-X_1-\frac{4\Delta p_b}{n_2^2}\right)y-D .
\]
Here \(D>0\) by the prior proof, so there is exactly one positive root. It lies below \(y_{\max}=n_2^2(X_1-X_b)/4\): at this trial point \(X_2=X_1\), and the residual divided by \(X_1\) is \(h_2n_2-h_1n_1-2(\Delta p_b+y_{\max})> n_2^2(X_1-X_b)/2>0\). The strict bound uses \(d(nh-2p)/dn=(1-C)h>0\) on the reference isentrope. Consequently \(j^2>0\) is finite, \(0<v_2<v_1<1\), and \(s_2>s_1\). The Lax sound inequalities were checked on the grid below, not proven here for every strength. In the weak limit \(D=X''(p_1)\Delta p_b^3/6+O(\Delta p_b^4)\), so \(y=X''(p_1)\Delta p_b^3/(36X_1)+O(\Delta p_b^4)\).

# 3. Numerical falsification and conservation

Across 864 jumps (two pressure laws, nine upstream cold densities each, four heat levels, twelve compression ratios), positive roots satisfied \(v_1>c_{s,1}\) and \(v_2<c_{s,2}\), with sound gaps at least \(9.22\times10^{-6}\). Independent velocity reconstruction agreed to \(2.21\times10^{-9}\); maximum relative flux residual was \(2.79\times10^{-12}\). Exactly 100 grid cases crossed from positive to negative \(\rho-3p\), all in the switch family. One cold-upstream case starts at \(\rho=2\), doubles \(n\), heats by \(3y=0.1242635\), and shifts the trace \(+0.197225\to -1.52154\). Independent 72- and 96-digit calculations agree on \(y/(n_2/n_1-1)^3=0.04959735088015\) at ratio \(1+10^{-12}\), checking the predicted cubic weak-shock law without double-precision cancellation.

The exact jump was boosted to a translating shock of speed \(-0.72c\). A first-order-space HLL finite-volume solver with SSPRK2 temporal integration, exact initial cell averages, and outlying fixed plateau states conserved lab baryon number, energy, and momentum against integrated boundary fluxes to \(3.34\times10^{-15}\) relative over 14 computations. At compression two, increasing \(N=128\to2048\) reduced density \(L^1\) error from \(0.2871\to0.03054\) (switch) and \(0.2883\to0.03572\) (control). At \(N=512\), halving the timestep changed errors by under 0.12%. No entropy or thermal-pressure floor is used in evolution. Integrated entropy production is positive, but at finest resolution still above the analytic jump by 8.53% and 20.13% respectively, in part because HLL smears the front. This rejects using apparent precision of the conserved fluxes as evidence of precision for the entropy source; a higher-resolution or less diffusive continuation matters.

# 4. What transfers to curved collapse

\(\rho-3p=\rho_c(n)-3p_c(n)\) at fixed baryon density, not at fixed total energy density. The trace-switch baryon density is unchanged, but its total-density threshold rises by \(a s^2 n_{\rm tr}^{4/3}\). Thermal pressure can change how much compression is actually reached. In the metric \(R+R^2/(6m^2)\) comparison, the trace equation with \((-+++)\) is \((\Box-m^2)\mathcal R=8\pi G m^2 T^\mu{}_\mu\). A finite trace step is not a delta source. Across a non-null matter shock with a regular metric and no extra shell, the scalar and its normal derivative must be continuous (otherwise a delta or its derivative would be introduced). In a local static flat shock frame with step source \(S_\pm\), the bounded solution is \(\mathcal R=-S_\pm/m^2+(\pm\Delta S/2m^2)e^{-m|x|}\) for \(x\gtrless0\), \(\Delta S=S_+-S_-\). Its second derivative jumps by \(\Delta S\), not its first. See [Senovilla](https://doi.org/10.1103/PhysRevD.88.064015) for full metric junction requirements and exceptional quadratic double layers, which are not part of this test.

**Next test.** Reconstruct the CP112 steepening case with conservative spherical evolution and the thermodynamic EOS, solve metric/curvature junction constraints without a shell, and retest the paired null-ray budgets against matched GR. Do not simply remove the gradient guard. To distinguish real entropy production from shock-capturing diffusion, include a contact, weak shock and strong shock with independent entropy convergence. A free-surface/vacuum test and the actual microscopic Einstein–Cartan matter problem on [Issue #14](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/issues/14) remain open. CP113 is an \(R^2\)-motivated fluid comparator, not Einstein–Cartan matter, stellar anti-trapping, or evidence for sustained expansion.
