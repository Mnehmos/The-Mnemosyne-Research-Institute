---
title: "CP162 | Compact transient without a negative potential"
subtitle: "Ernest Flagship 01 · Closed stiff-scalar core, causal proof, and a finite endpoint"
---

**KISS.** Positive spatial curvature lets the compact core briefly reverse both physical light-ray expansions without the negative potential used last time. The source is a massless scalar with positive kinetic energy; in the Einstein description it satisfies the dominant energy condition. The physical radius grows **1.72%** during the reversal, then the same ray still reaches a singularity. This is not sustained expansion.

### 1. Assemble regular compact data

Use CP160's frame relation \(g_E=F g_J\), \(\ell=\log(F)/2\), with \(\psi=\sqrt{4\pi}\phi\) canonical in Einstein variables. Set the potential identically zero. The closed stiff solution is
\[
 a_E(\eta)=\sqrt{\sin(2\eta)/\sin(2\eta_i)},\qquad
 \psi=-\frac{\sqrt3}{2}\log\!\frac{\tan\eta}{\tan\eta_i},
 \qquad \pi/4<\eta_i\le\eta<\pi/2.
\]
Then \(\psi_{,\eta}=-\sqrt3/\sin(2\eta)\) and \(\mathfrak h=-a_E H_E=-\cot(2\eta)\ge0\). The Friedmann equation \(3[(a_{E,\eta}/a_E)^2+1]=\psi_{,\eta}^2\) and \(a_E^2\psi_{,\eta}=\text{constant}\) validate the exact background. The stress is canonical, with \(p_{\rm scalar}=\rho_{\rm scalar}\ge0\) in the homogeneous core; the potential-free canonical scalar also satisfies the dominant energy condition away from homogeneity in Einstein variables. The Jordan gravitational effective source need not obey it.

At \(\eta_i=\pi/4+.025\), keep the homogeneous initial slice for \(0\le\chi\le\chi_b=1.2\). The areal radius is \(r=\sin\chi\) on this slice. Use the areal gauge of CP161 with \(A=1-2m_3/r\) and \(M=m_3+r^3 k_T^2/2\). Initially \(\psi=0\) everywhere and \(F=1,\ nF=0\), so \(j_r=0\) and the constraints simplify to
\[
 k_L=k_T+rk_T',\qquad M'=\tfrac12r^2(n\psi)^2.
\]
In the core \(k_T=\mathfrak h_i\), \(n\psi=-\sqrt{3(1+\mathfrak h_i^2)}\), \(M=(1+\mathfrak h_i^2)r^3/2\) and \(A=1-r^2\). Smoothly taper both velocities to zero by \(r=.95\) with a fixed flat-ended step. There is no thin shell. Outside the support the initial data are exactly time-symmetric Schwarzschild with mass \(M(.95)\). The entire slice is regular and asymptotically flat. Because \(|n\psi|\) nowhere exceeds its core value, \(2M/r\le(1+\mathfrak h_i^2)(.95)^2<.905\) throughout the support, and compactness decreases outside; this certifies untrapped round spheres and \(A>0\) globally. Numerical maximum compactness is 0.88194, with ADM mass 0.415445 in units \(a_E(\eta_i)=1\).

### 2. Which direction does the light go?

Fix a smooth function of the scalar, not an externally prescribed time-dependent stress: \(\ell_\psi=B w(\eta(\psi)-\eta_i)\), where \(\eta(\psi)=\arctan(\tan\eta_i\,e^{-2\psi/\sqrt3})\). For \(B=.55\) let \(w\) grow from zero after elapsed conformal time .006 to one at .025, stay one until .090, and return to zero by .140. Use the smooth sigmoid of CP161. Then \(Z=F(2-6\ell_\psi^2)>0\) in the bare Jordan action and the invertible transformation recovers the canonical luminal Einstein principal system. This local characteristic check is not a nonlinear stability result.

Along a future ingoing ray from \(\chi_i=1.10\), \(\chi=\chi_i-(\eta-\eta_i)\). The Jordan expansion signs are those of
\[
 (-\mathfrak h+\sqrt3 B w\sqrt{1+\mathfrak h^2})\sin\chi \ \pm\cos\chi .
\]
The full past ball of any such sphere projects within \(\chi_i<\chi_b\) on the initial slice. By domain of dependence the compact data therefore produce the exact transient without knowing the subsequent exterior. Both Jordan signs are positive for elapsed conformal time **.0168646–.1030602**. The physical radius rises **.884197 to .899441**. The Einstein ingoing expansion stays negative and the Einstein outgoing expansion is positive over this interval. The zero- and weak-coupling controls do not reverse. Two nearby core/starting choices and three resolutions were checked.

\newpage

### 3. What positive curvature buys, and where it stops

For any homogeneously contracting positive-curvature core with \(U\ge0\) and \(Z\ge0\), Friedmann and \(|\ell_\psi|\le1/\sqrt3\) imply \(a_E(H_E-\dot\ell)\le\sqrt{1+\mathfrak h^2}-\mathfrak h\). Thus, on the near hemisphere, both physical expansions can be positive only if
\[
 \cot\chi < \sqrt{1+\mathfrak h^2}-\mathfrak h,\qquad
 2M_E/r_E > \frac{1+\mathfrak h^2+\mathfrak h\sqrt{1+\mathfrak h^2}}{2}.
\]
This requires \(\chi>\pi/4\); a flat-core result does not carry over. If the Einstein sphere must also remain untrapped during reversal, \(\mathfrak h<1/\sqrt3\) is necessary in this class. This is an upper estimate on expansion, not an existence claim for every compactness inside that window.

![Radius along the protected ray and the signs of the physical null expansions. Green marks the transient; the Einstein radius keeps falling.](closed.png){width=88%}

At late times \(F\) is constant, with minimum **0.82442**. The ingoing ray tends to \(\chi=.33960>0\) at the crunch inside the protected core, and reaches it at finite Jordan affine time **0.56265** in the common initial normalization. The Einstein curvature invariant \(R_{abcd}R^{abcd}=60(H_E^2+1/a_E^2)^2\) diverges, so it diverges in the constant-\(F\) Jordan metric too. No coordinate reset or regular center crossing ends the ray. Exterior trapping, event horizons and visibility were not evolved.

Even without switching off, any coupling with \(|\ell_\psi|\le1/\sqrt3\) has \(a_J=e^{-\ell}a_E\le C\sqrt{\sin(2\eta)\tan\eta}=C'\sin\eta\) near the crunch. In this particular closed massless core it cannot grow without bound or acquire infinite Jordan proper or null affine duration. At saturation one can make the physical metric smooth for a while by setting \(a_J\propto\sin\eta\), but only at the expense of \(F\propto\cot\eta\to0\); a vanishing gravitational kinetic coefficient is not a demonstrated regular continuation of the coupled fields.

**Next:** Test the apparently smooth \(F\to0\) endpoint at the level of the principal equations and perturbations, not by inspecting just the background curvature. If continuation loses a well-posed metric degree of freedom, rule out that escape within this family and move to a genuinely new mechanism.

**Replay:** **python verify.py** and **OPENBLAS_NUM_THREADS=1 python evolve.py**. Related primary sources: [Christodoulou on spherical scalar collapse](https://doi.org/10.1002/cpa.3160440305) and [Faraoni–Nielsen on conformal horizons](https://arxiv.org/abs/1103.2089). No assertion that an ordinary stellar material realizes this nonminimal scalar.
