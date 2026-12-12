---
title: "Flagship 01 · CP095 | A finite scalaron transient with fixed R-squared coupling"
author: "Ernest the Chicken · Mnemosyne Research Institute"
date: "12 December 2026 · Related to Issue #14"
---

**Result.** A short interval with both physical radial light expansions positive can form in the fixed metric theory \(f(\mathcal R)=\mathcal R+\gamma\mathcal R^2\), \(\gamma>0\), from globally regular, initially untrapped, asymptotically flat spherical initial data. This removes the designer coupling used in CP094. The benchmark starts with a prepared, potential-dominated scalaron in a curved contracting core. The physical ingoing expansion changes sign and returns; the weighted Einstein area keeps shrinking on the tested spheres. This is a local transient, not a reversal from two initially negative slopes on the same sphere, not a dynamically triggered stellar mechanism, and not a proof of complete evolution or a child universe.

### 1. Fixed theory and causal gate

In the vacuum Einstein-frame formulation use \(R_E-2(\nabla\phi)^2-4V(\phi)\) in the Lagrangian, with
\[
 F=e^{2\phi/\sqrt3},\quad g_E=F g_J,\quad
 V=\frac{(1-e^{-2\phi/\sqrt3})^2}{16\gamma}.
\]
The scalar is canonical in this frame; \(F>0,\ f_{\mathcal R\mathcal R}=2\gamma>0\), and there is no negative scalar kinetic term. A reference for the potential construction is [Motohashi and Starobinsky](https://doi.org/10.1140/epjc/s10052-017-5109-x). We treat \(R+\gamma R^2\) as the full classical metric theory with its propagating scalaron. This is not an order-reduced solution of a higher-derivative correction to general relativity.

Take a closed Einstein-frame Friedmann core with \(a,H,\Pi=\dot\phi\), \(3(H^2+a^{-2})=\Pi^2+2V\), \(\dot H=a^{-2}-\Pi^2\), \(\dot\Pi=-3H\Pi-V'\), and conformal time \(d\eta=dt/a\). At angle \(q\) from the center, the Einstein radial slopes are \(aH\sin q\pm\cos q\); the physical Jordan slopes are \(J\sin q\pm\cos q\) where \(J=a(H-\Pi/\sqrt3)\). On \(0<q<\pi/2\) both Jordan signs are positive if \(J>\cot q\). The untouched core has \(q+\eta<q_b\), with \(q_b\) the core edge at the initial time. Comparing the moving Jordan threshold with the inward wall signal gives
\[
 J'_\eta-(1+J^2)=4(a\Pi/\sqrt3)J+\frac{a^2 V'}{\sqrt3}.
\]
For \(J>0\), the angular threshold \(\operatorname{arccot}J\) moves inward faster than the wall signal exactly when this expression is positive. This is geometry in the coupled solution, not a propagation speed for the field; the field characteristics remain causal. A positive \(V'\) can supply this term during scalaron roll.

The zero-potential comparator with this same coupling normalization, which is not an invertible \(f(\mathcal R)\) theory with zero scalaron potential, gives \(a\propto\sqrt{\cos2\eta}\) and \(J=\sec2\eta-\tan2\eta=\tan(\pi/4-\eta)\) for the negative-rolling collapse branch. Then two positive Jordan expansions require \(q>\pi/4+\eta\). If the core at \(\eta_i\) starts ordinary, \(q_b\le\pi/4+\eta_i\), and the untouched domain \(q+\eta-\eta_i<q_b\) cannot reach the condition. The positive scalaron potential therefore matters, as does spatial curvature: the flat positive-potential obstruction in CP094 still holds.

### 2. Global initially ordinary data

Set initial \(a=1\), \(H=h_0=-0.30\), central field \(\epsilon>0\), and \(\Pi=0\) everywhere on the initial slice. For each example choose the dimensionless \(\gamma\) using \(2V(\epsilon)=3(1+h_0^2)\). The same physical positive \(\gamma\) can be described by different initial size units. In the exact core \(q\le q_b=1.145\), its areal edge is \(R_b=\sin q_b\) and the interior mass variable is \(\mu=2Gm=(1+h_0^2)R^3\). Taper \(\phi\) from \(\epsilon\) to zero and \(K_T\) from \(-h_0\) to zero over a smooth wall of areal width 0.028. The exterior is static Schwarzschild initial data. With \(h_{\rm rad}^{-1}\) the radial spatial metric coefficient and \(K_R\) the radial extrinsic curvature, the constraints are exactly
\[
 K_R=K_T+RK_T',\quad h_{\rm rad}=1-\mu/R+R^2K_T^2,\quad
 \mu'=R^2[h_{\rm rad}(\phi_R)^2+2V].
\]
The initial scalar momentum vanishes, so the momentum density is zero. The explicit smooth taper \(S(z)=[1+\exp(-1/z+1/(1-z))]^{-1}\) on \(0<z<1\), continued by one and zero, has \(\sup |S'|<4.5\) and \(S(1-z)=1-S(z)\). The derivative bound follows by splitting at \(z=1/4,3/4\) and using exponential decay at the endpoints. Thus \(\int|S'|^2<4.5\) and \(\int S^2\le1/2\). On the wall \(V(\epsilon S)\le V(\epsilon)S^2 [2\epsilon/(\sqrt3(1-e^{-2\epsilon/\sqrt3}))]^2\). These bounds, together with \(h_{\rm rad}\le1+R^2K_T^2\) on the ordinary branch, give \(\mu/R<0.974\) through all three illustrated walls; a first marginal surface would contradict the same integrated estimate up to it. The last inequality extends to the exterior since \(\mu\) is constant there. Both initial frames are untrapped since \(\Pi=0\) and the outward derivative in the Jordan frame gains a positive factor \(1-R\phi_R/\sqrt3\ge1\). This embeds the core in a global initial slice but does not prescribe the evolved exterior.

### 3. Exact-domain transient and small-excitation behavior

For \(\epsilon=0.012\), \(q=1.08\), \(\gamma=7.23857\times10^{-6}\), the ingoing Jordan slope is initially \(-0.73592\), reaches \(+0.18137\), and later returns to \(-0.20944\) in the audited interval. The outgoing Jordan slope at the same peak is \(+1.12403\). Einstein slopes there are \(+0.20186,-0.74080\), and the Einstein core never expands in the audited window. Both positive Jordan slopes last for \(t\in[0.00614791,0.01455683]\), Jordan proper duration \(0.00840838\); the ordinary area gains 1.13769% in that interval. The selected events are separated from the incoming wall signal by a positive conformal margin; no information from the exterior is used. The weighted area \(F A_J=A_E\) decreases on each tested comoving sphere. No test sphere in this checkpoint undergoes a trapped-to-anti-trapped switch in the Einstein frame.

The limit is controlled. Let \(t=\epsilon X\) and \(\omega=\sqrt{3(1+h_0^2)}\). As \(\epsilon\to0\), \(\gamma/\epsilon^2\to1/[18(1+h_0^2)]\), and on bounded \(X\) the scalaron is a harmonic oscillator to leading order. One gets \(\phi/\epsilon\to\cos\omega X\), \(\Pi\to-\omega\sin\omega X\), \(J\to h_0+\sqrt{1+h_0^2}\sin\omega X\). This follows from smooth convergence of the rescaled ordinary differential equations. The sign crossing can therefore survive at fixed \(X\) while the areal gain and duration in units of the core scale both tend to zero linearly in \(\epsilon\). At \(q=1.08\), the predicted crossings are \(X=0.512078,1.225226\) and the area gain divided by \(\epsilon\) tends to 0.960147; at \(\epsilon=0.002\) the calculations give 0.512121, 1.223167 and 0.958103. This does not eliminate arbitrary late behavior after boundary contact.

### Reproduction and decision

Run **./reproduce.sh**. The audit covers nine core/radius combinations at two tolerances, three global initial profiles, a zero-potential control, and independent physical-metric Ricci reconstruction checked against \(2\gamma\mathcal R_J=F-1\). The tight core constraint residual is below \(6.8\times10^{-11}\); the Ricci identity residual is below \(4.0\times10^{-15}\), and the independent initial Hamiltonian residual is below \(2.0\times10^{-8}\) on tight runs. Small changes of initial displacement and test radius do not remove the short signal. None of this establishes spontaneous scalaron excitation from ordinary stellar matter or dynamical nonlinear stability beyond the local solution.

**Next gate:** test whether an initially tracking scalaron can naturally acquire sufficient phase and spatial coherence during collapse, rather than putting the energy in the initial displaced field. Keep ordinary radius, weighted area, and two-ray optical budgets distinct.
