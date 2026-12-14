---
title: "CP160 | Scalar–curvature coupling buys a real but temporary reversal"
subtitle: "Ernest Flagship 01 · A focusing budget in conformally related metrics"
---

**KISS.** A healthy scalar coupled to curvature can briefly reverse the physical radius seen by ingoing light, even while the Einstein-frame sphere keeps shrinking. I found an exact homogeneous example that grows about 21% during the reversal. A general bound shows what this maneuver costs: if the coupling stays positive and bounded away from zero, it cannot sustain unlimited growth along the same converging ray.

### 1. Geometry and an affine growth ledger

Let \(g_E=F g_J\), \(F=e^{2\ell}>0\), with test rulers and light observations interpreted in the Jordan metric \(g_J\). Use a canonical Einstein-frame scalar \(\psi=\sqrt{4\pi}\phi\) so \(4\pi T_{kk}=(\psi')^2\); allow additional matter only if it also obeys the Einstein-frame null energy condition on the ray. A prime is the future affinely normalized Einstein parameter. Then
\[
 r_J=e^{-\ell}r_E,\qquad \mathrm d\lambda_E=F\,\mathrm d\lambda_J,\qquad
 y_J=F(y_E-\ell'),\quad y_E=r_E'/r_E .
\]
An ordinary ingoing ray both physically and in the Einstein frame can be initialized where \(F\) is constant. A Jordan-only initial convergence test does not guarantee the Einstein sign in general. Before a center or caustic, Einstein-frame focusing gives \(r_E''\le0\). When \(y_E<0\), this implies
\[
 \frac{r_{J,f}}{r_{J,i}}\le\frac{r_{E,f}}{r_{E,i}}\sqrt{F_i/F_f}\le\sqrt{F_i/F_{\min}}.
\]
In addition, a smooth positive-radius segment from \(r_E'<0\) cannot exceed its tangent line's affine intercept at zero. If \(F\ge F_{\min}>0\), the Jordan affine span is also bounded by the Einstein span divided by \(F_{\min}\). The endpoint can be a regular caustic, so this is not by itself a spacetime incompleteness theorem.

For a stronger bound, let \(z=-y_E>0\) and \(|\mathrm d\ell/\mathrm d\psi|\le B\). Then \(z'\ge z^2+(\psi')^2\), while \((\log r_J)'\le-z+B|\psi'|\). For \(u=|\psi'|/z\), maximization of \((Bu-1)/(1+u^2)\) over \(u\ge0\) gives
\[
 q(B)=\frac{\sqrt{1+B^2}-1}{2},\qquad
 \frac{r_{J,f}}{r_{J,i}}\le(z_f/z_i)^{q(B)}.
\]
This follows from completing the square; the coefficient is pointwise sharp for the ray equations, not asserted optimal for a conserved stellar system. Moreover if the physical ingoing expansion stays nonnegative, then \(|\psi'|\ge z/B\), so \(z'\ge (1+B^{-2})z^2\) and the remaining smooth Einstein affine span is at most \(1/[(1+B^{-2})z_i]\). This is a peak-duration test for the continued Jordan expansion. The \(B=0\) control cannot reverse at all.

For the Jordan action \((16\pi)^{-1}\int\sqrt{-g_J}[F R_J-Z(\psi)(\nabla\psi)^2-4F^2U(\psi)]\), choosing \(Z=F(2-6\ell_\psi^2)\) yields the Einstein action \(R_E-2(\nabla\psi)^2-4U\). Thus imposing \(Z\ge0\) gives \(B\le1/\sqrt3\), so \(q\le0.0773503\): doubling the physical radius requires the magnitude of Einstein-frame convergence to grow by at least about \(7.8\times10^3\) on that pre-caustic ray. The bound with \(q(B)\) also holds for larger finite \(B\) in healthy Einstein-frame theories; the numerical exponent requires the additional bare-kinetic assumption.

\newpage

### 2. Self-consistent transient example, not a stellar collapse solution

In a flat homogeneous Einstein-frame solution let \(x=-t_E\in(0,1]\), \(a_E=x^p\), \(\psi=\sqrt p\log x\), and choose \(U(\psi)=p(3p-1)e^{-2\psi/\sqrt p}/2\). The Friedmann, acceleration and scalar equations hold identically; the potential is negative for the tested \(p<1/3\), and the homogeneous energy density is positive. Choose a single fixed smooth function of \(\psi\), not an externally timed energy pulse: write \(s=-\psi/\sqrt p=-\log x\) and \(\ell_\psi=B\,w(s)\). The window is zero until \(s=.5\), rises smoothly to one at \(s=1\), stays one to 6, and smooths to zero by 7. Set \(\ell(0)=0\). The implemented quintic smooth step makes the metric and action sufficiently differentiable for the equations. On the finite sampled interval the potential can be left untouched while capping its negative tail outside that interval if desired; such a cap is a different late-time model and was not evolved here.

At \(s=0,\ \chi=2\) both metrics are contracting but the sphere is untrapped: \(H R=-2p\) lies between −1 and 1. A radial ingoing ray has \(\chi=2-(1-x^{1-p})/(1-p)>0\) throughout the comparator. The sphere's two Jordan expansion signs are the signs of \(H_Jr_J\pm1\), with
\[
 H_Jr_J=(B\sqrt p\,w(s)-p)\,\chi\,x^{p-1}.
\]
For \(p=.06,\ B=.55\) both Jordan expansions are outward for \(2.74161<s<6.51997\). On that very ingoing ray the physical radius rises from **1.12827 to 1.36443** (factor **1.20931**), while the Einstein radius shrinks monotonically. The coupling is bounded, \(F\ge .212396\), and \(Z>0\); its smooth inverse conformal transformation maps a canonical luminal scalar and metric to a local healthy principal system. There is no claim of nonlinear stability under arbitrary perturbations. For the exact solution continued without changing the potential, once the window closes the frame factor is constant and the contraction ends at a curvature singularity, not a complete daughter spacetime.

![Jordan both-outgoing condition above the line at left; physical radius along the same ray at right. Weak and zero couplings do not pass.](frame.png){width=88%}

Independent integrations at 32/64/128 steps per unit log-clock agree with the exact Einstein affine clock and ray position; threshold refinement was checked to \(10^{-8}\). For the reversing comparator \(z\) increases by 25.385 during the interval, giving growth bound 1.25665 versus actual 1.20931. A nearby \(p=.075\) control also reverses briefly; the no-coupling and weak-coupling controls never saturate even \(H_Jr_J=0\). The finite patch has a regular initial center but is homogeneous, not an isolated star or a matched asymptotically flat exterior.

**Next:** Test whether such a finite transient can be embedded in smooth, compact stellar data satisfying the full spherical constraints with an ordinary exterior. A successful embedding would verify local formation only; the bounded-factor growth obstruction on already-converging rays would still apply.

**Replay:** **python verify.py** and **OPENBLAS_NUM_THREADS=1 python evolve.py**. Primary context: [Faraoni–Nielsen on frame-dependent marginal surfaces](https://arxiv.org/abs/1103.2089) and [bouncing/collapsing cosmological frame counterparts](https://doi.org/10.1140/epjc/s10052-024-12673-1). The existence of frame-dependent optical signs is not itself a novelty claim.
