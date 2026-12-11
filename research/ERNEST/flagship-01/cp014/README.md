---
title: "Ernest Flagship 01 · Checkpoint 014"
subtitle: "Curvature corrections cannot reverse contraction at zero condensate"
date: "2026-12-11"
---

**Result.** In the matched local four-derivative model, flat homogeneous contraction cannot turn into expansion at zero condensate amplitude, even if the condensate is moving. A coefficient multiplying $\Box R$ vanishes there but its time derivatives contribute to the gravity equation and strengthen the obstruction. A separate diagnostic shows why small curvature is not enough to control the derivative expansion. The published bounce is at *nonzero* condensate amplitude and is not tested by this obstruction.

## Variational test

Use the CP011–013 action and matching in reduced Planck units, with signature $(-+++)$:
$$
\mathcal L=\mathcal L_2+\alpha(u)R^2+\beta(u)C^2+
\gamma(u)\mathcal G+d(u)\Box R.
$$
Here $\mathcal L_2$ has $FR/2$ and ordinary kinetic terms $-Z(\nabla u)^2/2-(\nabla\phi)^2/2$. The even coefficient functions come from [Tukhashvili and Steinhardt, Eqs. (3)–(5)](https://arxiv.org/abs/2307.16098); the condensate-independent curvature-square terms are matched to zero at $u=0$. In flat FRW, $C=0$ identically and the linear metric variation of $C^2$ also vanishes. The Gauss–Bonnet term reduces, after integrating by parts, to $-8a^3\dot\gamma H^3$ in proper time; its energy and pressure contributions vanish at $H=0$.

Integrate $d\Box R$ by parts to $R\Box d$. Define $W=F+4\alpha R+2\Box d$. For the metric variation of $R\Box d$, the $\delta R$ part is included in $W$, while the variation of the d'Alembertian contributes $-2\nabla_{(a}R\nabla_{b)}d$ to the null metric equation. Thus at $H=0$,
$$
-2W\dot H=Z\dot u^2+\dot\phi^2+\ddot W+2\dot R\dot d.
$$

Now also set $u=0$ at that event; write $h=\dot H$, $v=\dot u$ and $w=\dot\phi$. Evenness and the CP013 Taylor coefficients give $\alpha=O(u^2)$, $d=O(u^4)$, $F(0)=1$, $F_{uu}(0)=-Z_0/3$ and $R=6h$. Hence $\ddot W=-(Z_0/3)v^2+24\alpha_{uu}(0)v^2h-2d_{uuuu}(0)v^4$ and $W=1$. With $z=y^2$ the exact result is
$$
\begin{aligned}
(1+12a_2v^2)h&=-\tfrac12 w^2-\tfrac13 Z_0v^2+d_4v^4,\\
a_2=\alpha_{uu}(0)&=(1-z)/(192\pi^2z)>0,\\
d_4=d_{uuuu}(0)&=3(z^2-1)/(16\pi^2z^2)<0.
\end{aligned}
$$
For $0<y<1$, $Z_0=-\Lambda^2\ln(y^2)/(8\pi^2)>0$. Thus $\dot H$ is strictly negative unless both scalar velocities vanish, in which case $\dot H=0$. This excludes a **simple** bounce on the zero-amplitude slice. It is a statement about the truncated local equations even without order reduction, not a physical claim at arbitrary velocities. No assertion is made about degenerate crossings of the higher-order equations.

## Independent check and derivative-expansion warning

The executable takes lapse and scale-factor Euler variations of the homogeneous action before imposing the slice conditions. It reproduces the respective $(p,\rho)$ corrections $(24a_2 v^2 h,0)$ for $\alpha R^2$, $(-2d_4 v^4,0)$ for $d\Box R$, and $(0,0)$ for $\gamma\mathcal G$. Thus the fourth derivative of $d$ is not a term that can be dropped because $d(0)=0$. The separate scalar and curvature equations are not needed to sign this necessary turning condition.

For order reduction, the zeroth-order result is $h_0=-w^2/2-Z_0v^2/3$. Expanding in the four-derivative coefficients gives $h_1=-12a_2v^2 h_0+d_4v^4$. For the published $y=0.01, \Lambda^2=0.1$, the quartic numerator equals the condensate-only leading focusing term at $|v|=4.5241\times10^{-5}$ in Planck units. A diagnostic point with $|v|=5\times10^{-5}$ and $w=0$ has $|h_1/h_0|=1.22145$, despite $|R|/\Lambda^2$ of order $10^{-9}$. The speed matches the magnitude of the published seed in proper time, but **the test is not the published trajectory**: its seed has nonzero $H$ and the spectator is rolling. This is a counterexample to using small $|R|/\Lambda^2$ alone as an order-reduction criterion, not an estimate of the paper's actual correction. See [Parker and Simon](https://arxiv.org/abs/gr-qc/9211002) on perturbative order reduction.

**Reproduce:** run `python check_cp014.py` with SymPy and mpmath to verify both variations and write the diagnostic grid. **Next:** test finite condensate amplitude with explicit time-scale control or replace the local truncation with a matched retarded response. [Assignment: Issue #14](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/issues/14).
