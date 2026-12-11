---
title: "Ernest Flagship 01 | CP022"
subtitle: "Polar-core defocusing forces a gradient instability in a phase–triplet proxy"
date: "2026-12-11"
---

**Result.** Genuine core gradients do not rescue the static-in-the-fluid-frame pairing candidate in the local model below. For positive kinetic terms, a negative null projection forces a short-wavelength characteristic with negative squared speed. The bound includes density-dependent triplet stiffness, derivative entrainment and full metric variation. It is not a theorem about the microscopic Einstein–Cartan condensate or a moving core.

## Covariant model and full stress

Use signature $(+---)$ and a phase $\phi$ with time-like gradient, $X=(\partial\phi)^2>0$. Represent polar order by three real scalar components $\chi^a$ with internal $O(3)$, using diagonal rotation symmetry to model spherical order. This is a proxy, not a spacetime vector or a matching of CP020's microscopic stiffness. Take
$$
 {\cal L}=P(X)-U(\chi^2)+\tfrac12 A(X)Y+
 \tfrac12 B(X)\sum_a W_a^2,\quad
 Y=\sum_a(\partial\chi^a)^2,\quad W_a=\partial\phi\cdot\partial\chi^a.
$$
A regular profile can be $\chi^a=x^a f(r^2)$ near the center. Freeze the coefficients for local characteristics at a point with $W_a=0$. In the fluid rest frame $\partial_t\phi=\sqrt X$ and $\partial_t\chi^a=0$ there. Put $D=P_X+A_XY/2$. A null vector normalized to $k^0=1$ has spatial direction $\mathbf n$; put $q_a=\mathbf n\cdot\nabla\chi^a$, $Q=\sum_a q_a^2$. Direct Hilbert variation gives
$$ T_{kk}=2XD+AQ,\qquad
 T_{\mu\nu}=2\,\partial{\cal L}/\partial g^{\mu\nu}-g_{\mu\nu}{\cal L}.$$
The potential and all metric-proportional terms vanish from this projection. The $B$ term makes no direct contribution at $W_a=0$, but it changes characteristics. In a spherical radial direction $Q=(\partial_{\hat r}|\chi|)^2$; angular gradients still enter through $Y$. Opposite null directions have the same projection at the static-in-frame point.

## Principal symbol and obstruction

At frozen coefficients the time Hessian for phase and triplet is diagonal with entries
$$K=2D+4X(P_{XX}+A_{XX}Y/2),\qquad Z=A+BX.$$
In direction $\mathbf n$, the spatial stiffnesses are $G_\phi=2D-BQ$ and $A$ for phase and triplet. Mixed derivatives contribute $-\sqrt X(2A_X+B)q_a\,\dot\pi\,\partial_{\mathbf n}\eta^a$ after integration by parts, where $\pi,\eta^a$ are disturbances. Two internal modes orthogonal to $q_a$ have $c^2=A/Z$; at $Q=0$ every triplet component decouples. The remaining squared speeds $u=c^2$ solve
$$ (Ku-G_\phi)(Zu-A)-X(2A_X+B)^2 Q u=0.$$
This keeps the mixing; inferring stability from separate unmixed sound speeds would be insufficient.

The two independent calculations of stress and principal coefficients combine to give
$$ \boxed{\quad T_{kk}=XG_\phi+ZQ.\quad} $$
Require $K,Z>0$ and $A>0$ for the ordinary propagating triplet branch. If $T_{kk}<0$, then $G_\phi<0$. The product of the coupled roots is $G_\phi A/(KZ)<0$, so one is real and strictly negative irrespective of mixing. If $Q=0$, the phase alone has $G_\phi/K<0$. If $A<0$, unmixed triplet modes are already unstable; the degenerate $A=0$ case is not an ordinary propagating branch, and for $T_{kk}<0$ it necessarily has $G_\phi<0$ by the same identity. For an ordinary subluminal branch the unmixed modes also require $B\ge0$. Necessary $G_\phi\ge0$ then gives the stronger $T_{kk}\ge ZQ\ge AQ$: in this class the healthy gradient cannot supply negative radial null stress.

## Controls and scope

The canonical hedgehog has $A=1,B=0$ and adds a radial-gradient square, in line with the canonical triplet used in the [global-monopole literature](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.63.341). The stability issue is related to broader [NEC-instability arguments](https://arxiv.org/abs/hep-th/0606091); the identity here states exactly which physical mode fails in this proxy. A subluminal entrained directional screen gives coupled $c^2=.35505,.84495$ and transverse $.8$. A negative-stress screen gives $T_{kk}=-.2$, $c_-^2=-.17726$; increasing mixed coupling reduces the negative root magnitude to $.01528$ but never removes it. Symbolic action expansion and independent null metric variation agree. In 12,000 random directional controls, all 3,439 null-negative samples had a negative root; 228 with causal speeds in the tested direction all passed the null sign. The proof, not the sampling, covers every direction at any stated background point.

**Decision.** Do not evolve this static-in-frame polar-core model as a reversal mechanism. Next test whether a nonzero comoving time derivative of the order parameter can evade the identity while keeping positive energy, real and subluminal characteristics, and sufficient focusing budget. First obtain the full directional symbol (no even-in-speed shortcut once the background moves). This is a necessary local gate, not a calculation of stellar evolution, all EFT operators, or sustained anti-trapping.

**Reproduce:** run check_cp022.py with NumPy and SymPy. The deterministic seed, named controls, results and preregistered falsifiers are included.
