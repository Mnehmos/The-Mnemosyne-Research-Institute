# CP229 | Why the pressure-driven rebound ends

**Levario Ramirez · 15 December 2026**

**Bottom line.** The causal pressure layer in [CP228](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/249) really can turn a slowly infalling shell. In this evolution, the pressure disturbance then leaves as sound and the shell falls inward again. In the thin-layer limit the shell loses both the extra velocity and the extra displacement after the disturbance passes. Two smooth comparison profiles without the layer formed a marginal sphere before any rebound was seen. An exact mass-balance argument also rules out two-way expansion in this neutral, nonradiating, nonnegative-radial-pressure class. It does not rule out other matter models.

## 1. Evolve the fluid; do not hold the pressure layer in place

Use spherical, neutral Einstein–Euler evolution with $p=\rho/3$, sound speed $c_s=1/\sqrt3$, and coordinate $r$ labeling fluid shells. The radius $R$, mass $m$, and proper areal speed $U$ obey the isotropic specialization of [Musco and Papanikolaou, Eq. (8)](https://arxiv.org/pdf/2110.05982#page=2). With $F=1-2m/R$, $W^2=F+U^2$, $B=R_r/W$ and lapse $\alpha=(\rho/\rho_*)^{-1/4}$ on the common coordinate clock, the equations used are
\[
 R_t=\alpha U,\qquad m_t=-4\pi\alpha pR^2U,\qquad
 U_t=\alpha\left[-\frac{m}{R^2}-4\pi pR-\frac{W^2}{4R_r}\partial_r\log\rho\right],\quad
 \rho=\rho_i\left(\frac{B_i r^2}{B R^2}\right)^{4/3}.
\]
The last identity conserves the comoving current with density proportional to $\rho^{3/4}$. The initial mass gradient is enforced by setting $\rho_i=(m_i)_r/(4\pi r^2)$ and the momentum constraint by choosing $K^\theta{}_\theta=-U_i/r,\ K^r{}_r=-(U_i)_r$ in the usual minus sign convention for extrinsic curvature. The inward velocity is uniform on the numerical annulus and can be smoothly tapered outside it on a regular slice; the computation does not model the full star. As a continuum check, the evolution gives $W_t/W=U\alpha_r/R_r$ and $B_t/B=\alpha U_r/R_r$. Then $(\alpha p)_r=-\rho\alpha_r$ and energy conservation give $\partial_t[m_r-4\pi\rho R^2R_r]=0$. Numerical runs monitor that mass constraint independently of the evolved mass variable.

## 2. Thin layer: an outgoing acoustic pulse has no lasting central lift

The CP228 initial mass profile is $m_i=m_0-Kh^2\eta((r-1)/h)$, where $m_0=3\sqrt3(1-\delta)r^3/[2(1+2r^2)^{3/2}]$, $h=\delta^2/100$, and $\eta(x)=\tfrac12x^2 e^{1-1/(1-x^2)}$ for $|x|<1$ and zero otherwise. Thus $F_i(1)=\delta$. At $r=1$, $\rho_*=(1-\delta)/(8\pi)$ and $K=16\pi\rho_*\lambda G_\delta/\delta$, with $G_\delta=2(1-\delta)/3$. The positive witness takes $\lambda=2$; the pressure-layer-free control takes $\lambda=0$. Set $T_*=h/\sqrt\delta$, $s=t/T_*$, $x=(r-1)/h$, $R=r+T_*^2Y$, and $U=T_*u$. Initialize $Y=0$ and $u=-k$.

On fixed rescaled intervals with bounded fields and derivatives, $F/\delta\to1$, $\alpha\to1$. To leading order $\log(\rho/\rho_*)=-4\lambda G (h/\delta)\eta'(x)-\tfrac43(h/\delta)Y_x+o(h/\delta)$, where $G=2/3$. Substitution gives the formal local limiting wave equation, $Y_{ss}-c_s^2Y_{xx}=-G+\lambda G\eta''(x)$. Its solution differs from the layer-free evolution by
\[
 \Delta Y(x,s)=\frac{\lambda G}{2 c_s^2}[\eta(x+c_s s)+\eta(x-c_s s)-2\eta(x)] .
\]
At the central shell $x=0$, $u=-k-Gs+\lambda G\eta'(c_s s)/c_s$. Both $\Delta Y(0,s)$ and its time derivative vanish for $s\ge1/c_s$, once the two compact sound disturbances have left. This is exact for the limiting wave problem, not an exact cancellation theorem for the finite-gap nonlinear system. Rebound becomes increasingly weak in radius units: the scales for the short impulse and displacement are $T_*\propto\delta^{3/2}$ and $T_*^2\propto\delta^3$, respectively. The zero-kick limiting maximum is 0.21586 in scaled velocity, so a kick $k=0.10$ turns twice (through zero at $s=0.1550$ and $0.7222$); $k=0.35$ never turns outward. These are thresholds in the specified shrinking-layer family, not bounds for arbitrary physical infall.

![Left: local evolution at $\delta=10^{-3}$, compared with the acoustic limit and a layer-free control. Shading marks the positive-velocity interval. Right: independent broad, initially infalling profiles reach the marginal condition.](pressure_pulse.png){width=98%}

\newpage

## 3. Independent checks, comparison against broad collapse

The nonlinear integrator resolves the shrinking layer with a scaled mesh, centered spatial differentiation and fourth-order Runge–Kutta on a shared lapse. Initial mass and compactness are fully matched at the central shell between thin-layer and layer-free runs. The thin cases cover $\delta=10^{-4}$ to $0.1$, $0\le s\le3$, and include mesh, half-step, wider-annulus, and second-order derivative controls. The wider box and half-step agree at $\delta=10^{-3}$ to better than $10^{-10}$ in the two tabulated turn times. At 384 cells per layer half-width the $\delta=10^{-3}$ peak is $u=0.116031$ for $k=.10$; the positive interval is $s\approx0.155$ to $0.723$. At $\delta=10^{-4}$ it is $0.115865$, with crossings near $0.155$ and $0.722$. No $k=.35$ or layer-free short-time control turns outward. Sampled $F$ stays positive; in the two refined runs the smallest $F/\delta$ exceeds $0.99999999$ and $R_r$ stays above $0.99996$.

The returning edge of the narrow disturbance is harder to resolve than the first turnaround. At $\delta=.001$, the maximum center-waveform difference attributable to the matched discrete acoustic stencil drops from 0.291 at 24 cells per half-width to 0.000298 at 384. At fixed fine mesh, the remaining finite-gap difference from that same discrete solution scales approximately as $4.5\delta$, dominated by the background acceleration correction; this is numerical agreement, not a uniform convergence estimate. At $s=3$ the refined pulsed and unpulsed center velocities differ by about $1.4\times10^{-8}$ in scaled units and the displacements by less than $5\times10^{-11}$ in their scaled units at the two smallest refined gaps. No long-time error bound follows. The largest audited absolute mass-gradient residual amongst narrow cases is $2.6\times10^{-8}$ on the coarsest grid, falling strongly with refinement. Roundoff-level residuals do not alone certify the discretization.

**Broader control.** Remove the narrow layer, set $U_i=-0.02$ on a much wider annulus, and evolve the smooth $m_0$ profile with radial scale $h=0.08$. Unlike the short-time control, these runs last to the first sampled marginal crossing in the monitored annulus $|x|\le2.5$. The time below is the common coordinate time in units of the initial test radius; each bracket comes from adjacent saved states, not interpolation to an exact horizon.

| Initial central gap | First marginal bracket | Maximum outward-pressure / gravity ratio | $U$ at minimum-gap sphere at stop |
|---:|---:|---:|---:|
| 0.03 | 0.2356–0.2402 | 0.07883 | −0.1729 |
| 0.10 | 0.4958–0.4984 | 0.19971 | −0.3029 |

Changing mesh and widening the annulus retains both brackets. At the stop $R_r>0.94$ in the monitored region, the largest absolute mass-gradient residual is below $2.4\times10^{-12}$, and radial density gradients remain finite and consistent across resolved runs. This records no shock before that guard in the monitored patch; this smooth solver is not a shock-capturing method. The comparison does not exclude other initial profiles that form steep gradients on their way to trapping. The earlier radiation-fluid calculations of [Musco, Miller and Rezzolla](https://arxiv.org/abs/gr-qc/0412063) already exhibit both re-expansion and black-hole formation in other initial-data families. The specific result here is the calibrated pulse budget for CP228, not the discovery that radiation fluids can rebound.

## 4. A shell moving outward is not two-way expansion

The future null expansions in comoving normalization are $2(U+W)/R$ and $2(U-W)/R$. The short rebound keeps them of opposite signs. At the marginal stop of both broad runs the early-trapped sign is convergence of both future families, not expansion. In this neutral perfect fluid, $T_{kk}=(\rho+p)(u_\mu k^\mu)^2>0$ for nonzero null $k$. The spherical affine Raychaudhuri equation gives $d\theta/d\lambda=-\theta^2/2-8\pi T_{kk}$, so a converging radial ray does not start expanding along its regular continuation before a caustic. This is an established focusing check, not a statement about re-emergence after a caustic or global causal completeness.

**Exact obstruction in this matter class.** For any neutral, spherical, nondissipative fluid with nonnegative radial pressure, the same mass conservation law gives
\[
  D_\tau F = 2U\left(\frac{m}{R^2}+4\pi p_r R\right).
\]
This equation is valid even with anisotropic pressure, by the same source equations. A sphere where both future null expansions are positive has $F<0$ and $U>0$. On any connected interval of a shell's history with $F<0$, $U$ cannot change sign ($U^2=W^2-F>0$) and $m>R/2$. If $U>0$ there, $F$ is strictly increasing. That interval therefore cannot start from $F=0$ on an initially untrapped shell. Thus no initially untrapped shell in this model enters the two-way expanding regime, regardless of how steep a positive-pressure gradient becomes. If a collapsing shell crosses $F=0$ inward at mass $m_H>0$, then $F$ decreases and $m\ge m_H$ while it remains smooth. With $-U\ge\sqrt{2m_H/R-1}$, its smooth positive-radius continuation lasts at most $\int_0^{2m_H}dR/\sqrt{2m_H/R-1}=\pi m_H$ in proper time. A shock or other breakdown can end the smooth model sooner. The Schwarzschild coefficient is familiar; [Burnett’s Theorem 6](https://arxiv.org/pdf/gr-qc/9504031#page=15) bounds observers for different initial-data hypotheses. The comparison here applies only to the comoving shell. This is a direct consequence of the established mass equation, not a new global singularity theorem; negative radial pressure, radial energy transport, and modified gravity are outside it.

**Next test.** The remaining question is not whether a steeper positive pressure gradient can produce two-way expansion in this class. It is whether a physically specified departure from the hypotheses changes the mass balance without sacrificing causality or regularity. Quantify the required radial tension or flux first.
