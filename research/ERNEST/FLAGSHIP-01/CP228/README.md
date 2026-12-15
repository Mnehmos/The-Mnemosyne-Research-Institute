# CP228 | A pressure-gradient threshold for collapse reversal

**Levario Ramirez · 15 December 2026**

**In plain language.** Near a nonextremal marginal sphere, a small push that a fluid element can feel does less and less to reverse the shrinkage of its spherical surface. There is an exact threshold for how strong the push must be. Limiting the speed of sound does **not** keep the push below that threshold. We give smooth, constraint-satisfying data in which a causal fluid with a deliberately steep pressure gradient reverses one shell before trapping. Inward light still converges at the reversal, so this is not an expanding interior.

## 1. Exact local threshold

Use geometric units and a regular, spherically symmetric Einstein–Maxwell fluid with material energy density $\rho$, radial and transverse pressures $p_r,p_t$, and comoving proper charge density $\rho_e$. No radial heat flow, conduction current, or radiation stream. Write $D_\tau$ for fluid proper time, $D_\ell$ for outward proper radial distance on the comoving slice, $U=D_\tau R$, $W=D_\ell R>0$, and $F=W^2-U^2=1-2m/R+Q^2/R^2$. Here $m$ is the charged mass aspect, not the uncharged geometric mass $m-Q^2/(2R)$. The outer branch of a center-connected untrapped slice is derived below.

Turn off the dissipative terms in [Herrera et al., Eqs. (15), (34), (36)–(40)](https://arxiv.org/pdf/0707.2794#page=11), and convert their $D_R$ to $D_\ell=W D_R$. The resulting conservation and acceleration equations are
\[
D_\ell Q=4\pi R^2\rho_e,\quad D_\tau Q=0,\qquad
D_\ell m=4\pi R^2\rho W+(Q/R)D_\ell Q,\quad D_\tau m=-4\pi R^2p_r U ,
\]
\[
D_\tau U=-\frac{m-Q^2/R+4\pi R^3p_r}{R^2}
  +W\left(A+\frac{\rho_e Q}{R^2(\rho+p_r)}\right),\qquad
A=\frac{-D_\ell p_r+2W(p_t-p_r)/R}{\rho+p_r}.
\]
The uncharged anisotropy term agrees with [Musco and Papanikolaou, Eq. (8)](https://arxiv.org/pdf/2110.05982#page=2). Maxwell stresses are already included in the charge terms and are not counted again in $p_r,p_t$. In an isotropic barotrope, $-D_\ell p_r/(\rho+p_r)=-(dp/d\rho)D_\ell\rho/(\rho+p_r)$. Sound-speed causality bounds the first factor, not the spatial derivative.

**Outer-branch lemma.** Assume $\rho\ge|\rho_e|$ and a smooth regular center on a radially ordered slice with $F>0$ from center to the test sphere. Let $D=m-|Q|$ and $B=1-|Q|/R$. Near the center $B>0$, and, wherever $B>0$ and $D\le0$, $W=\sqrt{B^2-2D/R+U^2}\ge B$. At almost every such point,
\[
D_\ell D=4\pi R^2\rho W-B D_\ell |Q|\ \ge\ 4\pi R^2 B(\rho-|\rho_e|)\ \ge\ 0 .
\]
Since $D(0)=0$, it cannot become negative while $B>0$. A first positive-radius zero of $B$ would have $F=-2D/R\le0$. Thus $m\ge|Q|$ and $R>r_+=m+\sqrt{m^2-Q^2}$ along the connected untrapped slice. This is a local charge-density hypothesis, stronger than the ordinary dominant energy condition; it does not follow from the latter alone. Pressure need not conserve $m$ along a moving worldline. The lemma reapplies at each qualifying slice.

**Necessary drive at a regular turn.** At $U=0$, $W=\sqrt F$, and $g=m-Q^2/R>0$. The exact identity $g^2-Q^2F=m^2-Q^2$ gives the criterion
\[
 R^2 A >
 \sqrt{Q^2+\frac{m^2-Q^2}{F}}
  -\frac{\rho_e Q}{\rho+p_r}
  +\frac{4\pi R^3p_r}{\sqrt F}
 \quad\Longleftrightarrow\quad D_\tau U>0 .
\]
For $p_r\ge0$ and $\rho+p_r>0$, put $L=R^2 A_{\max}\ge0$. If $A\le A_{\max}$, the best possible charge contribution is $|Q|$. Any $m>|Q|$ sphere with
\[
F(2|Q|L+L^2)<m^2-Q^2
\]
has strictly inward acceleration at $U=0$: a smooth shell cannot turn from collapse to expansion there. This is an instantaneous, dimensionally invariant test; it is not a theorem inside a trapped region, with negative radial pressure, or without a bound on $A$. Anisotropy with bounded $(p_t-p_r)/(\rho+p_r)$ contributes only $O(F/R)$ to $D_\tau U$ at such a turn.

## 2. Two limits that must not be confused

Let $x=(R-r_+)/r_+$ and $\chi=(r_+-r_-)/r_+$. Then $F=x(x+\chi)/(1+x)^2$. The dust-like acceleration threshold in units of $r_+$ after best-aligned charge is
\[
\frac{g}{r_+\sqrt F}-\frac{|Q|}{r_+}
=\frac{(1-\chi/2)x+\chi/2}{\sqrt{x(x+\chi)}}-\sqrt{1-\chi}.
\]
For fixed $\chi>0$ it diverges as $\tfrac12\sqrt{\chi/x}$ when $x\to0$. For $x=y\chi$ and $\chi\to0$ with $y>0$, it instead tends to $(y+\tfrac12)/\sqrt{y(y+1)}-1$. In exact extremality the optimally charged dust threshold vanishes; misaligned or subunit charge and positive radial pressure still cost a drive. At fixed $y$ the explicit positive-pressure term remains finite only if $p_r r_+^2=O(\chi)$ as $\chi\to0$. The fixed-nonextremal obstruction is not a uniform bound over all families approaching extremality.

\newpage

## 3. Causal sound speed is not a gradient bound

An analytic control falsifies the stronger claim that causal ordinary matter cannot turn arbitrarily close to a nonextremal marginal sphere. Set charge to zero. Use $p=\rho/3$ throughout, $U=0$ and zero extrinsic curvature on the test slice. With the test radius as unit length, define $0<\delta\le 1/10$ and
\[
m_0(r)=\frac{3\sqrt3(1-\delta)}2\frac{r^3}{(1+2r^2)^{3/2}},\qquad
m(r)=m_0(r)-K h^2 \eta((r-1)/h),\qquad h=\delta^2/100 .
\]
Here $\eta(z)=\tfrac12z^2 e^{1-1/(1-z^2)}$ for $|z|<1$, zero otherwise. It is smooth, nonnegative, $\eta(0)=\eta'(0)=0$, $\eta''(0)=1$ and $|\eta'|<5/2$. Use $\rho=m'(r)/(4\pi r^2)$ and spatial metric $dr^2/(1-2m/r)+r^2d\Omega^2$. The Hamiltonian constraint is exactly this mass equation; the momentum constraint is zero. $2m_0/r$ peaks at $1-\delta$ at $r=1$, so $F\ge\delta$ everywhere on the slice. For the coefficients below, $K h(5/2)<0.067\delta$, while $m_0'>0.42$ on the support. Hence $\rho>0$ and the center is regular; the data are asymptotically flat with finite mass. This is an initial slice, not a static equilibrium.

At $r=1$, set $\rho_*=(1-\delta)/(8\pi)$, $G_*=\tfrac23(1-\delta)$ and $K=16\pi\rho_*\,\lambda G_*/\delta$, with $0\le\lambda\le2$. Then $D_\ell=\sqrt\delta\,\partial_r$ at the shell. Since $\rho'(1)/\rho_*=-10/3-K/(4\pi\rho_*)$, the exact initial acceleration is
\[
 D_\tau U=(\lambda-1)G_*+\frac56\delta,\qquad
 A=\frac{\lambda G_*+5\delta/6}{\sqrt\delta}.
\]
For $\lambda=0$ or $1/2$, the acceleration is negative throughout the stated $\delta$ range. For $\lambda=2$, it is positive even as $\delta\to0$, with proper drive diverging like $\delta^{-1/2}$. Across the bump, $F=\delta+O(\delta^3)$, so its proper thickness is of order $\delta^{3/2}$. This is a tuned layer in initial data, not evidence that collapse generates it.

**Characteristics and interpretation.** One explicit neutral realization is a shift-symmetric scalar with $X=-\nabla_\mu\phi\nabla^\mu\phi/2>0$ and $P(X)=\kappa X^2$, $\kappa>0$. This classical model has $p=P$, $\rho=3P$ and sound speed $1/\sqrt3$. On the slice take $\phi$ constant and the normal derivative $\sqrt{2X}$ with $X=\sqrt{\rho/(3\kappa)}$, so its spatial momentum is zero. The material kinetic and gradient coefficients $P_X+2XP_{XX}=6\kappa X$ and $P_X=2\kappa X$ are positive. The slice is spacelike for both the metric and the acoustic cone, with the scalar mode subluminal on the timelike-gradient branch. See [Garriga and Mukhanov](https://arxiv.org/abs/hep-th/9904176) and [Babichev, Mukhanov and Vikman](https://arxiv.org/abs/0708.0561) for the scalar-fluid and characteristic equations. On a finite neighborhood with $\rho>0$, the smooth local development gives $U<0$ just before and $U>0$ just after the positive-acceleration crossing. No uniform lifespan is asserted as $\delta\to0$; the scalar coefficients go to zero at spatial infinity, and a microscopic model may not remain valid at arbitrarily small gradient lengths.

At the turn the two future null expansions, with normals $u\pm e_\ell$, are $\theta_\pm=2(U\pm W)/R=\pm2\sqrt\delta$ in the chosen units. They remain of opposite sign in some neighborhood of the turn. **A shell reverses, but two-way null expansion does not begin there.** No long-time stability, smooth formation of the gradient from a broadly collapsing star, or avoidance of a singularity is established.

## 4. Reproducibility and next falsifier

| $F$ at the shell | Proper pressure drive $A$ | $D_\tau U$, steep causal slice |
|---:|---:|---:|
| 0.1 | 4.0583 | 0.683333 |
| 0.01 | 13.2833 | 0.668333 |
| $10^{-4}$ | 133.3283 | 0.666683 |
| $10^{-6}$ | 1333.3328 | 0.666667 |

These are initial-data calculations, not a time integration. The executable checks the symbolic identities, 30 two-parameter horizon cases, 12 initial slices and six derivative resolutions per slice. Split high-precision integration reconstructs $m$ to below $10^{-49}$ in these cases. The finest centered-difference acceleration errors are below $2.3\times10^{-6}$ for the steep slices. Analytic inequalities, not sampling, establish density positivity and the untrapped slice.

The standard Einstein–Maxwell equations and scalar characteristic formulas predate this work. [Anglada, Dain and Ortiz](https://arxiv.org/abs/1511.04489) prove separate size–charge results for bodies with electrovac exteriors; their assumptions and conclusion are different from the local force test. No literature-priority claim is made for this rearrangement. The earlier [charged-dust obstruction](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/248) is recovered as the pressureless subextremal case. The next decisive test is whether causal evolution starting with a broad collapse profile can generate a sufficient gradient **before** either a marginal sphere or a shock, and for how long. This comparison in ordinary GR does not test Einstein–Cartan backreaction or resolve Issue #14.
