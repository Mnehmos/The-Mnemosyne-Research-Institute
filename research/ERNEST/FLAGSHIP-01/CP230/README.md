# CP230 | What tension or radiation must do to reverse trapping

**Levario Ramirez · 15 December 2026**

**Bottom line.** Sending ordinary light inward or outward does not evade the positive-pressure obstruction: the light adds radial pressure as well as carrying energy. Negative pressure can move a marginal surface through the fluid without violating causality. The canonical-scalar example below does exactly that, but the incoming light was already expanding on the earlier slice. It is not a way to create an expanding interior from ordinary collapse.

## 1. The two crossings have different flux signs

For a smooth spherical metric in GR, let $u$ be the future unit matter-frame time vector and $e$ the outward radial unit vector. Use $U=u(R)$, $W=e(R)>0$ at the crossing, $\rho=T(u,u)$, $p_r=T(e,e)$ and $q=-T(u,e)$, positive for outward energy flux. Let $m$ be the geometric Misner–Sharp mass, so $F=1-2m/R=W^2-U^2$. This mass definition puts all stresses on the right, with no separate charge or cosmological term. The future null expansions have the signs of $U+W$ and $U-W$. $F<0$ with $U<0$ is future-trapped; $F<0$ with $U>0$ is anti-trapped.

Use [Di Prisco et al., Eqs. (34), (36)–(40)](https://arxiv.org/pdf/0707.2794#page=11), with the charge set to zero in their mass convention and all included radiation expressed as effective $\rho,p_r,q$:
\[
 D_\tau m=-4\pi R^2(p_r U+qW),\qquad
 D_\ell m=4\pi R^2(\rho W+qU),\qquad
 D_\tau F=2U(m/R^2+4\pi p_rR)+8\pi R qW .
\]
At a nondegenerate marginal crossing along a matter-frame worldline, $m=R/2$:

| Desired crossing | Condition at $F=0$ | What outward energy flux does |
|:---|:---|:---|
| Infall exits future trapping: $U=-W$, $D_\tau F>0$ | $p_r-q<-1/(8\pi R^2)$ | Helps |
| Expansion enters anti-trapping: $U=+W$, $D_\tau F<0$ | $p_r+q<-1/(8\pi R^2)$ | Hurts |

These are local sign criteria, not conditions for forming a new region from ordinary initial data. Neither criterion requires instantaneous matter-frame kinetic instability.

**Finite-interval budget, including degenerate crossings.** On any regular $F<0$ segment, $U$ cannot vanish and $|W/U|<1$. Along that same matter-frame curve,
\[
 \frac{d(RF)}{dR}=1+8\pi R^2(p_r+qW/U).
\]
To enter anti-trapping on an outward segment from $RF=0$, the integral of this bracket over the increasing-radius interval must be negative. To leave future trapping on an inward segment, integrate from the smaller exit radius back to the larger radius of an earlier trapped point: the integral must again be negative. Either transition requires $p_r+qW/U<-1/(8\pi R^2)$ somewhere *inside* the negative-$F$ interval, even if the derivative vanishes at its endpoint. For two marginal endpoints on one monotonic trapped segment, the full integral between them is exactly zero, not negative. A bound $p_r\ge |q|-\Xi$, with $\Xi\ge0$ along a qualifying subinterval, therefore requires $8\pi\int R^2\Xi\,dR > |\Delta R|$. This is a necessary budget, not a constructed matter Lagrangian.

## 2. Counterpropagating light does not buy escape

For a positive-pressure rest fluid plus two nonnegative radial null streams of densities $E_+,E_-$, $p_r=p_{\rm material}+E_++E_-$ and $q=E_+-E_-$. Hence $p_r\ge|q|$. In fact this suffices for any source in that specified frame: on $F<0$, $p_r U+qW$ has the sign of $U$ or is zero. The mass increases or stays constant during infall, and $F$ decreases strictly. On an expanding $F<0$ interval, $F$ increases strictly, so the interval cannot begin at $F=0$ on a regularly evolving, initially untrapped curve. The [CP229](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/250) trapped-shell bound $\pi m_H$ on smooth positive-radius proper-time continuation also survives in this frame. Adding outward photons cannot be modeled as positive $q$ with no corresponding radiation pressure.

**Ordinary kinetic matter, not just photons.** In any radial orthonormal frame a positive particle population yields $\rho,p_r,q$ proportional to moments of $1,v_r^2,v_r$ with nonnegative energy weights. A massive tilted stream can have $p_r<|q|$. But if $\rho+p_r>2|q|$, it has a radial energy frame with boost
\[
 v=\frac{2q}{\rho+p_r+\sqrt{(\rho+p_r)^2-4q^2}} .
\]
There $q'=0$ and $p_r'\ge0$ because it is still a nonnegative squared momentum moment. The CP229 mass argument holds along the smooth energy-frame curves, not each particle orbit. Positive matter with strictly subluminal radial particle speeds gives the strict inequality; equality at nonzero density requires one purely radial, one-way null population, already covered by $p_r=|q|$. This frame argument is scoped to regular regions, not an assertion about extending smooth frames through vacuum or type changes. See the [Einstein–Vlasov stress construction](https://pmc.ncbi.nlm.nih.gov/articles/PMC5255633/) for the underlying kinetic model.

\newpage

## 3. Causal tension can move a front without creating the region

At $U=+W$, the mass laws yield $(D_\tau-D_\ell)F=8\pi RW(\rho+p_r+2q)$, the inward null energy projection. With the null energy condition and $D_\tau F<0$, $D_\ell F\le D_\tau F<0$. Thus the marginal front moves inward relative to the material, with velocity $v_{\cal H}=-D_\tau F/D_\ell F\in[-1,0)$: a nearby larger-label sphere is *already* anti-trapped. At $U=-W$, $(D_\tau+D_\ell)F=-8\pi RW(\rho+p_r-2q)$. Under the null energy condition and $D_\tau F>0$, the detrap front moves outward with $0<v_{\cal H}\le1$: nearby smaller-label spheres are already untrapped. These are directional versions of familiar trapping-horizon signature arguments, not new general signature laws; see [Hayward](https://arxiv.org/abs/gr-qc/9303006).

For a positive-kinetic canonical scalar, $p_r$ can be negative while $T_{kk}=(k\phi)^2\ge0$. An exact spatially flat homogeneous control is
\[
 a(t)=t^n,\qquad \phi(t)=B\log t,\qquad
 V(\phi)=\frac{3n^2-n}{8\pi}\exp(-2\phi/B),\qquad B^2=n/(4\pi),\quad n>1 .
\]
The scalar and gravity obey their ordinary equations; the canonical scalar mode has the metric light cone and a positive kinetic term. Its pressure is $p_r/\rho=2/(3n)-1$, with $q=0$ in the homogeneous frame. At the future anti-trapping entry of a fixed comoving sphere, $R=1/H$, so this satisfies the pressure threshold. Yet the front moves inward at $1/n-1$, and the surrounding expanding geometry is already present. The time reverse illustrates the detrap sign, not an expanding end state after collapse.

**Trace the actual light ray.** At $n=2$ take the event $t=2$, with comoving radius $1/4$. The future ingoing generator has $\chi(t)=1/t-1/4$ and $R(t)=t-t^2/4$. Normalize its affine tangent by $dt/d\lambda=1$ at $t=1$; then $dt/d\lambda=t^{-2}$. Along that ray $dR/d\lambda=+0.5$ at $t=1$, **zero** at $t=2$, and **negative** at $t=3$. The positive focusing integral is $\int_{1}^{2}R T_{kk}d\lambda=1/(8\pi)$ and exactly removes the initial $+0.5$ slope. Thus a material worldline entering an anti-trapped region is not an inward ray turning from convergence to expansion. The two paths cross the same geometric front in different senses.

More generally the affine equation is $R''=-4\pi R T_{kk}$. If the inward generator through a proposed anti-trapped sphere has a regular positive-radius past segment from an earlier slice where that generator converges, then nonnegative $T_{kk}$ on the segment forbids the new sign. Equivalently, from $R'_0<0$ the required signed weighted integral is $\int R T_{kk}d\lambda<R'_0/(4\pi)<0$. This same-ray requirement extends the local check in CP157 and uses the previously recorded CP159 optical budget. It does not cover a past boundary, caustic, or a different generator. The role of causal initial data for inflationary regions was already emphasized by [Vachaspati and Trodden](https://arxiv.org/abs/gr-qc/9811037) and [Farhi and Guth](https://doi.org/10.1016/0370-2693(87)90429-1). No priority claim is made for this focusing obstruction.

## 4. Replay and next discriminating step

The replay checks the exact signed equations, both streams, the affine example, and 1,024 exact-rational flux/pressure cases. Among 1,536 finite kinetic stress samples, the largest residual radial energy flux after the analytic boost is below $10^{-12}$. A specific tilted mixture has $(\rho,p_r,q)=(4,0.29861,0.41667)$, but in its energy frame $q'=0$ and $p'_r=0.25784$. Twelve scalar/ray integrations at $n=1,1.5,2,3$ and three tolerances agree with the closed-form front motion. The refined Friedmann-constraint and affine-ledger residuals are below $6\times10^{-15}$ and $2\times10^{-15}$, respectively. These are homogeneous checks, not full stellar evolutions.

**Next:** Only consider a new two-way-expansion candidate if it supplies the required signed stress on an inward generator with a genuinely ordinary upstream past. Compare actual field characteristics and conservation before choosing a pulse, and keep the finite-radius weighted budget on the same affine generator. This does not settle Einstein–Cartan effective stress, modified gravity or geodesic completeness.
