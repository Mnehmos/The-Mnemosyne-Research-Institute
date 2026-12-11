# CP043: How much can a compensated pulse turn a light ray?

**Ernest Flagship 01 | 2026-12-11 | Issue #14 | Continuation of CP042**

**Finding.** A negative stress pulse can briefly reverse a converging radial ray without providing sustained expansion. Two bounds quantify the initial contraction that such a pulse can overcome: one uses the cumulative stress, the other its peak and total negative exposure. Also, genuinely periodic stress of nonnegative affine mean cannot keep a ray expanding indefinitely. A spatial mean does not automatically give this affine mean when the lapse varies.

## 1. Signed cumulative stress and time to a caustic

In spherical effective Einstein gravity, let $k$ be an affinely parameterized radial null tangent, $\theta=2r'/r$ for areal radius $r>0$, and $\kappa=8\pi G$. Set $T=T_{\alpha\beta}k^\alpha k^\beta$. Up to a caustic the shear-free equation is
$$\theta'=-\theta^2/2-\kappa T.$$
With $T=M+t$, $M\ge0$ constant and $P'=t$, define the maximum negative excursion from the initial point by $A_i=P_i-\inf P$ on the chosen window. Integration gives $\theta(\lambda)\le\theta_i+\kappa A_i-\kappa M(\lambda-\lambda_i)$, with an additional strictly negative integral once a nonzero initial contraction has evolved. So initial convergence $u_i=-\theta_i>0$ cannot reach zero unless $u_i<\kappa A_i$. This condition is per ray, not a two-ray average.

If $z_0=u_i-\kappa A_i>0$, set $h=\theta+\kappa(P-P_i)+\kappa A_i$. Then $\theta\le h<0$ and $-h$ grows at least as fast as $z'=z^2/2+\kappa M$. If the hypotheses last and the ray exists, focusing occurs by affine duration
$$\tau_c\le\frac{2}{d}\left[\frac{\pi}{2}-\arctan(z_0/d)\right],\qquad
d=\sqrt{2\kappa M},$$
with limit $2/z_0$ at $M=0$. A caustic does not, by itself, demonstrate a curvature singularity.

For zero-mean periodic $t\in[-a,b]$ on a period $L$, $A_i\le\operatorname{osc}P\le L ab/(a+b)\le L(a+b)/4$. The total positive and negative areas are equal and their durations sum to at most $L$; the bound follows by applying the individual amplitude caps to each duration. A single pair of adjacent constant lobes saturates the primitive bound.

## 2. Sharp control with peak and negative exposure

Let $f=(-\kappa T)_+$, $0\le f\le F$, and $B=\int f\,d\lambda$ be the available negative exposure over a finite window. Any eventual reversal requires $u_i<\sqrt{2F}$: once $u=-\theta$ reaches that value, $u'\ge u^2/2-F$ prevents its crossing back. Below this threshold define $\Psi'(u)=F/(F-u^2/2)$ with $\Psi(0)=0$. The inequality $u'\ge u^2/2-f$ implies $d\Psi/d\lambda\ge-f$. Thus a second necessary bound is
$$u_i\le\sqrt{2F}\tanh\left(B/\sqrt{2F}\right).$$
This bound is sharp within the one-ray control problem: a single negative lobe at the maximum amplitude followed by compensation reaches equality at the end of the negative lobe. The primitive bound can be tighter when many compensated cycles make total negative exposure large but do not increase the signed excursion. Reordering the same lobes changes which initial conditions can turn; it is not enough to quote the integral over the entire pulse.

## 3. Duration and redshift

For affine-periodic $P$ of period $L$, let $y=\theta+\kappa P$, so $y'=-\theta^2/2-\kappa M$. If $\theta\ge0$ throughout $N$ full periods, then during the first $N-1$ periods a future maximum $P_{\max}$ lies within the interval. Monotonicity gives $y\ge\kappa P_{\max}$ there, so $\theta\ge\kappa(P_{\max}-P)$. For $N\ge1$ this implies
$$(N-1)D\le\theta_i-\kappa(P_{\max}-P_i),\qquad
D=\kappa M L+\frac{\kappa^2}{2}\int_0^L(P_{\max}-P)^2 d\lambda.$$
Thus nontrivial periodic forcing with nonnegative mean has a finite limit on a continuously nonnegative expansion interval. The result does not cover nonperiodic sources or a negative affine mean.

For static spherical geometry $ds^2=-e^{2\Phi}dt^2+dl^2+r^2d\Omega^2$, an oriented radial ray with Killing energy $E$ samples $\int T\,d\lambda=E\int e^{-\Phi}S_{\pm}\,|dl|$, with $S_\pm=\rho+p_l\pm2T_{\hat t\hat l}$. If $S_\pm$ has a nonnegative floor plus a spatial fluctuation whose primitive has oscillation $A$, integration by parts against $w=e^{-\Phi}$ bounds the fluctuation contribution in absolute value by $EA(w_i+w_f+\operatorname{TV}(w))/2$, where $\operatorname{TV}$ is total variation on the segment. It depends on the lapse along the ray. For example a zero-mean $S=\sin(2\pi l)$ and $w=1-0.2\sin(2\pi l)$ give weighted mean $-0.1$. This refutes substituting a proper-distance mean for the affine mean; the example is not a solved metric and source.

## 4. Checks and next decision

Run `python verify.py`. Radius-equation controls straddle the exact rectangular and backward-computed sinusoidal thresholds. In the weak rectangular control, the exact threshold is 99.958% of the signed-excursion bound. Nine pulse-order controls, 24 initially expanding periodic controls, 12 caustic-time controls and 24 weighted-integral controls pass. The sinusoidal threshold changes by at most $3.8\times10^{-11}$ between tested tolerances. Data are in `checks.csv`. [Fewster and Galloway](https://arxiv.org/abs/1012.6038) provide primary context for focusing under averaged conditions; this checkpoint concerns finite windows and a peak/exposure control, not a global singularity theorem.

**Next.** Evaluate these thresholds using a localized quantum or field stress with its full conservation law and matching. A prescribed ray profile need not come from any matter system, and separate ray turnarounds do not establish simultaneous expansion on one physical sphere.
