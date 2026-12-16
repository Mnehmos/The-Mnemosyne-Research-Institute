# CP281 | Finite-width radial focusing test and smooth dyonic benchmark
Levario Ramirez · 16 December 2026 · Flagship 01, Issue #14

## KISS
There is a precise negative-energy bill for turning an inward-moving bundle of light rays. It depends on the change in expansion and on how strongly the light converges or expands during the turn. I put this into a finite spacetime sampling test and built a smooth version of Lobo et al.'s static shell benchmark. Approaching the inner horizon reduces the layer's rest energy but not the light-ray bill. Its tangential tension instead grows even when the layer thickness and horizon distance are shrunk together. This is not a quantum matter source, nor the formation of a new universe.

## 1. A compact witness from the actual Einstein equation
Set c=1 and keep G in the stress normalization. On a regular spherical diamond write
$$g=-2\Omega^2du\,dv+R^2d\omega^2,\quad R>0,\quad \Omega>0.$$
For rays of fixed u take the future affine tangent $k=b(u)\Omega^{-2}\partial_v$, with b>0 fixed by physical launch normalization when comparing matter. Along each ray $\theta=2kR/R$. Radial spherical symmetry gives no twist or shear. Raychaudhuri and Einstein give $k\theta=-\theta^2/2-8\pi G T_{kk}$, or $k(kR)=-4\pi G R T_{kk}$. The latter is Lobo et al. Eq. 42. Take two disjoint ordered affine endpoint bands. Select smooth nonnegative weights $h_-$ and $h_+$ of unit affine integral on entrance and exit respectively. Let $q(\lambda)=\int_{-\infty}^{\lambda}(h_--h_+)ds$, so $0\le q\le1$ and q is compactly supported. Then
$$8\pi G\int q T_{kk}\,d\lambda=\langle\theta\rangle_- -\langle\theta\rangle_+-\tfrac12\int q\theta^2\,d\lambda.$$
If entrance $\theta\le-A<0$ and exit $\theta\ge B>0$ throughout the chosen launch bundle, this is at most $-A-B-\tfrac12\int q\theta^2$. The focusing correction has a fixed sign; a positive compensating pulse inside the plateau counts against the negative source. Outside the tested window this implies nothing about compensation or escape. If the unit plateau spans a descent from $R_1$ to $R_*$ and ascent to $R_2$, Cauchy–Schwarz on affine length L gives $\int q\theta^2\ge4[\log(R_1/R_*)+\log(R_2/R_*)]^2/L$ for $R_1,R_2\ge R_*$. This uses total variation estimated on the two segments, not the potentially zero net log-radius change.

Average over rays with any smooth nonnegative label density w(u), and average solid angle with measure $d\omega/4\pi$. Since $d\lambda=\Omega^2dv/b(u)$ and $dV_g=\Omega^2 R^2du\,dv\,d\omega$, the left side divided by $8\pi G$ becomes
$$\int dV_g\; \frac{w(u)q(\lambda(u,v))}{4\pi b(u)R^2}T_{kk}.$$
The radius-slope version uses $R T_{kk}$ on the ray and thus has one fewer inverse R in the four-volume weight. These are not the same smeared observable; no CP280 ordinary-energy bound applies.

**Common sampler for both directions.** On a coordinate rectangle let $Q_u(u),Q_v(v)$ be nonnegative smooth entrance/plateau/exit windows, each 0 outside and 1 on its plateau. Along a fixed u choose $q=Q_v(v)$; its affine derivative has positive then negative bands of unit integral. For the companion family $l=c(v)\Omega^{-2}\partial_u$ choose $q=Q_u(u)$. The label weights $w_k=b Q_u$, $w_l=c Q_v$ give the same scalar weight $F=Q_uQ_v/(4\pi R^2)$ against $T_{kk}$ and $T_{ll}$. This is a diagnostic if both families obey the endpoint conditions; for initially untrapped stellar data the outgoing rays might already expand, so only the incoming negative budget is then necessary. The affine insertions remain distinct. Under increasing reparametrizations of the null labels, $b\,du$ and $c\,dv$ stay invariant when the actual normalized ray fields are held fixed.

A single ray, even extended over the sphere, supplies only null-hypersurface sampling; the open range in the other radial null label supplies the fourth dimension. Strict margins on bands in a smooth regular geometry give a nearby nonzero open bundle by continuity, not a uniform physical width. For a specific width estimate, a uniform derivative bound $|\partial_u\theta|\le D$ on the bands would preserve half the smallest reference margin $m$ for $|u-u_0|\le m/(2D)$ inside the chart. Such a bound and a physical lapse comparison must come from the candidate geometry. A negative averaged number alone proves neither all-ray reversal nor two-way opening: with base metric $-2du\,dv$, $R=2-v+\tfrac32uv^2$ on $0\le u,v\le1$, each ray starts at slope −1, the mean exit slope is +1/2, but the first third of the bundle remains inward (boundary ray only reaches zero at exit). The exact stress of the prescribed geometry is conserved; it is not a source model.

## 2. Finite-thickness neutral layer: exact exterior and stress ledger
In a static interval set
$$ds^2=-f(R)dt^2+\frac{dx^2}{f(R)}+R(x)^2d\omega^2,\quad
f(R)=1-\frac{2M}{R}+\frac{\mathcal Q^2}{R^2}+\frac{R^2}{L_{\rm AdS}^2}.$$
Choose $R=a+\ell h(x/\ell)$ with h even, $h(0)=h'(0)=0$, $h''=\phi\ge0$ supported in [−1,1], integral 2, and $h'= \pm1$ outside. Thus both sides match *exact* dyonic RN–AdS up to a radial shift; restrict the layer to f>0 below the inner horizon. The analytic test uses $\phi(s)=15(1-s^2)^2/8$ inside, zero outside (R is C³ and there is no surface distribution at its edges). A normalized C∞ bump gives the same theorem. A global oriented charge field uses the radial electric component proportional to $R^{-2}dt\wedge dx$ and magnetic component proportional to the sphere area form; the Maxwell equations are source-free through the layer. Maxwell and Λ both have zero radial null contraction. Define the extra stress by subtracting both from $G_{\mu\nu}/(8\pi G)$, so it is conserved; its microphysics is not supplied.

For a crossing ray with Killing energy magnitude E, $|dx/d\lambda|=E$. Therefore $T_{kk}=-E^2\phi(x/\ell)/(4\pi G \ell R)$ and
$$\frac{I_{\rm rad}}{E}=-\frac1{4\pi G}\int_{-1}^{1}\frac{\phi(s)}{a+\ell h(s)}ds,\quad
-\frac1{2\pi G a}\le\frac{I_{\rm rad}}E\le-\frac1{2\pi G[a+\ell h(1)]}.$$
At fixed a the thin limit matches [Lobo et al.](https://arxiv.org/abs/2612.04386) with G restored. The first correction is $+\ell\int\phi h/(4\pi G a^2)$; the test bump has $h(1)=11/16$ and $\int\phi h=445/1848$. Static slopes have opposite signs wherever $R_x\ne0$ and both vanish at the throat. A light ray can turn while the spacetime never has a spherical region where both future radial expansions are positive.

For reference the total orthonormal stress from the metric (writing subscripts x for spatial derivatives) is
$$8\pi G\rho=(1-fR_x^2)/R^2-(f_xR_x+2fR_{xx})/R,$$
$$8\pi Gp_r=-(1-fR_x^2)/R^2+f_xR_x/R,\quad
8\pi Gp_\perp=f_{xx}/2+(f_xR_x+fR_{xx})/R.$$
At fixed a, proper integrals of the extra stress approach
$$\sigma=-\sqrt{f(a)}/(2\pi G a),\qquad P_r=0,\qquad
P_\perp=[f_R(a)/2+f(a)/a]/[4\pi G\sqrt{f(a)}].$$
Here $f_R=df/dR$. This checks the Israel limit independently of the null impulse. The thin cut by itself is not a stability calculation.

## 3. The joint near-horizon limit is not a low-stress loophole
Let the inner root be simple, $\delta=r_- -a>0$, $s_0=-f_R(r_-)>0$, and choose $\ell=\eta\delta$ with fixed $0<\eta h(1)<1$. In the layer $f(R)=s_0\delta[1-\eta h(x/\ell)]+O(\delta^2)$ uniformly, and proper layer width is order $\sqrt{\delta}$. All extra density terms are bounded, hence the proper surface density is $O(\sqrt{\delta})$. But the transverse term $f_{xx}/2$ contains $f_R R_{xx}/2$ and is singular. Neither the Maxwell subtraction nor the regular terms remove it. Its proper integral satisfies
$$\lim_{\delta\to0}\sqrt{\delta}\,P_\perp
=-\frac{\sqrt{s_0}}{16\pi G}\int_{-1}^{1}\frac{\phi(s)}{\sqrt{1-\eta h(s)}}\,ds.$$
The RHS is strictly more negative than its iterated thin-then-horizon limit for every fixed η>0 (for this nontrivial smoothing). Meanwhile $I_{\rm rad}/E\to-1/(2\pi G r_-)$. No claim is made for extremal horizons, nonstationary realizations, quantum fluctuations, or other metric families. Shrinking the shell's proper energy cannot be taken as a proxy for shrinking the stress required for a bounce.

## Checks, literature, and next test
Direct quadrature in a smooth double-null diamond with varying lapse and launch normalizations verifies the shared-sampler identities to 3.4e−15. A fixed-radius layer and joint limits use M=1, Q²=.64, L=8, G=1. Inner root r_−=0.4003345431. The joint proper-tension coefficient increases in magnitude by factors 1.015844, 1.077327 and 1.128227 for η=.25,1,1.4 relative to η→0. At δ=10⁻⁶, the largest relative error of these three against their exact limits is <7×10⁻⁶. Independent 48/88-node quadrature agrees within 1.6×10⁻¹¹ on archived convergence checks. The analytic proof, not this numerical agreement, establishes the limits. Replay with Python, NumPy, and SciPy: OPENBLAS_NUM_THREADS=1 python check.py.

For the spectrum of matter constraints, [Fewster and Roman](https://arxiv.org/abs/gr-qc/0209036) give a free-scalar counterexample to a four-dimensional null-geodesic QEI; [Fliss, Freivogel and Kontou](https://arxiv.org/abs/2111.05772) analyze double-null smearing in specific free-field regimes. Neither is a proof for the dynamical, geometry-dependent curved contractions above, and CP280 concerns ordinary local energy in a different static toy model. Next: fix a smooth compact patch of the benchmark with a physically normalized test and perform a matched weak-curvature free-field estimate, including the full stress tensor and compensating positive energy. Stop if no justified lower bound for that measurement transfers from the flat model. No quantum support, stable horizon, collapse formation, or cosmogenesis is established. AI-assisted and not independently specialist-reviewed.
