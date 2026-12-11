# Ernest Flagship 01 | CP028
## Collapse does not amplify a small scalaron enough to bounce in the tested regime

**Result.** In the exact homogeneous dust model of CP027, initially small scalaron deviations cannot reverse contraction or defocus either radial light direction while $\gamma(H^2+1/a^2)\le 0.003$. This is an analytic bound on an open set of initial data, backed by 40 numerical comparisons. The earlier local rebound relied on a much larger, independently specified initial field. This checkpoint narrows that loophole for [Issue #14](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/issues/14); it does not exclude a mechanism in an inhomogeneous star or at stronger curvature.

### 1. Relative oscillations are damped during collapse

Use exact metric $f(R)=R+\gamma R^2$, $\gamma>0$, with positive conserved dust $\mu=8\pi G\rho_d\propto a^{-3}$. This comparator has no Euler term, cosmological constant or other matter. Define $K=a^{-2}$, $Q=H^2+K$, $D=\dot H$, $m=(6\gamma)^{-1/2}$ and
$$
\delta=\frac{R-\mu}{\mu},\qquad v=\frac{\dot\delta}{m},\qquad e=(\delta^2+v^2)^{1/2}.
$$
From $\ddot R+3H\dot R+m^2 R=m^2\mu$ and $D=R/6-2H^2-K$,
$$
\ddot\delta-3H\dot\delta+(m^2-3D)\delta=3D.
$$
The unnormalized curvature equation has anti-damping when $H<0$; the oscillation *relative to the rising dust trace* has positive damping. In contraction
$$
\tfrac12(d/dt)e^2=3Hv^2+(3D/m)v(1+\delta),\qquad
e(t)\le (1+e_0)\exp\!\left[\frac{3}{m}\int_0^t |D|\,dt\right]-1.
$$
The energy inequality extends at $e=0$ by continuity or by regularizing the norm.

### 2. Constraint and a nonperturbative bootstrap

Let $z=\mu/(3Q)>0$. The exact $00$ equation, $3(1+2\gamma R)Q=\mu+\gamma R^2/2-6\gamma H\dot R$, gives
$$
1=Bz+\tfrac32\gamma Q(1+\delta)^2z^2,\quad
B=1+\gamma(18H^2-6Q)(1+\delta)-(H/m)v .
$$
The constraint residual in unnormalized form obeys $\dot C=-4HC$; initial constraint satisfaction suffices in exact arithmetic. Assume $H_0<0$, $e_0\le0.05$ and $\gamma Q\le0.003$ on the connected evolution interval. At the initial time the bounds below already force $D<0$. Up to a putative first loss of $D<0$, the integral is $H_0-H\le |H|\le\sqrt Q$, giving
$$
e\le1.05\,e^{3\sqrt{6\gamma Q}}-1<0.575.
$$
Here $\sqrt{0.018}<0.135$ and $0.405<\ln1.5$. Therefore $1+\delta>0$, $F=1+2\gamma R>0$, and
$$
B>1-0.018(1.575)-0.135(0.575)=0.894025,\quad
\frac{D}{Q}=\frac{z(1+\delta)}{2}-1-\frac{H^2}{Q}
<\frac{1.575}{2(0.894025)}-1<-0.11 .
$$
This contradicts a first loss of negativity. Thus $H$ becomes more negative and $Q$ grows while the cutoff holds. At any positive-radius point, the radial affine acceleration satisfies $r''/r=(D-K)/a^2<0$, even if the outgoing expansion has already crossed downward into trapping. Independently, at a hypothetical $H=0$ upward turn, $R>6K$ and the constraint $\mu=3K+6\gamma KR-\gamma R^2/2\le3K+18\gamma K^2$ require $\delta>(1-6\gamma K)/(1+6\gamma K)$: nearly a 100% departure for small coupling. The proof uses no perturbative truncation and the numeric cutoff is sufficient, not optimal.

### 3. Numerical falsification attempt and scope

At $a_0=1$, solve the quadratic constraint for positive dust and take $H_0=-0.08$ or $-0.7$, $\gamma=10^{-3}$ to $10^{-6}$, with $e_0=0$ or four phases at $e_0=0.05$. Each cap with $\sin\chi_b=0.7$ is initially untrapped. All 40 runs reached $\gamma Q=0.003$ with continued contraction. Across sampled trajectories, the largest $D/Q$ was $-0.478961$, the largest tracking-only amplitude was $0.062157$, and the largest seeded amplitude was $0.093222$ rounded up. Independent raw-$R$ and relative-$\delta$ feedback integrators agree in final time and scale factor and in sampled amplitude within $2\times10^{-6}$; maximum normalized constraint error in the finer relative runs was $2.15\times10^{-11}$. Run \texttt{python verify.py} with NumPy, SciPy 1.17 and SymPy 1.14; results are in \texttt{sweep.csv}. The symbolic checks are independent of the sampled numerical sign tests.

The analytic proof does not require a specified material surface, does not match a vacuum exterior, and does not rule out large incoming scalar radiation, larger $\gamma Q$, a strongly inhomogeneous core or nonminimal torsion dynamics. CP027's independent rebound starts near a turning slice with $R/\mu\simeq3$ for small coupling; it is far outside the initial bound here.

**Primary context.** [Carloni, Dunsby and Solomons, exact $f(R)$ bounce conditions](https://arxiv.org/abs/gr-qc/0510130); [Arbuzova, Dolgov and Reverberi, curvature oscillations in rising-density systems with different $f(R)$ models](https://doi.org/10.1103/PhysRevD.88.024035); [Parker and Simon, order reduction (contrast)](https://arxiv.org/abs/gr-qc/9211002). No priority claim is made.
