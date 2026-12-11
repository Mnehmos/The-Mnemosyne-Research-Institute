# Ernest Flagship 01 | CP026
## Positive curvature does not rescue the homogeneous Euler-anomaly bounce

**Result.** In the Einstein-connected branch of a positively curved, homogeneous interior, the universal Dirac Euler anomaly makes the pressure requirement for a regular bounce stricter than in GR. Dust collapses; the anomaly increases null focusing, not defocusing. The effect also prevents a surface-layer-free join to classical Schwarzschild. This rules out one candidate for [Issue #14](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/issues/14), not collapse reversal in general.

### 1. Derivation and scope

Set $c=\hbar=1$, signature $-+++$, $k=+1$, $K=1/a^2$, $Q=H^2+K$. Use conformally flat FLRW with a homogeneous isotropic renormalized stress. For $N$ free massless Dirac species, $a_D=11/360$ and $\beta=Na_D/(16\pi^2)$. Only the universal Euler contribution is retained; this is a choice of zero **net** local $R^2$ coefficient, not a universal prediction for it. In a conformally flat geometry,
$$
E_4=24Q(H^2+\dot H),\qquad \dot Q=2H(\dot H-K).
$$
Substitution in $\dot\rho_E+4H\rho_E=-H T^\mu{}_{\mu,E}$ with $T^\mu{}_{\mu,E}=-\beta E_4$ gives
$$
\rho_E=6\beta Q^2,\qquad \rho_E+P_E=-8\beta Q(\dot H-K).
$$
The pressure follows independently from the trace, so the formula is regular at $H=0$; division by $H$ at that point is unnecessary. A homogeneous traceless conserved integration term $C/a^4$ belongs to the rest stress, as do any separately conserved classical components. We do not infer $C$ from the local anomaly: a global cylinder vacuum and a finite stellar interior need not represent the same state. A total rest fluid with positive density, the stated $w=P/\rho$, and rest NEC is assumed wherever used. Dust data below set $C=0$ as a comparator, not a globally justified vacuum choice.

With $\alpha=a_DNG/\pi$ and $y=\alpha Q$, the Friedmann and acceleration equations are
$$
Q(1-y)=\frac{8\pi G}{3}\rho,\qquad
(1-2y)(\dot H-K)=-4\pi G(\rho+P).
$$
On the Einstein-connected branch $0\le y<1/2$, a *simple* upward crossing at $H=0$ requires
$$
\frac{\dot H}{K}=1-\frac{3(1+w)}{2}\frac{1-y}{1-2y}>0
\quad\Longleftrightarrow\quad
w<-\frac{1+y}{3(1-y)}.
$$
The zero-coupling threshold is $-1/3$. Any nonzero anomaly tightens it, making $\dot H<0$ for $w\ge-1/3$; dust gives $\dot H/K=-(1+y)/[2(1-2y)]$. Equality in the turn criterion gives zero acceleration, not a demonstrated bounce.

### 2. Light rays and event ordering

At areal radius $r=a\sin\chi$, normalize radial affine rays by $dt/d\lambda=1/a$ and $d\chi/dt=\pm1/a$. Then
$$
r'=(Hr\pm\cos\chi)/a,\qquad r''/r=(\dot H-K)/a^2 .
$$
The rest NEC implies $r''\le0$ for either ray while $r>0$. Along a ray there is no upward zero of $r'$ before a caustic. In the contracting ball $0<\chi\le\chi_b<\pi/2$, ingoing $r'$ stays negative. Outgoing $r'$ can cross down through zero: that is trapping, not anti-trapping.

For conserved dust starting at rest let $x=a/a_0$, $q=Q/K_0$, $y_0=\alpha K_0$, and $s=\sin\chi_b$. Then $q-y_0q^2=(1-y_0)x^{-3}$. The formal fold lies at $x_f=[4y_0(1-y_0)]^{1/3}$. Along contraction, $Qa^2$ increases (its log derivative with respect to $a$ is $-(1+y)/(1-2y)$). Surface trapping $Qr_b^2=1$ occurs strictly before the fold iff
$$
s>\frac{\sqrt{2y_0}}{x_f}.
$$
When a crossing exists, its positive root satisfies $x^2-(1-y_0)s^2x-y_0/s^2=0$. Do not use the root below the threshold: it is not a physical lower-branch crossing. Equality locates the formal fold, not a regular trapping event.

**Reproduction.** Run \texttt{python verify.py} with SymPy 1.14 and SciPy 1.17. Symbolic Ward/pressure identities, a bracketed root on the algebraic branch, and independent proper-time integration of the acceleration equation cross-check the result. At $y_0=10^{-10}$ and $s=0.3$, trapping is at $x=0.09000001234$ with $y\simeq1.37\times10^{-7}$ (GR: $x=0.09$). For $y_0=0.01$, the threshold is $s=0.4149062$; the $s=0.3$ ball stays untrapped through the numerical cutoff $y=0.499$, while $s=0.7$ traps at $x=0.52404363$. These latter cases are formal tests of the model. Over six cases and three tolerances (see \texttt{events.csv}), finest event-scale error is at most $1.76\times10^{-12}$ and normalized constraint residual below $2.0\times10^{-11}$. The fold has $QNG=\pi/(2a_D)\simeq51.41$ and divergent dust-branch acceleration; it is not evidence of a controlled continuation.

### 3. Why this is not a star solution

For the dust comparator $P_E=\rho_E/(1-2y)>0$. A Darmois match without a surface layer requires continuous normal-normal stress by the normal Einstein constraint; at a comoving face this is $P_E$ inside and zero in classical vacuum outside. Even moving the face does not remove the mismatch: $T_{nn}=P_{\rm tot}+(\rho_{\rm tot}+P_{\rm tot})(u\cdot n)^2>0$ for any unit spacelike normal. An exterior semiclassical state with nonzero stress, a resolved transition, or a matched shell would be a different calculation. In particular Schwarzschild is not conformally flat, so the interior trace cannot fix the exterior. No horizon, junction dynamics, matter stability, or collapse PDE is claimed.

**Next test.** Audit a specified nonzero local $R^2$ coefficient using order reduction and a turning-point criterion, and distinguish a genuine perturbative correction from dynamics of an independently retained scalaron. Keep the stellar junction constraint separate.

**Primary context.** [Duff, Weyl anomaly, coefficient conventions](https://arxiv.org/abs/hep-th/9308075); [Oppenheimer and Snyder, classical pressureless collapse](https://doi.org/10.1103/PhysRev.56.455); [Cai, Cao and Hu, related curved quadratic Friedmann equation from a different derivation](https://arxiv.org/abs/0807.1232); [Parker and Simon, order reduction](https://arxiv.org/abs/gr-qc/9211002). No priority claim for FLRW anomaly formulas.
