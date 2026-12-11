# Ernest Flagship 01 | CP027
## A brief scalaron rebound is not an effective-theory bounce

**Result for [Issue #14](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/issues/14).** A positive local $R^2$ term, treated as a perturbative correction, makes closed homogeneous dust focus light more strongly, even though the correction's own null stress is negative near a turn. If the same action is treated as a full theory with a new propagating field, that field can cause a smooth local rebound. The benchmark rebound lasts one inverse field-mass timescale, shrinks to zero as the coupling is reduced, and never makes both null directions expand in the tested cap. Neither calculation describes a complete star.

### 1. Order-reduced correction: no bounce for dust

Use $c=\hbar=1$, signature $-+++$, $K=1/a^2$, $Q=H^2+K$, $D=\dot H$, and dust density $\mu=8\pi G\rho_d$. Continue CP026's Euler anomaly with $\alpha=NG(11/360)/\pi$ and zero homogeneous free radiation term. Absorb the scheme-dependent local anomaly coefficient into the net action $(R+\gamma R^2)/(16\pi G)$. Its effective Einstein source is $8\pi G T^{(2)}_{\mu\nu}=-\gamma[2RR_{\mu\nu}-g_{\mu\nu}R^2/2+2(g_{\mu\nu}\Box-\nabla_\mu\nabla_\nu)R]$. Its trace is $-6\gamma\Box R$. From the Ward identity the geometric energy density is
$$
8\pi G\rho_2=-6\gamma[H\dot R+QR-R^2/12].
$$
This matches the direct time-time field equation without adding an independent radiation component. Substitute the zeroth-order dust equations only in the corrections: $R=3Q$, $\dot R=-3HR$, and $D=K-3Q/2$. The corrections, to first order, are
$$
8\pi G\rho_2=\frac{27\gamma}{2}Q(3H^2-K),\qquad
8\pi G(\rho_2+P_2)=-9\gamma Q(K-9H^2).
$$
Thus $\rho_2+P_2<0$ at $H=0$ for $\gamma>0$, but at fixed geometry the constraint also raises the required dust density. Including both effects and CP026's Euler term yields
$$
\begin{split}
\mu &= 3Q(1-\alpha Q)-\tfrac{27\gamma}{2}Q(3H^2-K),\\
D-K &= -\tfrac32 Q[1+\alpha Q+\tfrac32\gamma(K+9H^2)],\\
D\big|_{H=0} &= -\tfrac12K-\tfrac32\alpha K^2-\tfrac94\gamma K^2 .
\end{split}
$$
Terms quadratic in the couplings are omitted. The same acceleration follows by differentiating the constraint with $\dot\mu=-3H\mu$ at nonzero $H$ and taking the smooth limit. Radial affine $r''/r=(D-K)/a^2$ is more negative at fixed geometry for positive $\gamma$. A first-order turn with negative $\gamma$ would require $|\gamma|K>(2/9)(1+3\alpha K)$, where the correction must compete with the GR turn itself. This is not a controlled first-order prediction of a bounce or a general restriction on all curvature terms.

### 2. Exact metric $f(R)$ comparator: the extra field can rebound briefly

Set $\alpha=0$ here. For $\gamma>0$, $F=df/dR=1+2\gamma R>0$ along this trajectory. The Einstein-frame degree of freedom is the canonical scalar $\sqrt{3/2}\,\ln F$ in reduced-Planck units, with potential $(1-F^{-1})^2/(8\gamma)$ and vacuum mass $(6\gamma)^{-1/2}$. It is independent data in this comparison, not a fourth-order mode to include in a truncated EFT. The geometry and dust in this test are evaluated in the original Jordan metric. Use the exact equations
$$
3FQ=\mu+\gamma R^2/2-3H\dot F,\qquad
\ddot R+3H\dot R=(\mu-R)/(6\gamma),\qquad
D=R/6-2H^2-K .
$$
Take $a_0=1$, $H_0=\dot R_0=0$, $R_0=9$, enforcing $\mu_0=3+13.5\gamma$. These data are time symmetric and give $D_0=1/2$, a regular local rebound from contraction. They do not explain how an ordinary collapse generates the initial scalar excitation. Use fast time $u=t/\sqrt{6\gamma}$ and $h=H/\sqrt{6\gamma}$. At fixed $u$ and $\gamma\to0^+$, the rescaled system is smooth and reduces to $a=1$, $R=3+6\cos u$, $h=\sin u-u/2$. Consequently:
- Positive $H$ lasts $t=[1.895494267+O(\gamma)]\sqrt{6\gamma}$.
- $\max(aH)=[\sqrt{3}/2-\pi/6+O(\gamma)]\sqrt{6\gamma}$.
- The scale factor changes by $O(\gamma)$ during the rebound.

Lengths in these formulas are measured in $a_0$ and $\gamma$ in $a_0^2$. The derivatives are on the scalaron timescale, despite the small metric excursion. This is why taking $\gamma$ small in the exact trajectory does not reproduce order reduction. In a finite cap $0<\chi\le\chi_b<\pi/2$, two-way expansion needs $aH>\cot\chi_b$; for $\sin\chi_b=0.7$ this is $1.020204$. Numerical maxima were $0.087209$ at $\gamma=10^{-2}$ and $0.000839$ at $10^{-6}$, with none of five couplings meeting the cap criterion. This does not exclude different scalaron profiles, finite couplings, or inflationary solutions. No vacuum matching or perturbative stellar stability is claimed.

**Reproduce.** Run \texttt{python verify.py} with NumPy, SciPy 1.17 and SymPy 1.14. Four symbolic sign/conservation checks and three tolerances per scalaron run are recorded in \texttt{verification.txt} and \texttt{scalaron.csv}. The finest relative constraint residual over the sample is below $2\times10^{-14}$.

**Primary context.** [Parker and Simon, branch selection through order reduction](https://arxiv.org/abs/gr-qc/9211002); [Carloni, Dunsby and Solomons, exact $f(R)$ bounce conditions](https://arxiv.org/abs/gr-qc/0510130); [Starobinsky, nonsingular homogeneous semiclassical models](https://doi.org/10.1016/0370-2693(80)90670-X). Local exact $f(R)$ bounces are not a new phenomenon; the scope here is the comparison and finite-cap optical check.
