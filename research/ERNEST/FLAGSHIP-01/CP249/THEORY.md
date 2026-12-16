# CP249: three inequivalent notions of reversal

Use $ds^2=e^{2S}(-dt^2+dx^2)+R^2d\Omega^2$, $P=R_t$, $V=S_t$, $f=T_{\hat t\hat x}$, and $F=1-2Gm/R=e^{-2S}(R_x^2-P^2)$. The opposite compensated CP247 phases have the same stress. Freeze $S=0$ initially; $f=0$ is algebraic, not imposed by postprocessing. Prescribe
$$R_x=\sqrt{F+P^2},\quad V=P_R,\quad m_R=4\pi R^2\rho,\quad P=-\beta R(1+R^2/L^2)^{-3/2}.$$
Indeed $R_{xx}=PP_R+Gm/R^2-4\pi GR\rho$. The Hamiltonian $R_{tt}+R_{xx}-2VP+4\pi GR(\rho+p_r)=0$ follows on substituting the mixed evolution $R_{tt}=R_{xx}+4\pi GR(\rho-p_r)-2Gm/R^2$. Momentum $P_x-VR_x+4\pi GR f=0$ is immediate. There is central vacuum and compact stress support $1<R<2$ with $m(0)=0$, $P=O(R)$ at the center and $O(R^{-2})$ at large R. The initial expansion of the slice normal is $P_R+2P/R=-3\beta(1+R^2/L^2)^{-5/2}$. Where $\rho+p_r>0$, the normal is initially the unique future timelike eigenvector of the radial stress block, so $u(R)=P<0$ for $\beta>0$ is an invariant energy-frame statement.

## Free energy frame

Project $\nabla_aT^{ab}=0$ on the radial unit vector $e_{\hat x}$ in the energy frame:
$$a_u\cdot e_{\hat x}=-\frac{(p_r)_x+2(p_r-p_t)R_x/R}{\rho+p_r}.$$
Initially $p_r=0,\ p_t=\rho/2$, hence $a_u\cdot e_{\hat x}=R_x/R$. The warped Hessian is $(\nabla^2R)(u,u)=R_{tt}-VP=-Gm/R^2-4\pi GRp_r$. Therefore
$$A_E=u(uR)=(1+P^2-3Gm/R)/R.$$
It is positive when $2Gm/R<2/3$, although on both radial nulls $D_\pm U_\pm=-4\pi GR\rho<0$ at this slice for $U_\pm=e^{-2S}(P\pm R_x)$.

At a supported radius with strict compactness and energy-frame margins, $\beta=0$ gives $uR=0$ and positive proper-time derivative $A_0=(1-3Gm/R)/R$. The free metric wave sources are algebraic in spinors, and the chirals propagate at conformal speeds $\pm1$. Smooth local solutions and parameter dependence on an annulus with $R>0$ give, by the implicit function theorem, a simple positive reversal time for all sufficiently small positive $\beta$,
$$\tau_*=\frac{\beta R(1+R^2/L^2)^{-3/2}}{A_0}+o(\beta).$$
Both null signs remain initially unchanged by strict continuity margins. This is not a claim at arbitrary $\beta$ or late time.

## Conserved charge frame

The rescaled vector current has $n=\sum_s h_s^\dagger h_s$ and $J=\sum_s s h_s^\dagger X h_s$. Initially $J=Z_\Sigma=0$, where $Z_\Sigma=\sum_s h_s^\dagger Zh_s$; $J_t=-n_x+2e^S Z_\Sigma/R=-n_x$. Frame speed is $J/n$. With the same Hessian but acceleration from the current rather than pressure, the initial areal acceleration is
$$A_N=-Gm/R^2-R_x^2\partial_R\log n.$$
Here $n\propto R\,\mathrm{bump}(R)^2$; at $R=1.5$ its log derivative is $1/R$. Consequently $A_N<0$, opposite to $A_E>0$, and by continuity the charge remains inward through the sufficiently weak energy-flow turn. This is a classical conserved current, not experimentally prepared fermion number.

## Vacuum endpoint treatment

On a vacuum interval with constant mass $M$, define $F_v=1-2GM/R$. Use $z=R+2GM\log(R/(2GM)-1)$ outside, $z=R$ inside. Initial velocity and gradient of $z$ are $z_t=P/F_v$ and $z_x=R_x/F_v$. The vacuum traces solve the flat 1+1 wave equation for $z$, with $e^{2S}=F_v(z_x^2-z_t^2)$. The analytic traces replace only the two far ghost rows on each side at every RK stage; during the tested time their source intervals remain in initial vacuum. They repair the moving-slice numerical boundary, not the scientific force.

## Distinct scope

[Ventrella and Choptuik](https://arxiv.org/abs/gr-qc/0304007) study spherical classical massless Dirac critical collapse; [Hayward](https://arxiv.org/abs/gr-qc/9408002) establishes the Misner–Sharp trapping criterion. Neither is contradicted. The analytic argument is local; simulation includes backreaction, but no real stellar state, quantum preparation, geodesic completeness, trapping reversal, or sustained expansion is established.
