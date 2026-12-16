# CP245 | Joint cost of charge transport, angular stress and contact

## Variables and restrictions
Use the unchanged CP233 conformal evolution with G=.1, initially proper radial coordinate, fixed magnetic doublet and massless classical commuting fields. This is not an expectation value of a quantum fermionic state. \(R,S\) are areal radius and conformal factor; \(m=R[1+e^{-2S}(R_t^2-R_x^2)]/(2G)\) is Misner–Sharp mass. The inherited signed quartic coupling is \(g=-3\pi G/2\) or zero. We compare convention with Freidel–Minic–Takeuchi (Eq. 23, minimal coupling and infinite Immirzi parameter); this is not a claim for arbitrary nonminimal operators, dense quantum matter, or other spherical spin matter.

For each complex two-component chiral doublet \(c_s\), let \(n_s=c_s^\dagger c_s\) and \((x_s,y_s,z_s)=c_s^\dagger(X,Y,Z)c_s\), using Pauli matrices. Set \(n=n_++n_-\), \(\delta=n_+-n_-\), \(M=x_++x_-\), \(J=x_+-x_-\), \(Q=y_+-y_-\), \(Z_d=z_+-z_-\). \(J\) is radial number-current density, not the stress flux \(f=T_{\hat t\hat r}\). \(M\) is the axial bilinear, not mass \(m\). Write \(K=\delta^2-M^2\).

## Exact local separation and sharp algebra
Let \(H_0c\) be the no-contact spatial differential action on the frozen slice and \(a_0=\Re(c^\dagger H_0 c)\). CP233 implements
\[
 H_gc_s=H_0c_s-\frac{4g}{R^2}(s\delta I-MX)c_s,\qquad
 \rho=\frac{2e^{-2S}}{R^2}a_0-\frac{4g e^{-2S}}{R^4}K,\quad
 p_r=\rho-\frac{2e^{-S}}{R^3}Q.
\]
At frozen \(c,c_x,R,S\), varying \(g\) shifts \(\rho,p_r,p_\perp\) equally and leaves \(f\) unchanged: the contact term in the stress flux is proportional to \(\sum_s[s\langle X\rangle_{c_s}s\delta-sM n_s]=\delta M-M\delta=0\). The metric-proportional bare contact term alone contracts to zero with null vectors; the displayed total stress shift includes the changed on-shell derivative. The mixed derivative is
\[
 W=(\partial_t+\partial_x)(R_t-R_x)=(\partial_t-\partial_x)(R_t+R_x)
  =\frac{2Ge^S}{R^2}(4\pi Q-e^Sm).
\]
Conventions distinguish this coordinate mixed derivative from affine own-ray slopes. Define \(U_\pm=e^{-2S}(R_t\pm R_x)\). Then \((\partial_t\pm\partial_x)U_\pm=-4\pi G R(\rho+p_r\pm2 f)\) on the continuum constraints. \(\rho\ge0\) further requires \(e^{-S}Q/R^3>|f|\) for both own derivatives to be strictly positive. At fixed matter derivative and metric, helpful contact may make an own derivative positive; it cannot make a nonpositive \(W\) positive.

Pure two-spinor Bloch identities give \(x_s^2+y_s^2+z_s^2=n_s^2\), hence
\[
 M^2-\delta^2+J^2+Q^2+Z_d^2+(y_++y_-)^2+(z_++z_-)^2=n^2.
\]
A helpful contact for \(g<0\) requires \(K<0\) and \(-K\le n^2-J^2-Q^2\). This is sharp when \(\delta\) is not independently fixed. In units \(n=1\), let \(u=J/n\), \(x=Q/n\), and \(L=\sqrt{1-u^2}\). For any \(|x|\le L\), \(|u|<1\), choose \(M=\sqrt{L^2-x^2}/L,\ \delta=uM\), then \(x_\pm=(M\pm u)/2,\ y_\pm=\pm x/2,\ z_\pm=0,\ n_\pm=(1\pm\delta)/2\) satisfy both sphere equations. Each vector is realized by a pure two-spinor; multiplying by \(\sqrt n\) restores scale. For \(|u|=1\), choose \(M=\delta\) and \(Q=Z_d=0\). For given \(n_s,M,J\), the sharp conditional limit also follows directly from each Bloch disk: \(|Q|\le\sum_s \sqrt{n_s^2-(M+sJ)^2/4}\), when both radicands are nonnegative. None of these pointwise witnesses ensures any constraint-consistent neighborhood or gradient.

## Two-ray threshold
For \(m>0\), \(W>0\) requires \(x>q_*:=e^Sm/(4\pi n)\). Write \(h=e^S/(2R)\), \(\beta=2|g|n/R^2\), \(F=e^{2S}R^2|f|/(2n)\). Both own derivatives positive requires \(a_0/n<hx+2gK/(R^2n)-F\). Together with the exact budget, no candidate passes if \(q_*\ge L\). Otherwise a necessary upper envelope is
\[
 \frac{a_0}{n}<\mathcal B=h\xi+\beta(L^2-\xi^2)-F,\quad \xi=\min(L,\max(q_*,h/(2\beta))).
\]
For \(\beta=0\) use \(\xi=L\). The closed interval gives a supremum when its lower endpoint is strictly disallowed. The independently maximized estimate \(hL+\beta L^2-F\) is looser and inconsistent as a saturation claim. The best possible threshold is unchanged from no contact for \(\beta L\le h/2\), equivalently \(8|g|nL/(Re^S)\le1\); a specific state can still benefit at fixed suboptimal \(Q\). As \(q_*\uparrow L\), the available helpful contact is at most \(\beta(L^2-q_*^2)\), which goes to zero. On a finite interval where the local prerequisite is imposed and \(\Omega>\sup\mathcal B\), Cauchy–Schwarz on \(H_0-\Omega\) gives \(\int e^Sm(\Omega-\mathcal B)^2/(4\pi)\le\int\|(H_0-\Omega)c\|^2\). No conserved nonlinear spectral measure or self-adjoint truncated action is asserted.

## Exact pure-contact rotation, not the coupled PDE
Freeze \(R\) and switch off \(H_0\) for the isolated local subflow. Because the remaining Hamiltonians commute with \(I,X\), \(n_s,x_s\), and hence \(n,J,M,\delta,K\), are conserved. Both chiral Bloch vectors rotate about \(X\) at the same angular rate \(\omega=8gM/R^2\): \(Q(t)=Q(0)\cos(\omega t)-Z_d(0)\sin(\omega t)\), \(Z_d(t)=Z_d(0)\cos(\omega t)+Q(0)\sin(\omega t)\). Thus contact can rotate an existing angular phase into \(Q\), but cannot create angular capacity \(\sqrt{Q^2+Z_d^2}\) in this subflow. If \(q_*>0\) is fixed and this capacity is \(A\), the fraction of a complete nonzero-frequency contact cycle above the mixed threshold is 0 when \(A/n\le q_*\), otherwise \(\arccos(nq_*/A)/\pi\). Azimuthal/chiral phase choice, radial free evolution and evolving geometry are not frozen in the full problem. The isolated result is not a solution of Einstein's constraint evolution. Instantaneous signs of mixed and own derivatives are not themselves positive expansions, nor necessary at every time for eventual two-way expansion.

## Coupled matter balance: explicit contact drops out of the capacity rates
The full matter RHS gives \(n_t=-J_x\), \(\delta_t=-M_x\), \(J_t=-n_x+2\lambda(z_++z_-)\), \(M_t=-\delta_x+2\lambda Z_d\), where \(\lambda=e^S/R\). Define \(P_Y=\sum_s\Im(c_s^\dagger Y\partial_x c_s)\) and \(P_Z=\sum_s\Im(c_s^\dagger Z\partial_x c_s)\). Then \(Q_t=-2P_Z-\omega Z_d\), \((Z_d)_t=2P_Y-2\lambda M+\omega Q\) with \(\omega=8gM/R^2\). Thus, with the same fields and spatial derivatives,
\[
 \partial_t(Q^2+Z_d^2)=4(-QP_Z+Z_dP_Y-\lambda MZ_d),\qquad
 \partial_t K=2(M\delta_x-\delta M_x)-4\lambda MZ_d.
\]
Both rates have zero explicit contribution from \(g\), even in the full RHS. Indirect changes under coupled evolution remain possible because fields and phase gradients depend on \(g\). No global conservation for either quadratic quantity follows from this identity.
