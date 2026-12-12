# Spherical constraint slice and sharp local stress criterion

Use \(ds^2=-\alpha^2dt^2+a^2dr^2+r^2d\Omega^2\), \(u=a^{-1}>0\), \(f=u^2\), \(\mu=r(1-f)/2\) the geometrized Hawking mass, and extrinsic curvature sign \(K_{ij}=-\mathcal L_n\gamma_{ij}/2\). The minimal massive Dirac singlet comparator is torsion free. With canonical radial spinor \(g,h\) rescaled by \(r\sqrt a\), set \(C=1/(2\pi)\), \(\Phi=\partial_r\phi\), \(\Pi=a\partial_t\phi/\alpha\), and
\[
D=\frac{\Pi^2+\Phi^2}{2}
 +\frac C{r^2}\operatorname{Re}(h^*g'-g^*h'),\quad
Q=C\left[\frac{m(|g|^2-|h|^2)}{r^2}
 -\frac{2\operatorname{Re}(g^*h)}{r^3}\right],\quad
J_0=-\Pi\Phi+\frac C{r^2}\operatorname{Im}(g^*g'+h^*h').
\]
Regularity \(g=O(r),h=O(r^2)\) with the usual even/odd parity makes all three finite at the center. For \(v=\alpha u\), the two radial canonical equations are
\[
 i g_t=\alpha m g-vh'-(v'/2+\alpha/r)h,\quad
 i h_t=vg'+(v'/2-\alpha/r)g-\alpha m h .
\]
Substituting into the diagonal and mixed orthonormal Hilbert stresses gives \(\rho=fD+uQ\), \(P_r=fD\) and \(J=fJ_0=T^{\hat0\hat r}\). In the mixed component the mass and angular cross terms are real inside the expression whose imaginary part enters the flux, and thus cancel. The scalar contributes \(\rho=P_r=f(\Pi^2+\Phi^2)/2\) and \(J=-f\Pi\Phi\).

With \(K^\theta{}_\theta=0\) on polar-areal slices, the ADM constraints and slicing relation give
\[
 \mu'=4\pi G r^2\rho,\quad
 (\log\alpha)'=\frac{1-f}{2rf}+4\pi G rD,\quad
 K^r{}_r=4\pi G r J/u,\quad
 \mu_t=-4\pi G r^2 \alpha uJ .
\]
The speed derivative simplifies to \(v'/\alpha=(1-f)/(ru)-4\pi G rQ\): the terms proportional to \(D\), including the profile-derivative terms, cancel. The radial principal symbols of the matter equations at fixed regular metric have speeds \(\pm v\): the scalar block swaps its first-order fields and the canonical spinor block is equivalent to a Hermitian Pauli matrix. In a local orthonormal frame their speeds are \(\pm 1\). This symbol check and the constrained tangent control do not constitute a proof of global regularity or of the complete reduced nonlinear initial-boundary problem.

## Finite-radius chart barrier

\[
 r f'=1-f-8\pi G r^2(fD+\sqrt f Q).
\]
For bounded smooth canonical inputs at finite radius, its right side at \(f=0\) is \(+1\). A continuous solution from \(f(0)=1\) cannot arrive at its first zero from above with a positive outward derivative. More quantitatively set \(L=\sup_r 8\pi G r^2 D_+\) and \(N=\sup_r 8\pi G r^2 Q_+\) on the chosen interval. Then \(rf'\ge1-(1+L)f-N\sqrt f\), so comparison at the positive root implies
\[
 \sqrt f\ \ge\frac{2}{\sqrt{N^2+4(1+L)}+N}.
\]
No sign assumption on the full density is required for this **parametrization** barrier. It is not a bound for arbitrary local frame momenta, arbitrary gauges, or time evolution. Holding the physical normal scalar momentum fixed would instead require \(\Pi=\Pi_{\rm phys}/u\), which diverges as \(f\to0\). For constant physical momentum with \(\Phi=0\) on a momentarily time-symmetric core, \(\rho\) is constant and \(f=1-8\pi G\rho r^2/3\); the first zero is a regular maximum of the areal radius in proper distance. The coordinate portion where this formal expression is negative is not part of the static areal chart. Both null expansions there vanish, not both become negative.

For a scalar Gaussian \(\Pi=e^{-r^2/2}\), \(\Phi=0\), put \(\eta=2\pi G\). The exact solution is
\[
 f(r)=\frac1r\int_0^r
       \exp[\eta(e^{-r^2}-e^{-s^2})]ds,\qquad
 f\ge(1+2\eta/e)^{-1}.
\]
This is an independent integrating-factor check, not an analytic solution of rotating or collapsing Dirac matter.

## Two-way sign gate

At a given radius \(K_\pm=\rho+P_r\mp2J\). At nonnegative local density, both \(K_\pm<0\) exactly when
\[
 d=-D>2|J_0|,\quad Q>0,\quad
 \frac{Q}{2(d-|J_0|)}<u\le\frac Qd .
\]
Derive by solving \(uQ-u^2d\ge0\) and \(uQ-2u^2(d-|J_0|)<0\) together, noting \(D<0\) is necessary. At each fixed profile point, reducing \(u\) sufficiently **removes**, rather than amplifies, an existing effect. In the negative interval the magnitude decreases monotonically as \(u\) decreases. If density was initially negative, changing \(u\) can first admit the point, so this is not a globally monotonic statement about the whole slice. A collapsing profile can evolve its \(D,Q,J_0\); this algebra does not constrain that evolution. Initial expansions in the polar chart are still \(\theta_\pm=\pm2u/r\); instantaneous \(K_\pm\) are not the expansions.

## Infinitesimal propagation control

Use scalar \(\Phi_t=(v\Pi)'\), \(\Pi_t=(r^2v\Phi)'/r^2\) and the canonical Dirac time equations to form \(D_t,Q_t\), with the row's radial splines differentiated. For \(z=\mu_t\), differentiating the mass ODE gives
\[
 z'=4\pi G r^2\left[fD_t+uQ_t-\frac{(2D+Q/u)z}{r}\right].
\]
Its independent solution is compared to the exact momentum flux. This is an infinitesimal identity check, not a finite time integration.
