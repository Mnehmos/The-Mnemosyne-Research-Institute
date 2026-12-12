# Regular proper-distance slice and local trapping argument

Choose \(ds^2_{\rm slice}=dl^2+R(l)^2d\Omega^2\), \(S=R'\), \(K^l{}_l=k\), \(K^\theta{}_\theta=h\), \(K_{ij}=-\mathcal L_n\gamma_{ij}/2\), and \(J=T^{\hat0\hat l}\). Then \(nR=-hR\), \({}^{(3)}\mathcal R=2(1-S^2-2R S')/R^2\), \(K^2-K_{ij}K^{ij}=4kh+2h^2\), and the radial momentum divergence is \(2(S/R)(k-h)-2h'\). The constraints reduce to
\[
 S'=\frac{1-S^2}{2R}+R(kh+h^2/2-4\pi G\rho),\quad
 h'=\frac S R(k-h)-4\pi GJ.
\]
Define \(\mu=R(1-S^2+(hR)^2)/2\). Differentiation and substitution give \(\mu'=4\pi G R^2(S\rho-hR J)\). For finite positive \(R\), null directions \(k_\pm=n\pm s\) have expansions \(\theta_\pm=-2h\pm2S/R\). Consequently \(1+\theta_+\theta_-R^2/4=2\mu/R\). No sign restriction on \(S-hR\) is built into this slice.

## Flat interior and smooth vacuum ADM exterior

Use \(R=l=r,S=1\) inside the scalar support and set \(v=rh\ge0,\ q=v^2\). Then
\[
(rq)'=8\pi G r^2(\rho-\sqrt q\,J),\quad
k=4\pi G\rho/h-h/2
\]
for \(h>0\). On a regular center, \(q=(8\pi G\rho_0/3)r^2+O(r^4)\). Write \(q=r^2H\) and use the integral equation
\[
H(r)=\frac{8\pi G}{r^3}\int_0^r x^2\{\rho(x)-x\sqrt{H(x)}J(x)\}\,dx.
\]
Since \(H(0)>0\), \(\rho\) is even and \(J=O(r)\) is odd, it gives a positive smooth regular-origin solution (a contraction for sufficiently small radius). The tested scalar has \(\Pi_n=A b(r)\), \(\Phi_s=A\xi r b(r)\), \(b=\exp(1-1/(1-r^2))\) for \(r<1\) and zero outside. The positive energy satisfies \(\rho=(\Pi_n^2+\Phi_s^2)/2\), \(J=-\Pi_n\Phi_s\), \(\rho\ge |J|\), and \(T_{k_\pm k_\pm}=(\Pi_n\pm\Phi_s)^2\). The scalar itself is smooth with \(\phi(r)=-\int_r^1\Phi_s(x)dx\) inside, extended by zero outside.

Outside scalar support, retain constant \(\mu=M\) and the ingoing flat PG geometry until \(r_a>\max(1,2M)\). Between \(r_a\) and \(r_b\), choose a smooth cutoff \(w\) from 1 to 0 and set
\[
 h=w\sqrt{2M/r^3},\quad S=\sqrt{1-2M/r+(hr)^2},\quad k=h+r\,dh/dr,\quad dl=dr/S.
\]
Since \(r_a>2M\), \(S>0\) throughout the taper. The formulas satisfy both vacuum constraints identically. At \(r\ge r_b\) this is the ordinary time-symmetric spatial Schwarzschild end, so the usual ADM mass is \(M\); the flat PG interior alone would not furnish that standard end. Smooth scalar support and the flat cutoff derivatives make the joins smooth. The data may include horizon crossings before the taper.

## Critical amplitude and local dynamics

For fixed \(\xi\ge0\) the right side of the \(q\) ODE strictly increases with \(A^2\) inside the matter at fixed \(q>0\) since \(\rho\ge0,J\le0\). The regular central coefficient also increases with \(A^2\); comparison gives strict ordering of \(q(r)\) for all finite \(r>0\) before the exterior gauge taper. Beyond matter the compactness is \(2M/r\) regardless of taper. The maximum starts below one at small \(A\), grows without bound since \((rq)'\ge8\pi G r^2\rho\), and is continuous. It is attained inside the matter because the derivative at the smooth support endpoint is negative. Thus there is a unique threshold amplitude. For the tested \(\xi\le0.8\), the maximum is also global in a useful stronger sense: at any fixed level \(q=c>0\), the sign of \(q'\) there is the sign of \(8\pi G A^2 X_c-c\), with \(X_c=r^2 b^2(1+\xi^2r^2+2\xi r\sqrt c)/2\). The second derivative of \(\log X_c\) is strictly negative on \((0,1)\): the polynomial contribution is at most \(2\xi^2\), while the first two factors contribute at most \(-2-4\). Thus each level has at most one entry and one exit (away from tangencies), validating the single-peak threshold search.

At outgoing marginality \(S=hR\), \(\theta_-<0\) on the contracting branch. Differentiate \(\theta_+\) along the slice and substitute the constraints:
\[
 s(\theta_+)=R^{-2}-8\pi G(\rho-J).
\]
At the same sphere Raychaudhuri gives \(k_+(\theta_+)=-8\pi G T_{k_+k_+}\); shear vanishes and any nonaffinity term is multiplied by \(\theta_+=0\). Since \(2s=k_+-k_-\), this yields
\[
 k_-(\theta_+)=-2/R^2+8\pi G(\rho-P_r).
\]
The massless scalar has \(P_r=\rho\), so \(k_-(\theta_+)=-2/R^2\) and \(n(\theta_+)<0\). At the tangent threshold \(s(\theta_+)=0\) and \(n(\theta_+)=-2/R^2\). This exterior-facing derivative does not classify the two nested roots by their radial order; both have negative cross-null derivative. A local regular future extension of the threshold slice therefore contains a future-trapped sphere. Standard local smooth Einstein–scalar Cauchy evolution and continuous dependence then give a strictly initially untrapped subcritical member sufficiently close to threshold with a later locally trapped sphere. For example, work in regular wave coordinates with trace-reversed source \(R_{\mu\nu}=8\pi G\,\partial_\mu\phi\partial_\nu\phi\), and use hyperbolic local existence for the reduced wave system, with its constraints propagated. This existence argument does not certify that any particular numerical subcritical row traps, a global end state, or an event horizon.

## Radius and amplitude sensitivity

For the specified family, \(z=\partial_A q\) solves \(z' =16\pi G r A(\rho_1-\sqrt q J_1)+(-1/r-4\pi G r A^2J_1/\sqrt q)z\), with labels 1 indicating unit amplitude. At fixed critical radius and fractional distance \(\delta=1-A/A_*\), the initial outgoing expansion behaves as \(\theta_+\sim (A_* z/R_*)\delta\). In a local Gaussian-normal comparison, follow the normal worldline through the fixed critical areal radius on each initial slice. If smooth Cauchy solutions are differentiated in the smooth parameter family, the implicit function theorem gives the zero time on that one worldline as \(\tau(\delta)=(A_* z R_*/2)\delta+o(\delta)\). This is a local asymptotic calibration, not the time of first trapping anywhere or a time evolution of any sampled row.
