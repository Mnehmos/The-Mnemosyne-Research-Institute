# CP248 exact continuum result: sixth-order optical separation and a sign balance

## Setup
Use [CP247](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/268) with contact off, initially \(S=R_t=S_t=0\), with smooth compact shell envelope \(a\), \(R>0\) on its support and \(R_x>0\). The chiral data are \(h_\pm=a e^{ic\alpha/2}e^{-i\alpha X/2}(1,e^{\pm i\theta})^T\), \(c=\cos\theta,\ s=\sin\theta\), \(0<\theta<\pi/2\). The opposite full configuration replaces \(\alpha\) by \(-\alpha\). Write \(\Delta=(+\alpha)-(-\alpha)\). The scalar phase compensates radial flux and makes initial full stress and geometry identical. The reduced metric is \(e^{2S}(-dt^2+dx^2)+R^2d\Omega^2\). Set \(\lambda=e^S/R\), \(C=[h_+,Zh_-]\), \(Q=\mathrm{Tr}(YCC^\dagger)\), where \(X,Y,Z\) are Pauli matrices.

## Two-point propagation and exact cancellations
\(C_t=-XC_x-i\lambda YC\). For \(K=C(x)C(y)^\dagger=k_0 I+k_xX+k_yY+k_zZ\), let \(u=(x+y)/2,\ v=(x-y)/2\), \(d=\partial_u,\ e=\partial_v\), \(\ell_\pm=\lambda(x)\pm\lambda(y)\). The four equations are
\[
k_{0t}=-d k_x-i\ell_-k_y,\quad k_{xt}=-d k_0+\ell_+ k_z,\quad
k_{yt}=ie k_z-i\ell_- k_0,\quad k_{zt}=-ie k_y-\ell_+ k_x .
\]
At \(t=0\) write \(a_x=a(x),a_y=a(y)\), \(\delta=(\alpha(x)-\alpha(y))/2\), \(\mu=(\alpha(x)+\alpha(y))/2\). The two angular contributions to \(K\) cancel in \(Z\) and the two longitudinal contributions cancel in \(X\). Consequently
\[
\Delta k_0=4ia_xa_y[\sin(c\delta)\cos\delta-c\cos(c\delta)\sin\delta],
\quad \Delta k_y=4ia_xa_y s\cos\mu\sin(c\delta),\quad
\Delta k_x=\Delta k_z=0 .
\]
The compensated phase is why \(\Delta k_0\) starts at \(v^3\), not \(v\). Define \(\Delta k_0=i A v^3+O(v^5)\), \(A=-4a^2cs^2\alpha_x^3/3\). Differentiating the propagation equations gives, on the diagonal,
\[
\Delta Q^{(j)}=0\quad (j=0,1,2,3,4),\qquad
\Delta Q^{(5)}=96\lambda_x A-24\lambda A'
       =32cs^2\lambda^5\,\partial_x\!\left(\frac{a^2\alpha_x^3}{\lambda^4}\right).
\]
Here primes and all coefficients on the right are initial spatial derivatives. For a short derivation of the fifth coefficient, put \(b=2\lambda_x,\ d_0=2\lambda\). The initial difference has zero \(X,Z\) components, giving \(\Delta k_z^{(2)}=i(-4bA+d_0 A')v^3+O(v^5)\). This gives \(\Delta k_y^{(3)}=(12bA-3d_0 A')v^2+O(v^4)\). The \(X\) third derivative has no term below \(v^3\), hence \(\Delta k_z^{(4)}=-2i(12bA-3d_0 A')v+O(v^3)\). Finally \(Q=2 k_y|_{v=0}\). The terms from nonconstant \(\lambda(t)\) do not change the displayed powers: \(\lambda_t=\lambda_{ttt}=0\) initially in each geometry, \(\lambda_{tt}\) agrees, and \(\ell_{-,t^j}=0\) on the diagonal. In \(k_z^{(4)}\) the angular coefficient corrections are \(O(v^3)\), as verified by a symbolic calculation with arbitrary common second and fourth time derivatives of \(\lambda\).

This argument uses the coupled geometry, not a fixed background. In particular \(R_{tt}=R_{xx}+W,\ S_{tt}=S_{xx}-W/R-8\pi G e^S Q/R^3\), with \(W=8\pi G e^S Q/R^2-(e^{2S}+R_t^2-R_x^2)/R\). By induction with the vanishing initial differences in \(Q\), the two geometries agree through order six: enough to justify use of a common \(\lambda\) jet through order four. Even time derivatives of the differences at fixed \(x\) vanish by phase exchange and time reversal. This parity alone is not the vanishing of the third derivative; that uses the actual compensation.

## Optical and invariant curvature consequences
Let \(D_\epsilon=\partial_t+\epsilon\partial_x\) and \(U_\epsilon=e^{-2S}(R_t+\epsilon R_x)\). The difference along rays launched at the same initial coordinate and affine normalization obeys
\[
D_\epsilon^j\Delta U_\epsilon=0\quad(0\le j\le5),\qquad
L:=D_\epsilon^6\Delta U_\epsilon
 =\frac{8\pi G}{R^2}\Delta Q^{(5)}
 =\frac{256\pi G c s^2\lambda^5}{R^2}\partial_x\!\left(\frac{a^2\alpha_x^3}{\lambda^4}\right).
\]
This is independent of direction \(\epsilon\) at leading order; the next coefficient can be direction dependent and large relative to a small \(L\). The leading coefficient also applies with a common affine tangent initially, because all lower difference jets vanish. Separately the angular Ricci eigenvalue is \(8\pi G p_t=8\pi G e^{-S}Q/R^3\) by the free trace-free stress. Its matched fifth derivative is \(L/R\). It is a local curvature discriminator, not just a difference in the radial coordinate.

A constant \(\alpha\) gives exact all-time identity by CP246's constant flavor-unitary, not merely \(L=0\). If \(\alpha\) is nonconstant on a connected component with \(a\ne0\), and \(a\) vanishes at each edge with finite smooth phase derivatives and finite nonzero \(\lambda\), then \(B=a^2\alpha_x^3/\lambda^4\) is nonzero somewhere but vanishes at both edges. Hence
\(\int R^2\lambda^{-5} L\,dx=256\pi G c s^2[B]_{\rm edges}=0\),
and \(L\) must take both signs. Thus **no compact smooth phase gradient in this family can favor one phase sign uniformly across the shell at the first nonzero optical order**. Locally one can make \(L=0\) with nonzero gradient by setting \(B\) constant on an interval; this is not an all-time degeneracy or a bounded nonzero solution all the way to the edges. The constraint in areal radius on such an interval is \(m_R=4\pi\tan^2\theta\, y\cos\alpha/|g_0|\) and \(\alpha_R=(B\lambda^4/a^2)^{1/3}/\sqrt{1-2Gm/R}\); regular local solutions follow on intervals with \(a>0,\ R_x>0\).

## Bounds on interpretation
The sign balance is for the **difference** between matched phases, and only its leading early coefficient. It is not a signed-energy balance of an individual state, nor an obstruction to late turnaround, quantum negative-energy preparation, or sustained collapse reversal. It neither refutes nor extends to the critical solutions of [Ventrella–Choptuik](https://arxiv.org/abs/gr-qc/0304007); [Hayward](https://arxiv.org/abs/gr-qc/9408002) supplies the mass/trapping comparator, not this phase-dependent result. The next direct question is which constrained, contracting initial data preserve a physically interpretable spinor source, before optimizing a tiny transient.
