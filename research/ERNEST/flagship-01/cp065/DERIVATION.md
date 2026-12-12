# CP065: spherical mean torsion, complete local optics, and exact initial slices

## Fix the physical sign before choosing a current

Use \(+---\), gamma matrices satisfying \(\{\gamma^a,\gamma^b\}=2\eta^{ab}\), \(A^a=\sum \bar\Psi\gamma^a\gamma_5\Psi\), and the standard massive, Hermitian Dirac kinetic action. Curvature is \(R^\rho{}_{\sigma\mu\nu}=\partial_\mu\Gamma^\rho_{\nu\sigma}-\partial_\nu\Gamma^\rho_{\mu\sigma}+\cdots\), \(R=g^{\sigma\nu}R^\mu{}_{\sigma\mu\nu}\). With positive density \(T_{\mu\nu}=2\,\delta S_m/(\sqrt{-g}\delta g^{\mu\nu})\), attractive Einstein gravity needs \(-R/(16\pi G)\). Independent linearization about \(g_{00}=1+2\Phi,\ g_{ij}=-(1-2\Phi)\delta_{ij}\) verifies \(G_{00}=2\nabla^2\Phi\); the stated action gives \(\nabla^2\Phi=4\pi G\rho\).

Write the auxiliary contorsion \(C_{abc}=\epsilon_{abcd}B^d,\ \epsilon_{0123}=+1\). Exact Lorentz-matrix elimination gives \(R(C)-R(0)=6B^2+\) divergence and \(\mathcal L_{\mathrm D,C}=-3 B\cdot A/2\) after a consistent choice of orientation. The full action's stationary solution is \(B=-2\pi G A\), with induced
\[
 \mathcal L_{\rm int}=+g A^2,\qquad g=3\pi G/2.
\]
The unrestricted 24-component auxiliary algebra has full-rank Hessian and the same purely axial extremum. Both statements are checked by exact symbolic matrices. Reversing the EH coefficient at fixed curvature, signature and matter conventions reverses this quartic sign. Reversing the quartic itself is therefore tracked as a separately specified signed control, not silently imported. For example [Freidel, Minic and Takeuchi](https://arxiv.org/abs/hep-th/0507253) print a minus in Eq. 23 and use \(+---\) gamma matrices in footnote 4; Eq. 5 and the weak-field gravitational normalization must also be matched. [Popławski's spherical spinor analysis](https://arxiv.org/abs/2610.38738) gives a distinct stationary Wakano benchmark and explicit stress source. This checkpoint derives and checks its own action and does not adjudicate every sign convention or independently reproduce that paper.

**Prior interpretation change.** In this attractive-gravity action the weak-field limit of an ordinary massive axial Proca mediator with healthy \(+---\) mass term \(+M^2X^2/2\) and real \(hX\cdot A\) instead gives \(-h^2 A^2/(2M^2)\). CP030–041 remain results about their specified signed comparators; the simple real healthy-Proca construction is not a matched minimal-Cartan completion for the action above. This correction concerns the identification, not algebra for a separately defined signed model.

## Spherical parity-mixed matter and matter characteristics

Two equal-mass classical neutral species form the columns of \(\Psi=(U,V)^T\), with \(U=aI+bS,\ V=cI+dS,\ S=\boldsymbol{\sigma}\cdot\hat r\). (Here \(d\) is a spinor amplitude just within this ansatz, not the later normalized energy density.) The transformation \(S(R\hat r)=D(R)S(\hat r)D(R)^\dagger\) makes the columns transform with equal masses under the inverse compensating internal \(U(2)\); the spin and flavor traces in the stress and source give exact spherical symmetry. This retains both opposite parity channels rather than requiring reflection invariance of the fields. Direct traces give \(A^0=4\Re(a^*c+b^*d)\), \(A^r=4\Re(a^*b+c^*d)\) and \(A^\perp=0\). Each parity channel alone gives zero, but the rotationally equivariant pair can have timelike or spacelike **summed** axial current. For example \(a=c=1,b=d=0\) gives \(A^2=16\), whereas \(a=b=1,c=d=0\) gives \(A^2=-16\). Individual-species Fierz identities still hold. This is a classical mean current with a square of the **sum**, not a square of independently averaged species intensities. See [Finster, Smoller and Yau](https://arxiv.org/abs/gr-qc/9801079) for the separate static singlet construction.

Radial closure follows from \(\sigma\cdot\nabla(aI+bS)=a'S+(b'+2b/r)I\) in the flat local frame, and the diagonal spin/flavor symmetry persists in a general spherical tetrad. Eliminating torsion introduces no new characteristics. With radial component order \(a,b,c,d\) the principal matter symbol interchanges \(a\!\leftrightarrow\!d,\ b\!\leftrightarrow\!c\), with orthonormal speeds \(+1,-1\), each twice; the independent canonical scalar has ordinary null characteristics. This establishes matter principal causality in the reduced sector, not an independent global coupled PDE stability or long-time theorem.

## Complete stress, no direct null term

At fixed spatial spinor jets and tetrad, let \(\rho_0,P_{r0},J_0\) denote the free Dirac stress after its own normal derivative is taken. The contact adds \(H_{\rm nl}=-2g(A^0\gamma_5-A^i\alpha_i\gamma_5)\) to the on-shell Hamiltonian. The on-shell full matter Lagrangian is \(-g A^2\). In the symmetric Hilbert tensor the direct volume variation has zero null contraction, but the changed kinetic time derivative does not. Explicitly
\[
 \Delta\rho=\Delta P_r=\Delta P_\perp=-g A^2,\quad
 \Delta J=0,\quad
 \Delta(\rho-P_r)=0,\quad
 \Delta T(k_\pm,k_\pm)=-2g A^2.
\]
Absence of the flux correction follows from \(\Re \Psi^\dagger\alpha_i H_{\rm nl}\Psi=-2g(A^0 A^i-A^i A^0)=0\). The full spatial kinetic term is unchanged at fixed jets except the on-shell metric term. In Cartesian frame on a proper-flat slice the extrinsic spin connection consists of boosts; its real symmetric extrinsic coefficients cancel from the displayed stress formulas. The numerical audit explicitly adds nonzero spherical boosts. In the opposite signed comparator every \(\Delta\) is reversed. Pointwise \(z\) can remain invariant while the physical marginal condition and matter amplitude change; raw sign of a quartic term alone is not the optical test.

## Exact complete spherical prepared data

Let \(s=r/R\), \(q_0=s^2 e^{1-s^2}\), \(D_0=(r q_0)'=s^2e^{1-s^2}(3-2s^2)\). Set \(D=\omega^2D_0\) where \(\omega=1\) through \(s=1.05\), falls smoothly to zero by \(s=1.15<\sqrt{3/2}\), and stays zero. Let \(\rho_b=D/(8\pi G r^2)\), smooth and nonnegative at the center. On an annulus use \(k=1/2\) (constant spinor ratio), 
\[
 a=\sqrt X\cos\vartheta,\quad b=i\sqrt X\sin\vartheta,\quad c=ka,\quad d=kb,\quad
 X=X_*\sin^2\varphi .
\]
Here \(\varphi\) is a smooth bump equal to \(\pi/2\) on a neighborhood of \(r=R\), zero outside \(0.8R<r<1.10R\) and between those values elsewhere. Thus \(A^0=4kX,\ A^r=0\); the real-even and imaginary-odd angular jets give zero energy flux, including the nonlinear on-shell term. The sum has a substantive axial time component even though its spatial parts cancel. Exact spatial evaluation gives
\[
 P_{r0}=4 k X\vartheta',\quad
 Q=\rho_0-P_{r0}=2m(1-k^2)X+4kX\sin(2\vartheta)/r,\quad
 \rho_D=P_{r0}+Q-16g k^2X^2.
\]
Choose \(\vartheta(R)=0\), solve the smooth scalar equation on the support of the spinor,
\[
 \vartheta'=\frac{\rho_b}{4k X_*}-\frac{m(1-k^2)}{2k}-\frac{\sin(2\vartheta)}{r}+4g kX .
\]
The coefficients are smooth and bounded on the annulus, guaranteeing a unique smooth finite solution; no numerical sign choice depends on integration. Extending the cutoff-multiplied spinor by zero is smooth. Then the actual Dirac density equals \(\rho_b\sin^2\varphi\). Let an independent canonical massless scalar have zero spatial gradient initially and smooth normal momentum \(\Pi=\sqrt{\rho_b\,2}\cos\varphi\) (carry \(\omega\) itself through the square root). It supplies \(\rho_b\cos^2\varphi\), with \(P_{rs}=\rho_s\) and zero flux; it vanishes on the target plateau. Thus no negative compensating source is prescribed, total density is \(\rho_b\), and the equations determine the matter's normal derivatives.

With \(q=2\mu/r\) the mass equation is exactly \((rq)'=D\); integrate from regular center. Inside \(1.05R\) this is \(q=q_0\), maximized uniquely at \(R\) with \(q=1,q'=0,q''=-4/R^2\). Through \(1.15R\), integrate \(D\le D_0\) to get \(q\le q_0<1\) outside the target. Beyond matter support \(2\mu\) is constant and \(q\) decreases. The flat proper-slice extrinsic values \(h=\sqrt q/r,\ k_r=h+rh'\) solve the momentum and Hamiltonian constraints for zero flux, and are smooth at center because q starts at order \(r^2\) with even analytic \(h\). Beyond support choose \(h\) initially in its vacuum flat-slice form, then taper it to zero smoothly, using \(S^2=1-2\mu/r+(rh)^2,\ k_r=h+r\,dh/dr\) in areal coordinate r. This is an exact smooth vacuum junction with an asymptotically Schwarzschild end. No strictly trapped **round** spheres occur on the prepared slice and there is exactly one marginal round sphere. No claim about nonspherical surfaces or global evolution follows.

## Optical results and the new obstruction

Now define \(d=8\pi G R^2\rho,\ p=8\pi G R^2P_r,\ j=8\pi G R^2J,\ z=(d-p)/2\), \(K_\pm=8\pi G R^2T(k_\pm,k_\pm)\) with \(k_\pm=n\pm s\). A marginal tangent has \(d-j=1,\theta_+=0,\theta_-=-4/R\). Then \(n\theta_+=2(z-1)/R^2\) and the affine Raychaudhuri slope for an ingoing radial null ray is
\[
 R^2\frac{d\theta_-}{d\lambda_-}=-8-K_-=-10+2(z-2j).
\]
The \(-8\) from its initial convergence is essential. Negative null stress is **not** sufficient to make the ingoing expansion increase.

| Exact prepared profile | \(mR\) | \(X_*\) | \(K_\pm\), free at fixed jets | \(K_\pm\), actual | \(m^{-2}d\theta_-/d\lambda_-\) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Timelike, low turning score | \(10\sqrt2/9\) | \(3m/(40\pi G)\) | \(+10/9\) | \(-2/9\) | \(-63/20\) |
| Timelike, high turning score | \(6\sqrt2\) | \(m/(72\pi G)\) | \(-26/3\) | \(-10\) | \(+1/36\) |

Both have \(j=0,\ \Delta d=-2/3\) and are on the lower amplitude root continuously connected to zero coupling in the pointwise tangent test. The first has \(z=10/9\), \(n\theta_+=.09m^2\); torsion actually changes both null-source signs, but the incoming rays still converge and their expansion still decreases. The second has \(z=6,\ n\theta_+=5m^2/36\); both affine derivatives are positive at one sphere, but \(\theta_-\) remains negative there and the free comparator already has strongly negative null stress. Switching torsion off everywhere at fixed matter profiles is a distinct constraint problem; the reported free stress is the fixed-jet control and the corresponding pure mass comparison actually has \(q(R)>1\).

**General lower-root obstruction with free ingoing NEC.** At a fixed jet shape let \(\lambda\) be squared spinor amplitude, \(u_0=d_0-j_0\), \(B\lambda^2=-\Delta d\ge0\), and \(a_s=d_s-j_s\ge0\) for an independent canonical massless radial scalar. At a tangent \(1=\lambda u_0-B\lambda^2+a_s\); the lower branch has \(\lambda u_0\ge2B\lambda^2\), therefore \(B\lambda^2\le1-a_s\le1\). If the torsion-free Dirac stress obeys the ingoing NEC, \(z_0\le d_0+j_0\). The scalar has \(d_s+j_s\ge0\) and contributes no z. Consequently \(z-2j_{\rm tot}\le\lambda u_0+a_s=1+B\lambda^2\le2\) and \(R^2\,d\theta_-/d\lambda_-\le-6\). Thus a lower-root, fixed-shape mass shift from ingoing-null-positive free matter cannot overcome the incoming expansion's geometric focusing at this kind of tangent. This is not an obstruction to later stress changes, another branch, or alternate geometry.

The density pattern and high coherence are deliberately prepared at a strong contact fraction, not derived from ordinary collapse, a normal-state fermion ensemble, or quantum field evolution. Neither example establishes anti-trapping, sustained two-way expansion, or a causal development that begins with no trapped round spheres. Local positive outgoing derivative at an exact marginal tangent is consistent with a preceding trapped neighborhood. No full coupled evolution was performed.
