# Hilbert stress on a nonpolar slice and a local de-trapping construction

Use \(ds^2=-\alpha^2dt^2+b^2dx^2+R^2d\Omega^2\). Set \(e_0=\alpha^{-1}\partial_t,e_1=b^{-1}\partial_x\), \(a_1=e_1\log\alpha,\ H_b=e_0\log b,\ H_R=e_0\log R,\ S_R=e_1\log R\). The radial boost connection has lowered frame form \(\omega_{01}=-(a_1 e^{\hat0}+H_b e^{\hat1})\). The two angular warp terms contribute \(H_R\gamma^0+S_R\gamma^1\) to the Dirac operator. Combined \(0,1\) connection contraction is
\[
 \gamma^0(H_b/2+H_R)+\gamma^1(a_1/2+S_R),
\]
in addition to the intrinsic sphere connection divided by \(R\). Use the canonical amplitudes \(g,h_s\) obtained by multiplying the local radial components by \(R\sqrt b\). Their common real factor cancels the temporal term and leaves the radial symmetrization derivative. With \(v=\alpha/b\) and \(\kappa=-1\) the reduced equations are
\[
 i g_t=\alpha m g-v h_{s,x}-(v_x/2+\alpha/R)h_s,\quad
 i h_{s,t}=v g_x+(v_x/2-\alpha/R)g-\alpha m h_s .
\]
The boost connection anticommutes with both corresponding gammas in the symmetrized Hilbert tensor; real derivatives of \(R\sqrt b\) cancel from its antisymmetrized radial bilinears. Write \(C=1/(2\pi)\) for the two magnetic states and proper radial derivatives as primes. On a slice \(b=1\) the full radial data are
\[
 P_D=C\operatorname{Re}(h_s^*g'-g^*h_s)/R^2,\quad
 P_\Omega=-C\operatorname{Re}(g^*h_s)/R^3,
\]
\[
 Q_D=\rho_D-P_D=C\left[m(|g|^2-|h_s|^2)/R^2-2\operatorname{Re}(g^*h_s)/R^3\right],\quad
 J_D=C\operatorname{Im}(g^*g'+h_s^*h_s')/R^2 .
\]
The angular pressure and trace persist for nonzero angular extrinsic curvature. Time-derivative terms proportional to \(m\) and \(1/R\) in the mixed antisymmetrization are real before taking the imaginary part; only the shown momentum bilinear remains. Direct Clifford contractions and then independent local-frame stress evaluations verify these cancellations. We use the classical minimal neutral singlet: no nonzero torsion or quantum state is inferred.

## Exact marginal gate with scalar compensation

At an outgoing marginal of the CP057 flat interior \(q=1,\theta_-= -4/R\). At a tangent maximum, \(s\theta_+=0\), which gives \(\rho-J=(8\pi G R^2)^{-1}=\sigma\). A radial canonical massless scalar has \(P_s=\rho_s\), so
\[
 T_{++}=\rho+P_r-2J=2\sigma-Q_D,\quad
 n(\theta_+)=-8\pi G T_{++}.
\]
Thus, centered at a constraint-consistent tangent marginal point, an upward turn requires exactly \(4\pi G R^2 Q_D>1\), together with the actual scalar complement \(\sigma-(\rho_D-J_D)\ge0\). This is not a geometric criterion evaluated on a fixed flat-space radius without solving the mass constraint. With inward or zero total flux, \(T_{--}=T_{++}+4J\le T_{++}\), hence the sign can be negative in both directions while the ingoing expansion remains negative.

## Pure prepared classical counterexample

Set the common compact profile \(g=B r f(r)\), \(h_s=\eta r g\), with \(f(r)>0\) on the interior of the compact radius \(R_d=.5\) and smooth at the center and edge. In the flat interior
\[
 P_D=-C\eta B^2 f^2,\quad
 \rho_D=C B^2 f^2(1-3\eta-\eta^2 r^2),\quad J_D=0 .
\]
If \(1/4<\eta<1/3\) and \(1-3\eta-\eta^2R_d^2>0\), the density is positive throughout support while \(\rho_D+P_D=CB^2 f^2(1-4\eta-\eta^2r^2)<0\). The smooth bumps at \(\eta=.30,.32\) satisfy the inequalities. With no scalar the mass constraint gives \(q(r)=2\mu(r)/r=8\pi G r^{-1}\int_0^r s^2\rho_D(s)ds\), linear in the squared amplitude. Its positive maximum lies strictly inside support: small at the regular origin, decreasing at and beyond the smooth outer boundary. Normalize the amplitude so this maximum is one. This gives a regular outgoing marginal sphere with \(\theta_-<0\) and \(n\theta_+>0\). The standard exact Schwarzschild ADM end is attached using the CP057 vacuum taper beyond \(2\mu\).

For neutral classical Einstein–Dirac, the smooth local Cauchy development and stability are the neutral specialization of the multi-spinor theorem of Müller–Nowaczyk. On the critical slice \(n\theta_+>0\) implies \(\theta_+>0,\theta_-<0\) shortly to the future along a regular local comparison. Continuous dependence gives the same later signs at the corresponding location for some nearby **initially future-trapped** amplitudes just above threshold. This is local loss of outgoing trapping for prepared classical initial data. It is not disappearance of every trapped surface, does not start from initially untrapped collapsing matter, and does not make both expansions positive. The scalar-coupled cases below are initial constraint/stress checks; no local well-posedness theorem for the coupled extension is assumed from the neutral pure case.

## Scaled mixed existence check

Let the scalar support be \(s\), use the CP057 scalar with dimensionless strength \(A\), and take the spinor's support \(2s\), \(g=\sqrt\beta\,r b(r/(2s))/s,\ h_s=\eta rg\), \(\eta=1/3-cs^2\), \(c>4/27\). For sufficiently small \(s>0\), density is nonnegative because \(1-3\eta-\eta^2r^2\ge s^2(3c-4/9)>0\) on spinor support (for positive \(\eta<1/3\)). The spinor density is \(O(1)\), whereas its tension is \(O(s^{-2})\). In the rescaled radius \(x=r/s\), its density changes the compactness equation by \(O(s^2)\); its flux is zero. Thus the first marginal threshold converges to the scalar threshold as \(s\to0\); the scalar maximum is isolated and the limiting radius \(x_*\in(0,1)\). At that threshold \(4\pi G r^2 Q_D\to(2G\beta/3)x_*^2 b(x_*/2)^2\), which can exceed one by choosing finite \(\beta\) sufficiently large. This proves an initial-slice constructive sign limit, not a semiclassical small-scale claim. The \(\beta=8,G=1\) sequence reproduces the nonzero margin.
