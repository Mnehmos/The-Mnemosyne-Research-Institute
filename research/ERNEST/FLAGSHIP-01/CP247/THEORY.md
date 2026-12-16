# CP247 | Radially shaped hidden phases at fixed initial stress
Levario Ramirez. Technical checkpoint, 16 December 2026 UTC.

## Scope and setup
Use the classical commuting spherical massless doublet and frozen reduced equations from [CP246](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/267). The contact coupling is either \(g_0=-3\pi G/2\) or zero, \(G=.1\). The initial slice is geometrically time-symmetric and the center vacuum. This is not a model of a forming star with locally prepared positive-energy quantum matter.

Write \(X,Y,Z\) for the Pauli matrices, \(\sigma=\pm1\) for chirality, \(c=\cos\theta\), \(s=\sin\theta\), and \(u_\sigma=(1,e^{i\sigma\theta})^T\). From the CP246 real support envelope \(a(R)\) and \(y=.75b(R)^2\), use
\[
 h_\sigma=a(R)e^{ic\alpha(R)/2}e^{-i\alpha(R)X/2}u_\sigma,
 \qquad
 a^2=\frac{R s\,y}{8|g_0|c^2}.
\]
Opposite phase labels mean flipping all of \(\alpha\). They are not chirality labels.

## Full matching of the initial gravitational sources
The norms and \(X\) bilinears of both chiral blocks coincide, so the chiral differences \(\delta,J\) vanish, \(M=cn\), and the axial scalar \(K=-M^2\). The angular sum \((Q,Z_d)=(Q_0\cos\alpha,Q_0\sin\alpha)\) follows by rotation. Thus \(K,Q\) match under \(\alpha\mapsto-\alpha\). The radial kinetic piece is proportional to \(\chi_x J-\alpha_x\delta/2\) and vanishes for either phase. Without the common scalar phase, the radial flux would change sign. Its cancellation is exact:
\[
 f = \frac{2 e^{-2S}}{R^2}
       \left(\tfrac12\alpha_x M-\chi_x n\right)=0,
 \quad \chi=\tfrac12c\alpha .
\]
Take \(S=R_t=S_t=0\), then \(m_x=4\pi R^2\rho R_x\), \(R_x=\sqrt{1-2Gm/R}\) and
\[
 \rho=\frac{\tan^2\theta}{|g_0|}\frac{y}{R^2}
           (\cos\alpha-\mathbf{1}_{g=g_0}y).
\]
The four spherical stress components coincide for opposite signs, and \(|\alpha|\le .6\) makes the initial ordinary density nonnegative. The initial radial momentum constraint is then exactly satisfied. Different unsigned shapes or different couplings generally have different masses and initial metrics; only opposite signs of the same shape and same coupling are pointwise matched.

## Obstruction to the constant free-flavor symmetry
In the free equations \(C=[h_+,Zh_-]\) evolves by the same Hamiltonian on each column. The constant right-unitary transformation from CP246 preserves \(C_xC^\dagger\), not just \(CC^\dagger\). For the plus-phase columns \(b_1,b_2\) this follows from
\[
 CC^\dagger=2a^2(I+s\cos\alpha\,Y),\qquad
 b_1b_1^\dagger-b_2b_2^\dagger=2a^2(cX+s\sin\alpha\,Z).
\]
The phase derivative of \(C_x\) multiplies the columns by
\(i\alpha_x(cI-X)/2\) and \(i\alpha_x(cI+X)/2\), respectively. The product \(XZ=-iY\) gives the exact witness
\[
 (C_x C^\dagger)_{+\alpha}-(C_x C^\dagger)_{-\alpha}
    = 2i a^2 c s \,\alpha_x\cos\alpha\,Y.
\]
It is nonzero at any nonzero-amplitude point with nonzero phase gradient for the tested range \(0<\theta<\pi/2\), \(|\alpha|\le .6\). No single constant right-unitary can implement the map there. Conversely, if \(\alpha\) is constant on the connected support, the CP246 symmetry applies. A nonzero witness does not itself prove a difference in geometry: that distinction requires evolution or a curvature derivative test.

## Early-time optical separation
Both \(P_Y=\sum_\sigma\Im(h_\sigma^\dagger Y h_{\sigma,x})\) and \(P_Z\) (with \(Z\)) vanish initially. In either contraction the scalar phase multiplies a vanishing sum of the corresponding spin bilinears, while multiplication by \(X\) yields a purely imaginary matrix expectation multiplied by \(i\). Thus the exact CP246 initial production \(Q_t=-8gM Z_d/R^2\) holds for shaped phases. Stress conservation fixes \(\Delta\rho_t=\Delta f_t=0\) on the matched slice. From \(\rho-p_r=2Q/R^3\) there at common \(S=S_t=0\), the initial matched pair has \(\Delta p_{r,t}=-4 Q_t^{(+)} /R^3\). For \(U_\epsilon=e^{-2S}(R_t+\epsilon R_x)\) and \(D_\epsilon=\partial_t+\epsilon\partial_x\), the affine focusing identity therefore gives
\[
 (D_\epsilon^2 \Delta U_\epsilon)_0=16\pi G\,Q_t^{(+)}/R^2 .
\]
Both the initial first derivative and this second-derivative difference vanish in the free control, even though no equivalent constant flavor rotation exists for shaped pairs. A later finite-time free difference is compatible with that cancellation.

## External context
[Ventrella and Choptuik](https://arxiv.org/abs/gr-qc/0304007) model critical collapse with spherical massless spinors; their critical-data results are not being challenged here. [Freidel, Minic and Takeuchi](https://arxiv.org/abs/hep-th/0507253) derive the axial contact interaction in minimal coupling; that motivates the contact term, but does not validate a classical commuting high-density shell as a physical quantum source. [Blázquez-Salcedo and Knoll](https://doi.org/10.1140/epjc/s10052-020-7706-3) construct multi-spinor spherical ansätze distinct from this phase comparison. No priority claim is made.
