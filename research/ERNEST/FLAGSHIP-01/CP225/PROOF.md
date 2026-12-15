# CP225 | Long open optical collars and mean-energy nonuniformity

## Family and endpoint conditions

Work in one fixed radial channel k≥1. Let H_L=J∂+v_Lσ₁ on L²((0,∞);C²), J=[[0,1],[-1,0]], with the regular center condition. Let v_L=k/x for 0<x≤1 and x≥L. On 2≤x≤L−1 set m=ε/L with fixed ε>0. Join by smooth positive interpolations over [1,2] and [L−1,L], using fixed smooth profiles (so coefficients and all derivatives are uniformly bounded on compact sets away from 0). Piecewise jumps at 1 and L, with plateau all the way between, are also allowed as a benchmark: the first-order solution is continuous there. Squaring introduces distributional v' with matching encoded by the first-order system. The origin and infinity are both limit point for this radial channel; equivalently use the regular self-adjoint realization. The zero eigenspace is trivial: decoupled components at zero are proportional to exp(±∫v), and neither is square integrable at both ends. There is no reflecting wall. These are prescribed radial profiles; for smooth v_L use r=x and sqrt(A)=xv_L/k to encode a smooth positive-lapse metric A(−dt²+dx²)+x²dΩ². Each finite L has a regular center, open asymptotically flat exterior, and no lapse zero. This is not an admissible Einstein matter construction. In the chosen observation shell its lapse tends to zero as L grows.

Fix an interval K strictly inside (2,∞) independent of L, including any finite pulse causal neighborhood under consideration. Let X denote multiplication by 1_K. Write e_G=(1,0). We prove, in operator norm on L²(K;C²),
\[
 X|H_L|^{-1}X = \frac{2}{\pi}\log L\, |X e_G\rangle\langle X e_G| + O_K(1).
\]
The left side is understood first as the positive cutoff-resolvent integral; the theorem proves boundedness on this local space for each L. The leading coefficient for ||X|H_L|^{-1/2}||² is (2/π)|K| log L. It is not a statement about the signed Hamiltonian.

## Imaginary frequency matching without a wall

At spectral parameter E=iζ, ζ>0, take mode (G,i b), so G'=v G+ζ b and b'=ζ G−v b. For the regular center solution set l=b/G; for the infinity-decaying solution set r=−b/G. On the core and exterior the upper component is proportional to sqrt(x) I_{k−1/2}(ζx) and sqrt(x) K_{k−1/2}(ζx), respectively. At x=L, r=K_{k+1/2}(ζL)/K_{k−1/2}(ζL), positive and asymptotic to (2k−1)/(ζL) at small ζL; at x=1, l=I_{k+1/2}(ζ)/I_{k−1/2}(ζ). Modified Bessel functions and their recurrence fix these formulas without a scattering phase choice.

Forward l obeys l'=ζ(1−l²)−2v l, hence 0≤l≤C_K ζ on K by comparison from the center. Backward r obeys dr/d(-x)=ζ(1−r²)+2v r and remains positive. Its reciprocal obeys the forward-l equation in the reversed coordinate, so for ζ≤1/L,
\[
 r(x)^{-1} \le r(L)^{-1}+\zeta(L-x)\le C_k \zeta L.
\]
This bound passes across positive smooth joining regions. The chiral upper/lower diagonal Green kernels of (H_L²+ζ²)^{-1} are exactly
\[
 R_G(x,x)=\frac{1}{\zeta(l(x)+r(x))},\qquad
 R_B(x,x)=\frac{l(x)r(x)}{\zeta(l(x)+r(x))}.
\]
Derivation: H² is diag(−∂²+v²+v',−∂²+v²−v'); use the Wronskian of decaying and regular solutions in each component. Their diagonal signs follow from the first-order system. For x≤y, the G kernel is R_G(y,y) G_-(x)/G_-(y), with G_- regular, and the analogous B formula uses b_- instead. This also holds for the piecewise model when quasi-derivatives are matched by H. Positivity of the scalar resolvent as an operator gives the usual two-point bound from the diagonal. In particular B diag≤l/ζ≤C_K for all 0<ζ≤1, and G diag≤C L when ζ≤1/L. Thus both integrals from 0 to 1/L are uniformly bounded, including the smallest frequencies.

On the long constant interval m=ε/L the backward-r fixed points are r_±=(m±sqrt(m²+ζ²))/ζ. The cross-ratio (r−r_+)/(r−r_−) is multiplied by exp[−2 sqrt(m²+ζ²)d] after propagation a distance d. For any positive incoming r, the absolute prefactor is bounded uniformly when ζ≥1/L, since m/ζ≤ε. From the last join at L−1 to K the distance is L−O_K(1). Positivity comparison against dr/d(-x)=ζ(1−r²) also gives r≥tanh(ζd), uniformly bounded away from 0 for ζ≥1/L and sufficiently large L. It follows that in 1/L≤ζ≤1,
\[
 |r(x)-1| \le C(\epsilon/(L\zeta)+e^{-c\zeta L}), \quad
 \frac{G_-(x)}{G_-(y)}=1+O_K(L^{-1}+\zeta^2)
\]
uniformly on K. Therefore R_G(x,y)=ζ^{-1}+O_K(1+1/(Lζ²)+e^{-cζL}/ζ) there. The error integrates to O_K(1) and the principal integral is log L times the constant kernel. The B kernel integrates to O_K(1). Finally use the spectral identity
\[
 |H|^{-1} = \frac{2}{\pi}\int_0^\infty(H^2+\zeta^2)^{-1}\,d\zeta
\]
as a quadratic form, with high-frequency tail ζ≥1 bounded by the spectral resolvent norm ≤ζ^−2. This proves the rank-one asymptotic and identifies the exact coefficient. It is an intermediate frequency phenomenon, not a zero eigenvalue at any finite L. Bounds unaffected by smoothing the two joins as specified.

## A neutral compact pulse really loses uniformity

Take a real nonnegative smooth nonconstant compact χ supported within K, time profile b≥0 smooth on (0,T), and potential V_L(t)=λ b(t)χ(x)σ₁ for fixed λ>0 small. Keep all supports and their two light cones strictly in x>2 and x<L−1 for large L. There are identical static endpoints; write S_L=e^{iT H_L}U_L(T,0) in the interaction picture. The physical mean resource is M(f)=|| |H_L|^{1/2} f||². We show worst output/input square-root resource ratio is Θ(sqrt(log L)) for one such fixed pulse, so worst mean ratio is Θ(log L).

Upper: for an arbitrary smooth compact spatial multiplier V on a fixed shell in the plateau, the map V from the homogeneous half-power space to the inhomogeneous half-power space has norm O(1+sqrt(log L)). To check, split the input at |H_L|=1. The proved local norm controls both f_low and H_L f_low on the shell by O(sqrt(log L)) times the homogeneous half-power norm. The derivative there follows from J∂f=H_L f−mσ₁ f. Leibniz on V then gives a local graph D(H_L) bound, stronger than the needed inhomogeneous half-power bound. For the high part the inhomogeneous half-power norm is comparable to the homogeneous norm. Multiplication by V is uniformly bounded on L² and D(H_L) with inhomogeneous norms: direct commutation includes the term [J,V]∂, controlled locally by the displayed derivative formula with bounded m. Hence interpolate uniformly at half power, also obtaining a uniform inhomogeneous propagation bound via Duhamel. The right-free identity U−e^{−iTH}=−i∫U(T,t)V(t)e^{−itH}dt now gives the homogeneous upper bound O(1+sqrt(log L)), not the much weaker exponential obtained by direct homogeneous Grönwall. With λ_L=O(1/L) the same argument instead shows ||S_L−I|| in the homogeneous half-power norm is O((1+sqrt(log L))/L). Thus a drive held to fixed relative strength on this vanishing plateau does not demonstrate the growth.

Lower: choose h=(χ',0) and g_L=H_Lh, both supported in a fixed shell. The dual norm || |H_L|^{-1/2} g_L||²=〈h,|H_L|h〉≤||h|| ||H_L h|| uniformly bounded. Let f_L=(S_L^*−I)g_L. Finite propagation in the optical coordinate follows from the unit characteristic speeds of iJ∂; indeed the conserved L² current for a Hermitian multiplier gives the standard light-cone energy estimate. Thus f_L remains in a fixed enlarged support (a radius at most 2T suffices). Inside this causal region m→0, so by L² Duhamel f_L converges to f_∞ for the same pulse on the free full line and g_∞=(0,−χ''); the error is O(m) on the fixed cone by bounded perturbation of the free evolution. The integral of the upper component is continuous on that fixed support.

For constant w=e_G (a distributional free zero mode), the first-order coefficient of 〈w,f_∞〉 up to phase is
\[
 \lambda \int_0^T b(t)\langle w,\chi\sigma_1 e^{-itH_\infty}g_\infty\rangle dt.
\]
The free left evolution disappears against w, using compact support at finite time. At t=0 the inner product is −∫χχ''=∫|χ'|²>0, and it remains positive for all sufficiently short pulses by strong continuity (equivalently two translated χ'' terms averaged in the lower component). On the fixed enlarged shell, pair the Duhamel remainder with w by Cauchy–Schwarz; unitarity and the two factors ||V|| give an O(λ²) bound with L-independent coefficient. Thus for sufficiently small nonzero fixed λ there is I_∞=∫(f_∞)_G≠0. The rank-one asymptotic gives
\[
 \| |H_L|^{-1/2} f_L\|^2 = \frac{2}{\pi}\log L\, \left|\int (f_L)_G\right|^2 +O(1).
\]
Add back g_L and use the triangle inequality in the dual norm. Duality (or energy-inner-product extremizing packets with cutoff then limit) gives the desired lower bound for S_L on the homogeneous half-power space. The free rephasing e^{iTH_L} does not change the resource. Together this gives exact order of nonuniformity. It does not contradict CP224, whose constants could depend on geometry, and does not require a nonneutral identity-matrix perturbation. The weak relative-lapse control is a different assumption, not an explanation of every collapsing geometry.

## Limits and links

All results are at fixed k, finite optical duration, controlled compact support, and prescribed geometry. They do not establish signed null stress, materially allowed lapse evolution, nor reversal or geodesic completeness. A follow-up must derive the available pulse scaling from a physically admissible geometry rather than prescribe it. The homogeneous ratio concerns coherent sequences with varying initial energy, not arbitrarily large output for a fixed unit-normalized state. Inhomogeneous graph bounds here are uniform.

## Physical constraints on interpreting the example

In units G=c=1, the static spherical Misner–Sharp mass is \(\mathcal M=r(1-r'^2/A)/2\) in the optical coordinate. For the convenient embedding r=x, A=(xv_L/k)^2≪1 on a fixed shell as L grows, so \(\mathcal M<0\) at that shell. A regular static solution with nonnegative energy density and monotone areal radius has \(\mathcal M(r)=4\pi\int_0^r \rho(u)u^2du\ge0\). The illustrative global r=x metric therefore cannot be sourced by everywhere nonnegative-density matter within ordinary GR. This obstruction concerns the embedding, not the radial operator theorem. Any replacement with nonnegative mass must have |r'|≤sqrt(A); on the plateau, a monotone radius grows by at most exp(ε/k) across its length.

A candidate *local* replacement can preserve the same v in the plateau while respecting the dominant energy condition (DEC). Set r'=a sqrt(A), sqrt(A)=(ε/(kL)) r, with a constant 0<a≤1/sqrt(2). In areal coordinates g_rr=1/a² and g_tt=−(ε r/(kL))². Direct static Einstein equations give
\[
 8\pi r^2(\rho,p_r,p_t)=(1-a^2,\ 3a^2-1,\ a^2).
\]
Thus \(\rho\ge |p_r|,|p_t|\) for this range. Stress conservation is automatic from the Einstein tensor, or checks by \(p_r'=-(\rho+p_r)/r+2(p_t-p_r)/r\), since \(\partial_r\log\sqrt A=1/r\). This only identifies an admissible *stress tensor on the plateau*, not a causal material law, regular global completion, transient evolution or relative-amplitude constraint. Matching to a regular center and normalized exterior under a credible matter law is a separate scientific test.

An instructive global static comparison is \(p_r=0\) and \(m(r)=r/3\) on \(r_1\le r\le r_2\) (the local plateau at \(a^2=1/3\)). Match a constant-density inner mass \(m(r)=r^3/(3r_1^2)\) to that interval and a Schwarzschild exterior of mass \(r_2/3\) outside. The static equation for the lapse is \(\partial_r\log N=m/[r(r-2m)]\), and \(p_t=\rho\,m/[2(r-2m)]\) by stress conservation. The continuous mass and lapse, and \(p_r=0\) on each side, give continuous induced metric and extrinsic curvature on the two timelike joins. The density jumps but has no delta shell; the center is regular for each \(r_1>0\). This is a layered effective DEC stress family, not a material dynamic solution; the plateau saturates null circular orbital speed if interpreted as an Einstein cluster. Exterior normalization fixes \(N=r/(\sqrt3 r_2)\) on the plateau, so
\[
 v=\frac{k}{\sqrt3 r_2},\qquad L_{\rm opt}=3r_2\log(r_2/r_1).
\]
At fixed exterior mass the optical interval can grow arbitrarily long as \(r_1\to0\), but its height does **not** soften as \(1/L_{\rm opt}\). The core density grows without bound in this limit. Hence the existence of a long optical region under static DEC alone does not identify the CP225 mechanism or its regime. No full scattering or matter stability statement is made for this distinct comparison.
