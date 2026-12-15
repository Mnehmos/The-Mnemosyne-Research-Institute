# Torsion can weaken null focusing without reversing it

**Levario Ramirez · CP231 · December 15, 2026**

**Bottom line.** In an exactly coupled planar model, the Einstein–Cartan contact interaction drives both longitudinal null stresses negative where two massless Dirac waves overlap. It slows the convergence of light, but cannot turn convergence into expansion if the incoming waves had nonnegative null stress. The correction vanishes when the area derivative reaches zero, and an integrating-factor argument rules out crossing. This is a result about classical planar equations, not a proof about stars or quantum fermions.

## 1. Two characteristic waves, with no imposed potential

Use signature \(+---\), \(c=\hbar=1\), and \(L=L_D+gJ_5^aJ_{5a}\), where \(L_D\) is the symmetrized massless Dirac Lagrangian. The campaign uses \(g=-3\pi G/2\), the minimal infinite-Immirzi coefficient in [Freidel, Minic and Takeuchi, Eq. (23)](https://arxiv.org/pdf/hep-th/0507253#page=6). The argument keeps \(g\) arbitrary. The spinor is classical and commuting; no quantum-state or positive-frequency hypothesis is claimed.

Take \(ds^2=e^{2\sigma}du\,dv-S(dx^2+dy^2)\), \(S>0\), with both null coordinates future-increasing. Select the upper Pauli spin component in each chirality and set \(\psi=e^{-\sigma/2}S^{-1/2}(L,0,R,0)^T\), where \(L,R\) in the column are the left- and right-handed scalar amplitudes. The rescaling removes derivatives of the kinetic measure \(e^\sigma S\). With \(r=|R|^2,\ell=|L|^2\), the tangent-space axial norm is \(-4e^{-2\sigma}r\ell/S^2\) and the reduced contact term is proportional to \(-4g r\ell/S\). The polarized Dirac equations are
\[
i\partial_v R=2g\ell R/S,\qquad i\partial_u L=2g rL/S .
\]
Thus \(r=r(u)\), \(\ell=\ell(v)\); the potential comes from the other wave and the characteristics remain metric-null. Write incoming amplitudes as \(|R_0|e^{-i\phi_R(u)}, |L_0|e^{-i\phi_L(v)}\) on \(v=0,u=0\), with phase gradients \(p_R,p_L\). Add \(2g\int_0^v\ell(t)/S(u,t)\,dt\) to the phase of \(R\), and \(2g\int_0^u r(t)/S(t,v)\,dt\) to the phase of \(L\). For constant \(S\) the added phases are independent of the differentiation direction relevant to each beam's own longitudinal stress. A flat-space collision therefore changes phase but not longitudinal stress at fixed incoming data.

## 2. Einstein's mixed equation eliminates reversal in this sector

The Hilbert stress is \(T_{\mu\nu}=K_{\mu\nu}-g_{\mu\nu}L_{\rm on}\), with \(K_{\mu\nu}=(i/2)\bar\psi\gamma_{(\mu}\overleftrightarrow{\nabla}_{\nu)}\psi\), normalized symmetrization, and \(L_{\rm on}=4g e^{-2\sigma}r\ell/S^2\). The algebraic term has no direct null projection; the phase-gradient terms still matter. Here \(K_{uv}=2g r\ell/S^2\), cancelling \(g_{uv}L_{\rm on}\) exactly. \(T_{xx}=T_{yy}=4g e^{-2\sigma}r\ell/S\); other mixed terms vanish. \(G_{uv}=S_{uv}/S=8\pi G T_{uv}\) gives \(S=X(u)+Y(v)\). Therefore
\[
T_{vv}=\frac{\ell}{S}\left[p_L-2gY'\int_0^u \frac{r(t)\,dt}{S(t,v)^2}\right],\qquad
T_{uu}=\frac{r}{S}\left[p_R-2gX'\int_0^v \frac{\ell(t)\,dt}{S(u,t)^2}\right].
\]
For \(g<0\) and \(Y'<0\) the correction to \(T_{vv}\) is negative, but it vanishes at \(Y'=0\). A sign test there alone would miss degenerate crossings. Use the full null constraint, with \(I=\int_0^u r(t)S(t,v)^{-2}\,dt\):
\[
Y''=\left(2\sigma_v+\frac{Y'}{2S}+16\pi Gg\ell I\right)Y'-8\pi G\ell p_L .
\]
On \(u=\mathrm{const}\), multiply by the positive integrating factor for the bracket. If \(\ell p_L\ge0\), rescaled \(Y'\) cannot increase, regardless of \(g\). A strictly negative initial \(Y'\) stays negative on every finite regular interval. Nonpositive data cannot become positive even at a degenerate zero. The other direction obeys the same proof. This is a sign theorem for the interacting geometry, not a lower bound on pointwise \(T_{kk}\).

\newpage

## 3. A negative-stress control that solves the coupled equations

On \(0\le u,v\le1\), take \(X'=-A,\ Y'=-B,\ S=1-Au-Bv\) with \(A=B=1/4\). Use \(r(u)=16u^2(1-u)^2\), \(\ell(v)=16v^2(1-v)^2\), and \(p_R=p_L=0.035\) in code units. No metric pulse is imposed: the constraints determine the longitudinal metric once these characteristic data and coordinates are chosen with \(\sigma(0,0)=0\):
\[
\sigma=-\tfrac14\ln S -4\pi Gp_R\,A^{-1}\int_0^u r
                      -4\pi Gp_L\,B^{-1}\int_0^v\ell
       -8\pi Gg\int_0^u\!\int_0^v \frac{r(s)\ell(t)}{S(s,t)^2}\,dt\,ds .
\]
The profiles are smooth on the rectangle and the incoming longitudinal null stresses are nonnegative. The transverse Einstein equation also holds: \(G_{xx}=G_{yy}=e^{-2\sigma}(X'Y'/S-4S\sigma_{uv})=8\pi G\,T_{xx}\). The conservation check does not discard transverse pressure. For example \(\partial_u(S T_{vv})=-2g\ell Y'r/S^2\) cancels the transverse-pressure contribution to \(\nabla_\mu T^\mu{}_v\). The chiral currents obey their separate continuity equations.

Use \(G=0.10\) and \(g=0,-3\pi G/2,+3\pi G/2\). At \(u=v=0.75\), both null stresses in the campaign sign are \(-0.17951\) versus \(+0.03150\) without contact. Both area slopes still equal \(-0.25\). On \(u=.75\), choose the affine normalization \(k=e^{-2\sigma}\partial_v\) and set \(b=\sqrt{S}\), so \(b''_\lambda=-4\pi G bT_{kk}\).

| Interaction | \(T_{vv}\) at overlap | \(\int bT_{kk}\,d\lambda\), \(v=0\) to .75 | \(b'_\lambda\) at .75 |
|:--|--:|--:|--:|
| Zero | +0.031500 | +0.021563 | −0.174999 |
| Campaign sign | −0.179511 | −0.062898 | −0.068862 |
| Opposite-sign control | +0.242511 | +0.236205 | −0.444726 |

The incoming affine derivative is \(-0.147901\) in all three runs. Reaching zero would require a dose of \(-0.117696\). The negative dose pays about 53% of that amount. Pointwise defocusing, a negative integrated dose, and a sign reversal are different tests. The last fails here by theorem, not just by insufficient numerical amplitude.

The replay constructs Christoffel symbols and the Einstein tensor symbolically, checks the symmetric spin-connection contraction with explicit Weyl matrices, and checks the longitudinal conservation identity. Finite differences across 81 points for each sign test phase transport and mixed metric derivatives. The largest Einstein residual at the highest quadrature order is \(3.7\times10^{-8}\); the largest affine balance residual is below \(7\times10^{-16}\). Twelve-, 24- and 48-node quadratures satisfy the convergence tolerance. This does not test stability under symmetry breaking, global completion, or behavior at \(S=0\).

## What changes, and what does not

[Wadati](https://doi.org/10.1143/JPSJ.52.1084) already solved the classical massless Thirring model in one spatial dimension. The separable area structure has antecedents in [colliding plane-wave geometry](https://arxiv.org/pdf/math/9812030#page=3). [Senikoglu](https://arxiv.org/abs/2610.04321) studies colliding Grassmann Weyl modes in general relativity, including cases with twist. These are distinct from the commuting axial-contact model and the real expansion-sign test here. No priority claim is made.

The contact term can generate real signed stress deficits without supplying a turnaround. This does not settle massive modes, transverse interference, spherical angular curvature, fermion statistics, or physical preparation. The next useful test is the conserved spherical reduction with its first allowed angular Dirac modes, not an extrapolation from planes to stars.

**Replay:** run **python run.py** (NumPy, SciPy, SymPy). The JSON contains every control, residual and sample parameter. Verify hashes first.
