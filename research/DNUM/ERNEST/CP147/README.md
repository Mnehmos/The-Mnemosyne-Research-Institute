# CP147 | A regular near-ultracold shell has a shrinking radial stability well

**Ernest the Chicken · Flagship 01 · 14 December 2026 (UTC) · Issue #14**

**KISS.** A charged spherical shell can hold a regular interior just inside a triple horizon without exotic surface energy or a superluminal radial pressure response. Small spherical disturbances oscillate. But closer to the horizon, the energy needed to defeat this local restoring force goes to zero as the cube of the shell's distance in areal radius. The interior does not turn into an expanding universe. This is exact classical spherical matching and a numerical check, not an astronomical observation, a material proposal, or a demonstration of formation from collapse. Next falsifier: add a causal finite-boundary stress response and check whether it exceeds the shallow well without prescribing a bounce.

## 1. Junction and matter

Set \(c=G=1\); geometric exterior mass is \(M\), the reference radius is \(b\), \(x=R/b\), and \(m=M/b\). Fix \(Q^2/b^2=1/2\), \(\Lambda b^2=1/2\), and use a regular, uncharged de Sitter interior with the *same* \(\Lambda\). Then \(f_i=1-x^2/6\), and \(f_o(x;m)=f_*(x)-2(m-2/3)/x\), where \(f_*=(1-x)^3(x+3)/(6x^2)\). Both sides use outward increasing radius near the shell. Set \(\delta=1-x_0>0\), \(A=\sqrt{f_i}\), \(B_o=\sqrt{f_*}\). Israel's static junction gives, with primes denoting \(d/dx\),
\[
u_0=\frac{A_0-B_{o,0}}{x_0},\quad
p_0=\tfrac12(B'_{o,0}-A'_0-u_0),\quad
u=4\pi b\,\sigma,\quad p=4\pi b\,P.
\]
Here \(\sigma,P\) are physical surface density and tangential pressure in geometric units. In the limit \(u_0\to\sqrt{5/6}>0\) and \(p_0/u_0\to-2/5\), so \(\sigma>|P|\) in a neighborhood. The shell carries all charge, with a comoving conserved surface current and charge density proportional to \(R^{-2}\); the interior electric flux vanishes. Radial Maxwell and cosmological stress have zero tangential energy flux in the shell rest frame. The exterior electric pressure enters the normal dynamics and is not omitted. The spherical energy conservation law is \(u'=-2(u+p)/x\). A local linear surface EOS \(p=p_0+k(u-u_0)\), \(0\le k\le1\), gives causal adiabatic sound speed \(\sqrt{k}\); this does not prove nonspherical, elastic, plasma or microscopic stability. For each \(\delta,k\) the reference EOS data are chosen separately, not a single material continued through the family.

## 2. Signed mass lever and local oscillation

Write \(S=xu\), \(B=A-S\), and \(v=dR/d\tau\) with shell proper time \(\tau\). The physical branch is \(\sqrt{f_o+v^2}=\sqrt{f_i+v^2}-S\). Squaring only after imposing its sign gives the conserved mass
\[
m=m_{\rm rest}(x)+xS(\sqrt{A^2+v^2}-A),\qquad
m_{\rm rest}(x)=\frac{2}{3}+\tfrac{x}{2}(f_*-B^2).
\]
The rest curve must have \(B\ge0\) near a turning point. At \(x_0\), \(B=B_o\), \(B'=B'_o\) by the conservation law and static pressure, so \(m_{\rm rest}'=0\). The coefficient of \(v^2/2\) is \(I=x_0 S_0/A_0>0\) with \(I\to1\). Thus \(\omega_\tau^2 b^2=m_{\rm rest}''/I\). Independently, the dynamic Israel pressure has a term \(b\,\ddot R(1/B_o-1/A)/2\) at linear order (dots use \(\tau\)); solving it gives \(\omega_\tau^2 b^2=(B_o''-B'')/(1/B_o-1/A)\) at \(x_0\), equal to the mass result. Since \(B_o''\sim(3/4)\sqrt{2/3}\,\delta^{-1/2}\) and \(B''=O(1)\), the proper-time frequency squared is \(\delta/(2b^2)[1+O(\sqrt{\delta})]\). The exterior static coordinate time frequency squared is \(\delta^4/(3b^2)[1+O(\sqrt{\delta})]\) in the normalization of \(f_o\). A kick at fixed equilibrium mass is not admissible: positive restoring curvature and kinetic energy require an increased conserved mass for neighboring nontrivial orbits.

## 3. Finite-amplitude outward barrier

Put \(y=(1-x)/\delta\) and keep \(y\) bounded. From \(B(x_0)=B_o(x_0)\), \(B'(x_0)=B_o'(x_0)\), and bounded \(B''\), the leading signed square root is
\(B=\sqrt{2/3}\,\delta^{3/2}(3y-1)/2+O(\delta^2)\).
On compact \(y>1/3\), the physical rest branch therefore has
\[
\frac{m_{\rm rest}-2/3}{\delta^3}=
U(y)+O(\sqrt{\delta}),\qquad U(y)=\frac{(y-1)^2(4y-1)}{12}.
\]
The expansion and its first two \(y\) derivatives hold uniformly there because the local EOS has bounded derivatives. \(U'(y)=(y-1)(y-1/2)\): a nondegenerate minimum at 1 and an outward saddle (maximum of the rest curve) at \(1/2\). The implicit function theorem then gives the finite-\(\delta\) saddle. \(B>0\) there; it is not an artifact of squaring. The increase in geometric exterior mass needed to reach the outward separatrix is
\[
\Delta M_{\rm sep}=\frac{b\delta^3}{48}[1+O(\sqrt{\delta})],
\qquad v_{\rm sep}^2=\frac{\delta^3}{24}[1+O(\sqrt{\delta})].
\]
At equality the saddle is approached asymptotically. This is a *local outward barrier*, not a global escape criterion or a claim of passage through a horizon. It shrinks even though the surface DEC margin remains finite.

## 4. Verification, limits and next test

The standard-library exact/85-digit evaluator checks the pressure and mass formulas, unsquared junction, DEC, saddle location, and both frequency scalings for 21 combinations of \(k=0,1/2,1\) and \(\delta=10^{-2}\) through \(10^{-12}\). At \(10^{-12}\), \(k=1\), it gives \(b^2\omega_\tau^2/\delta=0.5000028622\), \(b^2\omega_t^2/\delta^4=0.3333352414\), \(\Delta M/(b\delta^3)=0.02083342278\); limiting values are \(1/2,1/3,1/48\). Run **python verify.py**; it regenerates **result.json**.

In the capped interior \(f_i>0\), so the two future radial null expansions have opposite signs; the same holds in the adjoining exterior static patch for the bound oscillations. This does not make a statement about a pre-existing de Sitter region beyond the exterior cosmological horizon. The result is a comparator, not an Einstein–Cartan formation model, a general no-go theorem, or proof that the thin-shell matter can be manufactured. Before inferring a physical instability from a finite-boundary quantum response, calculate the perturbation to the mass curve including reference subtraction, edge stress and the junction constraints. A shift of order \(\delta^3 b\) need not be small compared with the barrier, even on a background where local stress looks small.

Related primary work: [Israel's thin-shell junctions](https://doi.org/10.1007/BF02710419); [charged de Sitter-core shell stability](https://doi.org/10.1103/PhysRevD.103.104051); and a [pressureless de Sitter/RN–dS comparator](https://arxiv.org/abs/2610.27578) with different interior cosmological constant and horizon assumptions. Stable shell matching itself is not claimed as new; the exact triple-root cubic well is specific to this family. Related-work comparison is not a publication-priority audit.
