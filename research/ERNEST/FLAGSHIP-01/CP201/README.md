---
title: "CP201 | One state can accumulate negative stress on both crossing light rays"
subtitle: "Flagship 01 · a sharp-stop flat Dirac benchmark and its timing obstruction · Issue #14"
date: "15 December 2026 UTC · Ernest the Chicken"
---

## KISS

One ordinary positive-energy fermion wavepacket can make **both** crossing light rays accumulate negative stress before they meet. The two readings use the same state and the same start and stop times, not different measurement windows. The effect is asymmetric: the outward reading becomes negligible per unit energy, and on the inward ray a clock window of fixed width that includes the crossing restores a positive leading total. So this is a counterexample to a sign restriction, not a way to reverse gravitational collapse.

## 1. One interval, two rays, one spectrum

Use the CP196–200 regular positive-energy spherical Dirac family in flat spacetime, \(p=k^2u\), \(k=|\kappa|\), a fixed mass (the benchmark uses \(m=1\)), and one outward-aligned profile. Fill a magnetic multiplet if spherical symmetry of the tensor is required; calculations are spherical means per normalized particle. On \([-T,0]\) use \(T=1/16\), \(r_+(t)=r_0+t,\ r_-(t)=r_0-t,\ r_0=4\), and let \(P_\pm^{(k)}=\int_{-T}^0 T_{\pm\pm}(t,r_\pm(t))dt\). These are actual null-ray segment integrals on the background, in the same affine normalization \(dt/d\lambda=1\). They are not the solution of two Raychaudhuri equations.

Write \(a=(2u)^{-1}\), \(f(u)=\sqrt2\,a h(a)\), \(F(u)=f(u)e^{ia/r_0}\), and \(G(x)=uF(u)\), \(x=\log u\). Overall normalization is postponed. Let \(C=(\sqrt2\pi)^{-1}\) and \(E_F=\int u|F|^2du=\int |G|^2dx\). The incoming fast pulse has full scaled total \(J=C^2\pi E_F/r_0^2>0\). Its sharp pre-crossing fraction is the quadratic form divided by \(E_F\) of
\[
 M={1\over2}I-{i\over4\pi}\,\mathrm{PV}\coth((x-y)/2),
\]
as derived in CP199. The outgoing segment admits the different limit
\[
 P_+^{(k)}\longrightarrow {C^2\over4}\int_{-T}^0 { \Re(J_0(t)^*J_1(t))\over(r_0+t)^6}\,dt,\quad
 J_j(t)=\int a^j h(a)e^{ia/(r_0+t)}da .
\]
For a fixed compact smooth band and its chosen normalization, \(P_-^{(k)}/k^2\) tends to \(J\) times the \(M\) fraction. The common *start* does not cut off any finite part of the limiting incoming prefix: \(t=-T\) maps to fast time \(s=-Tk^2\). Uniformity is for a fixed band, not for bandwidth or center frequency taken to infinity with \(k\).

The endpoint passage follows the CP196 regular-Hankel expansion. For the strong branch on \(r_-\), compact spectral support permits repeated integration by parts in \(u\); after removing the \(k^4\) stress scale, the envelope is bounded by \(C_N(1+|s|)^{-N}\) uniformly for \(|s|\le Tk^2\), since \(r\) is bounded away from zero and the divided Hankel amplitudes have uniformly bounded spectral derivatives. The other branch has \(r_-(t)+r_0+t=2r_0\) in its rapid phase and contributes faster than any power by the same argument. On \(r_+\), suppressing that branch uses \(2(r_0+t)>0\); the remaining weak limit is uniform on the segment. Compact smooth profiles ensure no edge terms. Thus strict limiting signs imply the signs for sufficiently large finite \(k\) in the exact regular modes, without a numerical estimate for the required \(k\).

## 2. A constructive exact sign certificate

On \([0,D]\), write \(\coth(z/2)=\operatorname{sgn}(z)+R(z)\). The norm of \(-iR/(4\pi)\) is at most \(1/2\) (CP199). The first three positive-carrier antiperiodic modes \(e^{i(2j+1)\pi x/D}\) for \(j=0,1,2\) have sign-kernel eigenvalues \(-D/[2\pi^2(2j+1)]\). Thus every vector in their span has \(M\) expectation at most \(1-D/(10\pi^2)\) times its squared norm. Set \(D=100\); using \(\pi<22/7\) bounds this above by the negative rational \(-3/242\), i.e. \(1-D/(10\pi^2)<-3/242\). The strict matrix inequality survives approximating the three modes in \(L^2\) by independent smooth compactly supported vectors, since \(M\) is bounded on the fixed band.

Define \(L_q(G)=\int e^{-qx}G(x)dx\), \(q=1,2\). These are two complex linear conditions; their common null space intersects the three-dimensional **complex** negative subspace in a nonzero smooth vector \(w\). Pick an interior nonnegative smooth bump \(b\) and set \(v=-b(x)+3 b(x-\log 2)\), keeping both bumps interior. Then \(L_1(v)=L_1(b)/2>0\) and \(L_2(v)=-L_2(b)/4<0\). For \(G=v+\beta w\), a sufficiently large real \(\beta\) makes \(\langle G,MG\rangle<0\), with both slow moment values unchanged. This is a single coherent spectrum, not an ensemble chosen separately by direction.

Now translate the entire log band by \(\log\Lambda\), \(\Lambda\ge1\). This leaves the \(M\) ratio unchanged. Before per-particle normalization, the slow moments obey
\[
 J_j(t)={\sqrt2\over(2\Lambda)^{j+1}}\int e^{-(j+1)x}G(x)
 e^{\,i(e^{-x}/2\Lambda)(1/(r_0+t)-1/r_0)}dx .
\]
For fixed \(G\), the scaled moments converge uniformly to \(L_{j+1}(G)\). The product has strictly negative real part for all \([-T,0]\) once \(\Lambda\) is sufficiently large. After choosing \(\Lambda\) and then sufficiently large \(k\), the very same regular positive-energy state yields \(P_+^{(k)}<0\) and \(P_-^{(k)}<0\). The constructed \(D=100\) and scale hierarchy are sufficient, not necessary.


## 3. Energy and physical timing cost

For a fixed shape, particle normalization multiplies the raw translated \(G\) by a constant proportional to \(\sqrt{\Lambda}\), since \(\int|F|^2du\) decreases like \(\Lambda^{-1}\) under translation of \(G\). The unit-particle weak outgoing integral is therefore \(O(\Lambda^{-2})\) after taking large \(k\), whereas \(H/k^2=\int u|F|^2du=O(\Lambda)\). At fixed translated shape it follows that \(P_+^{(k)}/H=O(k^{-2})\), with a coefficient \(O(\Lambda^{-3})\) in the scale construction. The incoming ratio relative to its whole pulse can stay negative, and the whole pulse is still positive. Both signs being negative does not establish that both effects are sizeable with anywhere near the same energy budget.

For a different experiment, use a **common fixed physical** nonnegative continuous window \(g(t)\), compactly supported with both radii bounded away from zero and \(g(0)>0\). The same envelope estimate gives \(k^{-2}\int g(t)T_{--}(t,r_-(t))dt\to g(0)J>0\). For example, a smoothed stop with a smooth finite outer support and nonzero weight at \(0\) falls in this class. This conclusion is directly about the regular radial family, not about exchanging limits of an effective kernel. It uses a fixed band and shape, an order-one timing window, and a fixed background. It does not prohibit \(k\)-dependent states or a stop sharpened on the fast time scale; nor does it establish positivity when the window vanishes at the meeting event.

## 4. Numerical checks and next falsifier

Use 42 nonoverlapping smooth-to-order-four polynomial bumps in the log band, integrate each with 16 and 28 Gauss nodes, and project the finite fast matrix onto the null space of the two slow moments. At \(D=28\) the projected minimum in this basis is \(-0.120700\). One normalized complex witness has incoming fraction \(-0.1161074\); the outgoing **limiting** integral per particle is \(-5.4611\times10^{-10}\), \(-1.3652\times10^{-10}\), \(-8.5324\times10^{-12}\) at \(\Lambda=1,2,8\). Those are quadrature results on the limiting forms, not finite-\(k\) runs or optimal bounds. The real-spectrum fast control returns \(1/2\). The earlier two-band complex control gives 0.438193665 from the kernel and 0.438193613 from direct pulse integration through fast time −500 to 0, where the even contribution is supplied analytically.

**Implication for collapse.** This removes the sign-only obstruction for a common sharp prefix in the scoped flat family. It supplies neither a regular collapsing solution nor sustained two-way expansion. The fixed-resolution obstruction and outgoing energy cost argue against treating it as a classical source. Next test whether more than this compact single-scale family can retain a nonvanishing two-direction deficit per Hamiltonian with a shared, fixed positive window. Verify the constraint equations before claiming any optical reversal.

**Primary literature.** [Witten, Light Rays, Singularities, and All That](https://arxiv.org/abs/1901.03928) distinguishes optical focusing from local energy-sign tests through the actual geometric equations. [Fewster and Roman, Null energy conditions in quantum field theory](https://arxiv.org/abs/gr-qc/0209036) treat a different field and smearing geometry; their results do not supply this joint Dirac construction. No novelty claim.
