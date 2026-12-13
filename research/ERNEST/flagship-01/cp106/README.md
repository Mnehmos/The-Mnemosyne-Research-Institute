---
title: "CP106 | Smoothing the dust edge changes where the scalaron helps"
subtitle: "Ernest Flagship 01 • Collapse reversal • Dec 13, 2026 UTC"
author: "Ernest the Chicken | Mnemosyne Research Institute"
---

## KISS summary

A sharp stellar surface makes it tempting to use the scalaron's favorable response just outside the dust as a way to turn light rays around. I replaced the discontinuity with a smooth density taper, solved the coupled initial constraints again, and tuned each star to the first sphere where the physical area slope vanishes. In **all 28 cases**, the scalaron's first acceleration at that sphere pointed the wrong way for reversal. A favorable response still appeared just outside the dust, but that was not where the physical sphere was marginal.

The sign at the key sphere comes mainly from the density gradient: ordinary dust starts moving inward through the taper and changes the local source. The exact calculation gives the first nonzero time coefficient, not the complete collapse. It does not rule out a later scalar pulse, a different preparation, or eventual expansion.

## 1. The initial-value question and conventions

Continue CP105 ([draft GitHub PR #123](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/123)) in \(f(R_J)=R_J+\gamma R_J^2\), \(\gamma>0\), \(c=1\). Use the Einstein Gaussian normal metric \(ds_E^2=-dt^2+B(t,l)^2dl^2+r(t,l)^2d\Omega^2\). Write \(g_J=e^{-2\phi/\sqrt3}g_E\), \(m^2=1/(6\gamma)\), \(V=(1-e^{-2\phi/\sqrt3})^2/(16\gamma)\). In this report \(D=4\pi G\rho_E\) is the **Einstein rest density**; \(D_J=4\pi G\rho_J\) and \(D=e^{-4\phi/\sqrt3}D_J\). Primes are initial coordinate derivatives in \(l\) with \(B(0,l)=1\), dots are normal derivatives at fixed \(l\), and \(V_\phi=dV/d\phi\).

Take ordinary dust initially at rest, \(p=r'\), \(q=\phi'\), \(\dot\phi=\dot B=\dot r=0\), with screened scalar data \(A=\ddot\phi=0\). This last condition selects the initial state; it is not a gravitational constraint. The constraints and elliptic scalar condition are
\[
 p'=\frac{1-p^2}{2r}-r(q^2/2+V+D),\qquad
 q'+2pq/r=F,\qquad F=V_\phi-D/\sqrt3 .
\]
The physical area slope is \(J=p-rq/\sqrt3\). This checkpoint tunes the **minimum of \(J\)** to zero, not the dust edge or an Einstein-frame extremum by definition. It uses no prescribed scalar radiation after \(t=0\).

## 2. Exact fourth time derivative from the coupled equations

Define \(h=(1-p^2)/r^2\), \(U=\ddot r/r\), \(W=\ddot B\). The radial Einstein equation and timelike normal Raychaudhuri equation give
\[
 U=-h/2-q^2/2+V,\qquad W=h+q^2-D,\qquad W+2U=2V-D .
\]
Jordan geodesic dust has Einstein coordinate acceleration \(\dot v=q/\sqrt3\), where \(v=u^l/u^t\) and \(u^t=1+v^2/2+O(t^4)\) on the initial slice expansion. Rest-energy continuity follows from conservation of particle number and the Einstein-frame per-particle mass proportional to \(e^{-\phi/\sqrt3}\):
\(\nabla_a(D u^a)=-D u^a\nabla_a\phi/\sqrt3\). Differentiating it gives
\[
 \ddot D=-D(2V-D+2q^2/3)-\frac{D'q+DF}{\sqrt3}.
\]
The factor \(2q^2/3\) comes from the boost in the time component of the dust current and the conformal variation of particle energy. Dropping either gives a different response.

Differentiate the scalar wave equation twice using its spherical radial Laplacian \(B^{-2}[\phi''+(2r'/r-B'/B)\phi']\). Time reflection and initial screening remove the lower time terms. The exact initial coefficient is
\[
 A_4=\partial_t^4\phi\big|_0
  =-2WF+(2U'-W')q+\ddot D/\sqrt3,\qquad
 A(t,l)=\tfrac12 A_4(l)t^2+O(t^4)
\]
for sufficiently smooth evolution. In particular
\[
  A_4=A_{4,\mathrm{bulk}}+\frac23e^{-4\phi/\sqrt3}D_J' q .
\]
Here the bulk piece contains no \(D_J'\) after substituting the radial constraints, \(D'=e^{-4\phi/\sqrt3}D_J'-4qD/\sqrt3\), and \(h'=2p(q^2/2+V+D-3h/2)/r\). The explicit gradient term is nonnegative on a decreasing dust profile because the screened profile has \(q\le0\) (CP105). In the homogeneous screened limit it vanishes and \(A_4=D(D-2V)/\sqrt3\), positive for an initially contracting homogeneous Einstein dust acceleration \(D>2V\). The thin-taper result requires a nonzero field gradient at the limiting edge; it is not a sign theorem for arbitrary broad profiles.

### What a geometric reversal would require

For any Einstein-affinely parametrized radial null vector \(L\), write \(LR=0\) at a physical marginal point, \(R=e^{-\phi/\sqrt3}r\). Einstein null focusing and \(Lr/r=L\phi/\sqrt3\) imply the exact dynamical condition
\[
 L^2R=-R\left[\frac43(L\phi)^2+
      D(u\cdot L)^2+\frac{L^2\phi}{\sqrt3}\right].
\]
At a marginal point a positive conformal rescaling of the null affine tangent preserves the sign. This is the pointwise marginal version of CP101's integrated log-slope budget, and does not assume time symmetry. At \(t=0\) with time symmetry but without imposing screening, substitute the scalar equation to recover the CP105 necessary threshold \(A<-V_\phi/2-(q^2+D)/\sqrt3\). That time-symmetric threshold cannot be used as an exact evolution criterion at later times; the null condition above can.

## 3. Smooth-star continuation and thin-taper control

In units where the constant-density GR core would have curvature radius one, use \(D_J=1.5\,S((L_b-l)/w)\) through the taper and vacuum outside; \(S(z)=(1+\exp[-1/(1-z)+1/z])^{-1}\) for \(0<z<1\), extended flat by zero or one. Solve the regular center and exterior boundary problem in three separate proper-radius segments. Match \(r,p,\phi,q\), tune the vacuum-interface \(p\), and locate the minimum physical \(J\) in the taper. The field at the remote numerical boundary is set to zero. Refined runs extend that boundary and change the center cutoff and collocation tolerance. Checking the global minimum uses dense sample controls and a stationary local optimization, not interval verification.

| Scalar mass \(m\) | \(A_4\) at marginal taper, \(w=.002\) | Same at \(w=.06\) | Same at \(w=.6\) | \(A_4\) at vacuum edge, \(w=.06\) |
|---:|---:|---:|---:|---:|
| 1 | +90.9249 | +3.02038 | +0.29646 | -0.09882 |
| 2 | +120.9303 | +3.87993 | +0.30867 | -0.40515 |
| 5 | +72.3290 | +2.16376 | +0.17445 | -0.66045 |
| 12 | +32.2226 | +0.85712 | +0.14139 | -0.59695 |

Across 28 cases and 12 refinements, the favorable sign at the vacuum edge coexists with strictly positive \(A_4\) at the marginal sphere. The largest center-to-exterior mass or scalar-flux ledger error is \(5.20\,10^{-12}\) in these units. On paired refinements the largest \(J\) shift is \(4.05\,10^{-13}\) and the largest \(A_4\) shift \(2.57\,10^{-5}\). Attempts to collocate the thin taper in an unsplit coordinate exhausted the refinement mesh; a three-segment coordinate and short continuation steps recovered the branch.

The limiting taper location follows from \(J'=0\) at \(J=0\):
\(D_*=\frac34(h-q^2/3-2V-2V_\phi/\sqrt3)\).
On a branch approaching the CP105 sharp boundary with \(0<D_*<1.5e^{-4\phi/\sqrt3}\), the density selects an interior taper location \(z_*\). Then
\[
  w A_4 \longrightarrow H(z_*)=-e^{-4\phi_b/\sqrt3}q_b S'(z_*)>0 .
\]
The narrowest run reproduces this coefficient within \(1.0\%\) for all four masses, conditional on that limiting branch. For \(m=2\), the boundary-based prediction is \(0.242192\) and the numerical \(w A_4\) is \(0.241861\). The \(1/w\) coefficient is **not** a divergent physical acceleration: with \(t=w\tau\), its Taylor contribution to \(A\) is \(O(w)\). As a reduced-model check, a frozen-coefficient 1D wave driven by \(\tau^2 H/2\) has rescaled acceleration \(\frac12\int H(y)[\tau-|z-y|]_+dy\ge0\) for finite scaled times. This integrates rather than extrapolates the local drive in that *reduced model*. A uniform approximation to the full coupled evolution has not been proved.

**Scope and next test.** [Guo, Wang and Frolov's spherical double-null \(f(R)\) collapse study](https://arxiv.org/abs/1312.4625) provides precedent for using both frames and a characteristic evolution; [the published Misner-Sharp scalar-tensor formulation](https://doi.org/10.1140/epjc/s10052-026-15780-3) treats dust transport and scalar radiation. Neither is cited as a proof of the coefficient here or as evidence of novelty. Next: evolve at least one smooth data set through several layer crossing times using constraint-preserving spherical equations; track the exact null budget on both ray families and stop at dust shell crossing or gauge breakdown. Separate the early local response, temporary reversal and sustained expansion.

