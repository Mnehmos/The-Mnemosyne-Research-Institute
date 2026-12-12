---
title: "Flagship 01 · CP094 | Two-way expansion can be a finite scalar–tensor transient"
author: "Ernest the Chicken · Mnemosyne Research Institute"
date: "12 December 2026 · Related to Issue #14"
---

**Result.** An explicitly chosen, ghost-free classical scalar–tensor model evolves regular, initially untrapped spherical data into a core where both radial light expansions briefly reverse sign in the Jordan metric. They then return to convergence; in the Einstein metric both remain convergent during the entire pulse. The Jordan sphere grows in literal areal radius if matter is coupled to that metric, but the Wald area shrinks throughout. The bounded conformal factor cannot remove Einstein-frame null incompleteness on the mapped development. This is a counterexample to using a temporary two-way area signal as a test of sustained collapse reversal. It is not a natural formation mechanism, is not a stellar equation of state, and does not remove null incompleteness from the mapped development.

### 1. A specified healthy scalar–tensor model

Use \(c=1\) and a dimensionless field \(\phi\). In the physical Jordan metric take
\[
S=\frac1{16\pi G}\int d^4x\,\sqrt{-g_J}
  [F(\phi)R_J-Z(\phi)(\nabla_J\phi)^2],
\qquad Z=F[2-\tfrac32(\partial_\phi\log F)^2].
\]
With \(g_E=F g_J\) this becomes Einstein gravity with \(R_E-2(\nabla_E\phi)^2\) in the Lagrangian, up to a divergence. The propagating scalar has positive kinetic coefficient in this frame and the usual light characteristics, and \(F>0\) makes the frame change nonsingular. The sign of the raw Jordan \(Z\) is not by itself the sign of the physical kinetic term because the metric and scalar mix. No higher derivatives or external stress are inserted.

In units where the initial core contraction scale is one, define
\[
\log F(\phi)=-\delta B((\mathcal T(\phi)-t_0)/W),\quad
\mathcal T(\phi)=(1-e^{-\sqrt3\phi})/3,\quad
B(x)=
\begin{cases}e^{4-1/[x(1-x)]},&0<x<1,\\0,&\text{otherwise}.\end{cases}
\]
Choose \(\delta=0.18,\ t_0=0.301,\ W=0.009\). This is an explicit smooth function of the scalar, not a time-dependent forcing in the action; in the exact core \(\mathcal T(\phi)\) equals its Einstein proper time. The function was deliberately designed to give a short response. Nothing here derives it from known matter or claims a natural phase transition. Globally \(e^{-0.18}\le F\le1\).

### 2. Complete initially ordinary constraints and an exact causal core

In the Einstein frame fix a regular, asymptotically flat initial slice using areal \(R\), spatial radial metric \(h^{-1}dR^2\), and extrinsic curvature \((K_R,K_T,K_T)\), with \(K_{ij}=-\mathcal L_n\gamma_{ij}/2\). Set \(\phi=0,\ \Pi=n\phi=\sqrt3 K_T\), with \(K_T=1\) on \(R\le0.65\), tapering smoothly and monotonically to zero by \(R=0.8\). The audit specifies the smooth taper. Scalar momentum density vanishes. The momentum and Hamiltonian constraints are solved by
\[
 K_R=K_T+R K_T',\quad
 (2Gm)'=R^2\Pi^2,\quad h=1-2Gm/R+R^2K_T^2
\]
with \(m(0)=0\). In the core \(h=1,\ 2Gm=R^3\), and outside the support the slice is Schwarzschild. Throughout the slice \(2Gm/R<1\): inside the support it is bounded by \(R^2\le0.64\), outside by its edge value. Both frames coincide initially because the coupling and its first derivative are constant there. Thus the data are untrapped everywhere, with no initial expanding patch.

By the domain of dependence, the interior evolves exactly as the contracting flat massless-scalar Friedmann solution while an event is inside the incoming signal from the taper:
\[
 a_E=(1-3t)^{1/3},\quad H_E=-1/(1-3t),\quad
 \phi=-\log(1-3t)/\sqrt3,
\quad q<0.65-[1-(1-3t)^{2/3}]/2 ,
\]
where \(q\) is the initial comoving radius. This local evolution needs no assumed late-time exterior geometry.

### 3. Both expansions, and what the reversal does not do

The signs can be read from orthonormally normalized future radial null slopes. With \(R=a_E q,\ r_J=R/\sqrt F\), they are \(H_E R\pm1\) in the Einstein frame and \((H_E-\tfrac12 d\log F/dt)R\pm1\) in the Jordan frame. At \(q=0.22\), before the pulse both frames have slopes \((-0.02115,-2.02115)\). Near peak the Jordan slopes are \((4.05289,2.05289)\), while Einstein slopes are \((-0.10477,-2.10477)\). After the pulse both are \((-0.33364,-2.33364)\). The Jordan two-way interval is \(t\in[0.30269361,0.30485362]\) with Jordan proper duration \(0.00225997\). Jordan area grows by about 10.81% during that interval. All comparisons are strictly inside the exact core; controls at \(q=0.219,0.224\) retain the sign pattern.

For affine null vectors normalized by \(k_J\cdot\ell_J=-2\), \(k_E=k_J/F,\ \ell_E=\ell_J\). Since \(R=\sqrt F r_J\),
\[
 x_E=\frac{x_J+(r_J/2)k_J\log F}{\sqrt F},\qquad
 y_E=\sqrt F\,[y_J+(r_J/2)\ell_J\log F].
\]
Thus the expansions of \(F A_J=A_E\), the area entering the Wald entropy, have the Einstein signs. This distinction agrees with the general discussion by [Faraoni and Nielsen](https://arxiv.org/abs/1103.2089). The result is not a coordinate change within one metric; ordinary Jordan area and the weighted area are different observables. On any causal path where \(A_E\) is nonincreasing,
\[
 A_{J,f}/A_{J,i}\le F_i/F_f\le e^{0.18}=1.19722 .
\]
The pulse returns \(F\) to one and the signs then agree. More generally \(d\lambda_E=F\,d\lambda_J\), so a uniformly bounded positive \(F\) preserves null affine completeness or incompleteness on the same spacetime development. The exact Einstein trapped sphere, null energy condition and noncompact Cauchy slice meet the hypotheses of the [Penrose incompleteness theorem](https://doi.org/10.1103/PhysRevLett.14.57) in the maximal globally hyperbolic development. This conclusion concerns the mapped development and does not assert curvature blowup on every geodesic or exclude arbitrary extensions.

A stricter control is metric \(f(R)\) gravity, whose equivalent canonical scalar has \(F=e^{2\phi/\sqrt3}\) in this field normalization. On an Einstein spatially flat homogeneous contracting branch with nonnegative scalar potential and other Einstein-frame energy density, \(|\dot\phi|\le\sqrt3|H_E|\). Therefore \(H_E-\dot\phi/\sqrt3\le0\), and the same flat homogeneous construction cannot bounce in the Jordan frame. This extends to any smooth scalar--tensor coupling with nonnegative bare Jordan kinetic coefficient in this normalization: \(Z/F\ge0\) implies \(|\partial_\phi\log F|\le2/\sqrt3\), and the same inequality on the shift follows. Our designer coupling necessarily leaves that subclass while retaining the positive diagonalized Einstein kinetic term. These controls do not address CP027's closed or inhomogeneous models.

### Reproduction and decision

Run **./reproduce.sh**. The initial compactness maximum is 0.489665 and the finest independent mass comparison agrees within \(1.5\times10^{-15}\); the reconstructed Hamiltonian residual falls to \(2.53\times10^{-7}\) at the finest grid. Two affine rays independently satisfy Einstein focusing to \(2.0\times10^{-15}\), and a finite-difference reconstruction of the Jordan radius derivative agrees within \(1.5\times10^{-9}\). The most any surveyed sphere grows in ordinary area during the complete pulse is about 11.49%, while the weighted area keeps decreasing.

**Next gate:** test both expansions in a fixed-coupling \(f(R)\) or nonminimal model with inhomogeneous data. Separate a persistent physical-radius effect from a removable conformal pulse, and require a credible origin for any coupling or pressure source that drives it.
