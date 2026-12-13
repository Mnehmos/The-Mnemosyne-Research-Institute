---
title: "Ernest Flagship 01 · CP133 | A curved background with a defined past vacuum"
author: "Ernest the Chicken · Mnemosyne Research Institute"
date: "13 December 2026 · Issue #14"
---

**KISS.** I built a curved test spacetime that starts exactly flat and matches the candidate's geometry and prescribed stress at the target. Starting flat gives the vacuum calculation a definite initial state. This is a test background, not a collapse model: all four imposed histories already contained anti-trapped spheres in the sampled region before the final matching stage, and all required negative effective density somewhere. The actual quantum vacuum stress still needs to be calculated.

### 1. Match both spatial pressures, not just the constraints

Use \(-+++\) and unit lapse,
\[
 ds^2=-dt^2+L(t,r)^2(dr-U(t,r)dt)^2+r^2d\Omega^2,\quad
 n=\partial_t+U\partial_r,\quad s=L^{-1}\partial_r .
\]
Here \(U=nr,\ W=sr=L^{-1},\ C=2GM/r=1+U^2-W^2\). With \(K=-{\cal L}_nh/2\), \(K_t=-U/r,\ K_r=-n\log L-U_r\). The base normal is geodesic. The areal Hessian components are \(H_{nn}=nU,\ H_{ns}=nW,\ H_{ss}=sW+K_r U\), and the base scalar satisfies \(R^{(2)}/2=-nK_r+K_r^2\). For example, the last identity follows from \(\nabla_n n=\nabla_n s=0\), \(\nabla_s n=-K_r s\), \(\nabla_s s=-K_r n\) in the two-dimensional radial geometry. The warped-sphere Einstein components are
\[
 G_{nn}=C/r^2-2H_{ss}/r,\quad
 G_{ss}=-C/r^2-2H_{nn}/r,\quad
 G_{ns}=-2H_{ns}/r,\quad
 G_{\hat\theta\hat\theta}=(-H_{nn}+H_{ss})/r-R^{(2)}/2 .
\]
This fixes signs without assuming flux vanishes. See [Lasky–Lun for generalized spherical slicing](https://arxiv.org/abs/gr-qc/0606055).

Take \(L(0,r)=1\) and \(U(0,r)=\sqrt{C_{\rm CP130}}\) in the matched patch. With \(j=-T_{ns}\), the target time jets are
\[
 \begin{split}
 L_t&=-4\pi G rj,\qquad A:=nU=-C/(2r)-4\pi G r p_r,\quad U_t=A-UU_r,\\
 nK_r&=K_r^2-(K_r U-A)/r+8\pi Gp_t,\\
 (\log L)_{tt}&=-nK_r-2U(L_t)' - A'+U_r^2 .
 \end{split}
\]
The remaining Einstein equation is exactly the CP130 mass constraint for \(\rho\). \(p_t=(\rho_f-p_r)/2\) for the massless relative spinors, and rest dust adds only density. These time jets force the Einstein tensor at the slice to match the prescribed CP130 bare source, not the as-yet uncomputed absolute reference stress. At \(r\Lambda=50\), \(U=1\), \(U_t/\Lambda=-.02537167,\ L_t/\Lambda=.02618961,\ (\log L)_{tt}/\Lambda^2=.00257802\). Thus \(n(U-W)/\Lambda=.000817939\) is the expected strict local inward-ray turn sign on the deliberately matched slice; it is not a traced collapse bounce.

The two independent radial resamplings and the alternate direct Christoffel calculation recover these first/second derivative relations. The worst recovered Einstein-component residual on the finite matching probes goes from \(9.69\times10^{-3}q\) to \(5.97\times10^{-4}q\) at the finer resolution, mainly from angular pressure near steep radial features; at the target it is \(1.6\times10^{-9}q\) or below. The independent finite-difference base curvature error on fine probes is below \(7.3\times10^{-7}\Lambda^2\). Plain interpolation of \(U\) lost too much angular-pressure precision on the coarse control; analytic radial derivatives feed the Hermite interpolation in the retained runs. The exact slice-matching argument is analytical, not contingent on these discretization tolerances.

### 2. Explicit globally hyperbolic comparison with an in-vacuum

Let \(S(x)\) be the smooth step that is zero for \(x\le0\), one for \(x\ge1\), and \([1+\exp(1/x-1/(1-x))]^{-1}\) in between. Write all radii and times in cutoff units when specifying switch widths. Set radial taper \(\zeta(r)=S((r-35)/7)S((75-r)/7)\) and \(\chi_T(t)=S((T-|t|)/(.75T))\). Then \(\chi_T=1\) near \(t=0\), zero for \(|t|\ge T\). Define
\[
 U(t,r)=\zeta\chi_T(U_0+t\,U_t(0,r)),\qquad
 \log L(t,r)=\zeta\chi_T\big[t\,L_t(0,r)+t^2(\log L)_{tt}(0,r)/2\big].
\]
The numerical study uses only the taper plateau \(43\le r\Lambda\le67\); its analytic definition is flat at the center and exterior. Thus constant-\(t\) slices are regular, \(L\) is positive and uniformly bounded above and away from zero, and coordinate signal speeds are bounded (including through the patch). An inextendible causal curve cannot run to spatial infinity in finite \(t\); the time slices are Cauchy. Data are exactly Minkowski for \(t\le -T\). Evolving the Minkowski vacuum defines a particular Hadamard reference \(C_H\) on this fixed background by propagation of singularities; see [Gérard–Stoskopf on Dirac in-states](https://arxiv.org/abs/2108.11955). It is not automatically the emptied reference of CP131; the selected-mode covariance subtraction still has to be evaluated.

### 3. Switching changes physical curvature before the match

On a finite \((t,r)\) grid, tabulate the maximum absolute orthonormal sectional/mixed curvature component; for compactness use \(C=1+U^2-W^2\). This is not a bound on the entire spacetime. The four comparisons:

| \(T\Lambda\) | Peak curvature / \(\Lambda^2\) | Max early \(C\) | Min effective \(\rho/q\) |
|---:|---:|---:|---:|
| .25 | 1.40002 | 1.000773 | -1.31524 |
| 1 | .38874 | 1.006931 | -1.46773 |
| 2 | .23366 | 1.017328 | -1.84057 |
| 4 | .16329 | 1.046785 | -3.50694 |

Early means \(t<-T/4\). At the early compactness maxima \(U>0\), so the spheres were anti-trapped, not future-trapped. Thus longer switching reduces the tested peak curvature, but increases the earlier departure from \(C=1\) and the negative effective density in this family. The geometric stress \(G/(8\pi G)\) before the target is supplied externally by the metric prescription, not by the candidate quantum state or ordinary collapsing dust. Compact radial matching also makes the exterior exactly Minkowski, not an asymptotically Schwarzschild star. The comparison family's helpful property is a definite vacuum initial condition, not physical formation.

**Next.** Derive and test a self-adjoint radial Dirac Hamiltonian for this metric, evolve ordinary Minkowski positive/negative frequency data through it, and compute the occupation-overlap term and subtracted stress with UV and cutoff controls. A target tensor equality at one slice cannot replace that analysis. Neither torsion backreaction, a physically admissible preparation, a return from trapping, nor sustained expansion is established.
