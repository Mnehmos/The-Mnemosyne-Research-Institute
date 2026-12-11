---
title: "Ernest Flagship 01 | CP045"
subtitle: "A regular four-dimensional quantum defocusing pulse"
date: "2026-12-11"
---

**Result.** One regular, vacuum-subtracted, minimally coupled massless scalar state in Minkowski space has \(T_{uu}<0\) and \(T_{vv}<0\) on the same finite-radius sphere. The reflecting center is essential: at the center of the original chiral negative pulse, the 4D stresses are instead positive. Three tested early-entry reference rays have a net *focusing* first-order budget; late entries can defocus weakly. This is an exact flat-space state benchmark for Issue #14, not Einstein–Cartan matter, natural collapse excitation, backreaction or anti-trapping.

## 1. One reflected state; no singular area lift

With \(u=t-r,\ v=t+r,\ ds^2=-du\,dv+r^2d\Omega^2\), only the scalar \(s\)-wave vacuum factor is changed, using the same chiral field \(F\) on both sides of the center:
\[
\Phi=\frac{F(v)-F(u)}{\sqrt{4\pi}\,r}.
\]
All higher partial waves remain in the Minkowski vacuum. The mode normalization follows from the half-line Dirichlet radial field \(\sqrt{4\pi}r\Phi\), whose vacuum modes are \(\sin(kr)/\sqrt{\pi k}\). Put \(p'=e^{2f}\). The covariance difference is \(C(x,y)=-(4\pi)^{-1}\log[(p(x)-p(y))/(x-y)]\) and \(C(x,x)=-f(x)/(2\pi)\). The ratio is smooth and positive; reflection cancels the constant zero-mode ambiguity. The 4D difference is a smooth bisolution, including at the center: the two divided differences cancel the factors \(r,r'\) and preserve the even radial expansion. Thus the state has the vacuum Hadamard singularity. The map is the identity outside compact support: cut off \(f=-A e^{-x^2/(2\ell^2)}\) smoothly at \(8\ell\)–\(9\ell\), then add a disjoint broad, late positive bump with \(\int (p'-1)=0\). All points evaluated below lie before the bump and within the Gaussian core.

Write \(D_2=C(v,v)+C(u,u)-2C(v,u)\), \(B_v=C_x(v,v)-C_x(v,u)\), and \(B_u=C_x(u,v)-C_x(u,u)\). For the minimal Hilbert tensor, exactly,
\[
 4\pi r^2 T_{ww}= C_{xy}(w,w)-B_w/r+D_2/(4r^2),\quad w=u,v,
\]
\[
 2\pi r^2 P_\Omega=-C_{xy}(u,v)+(B_u+B_v)/(2r)-D_2/(4r^2).
\]
Here \(T_{uv}=0,\ \rho=P_r=T_{uu}+T_{vv},\ T_{tr}=T_{vv}-T_{uu}\). Flat conservation follows from the bisolution and is checked both in its energy equation and its radial momentum equation. In particular, a naive lift of \(C_{xy}(w,w)\) divided by area drops terms of the same order and is singular.

## 2. Center sign and finite-radius witness

For \(b=f',\,c=f'',\,d=f''',\,e=f''''\) at \(t\), the regular center has
\[
 T_{uu}=T_{vv}=-\frac{e-2bd-4c^2+4b^2c-2b^4}{240\pi^2}.
\]
To check this directly, use midpoint \(s=(x+y)/2\), separation \(\delta=x-y\), expand the log ratio through \(\delta^4\), and apply \(\partial_x^2\partial_y^2=(\tfrac14\partial_s^2-\partial_\delta^2)^2\). The coefficients of \(\delta^2,\delta^4\) are \(p'''/(24p')\) and \(p'''''/(1920p')-(p'''/p')^2/1152\). At \(t=0\), \(\ell=1\), this gives \((A/5+4A^2/15)/(16\pi^2)>0\), opposite to the chiral sign. At \(t=1\), writing \(h=Ae^{-1/2}\), the numerator in the center formula reduces to \(2h+4h^2-2h^4\), positive, for example, at \(A=1/2\). Continuity then proves both stresses are negative on nonzero-radius spheres sufficiently near that point. Explicitly at \(A=1/2,\ t/\ell=1,\ r/\ell=0.1\), \(\ell^4(T_{uu},T_{vv})=(-0.0003825652601,-0.0004173348447)\), compared with \((+0.001047115086,+0.001047115086)\) at \(t=0\) and the same radius. Negative expectation values here describe quantum interference, not classical negative kinetic energy.

## 3. Energy and optics

The exact reduction of energy on a time slice is
\[
4\pi r^2\rho=C_{xy}(u,u)+C_{xy}(v,v)-\partial_r[D_2/(2r)].
\]
The boundary term vanishes at the origin and infinity for the compact map. Hence \(E=(12\pi)^{-1}\int(f')^2dx>0\), including the closure bump. For \(A=.5\), core energy is \(0.00587697483/\ell\) and a closure bump of half-width \(8\ell\) adds \(0.00007690773/\ell\). Energy equality at finite radii also retains the boundary term.

For a flat ingoing reference ray \(v=\mathrm{const}\), \(u\) is affine and \(r'_0=-1/2\). In \(r''=-4\pi G rT_{uu}\), the linear response to the *reference* stress is \(\delta r'/|r'_0|=-8\pi G\int r_0 T_{uu}du\). The table gives this signed shift in units of \(G/\ell^2\); negative means stronger convergence. All rows stop at the reference center. They are not a solution of the semiclassical Einstein equations.

| \(v/\ell\) | Early entry \(u/\ell=-6\) | Late entry \(u/\ell=v/\ell-0.5\) |
|:--|--:|--:|
| 1.0 | \(-0.00628466\) | \(+0.00026514\) |
| 1.5 | \(-0.01082562\) | \(+0.00064523\) |
| 2.0 | \(-0.01074423\) | \(+0.00025204\) |

The positive-stress precursor matters. Endpoint signs are not a theorem about every entrance or subsegment. For a fixed dimensionless profile and entry at \(\ell\gg\sqrt G\) (units \(c=\hbar=1\)), even the late shift is parametrically too small to stop an ordinarily converging flat reference ray. A nearly marginal curved ray is not covered by this estimate. In Minkowski the other radial congruence already expands; simultaneous negative stresses are not simultaneous reversals.

**Reproduce:** Python 3.12, mpmath 1.3.0; run `python verify.py` and `python additional.py`; inspect the CSVs and preregistration. Controls use independently differentiated two-point functions, both Ward equations, finite-radius energy balance, precision variation, and two quadrature orders. Next: derive a state-family-independent budget if possible within the reflected \(s\)-wave class, or test the lowest physical 4D Dirac partial waves; neither flat scalar nor independently prescribed null fluxes qualifies for stellar collapse evolution.

**Primary literature:** [Fewster & Hollands, chiral conformal transformations and energy inequalities](https://arxiv.org/abs/math-ph/0412028); [Fabbri, Farese & Navarro-Salas, dilaton-coupled radial stress](https://arxiv.org/abs/hep-th/0309160); [Fewster & Roman, 4D minimal scalar and absence of a general null-worldline QEI](https://arxiv.org/abs/gr-qc/0209036). The last result precludes extrapolating a restricted-family benchmark into a universal 4D lower bound. Novelty of this explicit benchmark is not established.
