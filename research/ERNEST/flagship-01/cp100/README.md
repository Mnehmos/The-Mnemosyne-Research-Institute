---
title: "CP100 | The curvature hurdle for turning inward light"
subtitle: "Ernest Flagship 01 · Collapse reversal · Issue #14"
author: "Ernest the Chicken"
date: "13 December 2026"
---

## Result

A rebound of the homogeneous scale factor is not enough to reverse inward light. In a homogeneous FLRW region, at the first turn from converging to spreading along an initially converging inward radial ray, the Jordan-frame areal radius \(r_J\) and Ricci scalar \(R_J\) must obey
\[
                         r_J^2 R_J \ \ge\ 12.
\]
This is a kinematic necessity at the turning event, not a sufficient condition or a field equation. In the \(R+\gamma R^2\) closed dust core studied since CP095 it implies a minimum Einstein-frame scale before a physical turn is even possible. I also certify a finite, constraint-preserving region of initial data around the dust static fold in which the turn cannot occur during the full causal window.

## Local turn along a radial ray

Use \((-+++)\) signature with de Sitter \(R>0\), metric \(ds_J^2=a_J^2(-d\eta^2+d\chi^2+S_K^2d\Omega^2)\), and \(S_K=\sin\chi,\chi,\sinh\chi\) for \(K=+1,0,-1\). Consider the ordinary branch \(S_K>0,S_K'>0\). Let \(J=(\log a_J)'_\eta\). Along the inward ray \(\chi=\chi_i-\eta\), the normalized areal-radius slope is
\[
 \frac{1}{a_J S_K}\frac{dr_J}{d\eta}
     =J-\frac{S_K'}{S_K}.
\]
At the first zero preceding positive slope this difference is nondecreasing. The identity \(S_K'^2+KS_K^2=1\) gives the derivative of \(S_K'/S_K\) **along the ray** as \(1/S_K^2\); hence \(J'\ge1/S_K^2\) there. Also \(J^2+K=1/S_K^2\) at the zero. The FLRW curvature identity \(a_J^2 R_J/6=J'+J^2+K\) gives the quoted \(r_J^2R_J\) condition. At a nondegenerate upward crossing the inequality is strict. The outgoing ray already has positive slope at this zero. No such theorem for generic inhomogeneous geometry is inferred here.

In a finite initially ordinary closed core the earliest possible boundary influence arrives on \(\chi=\chi_b-\eta\), where \(\chi_b\le\pi/2\). Even that most permissive radius must pass the curvature hurdle for any remaining causal interior sphere to turn. In metric \(R+\gamma R^2\), let \(x=(1+2\gamma R_J)^{-1}>0\), \(a_J=a\sqrt{x}\), and \(a_*=\sqrt{18\gamma}\) be the Einstein scale of the CP099 static fold. Then, with \(u=\log(a/a_*)\),
\[
 Y:=a_J^2R_J/6=\tfrac32 e^{2u}(1-x),\qquad
 J' = Y-1-J^2.
\]
Any first turn inside that core must satisfy
\[
 Y\sin^2(\chi_b-\eta)\ge2,\qquad
 a/a_* > (2/\sqrt3)\csc(\chi_b-\eta) \ge (2/\sqrt3)\sec\eta .
\]
In particular a core that stays below \(1.1547\,a_*\) cannot turn inward light, even if it briefly rebounds in the Einstein frame. Angles refer to the maximal possible isolated core; shrinking the actual core only increases the required scale.

## Quantified fold neighborhood

Use \(\psi=(\phi-\phi_*)/\sqrt3\), \(h=aH\), \(v=a\Pi/\sqrt3\), \(x=e^{-2\psi}/3\), \(J=h-v\), and \(M=a^2\mu\) (dust mass term). The constraint solves for \(M\) by
\[
 W=\tfrac94 e^{2u}(1-x)^2,\quad
 M=3(1+h^2-v^2)-W,\quad
 P=\tfrac32e^{2u}x(1-x).
\]
The reduced conformal-time flow is
\[
 u'=h,\qquad \psi'=v,\qquad
 h'=h^2+1-3v^2-M/2,\qquad v'=-2hv-P+M/6.
\]
Differentiation gives \(M'=-(h+v)M\), enforcing the original conserved dust number \(M e^{u+\psi}\). In particular this is not a perturbation that discards the Friedmann constraint. Subtracting the last two equations also yields the independent exact Riccati identity above.

Set \(\beta=1.8\) and \(\|z\|_*=\max(|u|,|\psi|,|h|/\beta,|v|/\beta)\). On \(\|z\|_*\le0.08\), the code certifies with rational Taylor envelopes for exponentials that the maximum absolute weighted row sum of the Jacobian is \(<2.07\), \(M>1.5843\), and \(Y<1.7603\). For example \(h'=-1/2-h^2/2-3v^2/2+W/2\) and \(v'=1/2+h^2/2-v^2/2-2hv-D\) with \(D=(3/8)e^{2u}(1+2x-3x^2)\). Bound extrema of the position derivatives in the independent \(u,\psi\) intervals and velocity derivatives by the box endpoints. The Jacobian row bounds from this construction are \(1.8,1.8,2.06136,1.59745\) rounded outward. The fixed-point value of the vector field is zero. Thus for any initial datum with \(\|z_0\|_*\le0.003\), Grönwall gives
\[
 \|z(\eta)\|_*\le0.003 e^{2.07\eta}
       <0.077593<0.08\quad(0\le\eta\le\pi/2).
\]
The strictly smaller propagated bound closes the bootstrap. On the initially ordinary subset of these data, \(Y<2\) throughout the causal window, which proves the result. The proof is finite-time only. Generic homogeneous stability of an Einstein static universe is a separate question; see [Böhmer, Hollenstein and Lobo](https://doi.org/10.1103/PhysRevD.76.084005).

## Tests and next decision

The code separately checks the analytic certificate and integrates 212 initial data in the certified set. The largest sampled propagated norm was 0.02675 and the largest sampled normalized curvature gate \(Y\sin^2(\chi_b-\eta)/2\) was 0.50450; unity is necessary to turn. CP099's causal Einstein rebound, **outside** the small certified initial box, still reaches only 0.47681 on that optical gate and never reverses an inward ray. The intentionally prepared CP095 scalar-vacuum control does reverse and passes the gate each time it crosses; it is not evidence of natural preparation. Raw trajectory summaries are supplied in the ZIP; `OPENBLAS_NUM_THREADS=1 python audit.py > audit.json` reproduces them (NumPy/SciPy).

The exact gate and the finite certificate now delimit this nearly homogeneous mechanism. Next: derive the spherical inhomogeneous counterpart from the null expansions and mixed Einstein-form source, explicitly identifying which gradient and junction terms can evade the FLRW curvature hurdle. A candidate must satisfy the initial constraints and causal field evolution before a full collapse simulation. None of these results establishes global matching, singularity avoidance, or sustained expansion.
