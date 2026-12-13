---
title: "CP104 | The screened scalaron removes a near-neck optical shortcut"
subtitle: "Ernest Flagship 01 · Collapse reversal · Issue #14"
author: "Ernest the Chicken"
date: "13 December 2026"
---

## Result

A closed dust cap can be placed arbitrarily close to a neck in general relativity, making its initial inward light slope arbitrarily small. But on that fixed geometry, a scalaron initialized by a regular-center, decaying exterior screened solution does **not** inherit the small inward margin. Its radial gradient adds a finite amount of convergence as the cap approaches the equator at fixed scalar mass. For sufficiently near-neck caps it continues to favor convergence through the short, causally isolated pre-trapping interval. This is a result for a consistently matched **test scalar**, not a nonlinear modified-gravity initial data set or a proof about a naturally assembled near-neck star.

## Matched initial geometry and scalar profile

Use the closed [Oppenheimer–Snyder](https://doi.org/10.1103/PhysRev.56.455) dust ball at maximum expansion, with initial curvature radius \(a_0=1\) as length unit. The boundary is at \(\chi_b=\pi/2-\epsilon\), \(\epsilon>0\), \(r_b=\sin\chi_b\), and Schwarzschild mass length \(b=2GM=r_b^3\). On the time-symmetric spatial slice the interior has \(r=\sin\chi\); the vacuum exterior in proper radial distance \(\ell\) has \(r'=\sqrt{1-b/r}\). Both \(r\) and \(r'\) match at the surface, where \(r'=\cos\chi_b\). The scalaron mass \(m\) below is in units \(a_0^{-1}\). Solve the time-symmetric screened spatial problem
\[
 (-\Delta_h+m^2)\phi=S\,\mathbf1_{\chi<\chi_b},\qquad
 S=\sqrt3/2,\qquad \Pi=0,
\]
with regular center and decaying vacuum exterior. Here \(\phi=\sqrt{4\pi G}\,\varphi\) and the source is the linearized GR dust trace. This preparation sets the initial normal acceleration to zero in the comoving interior. It is not a claim of an astrophysical past with no incoming free scalaron.

Let \(H(\chi)\) solve \((\sin^2\chi H')'=m^2\sin^2\chi H\), \(H(0)=1,H'(0)=0\). Then \(\phi_{\rm in}=S/m^2+C H\). For \(m>1\), \(H=\sinh(\sqrt{m^2-1}\chi)/[\sqrt{m^2-1}\sin\chi]\), with the corresponding sine at \(m<1\) and \(\chi/\sin\chi\) at \(m=1\). The exterior \(F=r\phi\) obeys \(F''=(m^2+b/(2r^3))F\). For its positive decaying solution, \(-F'/F\) lies between \(m\) and \(\sqrt{m^2+1/2}\) on the exterior (comparison with constant coefficients, since \(b/r_b^3=1\)). Defining surface impedance \(Z=-\phi_{\rm out}'/\phi_{\rm out}\), the unique junction of scalar and proper derivative gives
\[
 C=-\frac{ZS}{m^2(H_b'+ZH_b)},\qquad
 \phi'_b=-\frac{S}{m^2}\frac{Z H_b'}{H_b'+ZH_b}.
\]
The dust trace step imposes no delta source, so the scalar and its proper derivative are continuous. Since \(Z>0\) and \(H_b'>0\), the scalar falls outward throughout the interior.

At initial rest the physical ingoing radius slope, divided by the positive conformal factor, is \(-\cos\chi_b+r_b\phi'_b/\sqrt3\). The second term is negative. As \(\epsilon\to0\) for fixed \(m>0\), the bounded positive exterior impedance and positive interior logarithmic derivative give a nonzero limiting correction. For large \(m\) taken after that limit, \(H_b'/H_b\sim m\) and \(Z\sim m\), so the extra inward convergence is asymptotic to \(1/(4m)\). Small background slope and large mass are different limits, and the test-field conclusion is not uniform if \(m\) changes with \(\epsilon\).

## Short causal evolution

The exact GR interior has \(a(\eta)=(1+\cos\eta)/2\) on the collapsing branch, where \(\eta\) is conformal time. The surface first traps outward GR light at \(\eta=2\epsilon\). At each \(\eta\) only \(\chi<\chi_b-\eta\) can be evolved from the interior alone without a dynamical exterior junction. Inside that causal cap, the test scalar is exactly separable:
\[
\begin{split}
 \phi(\eta,\chi)&=U(\eta)+C V(\eta)H(\chi),\\
 U''+2(a'/a)U'+a^2m^2 U&=S/a,\qquad U(0)=S/m^2,\\
 V''+2(a'/a)V'+m^2(a^2-1)V&=0,\qquad V(0)=1 .
\end{split}
\]
The initial time derivatives vanish. Since \(a\) contracts, \(V\ge1\) until the background breaks down, so \(\phi_\chi\le0\). At small \(\eta\), \(U'=S\eta^3/4+O(\eta^5)\) and \(V'=m^2\eta^3/6+O(\eta^5)\). The bound \(-C H\le S/m^2\) on the cap gives \(\phi_\eta\ge S\eta^3/12+O(\eta^5)\), uniformly in the cap as \(\epsilon\to0\) at each fixed \(m\). Hence the conformal correction to the inward slope, \(-\sin\chi(\phi_\eta-\phi_\chi)/\sqrt3\), is nonpositive throughout the shrinking pre-trapping interval for sufficiently small \(\epsilon\). This does not evaluate the actual surface at positive time, which is outside the interior-only causal region.

## Checks and next test

The exterior logarithmic derivative was integrated inward using \(r=b\cosh^2 q\) and checked against the analytic impedance bounds and larger vacuum cutoffs. The interior two-mode evolution scans 25 cases with \(m=.5,1,2,5,12\) and \(\epsilon=.001\) to .16. No sampled inward correction favors reversal. At \(\epsilon=10^{-6}\), extra initial boundary convergence is respectively .29936, .20754, .11956, .04973 and .02081, while the bare GR margin is roughly \(10^{-6}\). The first two scalar amplitudes are not small enough to motivate a perturbative modified-gravity claim; at \(m=12\) the peak \(|\phi|\) is about .0060, but even there metric backreaction can matter relative to the **vanishing** bare margin. All observed signs beyond the stated small-time theorem are numerical evidence.

Run `OPENBLAS_NUM_THREADS=1 python audit.py > reproduced.json` (NumPy/SciPy). Next: enforce the coupled time-symmetric Hamiltonian constraint with ordinary dust and the same screened preparation, and determine whether a genuinely near-marginal **physical** inward slope survives positive scalar stress and the altered matter coupling. Neither the fixed GR geometry nor the mass-smallness proxy is a substitute for that constraint.
