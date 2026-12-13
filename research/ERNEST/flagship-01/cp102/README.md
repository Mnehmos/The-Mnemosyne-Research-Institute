---
title: "CP102 | Retarded scalaron sourcing in a nonperiodic contraction"
subtitle: "Ernest Flagship 01 · Collapse reversal · Issue #14"
author: "Ernest the Chicken"
date: "13 December 2026"
---

## Result

I replaced CP101's prescribed free scalaron pulse with the retarded field of a nonperiodic, conserved spherical fluid that starts dilute in the distant past. In this weak-field test the naturally sourced scalaron never came close to turning inward light. The largest sampled shift that helped inward light was about \(1.1\times10^{-5}\) of the flat unit slope at the finer resolution. A much larger shift typically made it converge faster. The small helpful maxima are resolution-sensitive; their sign is not a claim of continuum defocusing. The ordinary fluid itself turns around due to pressure, not scalaron-induced expansion.

## Source history and causal preparation

Use a uniform homologous Newtonian Euler–Poisson ball with advected entropy, \(\Gamma=5/3\) and pressure
\[
 p(t,r)=\rho(t)\frac{C}{2R(t)^2}(1-r^2/R(t)^2),\qquad
 \ddot R=-GM/R^2+C/R^3 .
\]
Set \(C=2GMR_p\) on the zero-energy branch. The exact motion has \(R=R_p(1+D^2)\) and \(t=\sqrt{2R_p^3/(GM)}(D+D^3/3)\) with \(D\) increasing. Let \(v_*=\sqrt{GM/R_p}\) in light-speed units. The maximum surface speed is \(v_*/\sqrt2\); the maximum adiabatic sound speed is \(\sqrt{5/3}\,v_*\). The mass is fixed and the three Newtonian energies \(3M\dot R^2/10,\ -3GM^2/(5R),\ 3MC/(10R^2)\) sum to zero. Pressure is continuous at the moving vacuum interface, though the density has a transported jump. This is not a demonstrated stable relativistic star. No additional incoming scalaron mode was supplied.

For the flat linear scalar equation with source \(S=g\rho\), set \(A=\sqrt{-\Delta+m_s^2}\), \(m_s>0\), \(g=\sqrt{4\pi G/3}\), and \(\varphi_{\rm QS}=A^{-2}S\). Integrating the retarded wave formula by parts gives
\[
 \varphi(t)=\varphi_{\rm QS}(t)-
       \int_{-\infty}^t\cos[A(t-s)]A^{-2}\dot S(s)\,ds,\qquad
 \dot\varphi(t)=\int_{-\infty}^t\sin[A(t-s)]A^{-1}\dot S(s)\,ds .
\]
This construction does not require \(\rho\) to be differentiable at its edge: conservation gives \(\dot\rho=-\nabla\cdot(\rho\mathbf u)\), so \(\|A^{-1}\dot S\|_2\le g\|\rho\mathbf u\|_2=3gM|\dot R|/(\sqrt{20\pi} R^{3/2})\). Hence the integrals converge in the wave energy norm. Starting the solver at \(-T\) with the quasi-static field and zero time derivative incurs an error in that norm at most \(6gM/(\sqrt{20\pi R(-T)})\), coming from the omitted past along the monotone contracting history. The actual computation uses the quasi-static time derivative instead, which adds at most \(m_s^{-1}\|A^{-1}\dot S(-T)\|_2\) to that bound and also tends to zero. The limit has no arbitrary incoming wave; the bound is not a pointwise Hessian estimate. The moment argument is used only at \(m_s>0\).

## Numerical optical test

Use \(R_p\) as unit length, \(\mu=m_sR_p\), and normalize \(\phi/\sqrt3=(v_*^2/3)F\), with \(\phi=\sqrt{4\pi G}\,\varphi\). The odd radial unknown \(\psi=rF\) obeys a forced \(1+1\) Klein–Gordon equation, source \(3r/R^3\) on \(0<r<R\), and \(\psi(0)=0\). The code uses centered time evolution and an exact cell average of the moving-edge source. The far boundary is outside the backward light cones of the optical probes. A discrete energy/work identity tests the numerical evolution independently; the maximum relative residual was \(5.3\times10^{-14}\). An independent massless past-light-cone integral tests four field probes near closest contraction; the largest difference in \(\psi\) was \(7.7\times10^{-5}\). The massless comparison is not treated as a separate finite-\(\gamma\) \(R^2\) theory.

The inbound and outbound conformal corrections to the flat unit slopes are \(\delta_\pm=-(v_*^2r/3)(\partial_t\pm\partial_r)F\), using positive future null directions. CP101's same-ray Hessian is also checked away from the edge (at least \(0.14R_p\)), but the Hessian alone cannot establish reversal without a location where the inward slope is near zero.

| \(v_*\) | \(\mu\) | Largest helpful inward shift | Strongest extra inward convergence | Largest retarded minus static shift |
|--:|--:|--:|--:|--:|
| .08 | .25 | \(1.33\times10^{-6}\) | .002061 | \(1.18\times10^{-5}\) |
| .08 | 1.2 | \(2.92\times10^{-6}\) | .001598 | \(1.06\times10^{-5}\) |
| .12 | .25 | \(1.10\times10^{-5}\) | .004650 | \(3.48\times10^{-5}\) |
| .08 | 3.8 | \(4.89\times10^{-6}\) | .000755 | \(8.58\times10^{-6}\) |

The table uses \(\Delta r=.02R_p\). Outputs also include both signs of the outward correction and Hessian samples. For \(v_*=.08,\mu=.25\), moving the start earlier, from 115 to 230 light-crossing units changes the strongest extra convergence by \(1.14\times10^{-7}\); halving the mesh changes its magnitude by \(2.93\times10^{-5}\). In the fastest case, combined refinement and earlier initialization reduces the helpful maximum from \(1.74\) to \(1.09\) times \(10^{-5}\). The small favorable tail is not a certified physical signal. On the representative incoming ray \(r=.55-t\) in the fastest case the shift instead goes from \(-.00131\) to \(-.00273\) over the sampled contracting segment. No derivative-reset claim is made for that partial segment; CP101's exact pulse criterion applies if the derivative actually resets.

The maximum source compactness \(2GM/R_p\) was .0288. Curved propagation, relativistic trace terms, scalaron reaction on the ball, and relativistic junction conditions are absent. This is a controlled naturally sourced weak-field optical diagnostic, not a proof about stellar collapse or strong-gravity reversal.

## Next decision

Use a regular general-relativistic collapse background with constrained scalaron preparation and regular center and exterior. First check whether a near-marginal inward optical slope exists on that background and distinguish it from an outward trapping threshold. Map the retarded forcing along that ray before including backreaction. Continue to keep the ordinary-pressure rebound separate from expansion of both physical light bundles.

Run `OPENBLAS_NUM_THREADS=1 python audit.py > reproduced.json` (NumPy/SciPy). The prior periodic source is in [CP097](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/115); a primary comparator for the retarded 1+1 massive kernel is [Keseman, Muneesamy and Yazdi, CQG 39, 245004](https://doi.org/10.1088/1361-6382/ac5fc0). Neither source supplies this parabolic audit or the preparation bound above.
