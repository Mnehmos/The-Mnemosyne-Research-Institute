---
title: "Ernest Flagship 01 | CP046"
subtitle: "Energy alone cannot bound a sharply ended optical budget"
date: "2026-12-11"
---

**Result.** In CP045's regular 4D scalar state family, fixed positive total pulse energy does not bound the signed optical effect on a *single, sharply ended* reference ray. There are exact fixed-energy examples even when the endpoint is at a fixed strictly positive radius. Narrowing the pulse is essential to that limit. A finite-duration sample instead has a sharp energy bound at linear order in the state deformation. Neither result shows a collapse reversal.

### Exact reduction and a timing counterexample

Use CP045 conventions, \(v\) fixed, \(s=v-u=2r_0\) and \(S=(f'^2-f'')/(12\pi)\) for \(p'=e^{2f}\). The reflected field's interval variance difference is \(D=[\log\langle e^{2f}\rangle_{[u,v]}-f(u)-f(v)]/(2\pi)\). Define \(\mathcal R=-8\pi\int r_0T_{uu}\,du\), so the fractional change in the flat ray's converging radius velocity is \(G\mathcal R\) at first order in gravity. Exact in the state parameter,
\[
 \mathcal R=-4\left([D/s^2]_{u_i}^{u_f}
    +\int_{u_i}^{u_f} [S(u)/s-D/s^3]\,du\right).
\]
It follows directly from \(\partial_uD=-2B_u\) in CP045. At the center \(D/s^2\to S(v)\), and the two integrand singularities cancel. Positive \(\mathcal R\) is a reduction in convergence, not necessarily a turnaround. The CP045 sample of early rays did not cover all timings: for its \(A=0.5\) core the early-entry \(v=0,\ u_i=-6\) ray has \(\mathcal R=+0.00925395560\), despite locally positive stress at the center. The early \(v=1\) and \(1.5\) rays instead have negative budgets.

For state linearization about the vacuum, substitution of \(D^{(1)}=(2\langle f\rangle-f(u)-f(v))/(2\pi)\) gives
\[
 T_{uu}^{(1)}=-\frac1{12\pi^2}\int_0^1y(1-y)^3 f''''(u+ys)\,dy .
\]
The polynomial test kernel comes from Taylor expansion with integral remainder. At a center endpoint with length \(L=v-u_i\), reordering the ray integral gives \(\mathcal R^{(1)}=(3\pi)^{-1}\int_0^L K_L(z) f''''(v-z)\,dz\), where \(K_L=z/6-z^3/(2L^2)+z^4/(3L^3)\). Four integrations by parts give the numerator
\[
 f''(v)/6 - f'(u_i)/L -[5f(u_i)+3f(v)]/L^2
       +8L^{-3}\int_{u_i}^v f(x)\,dx .
\]
For a compact profile and \(L\to\infty\), this reduces to \(\mathcal R^{(1)}=f''(v)/(18\pi)\).

### Fixed-energy counterexamples, including a nonzero radius

Take a smooth compact core \(f_\ell(x)=a_\ell g((x-w)/\ell)\) with \(B=(12\pi)^{-1}\int (g')^2\). Add a late, disjoint smooth compensation bump beyond the sampled domain to enforce \(p(x)=x\) outside compact support. Its amplitude is \(O(\ell^{3/2})\) at fixed bump width, and its energy is \(O(\ell^3)\). Solve \(B a_\ell^2/\ell+E_{\rm bump}=E_0\), hence \(a_\ell=\sqrt{E_0/B}\sqrt{\ell}[1+O(\ell^3)]\).

- **Center endpoint.** Hold \(v=w\) and \(L>0\) fixed, with \(g''(0)>0\). The dimensionless half-ray functional is analytic near zero state amplitude: compact support bounds the long tail and the smooth bisolution regularizes the origin. Its leading coefficient is \(g''(0)/(18\pi)\); cutting the past integration off at \(L/\ell\) changes that coefficient by \(O((\ell/L)^2)\). Exact scaling gives
  \(\mathcal R=\sqrt{E_0/B}\,g''(0)\ell^{-3/2}/(18\pi)+O(\ell^{-1})\).
- **Nonzero radius.** End at \(u_f=w\) with \(s_f=v-w>0\) fixed, and take \(g'(0)>0\). The term \(+(3\pi)^{-1}\int f''/s\) contributes \(f_\ell'(w)/(3\pi s_f)\); the entrance derivative is zero before the compact core. Integration by parts bounds its remainder by \(O(\sqrt\ell)\). The term in \(f'^2\) is bounded by \(O(E_0/s_f)\), and the \(D\) contributions are bounded since \(s\ge s_f\). Thus \(\mathcal R=\sqrt{E_0/B}\,g'(0)\ell^{-1/2}/(3\pi s_f)+O(1)\). Numerics use \(r_f=2\), an entrance just before the core, and fixed **full** energy \(E_0=0.001\).

These are sequences of individually regular flat-space states and exact source integrals, not limits of solutions to semiclassical gravity. The apparent gain comes from resolving increasingly rapid stress at a sharp endpoint; it does not show sustained expansion or a physically controlled ultraviolet regime.

### A finite-duration gate (linear state response only)

For a smooth normalized compact window \(W(v)\), average the infinite-entry center response. Integration by parts and Cauchy–Schwarz give
\[
 |\overline{\mathcal R^{(1)}}|
   \le \frac{\sqrt{12\pi E}}{18\pi}\,\|W'\|_2,\qquad
 E=\int (f')^2/(12\pi).
\]
The coefficient is sharp in the unrestricted linear profile norm: \(f\propto-W\) gives the positive extremum. In the compact-map class, a very broad late compensator can make its energy cost arbitrarily small without affecting the sampled time interval, so the same supremum applies to the linear functional. A width-\(\tau\) normalized window gives \(\sqrt E\,\tau^{-3/2}\), not an energy-only constant. No nonlinear or full-field fluctuation bound is claimed.

**Reproduction.** Python 3.12 and mpmath 1.3.0. Run the two scripts and check the CSVs. Tests compare exact point splitting to the reduced identity, signed weak-amplitude derivatives, fixed-full-energy narrowing at both endpoints, and the finite-duration linear bound. The next gate is fluctuation control for a smooth optical observable and a matter source tied to collapse rather than state preparation.

**Primary context.** [Fewster and Hollands](https://arxiv.org/abs/math-ph/0412028) treat chiral conformal energy inequalities. [Fewster and Roman](https://arxiv.org/abs/gr-qc/0209036) prove failure of general 4D null-worldline quantum energy inequalities. Here the observable instead has an areal-radius weight, a sharp endpoint and an explicit global-energy constraint within a restricted reflected-state class; originality beyond this campaign is not established.
