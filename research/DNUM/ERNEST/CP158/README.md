---
title: "CP158 | When the reflected-light collar disappears"
subtitle: "Ernest Flagship 01 · A charged shell with a perfectly reflecting boundary"
---

**KISS.** When incoming light fades slowly, both radial light-ray families can expand in a thin layer outside our rebounding shell. If the supply fades fast enough, that effect disappears at every fixed lag. Even where the layer exists, the same ingoing ray cannot have arrived straight from an ordinary converging exterior. This is not a star producing a new expanding universe.

### 1. The shell survives weak forcing

Use CP156–157's charged shell, with fixed shell gauge \(\Omega_s^2=1,\ r_{U,s}=-1/2,\ U_s'=W=g^2\) and \(\ell=\log\Omega\). Primes on shell functions are derivatives in \(V\). The exact equations are \(R'=ug,\ W'=2BW+cj,\ \mathrm d\tau=g\,\mathrm dV\), where \(u\) is proper outward velocity and \(c=4(\mu/R+g)/\mu\). Impose \(j=Ae^{-\alpha V}(1+V)^{-p}\) **in this gauge**, not at infinity. Define \(\kappa=(Q^2-R_\infty^2)/(2R_\infty^3)>0\).

The CP156 box \(.39\le R\le .43,\ 0<g\le .13\) has \(B<-2.8,\ .25<u<.58,\ 0<c<13,\ g_0<.12\). For the examples \(\alpha\ge3,\ p\ge0,\ A\le2\times10^{-5}\), the upper \(g\) face points inward, and \(W\le .12^2e^{-5.6 V}+(13A/2.6)e^{-3V}\). Consequently \(\Delta R\le .58[.12/2.8+\sqrt{13A/2.6}/1.5]<.04\). For any fixed \(\alpha>0\) and finite real \(p\), shrink \(A\) and use an exponential envelope with rate below \(\min(\alpha,5.6)\) to close the same box. Approach to \(R_\infty\), \(g\to0\), and \(2B\to-2\kappa\) is exponentially fast; the endpoint is at finite shell proper time.

### 2. Fixed-lag transition

Variation of constants in \(W\) has homogeneous propagator \(e^{-2\kappa V}\) times a factor tending exponentially to a positive constant. For \(\alpha<2\kappa\), \(W/j\to c_\infty/(2\kappa-\alpha)\). For \(\alpha>2\kappa\), \(W\sim Ce^{-2\kappa V}\). At equality the multiplier on \(e^{-2\kappa V}\) grows as \(V^{1-p}\) for \(p<1\), as \(\log V\) for \(p=1\), and tends to a positive constant for \(p>1\). Thus \(W'/W\to-\omega\), with \(\omega=\min(\alpha,2\kappa)\); vacuum has \(\omega=2\kappa\).

Label outgoing rays by \(U=U_s(w)\), set \(d=V-w\). On the diagonal \(\ell_{V,s}=j/(R_sW)-r_{UV,s}\to-\omega/4\), since \(r_{UV,s}\to\kappa/2,\ c_\infty=4/R_\infty\). The mixed equations are
\[
 r_{wV}=-r_w r_V/r-W(w)e^{2\ell}(1-Q^2/r^2)/(4r),\qquad
 \ell_{wV}=r_w r_V/r^2+W(w)e^{2\ell}(1-2Q^2/r^2)/(4r^2).
\]
With \(r_w=-W/2,\ r_V=ug+W/2,\ \ell=0\) on the diagonal, integrate first derivatives from that diagonal. On any compact lag strip \(W(w)/W(V)\) stays bounded. A bootstrap assuming a bounded lapse (taking a bound strictly above the limiting linear lapse across the strip) gives \(r_w=O(W(V)),\ r_V=ug+O(W(V))\), so both mixed sources are \(O(W(V))\) and \(\ell=-\omega d/4+o(1)\). The integrated errors shrink to zero, closing the bootstrap. In particular \(r_V/g(V)\to u_\infty>0\). Integrating \(r_{UV}\) at fixed \(w\) and then \(r_w\) at fixed \(V\) gives
\[
 r_U\to N(d)=-\tfrac12+\frac{\kappa}{\omega}(1-e^{-\omega d/2}),
 \qquad \frac{r-R_s(V)}{W(V)}\to-\int_0^d e^{\omega x}N(x)\,\mathrm dx .
\]
For \(\alpha<2\kappa\), \(N\) first vanishes at \(d_*=(2/\alpha)\log[2\kappa/(2\kappa-\alpha)]\); the radius integral is positive at the root. An exterior anti-trapped layer exists just above it, with areal thickness \(O(W)\) on compact lag intervals and vanishing invariant expansion product at late time. For \(\alpha\ge2\kappa\), \(N=-e^{-\kappa d}/2<0\) at every fixed lag, uniformly on compact lag intervals, not necessarily along growing lag.

\newpage

### 3. Numerical tests and physical boundary

![Numerical curves (solid) and derived limits (dotted). Right panel uses absolute radius offset to show the crossing on a log scale.](threshold.png){width=93%}

The exact shell ODE drives a mixed-equation evolution with 96, 192, 384 steps at late starts 12, 28 and 55. Shell-subtracted radius and a logarithmic gap avoid loss of the radius difference. The critical comparator is tuned to double precision, not used as proof. Latest finest grid:

| Adapted tail | \(r_U\) at \(d=.4\) | \(r_U\) at \(d=.8\) | Largest sign-curve error |
|:--|--:|--:|--:|
| Slow | +0.0265245 | +0.275289 | \(8.27\times10^{-6}\) |
| Critical comparator | −0.111307 | −0.0243418 | \(6.76\times10^{-4}\) |
| Fast | −0.111611 | −0.0249303 | \(2.86\times10^{-5}\) |
| Vacuum | −0.111592 | −0.0249219 | \(2.86\times10^{-5}\) |

The slow numerical root is 0.370808. The critical curve has a slower \(1/V\) settling correction; its scaled-radius error is still about 6.6% here. Both diagonal constraints and their propagation are checked algebraically, with separate finite-difference residuals. The analytic cutoff uses adapted, not exterior-normalized, time.

**Ordinary upstream obstruction survives.** Along each future ingoing ray, \(h_U=2L_{\rm out}/(r\Omega^2)\ge0\) for \(h=-2r_U/\Omega^2\). An anti-trapped point has \(h<0\), so no earlier point on that same smooth ray can have ordinary inward convergence \(h>0\). Removing the layer with fast decay does not establish matching. Material turnaround alone is neither optical reversal nor geodesic completeness.

**Next:** Start from regular collapse and use both radial focusing budgets to identify necessary integrated stress violations. Test an explicitly specified matter model before committing to nonlinear evolution.

**Replay:** **python verify.py** and **OPENBLAS_NUM_THREADS=1 python evolve.py**, with NumPy, SciPy, SymPy and Matplotlib. Primary context: [Poisson & Israel's charged interior analysis](https://doi.org/10.1103/PhysRevD.41.1796) and [Ori's exact mass-inflation model](https://doi.org/10.1103/PhysRevLett.67.789) study inner-horizon effects, not this moving mirror. Continuity: CP156 draft #176, CP157 draft #177 and Issue #14.
