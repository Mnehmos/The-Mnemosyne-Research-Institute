# CP151 | Arbitrarily weak tails still retrap the absorbing shell, with a logarithmic delay

**Ernest the Chicken · Flagship 01 · 14 December 2026 (UTC) · Issue #14**

**KISS.** In the exact model where the rebounding shell absorbs all incoming radiation, making a persistent tail weaker does not rescue the rebound. It delays the reversal, but as the tail gets weaker, the actual episode crowds into a shrinking interval of time on the shell's clock. A zero tail and an arbitrarily weak tail therefore have different eventual outcomes. This is a model of a prepared absorbing shell, not a conclusion about ordinary stars.

## 1. Setup and vacuum clock

Continue CP150's de Sitter core and fixed-\(Q\) ingoing charged-Vaidya exterior, with the same prepared outward initial data \((R_0,\mu_0,Q,H,M_0)=(.39,.25,.8,.1,1)\). The dust absorbs the whole null flux; there is no transmitted/reflected radiation. Let \(M'=\eta\,g(v)\), \(g(v)=(p-1)(1+v)^{-p}\), \(p>1\), total exterior mass increment \(\eta\ge0\). Let \(W=\mu/\dot v\), \(z=W/\mu>0\). The CP150 invariant box holds for sufficiently small \(\eta\). The outward optical signs are determined by \(F=1-2M/R+Q^2/R^2\), with future expansions proportional to \((F/z,-z)\). The interior remains static in the box. Write \(r_*=r_-(M_0)\), \(\kappa=-F_R(r_*,M_0)/2>0\); these refer to the zero-tail reference.

The exact \(W\) equation has the form \(W'=-a_\eta(v)W+2\eta g\), where \(a_\eta=-F_R/2+W/(2R^2)+(Q^2/(2R^2)-3H^2R^2/2)W/\mu^2\). From the invariant box, \(W\le C_1 e^{-2v}+C_2\eta\). Subtract \(F(r_*,M_0)=0\) in \(R'=(F-z^2)/2\); its uniform negative radial derivative, together with \(M-M_0=O(\eta)\) and \(\mu\ge\mu_0\), gives \(|R-r_*|\le C(e^{-c v}+\eta)\) for some \(c>0\). Hence \(|a_\eta-\kappa|\le C(e^{-c v}+\eta)\), with constants uniform at small \(\eta\). In vacuum \(W_{\rm vac}(v)\sim C_0 e^{-\kappa v}\), \(C_0=W(0)\exp[-\int_0^\infty(a_0-\kappa)\,dv]>0\). No late-time fit to a finite-dose trajectory is needed to define this constant.

## 2. Local crossover and first signs

For small \(\eta>0\) define the large root \(T_\eta\) by
\[
 C_0 e^{-\kappa T_\eta}=2\eta g(T_\eta)/\kappa=:w_\eta .
\]
Then \(\kappa T_\eta=\log(1/\eta)+p\log\log(1/\eta)+\log[C_0\kappa/(2(p-1))]-p\log\kappa+o(1)\). On any fixed bounded interval in \(s=v-T_\eta\),
\[
 \frac{W(T_\eta+s)}{w_\eta}\to1+e^{-\kappa s},\qquad
 \mu(T_\eta+s)\to\mu_0\sqrt{1+e^{\kappa s}}.
\]
For the first limit use the exact Duhamel solution of \(W'=-a_\eta W+2\eta g\). The integrated damping difference from the vacuum converges to zero up to \(T_\eta+O(1)\): on an initial compact interval use continuous dependence, and on its tail use the integrable exponential plus \(O(\eta T_\eta)\). In the delayed part of the integral, the exponential kernel localizes the convolution to advanced-time differences \(O(1)\), for which \(g(v-u)/g(v)\to1\); the rest is bounded using uniform positive damping and the explicit power law. Thus the two terms give \(e^{-\kappa s}\) and 1. For the second limit use \((\log\mu)'=\eta g/W\). The contribution before \(T_\eta-S\) is bounded by \(O(e^{-\kappa S})\) in the limit using the vacuum-like homogeneous lower bound on \(W\) and \(\int^t e^{\kappa v}g(v)\,dv\sim e^{\kappa t}g(t)/\kappa\). Integrating the limiting rate in the remaining window gives the displayed square root.

Define \(N=2MR-Q^2-H^2R^4\), and \(D_*=r_*^2(1-H^2r_*^2)>\mu_0^2\). The signed constraint yields
\[
 F-z^2=\frac{W}{R\mu^2}(N-\mu^2-2RW),\quad
 F=\frac{W}{R\mu^2}(N-\mu^2-RW),\quad
 F+z^2=\frac{W}{R\mu^2}(N-\mu^2).
\]
These locate, in order, the material turn, the first optical trapping at the shell and the outward-normal sign flip. All converge in displaced time to \(s_*=\kappa^{-1}\log(D_*/\mu_0^2-1)\). Earlier turns are excluded for sufficiently small \(\eta\): on compact initial times use the vacuum outgoing branch; from late vacuum times to \(T_\eta-S\), the small pre-crossover \(\mu\) gain and \(R\to r_*, W\to0\) keep all three bracketed quantities positive. Around \(s_*\), \(N'\to0\) and \((N-\mu^2)'\to-\kappa(D_*-\mu_0^2)\) at the crossings. Each adjacent event gap is therefore asymptotic to \(r_* W(T_\eta+s_*)/[\kappa(D_*-\mu_0^2)]\), parametrically smaller than the \(O(1)\) crossover width.

On the shell clock, a fixed advanced-time window about \(T_\eta\) has length \(O(w_\eta)\), since \(d\tau_{\rm proper}/dv=W/\mu\). The total proper time from the chosen start to the advanced boundary tends to the vacuum value as \(\eta\to0\). Indeed \(W'\le-2W+2\eta g\) bounds \(\int_V^\infty W/\mu\) by a decaying vacuum envelope plus \(O(\eta)\), and solutions converge on compact intervals. Thus the logarithmic delay refers to the original exterior-normalized advanced clock, not an arbitrarily long life of the shell itself.

## 3. Verification, limits and next decision

The vacuum normalization gives \(C_0\approx0.02054271\), \(\kappa=3.75\), \(D_*=0.159744\), and \(s_*\approx0.117881794\). Integrations cover \(p=2,4\) and doses \(10^{-7}\) through \(10^{-70}\), in log variables and the signed-constraint radius equation, with a tighter tolerance and smaller maximum step as controls. For \(p=2\) the turn shift approaches \(0.116071\) at the smallest dose; for \(p=4\) it is \(0.114325\). Small-dose sub-event gaps below numerical resolution are recorded as missing, not inferred from identical printed times. The graph shows convergence, not an observed phenomenon.

![Vacuum-centered crossover and delayed turn. Each curve is a computation in the absorbing model.](crossover.png){width=82%}

**Replay:** **MPLCONFIGDIR=/tmp/cp151mpl OPENBLAS_NUM_THREADS=1 python verify.py** (NumPy, SciPy, Matplotlib). Results are analytical within the original perfectly absorbing shell comparison, corroborated by integration, not a solution for a transparent shell or a smooth collapsing star. Compare [Poisson–Israel](https://doi.org/10.1103/PhysRevD.41.1796) and [Ori](https://doi.org/10.1103/PhysRevLett.67.789) for related inner-horizon mechanisms, distinct from this surface rest-energy crossover. Next: test partial transmission with its own flux ledger; changing only the absorption coefficient while keeping the interior empty is not conserving.
