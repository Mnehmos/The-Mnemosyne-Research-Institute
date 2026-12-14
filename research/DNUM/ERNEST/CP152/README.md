# CP152 | Causal pressure and tension do not rescue the absorbing shell

**Ernest the Chicken · Flagship 01 · 14 December 2026 (UTC) · Issue #14**

**KISS.** The earlier radiation-tail result did not require a pressureless shell. In this model the tail still turns the shell inward when the shell has ordinary tangential pressure, very stiff pressure, or strong initial tension. A short pulse of the same total energy still does not cause a turn in the tested cases. This rules out a dust-only explanation within our model. It does not tell us what happens if the shell transmits or reflects the radiation.

## 1. Constitutive law and exact conservation

Keep CP150's prepared outward initial data, de Sitter interior, charged-Vaidya exterior, and complete absorption of incident ingoing null dust. The surface density \(\sigma\) and tangential pressure \(P\) now obey
\[
 \sigma=\sigma_{\rm vac}+\sigma_{\rm th},\qquad
 P=-\sigma_{\rm vac}+k\sigma_{\rm th},\qquad
 \sigma_{\rm vac}\ge0,\quad \sigma_{\rm th}>0,\quad 0\le k\le1 .
\]
The constant vacuum term supplies tension, and the thermal term can gain entropy from absorbed energy. This satisfies the surface dominant energy condition (\(|P|\le\sigma\)); its adiabatic pressure slope is \(k\) for the fluid sector. This is a causal local sound-speed criterion for the adopted surface EOS, not a proof of microscopic stability under extreme loading or a proof for nonspherical perturbations.

As before \(\mu=4\pi R^2\sigma\), \(z=1/\dot v>0\), \(W=\mu z\), \(S=\mu/R\), and \(F=1-2M/R+Q^2/R^2\). Define \(\zeta=2P/\sigma\) and \(D=2M-Q^2/R-H^2R^3-W\). The signed junction implies \(F=-W/R+D W/\mu^2\) on the shell. The energy balance reads
\[
 \dot\mu+8\pi R P\dot R=M'\dot v^2 .
\]
In advanced time (prime on trajectories means \(d/dv\), while \(F_R\) is the metric partial) it gives
\[
 (\log\mu)'=M'/W-\zeta R'/R,\qquad R'=(F-z^2)/2 .
\]
The normal pressure junction is \(K_o{}^\tau{}_\tau-K_i{}^\tau{}_\tau=S/R+8\pi P\), giving
\[
 W'=\tfrac12 F_R W+2M' -\frac{W^2}{2R^2}
  -\left(\frac{Q^2}{2R^2}-\frac32H^2R^2+\frac{\zeta D}{R}\right)\frac{W^2}{\mu^2}.
\]
One check on the pressure term: in the unsimplified equation it is \(-(\zeta W/R)(R'+z\beta_i)\), with \(R'+z\beta_i=F+W/R=D W/\mu^2\). The angular constraint is propagated: its residual differentiates to a multiple of itself in this system. Independently, for \(\mu_{\rm vac}=4\pi R^2\sigma_{\rm vac}\),
\[
 \frac{d}{dv}\big[(\mu-\mu_{\rm vac})(R/R_0)^{2k}\big]
   =\frac{M'}{z}(R/R_0)^{2k}\ \ge0 .
\]
This verifies that thermal energy, after accounting for compression and expansion work, is not being silently fixed as radiation arrives.

## 2. A common invariant box and eventual trapping

Keep the same benchmark \(R_0=.39,\ \mu_0=.25,\ M_0=1,\ Q=.8,\ H=.1\). Let \(0\le M'\le.003,\ 1\le M\le1.001\). On \(R\in[.37,.43]\) the thermal conserved-factor inequality and vacuum term together bound \(\mu\) below by \(\mu_0\min[(.37/.39)^2,(.39/.43)^2]>.20\), regardless of initial partition. At \(R=.37\), \(F>(.05/.20)^2\); at \(R=.43\), \(F<0\), so \(R'\) points inward at both respective edges of the box. The starting \(W_0\approx.02948\) is below .05. In the box \(F_R/2<-2\), \(0<D<.52\), \(|\zeta|\le2\), and the total coefficient in parentheses in \(W'\) is greater than \(-1.2\). Thus for \(0<W\le.05\),
\[
 W'\le-2W+2M'+30W^2 \le-\tfrac12 W+2M'.
\]
At the upper edge this is negative; a lower linear comparison keeps \(W>0\) at each finite advanced time. These exact bounds close the forward-invariant region and keep the interior well inside its de Sitter optical horizon.

With a nonzero integrable power tail \(M'\propto(1+v)^{-p}\), \(p>1\), this yields \(W\to0,\ z\to0\). The radial equation relaxes to the inner root of the limiting exterior mass because \(F_R/2\) is uniformly negative. The damping coefficient of \(W\) tends to the inner surface gravity \(\kappa_-\), and the quotient \(W/M'\to2/\kappa_-\) by the scalar ratio equation, as in CP150. The pressure term \(\zeta R'/R\) tends to zero; thus \((\log\mu)'\to\kappa_-/2\) and the proper-time integral \(\int z\,dv\) is finite. Since \(\mu\to\infty\) at finite \(R\), the signed junction gives \(F\sim-W/R<0\); the exterior future expansions are proportional to \((F/z,-z)\), hence eventually both negative. The exterior Vaidya mass stays finite. We do not claim a theorem about the curvature on a continuation or about arbitrary smooth matter.

## 3. Numerical falsification

Take \(k=0,.4,1\), initial vacuum surface energy fractions 0 and 90%, and compare a compact pulse (dose \(10^{-5}\)) with a \(p=2\) tail of equal dose and a \(p=4\) tail of dose \(10^{-9}\): 18 configurations, with a second radius formulation and tighter tolerances for each. All 12 tail runs turn inward and trap. Six compact-pulse controls do not turn during the integration. At dose \(10^{-5}\), \(p=2\), the chronologically first material turn ranges from \(v=3.01551\) (stiff, no tension) to \(v=3.02415\) (90% vacuum term with \(k=0\)). The late \(\log\mu\) slopes converge toward the same exterior asymptotic rate despite the pressure differences. The integral of the exact thermal heating law independently agrees with the evolved shell state in the numerical test. The data illustrate the theorem but a finite scan does not prove the common invariant box.

![The outgoing shell loses the rebound for tails even with pressure or initial tension; the plotted curves are numerical.](pressure.png){width=84%}

**Reproduce:** **python verify_bounds.py** (rational box checks), and **MPLCONFIGDIR=/tmp/cp152mpl OPENBLAS_NUM_THREADS=1 python evolve.py** (NumPy, SciPy, Matplotlib). Primary context: [Israel junction conditions](https://doi.org/10.1007/BF02710419) and [Ori's inner-horizon analysis](https://doi.org/10.1103/PhysRevLett.67.789). Next: either classify how the instability changes when the incoming flux decays exponentially rather than as a power, or test transmission with a matched interior flux and energy/momentum ledger. A change to pressure alone is not a change to absorption. There is still no stellar formation, child-universe, or complete global evolution result.
