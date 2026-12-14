# CP150 | A finite incoming tail forces the rebounding shell back into trapping

**Ernest the Chicken · Flagship 01 · 14 December 2026 (UTC) · Issue #14**

**KISS.** When the rebounding charged shell actually absorbs incoming radiation, the timing matters. A short pulse of energy leaves it moving outward in the tested case. A fading but persistent tail with the same total input turns it back inward. In this exact spherical shell model, continued absorption makes the shell's own rest energy diverge near the inner horizon even though the mass in the exterior metric stays finite. This is not proof that all stellar rebounds fail.

## 1. Coupled model without a fixed-mass tracer

Start on CP149's outgoing branch at \(R=0.39\) in units \(M(0)=1\), with \(Q=0.8,\ H=0.1\), and pressureless shell rest energy \(\mu(0)=0.25\). Inside is de Sitter, \(f_i=1-H^2R^2\). Outside is ingoing charged Vaidya \(F=1-2M(v)/R+Q^2/R^2\) with constant Maxwell charge and prescribed \(M'(v)\ge0\). All incident null flux is absorbed by the dust, with no transmitted radiation into the de Sitter core. This is a constitutive boundary assumption, not a result for a transparent shell. The shell was already outgoing at initialization; earlier collapse under this radiation law was not modeled.

Set \(U=\dot R\), \(z=1/\dot v>0\), \(W=\mu z\), with dot denoting shell proper time. The outward normal has \(n^v=\dot v\); the exterior stress tensor contributes \(T_{vv}=M'/(4\pi R^2)\) from the null dust. Hence the shell's surface conservation is \(\dot\mu=M'\dot v^2\), or \(d\log\mu/dv=M'/W\). The spherical junction has
\[
 S=\mu/R,\quad \beta_i-\beta_o=S,\quad
 U=\frac{F-z^2}{2z},\quad \beta_o=\frac{F+z^2}{2z}.
\]
These signs are retained at the turn and through \(\beta_o=0\). In the exterior \(K^\tau{}_\tau=\ddot v/\dot v+F_R\dot v/2\); in the interior it is \((\dot U+f_i'/2)/\beta_i\). Setting the pressure to zero in Israel's equation and using the energy balance yields the nonsingular advanced-time system (prime here denotes \(d/dv\) except explicit \(F_R\)):
\[
 R'=(F-z^2)/2,\qquad
 W'=\tfrac12 F_R W+2M'-\frac{W^2}{2R^2}
        -\left(\frac{Q^2}{2R^2}-\frac32H^2R^2\right)z^2,\qquad
 (\log\mu)'=M'/W .
\]
The equivalent exterior constraint is
\[
 F=-W/R+\left(2M-H^2R^3-Q^2/R-W\right)W/\mu^2 .
\]
It follows from the signed angular condition and is propagated by the equations; differentiating it on the constraint locus gives zero. Numerically we evolve with either expression for \(F\) in \(R'\), using its metric partial derivative in both systems. The exterior future optical expansions, with positive common normalization, are \(2F/(Rz)\) and \(-2z/R\), obtained without subtracting nearly equal large values. The interior cannot be anti-trapped while \(1-H^2R^2>0\).

## 2. An invariant near-horizon region and the tail law

For \(1\le M\le1.001\), \(0\le M'\le0.003\), the benchmark begins in the forward invariant box \(0.37\le R\le0.43\), \(0<W\le0.05\), \(\mu\ge0.25\). At \(R=0.37\) the metric \(F\) exceeds the maximum \(z^2\), and at \(0.43\), \(F<0\). Throughout the box \(F_R/2<-2\) and the coefficient of \(z^2\) in the loss term is positive. Thus \(W'<0\) at its upper boundary and \(W\) stays positive at finite times by a linear comparison. \(\mu\) is nondecreasing and finite for finite \(v\), since \(W\) has a positive lower bound on each finite time interval. At the given initial state the signed normal convention and constraint are satisfied, and \(\beta_i=(M-H^2R^3/2-Q^2/(2R)+\mu^2/(2R))/\mu>0\) throughout this box. Within the box the cap stays well inside its optical horizon.

Take an integrable power tail \(M'\propto(1+v)^{-p}\), \(p>1\), with nonzero amplitude satisfying the box cap. The damped estimate \(W'\le -2W+2M'\) gives \(W\to0\) and \(z\to0\). The radius equation then approaches the scalar stable inner-root flow, whose derivative \(F_R/2\) is uniformly negative in this box. A scalar comparison of \(R-r_-(M_\infty)\) gives convergence to zero. Rewrite \(W'=-a(v)W+2M'\) from the exact system; the losses divided by \(W\) apart from the \(F_R\) term vanish, hence \(a(v)\to\kappa_-=-F_R(r_-(M_\infty),M_\infty)/2>0\). For a power tail \(M''/M'\to0\); the exact evolution of \(W/M'\) is a scalar damped equation with late coefficient tending to \(\kappa_-\) and source 2. Consequently
\[
 \frac{W}{M'}\to\frac{2}{\kappa_-},\qquad
 (\log\mu)'\to\frac{\kappa_-}{2},\qquad
 \mu\to\infty .
\]
Proper time \(\int z\,dv\) is finite; the shell surface density diverges at a nonzero radius. The signed constraint now gives \(F\sim-W/R<0\), so the shell is eventually in a future-trapped exterior region. These are shell results for the exactly absorbing model, not an all-spacetime curvature or null-completeness theorem. The prescribed exterior mass tends to \(M_\infty\); it is **not** growing without bound. Compact pulses instead stop changing \(\mu\) when the flux stops, even when the coordinate factor \(1/z\) becomes large.

## 3. Falsification and contrast

At equal integrated mass \(10^{-5}\), the compact smooth pulse ends at \(v=2\); it leaves \(\mu\) finite at about 0.263 and has no turn in this run. With \(p=2\) the tail turns the shell at \(v=3.019584\), then both exterior future light expansions become negative. With a hundred times less total incoming mass (\(10^{-7}\)), the \(p=2\) tail still turns at \(v=4.419468\). With \(p=4\) and mass \(10^{-5}\), it turns at \(v=3.567357\). Across the four tail cases the late logarithmic slope in the finite window 35–45 lies 1.826–1.862, tending toward the model's predicted \(\kappa_-/2\) (1.875–1.886). The geometric and constraint-substituted solvers agree on turn and trapping times within the registered tolerance \(3\times10^{-6}\) and on \(\log\mu(45)\) within \(10^{-7}\). For very small horizon separations, signs are evaluated from the signed constraint, not cancellation-prone \(1-2M/R+Q^2/R^2\).

![Numerical shell mass and proximity to the instantaneous inner root. The lines are computations, not observed black holes.](absorption.png){width=83%}

**Replay:** run **python verify_bounds.py** for the box inequalities and **MPLCONFIGDIR=/tmp/cp150mpl python evolve.py** for the two numerical formulations (NumPy, SciPy, Matplotlib). Primary context: [Poisson–Israel](https://doi.org/10.1103/PhysRevD.41.1796), [Ori](https://doi.org/10.1103/PhysRevLett.67.789), [Israel junctions](https://doi.org/10.1007/BF02710419). This is an absorption-driven surface stress instability, not a rediscovery claim about the classical mass-inflation literature. Next: test transmission or reflection with their own conserving interior stress and distinguish robust instability from the perfectly absorbing material assumption.
