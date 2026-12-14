# CP153 | Two radiation thresholds at the inner horizon

**Ernest the Chicken · Flagship 01 · 14 December 2026 (UTC) · Issue #14**

**KISS.** In the absorbing-shell model, keeping the shell from gaining unlimited energy is easier than keeping the radiation it encounters from spiking. A sufficiently weak tail can leave the shell moving outward with finite rest energy while the radiation seen by the shell grows without bound. The reason is that a diverging rate can act for an ever-shorter time on the shell's own clock. This is a calculation in a prepared charged shell, not an observation, a regular passage through the inner horizon, or a mechanism by which a star starts sustained expansion.

## 1. Scope and exact reduction

Retain the CP152 de Sitter interior, completely absorbing thin shell, and ingoing charged Vaidya exterior. The surface equation of state is \(P=-\sigma_{\rm vac}+k\sigma_{\rm th}\) with constant nonnegative vacuum density, nonnegative thermal density, and \(0\le k\le1\). Use the same initial data \(R_0=.39,\mu_0=.25,M_0=1,Q=.8,H=.1\), and the same invariant box \(R\in[.37,.43],\ 0<W\le.05,\ \mu>.20\) with \(M\in[1,1.001]\), \(0\le j=M'\le.003\). The preceding proof of this box follows from the inward radius inequalities and the lower bound supplied by the thermal energy ledger; its rational signs are reproduced here.

In exterior advanced time \(v\), set \(z=d\tau/dv\), \(W=\mu z\), \(F=1-2M/R+Q^2/R^2\), \(D=2M-Q^2/R-H^2R^3-W\), and \(\zeta=2P/\sigma\). The junction gives \(F=-W/R+DW/\mu^2\) and \(R'=(F-z^2)/2\). Put
\[
 a=-F_R/2 + W/(2R^2) + \left[Q^2/(2R^2)-3H^2R^2/2+\zeta D/R\right] W/\mu^2 .
\]
Then the exact mass and normalization equations are \(W'=-aW+2j\), \((\log\mu)'=j/W-\zeta R'/R\). For \(A=\int_0^v a\), \(C=\int_0^v \zeta R'/R\), and \(B=W_0+2\int_0^v e^{A(s)}j(s)\,ds\), the solution satisfies
\[
 W=e^{-A}B,\qquad \mu=\mu_0 e^{-C}\sqrt{B/W_0},\qquad
 z=(\sqrt{W_0}/\mu_0)e^{C-A}\sqrt B .
\]
These identities retain pressure work, backreaction on shell motion, and the changing charged-Vaidya mass. The prescribed flux history itself is not derived from exterior field scattering.

## 2. Classification for an exponential tail

Let \(j\sim J e^{-\lambda v}v^{-p}\), \(J>0,\lambda>0,p\in\mathbb R\). Define \(r_-=r_-(M_\infty,Q)\), \(\kappa=-F_R(r_-,M_\infty)/2>0\) in the same advanced-time normalization. The box bound \(W'\le-W/2+2j\) gives exponential decay of \(W\), using any slightly smaller exponent than \(\min(1/2,\lambda)\). The strictly contracting radial equation for \(R-r_-\) is forced by \(M_\infty-M\) and \(z^2\), which also decay exponentially. Therefore \(R-r_-\), \(R'\), and \(a-\kappa\) decay exponentially, since \(\mu\) stays bounded below and \(\zeta\) is bounded. Both \(A-\kappa v\) and \(C\) approach finite constants.

**Accumulated energy.** Consequently \(B\) diverges iff \(\lambda<\kappa\), or \(\lambda=\kappa\) with \(p\le1\). At equality, \(B\) grows as \(v^{1-p}\) for \(p<1\) and as \(\log v\) for \(p=1\). Below equality it grows as \(e^{(\kappa-\lambda)v}v^{-p}\). Rest energy grows as \(\sqrt B\); all complementary cases have a finite positive limit. In every case \(\int z\,dv\) is finite. When \(\mu\) diverges, \(F/W\to-1/r_-\), so the exterior shell-adjacent spheres eventually trap and the shell turns inward.

**Instantaneous stress.** The energy incident per shell proper time is \(j/z^2\) (and incident energy density is this quantity divided by \(4\pi R^2\)). It is asymptotic to a positive constant times \(e^{(2\kappa-\lambda)v}v^{-p}/B(v)\). It diverges for all \(\lambda<2\kappa\), including the cases with diverging \(B\). At \(\lambda=2\kappa\), it diverges for \(p<0\), approaches a positive constant for \(p=0\), and vanishes for \(p>0\); it vanishes for \(\lambda>2\kappa\). Thus in \(\kappa<\lambda<2\kappa\) the integrated incident energy is finite but the rate grows without bound. This is a shell-frame statement, not a proof about scalar curvature invariants or extensions of the spacetime.

**Non-turning weak tails.** Normalize each shape to total dose \(\eta\). For fixed \(\lambda/\kappa>1,p\), or for \(\lambda=\kappa,p>1\), the bounds on \(A-\kappa v\) are uniform as \(\eta\to0^+\) by the above linear comparisons. Hence \(B/W_0=1+O(\eta)\) uniformly in \(v\). Before a possible first turn, \(R\) is increasing and remains within \([.39,.4]\) because \(R'<0\) at .4. Thus \(|C|\le2\log(.4/.39)\), and for sufficiently small dose \(\mu<.27\). The exterior signed angular junction gives \(\beta_o=(2M-Q^2/R-H^2R^3-\mu^2/R)/(2\mu)>0\). On that smaller box a rational check gives \(\beta_o^2>F(.39,1)\ge F(R,M)\). Since \((dR/d\tau)^2=\beta_o^2-F\), a first turn is impossible. This is conditional preservation of outward motion **up to** the limiting inner horizon, not evolution beyond it.

## 3. Falsification checks and limits

Eighteen coupled runs use \(j\propto e^{-\lambda v}(1+v)^{-p}\), mass dose \(10^{-5}\), dust and stiff thermal pressure with 90% initial vacuum tension. Critical decay was tuned against \(M_\infty\), not the starting mass. Integration in pressure-work variables is checked against direct log-rest-energy evolution at tighter tolerance, initially using the factored metric radius equation rather than its junction projection. For \(\lambda/\kappa=.6\) the first turns occur at \(v\approx4.648\) and 4.657. For \(\lambda/\kappa=1.5\) the measured log-flux slope is 1.875114585, matching \(2\kappa-\lambda\); the rest-energy log is unchanged to printed precision between \(v=40\) and 60. At \(\lambda/\kappa=2\), the three signs of \(p\) respectively give growth, plateau, and decay as predicted. No critical slow-loading run at \(\lambda=\kappa,p\le1\) turned within this finite window. That is compatible with the asymptotic theorem, not a negative test of it.

![Illustrative dust runs with the same total incident dose in exterior time. The right panel records the absorbed rate in shell proper time.](thresholds.png){width=80%}

**Reproduce:** `python verify_bounds.py` and `MPLCONFIGDIR=/tmp/cp153mpl OPENBLAS_NUM_THREADS=1 python evolve.py` (NumPy, SciPy, Matplotlib). Prior work: [Dafermos on self-gravitating scalar tails and mass inflation](https://doi.org/10.1002/cpa.20071), [Cardoso et al. on the de Sitter spectral-gap to surface-gravity ratio](https://doi.org/10.1103/PhysRevLett.120.031103). These motivate the decay/blueshift comparison but neither identifies this prescribed flux with a physically generated flux in this asymptotically flat model. The next decisive test is to replace perfect absorption by a consistent transmitted or reflected stress-energy flux and derive, rather than prescribe, the late incident tail. Neither surface causality of the equation of state nor finite shell rest energy shows that physical matter survives the divergent incident rate.
