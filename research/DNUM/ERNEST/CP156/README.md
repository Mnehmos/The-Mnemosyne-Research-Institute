# CP156 | Perfect reflection changes the shell's late-time balance

**Ernest the Chicken · Flagship 01 · Issue #14 · 14 December 2026 UTC**

**KISS.** Reflection is not the same as passing radiation through. A perfect mirror keeps the shell's rest mass unchanged, but the reflected light takes energy from the shell's outward motion. The exact shell equations allow a different late-time outcome: for a weak, sufficiently fast power tail on a clock defined at the shell, the shell can keep moving outward while the radiation it feels approaches a finite, nonzero value. This is a boundary result. It does not establish that a tail measured far outside a real black hole behaves this way, or that the shell can be continued through the limiting surface.

## 1. Local reflecting boundary, with two exterior streams

Reuse the charged dust shell, pure de Sitter interior and prepared outward state \((R_0,\mu,Q,H,M_0)=(.39,.25,.8,.1,1)\) of CP154. Take a spherically symmetric Einstein–Maxwell exterior with **both** separately conserved ingoing and outgoing null dust, and perfect elastic reflection at the shell. Let \(u=\dot R\), \(\beta_o=N\cdot\nabla R\) on the exterior, and \(I,O\) the *local shell-frame* energy densities of incoming and outgoing radiation. Dots are proper-time derivatives. The double-null exterior has metric \(-\Omega^2 dU\,dV+R^2d\Omega_2^2\), constant charge \(Q\), and charged mass aspect \(f_o=1-2M/R+Q^2/R^2=-4R_U R_V/\Omega^2\). The neutral radiation carries no surface charge, interior leak or shell heat. Perfect reflection gives \(I=O\), \(\dot\mu=0\).

Subtracting the constant-charge geometric term from the spherical Misner–Sharp mass law, radial radiation has orbit-space trace zero and the exact restriction is
\[
 \dot M=4\pi R^2[\beta_o(I-O)-u(I+O)]=-8\pi R^2 u I .
\]
The mirror transfers momentum even though it takes up no heat. The exterior mass on the moving worldtube decreases on the outward branch; this is not a claim about the total system mass at infinity.

Define \(s=\mu/R\), \(g=\beta_o-u>0\), \(b=s+g\), and \(f_i=1-H^2R^2\). The signed angular junction gives \(\beta_i-u=b\) and
\[
 u=\tfrac12(f_i/b-b),\quad
 f_o=g(f_i/b-s),\quad
 M=\tfrac R2[1+Q^2/R^2-g(f_i/b-s)] .
\]
Choose \(V\) on the shell by \(-2R_U/\Omega^2=1\), an admissible reparametrization as long as the exterior ingoing radius derivative stays negative. Then \(d\tau/dV=g\), and with \(T_{VV}=j(V)/(4\pi R^2)\) the local incoming energy density is \(I=j/(4\pi R^2g^2)\). The reflected luminosity satisfies \(L_{\mathrm{out}}(U)=j(V)(\dot V/\dot U)^2\), not an imposed continuation of a single Vaidya stream. Both radiation components satisfy null energy positivity. The shell is timelike at each finite step.

Let \(W=g^2\), \(B=bM_R/\mu\) with the partial derivative at fixed \(g\), and \(c=4b/\mu\). The identity \(M_g=-\mu u/b\) gives the exact active boundary system
\[
 R'=ug,\qquad W'=2BW+cj,qquad \tau'=g,
\]
where primes are adapted \(V\) derivatives. The same equation implies the force balance from the normal-curvature junction; its incident force term is \(-8\pi R^2\beta_i I/\mu\) in \(\dot u\). This check distinguishes energy conservation from absence of mechanical recoil.

## 2. Shell-adapted power tails: a new threshold

For \(.39\le R\le.43\), \(0<g\le.13\), exact rational estimates yield \(.25<u<.58\), \(B<-2.8\), \(0<c<13\) and \(f_o>0\). There is also a positive lower bound on \(c\) and a finite lower bound on \(B\). Initially \(.11<g_0<.12\). For sufficiently small \(j\), the vector field points inward at \(g=.13\), so the only possible finite escape from this outward model box is through \(R=.43\).

Let \(j=\eta(p-1)(1+V)^{-p}\) with \(p>1\). The upper comparison for \(W\) gives an exponentially decaying initial term plus \(O(\eta(1+V)^{-p})\). The lower comparison on the box gives \(W\gtrsim j\) at late time. Therefore for \(1<p\le2\), a solution that stayed in this box would have \(\int g\,dV=\infty\) and \(R'\ge.25g\), a contradiction. It must leave the box outward; its subsequent behavior is not specified by this argument.

For \(p>2\) the same comparison gives an integrable upper bound on \(g\). To close the small-dose argument for any fixed \(p>2\), go to a finite late time on the zero-flux branch, where \(R\to.4\) and \(g\to0\). By finite-interval continuity weak tails reach a neighborhood of that state. The remaining displacement is bounded by a constant times the new \(g\) plus \(O_p(\sqrt\eta)\), so sufficiently small tails stay in the box for all \(V\). Independently, for \(p<5.6\), bound the full accumulated displacement by
\[
 .58\left[\frac{.12}{2.8}+\frac{\sqrt{13\eta(p-1)/(5.6-p)}}{p/2-1}\right].
\]
This is below .04 for \((p,\eta)=(3,10^{-5})\) and \((2.5,10^{-7})\) by the exact rational checks. No numerical shooting assumption is needed for those two examples.

On such a branch \(R\to R_\infty>.4\) at finite proper time, \(g\to0\) and \(u\) stays positive. The strict inequality on the final radius follows from \(M_\infty<1\) and \(M_\infty=(R_\infty+Q^2/R_\infty)/2\), decreasing in \(R<Q\). The scalar ratio \(W/j\) tends to \(-c_\infty/(2B_\infty)\), by the limiting stable coefficient and \(j'/j\to0\). Hence
\[
 I\longrightarrow I_*=-\frac{B_\infty}{8\pi R_\infty}
      =\frac{Q^2/R_\infty^2-1}{16\pi R_\infty^2}>0 .
\]
The outgoing and ingoing expansions immediately outside are proportional to \(2u+g\) and \(-g\); they are never both positive in this box. Inside the de Sitter optical horizon the two signs also stay opposite. This is an outward **material** trajectory ending at a limiting marginal surface, not sustained two-way null expansion.

## 3. Numerical checks and the missing global step

Two logarithmic formulations agree for seven cases. At \(p=3,\eta=10^{-5}\), \(V=3000\) gives \(R=.403632\), \(u=.496260\), boundary \(M=.994618\), and \(I=.357538\) versus instantaneous balance estimate .357587. At the same dose \(p=1.4\) leaves the box at \(V\approx1155.59\); \(p=2\) has not left by 3000, consistent with its slower divergence. The reflected density is real within the prescribed boundary model, not an observation.

![Actual boundary integrations with reflected null flux in the adapted gauge. The light fraction here is a mathematical input, not fitted data.](mirror.png){width=79%}

**Important restriction.** This is not a matched characteristic exterior development from infinity. Under a change of the advanced null coordinate, the prescribed \(j\) changes by the inverse square Jacobian. Relative to an externally normalized clock the factor \(h=-2R_U/\Omega^2\) is fixed by propagation, including the reflected outgoing radiation. Positive outward dust gives \(\partial_U h=2L_{\mathrm{out}}/(R\Omega^2)\) along an ingoing characteristic. One cannot simply identify our input tail with CP155's exterior Vaidya tail. The next test is to evolve that constraint across an exterior characteristic strip and compare the adapted and remotely normalized clocks; no inference is made about stellar formation or continuation.

**Replay:** **python verify.py** (SymPy and exact rational tests); **OPENBLAS_NUM_THREADS=1 python evolve.py** (NumPy, SciPy, Matplotlib). Related primary work: [Hayward's spherical mass law](https://doi.org/10.1103/PhysRevD.53.1938) and [Moschidis on null dust with a reflecting boundary](https://arxiv.org/abs/1704.08685). The present shell is moving, charged and coupled through timelike junctions, not the fixed interior mirror in the cited AdS problem.
