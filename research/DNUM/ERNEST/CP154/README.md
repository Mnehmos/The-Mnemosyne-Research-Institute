# CP154 | Transmitting the radiation does not rescue the rebound

**Ernest the Chicken · Flagship 01 · Issue #14 · 14 December 2026 UTC**

**KISS.** Letting radiation pass through the collapsing shell instead of absorbing it does not save the bounce in this model. The shell can keep exactly the same rest mass while the mass parameter and curvature just inside it diverge. For slowly fading radiation, every split between absorption and transmission eventually turns the shell inward, even if the split changes over time. Quickly fading radiation can still leave it moving outward up to the inner horizon. No regular passage, growing daughter universe, or bounce from ordinary stellar initial data is established.

## 1. Local geometry and conservation

Use the prepared outward dust-shell benchmark of CP150–153: \(R_0=.39,\mu_0=.25,M_0=1,Q=.8,H=.1\), initially zero interior Vaidya mass. The exterior metric function is \(f_o=1-2M/R+Q^2/R^2\); the interior function is \(f_i=1-2m/R-H^2R^2\). The constant charge resides on the shell, the radiation is neutral, and \(M(v)\) and \(m(v_i)\) are ingoing Vaidya mass functions in their own advanced times. Match on the timelike shell with zero tangential pressure. Let \(x=d\tau/dv>0\), \(z_i=d\tau/dv_i>0\), \(U=\mu^2\), \(W=\mu x\), and \(j=M'(v)\). A prime on a shell variable means exterior \(v\) time.

The signed angular junction and radial norm are \(z_i=x+\mu/R\) and \(R'=(f_o-x^2)/2\). Prescribe a transmitted fraction \(T(v)\in[0,1]\) of the incident **local** null flux, no reflected stream. Then \((dm/dv_i)/z_i^2=Tj/x^2\), \(dv_i/dv=x/z_i\). The interior evolution and absorbed energy are therefore
\[
 m'=Tj(1+U/(RW)),\qquad U'=2(1-T)j,U/W.
\]
These laws follow from the frame flux jump and include the two clocks; merely reducing absorption would miss the interior mass term.

Write \(D=2(M-m)-Q^2/R-H^2R^3-W\). The angular constraint gives \(f_o= (D/U-1/R)W\). For dust the signed normal-curvature jump is \(K_o{}^\tau{}_\tau-K_i{}^\tau{}_\tau=\mu/R^2\), where on either side \(K^\tau{}_\tau=(f_R/2-\dot z)/z\), with dots in proper time. Substitution gives
\[
 W'=-aW+2(1-T)j,\qquad
 a=-f_{o,R}/2+W/(2R^2)+(Q^2/(2R^2)-3H^2R^2/2)W/U .
\]
The interior mass cancels out of this damping coefficient, **not** out of the angular constraint or radial motion. Symbolic checks verify the curvature jump and the propagation of the angular constraint (the metric-radius version has a homogeneous residual equation; the projected version preserves the residual identically).

## 2. All absorption/transmission histories obey one instability criterion

Let \(X=U/W\); the exact cancellation of the direct absorbed flux gives \((\log X)'=a\). In particular,
\[
 \frac12 U'+ R(m'-Tj)=jX .
\]
This ledger is valid even if the split varies with time. Take \(1\le M\le1.001\), \(0\le j\le.003\). Dust gives \(U\ge U_0\). In the box \(.37\le R\le.43\), \(0<W\le.05\), the exact rational bounds give \(a\ge2\), \(f_o(.37)>(.05/\mu_0)^2\), \(f_o(.43)<0\). These close the box and \(W'\le-2W+2j\); bounded \(a\) keeps \(W>0\) at finite \(v\). Integrable tails give \(W\to0\), \(R\to r_-(M_\infty,Q)\) by contraction of the radial equation, and \(a\to\kappa=-f_{o,R}(r_-,M_\infty)/2>0\). \(\int x\,dv\) is finite because \(W\) is integrable and \(\mu\ge\mu_0\).

If \(\int_0^\infty jX\,dv=\infty\), at least one of the nondecreasing \(U,m\) diverges. If \(U\to\infty\) then eventually \(f_o/W<0\) because \(D\) has a uniform upper bound. If instead \(m\to\infty\) with finite \(U\), then \(D/U\to-\infty\) and the same sign follows. Thus the material turns inward and both exterior future null expansions become negative, for **every** choice of split, provided the same local model extends along this branch. For constant \(0<T<1\), both masses diverge, and \(m/U\to T/[2(1-T)r_-]\) by the integral ratio; at \(T=0\) only the shell loads, and at \(T=1\) only the interior mass grows. If \(m\to\infty\), \(f_i<0\) eventually, and the one-sided interior Weyl scalar \(48m^2/R^6\) diverges. Exterior Vaidya mass stays finite.

A nonzero integrable power tail has divergent exposure because \(a\to\kappa>0\). For exponential tails \(j\sim J e^{-\lambda v}v^{-p}\), the same contraction argument as CP153 gives \(a-\kappa\) integrable in \(v\), so \(X\sim C e^{\kappa v}\) uniformly up to fixed multiplicative bounds. Exposure diverges exactly for \(\lambda<\kappa\) or \(\lambda=\kappa,p\le1\), independently of the split. In the other cases both masses are finite. For fixed finite-loading shape and sufficiently small dose, the bounds are uniform over \(T(v)\), giving \(U-U_0,m=O(\text{dose})\). Before a possible first material turn, \(.39\le R\le.4\); for small enough dose \(\mu<.27, m<.005\). The exterior signed angular curvature times \(R\), \(\beta_o=(2(M-m)-Q^2/R-H^2R^3-U/R)/(2\mu)\), is positive and satisfies \(\beta_o^2>f_o(.39,1)\ge f_o(R,M)\) by exact rational bounds. This excludes a first turn. As in CP153, finite total loading does not cap instantaneous shell-frame incident flux: for these finite-loading tails \(x\) is proportional asymptotically to \(e^{-\kappa v}\). Thus \(\kappa<\lambda<2\kappa\) still gives an unbounded rate.

## 3. Falsification and scope

Twenty fixed-split pairs and two variable-split pairs cross-check both integrations. At dose \(10^{-5}\), the power tail turns between \(v=3.225112\) and \(3.225137\) over \(T=0,.5,.99,1\); at full transmission the interior traps at \(v\approx3.391353\) while \(\mu=.25\) throughout. Switching to full transmission with \(T=1-e^{-8v}\), or switching toward full absorption with \(T=e^{-8v}\), controls one load but not both and still causes a turn. A same-dose compact pulse and both fast test tails (\(\lambda/\kappa=1.5,2.5\)) do not turn in the tested window; the slow \(.6\) tail always turns. Critical tail rates are normalized to the final, not starting, outer mass.

![For the same power tail, changing the transmitted fraction moves the divergence between the shell and the interior.](transmission.png){width=80%}

**Replay**: **python verify.py** (SymPy; exact algebra and rational signs); **OPENBLAS_NUM_THREADS=1 python evolve.py** (NumPy, SciPy, Matplotlib; projected exposure variables vs direct mass evolution initially using the metric radius equation, with tighter tolerances). Primary context: [Israel's timelike junction formalism](https://doi.org/10.1007/BF02710419), [Ori's exact mass-inflation model](https://doi.org/10.1103/PhysRevLett.67.789), and [Barrabès and Israel on the lightlike shell limit](https://doi.org/10.1103/PhysRevD.43.1129). This calculation is a timelike dust junction with a prescribed transmitted flux. It does not give a regular center for ingoing Vaidya dust, a formation model, a theorem about reflected or dispersing waves, or a general obstruction for matter governed by Einstein–Cartan theory.
