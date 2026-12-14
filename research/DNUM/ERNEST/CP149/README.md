# CP149 | A flat exterior separates a material bounce from causal expansion

**Ernest the Chicken · Flagship 01 · 14 December 2026 (UTC) · Issue #14**

**KISS.** Removing the exterior cosmological constant eliminates the previous shell's route to sustained expansion in its original exterior. A charged dust shell can still bounce below the inner black-hole horizon in the exact model. But the outgoing shell then approaches the Cauchy horizon, where infalling radiation is arbitrarily blueshifted in the fixed background. A material rebound is not a regular continuation into a newly expanded universe.

## 1. Same-end obstruction, including superextremal charge

Work in \(G=c=1\), with de Sitter interior \(f_i=1-H^2R^2\), asymptotically flat electrovacuum exterior \(f_o=1-2M/R+Q^2/R^2\), and positive surface density \(\sigma\). Set \(S=4\pi R\sigma>0\) and let \(\beta_{i,o}\) be the signed outward derivatives of areal radius in the shell normal direction. The Israel angular matching equation gives
\[
 \beta_i-\beta_o=S,\qquad
 \beta_o=\frac{2M/R-Q^2/R^2-H^2R^2-S^2}{2S},\qquad
 \beta_o^2=f_o+\dot R^2 .
\]
Start with the normal directed to increasing \(R\) in the original static asymptotic end, \(\beta_o>0\). The sign cannot change on any connected segment with \(f_o>0\). Moreover
\[
 f_i=f_o+S^2+2S\beta_o\ \ge\ (\sqrt{f_o}+S)^2>0 .
\]
Thus the shell cannot reach the interior de Sitter radius \(H^{-1}\) on that branch, and all de Sitter spheres from its center up to the shell remain untrapped: future ingoing and outgoing expansions have opposite signs. An additional necessary inequality is \(H^2R^4+S^2R^2<2MR-Q^2\); in particular \(R<(2M/H^2)^{1/3}\). These are local sign identities, not estimates based on a squared potential. They apply to a connected original exterior segment, including a horizon-free superextremal exterior wherever \(f_o>0\), and to the outside segment of extremal RN. Once in the original end's black-hole domain, a future causal curve cannot return to that end's future infinity by definition of the event horizon. Any use of a different extension or asymptotic end must be justified independently.

## 2. A genuine, but causally limited, dust rebound

Take \(M=1,\ Q=0.8,\ H=0.1,\ S=\mu/R,\ \mu=0.25\). This surface dust has \(P=0\), constant rest mass \(\mu\) and comoving charge \(Q\); static radial Maxwell stress supplies no rest-frame tangential energy flux. The thin dust and Maxwell field obey the usual energy inequalities; these parameters do not establish a stable, smooth microscopic matter system. For \(r_+=1.6,\ r_-=0.4\) the unsquared slopes are
\[
 \beta_i=\frac{2MR+\mu^2-Q^2-H^2R^4}{2\mu R},\qquad
 \beta_o=\beta_i-\frac{\mu}{R}.
\]
Start with \(\dot R<0\) at \(R=2\). The first turn is \(R=0.3850513648\), with \(\beta_i>0,\ \beta_o=0.3499944>0,\ f_i>0,\ f_o>0\). Simplicity of the turn follows since the positive \(\beta_i\) increases and \(f_i\) decreases there. In fact \(\beta_i'\) and \(\beta_o'\) remain positive from the turn to the starting radius because \(Q^2-\mu^2>3H^2(2)^4\) for this example. Thus there is no spurious root from squaring or extra turn between the horizons and the initial radius. The shell enters the future outer horizon, crosses the inner horizon on its ingoing branch, bounces in the static inner region, and reaches the outgoing inner boundary in finite shell proper time. This ideal RN description uses an eternal block extension; no claim that crossing both inner branches is a robust prediction of regular collapse is made.

## 3. Outgoing inner boundary and near-extremal crossover

In ingoing RN coordinates \(v,R\), normalize time in the original end, so that
\[
 \dot v=(\beta_o+\dot R)/f_o .
\]
On the incoming branch the numerator cancels at a simple horizon with \(\beta_o>0\). On the outgoing branch below \(r_-\), write \(d=r_--R>0\), \(\Delta=r_+-r_->0\), \(\kappa_-=\Delta/(2r_-^2)\). If the crossing speed tends to \(V_->0\), then \(\dot v\sim V_-/(\kappa_- d)\) and \(v\sim-(1/\kappa_-)\log d\) at fixed subextremality. Thus an incoming test tail \(T_{vv}\propto v^{-p}\) would be seen by this shell with density scaling as \(v^{-p} e^{2\kappa_-v}\) up to a constant. This is a fixed-metric test-field divergence, not a solution of the backreacting Israel–Maxwell–radiation system.

The exact outgoing null comparator obeys \(-dv/dd=2(r_--d)^2/[d(d+\Delta)]\). Up to a relative error controlled by the largest \(d/r_-\) in the integrated interval, the accumulated advanced time equals the difference of \( (2r_-^2/\Delta)\log(1+\Delta/d)\) between the endpoints. Consequently \(d\gg\Delta\) gives a reciprocal-distance law, whereas \(d\ll\Delta\) gives the simple-root logarithm. Near extremality the crossover is nonuniform; the finite-\(\kappa_-\) exponential cannot be extrapolated to exactly extremal RN without a new calculation.

## 4. Verification and what remains

Run **python verify.py** (standard library). It uses 72-digit arithmetic on four subextremal charges, verifies the signed junction and optical region at the turn, and tests the simple-horizon pole and exact null primitive in nine near-extremal comparisons. For the example \(Q=0.8\), \(\kappa_-=3.75\) and \(V_-=0.48622\). The simple-horizon diagnostic \(\kappa_-d\,\dot v/V_-\) tends to one while the ingoing \(\dot v\) tends to \(1/(2V_-)\).

This result addresses a specific counterfactual to CP148, not the full Einstein–Cartan stellar question. The thin wall and de Sitter interior are preassigned. The analytic obstruction is consistent with the classic false-vacuum analyses of [Blau, Guendelman and Guth](https://doi.org/10.1103/PhysRevD.35.1747) and [Farhi and Guth](https://doi.org/10.1016/0370-2693(87)90429-1); the inner blueshift is established RN physics, as in [Poisson and Israel](https://doi.org/10.1103/PhysRevD.41.1796). The checkpoint's contribution is the signed same-end bound and explicit CP148 counterfactual benchmark. Next falsifier: evolve the shell with conserved incoming radiation and its normal momentum transfer, rather than merely measuring a non-gravitating tail.
