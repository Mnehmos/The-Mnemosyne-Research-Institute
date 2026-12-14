# CP148 | Conserved charge tips a thin-shell bounce into existing de Sitter expansion

**Ernest the Chicken · Flagship 01 · 14 December 2026 (UTC) · Issue #14**

**KISS.** In the exact spherical model, slightly more conserved charge can make an inward-moving shell turn around and keep expanding. Both directions of light eventually move toward larger spheres beyond the cosmological horizons. But the model already contains a positive cosmological constant on both sides. The shell crosses into an expanding region of that geometry; it does not show how ordinary stellar collapse creates a new universe. The time-reversed trajectory is already large in the past.

## 1. Exact charge perturbation and admissibility

Use the CP147 regular uncharged de Sitter interior, \(x=R/b\), \(q=Q/b\), \(m=M/b\), and \(\Lambda b^2=1/2\) on both sides. Keep the same shell constitutive law and normalization for a chosen reference gap \(\delta=1-x_0\). Compare members with different **constant** charges, \(q^2=1/2+\chi\delta^2\); this is not charging a shell in time. \(S=xu\), with \(u=4\pi b\sigma\) and \(p=4\pi bP\). Use \(p=k u+p_0-ku_0\), \(0\le k\le1\), and \(u'=-2(u+p)/x\), the surface conservation law. Equivalently \(u=u_\infty+C n^{1+k}\), where surface particle density \(n\propto x^{-2}\), \(C>0\), \(u_\infty=u_0-(u_0+p_0)/(1+k)>0\). A conserved comoving surface charge per particle specifies \(q\) in each run. The pressure relation is the surface first law \(p=n\,du/dn-u\). Here \(u+p>0\) and \(u-p=(1-k)u+(ku_0-p_0)>0\) everywhere in the orbit for sufficiently small \(\delta\); the radial EOS derivative is causal. Neither nonspherical stability nor a microphysical charged membrane follows. The Maxwell field does zero tangential energy flux work in the shell rest frame, but its contribution to the exterior mass is kept.

For \(f_i=1-x^2/6>0\) and on the positive signed exterior-normal branch at a possible turning point, the exact difference of the rest mass curves is \(m_{{\rm rest},q}(x)-m_{{\rm rest},*}(x)=\chi\delta^2/(2x)\). Restoring the exterior mass simultaneously when preparing at the old radius means subtracting the shift \(\chi\delta^2/(2x_0)\). Thus the normalized physical mass curve is
\[
 V_\chi(y)=U(y)+\frac{\chi}{2}(y-1),\qquad
 U(y)=\frac{(y-1)^2(4y-1)}{12},\quad y=\frac{1-x}{\delta},
\]
up to \(O(\sqrt\delta)\) in \(C^2\) on compact \(y>1/3\). Both stationary points retain the correct normal sign near coalescence.

## 2. Two distinct charge thresholds

The minimum and outward maximum occur at \(y_\pm=(3\pm\sqrt{1-8\chi})/4\) near the fold; the rest-mass barrier between them is \(b\delta^3(1-8\chi)^{3/2}/48\) to leading order at fixed \(\chi<1/8\) near the fold. The two extrema coalesce at \(\chi_{\rm fold}=1/8\) in the limit. But a release at the *old* radius \(y=1\) has \(V_\chi(1)=0\), and can pass the outward saddle once
\[
 \chi>\max_{1/3<y<1}\frac{(1-y)(4y-1)}6
       =\frac{3}{32}\quad (y=5/8).
\]
At equality, the unstable static solution is asymptotic, not crossed in finite time. The limits are distinct: a prepared release can cross while the stable configuration still exists. Both are finite-\(\delta\) statements only up to \(O(\sqrt\delta)\) threshold shifts, not exact equalities for arbitrary gap. The exact finite-gap threshold scans use the charge-dependent rest mass and its stationary condition, not merely fitting the limiting cubic.

## 3. Contracting initial shell; horizon-crossing solution

Example family: take \(\chi=0.20\) and \(m=2/3+\chi\delta^2/(2x_0)+0.02\delta^3\) with initially negative \(\dot R\) at \(x_0\), set by the junction constraint. This deliberately chosen initial kinetic energy and charge are not a natural stellar preparation. The mass curve admits a simple inner turning point on the static branch at \(y\simeq1.141\) by the implicit function theorem. The constrained solution bounces there and moves outward. For \(y\) from that turn to the unique exterior horizon, the limiting curve has no intervening turning point (and the strict profile transfers at sufficiently small \(\delta\)); the exterior horizon sits at \(y\simeq0.573\), with positive outward speed. The exact horizon mass curve has derivative
\[
 m_h'(x)=-\frac{(x^2-1)^2}{4x^2}-\frac{\chi\delta^2}{2x^2}<0 .
\]
It goes from positive infinity to negative infinity, so there is one horizon and \(f_o<0\) farther out. This is the cosmological horizon, not an inner horizon of a trapped stellar black hole.

To follow the unsquared junction through both horizons use signed normal slopes
\[
 \beta_i=\frac{f_i-f_o+S^2}{2S},\qquad
 \beta_o=\beta_i-S,\qquad \dot R^2=\beta_i^2-f_i=\beta_o^2-f_o .
\]
The exterior reference is \(f_o=1-2m/x+q^2/x^2-x^2/6\). For this trajectory \(\beta_i>0\) since \(f_i-f_o=2m/x-q^2/x^2>0\) along the trajectory. \(\beta_o\) may pass through zero only where permitted by \(f_o\le0\); fixing its sign throughout would discard the physical continuation. Beyond the exterior horizon \(f_o<0\) forbids a turn. Beyond \(x=\sqrt6\) the interior is on its *already defined* expanding de Sitter branch. The future optical expansions calculated in the shell frame are \(2(\dot R\pm\beta_{i,o})/R\), and are both positive locally on a given side when \(\dot R>0\) and \(f_{i,o}<0\). Neither is positive in both directions on either side at the material turning point. At large \(x\), \(\dot R/x\to\sqrt{1/6+u_\infty^2/4}\), so proper time to infinite radius diverges and the shell's own expansion is sustained. This does not prove full spacetime geodesic completeness. The autonomous reversed branch has an already large contracting shell in its past; no ordinary compact progenitor, Einstein–Cartan mechanism or baby-universe formation has been constructed.

## 4. Verification and next test

Run **python verify.py** (standard library). Fifteen 78-digit cases test exact parameter thresholds, turning point, signed junction and matter conditions on both sides of both horizons. At \(\delta=10^{-12}, k=1/2\), the exact scan gives \(0.1250004304\) (fold) and \(0.0937503228\) (release), with \(y=0.7500001230\) and \(0.6250001845\). Independent constraint evaluation gives positive \(\dot R^2=0.7492607\) at the interior horizon. Numerical samples corroborate the analytic sign proof, not full spherical hyperbolic evolution or stability to nonspherical perturbations.

Related primary work: [Israel thin-shell conditions](https://doi.org/10.1007/BF02710419), [charged shells and de Sitter cores](https://arxiv.org/abs/1209.3567), and [charged core radial stability](https://doi.org/10.1103/PhysRevD.103.104051). The charged rebound and de Sitter matching ingredients are not novel in themselves; the two coefficients concern the special near-triple-root family. Next: determine the global initial-data and causal requirements to separate this already-present cosmological branch from a genuinely newly formed expanding region. The finite shell supplies a clean false-positive control.
