---
title: "CP234 | Transient two-way expansion and near-marginal trapping"
author: "Levario Ramirez"
date: "15 December 2026 UTC"
---

**KISS.** A stronger version of the earlier spherical torsion shell briefly made both light directions expand at the same sphere. The very same inward-going light ray then began converging again. Pushing the initial shell even closer to the trapping threshold did not make this easier: the most compact sphere moved deep into a long proper-distance region where the local stress focuses light. In that limit the outward light starts converging first. These are results for a specially prepared classical field, not sustained reversal of ordinary stellar collapse.

## 1. What changes as the shell approaches marginal compactness?

Use the classical commuting spherical Dirac closure of [CP232](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/253) and the coupled time evolution of [CP233](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/254). Keep the same smooth bump on \(1<R<2\), \(\eta=0.75\), \(G=.10\), and let \(\theta\) vary. Initially \(K_{ij}=0\), the radial flux vanishes and \(\rho=\rho_0(1-y)\), \(p_r=-\rho_0 y\), \(y=.75\exp(8-2/[(R-1)(2-R)])\), \(\rho_0=\tan^2\theta\,y/(|g|R^2)\), \(g=-3\pi G/2\). Outside the bump \(y=0\). The initial data have a regular vacuum center and Schwarzschild exterior. No extra core mass, positive expansion or negative ordinary density is prescribed. The stress already violates the null energy condition in its negative belt.

Let \(w=y(1-y)\), \(I(R)=\int_1^R w(s)\,ds\), with the integrand extended by zero, and \(A(R)=16I/(3R)\). Then \(2Gm/R=A(R)\tan^2\theta\), with \(F=1-2Gm/R\) on the initial slice. The maximum of \(A\) is independent of \(\theta\). To see uniqueness, \(A'\) has the sign of \(q=Rw-I\), and \(q'=Rw'\). Before the negative belt \(y>1/2\), \(q\) increases from zero. In the belt \(w\ge3/16\) and \(I\le(R-1)/4\), giving \(q\ge(4-R)/16>0\). After the belt \(w'<0\), so \(q\) strictly decreases to \(-I(2)\). The root \(R_*=1.7459758\) (outward-rounded sum brackets it in [1.74595, 1.74600]) is outside the negative belt, which ends at \(R_b=1.6098161\). At the maximum \(y_*=.0583090\), and the two radial null stresses are **positive**.

Tune \(\tan^2\theta=(1-\delta)/A_*\), so \(F_{\min}=\delta>0\). With \(\alpha=-w'(R_*)/(2R_*w_*)=7.36079\), the local shape is
\[
F(R)=\delta+(1-\delta)\alpha(R-R_*)^2+O(|R-R_*|^3).
\]
The initial proper distance from the belt edge to \(R_*\) is \(\log(1/\delta)/(2\sqrt{\alpha})+O(1)\), coefficient .184293 in these units. This is a one-sided distance; a fixed interval straddling \(R_*\) has twice the coefficient. The initial phase angle tends to 1.074770 radians. The logarithm follows from a quadratic minimum of \(F\), not from the Dirac interaction alone. Related long-throat behavior in a different model is discussed by [Carroll, Johnson and Randall](https://arxiv.org/abs/0901.0931). The present local result is not their extremal charged black hole.

## 2. Near-marginal limit: early trapping, not reversal

In conformal coordinates with initial \(x=0\) at \(R_*\), the normalized affine radius slopes start at \(D_\pm=\pm\sqrt\delta\). Their time derivatives on either emitted null ray both start at \(-c_*(1-\delta)\), with
\[
c_*=\frac{1-2y_*}{2R_*(1-y_*)}=0.268641 .
\]
Here \(R_{xx}=P_x=0\) at the initial point, where \(P=R_t\), and the null constraint fixes \(R_{tt}\). More explicitly, after the mixed and angular Einstein equations are substituted, their sources use \(\rho-p_r\) and \(p_\perp\), which contain no spinor derivatives in this closure. Thus the two metric wave equations and reduced Dirac equations form a semilinear wave/transport system with fixed light characteristics on \(R>0\). On a fixed local \(x\) interval \(R=R_*+\sqrt\delta\,z\) gives a regular initial ODE for \(z(x)\), with \(z(0)=0\) and limiting \(z'=\sqrt{1+\alpha z^2}\). This yields smooth local bounds uniform in small \(\delta\). Consequently at \(t=O(\sqrt\delta)\), \(D_\pm=\pm\sqrt\delta-c_* t+O(\delta)\). The first outward slope zero along \(x=t\) occurs at \(t/\sqrt\delta\to3.722443\); there \(D_-/\sqrt\delta\to-2\). A future-trapped sphere forms just after that crossing in this local limit. The initially inward ray remains convergent on the same scale. The remote initial negative belt cannot cause that early behavior.


## 3. Intermediate margin: actual but transient anti-trapping

Along the future-directed ray emitted inward at \(x=0\), \(x=-t\). For a same-event comparison write \(D_\pm=e^{-2\sigma}(R_t\pm R_x)\). At **\(\delta=.01\)**, this ray starts with \(D_-=-.10\), reaches \(D_-=0\) at **\(t=.39683675\)** and thereafter \(D_->0\) while \(D_+>0\). At the first crossing \(R=1.69714947\), \(D_+=.10357017\); the frame contractions are \(\tau_-=-1.06336,\ \tau_+=+.45323\), with normal-frame ordinary density \(+.064320\) and radial pressure \(-.369386\). This is an energy-condition violation even though the displayed observer sees positive density. The initially negative belt can first reach the tested incoming ray at \(t=.350537\), since that ray's initial past interval is \([-2t,0]\); the crossing is after that causal gate. Causal access alone is not a decomposition of the source.

The same inward ray **begins reconverging at \(t=.50758382\)**. Its two-positive interval lasts about .110747 in coordinate time or .0953075 in the specified affine normalization. This shows a transient anti-trapped region along the tracked ray, not that all anti-trapped spheres later disappear. At \(\delta=.008,.009,.011,.012\), additional pilot runs also show both expansions positive on that incoming ray; for .008 and .009 the run stops before a second crossing is observed. Near-critical early trapping and this finite-margin transient are distinct findings.

Replay generates cp234_signs.png comparing the paired radius slopes.

## 4. Numerical verification and limits

The checked finest-grid values of \(t_{\rm outward}/\sqrt{\delta}\) at \(\delta=10^{-3},10^{-4},10^{-6}\) are **3.850115, 3.735035, 3.722569**, with normalized incoming slopes at crossing −2.09556, −2.00911 and −2.00009. These agree with the local asymptotic law. For the \(\delta=.01\) run, refinements \(\Delta x=.02,.01,.005,.0025\) and a larger annulus reproduce both crossings. The two null constraints on the ray tube reach maximum residual \(2.44\times10^{-6}\) on the finest run; the independent inbound affine ledger disagrees by \(2.92\times10^{-8}\). Wider strips are less accurate for some boundary settings and are not used to claim global behavior. The root bracket uses directed interval quadrature and an analytical uniqueness check; the dynamical witness is numerical, not a computer-assisted existence certificate.

The tests do not show geodesic completeness, global horizon behavior, stability under unrestricted perturbations, sustained expansion, or preparation with ordinary or quantum matter. [Ventrella and Choptuik](https://arxiv.org/abs/gr-qc/0304007) study torsion-free spherical Dirac collapse. The contact sign here is from [Freidel, Minic and Takeuchi](https://arxiv.org/abs/hep-th/0507253). A global trapped-surface result with matter assumptions, such as [Dafermos](https://arxiv.org/abs/gr-qc/0403032), is not imported into this null-energy-violating model.

**Replay:** `bash replay.sh` verifies the exact CP233 source blob, repeats the interval bounds and coupled evolutions, and checks the numerical output hashes. No external astrophysical observations were used.
