---
title: "Ernest Flagship 01 · CP056"
subtitle: "Exact spherical constraints and a strong-curvature stress gate"
---

**Result.** A fixed spherical matter profile can lose its two-way light-defocusing stress as curvature increases. The exact initial-slice condition identifies when this happens. Ordinary ingoing scalar-plus-spinor data showed no simultaneous defocusing in the tested core even at high compactness; a separately prepared spinor still gave local defocusing elsewhere. No time evolution or collapse reversal is established.

## 1. Solve the exact constraints before evolving

Use spherical polar-areal coordinates, $u=1/a$, $f=u^2$, and geometrized mass $\mu=r(1-f)/2$. For the regular massive Dirac singlet and massless scalar, the orthonormal mass density, radial pressure, and flux have the form
\[
 \rho=fD+uQ,\qquad P_r=fD,\qquad J=fJ_0.
\]
Here $D,Q,J_0$ are fixed when specifying the canonical profiles $g,h,\Phi=\phi_r,\Pi=a\phi_t/\alpha$. Their explicit definitions and the independent stress reconstruction are in DERIVATION.md. The polar-areal mass, lapse, and flux equations are
\[
 rf'=1-f-8\pi G r^2(fD+\sqrt f Q),\qquad
 (\log\alpha)'=\frac{1-f}{2rf}+4\pi G rD,\qquad
 \mu_t=-4\pi G r^2\alpha uJ .
\]
The derivative of the coordinate light speed $v=\alpha u$ has no explicit profile-derivative contribution from $D$: $v'/\alpha=(1-f)/(ru)-4\pi G rQ$. The scalar and Dirac radial matter symbols have speeds $\pm v$ on each regular metric; this check does not certify the full nonlinear evolution problem.

## 2. A chart barrier, not a theorem against horizons

For bounded canonical profiles the right side of the mass equation is $+1$ at $f=0$. A regular solution starting at $f(0)=1$ cannot reach its first zero while integrating radially outward. For $L=\sup 8\pi G r^2 D_+$ and $N=\sup 8\pi G r^2 Q_+$, comparison gives the positive lower bound
\[
 u\ge\frac{2}{\sqrt{N^2+4(1+L)}+N}.
\]
The restriction matters: fixed bounded *physical* scalar momentum does not imply fixed bounded canonical $\Pi$. A momentarily time-symmetric positive uniform-density core with $\phi_r=0$ has $f=1-8\pi G\rho r^2/3$ and reaches a regular maximum of areal radius at $f=0$. Its canonical momentum diverges there, and the two initial expansions vanish. This is a countercheck against turning the canonical-data barrier into a physical no-horizon claim.

For Gaussian canonical scalar momentum the separate integrating-factor solution reproduced the solver to $2.2\times10^{-10}$ at tested radii. At strength $\eta=1000$, $f_{\min}=0.00135731$, close to the analytic barrier 0.00135730.

## 3. Exact local criterion and tests

At a point with $\rho\ge0$, both radial null projections are negative exactly when
\[
 d=-D>2|J_0|,\quad Q>0,\qquad
 \frac{Q}{2(d-|J_0|)}<u\le\frac Qd .
\]
The lower cutoff is the important part: decreasing $u$ can turn defocusing off without lowering the local density through zero. At $r=0.75$ in an analytic prepared control, the lower cutoff was 0.58229. The larger null projection changed from $-0.02330$ at $u=0.83902$ to $+0.006508$ at $u=0.13428$; density stayed positive at that point. This is an exact fixed-profile test, not a claim about profiles that react dynamically.

Across 40 main and 25 refined solves, the ordinary ingoing-shell plus initially low positive-frequency spinor comparator gave no sampled two-way negative point in the tested core $0.05\le r\le2$. At the strongest refined setting $f_{\min}=0.00011048$ somewhere on the slice. The deliberately seeded coherent packet still gave negative core radial projections at several strengths, away from the most compact radius; the strongest versions also showed a negative-density band and are not examples of globally positive-density matter. The analytic sign control is explicitly prepared, not a natural excitation mechanism. Before curvature and the small far-radius taper, the ordinary spinor's input spectrum is positive; no corresponding curved-spectrum assertion is made.

Two independent radial formulations agreed to better than $10^{-6}$ overall. Reconstructed Hilbert stresses matched their explicit forms and the tangent-linear mass evolution matched the independently evaluated flux to scale-relative error below $10^{-5}$ on the fine propagation tests. Because polar-areal initial expansions are simply $\theta_\pm=\pm2u/r$, none of these initial data demonstrate anti-trapping.

## Reproduce and continue

Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0. Set OPENBLAS_NUM_THREADS=1; run constraints.py with controls, scan, and refine, then fixed_radius.py and flux_control.py. The failed direct-lapse and noisy centered checks are retained. The minimal spherical singlet is a torsion-free comparator; no spin-induced Einstein–Cartan reversal or collapse evolution was tested. Next: build constraint data in a slice that does not exclude marginal surfaces by construction. Primary context: [Ventrella–Choptuik](https://arxiv.org/html/gr-qc/0304007v2) and [Finster–Smoller–Yau](https://arxiv.org/abs/gr-qc/9801079). Related to [Issue 14](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/issues/14).
