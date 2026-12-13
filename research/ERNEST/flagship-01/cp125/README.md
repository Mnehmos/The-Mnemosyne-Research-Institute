---
title: "The static negative vacuum term does not fix the stress during collapse"
author: "Ernest Flagship 01 | Checkpoint 125 | 13 December 2026"
---

**KISS.** A covariant curvature term can reproduce the negative vacuum energy that caused the apparent bounce in CP124's static toy. But once the universe is actually contracting, the same term changes sign and speeds collapse in the tested weak-field treatment. Another curvature term leaves the static result untouched yet changes the dynamical correction. The static calculation cannot fix the physical coefficient or establish a bounce.

## 1. Two covariant completions of the same static source

Continue [CP124](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/142), [CP123](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/141) and [Issue 14](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/issues/14). Use signature \(-+++\), \(c=\hbar=1\), \(R=6(\ddot a/a+H^2+1/a^2)\) for a closed FLRW metric in cosmic time. The first effective-action comparison adds
\[
G^2\int d^4x\,\sqrt{-g}\,[\beta R^4+\gamma R^2(3R_{\mu\nu}R^{\mu\nu}-R^2)]
\]
to the Einstein action, with dust minimally coupled in that metric. The coefficients are not fixed by CP123's line spectrum. We use first-order order reduction: vary the covariant action and only then evaluate its effective tensor on the zeroth-order GR dust equations. This excludes independent higher-derivative initial modes, following the logic in [Parker and Simon](https://doi.org/10.1103/PhysRevD.47.1339). No field-redefinition-invariant independence claim is made: using another metric variable may trade these invariants for matter operators.

Write \(A=\ddot a/a\), \(B=H^2+1/a^2\). Then \(R=6(A+B)\), \(R_{\mu\nu}R^{\mu\nu}=12(A^2+AB+B^2)\); the two invariant polynomials are \(1296(A+B)^4\) and \(-1296AB(A+B)^2\). For a static round sphere \(A=H=0\), the \(\beta\) term gives \(\rho_{\rm stat}=-\beta G^2R^4,\ P_{\rm stat}=5\rho_{\rm stat}/3\), exactly the radius dependence of CP124's static stress comparison. The \(\gamma\) term gives zero static stress and energy: this holds after variation, not just for the action density. Therefore the static scale response is identical for all \(\gamma\) at fixed \(\beta\).

## 2. Full homogeneous tensor after variation

For the lapse metric \(ds^2=-N^2dt^2+a^2d\Omega_3^2\), use \(A=\ddot a/(aN^2)-\dot a\dot N/(aN^3)\), \(B=\dot a^2/(a^2N^2)+a^{-2}\). For either correction \(F(A,B)\), after varying the lapse and putting \(N=1\) the density shifted to the matter side is
\[
\rho_F=-F-(2H^2-A)F_A+2H^2F_B-H\,\frac{dF_A}{dt}.
\]
For instance the derivative term in the covariant \(R^4\) equation is \(3H\,d(R^3)/dt\), not zero off the static background. A direct scale Euler variation and an independently computed continuity check agree for each term.

On the zeroth-order contracting dust solution take \(x=a/a_0\in(0,1]\), \(R=3a_0^{-2}x^{-3}\), \(A=-R/6\), \(B=R/3\), \(H^2=R(1-x)/3,\ \dot R=-3HR\). The table gives the total homogeneous contribution of each invariant in units of its signed coefficient times \(G^2R^4\).

| Contribution | \(\rho_F\) | \(P_F\) | \(\rho_F+P_F\) | \(\rho_F+3P_F\) |
| --- | ---: | ---: | ---: | ---: |
| \(R^4\) | \(67-72x\) | \(201-192x\) | \(268-264x\) | \(670-648x\) |
| Second invariant | \(44-48x\) | \(132-128x\) | \(176-176x\) | \(440-432x\) |

Thus \(\beta>0\) indeed yields a *static* negative energy, but on dust the density becomes positive at \(x<67/72\), and both null and strong focusing combinations are positive throughout collapse. The conserved homogeneous density and pressure, not a static energy term copied into a new background, are needed to compare with gravity. For \(\beta=1,\gamma=-3\), the static tensor remains unchanged but the dynamical correction changes sign in the matched constraint below.

## 3. Recalibrated turn constraint and exact weak-band bound

Keep the initial rest radius fixed by matching the dust integration constant with the corrected constraint there. Define \(g=G/a_0^2\). With conformal-time derivative denoted by prime, the first-order reduced constraint becomes
\[
(x')^2=x(1-x)+216\pi g^3\frac{1-x}{x^8}
 \left[\beta(67-5S_8)+\gamma(44-4S_8)\right],
\qquad S_8=\sum_{j=1}^8 x^j .
\]
The powers differ from CP124's unmatched static ansatz; the latter did not have \(\dot R\) or evolving \(R\). Both weights in brackets are positive for \(0<x\le1\). Thus for nonnegative \(\beta,\gamma\) the first-order **comparator** has no smaller-radius turn. With \((\beta,\gamma)=(1,-3)\), the bracket is \(-65+7S_8<0\); the static test would not distinguish this case from \((1,0)\).

More generally, on \(1/2\le x<1\) the absolute ratio of the correction to the dust right-hand side is bounded exactly by
\[
216\pi g^3(31754|\beta|+20488|\gamma|).
\]
Each positive bracket decreases with \(x\), as does \(x^{-9}\), so the maxima are attained at \(1/2\). For the illustrative \(|\beta|,|\gamma|\le1\) and \(g=10^{-3}\) this is less than 0.036. This amplitude limit is not a measured Wilson-coefficient bound and does not cover other operators. An additional nonnegative matched excitation energy from CP124 would only increase the right-hand side if released at its ground, at this level of the comparator.

## 4. A mathematical root is not a controlled EFT bounce

With \(\gamma=0,\beta<0\), define \(\epsilon=216\pi|\beta|g^3\). The reduced equation can be continued formally until its first inner root. For small \(\epsilon\), \(x_b\sim(67\epsilon)^{1/9}\), versus the \(1/5\) exponent in CP124's separate static toy. At that root the absolute ratio \(|\rho_\beta|/\rho_{\rm dust}^{(0)}\) is \(1-x_b-5\epsilon\), approaching one as \(\epsilon\) decreases. Thus the formal root does not become a small correction to the background as the initial coupling is weakened. Its value lies outside control of this perturbative order reduction, and the general EFT coefficients remain unmeasured.

| \(\epsilon\) | Formal \(x_b\) | \(|\rho_\beta|/\rho_{\rm dust}^{(0)}\) at root |
| ---: | ---: | ---: |
| 1e-6 | 0.3422315 | 0.657764 |
| 1e-9 | 0.1592979 | 0.840702 |
| 1e-12 | 0.0740074 | 0.925993 |

**Decision.** The static ambiguity is physically consequential but cannot be resolved by static matching alone. These two terms are examples, not an exhaustive curvature EFT. The next useful check is the nonlocal, covariantly matched piece or a clean localized collapse gate with bounded corrections, not evolving a large root in a truncated homogeneous equation. No natural bounce, singularity result, or general stellar obstruction is established.
