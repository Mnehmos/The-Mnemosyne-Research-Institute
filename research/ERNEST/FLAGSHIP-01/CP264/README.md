---
title: "The long untrapped corridor does not keep inward focusing weak"
subtitle: "Flagship 01 · CP264 · An exact affine timing test"
author: "Levario Ramirez"
date: "December 16, 2026"
---

**Plain language.** In the smooth dust control, an inward light ray starts almost stationary and remains locally untrapped until it reaches the center. But it quickly builds up inward speed. A late pulse would have to undo that accumulated focusing, not just the tiny initial deficit. In our exact comparison, a short pulse placed very near the center becomes even less effective because the shrinking sphere gives the pulse less leverage. This tests a timing shortcut, not whether real exotic matter can reverse collapse.

### 1. Follow both radial directions along the inward ray

Work in the unchanged homogeneous core of [CP263](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/284), with \(G=c_{\rm light}=1\), \(a(\eta)=A\cos^2(\eta/2)\), launch \(\eta_0=c_0\epsilon\), \(a_0=a(\eta_0)\), and \(\chi=\pi/2-\eta-(d-c_0)\epsilon\). Here \(d>c_0/2>0\), and \(d\) exceeds the core-edge label as specified in CP263. Stop before the regular-center caustic at \(\eta_c=\pi/2-(d-c_0)\epsilon\). Set \(R=a\sin\chi\) and \(\rho=3A/(8\pi a^3)\).

Let \(n=(a_0/a)(u-s)\) be the affine inward null tangent, normalized by the launch dust observer, with \(d\lambda=a^2d\eta/a_0\). Normalize the oppositely directed companion \(l=(a/a_0)(u+s)\) by \(l\cdot n=-2\). It is parallel transported along \(n\) (normalization, nullness and radiality force its derivative to vanish). This is a slope evaluated at the same events, not the evolution of a separately launched outgoing ray. The values are
\[
D=-n(R)=\frac{a_0}{a}[\tan(\eta/2)\sin\chi+\cos\chi],\qquad
U=l(R)=\frac{a}{a_0}[-\tan(\eta/2)\sin\chi+\cos\chi].
\]
Radial null focusing and the mixed spherical Einstein equation give
\[
\frac{dD}{d\lambda}=\frac{3AR}{2a^3}(a_0/a)^2,\qquad
\frac{dU}{d\lambda}=\frac{AR}{2a^3}.
\]
Thus the inward deficit **increases at least three times as fast** as the positive outward slope in this fixed normalization. Both local directions retain their launch signs. Integration gives \(U(\eta)-U(\eta_0)=(A/2a_0)(\cos\chi-\cos\chi_0)\). In the limiting core (\(\epsilon\to0\) at fixed \(\eta\)),
\[
D_0(\eta)=\sec^2(\eta/2)\tan(\eta/2)(1+2\cos\eta),\qquad U_0(\eta)=\tfrac12\sin\eta.
\]
In particular \(D_0(0.4)=0.5998005\), and the limiting deficit at the caustic is \(2\), not zero. Near launch, at \(s=\eta-\eta_0\), \(D=(d+c_0/2)\epsilon+\tfrac32 s+O((\epsilon+s)^3)\). You do not get the small launch deficit for the full local window.

### 2. A sharp cap under explicitly stated comparison assumptions

Take any alternative spherical solution and compare one incoming affine ledger with the reference. Match the initial normalized deficit; let \(q_D=D'\) be the dust focusing density and \(q=4\pi\widehat R\widehat T_{nn}\) the **actual** focusing density (including its own radius and affine normalization). On a common affinely normalized pre-caustic interval, assume \(q=q_D\) before \(\lambda_d\), and \(q_D-q\leq\beta q_D\) between \(\lambda_d\) and \(\lambda_e\). Then at any \(\lambda\) in that interval,
\[
\widehat D(\lambda)\ge D(\lambda)-\beta[D(\lambda)-D(\lambda_d)].
\]
The right side cannot reach zero anywhere in the window unless
\[
\beta\ge\beta_{\min}=\frac{D(\lambda_e)}{D(\lambda_e)-D(\lambda_d)}.
\]
This follows since \(D\) increases: the fraction is smallest at the end of the window. The bound is sharp as an inequality for an allowed integrand, not as a claim about a realizable source. A cap only on local stress cannot be substituted for a cap on the radius-weighted affine ledger. A model that changes the earlier history or normalization must recompute the ledger. On the dust limit a window from conformal \(\eta=.35\) to .40 requires \(\beta\ge8.007815\); from .75 to .80 requires \(16.359240\). At \(\beta=2\) with deadline .40, the permissible start in this comparison is no later than \(\eta\simeq0.199938\). A cap of two means at best the total focusing density is minus the reference density over the pulse, not merely a 2% effect.

### 3. A distinct near-center penalty

In a terminal conformal window of width \(w\) before the reference caustic, \(R\) vanishes linearly and \(dD/d\eta=(3Aa_0/2a^2)\sin\chi\) does too. Consequently \(D_c-D(\eta_c-w) \sim (3Aa_0/4a_c^2)w^2\), where \(a_c=a(\eta_c)\), while \(D_c=a_0/a_c\). Even as an optimistic bound evaluated at the terminal limit,
\[
\beta_{\min}\sim \frac{4a_c}{3A}\,w^{-2},
\]
rather than the inverse-width cost at a fixed noncentral delay. As \(\epsilon\to0\) the coefficient is \(2/3\), or \(A^2/24\) in inverse squared affine width. The terminal point is a caustic, not a place to continue this spherical congruence through \(R=0\).

**Verification and scope.** The replay compares both slopes with independently integrated radial Hessian ledgers in 99 windows, verifies 297 cap/deadline comparisons and tests 12 terminal-width cases. Null focusing signs and the dust comparator are exact. No stress was inserted in an evolution calculation; no actual zero crossing, bounce, stability or sustained expansion is established. Next, a physically specified matter model must either beat this ledger in a pulse or change its earlier evolution, while also keeping its outgoing slope positive.

**References.** [Oppenheimer & Snyder (1939)](https://doi.org/10.1103/PhysRev.56.455), collapse benchmark; [Hayward (1996)](https://arxiv.org/abs/gr-qc/9408002), spherical mass and trapping. This comparator is classical reasoning and does not assume a quantum inequality.
