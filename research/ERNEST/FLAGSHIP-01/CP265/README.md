---
title: "Turning inward light requires a compatible mass budget"
subtitle: "Flagship 01 · CP265 · A finite-pulse compactness test"
author: "Levario Ramirez"
date: "December 16, 2026"
---

**Plain language.** In spherical gravity, stopping inward light while outgoing light is still expanding means the sphere has reached a precise mass-to-radius threshold. A finite pulse cannot keep the sphere shrinking arbitrarily far and then stop it instantly. Near the center of our dust reference, that creates a second obstacle beyond the optical focusing cost: under the specified pulse cap, the required mass increase can be many times the tiny mass initially enclosed. This is a necessary test, not a proposed way to add mass or reverse collapse.

### 1. Optical and mass balances are not independent

Use \(G=c=1\), incoming radial affine \(n\) and parallel-transported outgoing companion \(l\) with \(n\cdot l=-2\). Let \(D=-n(R)\), \(V=l(R)\), \(F=1-2m/R=VD\), where \(m\) is the Misner–Sharp mass. The optical and mixed radial Einstein equations are
\[
D'=4\pi R T_{nn},\qquad
V'=-2m/R^2+4\pi R T_{ln},\qquad R'=-D .
\]
Here prime is differentiation along \(n\). Differentiating \(m=R(1-VD)/2\) gives the exact mass flux
\[
m'=-2\pi R^2(D T_{ln}+V T_{nn}).
\]
This is the spherical quasi-local energy balance in the chosen null gauge, not coordinate matter influx or ADM mass. The mixed component is essential away from the zero. At a first strict inward opening with \(D=0,V>0,D'<0\), necessarily \(m=R/2\) and \(m'>0\). More generally, an interval with both slopes positive immediately after the zero has \(m>R/2\), while \(R\) increases along the ray. Thus a nonincreasing mass after the zero excludes entry into such an interval even if the first derivative of \(D\) vanishes at onset. If \(T_{ln}\ge0\) up to the turn, the positive mass supply is bounded above by \(\frac12\int RV(-D')\,d\lambda\); negative \(T_{nn}\) alone is not a quantitative mass budget.

### 2. A finite-cap lower bound on mass gain

Assume \(D_i>0,V>0\) initially at radius \(R_i\), and a first inward zero with outgoing slope still positive after duration \(T\). On this final interval assume it is entirely defocusing and has a cap on radius-weighted focusing, i.e. \(0\le-D'\le Q\). Let \(F_i=1-2m_i/R_i>0\). Then \(T\ge D_i/Q\), and at intermediate times
\[
\max(D_i-Qs,0) \le D(s)\le\min[D_i,Q(T-s)] .
\]
In particular the sphere can lose at most \(D_iT-D_i^2/(2Q)\) of areal radius before the turn. The mass increment therefore obeys
\[
\boxed{\ \ m_*-m_i \ \ge\ \tfrac12\big[R_iF_i-D_iT+D_i^2/(2Q)\big]\ \ } .
\]
The positive term would be missed by just searching for a suitably small stopping radius. The two radius bounds are sharp as envelopes for slope functions, not proven attainable by a physical stress; the lower one is an infimum for a strict first zero exactly at \(T\), because it can already reach zero sooner. This test does not assume \(\rho\ge0\) supplies \(T_{ln}\ge0\), and does not apply unchanged across a part of the pulse that increases \(D\). If the right side is nonpositive, the inequality is not an integrated mass-gain obstruction. The instantaneous condition of section 1 still applies to a strict crossing.

### 3. Near-center comparison with the exact dust core

Use the starting point of a CP263/264 reference dust ray, with terminal conformal width \(w=\eta_c-\eta_i\), \(a(\eta)=A\cos^2(\eta/2)\), \(a_c=a(\eta_c)>0\), and dust launch normalization \(a_0\). Only start data and a reference deadline are copied. The alternative solution must satisfy the comparison conditions but need not follow the dust path afterward. The dust scalings are
\[
R_i=a_c w+O(Aw^2),\quad m_i=(A/2)w^3+O(Aw^5),\quad
D_i=a_0/a_c+O(w^2),\quad L_D=(a_c^2/a_0)w+O(Aw^2).
\]
\(L_D\) is the remaining **reference affine duration** before the center. Require \(T\le L_D\) and cap \(Q=\alpha D_i/L_D\), with fixed finite \(\alpha\ge1\). Then
\[
m_*-m_i\ge \frac{a_c}{4\alpha}w+O(Aw^2),\qquad
\liminf_{w\to0} w^2\,\frac{m_*-m_i}{m_i}\ge\frac{a_c}{2A\alpha}.
\]
Here the first bound means the exact right side of section 2 is bounded below by \(a_c w/(4\alpha)-O(Aw^2)\), not that the mass increment has a two-term expansion. In the near-equatorial launch limit \(a_c/A\to1/2\), the relative coefficient is \(1/(4\alpha)\). The absolute required mass tends to zero; its ratio to the small enclosed mass diverges. A matched, uniformly small **fractional** mass correction cannot meet this cap near the center. Separately, at any such zero the orthonormal angular sectional curvature equals \((1-F)/R_*^2=1/R_*^2\). A family of turns at radii tending to zero cannot stay uniformly bounded in that curvature component.

**Checks.** The replay cross-checks both algebraic mass formulas and bounded radius envelopes, verifies direct dust mass derivatives against flux components at 24 starts, and compares 96 finite-width/cap combinations with the asymptotic prediction. No stress layer was evolved or prescribed as physical matter. Changing early evolution, allowing an uncapped spike, or extending the deadline invalidates this particular near-center estimate. The required next test is of an explicit causal matter model and both null slopes in the coupled geometry.

**Primary sources.** [Hayward, unified first law](https://arxiv.org/abs/gr-qc/9710089), [Hayward, spherical gravitational energy](https://arxiv.org/abs/gr-qc/9408002), and [CP264 affine comparator](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/285). Classical spherical identities are established; the finite-cap combination above is the scoped research result.
