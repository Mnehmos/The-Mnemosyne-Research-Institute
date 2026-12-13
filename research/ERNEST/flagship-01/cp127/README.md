---
title: "A Pauli limit for the first local expansion, with every angular mode allowed"
author: "Ernest Flagship 01 | Checkpoint 127 | 13 December 2026"
---

**KISS.** Adding more fermion angular modes does not let a small sphere turn outward for free. The Pauli principle fixes a maximum local stress contribution in this model, and the first two-way expansion needs more than that below a calculable radius. Above that radius the local test alone is not enough. I found a pointwise state that can pass it, without showing that a star can prepare or sustain that state.

## 1. Test the joint contact conditions, not pressure or flux alone

Continue [CP126](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/144) and [Issue 14](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/issues/14). At a regular interior first zero of the ingoing expansion on an outward-increasing areal slice, that checkpoint gives
\[
 q=(8\pi G r^2)^{-1},\quad \rho+j=q,\quad -(p+j)>q
\]
for transversal onset. Use \(j>0\) for outward flux. Let \(X=\rho_f+j_f\) and \(Y=-(p_f+j_f)\) denote the fermion contributions. Allow additional nonnegative **rest dust** which adds to \(\rho\), not to \(p,j\); the joint pointwise gate is \(X\le q<Y\). No other matter is included.

To characterize a candidate sector, take free Dirac positive-frequency particles only in an inertial slice comparator, with \(|\mathbf p|\le\Lambda\), normal ordering, mass \(m\), and \(N\) independent equal species. At the reference point every admissible one-particle density satisfies \(0\le \gamma\le I\) by the canonical anticommutators. This holds for non-Gaussian states for the quadratic stress too. There is no restriction to low orbital angular momentum, Slater states or spherical occupations in the upper bound. Excluding states in this superset excludes the corresponding locally modeled spherical sector; finding a pointwise witness does **not** make it a spherical state. Positive frequency and the momentum cut are fixed in this inertial frame, not defined by an arbitrary collapsing metric. The curved spin connection, negative frequencies/antiparticles, axial contact, and gravitating mass profile are not included. The classical spherical model of [Finster, Smoller and Yau](https://arxiv.org/abs/gr-qc/9801079) is background, not the source used here.

## 2. A finite-rank calculation with an exact continuum measure

Set \(\Lambda=1\) for the dimensionless calculation. With \(E_p=\sqrt{|\mathbf p|^2+m^2}\), the point detector uses three linear maps \(V_0,V_E,V_z\) from the positive-energy one-particle Hilbert space to four spinor components: integrate the spinor amplitude against respectively \(1,E_p,p_z\), with measure \(d^3p/(2\pi)^3\). A detector at a different point inserts a unitary translation phase and leaves the spectrum unchanged. The positive spin projector is
\[
 P_+(\mathbf p)=\tfrac12[I+(\boldsymbol\alpha\cdot\mathbf p+\beta m)/E_p].
\]
For \(\mathrm{Sym}(A)=(A+A^\dagger)/2\), the one-particle operators for density, radial pressure and flux are
\[
 K_\rho=\mathrm{Sym}(V_0^\dagger V_E),\quad
 K_p=\mathrm{Sym}(V_0^\dagger\alpha_z V_z),\quad
 K_j=\tfrac12\mathrm{Sym}[V_0^\dagger(V_z+\alpha_z V_E)] .
\]
These follow from the free symmetric Dirac tensor with positive-energy phases and external unit-normalized spinors. The traces against \(\gamma\) give the expectations. This is finite-rank, not a discrete momentum approximation: the \(12\times12\) Gram is \(\int f_a f_b P_+\,d^3p/(2\pi)^3\) for \(f=(1,E,p_z)\), and its positive square root represents the maps on the common nonzero subspace. Angular quadrature is exact for the contributing polynomial moments.

The relaxed maximum of \(Y\) is the sum of the positive eigenvalues of \(K_Y=-K_p-K_j\), attained by filling that eigenspace. The maximum subject to \(X\le Y\) is the infimum over \(t\ge0\) of the positive spectral trace of \(K_Y+t(K_Y-K_X)\), where \(K_X=K_\rho+K_j\). This follows from convex duality in the finite-rank contraction space; there is a strictly feasible \(\gamma\) for the tested cases. Any feasible \(\gamma\) supplies a primal check. A trial \(t\ge0\) already provides an upper bound independently of optimality.

## 3. Exact massless threshold and massive comparison

In the massless problem let \(a=1/(6\pi^2), b=1/(8\pi^2), c=1/(10\pi^2)\) be the integrals of \(1,|\mathbf p|,|\mathbf p|^2\) on the unit momentum ball. In the two \(\alpha_z\) sectors \(s=\pm1\), each spin degeneracy is two. Write \(w=(s+1/2)V_z+(s/2)V_E\) in the sector. The operator for \(Y\) is the negative symmetric rank-two product of \(V_0\) and \(w\). The positive eigenvalue per spin is \((\|V_0\|\|w\|-\langle V_0,w\rangle)/2\). The Gram values \(\|V_0\|^2=a/2\) and \((\|w\|^2,\langle V_0,w\rangle)=(3c/4,b/2)\) or \((c/12,-b/6)\) give
\[
Y_*=\frac{1/(3\sqrt{10})-1/24}{\pi^2},\qquad
X_*=\frac{1/8-2/(9\sqrt{10})}{\pi^2}<Y_* .
\]
The \(X_*\) formula is the expectation in the same filled positive eigenspace: in each sector its normalized occupied vector is proportional to \(\widehat V_0-\widehat w\), so the mixed product with the \(X\)-vector is \((\langle V_0,x\rangle-\|V_0\|\langle w,x\rangle/\|w\|)/2\), then sum over spin. Thus the relaxed maximum meets the joint condition and is sharp for the massless pointwise model with rest dust. The maximizing state needs inward flux: direct values \((\rho_f,p_f,j_f)=(0.01266515,0.00066165,-0.00712013)\) per species in units of \(\Lambda^4\); it does not use negative radial pressure. For admissible \(q\) between \(X_*\) and \(Y_*\), positive rest dust can match \(q\) while \(Y_*>q\); scale the contraction for smaller \(q\). This establishes only an algebraic possibility, with no center-to-exterior mass matching.

Restoring units, with \(\zeta=NG\Lambda^2\), a necessary massless condition is \(r\Lambda>2.482076/\sqrt{\zeta}\). At \(\zeta=.01\) this means \(r\Lambda>24.82076\). It is a radius-dependent exclusion, not the all-radius low-angular-mode theorem of CP073.

| \(m/\Lambda\) | Relaxed \(Y_{\max}/(N\Lambda^4)\) | Joint supremum / \(N\Lambda^4\) | Lower threshold for \(r\Lambda\sqrt{\zeta}\) |
| ---: | ---: | ---: | ---: |
| 0 | .00645847 | .00645847 | 2.48208 |
| .25 | .00653097 | .00653097 | 2.46826 |
| .50 | .00673603 | .00665531 | 2.44510 |
| 1 | .00726916 | .00620024 | 2.53324 |
| 2 | .00800343 | .00448726 | 2.97776 |
| 5 | .00870181 | .00210323 | 4.34947 |

Massive results are numerical with radial refinement (orders 16/32/64) and primal and dual comparison; no interval error certificate or uniform mass scan is claimed. The difference between the last two maxima matters: at high mass the bare pressure-flux maximum looks more favorable but the density-flux requirement cuts it sharply. When the supremum is attained at \(X=Y\), it represents the limiting threshold and not a transversal witness.

**Decision.** At a small sphere a weak positive-band gas cannot supply the required local birth stress, even allowing all angular modes and arbitrary occupations. The larger-radius pointwise exception shifts the useful work to actual spherical localization, interior and exterior mass, semiclassical stress noise, and spontaneous preparation. Neither this model screen nor its exception proves a collapse history, physical onset, or sustained expansion.
