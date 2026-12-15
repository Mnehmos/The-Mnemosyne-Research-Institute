---
title: "Can a finite stellar pulse create a zero-frequency resonance?"
subtitle: "Flagship 01 • CP222 | Compact radial Dirac frequency mixing"
author: Levario Ramirez
date: 2026-12-15
---

## KISS summary

**A finite, localized geometry change can generate very low frequencies, but does not remove their centrifugal suppression in a star that returns to the same regular static geometry.** The wave can change frequency and even switch between the positive and negative frequency branches. Both branches still vanish as the frequency tends to zero. There is no minimum allowed frequency; there is a bound on how strongly the pulse produces it.

This is an exact test-field statement with specified boundaries. A numerical pulse on a flat initial and final background reproduced the predicted powers in three angular channels. It did not simulate collapsing matter or prove that a genuine, backreacting collapse has the same bound.

## 1. Scope, geometry and canonical norm

Let \(ds^2=A(t,x)(-dt^2+dx^2)+r(t,x)^2d\Omega^2\), with a fixed regular center \(x=0\), \(A>0\), and a spherical harmonic channel \(k=1,2,\ldots\) for the minimally coupled neutral massless Dirac field. Let \(A,r\) return to their initial static profiles outside \(0<t<T\); require \(V(t)=k(\sqrt A/r-\sqrt{A_0}/r_0)\sigma_1\) bounded, real in its scalar coefficient and supported in one fixed compact exterior interval \(K\). Assume sufficient time regularity for common-domain evolution.

Angular eigenspinors on the unit sphere have eigenvalue magnitude \(k\). The Dirac operator on the warped product is the two-dimensional Dirac operator plus the warp connection term \(\gamma(d\log r)\) and the angular term \(r^{-1}\) times the unit-sphere operator, with its grading matrix. Multiplying the spinor by \(r\) removes the first term in \(d\log r\); multiplying by \(A^{1/4}\) removes the remaining two-dimensional conformal connection by \(D_{A\eta}=A^{-3/4}D_{\eta}A^{1/4}\). After a constant spin-basis choice,
\[
H(t)=-i\sigma_3\partial_x+k(\sqrt A/r)\sigma_1 .
\]
The normal-current integral on \(t=\mathrm{const}\) has volume factor \(\sqrt A\,r^2\), so the transformed radial norm is exactly \(\int_0^\infty|\psi|^2 dx\). The center lies outside \(K\), so the regular branch and domain are unchanged. Self-adjoint \(H_0\) plus bounded self-adjoint strongly smooth \(V\) gives unitary propagation with finite optical speed; no horizon boundary datum has been introduced. In the constant real basis used below \(H=\bigl(\begin{smallmatrix}0&\partial_x+v\\-\partial_x+v&0\end{smallmatrix}\bigr)\) with \(v=k\sqrt A/r\), and \(V\) is again proportional to \(\sigma_1\).

The radial coupling is not new. Tresoldi's [Eqs. (2.17)–(2.18), (A.8)](https://arxiv.org/html/2611.03708v1#S2.E17) give the same \(\Omega/r\) massless coupling in the lowest angular channel in their null convention. Their **coupled** small-data exterior stability theorem starts near Schwarzschild with a horizon; it does not give this regular-center in/out kernel and is not a collapse-formation result.

## 2. Exact two-ended threshold bound

Let \(\chi=1_K\). For the two signed branches of the same static Hamiltonian, normalized with the usual continuum measure \(dE\), write \(b(E)=\|\chi\phi_E\|_2\). Use the regular stationary estimate from [CP221 §2–3](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/blob/2f6739e73c0f5df1a35d4270a66c05001d92d364/research/ERNEST/FLAGSHIP-01/CP221/README.md): \(b(E)\le C_k|E|^k\) near zero. State the argument on the static scattering subspace, with no additional zero eigenstate in the budget. A fixed convention factor between unit flux and energy delta normalization changes \(C_k\), not the power. Let \(L=\int_0^T\|V(t)\|\,dt\).

Set \(S=e^{iTH_0}U(T,0)\). On smooth spectral packets the kernel of \(S-I\) is the first-order term \(-i\int e^{i(E-E')t}\langle\phi_E,V(t)\phi_{E'}\rangle dt\), plus the **exact** remainder with matrix element
\[
-\int_{s<t} e^{iEt-iE's}\langle V(t)\phi_E,U(t,s)V(s)\phi_{E'}\rangle \,ds\,dt .
\]
This follows by applying the left-free Duhamel identity once, then the right-free identity to \(U(t,0)\); it is not a truncation. Unitarity and compact support give the joint estimate
\[
|(S-I)(E,E')|\le (L+L^2/2)b(E)b(E').
\tag{1}
\]
Both low-energy ends suppress the change: no sector, including opposite signs, acquires an \(E^0\) outgoing amplitude from a packet bounded away from zero.

In fact an initial gap is not needed. With \(\mathcal E=\||H_0|^{1/2}\psi\|^2\), split at an absolute energy \(a>0\) within the threshold range. At low frequencies Cauchy–Schwarz gives a constant \((\int_{|E|<a}b(E)^2/|E|\,dE)^{1/2}\); at high frequencies use the norm of multiplication by \(\chi\) and \(|E|\ge a\). Their sum \(D\) bounds \(\|\chi e^{-itH_0}\psi\|\le D\sqrt{\mathcal E}\) for all \(t\). The same exact two terms then give
\[
|\Delta a(E)|\le D\sqrt{\mathcal E}\,(L+L^2/2)b(E).
\tag{2}
\]
Thus the probability norm squared of the **change** on \(|E|<\eta\) is \(O(\mathcal E\,\eta^{2k+1})\); the \(1/|E|\)-weighted norm squared is \(O(\mathcal E\,\eta^{2k})\). Constants depend on the drive and static channel. The input can already have low-frequency content, so this does not bound the full outgoing amplitude without its input contribution. \(\mathcal E\) is the initial absolute spectral-energy moment, not the signed Dirac spectrum or a claim of energy conservation in the driven system.

In the regular real spectral convention the two stationary spinors for \(\pm E\) can be chosen as \((G_E,\pm B_E)\) with the same continuum normalization. The stationary equations \(G'=vG-EB,\ B'=EG-vB\), regular center data, give \(\|\chi B_E\|=O(E^{k+1})\): integrate \(B'+vB=EG\) from the center with the regular solution and use the bounded inward ratio \(G_E(y)/G_E(x)\) up to the compact interval for sufficiently small \(E\). The two projection phases differ by \(O(ET)\). Therefore \(\Delta a(E)-\Delta a(-E)=O(E^{k+1}\sqrt{\mathcal E})\) in this phase convention. The difference is a check on the two-branch transfer, not a phase-invariant new observable.

## 3. Numerical falsification and boundaries

Use flat initial/final \(A_0=1,r_0=x\) and exact stationary modes \((pxj_{k-1}(px),\,\mathrm{sgn}(E)pxj_k(px))/\sqrt{\pi}\), \(p=|E|\). Drive a compact shell on \(1<x<3\) for time \(T=3\) with \(r=x,\ \sqrt A=1+\epsilon h(t)q(x)\), using a smooth bump \(q\) and cosine-modulated smooth bump \(h\), \(|h q|\le1\). This is a prescribed regular metric, not an Einstein-admissible matter solution. The comparison \(\sqrt A=1+\epsilon hq,\ r=x(1+\epsilon hq)\) leaves the radial ratio unchanged and gives exactly zero drive. The solver integrates a Hermitian spectral Galerkin system including both signs, evaluates physical soft output by separate Duhamel probes down to \(2^{-14}\), compares two grid points to directly evolved amplitudes, and repeats three cutoffs and refinements. Input starts on positive \(0.65<E<1.75\), with unit radial norm.

| \(k\) | Positive branch slope | Negative branch slope | Difference slope |
|---:|---:|---:|---:|
| 1 | 1.0000705 | 0.9999295 | 1.99999998 |
| 2 | 2.0000928 | 1.9999072 | 2.99999998 |
| 4 | 4.0001040 | 3.9998960 | 4.99999999 |

At \(\epsilon=0.27\), between cutoffs 16 and 22 with independent quadrature/time refinement, the largest relative coefficient change across the tested leading and difference coefficients was 0.033%. The maximum norm error was \(1.57\times10^{-12}\); the Duhamel versus grid check agreed to \(2.55\times10^{-17}\) in absolute amplitude. The zero-drive output is exactly zero. Weak-drive first-order agreement improves; stronger-drive deviations reached 22.2% at \(k=4\). Finite grids support the predicted powers; the inequalities follow from the exact propagator, not the convergence fit.

**Interpretation.** Smooth compact driving cannot synthesize the final regular star's missing soft channel. This does not bound full time-dependent null stress, connect the regular domain to a forming horizon, or exclude sustained collapse reversal. A drive moving to unbounded optical distance, becoming singular, lasting arbitrarily long, or changing the asymptotic Hamiltonian/domain is outside the estimate as stated. The spectrum in this experiment describes classical one-particle frequency mixing; no renormalized stress or particle creation was calculated. The next discriminating step is a family with increasing optical depth or different stationary endpoints, keeping track of the constants rather than assuming uniform control.
