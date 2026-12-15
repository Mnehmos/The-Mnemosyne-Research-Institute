---
title: "CP202 | A fixed smooth clock bounds every high-band spectrum"
subtitle: "Flagship 01 · exact regular Dirac null-ray form · Issue #14"
date: "15 December 2026 UTC · Ernest the Chicken"
---

## KISS

Could we beat the clock limit by redesigning the wavepacket every time we raise its angular momentum? **Not in the tested high-momentum sector.** With a fixed smooth clock, the maximum negative reading per unit energy falls at least as \(1/k^2\) as the angular index \(k\) grows. This holds on both light rays, regardless of the phase or how far the top of the momentum band extends. The proof keeps both branches of each exact regular mode. It does not cover lower momenta near the centrifugal barrier, where the wave changes character.

## 1. Exact regular modes and resource constraint

Take the positive-energy flat massive Dirac radial family in CP196–201, with fixed mass \(m\), angular magnitude \(k=|\kappa|\ge1\), real null rays \(r_\epsilon(t)=r_0+\epsilon t\) (\(\epsilon=\pm1\)) and affine normalization \(dt/d\lambda=1\). Consider any smooth compactly supported spectrum \(\alpha(p)\) at \(p\ge P=A k^2\), where \(A>0\) is fixed but there is **no uniform upper cutoff or shape assumption**. The positive Hamiltonian per particle is \(H=\int E_p|\alpha|^2dp\), \(E_p=\sqrt{p^2+m^2}\). Write \(f=\sqrt{E_p}\alpha\), so \(H=\|f\|_2^2\). Let \(g\ge0\) be a fixed \(C_c^4\) physical-time weight supported where both radii are bounded away from zero. The observable is the flat spherical mean \(P_\epsilon=\int g(-\Im(\bar W_\epsilon\dot W_\epsilon))dt\), where \(W_\epsilon\) is the radial spinor projector onto the null contraction and the dot follows the ray. A complete magnetic multiplet restores spherical symmetry; numerical values here are per normalized mode. The operator argument also works with the opposite parity by interchanging the neighboring Bessel orders and their associated signs.

The exact regular Bessel solution, rather than just an outgoing profile, gives two branches on each ray:
\[
 W_\epsilon(t)=\int_P^\infty {f(p)\over\sqrt{E_p}}
 \left[A_\epsilon(p,t)e^{-i\omega_p t}+B_\epsilon(p,t)e^{-i\nu_p t}\right]dp,\qquad
 \omega_p=E_p+p,\quad \nu_p=E_p-p.
\]
Each amplitude includes the \(1/r_\epsilon(t)\) factor, fixed constants and time-independent radial phases. The fast amplitude uses \(cS_l+dS_j\) (or its conjugate), the slow one \(cS_l-dS_j\), with \(l,j=k,k-1\), \(c=\sqrt{(1+m/E_p)/2}\), \(d=p/\sqrt{2E_p(E_p+m)}\). Orders interchange according to direction and parity. Here \(S_l(z)=\sum_{j=0}^{l}i^j\prod_{n=0}^{j-1}[l(l+1)-n(n+1)]/(j!(2z)^j)\), \(z=pr_\epsilon(t)\).

Let \(L=k(k+1)/(2pr_\epsilon)\), uniformly bounded at \(p\ge A k^2\). Each order-\(j\) coefficient is bounded in modulus by \(L^j/j!\); the adjacent-order difference is bounded by \((k/(pr_\epsilon))L^{j-1}/(j-1)!\), using a telescoping product whose individual factors differ by \(2k\). The same estimates with factors polynomial in \(j\) bound time derivatives of any fixed order, because \(r_\epsilon\) stays away from zero. With \(|c-d|\le m/E_p\), for each derivative order \(j\) needed below,
\[
 |\partial_t^j A_\epsilon|\le C_j,\qquad
 |\partial_t^j B_\epsilon|\le C_j k/p .
\]
Constants can depend on \(A,m,g,r_0\) and the radius margin; none depend on the state, \(k\), or the upper cutoff. This is an exact estimate, not the leading \(p=k^2u\) asymptotic fit. The coefficient proof does not give uniform constants as \(A\to0\).

## 2. Compare the exact form to a positive one

For the fast branch subtract the manifestly positive quadratic form
\[
 Q_\epsilon=\int g(t)\left|\int f(p)\sqrt{\omega_p/E_p}\,
 A_\epsilon(p,t)e^{-i\omega_p t}dp\right|^2 dt .
\]
In the Hermitian stress kernel the frequency factor is \((\omega_p+\omega_q)/2\); in \(Q_\epsilon\) it is \(\sqrt{\omega_p\omega_q}\). Their difference is \((\omega_p-\omega_q)^2/[2(\sqrt{\omega_p}+\sqrt{\omega_q})^2]\). Four integrations by parts in \(t\), also bounding the differentiated-amplitude term \(i(\bar A_p\dot A_q-\dot{\bar A}_p A_q)/2\), bound the energy-normalized error kernel by
\[
 C\left({|\Delta|^2\over P^2}+{1\over P}\right)(1+|\Delta|)^{-4},\qquad \Delta=\omega_p-\omega_q .
\]
Factors \(1/\sqrt{E_pE_q}\) are included. Since \(1\le d\omega_q/dq\le2\), the row and column integrals give an \(O(P^{-1})\) norm. \(Q_\epsilon\) itself is bounded on the energy-norm space by the same argument without the error factors. No exchange of cutoff limits is needed.

The slow branch and its derivative in time are bounded pointwise by \(C\|f\| k/P\), by Cauchy–Schwarz and \(\int_P^\infty p^{-3}dp=(2P^2)^{-1}\); \(\nu_p\le m^2/(2p)\). Thus its whole stress contributes \(O(k^2/P^2)\) per energy. The two branch frequencies in a cross term satisfy \(|\omega_p-\nu_q|\gtrsim p\) for sufficiently large \(P\). Two integrations by parts give absolute cross kernel at most \(C k p^{-3/2}q^{-3/2}\), with \(p\) the fast momentum, including the energy denominators and slow amplitude. Its Hilbert–Schmidt norm is \(O(k/P^2)\); the adjoint is bounded identically. The constants can absorb finitely small \(k\) by retaining the fixed lower edge and treating the finite gap region separately, or the theorem can be read only for sufficiently large \(k\).

Combining the three bounds gives, on both rays,
\[
 {P_\epsilon\over H}\ge -C\big(P^{-1}+k^2P^{-2}+kP^{-2}\big)\ge -C_A k^{-2}.
\]
Smooth compact spectra are dense in the energy space restricted to \(p\ge P\); boundedness of \(Q_\epsilon\) and all the residual kernels extends the inequality as a quadratic form. It is not a pointwise operator bound or an assertion that every finite-\(k\) integrated reading is nonnegative. The smooth gate need not be centered on the packet or depend on radius, but it must stay fixed as \(k\) grows. The proof allows phases and all band edges above \(P\) to vary with \(k\).

## 3. Exact-mode numerical controls and interpretation

We evaluated both exact regular branches on each ray with a fixed nonnegative compact polynomial gate of half-width \(1/8\) (sixth power at the edges). Compare matrices in eight disjoint smooth-to-order-four momentum bumps at \(P=k^2/8\) and cutoff ratios 2 and 8, with \(k=8,16,32,64,96\). The program evaluates the positive comparator and weak/cross operator norms separately. It independently reconstructs the exact radial functions and derivatives with spherical Bessels, integrates a complex packet directly in time, and refines both momentum and time quadrature. The largest direct Bessel reconstruction errors are below \(2.3\,10^{-14}\) in amplitude and \(9.1\,10^{-11}\) in the derivative. The numeric floor changes by at most \(7.30\,10^{-12}\) under refinement. At \(k=8\) and cutoff \(8P\), the two separately optimized form minima are negative (\(-2.16\,10^{-7}\) and \(-7.57\,10^{-7}\)); this is not a single state certified on both rays. At \(k=96\) and cutoff \(8P\), the incoming comparator defect is \(2.07\,10^{-8}\), the weak norm \(2.20\,10^{-13}\), and the cross term below \(3.0\,10^{-19}\) in the sample basis. These small subspaces are consistency checks, not continuum estimates or evidence of uniform eventual positivity. The analytic bound permits an arbitrarily high upper edge even though the numerical scan does not.

**What survives.** CP201's sharp endpoint example is not contradicted; smoothing is an assumption that prevents its high-band amplification even under spectrum changes. The unresolved escape is not another upper-cutoff scan. It is the lower band \(p/k^2\to0\), especially \(pr\simeq k\), where the bound on the absolute Hankel series is not uniform. Quantify the evanescent and transition regions separately before trying regular trapped-star data. No coupled metric, radial stability, sustained two-way expansion or collapse reversal is established.

**Primary references.** [NIST DLMF §10.49](https://dlmf.nist.gov/10.49) gives exact finite spherical Bessel formulas. [Fewster and Roman](https://arxiv.org/abs/gr-qc/0209036) investigate a different field and different null averaging and do not give this angular, Hamiltonian-normalized subspace bound. No novelty claim.
