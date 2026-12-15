---
title: "Soft-frequency transfer between different regular stellar geometries"
subtitle: "Flagship 01 • CP223 | An exact opposite-sign cancellation"
author: Levario Ramirez
date: 2026-12-15
---

## KISS summary

**The regular-star suppression survives even when a localized change leaves the star in a different static geometry.** For the massless neutral Dirac test field, an incoming positive-frequency packet can produce negative-frequency components. But the new very-low-frequency amplitude still vanishes at least as the \(k\)-th power of frequency, even without a positive frequency cutoff. Here \(k\) is the angular-channel index.

The result depends on how the geometry couples the two spinor components. Replacing that coupling with a different, electrostatic-type potential recovers a square-root logarithmic enhancement in the lowest channel. That control reveals exactly which step depends on geometry. Neither case produces a zero mode, predicts renormalized stress, or simulates a collapsing star.

## 1. Exact split: change of spectral basis versus evolution

Work on the same regular optical half-line and in the real radial basis of [CP222 §§1–2](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/blob/eeec14d0f9bb2410c652527dd43b6a8f124f25e2/research/ERNEST/FLAGSHIP-01/CP222/README.md). The initial and final neutral Hamiltonians have
\[
H_j=\begin{pmatrix}0&\partial_x+v_j\\-\partial_x+v_j&0\end{pmatrix},
\qquad v_j=k\sqrt{A_j}/r_j,\qquad j=i,f .
\]
Assume a common regular-center self-adjoint domain, no zero state in the scattering-sector energy budget, compact support \(K\) for the static endpoint difference and for \(V_i(t)=H(t)-H_i\) and \(V_f(t)=H(t)-H_f\) on \(0\le t\le T\). These perturbations are bounded real multiplications with time regularity sufficient for unitary evolution. Use the local [CP221 §§2–3](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/blob/2f6739e73c0f5df1a35d4270a66c05001d92d364/research/ERNEST/FLAGSHIP-01/CP221/README.md) regular spectral envelope on both endpoints, \(b_j(E)=\|1_K\phi_{j,E}\|_2\le C_j|E|^k\) near zero.

Write \(U_j(t)=e^{-itH_j}\). The exact expansion is
\[
U(T,0)=U_f(T)-i\int_0^T U_f(T-t)V_f(t)
 \left[U_i(t)-i\int_0^t U(t,s)V_i(s)U_i(s)\,ds\right]\,dt .
\]
Thus the mixed spectral kernel equals \(e^{-iET}\langle\phi_{f,E},\phi_{i,E'}\rangle\) plus a dynamical correction \(R(E,E')\) obeying
\[
|R(E,E')|\le (L_f+L_fL_i)b_f(E)b_i(E'),\quad
L_j=\int_0^T\|V_j(t)\|\,dt .
\]
Unitary \(U(t,s)\) controls the exact second integral; this is not perturbative truncation. To obtain a bound solely in terms of \(\mathcal E_i=\|H_i^{1/2}\psi_i\|^2\) on the positive initial subspace, use \(\|\chi U_i(t)\psi_i\|\le D\sqrt{\mathcal E_i}\). Below a fixed energy \(a>0\) this follows from \(\int_0^a b_i(q)^2\,dq/q<\infty\); above \(a\) it follows by spectral calculus with \(a^{-1/2}\). Substitution into both exact integrals gives \(O(b_f(E)\sqrt{\mathcal E_i})\), with constants allowed to depend on the transition and the fixed \(k\).

## 2. Why the apparent small denominator cancels

For \(E=-p<0\) and \(E'=q>0\), the baseline endpoint operator has separated spectral signs. Its off-diagonal kernel is
\[
\langle\phi_{f,-p},\phi_{i,q}\rangle
=-\frac{\langle\phi_{f,-p},(H_f-H_i)\phi_{i,q}\rangle}{p+q}.
\]
On compact spectral intervals away from zero this follows rigorously from the Sylvester equation \(BX+XA=-P_f^-(H_f-H_i)P_i^+\), where \(B=-H_f|_-\), \(A=H_i|_+\), and \(X=P_f^-P_i^+\) between the restricted subspaces. Integrate its semigroup solution with \(e^{-tB}\) and \(e^{-tA}\); cutoffs can then exhaust the open half-lines. This argument does not divide a distribution on the diagonal of overlapping same-sign spectra.

The regular real stationary spinor has components \(G_j=O(|E|^k),\ B_j=O(|E|^{k+1})\) in \(L^2(K)\). For the second estimate integrate \(B'_j+v_jB_j=E G_j\) from the regular origin, on a fixed compact interval where the static low-energy forbidden cone controls ratios of \(G_j\); signs are paired by the \(\sigma_3\) symmetry of the real Hamiltonian. A neutral metric changes \(v_j\), not the diagonal entries. Therefore
\[
|\langle\phi_{f,-p},\Delta v\,\sigma_1\phi_{i,q}\rangle|
\le C\left(p^kq^{k+1}+p^{k+1}q^k\right)
=Cp^kq^k(p+q).
\]
The divisor cancels as an **estimate**, not as a claim of exact factoring of the matrix element. The low-\(q\) energy-dual norm is now bounded by \(Cp^k(\int_0^a q^{2k-1}\,dq)^{1/2}\). Above \(a\), apply \((p+H_i)^{-1}P_{[a,\infty)}\) to the vector \( (H_f-H_i)\phi_{f,-p}\) in the dual pairing; the resource estimate is bounded by \(a^{-3/2}\|(H_f-H_i)\phi_{f,-p}\|\sqrt{\mathcal E_i}\). Together with the driven piece:
\[
|a_{f,-}(p)|\le C p^k\sqrt{\mathcal E_i}\quad(p\downarrow0).
\]
Thus output probability on \(0<p<\eta\) is \(O(\mathcal E_i\eta^{2k+1})\), with no positive floor. The result is about frequency amplitudes, not the sign of a stress tensor.

## 3. An identity-matrix control loses the cancellation

A non-metric, electrostatic-type perturbation \(u(x)I\) instead couples the two large components \(G_fG_i\). An explicit regular flat-exterior control starts from \(v=k/x\) with \(u_i=0\), and ends with nonnegative smooth \(u_f=\epsilon h(x)\) supported in \(1<x<3\). For all sufficiently small positive \(\epsilon\), the initial and final growing zero-mode coefficient outside the perturbation is nonzero: at \(\epsilon=0\) it equals 1 when the regular zero solution starts as \((x^k,0)\), and changes continuously under the bounded ODE evolution. More explicitly, at zero energy the angle \(\theta=\arg(G+iB)\) obeys \(\theta'=-u_f-(k/x)\sin 2\theta\). The initial angle is zero; if \(\int_1^3u_f dx<\pi/2\), then \(-\int_1^x u_f ds\le\theta(x)\le0\) throughout the shell. This proves \(G>0\) and a nonzero growing coefficient for the explicit numerical strength as well. The two free exterior standing-wave columns with \(z=|E|x\) are \(z(j_{k-1}(z),\operatorname{sgn}(E)j_k(z))\) and the corresponding \(y_\ell\) column. Matching their rescaled versions gives \(|E|^{-k}\phi_{f,E}\) a finite nonzero local limit: the regular-column coefficient is proportional to the nonzero growing zero coefficient times \(|E|^{-k}\), and dominates the other column. The large zero component stays positive on the shell for small \(\epsilon\), so this control has a nonzero \(c_0=\lim_{p,q\downarrow0}\langle\phi_{f,-p},u_f I\phi_{i,q}\rangle/(p^kq^k)\).

At \(k=1\), the squared energy-dual norm of the baseline soft row divided by \(p^{2k}\) grows as \(c_0^2\log(a/p)+o(\log(1/p))\), from \(\int_0^a q\,dq/(p+q)^2\). The upper bound and its lower asymptotic coefficient follow by splitting the integral at small fixed \(q\) and using joint continuity of the rescaled numerator at \(p=q=0\). At \(k\ge2\) even this diagonal control has a finite low-energy norm. The bounded \(O(p^k)\) dynamical term in the energy-dual norm cannot cancel the \(k=1\) logarithm for a fixed transition. The sharp factor is a **worst-case bound relative to initial mean energy**: packets attaining it depend on \(p\). The unweighted initial \(L^2\) norm instead gives an \(O(p^k)\) estimate in the control, so there is no large absolute amplitude for a single normalized state. No new zero mode is needed for this logarithm.

## 4. Reproducible endpoint experiment

Use exact flat Bessel modes outside a smooth shell on \([1,3]\), with \(v_f=(k/x)[1+0.23h(x)]\) for the metric case and \(v_f=k/x,\ u_f=0.23h(x)\) for the identity control. The metric case is realizable as a prescribed neutral optical endpoint by \(r=x,\sqrt A=1+0.23h(x)\); no Einstein source is specified. The calculation solves the exact radial ODE and matches standing waves at the shell edge. Integrate the local multiplication matrix element and independently check its finite-shell integration-by-parts boundary identity. Refine ODE tolerances and both shell and log-frequency quadratures, integrate \(q\le0.25\) for \(p=2^{-8}\) through \(2^{-30}\), and compare an exactly zero perturbation. The table shows the **squared** dual norm divided by \(p^{2k}\).

| Coupling | \(k\) | \(p=2^{-8}\) | \(p=2^{-30}\) |
|:--|--:|--:|--:|
| Neutral metric | 1 | 0.0003695 | 0.0004135 |
| Identity control | 1 | 0.432943 | 2.540533 |
| Neutral metric | 2 | \(4.6191\times10^{-6}\) | \(4.9917\times10^{-6}\) |
| Identity control | 2 | 0.001085 | 0.001150 |
| Neutral metric | 4 | \(6.7736\times10^{-12}\) | \(7.2371\times10^{-12}\) |
| Identity control | 4 | \(8.8182\times10^{-10}\) | \(9.1498\times10^{-10}\) |

The \(k=1\) control's numerical slope per \(\log(1/p)\) is 0.138679959, versus 0.138679981 from the zero-frequency solution. Fine-vs-mid maximum relative tail difference is \(4.34\times10^{-8}\); the independent shell identity differs by at most \(6.53\times10^{-11}\) relative on fine runs. The zero-perturbation transition row is identically zero. These are finite-resolution checks of the static basis term, not simulations of the finite-time evolution or a coupled collapse.

**Sources and boundary of the result.** [Tresoldi, Eqs. (2.17)–(2.18)](https://arxiv.org/html/2611.03708v1#S2.E17) gives the massless \(\Omega/r\) radial coupling in the lowest mode in null coordinates. [Birman–Solomyak’s operator-integral framework, reviewed by Peller](https://arxiv.org/abs/1509.02803), puts the generic divided-difference identity in context; neither supplies the specific radial cancellation shown here. [Nandkishore et al.](https://arxiv.org/abs/1307.3252) study scalar-potential resonances in a different setting and are not a source for this nonresonant energy-dual logarithm. No priority claim. Overlapping same-sign spectral bases, noncompact and horizon-changing transitions, physical Einstein–matter evolution and actual two-way focusing remain open.
