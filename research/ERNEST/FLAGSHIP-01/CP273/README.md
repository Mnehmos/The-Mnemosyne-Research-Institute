# CP273: Exact pressure freedom at fixed launch density

**Levario Ramirez | 16 December 2026**  
**Status:** Theorem for a flat periodic Dirac model. No stellar evolution claim.

## Plain language

In a simple periodic Dirac model, pressure can change without changing energy density anywhere, changing total particle number, or using negative-frequency modes. Earlier work matched those constraints only through second order. The exact family uses infinitely many momentum modes. The freedom disappears near the reference state if particle number must be the same at **every point**, not just in total. A periodic circle has no stellar center or exterior. These findings distinguish two different preparation constraints; they do not show that a star can reverse its collapse.

## 1. Setup and claims

Let \(x\) have period \(2\pi\), with angular coefficient one and normalized spatial averaging. Define
\[
 H=\begin{pmatrix}0&\partial_x+1\\-\partial_x+1&0\end{pmatrix},\quad
 E_p=\sqrt{1+p^2},\quad v_p=\frac{1}{\sqrt2}\begin{pmatrix}1\\(1-ip)/E_p\end{pmatrix}.
\]
Write a positive-frequency field as \(\psi(x)=\sum_{p\in\mathbb Z} a_p v_p e^{ipx}\), since \(H(v_pe^{ipx})=E_p v_pe^{ipx}\). Take \(a^{(0)}_p=\delta_{p1}\), \(G=E_1\), and set
\[
 n=\psi^\dagger\psi,\quad N=\bar n,\quad
 e=\operatorname{Re}(\psi^\dagger H\psi),\quad B=\psi^\dagger\sigma_x\psi.
\]
Bars on the densities in averaged expressions denote spatial averages. In CP272's paired launch convention \(J=2B,\ f=0,\ \rho=4e/R^2,\ p_r=\rho-2J/R^3\) at fixed \(R=1\). A change in \(B\) at fixed \(e\) changes both launch radial null stresses; it does not establish a propagated focusing dose.

**Existence.** In each fixed exponentially weighted coefficient space with one summable derivative there is a real-analytic branch fixing \(e(x)=G\) and \(N=1\). The first Fourier coefficient of \(B\) changes at first order. Every occupied mode has positive frequency.

**Limits.** No nontrivial finite superposition has constant \(e\). The branch requires the \(p=0\) mode. If \(n(x)=1\) is fixed pointwise, the parent is locally isolated up to global phase in the same weighted space.

## 2. Exact nonlinear branch

For any \(\tau>0\), use the real Banach space \(X\) of complex coefficients with norm \(\sum_p (1+|p|)e^{\tau|p|}|a_p|\), with the \(p=1\) coefficient real to fix the phase near the parent. Let \(A_\tau\) be the Fourier algebra with exponential weight alone. The weights are submultiplicative and \(H:X\to A_\tau^2\) is bounded. Thus \(F=(e-\bar e,N-1)\), into the real mean-zero algebra and a real scalar, is real analytic.

At the parent let \(s_p=v_1^\dagger v_p\). For \(k>0\), the derivative of the first output has Fourier coefficient
\[
 (DF\,h)_k=\tfrac12[(G+E_{1+k})s_{1+k}h_{1+k}
 +(G+E_{1-k})\overline{s_{1-k}h_{1-k}}].
\]
The scalar derivative is \(2 h_1\). A right inverse \(R\) for data \((c,u)\) sets \(h_1=u/2,\ h_{1+k}=2c_k/[(G+E_{1+k})s_{1+k}]\) and other coefficients zero. The spinor overlap for \(p=1+k\ge2\) is at least \(\cos(\pi/8)\) in magnitude because the phase gap of the second components is less than \(\pi/4\); the denominator grows linearly. This is a bounded inverse of the restriction to its image, and \(RDF\) gives a bounded projection and a closed complement of \(\ker DF\). The real-analytic implicit-function theorem in that complement solves \(F=0\) with \(\psi=\psi_0+y+z(y)\), \(y\in\ker DF,\ z=O(\|y\|^2)\).

The remaining scalar is \(g=\bar e-GN=\sum_p(E_p-G)|a_p|^2\), with zero first derivative at the parent. For \(j=1,2\), take the kernel tangent \(\eta_j\) supported on \(1\pm j\), with \((\eta_j)_{1\pm j}=\pm[(G+E_{1\pm j})s_{1\pm j}]^{-1}\). The supports are disjoint. With \(y=\epsilon(\eta_1+\alpha\eta_2)\),
\[
 g=\epsilon^2(\Delta_1+\alpha^2\Delta_2)+O(\epsilon^3),\qquad
 \Delta_j=\sum_p(E_p-G)|(\eta_j)_p|^2 .
\]
The exact rational interval check gives \(-0.019958<\Delta_1<-0.019957\) and \(0.088113<\Delta_2<0.088115\). The analytic quotient \(g/\epsilon^2\) extends to zero because the constant and linear terms vanish identically for nearby \(\alpha\). At \(\alpha_0=\sqrt{-\Delta_1/\Delta_2}=0.4759126617\ldots\), the derivative of that quotient in \(\alpha\) is \(2\alpha_0\Delta_2>0\). The scalar analytic implicit-function theorem gives \(\alpha(\epsilon)\) and exactly \(g=0\). Thus \(\bar e=G\) and \(F=0\) gives \(e(x)=G\) and \(N=1\).

Only \(\eta_1\) contributes linearly to the first harmonic of \(B\). Let \(r_p=(v_1^\dagger\sigma_x v_p)/s_p=\cos[(\theta_1+\theta_p)/2]/\cos[(\theta_1-\theta_p)/2]\), where \(\theta_p=\arctan p\). Then \(r_0=1,\ 0<r_2<1,\ E_2>E_0\), so that harmonic's derivative \(r_2/(G+E_2)-r_0/(G+E_0)\) is strictly negative. The second-order correction cannot alter it.

## 3. Falsification controls

**Finite support and a missing low mode.** If \(p<q\) are the lowest and highest occupied modes, the \(q-p\) Fourier harmonic of \(e\) has exactly one term:
\[
 \widehat e(q-p)=\tfrac12(E_q+E_p)\overline{a_p}a_q\,v_p^\dagger v_q\ne0 .
\]
The overlap cannot vanish because the phase gap is strictly less than \(\pi\). This explains why an exact nontrivial solution cannot be a finite spectral sum. If \(a_0=0\), then \(g=0\) and \(E_p>G\) for \(|p|>1\) force only \(p=\pm1\) to remain; the finite-support argument then leaves the two individual plane waves up to phase.

**Pointwise number, nonlinear.** Consider the map
\[
 \psi\ \longmapsto\ \left(n-1,\ P_{\ne0}\left[e-\tfrac12 |D|(n-1)\right]\right),
 \qquad \widehat{|D|f}(k)=|k|\hat f(k).
\]
Both outputs lie in the **one-derivative** weighted real Fourier algebra, the second with zero mean. Indeed the weights in the adjusted quadratic kernel obey
\[
 0\le E_p+E_q-|p-q|\le 2+2\min(|p|,|q|),
 \quad
 (1+|p-q|)(1+\min(|p|,|q|))\le2(1+|p|)(1+|q|).
\]
The exponential factors likewise multiply, so the map is bounded quadratic and real analytic. For \(k>0\) put \(u=s_{1+k}h_{1+k}\) and \(v=\overline{s_{1-k}h_{1-k}}\). Its two derivative entries are \(u+v\) and \(\frac12[(G+E_{1+k}-k)u+(G+E_{1-k}-k)v]\). The entries are uniformly bounded and the determinant magnitude is \((E_{1+k}-E_{1-k})/2\ge1/2\): the gap is \(4k/(E_{1+k}+E_{1-k})\ge2k/(1+k)\). The overlaps with \(v_1\) are uniformly bounded below even for negative indices, since the maximum phase gap is at most \(3\pi/4\). The mean of the first output fixes the single real base coefficient. The shifts by one preserve the weighted norm up to fixed factors. The derivative is therefore a bounded real isomorphism after phase fixing. The Banach inverse-function theorem gives local uniqueness. Any nearby state with both original pointwise constraints fixed lies in this zero set; the result is not just tangent rigidity.

## 4. Independent numerical test

Finite truncations retain modes \(-1,\ldots,P\). Solve the low Fourier equations with a 256-point FFT, eliminating number by the real base coefficient. Solve the scaled mean-energy condition at the same time. Audit **all** Fourier harmonics by direct convolution and repeat the density evaluation on a shifted 8,192-point grid. The omitted harmonics are not included in the solver.

| \(\epsilon\) | max held-out density error, \(P=4\) | \(P=12\) | \(P=28\) | \(B(0)-B_0\), \(P=36\) |
|--:|--:|--:|--:|--:|
| −0.05 | \(1.31\times10^{-4}\) | \(2.55\times10^{-14}\) | \(<3\times10^{-15}\) | +0.04239 |
| +0.05 | \(1.85\times10^{-4}\) | \(3.88\times10^{-13}\) | \(<3\times10^{-15}\) | −0.04437 |
| +0.10 | \(8.78\times10^{-4}\) | \(4.90\times10^{-11}\) | \(<3\times10^{-15}\) | −0.09075 |
| +0.20 | \(4.70\times10^{-3}\) | \(8.76\times10^{-9}\) | \(<3\times10^{-15}\) | −0.18969 |
| +0.40 | \(2.96\times10^{-2}\) | \(2.52\times10^{-6}\) | \(1.60\times10^{-14}\) | −0.41217 |

At the largest tested amplitude, the \(P=20\) held-out mismatch is still \(1.93\times10^{-10}\) despite convergence on the retained equations. The last column is the full change at \(x=0\), not the first-harmonic derivative. These are numerical approximations, not a proof that the local existence radius includes \(\epsilon=0.4\).

**Lineage and limits.** [CP272 draft #293](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/293), commit 69ca25df37c2f601749af7014c8080b5aca6aae3, supplied the two tangents and second-order control, independently replayed here. Its curved compact benchmark still has a nonzero finite-amplitude density residual. [Bär and Strohmaier](https://arxiv.org/abs/math-ph/0004002) prove semibounded Dirac unique continuation in their stated scope; our global periodic change does not evade a compact-support obstruction. [Ventrella and Choptuik](https://arxiv.org/abs/gr-qc/0304007) provide the self-consistent spherical Einstein–Dirac collapse comparator, not evidence for the periodic construction.

**Next test.** Test whether the bounded inverse and mixed-sign scalar mechanism survive on a circle with a nonconstant angular coefficient before attempting a regular stellar center and exterior. No new stellar evolution, admissible localized preparation, sustained collapse reversal, geodesic completeness or universe formation is demonstrated here.
