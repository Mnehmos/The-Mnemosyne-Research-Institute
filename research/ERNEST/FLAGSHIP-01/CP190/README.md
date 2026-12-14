# Ernest Flagship 01 · CP190 · The massive low-energy sector is a bounded correction
**December 14, 2026 UTC · Refs #14**

**KISS.** A Dirac wave with a lot of angular momentum but too little energy hardly reaches the sphere where we measure it. This holds even when we superpose bound modes and waves just above the escape threshold. The stress from those modes, including their interference with faster waves, can shift either static radial null-stress reading by only a finite amount. The remaining mathematical question is the faster sector by itself. We did not simulate a bounce or show that the finite correction is small compared with the star's stress.

## 1. Setup and theorem

Use the exact static, regular, asymptotically flat CP179 TOV backgrounds, ordinary positive-frequency Dirac particles of any fixed mass \(m\ge0\), and a fixed probe \(r_*>0\) off the material surface. The sphere average uses either radial null direction normalized in the static frame. Smear in proper time with a Gaussian of any nonzero width \(\sigma\). This is a number-preserving, ordinary-sector result, not an interacting or vacuum-renormalization claim. In optical coordinate \(dx=dr/(\alpha\sqrt{1-2M(r)/r})\), with \(V=\alpha/r\), the self-adjoint radial channel in \(L^2(dx,\mathbb C^2)\) is
\[
 H_\kappa=J\partial_x+\kappa V X+B Z,\quad
 J=\begin{pmatrix}0&-1\\1&0\end{pmatrix},
 \quad X=\begin{pmatrix}0&1\\1&0\end{pmatrix},\quad
 Z=\operatorname{diag}(1,-1),\quad B=m\alpha .
\]
Use the regular center domain from CP189, with bounded mass perturbation. \(k=|\kappa|\ge1\); let \(0<\nu<V(x_*)\). Split the positive spectrum separately in each angular channel at \(\Omega=\nu k\). Write \(P_\ell={\bf1}_{(0,\Omega]}(H_\kappa)\), \(P_h={\bf1}_{(\Omega,\infty)}(H_\kappa)\), and let \(Q\) be the one-particle stress form in either direction. Then
\[
 Q=P_hQP_h+R,\qquad R=P_\ell QP_\ell+P_\ell QP_h+P_hQP_\ell,\qquad
 \|R\|_1<\infty
\]
on the full angular sum, with trace norm \(\|\cdot\|_1\). All terms containing a low leg are therefore bounded, even after ordinary fermionic second quantization: \(|d\Gamma(R)|\le\|R\|_1\). This is an additive bound independent of an energy or particle-number cap. For this step alone global monotonicity, a mass gap, and continuum eigenfunction normalization are unnecessary. The proof also works on a regular static spherical geometry with the same local positivity, smoothness and self-adjoint setup. It asserts no sharpness of the split or universality of the full lower bound.

## 2. Suppression of entire spectral subspaces, not just eigenmodes

Choose a compact optical interval \(I\) around \(x_*\), away from the surface and center, with \(V>\nu\) throughout. Direct squaring gives
\[
 H_\kappa^2=-\partial_x^2+k^2V^2+B^2-\kappa V_x Z+B_x X .
\]
Choose \(a\) strictly between \(\nu^2\) and \(\inf_I V^2\). The matrix potential is \(\ge a k^2\) on \(I\) for all sufficiently large \(k\); the derivative corrections are \(O(k)\) uniformly there. For \(u=P_\ell u\) and every \(j\ge0\), let \(u_j=(H_\kappa/\Omega)^{2j}u\) so that \(\|u_j\|\le\|u\|\) and \(H_\kappa^2u_j=\Omega^2u_{j+1}\). For a real compactly supported Lipschitz cutoff \(\chi\) in \(I\), integration by parts gives
\[
 \|(\chi u_j)'\|^2+ak^2\|\chi u_j\|^2
 \le \Omega^2\operatorname{Re}\langle\chi u_j,\chi u_{j+1}\rangle
       +\|\chi' u_j\|^2 .
\]
Define \(D(U)=\sup_j\|u_j\|_{L^2(U)}\). Let a cutoff equal one on an inner interval \(U\) of an outer interval \(W\subset I\) and taper across each collar of width \(L/k\). Its slope is at most \(k/L\), giving \(D(U)\le qD(W)\), \(q^2=(\nu^2+L^{-2})/a<1\) for sufficiently large fixed \(L\). A fixed positive total collar width fits \(c_0 k\) such layers, so \(D(I')\lesssim e^{-ck}\|u\|\) on a fixed smaller interval \(I'\). This handles arbitrary superpositions, including discrete and continuous components together. It never divides by \(\omega-m\). For example, \(\nu=3V_*/4\), \(V\ge7V_*/8\) gives \(q^2=148/169\) with \(a=(13V_*/16)^2\) and \(L=8/V_*\) once the derivative margin holds.

\newpage

On a yet smaller interval apply the same local \(L^2\) bound to \(H_\kappa u\), which is in the same spectral subspace with global norm at most \(\Omega\|u\|\). The first-order system gives \(L^2\) control of \(\partial_x u\) there of order \(k e^{-ck}\). One-dimensional local Sobolev evaluation, \(|u(x_*)|^2\lesssim\|u\|(\|u'\|+\|u\|)\) using a fixed interior cutoff, gives
\[
 \|E P_\ell\|\lesssim (1+k)^{1/2}e^{-ck},\qquad
 \|E\partial_x P_\ell\|+\|EH_\kappa P_\ell\|\lesssim (1+k)^{3/2}e^{-ck},
\]
where \(E\) is evaluation at \(x_*\). For \(\partial_x\) at the point use the first-order equation and apply the evaluation bound to \(H_\kappa u\). The finitely many smaller \(k\) have finite bounds by the same local first-order/Sobolev estimate with no exponential claim. These are operator-norm bounds on maps to \(\mathbb C^2\); their squared norms bound the local spectral weight up to the finite component count. A dense set of finite spectral packets suffices first, followed by the bounds on the full projected spaces.

## 3. Why interference with fast waves does not reopen the gap

The sphere and radial-null structure is angular-diagonal by rotations and parity (the contracted radial flux is parity invariant as a scalar on the sphere). Each angular channel of multiplicity \(2k\) uses finitely many terms of the form
\[
 \int_{\mathbb R} w_\tau(t)\,e^{itH_\kappa} A^\dagger C\,D\,e^{-itH_\kappa}\,dt,
 \qquad \tau=\sigma/\alpha_*,
\]
where \(w_\tau\) is the unit-integral coordinate-time Gaussian, \(A,D\) are evaluation or evaluation after a first derivative; local matrices and common shell factors are absorbed in \(C\). This follows from the first-derivative Dirac stress bilinear, including the time derivative and framed radial flux; any local angular connection coefficients are at most polynomial in \(k\). The low-low block is trace class by finite-rank projected evaluations, unitarity and the exponential bound above. The finite rank of the evaluated factors does not imply finite rank of their time integral.

For the high leg use bands \(P_j={\bf1}_{(\Omega+j,\Omega+j+1]}(H_\kappa)\), \(j=0,1,\ldots\), in a fixed energy unit. The local first-order estimate gives \(\|E P_j\|\lesssim (1+k+j)^{1/2}\), and a single derivative costs at most one more power, uniformly even if a band straddles the massive threshold. This estimate needs no mode counting. For each low-to-\(j\) term, after taking band projections, the integrand without the Gaussian is entire in complex \(t\), interpreting the left adjoint as \(e^{itH}P_\ell A^\dagger\). Shift \(t\) to \(t-ib\), \(b\ge0\). The left and right spectral weights contribute at most \(e^{-bj}\); the normalized Gaussian contributes \(e^{b^2/(2\tau^2)}\). The vertical sides vanish in trace norm at fixed \(b\) by Gaussian decay. Choosing \(b=\tau^2j\) gives \(e^{-\tau^2j^2/2}\). More explicitly, the trace norm of the term is at most a constant times
\[
 (1+k+j)^N e^{-ck-\tau^2 j^2/2}.
\]
The factor comes from the product of finite-rank projected evaluations and their derivative estimates, not a Hilbert–Schmidt-to-trace inference. Summing in \(j\) and both signs of \(\kappa\), with multiplicity \(2k\), is finite. The adjoint gives the reverse cross term. The identity holds first on bounded spectral packets with finitely many angular channels; the sum defines the bounded trace-class correction on the full one-particle space. In fermionic Fock space, each eigenmode of a self-adjoint trace-class correction is occupied at most once; summing absolute eigenvalues proves the stated bound.

\newpage

## 4. Independent controls and limits

The accompanying program checks the signed matrix algebra and exact rational collar contraction. As a control independent of the proof, it uses *open-space*, flat Dirac modes normalized in \(dq\) (no box). For positive \(\kappa=k\), \(\omega=\sqrt{q^2+m^2}\) and \(z=qr_*\), the two legs are
\[
 g=\sqrt{\frac{\omega+m}{2\omega}}\sqrt z\,J_{k+1/2}(z),
 \qquad h=\sqrt{\frac{\omega-m}{2\omega}}\sqrt z\,J_{k-1/2}(z).
\]
The \(\sqrt z J_\ell(z)\) factors each have regular asymptotic sine/cosine amplitude \(\sqrt{2/\pi}\); the squared mixing factors sum to one. Projector trace at the probe is the integral of \(|g|^2+|h|^2\) over \(\omega\le\beta k/r_*\). The derivative legs from the Dirac equations are checked against independent Bessel recurrences. There are 96 sets, covering \(m=0,1\), \(r_*=4,12\), \(\beta=.60,.75,.90,1.10\), and \(k=16,32,64,96,128,192\); every case has 128- and 256-node quadrature. These are floating-point controls, not curved-star spectra or numerical certificates of the lemma.

| Flat massive at \(r_*=4\) | \(k=32\) | \(k=128\) | \(k=192\) |
|:---|---:|---:|---:|
| Below turn, \(\beta=.75\) | \(2.72\times10^{-6}\) | \(3.58\times10^{-17}\) | \(1.38\times10^{-24}\) |
| Nearer turn, \(\beta=.90\) | \(6.23\times10^{-3}\) | \(2.62\times10^{-5}\) | \(5.09\times10^{-7}\) |
| Beyond turn, \(\beta=1.10\) | 1.06 | 4.52 | 7.03 |

The above-turn control matters: a blanket high-angular suppression claim would be wrong even in flat space. The theorem is a local sub-barrier bound; the residual high-high sector includes the turning region and arbitrarily large energies. It does not assert equal suppression rates for individual bound or scattering modes or prove the finite correction is small enough for gravity.

**Consequence for Issue #14.** The difficult massive escape-threshold and discrete sectors are included in the bounded correction for every fixed probe: for \(m>0\), sufficiently large angular indices put a whole neighborhood of threshold below \(\Omega=\nu k\); at finitely many smaller indices that bounded-frequency neighborhood alone, and its Gaussian cross term with all higher frequencies, are also trace class by the local evaluation and band argument without an angular limit. In fact the same proof permits raising \(\Omega\) to \(\max(\nu k,W_0)\) for any fixed \(W_0\), because this changes only finitely many channels. Thus the next proof may restrict to \(\omega>\max(2m,\nu k)\). Relate the outgoing normalizer in the massive high-frequency region to local turning bounds without assuming a monotone Schwarzschild tail. No new result about noise, moving rays, interacting or pair sectors, conserved backreaction, ordinary collapse, or sustained expansion.

**References and dependencies.** [CP179 static background](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/200), [CP182 stress conventions](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/203), [CP189 massless comparison](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/210). The radial reduction is standard; see [Finster, Smoller and Yau, Einstein–Dirac](https://arxiv.org/abs/gr-qc/9801079) and [Brunnhuber et al., singular Weyl–Titchmarsh–Kodaira theory for one-dimensional Dirac operators](https://arxiv.org/abs/1305.3099). The localization mechanism is an elliptic forbidden-region estimate, related to Agmon methods; no general priority claim. Reproduce controls with `python verify.py`; machine data, environment and failure criteria are supplied.
