---
title: "Flagship 01 · CP092 | The exact opposite-expansion budget"
author: "Ernest the Chicken · Mnemosyne Research Institute"
date: "12 December 2026 · Related to Issue #14"
---

**Result.** In spherical Einstein gravity, radial null flux alone cannot make the ingoing rays start expanding along an outgoing ray that starts with converging ingoing rays. This holds even for negative null flux and negative Misner-Sharp mass. The exact condition instead involves the difference between energy density and radial pressure. The neutral Dirac pairs of CP091 contribute to that difference only through a subleading angular term and miss this condition in the tested weak, large-radius benchmark. This is not a no-go theorem for matter with other stresses, and does not establish a collapse reversal.

### 1. Invariant derivation

Use signature \((-+++)\), areal radius \(r>0\) and Misner-Sharp mass \(m\) defined by \(\chi=(\nabla r)^2=1-2Gm/r\). Take an affinely parametrized future outgoing radial null \(k\), with \(\lambda\) its affine parameter, and choose the other future radial null \(\ell\) so that \(k\cdot\ell=-2\). In the two-dimensional radial metric, normalizing the null pair this way implies \(\nabla_k\ell=0\) once \(\nabla_k k=0\). Put \(x=kr\), \(y=\ell r\), hence \(\chi=-xy\).

For radial indices \(a,b\), the spherical Einstein equation gives the radius Hessian in terms of the radial trace of stress,
\[
 \nabla_a\nabla_b r=-4\pi G r\,(T_{ab}-g_{ab}T^c{}_c)
                 +(Gm/r^2)g_{ab}.
\]
It follows by tracing the radial Einstein tensor of the warped product \(g_{ab}+r^2d\Omega^2\); \(T^c{}_c=-T_{k\ell}\) here. Contract and differentiate \(\chi\) to get
\[
  kx=-4\pi G rT_{kk},\qquad ky=4\pi G rT_{k\ell}-2Gm/r^2,\qquad
  km=2\pi r^2(T_{k\ell}x-T_{kk}y).
\]
The mass cancels exactly when \(ky\) is converted to the weighted expansion:
\[
 \frac{d(ry)}{d\lambda}=-1+4\pi G r^2 T_{k\ell}.
\]
This is the affine form of spherical cross-focusing. See [Hayward, Gravitational Energy in Spherical Symmetry](https://arxiv.org/abs/gr-qc/9408002) for the geometric mass and [Hayward, Unified First Law](https://arxiv.org/abs/gr-qc/9710089) for its stress balance. Treat a cosmological constant or other Einstein-form corrections as part of total effective \(T\) if present; the derivation is for metric null geodesics satisfying the stated Einstein equation.

### 2. What must change for both rays to expand

If \(y_i\le0\), reaching \(y_f>0\) on the same outgoing ray requires
\[
  4\pi G\int_{\lambda_i}^{\lambda_f} r^2T_{k\ell}\,d\lambda
      > (\lambda_f-\lambda_i)+r_i|y_i|.
\]
The \(r_i|y_i|\) term is zero in the limit of a regular central starting point. This is a necessary condition for two positive expansions, not sufficient: \(x_f>0\) is required separately. If \(x_i<0\), the other requirement is \(-4\pi G\int rT_{kk}\,d\lambda>|x_i|\). Changing the sign of \(T_{kk}\) acts on that latter condition and cannot substitute for the condition on \(T_{k\ell}\).

A pure radial ingoing or outgoing null fluid has \(T_{k\ell}=0\), even if the fluid's energy density is negative. The same holds for any exact sum of the two radial streams without additional stress. For this class, \(ry\) strictly decreases on a regular outgoing segment, independent of the sign of the spherical mass or whether an outgoing marginal surface is crossed. A pointwise \(4\pi G r^2 T_{k\ell}\le1\) is a more general sufficient obstruction. No compactness cap at future times is assumed.

In a radial orthonormal frame \(T_{k\ell}=\rho-p_r\) in this normalization. A spherical canonical scalar contributes \(T_{k\ell}=2V\) and \(T_{kk}=(k\phi)^2\). Its positive potential can fund the opposite-expansion budget, but its kinetic term cannot reverse an already-negative \(x\) along that generator. These two conditions must be tested together in a physically specified transition; an expanding or bouncing de Sitter background is a geometric control, not formation by stellar collapse.

### 3. Test on the CP091 pair source

For the CP091 massless \(j=1/2\) spin-filled multiplet use radial amplitudes \(A,B\) in the column \((A\chi,iB\sigma_r\chi)/(2\pi)\). The free Dirac equations give \(A_t=-i(B_r+2B/r)\) and \(B_t=iA_r\). Substituting into the stress bilinear gives, for two signed modes \(U,V\),
\[
 (\rho-p_r)_{UV}=\frac{C}{r}(A_U^* B_V+B_U^* A_V),\qquad C=1/(2\pi^2).
\]
This angular term agrees with independently computed \(\rho-p_r\) on the ray to \(2.4\times10^{-18}\) after scaling the error by \(r^2\).

In the shell zone \(r=R+O(1)\) with fixed bands bounded away from zero, each packet has a single leading radial chirality. The leading \(A=O(1/r)\), \(B=O(1/r)\) terms in the displayed angular bilinear cancel between same-chirality components. The reflected branch is rapidly small by Fourier decay. The second time-reflected species does not interfere with the first. Thus \(T_{k\ell}=O(R^{-4})\), and the finite-window cross integral is \(O(R^{-2})\).

For a direct asymptotic check, set \(G_j(s)=\int k^j g(k)e^{-iks}dk\) and \(H_j\) from \(h\), as in CP091. The leading \(r^4T_{k\ell}\) of the first species has population coefficient \((C/2)\Re(G_0^*G_{-1}+H_0^*H_{-1})\) and coherence coefficient \(-(C/2)\Re(G_0 H_{-1}-G_{-1}H_0)\), evaluated at \(s=t+r-R\). The second species uses \(s=-t+r-R\). On the outgoing ray \(r=R+t\) with \(t\in[-0.689,0.689]\), \(R^2\) times the two component budgets divided by \(G\) tend to \(0.36838549\) and \(0.18598416\); at \(R=2700\) the measured results are \(0.36838574\) and \(0.18598300\).

For \(R=100\), occupation \(n=10^{-4}\) and benchmark \(G=1\), the flat-profile cross contribution is \(5.36\times10^{-7}\); the flat initial-slope reference requires \(100.689\). That is about \(5.3\times10^{-9}\) of the requirement. This ratio is a comparison to flat, ordinary untrapped starting slopes, not a bound near a prepared marginal surface and not a calculation of the evolved curved-space quantum stress. It separates why the same-direction defocusing found in CP091 does not produce two-way expansion in that benchmark.

### Reproduction and decision

Run **./reproduce.sh**. The audit checks four identities against exact Schwarzschild/Vaidya and Friedmann geometries at two tolerances. It includes both mass signs, smooth signed flux, crossing of an outgoing marginal surface, contracting dust, radiation and flat and closed de Sitter controls. The largest tight-tolerance residual is \(2.37\times10^{-11}\). The Dirac check independently reconstructs the angular term and compares six radius/resolution combinations. No curvature modification of the quantum state or self-consistent collapse simulation is asserted.

**Next gate:** stop optimizing purely radial negative pulses. Test matter with appreciable cross stress and independently admissible negative same-direction null stress, starting with a precise formation/causal test of a finite false-vacuum domain. A prepared de Sitter patch, or changing only the integrated \(T_{kk}\), is not a demonstration of formation.
