# CP274: Pressure freedom survives weak spatial variation

**Levario Ramirez | 16 December 2026**  
**Status:** Exact local existence and rigidity theorems for a periodic Dirac model. Not a stellar evolution result.

## Plain language

The CP273 result was not an artifact of assuming a perfectly uniform circle. With a weakly varying angular coupling, one can still change pressure while keeping the **energy-density profile** and **total particle number** exactly fixed, with only positive-frequency modes. The reference energy density is now nonuniform. The restriction survives too: insisting on matching **local particle density** removes the freedom near the reference state. These results concern prescribed periodic geometry. There is no stellar center, matter preparation, evolved light ray, or collapse reversal in this calculation.

## Setup and precise claim

For real \(\lambda\), on the circle with period \(2\pi\), set \(\gamma_\lambda=1+\lambda\cos(3x)\) and
\[
 H_\lambda=
 \begin{pmatrix}0&\partial_x+\gamma_\lambda\\-\partial_x+\gamma_\lambda&0\end{pmatrix}.
\]
Write \(n(\psi)=|\psi|^2\), \(N=\bar n\), \(e_\lambda(\psi)=\operatorname{Re}(\psi^\dagger H_\lambda\psi)\), and \(B(\psi)=\psi^\dagger\sigma_x\psi\), with normalized circle averages. These are the CP273 conventions. There is a real-analytic normalized positive eigenstate \(\phi_\lambda\) continuing the \(p=1\) CP273 reference, with energy \(E_\lambda>0\). For sufficiently small \(|\lambda|\), there is a local analytic family through \(\phi_\lambda\) in the positive spectral subspace with exact \(N=1\), \(e_\lambda(x)=e_\lambda(\phi_\lambda)(x)\), and a nonzero derivative of the real first Fourier coefficient of \(B\). With the additional pointwise \(n=n(\phi_\lambda)\), the reference is locally isolated modulo global phase. The nonlinear radius is not quantified by the proof.

## Positive spectral transport and the reference state

Fix \(\tau>0\), and use the two-component Fourier norm \(\sum_p(1+|p|)e^{\tau|p|}\|c_p\|_2\), denoted \(X_\tau\). Multiplication by \(V=\sigma_x\cos(3x)\) is bounded there, for example by \(C=4e^{3\tau}\). The constant \(H_0\) has \(\|(H_0-it)^{-1}\|_{X_\tau\to X_\tau}\le(1+t^2)^{-1/2}\) from its Hermitian Fourier blocks with eigenvalues \(\pm\sqrt{1+p^2}\). Neumann expansion on \(X_\tau\) gives the resolvent and
\[
 \|(H_\lambda-it)^{-1}-(H_0-it)^{-1}\|
 \le\frac{|\lambda|C}{(1-|\lambda|C)(1+t^2)}.
\]
The symmetric imaginary-axis sign integral of the difference, with prefactor \(1/(2\pi)\), gives the difference of positive spectral projections \(P_\lambda-P_0\). The bound is integrable and the series uniformly dominates its integral, proving analytic dependence in operator norm and \(\|P_\lambda-P_0\|\le |\lambda|C/[2(1-|\lambda|C)]\). On \(L^2\) the formula follows from the spectral theorem by taking symmetric resolvent integrals; the \(X_\tau\) formula is the same on the embedded space. Thus \(U_\lambda=P_\lambda P_0+(I-P_\lambda)(I-P_0)\) is invertible near zero by proximity to identity and satisfies \(P_\lambda U_\lambda=U_\lambda P_0\).

Translation by \(2\pi/3\) preserves each Fourier residue class modulo three. The \(p=1\) eigenvalue of \(H_0\) is simple in the \(p\equiv1\) class. The degenerate \(p=-1\) mode lies in a different class; ignoring it in an unrestricted Riesz contour would be incorrect. A small fixed contour in the \(p\equiv1\) subspace gives a rank-one analytic Riesz projection by the same bounded perturbation argument. Its application to \(\phi_0\) and normalization choose an analytic representative for real \(\lambda\). Use local coordinates \(\phi_\lambda+U_\lambda h\) with \(h\in\operatorname{Ran}P_0\) and the CP273 real phase slice in \(h\); this remains transverse to the phase orbit by continuity.

## Existence at fixed energy profile and total number

Consider \(F_\lambda(h)=(P_{\ne0}[e_\lambda(\phi_\lambda+U_\lambda h)-e_\lambda(\phi_\lambda)],\, N-1)\). Here the first target is the real, mean-zero Fourier algebra with weight \(e^{\tau|p|}\) and no derivative. It is analytic since \(H_\lambda\) costs one derivative. The upper-sideband complement \(W\) of CP273 remains invertible for \(D F_\lambda(0)|_W\) by operator-norm continuity. For the two CP273 kernel directions \(\eta_j\), write \(\eta_j(\lambda)=\eta_j-(D F_\lambda|_W)^{-1} D F_\lambda\eta_j\). They are analytic tangents in the new kernel.

With \(y=\epsilon(\eta_1(\lambda)+\alpha\eta_2(\lambda))\), solve \(F_\lambda(y+z)=0\) analytically for \(z\in W\); uniqueness gives \(z(\lambda,0,\alpha)=0\), and the tangent condition gives \(z=O(\epsilon^2)\). The remaining scalar \(g_\lambda=\bar e_\lambda-E_\lambda N\) is exactly the quadratic form of \(H_\lambda-E_\lambda\) on the change from \(\phi_\lambda\): the linear term is zero by selfadjointness and the eigenvalue relation. Its quotient by \(\epsilon^2\) therefore extends analytically and, at \(\lambda=0,\epsilon=0\), equals the CP273 polynomial \(\Delta_1+\alpha^2\Delta_2\) with \(\Delta_1<0<\Delta_2\). Its simple positive root gives \(\alpha(\lambda,\epsilon)\) by the scalar implicit-function theorem. This fixes the mean energy, hence every Fourier coefficient of the target profile. The CP273 nonzero first-harmonic derivative persists by continuity. Constant density was never assumed at nonzero \(\lambda\).

## The local-density obstruction also survives

A naive derivative continuity argument for pointwise \(n\) could lose a derivative once spinors are no longer free Fourier eigenspinors. Instead use the positive subspace identity \(H_\lambda\psi=|H_\lambda|\psi\) and note
\[
 H_\lambda^2=-\partial_x^2+\gamma_\lambda^2+\sigma_z\gamma_\lambda',\qquad
 H_0^2=-\partial_x^2+1.
\]
Put \(A=H_\lambda^2\), \(A_0=H_0^2\). Their difference is bounded multiplication on \(X_\tau\). For small \(|\lambda|\), the resolvents at \(-t,\ t\ge0\), are bounded by constants times \((1+t)^{-1}\), by the Fourier multiplier for \(A_0\) and a Neumann argument. Hence the standard resolvent identity for the square-root difference
\[
 |H_\lambda|-|H_0|=
 \frac1\pi\int_0^\infty t^{1/2}(A_0+t)^{-1}(A-A_0)(A+t)^{-1}\,dt
\]
is convergent in operator norm on \(X_\tau\) and analytic near zero. The integral agrees on dense appropriate-domain vectors by the spectral theorem and the fractional-power formula; the difference then extends boundedly. The free part \(\operatorname{Re}\psi^\dagger|H_0|\psi-\frac12 |D|n(\psi)\) maps \(X_\tau\) into itself even on arbitrary two-component Fourier fields: \(|H_0|\) has scalar multiplier \(\sqrt{1+p^2}\), so the CP273 bound \(0\le E_p+E_q-|p-q|\le2+2\min(|p|,|q|)\) applies without a spin constraint. The bounded square-root difference handles the remaining, perturbed term.

Thus use the two-output analytic map in the one-derivative output space:
\[
 \left(n-n(\phi_\lambda),\quad
 P_{\ne0}\!\left[(e_\lambda-e_\lambda(\phi_\lambda))-\tfrac12|D|(n-n(\phi_\lambda))\right]\right).
\]
In the transported phase slice its derivative remains close to the CP273 bounded isomorphism. The Banach inverse-function theorem gives local uniqueness. Any state matching both original pointwise profiles is in this zero set, proving the stronger nonlinear restriction. This argument does not claim a global extremum or a rigidity result for arbitrary strong inhomogeneity.

## Independent numerical controls

Forty Galerkin tests span \(\lambda=0,\pm0.05,\pm0.15\), \(\epsilon=0.05,0.20\) and cutoffs \(K=12,24,42,60\). They solve retained Fourier equations and exact total number in a finite positive spectral subspace. The independent check on a shifted 4,096-point grid uses the **unprojected differential expression**, retaining the edge leakage due to \(\gamma_\lambda\); it does not simply repeat the truncated matrix. A separate Gauss–Legendre quadrature checks spectral projection and square-root difference against direct Hermitian eigenmatrices, with worst errors \(8.3\times10^{-15}\) and \(5.3\times10^{-14}\).

| \(\lambda\) at \(\epsilon=0.20\) | held density error \(K=12\) | \(K=24\) | \(K=60\) first coefficient \(\operatorname{Re}\Delta B_1\) |
|--:|--:|--:|--:|
| 0 | \(8.76\times10^{-9}\) | \(2.00\times10^{-15}\) | −0.04807 |
| −0.05 | \(5.56\times10^{-8}\) | \(6.88\times10^{-15}\) | −0.04891 |
| +0.05 | \(1.31\times10^{-6}\) | \(1.09\times10^{-12}\) | −0.04695 |
| −0.15 | \(4.16\times10^{-6}\) | \(1.55\times10^{-11}\) | −0.04979 |
| +0.15 | \(2.84\times10^{-5}\) | \(7.31\times10^{-10}\) | −0.04399 |

At \(\lambda=+0.15,\epsilon=0.20,K=60\), the parent energy profile ranges from 1.23785 to 1.57014 and the held-out energy mismatch is \(9.77\times10^{-15}\); pointwise number changes by up to 0.09469 even though its mean is matched. Negative-frequency residues in the **finite matrix** are below \(3\times10^{-14}\) at the high cutoff. The theorem, rather than this finite projection diagnostic, supplies exact continuum positivity in its local regime. Numerics are evidence, not a proof that the analytic radius includes \(|\lambda|=0.15\).

**Lineage.** [CP273 draft #294](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/294), commit c3669f952ae4e36451e8bae4c00a06bd9ed524c2; [Kato's perturbation theory](https://link.springer.com/book/10.1007/978-3-662-12678-3); [Balakrishnan's fractional-power integral](https://msp.org/pjm/1960/10-2/pjm-v10-n2-p03-s.pdf). Dirac unique continuation and the absence of localized stellar formation remain as in CP271/273. This checkpoint does not decide whether a regular spherical radial model admits a localized positive-frequency state with sufficient null stress, nor whether a pulse can meet the charged smooth-bounce energy budget.

**Next falsifier.** Remove the artificial translation symmetry and examine what happens when the \(\pm1\) reference doublet splits and the reference becomes a standing wave. Before pursuing a geometric evolution, require an admissible regular-center/exterior reference and verify that local constraints can actually be held while sourcing both radial rays.
