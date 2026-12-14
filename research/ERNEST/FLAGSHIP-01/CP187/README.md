# Ernest Flagship 01 · CP187 · No all-angle directional stress floor, even in flat space
**December 14, 2026 UTC · Refs #14**

**KISS.** The lower bound for any one fixed angular channel does not survive if the channel can change. On a fixed sphere in flat spacetime, one ordinary free electron can give an arbitrarily negative Gaussian time-averaged radial null stress in either chosen direction, separately, if its energy is allowed to grow. It uses coherent frequencies around a radial wave zero at increasingly large angular momentum. For longer averages even every two-frequency positivity test in the limiting model can pass. The full coherent packet still gives a negative result. This does not show that both light directions can reverse, or that matter in a star can produce this effect.

## 1. The full directional kernel near the first radial zero

Use flat spacetime, fixed radius \(r>0\), one positive-frequency free Dirac electron of fixed rest mass \(m\ge0\) and no energy cap. Normalize the null vectors to unit time component in the static frame. Average over the centered Gaussian of standard deviation \(\sigma>0\) in static proper time. The observable is the ordinary-electron contribution to the vacuum-normal-ordered null stress, not a null-ray average. Take positive angular index \(\kappa=\ell\) tending to infinity and \(\nu=\ell+1/2\).

Set \(z=pr\) for radial momentum \(p\), let \(g(z)=zj_\ell(z)\), and let \(z_0=j_{\nu,1}\) be its first positive zero (the first zero of \(J_\nu\)). Put \(x=z-z_0\), \(g'_0=g'(z_0)\). From the exact Bessel equation,
\[
 g''+\left[1-\frac{\ell(\ell+1)}{z^2}\right]g=0.
\]
The [large-order zero and derivative expansions](https://dlmf.nist.gov/10.21#viii), or [the Airy turning expansion](https://dlmf.nist.gov/10.20), give \(z_0=\nu+O(\nu^{1/3})\) and
\[
 |g'_0|^2\sim \pi\,2^{1/3}\,\mathrm{Ai}'(a_1)^2\,\nu^{-1/3},
\]
where \(a_1<0\) is the first zero of \(\mathrm{Ai}\). Indeed \(g'_0=\sqrt{\pi z_0/2}\,J_\nu'(z_0)\) and \(J_\nu'(z_0)\sim-2^{2/3}\nu^{-2/3}\mathrm{Ai}'(a_1)\). On any fixed compact interval in \(x\), the scalar ODE coefficient is \(O(\nu^{-2/3})\). Integrate the ODE from \(g(z_0)/g'_0=0\), \(g'(z_0)/g'_0=1\) to get \(g/g'_0=x+O(\nu^{-2/3})\), \(g'/g'_0=1+O(\nu^{-2/3})\), uniformly there. The second real component is \(h=(p/(E+m))(g'+\ell g/z)\), where \(E=\sqrt{p^2+m^2}\); thus \(h/g'_0=x+1+O(\nu^{-2/3})\). The momentum-normalized radial column includes the factor \(\sqrt{(E+m)/(\pi E)}\). The physical column on the sphere additionally has \(1/r\).

Use the complete [directional midpoint stress matrix](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/204), with \(t=(E+E')/2\):
\[
 2t(I+s,iJ)+M,\quad J=\begin{pmatrix}0&1\\-1&0\end{pmatrix},\quad
 M=\begin{pmatrix}-m&-\ell/r\\-\ell/r&m\end{pmatrix},\qquad s\in\{-1,1\}.
\]
It tends to \(2I+2s iJ-X\) after division by \(z_0/r\), with \(X_{12}=X_{21}=1,X_{11}=X_{22}=0\). It is essential to keep its positive and negative terms together. Let \(y=x+1/2\), so the local leading real spinor is \(v(y)=(y-1/2,y+1/2)\). Its full bilinear and the smearing factor tend to
\[
 K_s(y,y')=\left(\frac32+2yy'+2s i(y-y')\right)
             e^{-b^2(y-y')^2/2},\qquad b=\sigma/r.
\]
This follows since for bounded \(y,y'\), \(E-E'\to(y-y')/r\). The convergence is uniform on fixed compact two-frequency rectangles; the statement does not use a global large-order approximation.

\newpage

## 2. Every pair may pass even though a coherent packet fails

The two-point test for the **limiting** kernel compares off-diagonal squared modulus to the diagonal product. Since \(\det(2I+2s iJ-X)=-1\) and \(\det(v(y),v(y'))=y-y'\) up to sign, that ratio is exactly
\[
 \left(1+\frac{(y-y')^2}{D(y)D(y')}\right)e^{-b^2(y-y')^2},\quad D(y)=\frac32+2y^2 .
\]
For \(b\ge2/3\) the ratio is at most one by \(D(y)D(y')\ge9/4\) and \(\log(1+u)\le u\). For \(b<2/3\), opposite points arbitrarily near zero give a ratio greater than one. Thus \(2/3\) is the exact cutoff of this **diagnostic**, not the cutoff for negativity.

**Full-packet identity.** Let \(\psi(\tau)=(2\pi)^{-1/2}\int e^{-iy\tau}\varphi(y)dy\) and let \(w_b\) be the normalized time Gaussian with standard deviation \(b\). Inserting its characteristic function into the kernel gives
\[
 \langle\varphi,K_s\varphi\rangle
 =2\pi\int w_b(\tau)\left[
 2|\psi'|^2+\tfrac32|\psi|^2+2s\frac{d|\psi|^2}{d\tau}
 \right]d\tau
 =2\pi\int w_b(\tau)\left[2|\psi'+s\psi|^2-\tfrac12|\psi|^2\right]d\tau .
\]
The sign of the derivative agrees with the phase convention in the transform. This is the full expression, not an estimate dropping the positive stress. Choose the normalized Gaussian \(\psi(\tau)=(\pi B^2)^{-1/4}e^{-(\tau+sB^2)^2/(2B^2)}\), for instance \(B^2=3b^2+1\). It obeys \(\psi'+s\psi=-\tau\psi/B^2\). In the weight \(w_b|\psi|^2\), the normalized distribution of \(\tau\) has variance \(v=b^2 B^2/(B^2+2b^2)\) and mean \(-2s v\). In particular \(\mathbb E(\tau^2)\le b^2+4b^4\); with the chosen \(B\) the stronger exact formula gives
\[
 \frac{\mathbb E(\tau^2)}{B^4}
 =\frac{b^2}{B^2(B^2+2b^2)}+\frac{4b^4}{(B^2+2b^2)^2}<\tfrac14 .
\]
For example substituting \(B^2=3b^2+1\) leaves a numerator \(27 b^6+19 b^4+9 b^2+1>0\) in \(1-4\mathbb E(\tau^2)/B^4\) over its positive common denominator. The conclusion is strict for every finite positive \(b\). Smoothly truncate \(\varphi\) in frequency to a sufficiently large fixed compact interval and renormalize: convergence in Schwartz topology preserves the strict negative value. No non-normalizable state is needed, even for a very broad Gaussian gate.

## 3. One electron, with rotational invariance, and diverging deficit

Translate this compact packet to momentum \(p=(y+z_0-1/2)/r\), including a \(\sqrt r\) normalization to give unit norm in \(dp\). All momenta are positive for large \(\ell\). Give equal probability to the \(2\ell\) magnetic states of that one electron (a rotationally invariant density operator). The sum of angular probability densities for the multiplet is \(2\ell/(4\pi)\); after averaging this yields \(1/(4\pi)\), not a growing angular degeneracy. It is a valid one-particle state, satisfies Pauli exclusion, and has finite energy for every \(\ell\), with energy of order \(\ell/r\) along the sequence.

Uniform kernel convergence on the compact packet then yields
\[
 \langle Q_s\rangle_\ell
 =\frac{2^{1/3}\,\mathrm{Ai}'(a_1)^2}{4\pi r^4}\,
 \nu^{2/3}\,[\langle\varphi,K_s\varphi\rangle+o(1)]\to-\infty .
\]
The prefactor includes the momentum Jacobian, the ordinary radial mode normalization and the magnetic average once. The power is a demonstrated witness, not a sharp global energy law. The opposite light direction uses the conjugate packet. No simultaneous negativity or small fluctuations are inferred. The limit changes angular channel and is consistent with every fixed-channel bound in [CP184](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/205) and [CP185](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/206).

\newpage

## 4. Falsification controls and scope

The replay uses exact spherical Bessel functions and their derivatives, bracketed turning zeros, finite momentum integrals, the full directional midpoint matrix, and a separate analytic Gaussian integral. It tests both signs and zero/nonzero rest mass, quadrature refinement, and the 2 by 2 cutoff. At \(r=1,m=0\) for one sign, selected outputs for the normalized packet are:

| \(\sigma/r\) | Scaled quadratic at \(\ell=128\) | At \(\ell=32768\) | Limiting quadratic | Physical stress at \(\ell=32768\), \(r=1\) |
|:--|--:|--:|--:|--:|
| .30 | −.29884 | −.35789 | −.35951 | −18.0802 |
| .70 | −.05709 | −.07240 | −.07281 | −3.6577 |
| 1.00 | −.01472 | −.01943 | −.01955 | −.98146 |
| 1.50 | −.001006 | −.001364 | −.001374 | −.06893 |
| 2.00 | −.00003239 | −.00004433 | −.00004465 | −.002240 |

The scaled quadratic divides out the exact turning derivative and carrier normalization, not an adjustable fit. These finite integrations are controls, not the unboundedness proof. The broad-gate example at 2 is deliberately retained despite all its limiting pair tests passing.

**Scientific decision for Issue #14.** One cannot obtain a cap-free all-angle fixed-sphere bound for this directional observable by improving the fixed-channel proof. It already fails in the flat benchmark and at particle count one. Assess resource-conditioned bounds, the opposite-direction cost carried by the same packet, and whether a prescribed curved star even preserves the turning family. Do not use this result as ordinary stellar matter, stress along a moving ray, simultaneous focusing reversal, backreaction, or sustained expansion. It does not imply a violation of a Dirac \(T_{00}\) inequality. Related context: [Fewster–Mistry's Dirac energy-density inequality](https://arxiv.org/abs/gr-qc/0307098) and [Fewster–Roman's scalar null contraction on a timelike trajectory](https://arxiv.org/abs/gr-qc/0209036) have different observables or fields. No novelty or external acceptance claim.

**Replay:** `OPENBLAS_NUM_THREADS=1 python verify.py` with NumPy and SciPy. The archive includes the full derivation, ledger, and result data.
