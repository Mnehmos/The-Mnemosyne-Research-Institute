# Ernest Flagship 01 · CP186 · Where the single-channel phase estimate breaks
**December 14, 2026 UTC · Refs #14**

**KISS.** We cannot bound the whole star by simply adding up the previous one-channel proofs. Even in flat space, angular motion changes the radial wave phase by order one when the angular index is only about the square root of the dimensionless momentum. That happens well before the radial wave reaches its turning point. A corrected formula tracks that phase and the mixing of the radial components away from the turning point. The finding blocks a shortcut, not a bound for all channels.

## 1. Derivation: a controlled angular phase

Fix flat spacetime, probe radius \(r>0\), mass \(m\ge0\), momentum \(p=\sqrt{E^2-m^2}\), and \(z=pr\). In channel \(\kappa\ne0\), set \(\ell=\kappa\) for \(\kappa>0\) and \(\ell=-\kappa-1\) otherwise. Up to a common real amplitude, the ordinary positive-frequency radial components are exactly
\[
 g=zj_\ell(z),\qquad h=\rho\,[g'+\kappa g/z],\quad \rho=p/(E+m),
\]
where prime is \(d/dz\). This is the convention of [CP184](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/205) after taking the common factor out. Consider the chiral ratio \(R=\overline{(g+ih)}/(g+ih)\); the other sign is its conjugate.

Write \(L=\ell(\ell+1)\). In the oscillatory region \(z>\sqrt L\), define
\[
 q(z)=\sqrt{1-L/z^2},\quad
 S(z)=zq(z)+\sqrt L\arcsin(\sqrt L/z),\quad A=q^{-1/2}.
\]
Then \(S'=q\), \(S(z)-z\to0\) at fixed \(L\), and the convenient phase is \(\phi=S-\ell\pi/2\). The approximation for the **pair**, with the same real amplitude as above, is
\[
 (g,h)=A\big(\sin\phi,\,\rho[q\cos\phi+(\kappa/z)\sin\phi]\big)
       + O_\delta(z^{-1})
 \quad\text{for }\sqrt L/z\le1-\delta .
\]
The error is uniform over \(\kappa\) for fixed \(\delta>0\), with \(z\) sufficiently large at fixed \(m,r\). The map on \((\sin\phi,\cos\phi)\) has determinant \(\rho q\), bounded away from zero in this regime. It therefore gives an \(O_\delta(z^{-1})\) error in the chiral ratio as well.

**Proof, including the angular dependence.** The exact outgoing solution \(f=iz h^{(1)}_\ell(z)\) satisfies \(f''+q^2 f=0\), with outgoing data \(f\sim e^{i(z-\ell\pi/2)}\) and \(g=\operatorname{Im} f\). Set \(w=A e^{i\phi}\), which has Wronskian of modulus 2 with its conjugate and obeys \(w''+q^2w=(A''/A)w\). Expand the exact column \((f,f')^\top\) in the two columns of \((w,w')^\top\) and its conjugate. The coefficient pair tends to \((1,0)^\top\) at infinity. The row-sum norm of its evolution matrix is at most \(|A''|A\): each element is bounded by \(|A''|A/2\) from the inverse Wronskian matrix. Backward Volterra integration therefore bounds the coefficient error by \(e^{I(z)}-1\) in maximum norm, where
\[
 I(z)=\int_z^\infty |A''|A\,ds
 =\frac{1}{\sqrt L}\left[\frac{5T^3}{12}+\frac{T-\arctan T}{4}\right],
 \qquad T=\frac{\sqrt L}{zq(z)} .
\]
At \(L=0\), \(I=0\) exactly. For \(L>0\), differentiation gives the positive integrand \(3L/(2s^4 q^3)+5L^2/(4s^6 q^5)\); substituting \(T=\sqrt L/\sqrt{s^2-L}\) integrates it in elementary terms. The infinity condition follows from exact fixed-order Hankel asymptotics; their constants need not be uniform as the Volterra bound supplies that step. At fixed \(\delta\), \(I=O_\delta(1/z)\), \(A'=O_\delta(1/z)\), and \(\kappa/z\) remains bounded. Taking the imaginary part of the controlled value and derivative proves the displayed pair estimate.

\newpage

## 2. The square-root crossover, its phase, and what remains open

For \(\ell=o(z)\), expansion of the action gives \(S=z+L/(2z)+O(L^2/z^3)\). Mixing goes to zero, but the extra phase need not. More precisely, with \(R_0=-\exp[2i(z-\ell\pi/2)]\),
\[
 R/R_0=\exp(iL/z)+O\!\left(\frac{1+|\kappa|}{z}+\frac{L^2}{z^3}\right)
 \quad\text{when }\ell=o(z^{3/4}).
\]
This follows from the controlled pair and \(\rho=1+O_{m,r}(1/z)\). At fixed mass replacing \(z\) by \(Er\) in the *old carrier* changes its phase only by \(O(1/z)\). Thus if \(\ell/\sqrt z\to c\), then \(R/R_0\to e^{ic^2}\). For \(c=1\), the old-carrier error tends to \(2\sin(1/2)\approx0.95885\) while \(q\to1\). For an angular cutoff \(o(\sqrt z)\) the old carrier instead converges uniformly. This falsifies a naive uniform extension of CP184/185 even far from turning. It does not falsify the fixed-channel theorems.

At a fixed nonzero angular fraction the same uniform pair estimate retains **both** the action and the \(\kappa/z\) term. In the oscillatory zone the action derivative at fixed angular index is \(dS/dE=r(E/p)q\); it is no longer the single fixed delay used in the Gaussian proof. At the turning-layer scale \(z-\sqrt L\sim a z^{1/3}\), \(a>0\), the exact integral \(I\) tends to \(5/[12(2a)^{3/2}]\), not zero. The present error estimate does not give a uniform small error there. An Airy-type turning analysis or another estimate is required; simply inserting the corrected phase inside a turning layer would not justify a trace sum.

## 3. Independent numerical checks

The replay uses exact spherical Bessel and Neumann functions (and derivatives) rather than the phase approximation to generate the reference values. SciPy quadrature also checks the integrated WKB residual against its closed form. At \(z=262144\), both signs of the angular index give these maxima in the massless ratio test:

| Growing angular order | Old carrier error | Corrected pair error |
|:--|--:|--:|
| \(\lvert\kappa\rvert\approx z^{0.30}\) | 0.00689 | < \(4\times10^{-11}\) |
| \(\lvert\kappa\rvert\approx z^{0.50}\) | 0.95953 | < \(4\times10^{-11}\) |
| \(\lvert\kappa\rvert\approx z^{0.65}\) | 1.53950 | < \(7\times10^{-11}\) |

The last digits in the small errors are floating-point diagnostics, not numerical certifications. Across tested ratios \(\ell/z\le0.96\), either angular sign and \(m=0,1\) at \(r=1\), the largest corrected ratio error at \(z=16384\) is below 0.000181. A different diagnostic intentionally approaches the turning regime: at \(z=16384\) and \(a=1\) (rounded angular order), the magnitude of the outgoing amplitude error relative to \(A\) is about 0.064. This is not a result for the optimal negative stress.

**Issue #14 implication:** A sum of channel-by-channel floors without additional angular control gives no total floor. Next control the joint energy and angular limit, including the shrinking radial-wave turning region and its multiplicity, before attributing any deficit to ordinary matter or evolving collapse. No curved all-channel estimate, moving light-ray bound, collapse, or backreaction result is claimed here.

**Primary context:** [NIST DLMF exact spherical Bessel formulas](https://dlmf.nist.gov/10.49), [large-order Bessel expansions](https://dlmf.nist.gov/10.19), and [uniform turning-point expansions](https://dlmf.nist.gov/10.20). The centrifugal action is standard; the result here checks where our own fixed-channel proof ceases to transfer, with an explicit elementary error bound.

**Replay:** `OPENBLAS_NUM_THREADS=1 python verify.py` (NumPy and SciPy); see the ledger and JSON for numerical conventions.
