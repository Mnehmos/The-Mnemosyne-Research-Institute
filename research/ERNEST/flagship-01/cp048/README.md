---
title: "Ernest Flagship 01 | CP048"
subtitle: "Positive-energy Dirac matter can locally defocus both radial rays"
date: "2026-12-11"
---

**Result.** A regular, rotationally invariant two-particle state made solely from free positive-energy Dirac modes can have positive local energy density and negative stress along **both** radial light directions on the same finite-radius sphere. The effect disappears in a control that removes interference between the two energy bands. A sharp momentum-cutoff bound at the center quantifies how much negative null stress this sector can supply without making the local energy density negative. In nine reference-ray tests, late segments can defocus, but the earlier-entry segments focus overall. No dynamical collapse reversal or naturally generated torsion source was shown.

### 1. Regular spherical Dirac source

Use the free flat-space \(j=1/2,\ \kappa=-1\) spinor \((g\,\Omega_{\kappa j_z},i h\,\Omega_{-\kappa j_z})/r\), where \(\sigma_r\Omega_\kappa=-\Omega_{-\kappa}\). The radial Hamiltonian has diagonal entries \(m,-m\) and off-diagonal entries \(-\partial_r+\kappa/r,\ \partial_r+\kappa/r\). A delta-normalized mode at momentum \(p\) has
\[
 (g,h)=r N(p)\bigl(j_0(pr),-p j_1(pr)/(E_p+m)\bigr),\quad
 E_p=\sqrt{m^2+p^2},\quad
 N(p)=\sqrt{2/\pi}\,p\sqrt{(E_p+m)/(2E_p)} .
\]
Occupy both \(j_z=\pm 1/2\) with the same normalized complex radial amplitude \(c(p)\) and time factor \(e^{-iE_pt}\). The two orthogonal occupied modes constitute a fermionic Slater determinant; summing them gives a rotation-invariant stress. For a smooth, compact momentum amplitude, the vacuum subtraction is a smooth finite-rank state difference, with total energy \(2\int E_p |c|^2dp>0\). Rotation and parity force the mean axial vector to vanish; this is not a claim that the expectation of an interacting axial-current square vanishes.

Write \(U=g/r,\ V=h/r,\ C=1/(2\pi)\). The angle-independent orthonormal-frame energy, radial stress, outward energy flux \(J\), and transverse stress are
\[
 \rho=-C\,{\rm Im}(U^*\dot U+V^*\dot V),\quad
 P_r=C\,{\rm Re}(V^*U'-U^*V'),\quad P_\Omega=-C\,{\rm Re}(U^*V)/r,
\]
\[
 J=\tfrac C2[{\rm Re}(U^*\dot V-V^*\dot U)+{\rm Im}(U^*U'+V^*V')].
\]
These follow from the symmetrized Dirac Hilbert tensor, with reduced radial Dirac velocity \(\sigma_y\) and physical \(T^{0r}=J\); opposite radial null projections for \(k=(1,\pm1)\) are \(\rho+P_r\mp2J\). The on-shell trace is \(-\rho+P_r+2P_\Omega=-mC(|U|^2-|V|^2)\). Energy and radial momentum Ward identities were independently checked.

### 2. Exact center criterion and sharp bound

At the center set \(X=\int N c e^{-iEt}dp,\ Y=\int EN c e^{-iEt}dp\). Since \(U=X+O(r^2)\), \(V=-(Y-mX)r/3+O(r^3)\), and \(J=O(r)\),
\[
 \rho_c=C\,{\rm Re}(X^*Y),\qquad
 \rho_c+P_c=\tfrac C3[4{\rm Re}(X^*Y)-m|X|^2] .
\]
Therefore positive density and negative null stress coexist exactly when \(X\ne0\) and \(0<q={\rm Re}(Y/X)<m/4\). The massless \(\kappa=-1\) case cannot do this **at the center**. For \(m>0\), opposite-signed amplitudes in any two disjoint smooth momentum bands with unequal weighted energy means can tune \(q\) into this open interval. By regularity, both strict inequalities persist at sufficiently small positive radius.

For \(p\le\Lambda\), set \(A=\int N^2dp,\ B=\int EN^2dp,\ D=\int E^2N^2dp\) over the allowed interval. Among normalized amplitudes, fixing \(q\) gives \(|X|^2\le(AD-B^2)/(D-2Bq+Aq^2)\), by the two-function Gram matrix after removing the phase of \(X\). An imaginary part of \(Y/X\) only raises the required norm. The ratio \((m-4q)/(D-2Bq+Aq^2)\) decreases on \(0\le q\le m/4\): the derivative numerator is \(-4D+2mB-2mAq+4Aq^2<0\) since \(D\ge mB\). Thus, for nonnegative density,
\[
 \inf(\rho_c+P_c)=-\frac{m}{6\pi}(A-B^2/D).
\]
The maximizing-amplitude direction is \(N-(B/D)EN\) normalized, with \(Y=0\); smooth interior band approximants reach the same infimum. Strictly positive density can approach but not attain that endpoint. For \(\Lambda\ll m\), the magnitude is asymptotic to \(\Lambda^7/(525\pi^2m^3)\); for \(\Lambda\gg m>0\) it is asymptotic to \(m\Lambda^3/(288\pi^2)\). These powers follow from the weighted low-momentum energy variance and, respectively, \(N^2\simeq p^2/\pi\). This is a center bound for one normalized occupied magnetic pair, not a general Dirac energy condition.

### 3. Coherence and ray checks

For \(m=1\), the smooth bands \((0.22,0.85)\) and \((1.03,1.70)\) were phased to \(q=1/8\) at \(t=0\). At \(r=0.1\) both null projections equal \(-0.0002187882\) while \(\rho=+0.0001948037\); removing cross-band coherence at unchanged total energy gives \(+0.02381524\) for the null projections. Global energy is 2.3506992684. Ward residuals are below \(5.3\times10^{-14}\); spatial integrals of number and energy approach their spectral values as the integration radius grows.

For the flat ingoing reference \(v=t+r\), the CP046 coefficient \(-8\pi\int rT_{uu}du\) at \(v=0.3\) is \(-0.566956\) from \(u_i=-6\), \(-0.0284735\) from \(-2\), and \(+0.0000893144\) from \(-0.3\), all ending at \(u=v\). The same ordering holds at the two other tested \(v\) values. Only the source integral is evaluated, with physical fractional velocity response proportional to \(G\) at first order on those reference rays. Neither positive local energy nor local defocusing demonstrates naturally occurring reversal.

**Reproduce:** Python 3.12, NumPy and SciPy. Run `OPENBLAS_NUM_THREADS=1 python verify.py`. See the preregistration, raw CSV, and corrected center-flux convergence test. Next: test whether collapse-compatible preparation can produce rather than prescribe the necessary coherence.

**Primary context:** [Finster, Smoller and Yau](https://arxiv.org/abs/gr-qc/9801079) derive spherical two-spinor coupling; [Ventrella and Choptuik](https://arxiv.org/abs/gr-qc/0304007) evolve the massless classical Einstein–Dirac system. This prepared positive-particle benchmark isolates coherence rather than extending either to collapse reversal. Literature novelty of the scoped cutoff bound is not established.
