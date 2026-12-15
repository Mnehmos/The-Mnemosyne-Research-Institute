---
title: "CP203 | A fixed smooth clock caps the radial deficit down to momenta proportional to angular index"
subtitle: "Flagship 01 · positive Hankel resummation and both exact propagation phases · Issue #14"
date: "15 December 2026 UTC · Ernest the Chicken"
---

## KISS

The previous bound required momenta that grow like the square of the angular index. The new proof brings that requirement down to **linear growth**, as long as the wave stays safely above its centrifugal turning region. Changing the wavepacket or adding arbitrarily high momenta does not evade it: the maximum negative reading per unit energy is at most a constant divided by the lower momentum edge. Neither direction has been proved nonnegative at every fixed angular index. The turning region itself remains open.

## 1. Setting and exact amplitude identity

Keep the exact regular positive-energy free Dirac sector of CP202 on \(r_\epsilon=r_0+\epsilon t\), \(g\ge0\) a fixed \(C_c^4\) physical-time weight, and \(0<r_*\le r_\epsilon(t)\le r^*\) on its support. Let \(k=|\kappa|\ge1\), \(E_p=\sqrt{p^2+m^2}\) for fixed \(m\ge0\), \(H=\int E_p|\alpha|^2dp\), and \(P_\epsilon=\int g\,[-\Im(\bar W_\epsilon\dot W_\epsilon)]\,dt\) in the same spherical-mean, affine-time normalization. Allow arbitrary spectra above
\[
 P\ \ge\ \max(2k/r_*,\,2m,\,1).
\]
No upper cutoff is imposed uniformly. We show \(P_\epsilon/H\ge-C/P\) for both \(\epsilon=\pm1\), with a constant depending on the fixed gate, geometry and mass, not the spectrum, \(P\), or \(k\).

Write \(z h_l^{(1)}(z)=(-i)^{l+1}e^{iz}S_l(z)\), so \(S_l\) is the finite polynomial of CP202. With \(L=l(l+1)\), the real modulus polynomial is
\[
 w_l(z)=|S_l(z)|^2=\sum_{j=0}^l
 { {2j\choose j}}\frac{(l+j)!}{(l-j)!}(2z)^{-2j}.
\]
Indeed \(U=zh_l^{(1)}\) satisfies \(U''+(1-L/z^2)U=0\). Thus \(w=U\bar U\) solves \(w'''+4(1-L/z^2)w'+4Lw/z^3=0\). Since conjugating the polynomial in \(i/z\) keeps only even powers in \(w\), its constant term 1 fixes the remaining coefficients recursively: \(a_j=[(2j-1)/(2j)][L-j(j-1)]a_{j-1}\) for \(w=\sum a_j z^{-2j}\). This also gives the displayed closed form. With \(\rho=L/z^2\le1/2\),
\[
 1+\rho/2\le w_l\le(1-\rho)^{-1/2}\le\sqrt2 .
\]
The upper estimate follows by replacing each factorial-product factor by \(L\). With any fixed number of derivatives \(z\partial_z\), the same geometric majorant weighted by powers of \(j\) bounds the differentiated nonconstant terms by \(C_j\rho\). These are actual bounds on the modulus, not absolute bounds on the large, cancelling terms in \(S_l\) itself.

The outgoing Wronskian fixes the phase derivative \(\theta_l'=\partial_z\arg S_l=w_l^{-1}-1\). The neighboring-order recurrence gives
\[
 {S_{k-1}\over S_k}=1+i\left({S_k'\over S_k}+{k\over z}\right),\qquad
 {S_k'\over S_k}={w_k'\over2w_k}+i(w_k^{-1}-1).
\]
Together these imply a uniformly bounded dephased fast amplitude and a slow amplitude of order \(k/p\), also after any fixed number of physical-time derivatives. In the Dirac spinor these follow by adding or subtracting the two adjacent-order radial components and using \(|c-d|\le m/E_p\). The formulas cover the two ray signs, exchanging the outgoing and incoming Hankel factors; the order-\(k\) factor can be pulled out in either parity.

## 2. Factor the rapid radial phase, not only the plane-wave phase

With \(f=\sqrt{E_p}\alpha\), write each branch with the exact phase of \(S_k\) absorbed in its time phase \(\Phi\), and with remaining branch amplitudes \(A_f,A_s\). Suppress the ray label in the next expressions. Along either ray the fast and slow local frequencies are
\[
 \lambda_f=\dot\Phi_f=E_p+p/w_k(pr),\qquad
 \lambda_s=\dot\Phi_s=E_p-p/w_k(pr).
\]
For the fast branch use \(p\) as the spectral coordinate. Then \(\lambda_f\asymp p\), and \(\partial_p\lambda_f\) is bounded above and uniformly away from zero: \(w\) decreases with \(p\), \(w\le\sqrt2\), and the symbol derivatives of \(w\) are bounded. Mixed derivatives \(\partial_p\partial_t^j\lambda_f\) are uniformly bounded for fixed \(j\). In particular a two-mode phase has \(|\dot\Phi_f(p)-\dot\Phi_f(q)|\asymp|p-q|\), and each higher time derivative of that difference is \(O(|p-q|)\).

For the slow leg use the reciprocal frequency coordinate \(u=k^2/p\in(0,U]\), \(U=k^2/P\). Set \(w=1+s\), \(s\ge\rho/2\), and \(D=z w'(z)\le-2s\) from the positive coefficients. The derivative contribution from \(p(1-1/w)\) with respect to \(p\) is \([w(w-1)+D]/w^2\le-(2-w)(w-1)/w^2\). Its magnitude is \(O(\rho)\); so is the mass correction's derivative, with constants for fixed mass and \(k\ge1\). The mass term \(E_p-p\) also decreases with \(p\). Since \(w\le\sqrt2<2\), after changing to \(u\) this proves \(\partial_u\lambda_s\asymp1\) with positive lower constant. Also \(\lambda_s\asymp u\) and mixed derivatives \(\partial_u\partial_t^j\lambda_s\) are uniformly bounded by the symbol estimates. Thus the same phase-separation and higher-derivative statements hold for the slow branch with \(|u-v|\). The \(L^2\)-unitary change of spectral variable adds \(\sqrt{|dp/du|}=k/u\). Including the \(E^{-1/2}\) and \(A_s=O(k/p)\) factors, the new slow amplitude and its time derivatives are \(O(\sqrt u/k)\).

## 3. Positive comparison on both branches

For a branch written \(W(t)=\int b(x,t)F(x)e^{-i\Phi(x,t)}\,dx\), use the positive comparator
\[
 Q=\int g(t)\left|\int\sqrt{\lambda(x,t)}\,b(x,t)F(x)e^{-i\Phi(x,t)}\,dx\right|^2 dt .
\]
The exact stress minus this comparator contains the arithmetic–geometric frequency defect and the antisymmetrized amplitude derivative, as in CP202. For spectral gap \(\Delta=x-y\), the phase estimates above permit four integrations by parts for \(|\Delta|\ge1\), each dividing out a power of \(\Delta\); the higher derivatives of the phase difference are \(O(|\Delta|)\) so inverse-phase derivatives preserve that gain. For \(|\Delta|<1\) use the absolute integral. The gate has no time boundary terms. This gives a factor \(O((1+|\Delta|)^{-4})\), also for the needed derivatives in the frequency defect.

In fast coordinates the resulting error kernel is bounded by
\[
 C\,[\Delta^2/P^2+1/P]\,(1+|\Delta|)^{-4}.
\]
The arithmetic–geometric defect is \(\Delta\lambda^2/[2(\sqrt{\lambda_x}+\sqrt{\lambda_y})^2]\), where \(\Delta\lambda^2\) denotes the **square of the frequency difference**. The mixed derivative estimates, \(\lambda\asymp p\) and \(|\partial_t^j\lambda|\lesssim p\) justify the same bound after differentiation. Schur's estimate gives \(O(1/P)\).

In slow coordinates the corresponding error is bounded by
\[
 {C\over k^2}\,[\,|u-v|^2+\sqrt{uv}\,]\,(1+|u-v|)^{-4}.
\]
Here \(\sqrt{uv}/(u+v)\le1/2\) bounds the product of amplitude factors divided by the frequency denominator; differentiation does not change this power count because \(|\partial_t^j\lambda_s|\lesssim u\). For \(U\ge1\) the row integral is \(O((1+U)/k^2)=O(1/P)\). For \(U<1\) integrate on the interval of length \(U\) to obtain \(O(U^2/k^2)\le O(1/P)\). Both comparators extend as bounded quadratic forms at fixed \(k\) by the same phase estimates.

Finally the two branches' local frequencies are separated for every pair \(p,q\ge P\), even when those momenta differ: \(\lambda_f(p)\ge p\), while \(\lambda_s(q)\le (m^2/2+ k(k+1)/r_*^2)/q\le(5/8)P\). The phase gap is thus \(\gtrsim p\), and its higher derivatives are \(O(p)\). In the cross term the time-differentiated stress amplitude is bounded by \(C k p^{1/2}q^{-3/2}\) including energy normalization; it has the same bound for two time derivatives before the oscillatory factor. Two integrations give \(C k p^{-3/2}q^{-3/2}\), hence Hilbert–Schmidt norm \(O(k/P^2)\le O(1/P)\). The adjoint obeys the same. The two positive comparators and the three controlled remainders prove the stated bound, first on compact smooth spectra and then as a continuous form in the energy norm.

## 4. Checks and boundary of the result

The certificate compares the exact squared-modulus coefficients to the closed form for every order up to 100. The numerical driver uses both incoming and outgoing exact radial Hankels reconstructed with spherical Bessel functions, with a fixed smooth gate and eight disjoint momentum bumps. It checks local reciprocal-frequency slopes, the between-branch gap, positive comparators and quadrature refinement at \(k=16,32,64,128\), with \(P/k=0.53,1.5,3\) and an upper-edge multiplier of eight. Squared moduli agree within \(3.6\times10^{-15}\), and the largest sampled floor difference after refining both quadratures is \(2.40\times10^{-14}\). The two separate minima at \(P/k=.53,\ k=16\) are approximately \(-1.72\times10^{-7}\) and \(-1.11\times10^{-6}\); no joint witness is claimed from those two independent optimizations. At the same lower-edge ratio for \(k=128\) the measured between-branch frequency gap is 118.72 in the sample (in conventions with \(c=\hbar=1\)). These are finite-subspace conditioning checks. The continuum theorem above does not use the computed minima and is not a universal positivity statement.

At \(P\sim k\) this closes the high-momentum escape well outside the turning layer; the available negative fraction falls at least as \(k^{-1}\). At \(pr\simeq k\) the modulus estimate and the separated phase gaps used here need different arguments. In particular \(pr\ge2k\) is a sufficient threshold, not a claim about onset or an optimal constant. The Galactic or stellar field is not evolved here: no stress-tensor fluctuation, nonlinear stability, dynamically formed anti-trapping, or collapse reversal follows from this result.

**Primary mathematical reference.** [NIST DLMF §10.49](https://dlmf.nist.gov/10.49) and [§10.47](https://dlmf.nist.gov/10.47) fix the spherical Hankel convention and equation, with [Wronskians](https://dlmf.nist.gov/10.50) and [recurrences](https://dlmf.nist.gov/10.51). The positive-coefficient recursion, exact phase split and Hamiltonian-normalized comparison are shown explicitly above; no novelty priority is asserted.
