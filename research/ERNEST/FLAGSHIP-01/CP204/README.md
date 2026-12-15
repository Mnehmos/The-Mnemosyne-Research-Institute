---
title: "CP204 | Smooth radial stress stays controlled at a shrinking distance from turning"
subtitle: "Flagship 01 · exact free Dirac waves in flat spacetime · Issue #14"
author: "Levario Ramirez"
date: "15 December 2026 UTC"
---

## KISS

Angular momentum creates a turning region for radial waves. CP203 controlled negative stress only well above it. Here the same control extends to **any fixed fractional distance above turning**, and even to distances that shrink with angular momentum. At one provable shrinking distance, the maximum negative reading per unit energy still falls at least as fast as the inverse square root of the angular index. The actual turning region, and what happens in a collapsing star, are not settled by this result.

## 1. Result and scope

Use the [CP203](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/blob/8e633a0a14bac49f4a8a096b96bd4b5f210a5cf2/research/ERNEST/FLAGSHIP-01/CP203/README.md#3-positive-comparison-on-both-branches) regular positive-energy free-Dirac sector and spherical-mean normalization. Along either ray \(r=r_0\pm t\), a fixed \(g\ge0\) of class \(C_c^4\) has support at radii in \([r_*,r^*]\), with \(r_*>0\). Let \(k=|\kappa|\ge1\), \(L=k(k+1)\), \(E_p=\sqrt{p^2+m^2}\) for fixed \(m\ge0\), \(H=\int E_p|\alpha|^2dp\), and \(P_\pm=\int g[-\operatorname{Im}(\bar W_\pm\dot W_\pm)]dt\). Put
\[
 \delta=1-\frac{L}{P^2r_*^2}\in(0,1),\qquad U=\frac{k^2}{P}.
\]
There are fixed constants \(C,M\) such that for \(P\ge\max(2m,1)\) and \(L\delta^3\ge M\), **both** rays obey
\[
 \frac{P_\pm}{H}\ \ge\ -\frac{C}{P}\delta^{-7/2}
\]
uniformly for all nonzero spectra in \(p\ge P\), without an upper cutoff. When also \(P\delta^{5/2}\ge1\) and \(U\delta^2\ge1\), the right-hand side improves to \(-C\delta^{-5/2}/P\). For example, \(P=\sqrt L/(r_*\sqrt{1-k^{-1/5}})\) is eventually admissible and gives \(O(k^{-1/2})\) control of the negative fraction. In fact this proportional-\(k\) choice works with any exponent \(0<a<2/5\) in place of \(1/5\), with deficit \(O(k^{-1+5a/2})\). None of these powers is asserted sharp.

## 2. Exact modulus and derivative comparison

With \(z=pr\), \(\rho=L/z^2\), \(s=1-\rho\ge\delta\), define \(D=z\partial_z\). The known squared-Hankel modulus is
\[
 w=z^2(j_k(z)^2+y_k(z)^2)=
 \sum_{j\ge0} b_j\rho^j R_j,\qquad
 b_j=\binom{2j}{j}4^{-j},\quad R_j=\prod_{n=0}^{j-1}\bigl(1-n(n+1)/L\bigr),
\]
where \(R_j=0\) beyond \(k\). This is [DLMF 10.49.17--18](https://dlmf.nist.gov/10.49.E18), rewritten; CP203 gave a recurrence derivation. The exact products and the binomial comparison \(w_0=s^{-1/2}\) have the same terms at \(j=0,1\). At \(j\ge2\),
\(0\le1-R_j\le j(j^2-1)/(3L)\)
by the product deficit bound, including the truncated terms because the sum then includes the unit deficit from \(n=k\). Thus for every fixed \(h\),
\[
 |D^h(w-w_0)|\le C_h\frac{\rho^2}{L s^{h+7/2}},
 \qquad |D^h w|\le C_h\rho\,s^{-h-1/2}\quad(h\ge1).
\]
For the first estimate, use \(b_j\lesssim (j+1)^{-1/2}\), factor \(\rho^2\), and sum \(j^{h+5/2}(1-s)^{j-2}\); the second omits the cubic product deficit and factors \(\rho\). Comparing the resulting sums with integrals of powers times \(\exp(-s j)\) proves the estimates over \(0<s<1\).

Take \(M\) sufficiently large. Then \(w\asymp w_0\) uniformly and \(1+\rho/2\le w\le w_0\). The slow geometric derivative is \(1-1/w+Dw/w^2\). Its binomial value is \(1-1/\sqrt{s}=-\rho/[\sqrt{s}(1+\sqrt{s})]\). The replacement error is at most \(C\rho^2/(Ls^{7/2})\): the reciprocal error is \(O(\rho^2/(Ls^{5/2}))\), the derivative numerator error divides by \(w^2\asymp s^{-1}\), and the remaining relative denominator error is \(O(\rho^2/(Ls^3))\). Hence the relative error in the slow derivative is \(O(1/(Ls^3))\). The mass derivative \(p/E_p-1\le0\) reinforces the sign.

## 3. Phases and symbols

From [DLMF 10.50.1](https://dlmf.nist.gov/10.50.E1) and [10.51.2](https://dlmf.nist.gov/10.51.E2), the \(S_k\) polynomial phase derivative is \(w^{-1}-1\), and
\(S_{k-1}/S_k=w^{-1}-i[k/z+(D\log w)/(2z)]\).
The sign follows from \(U_{k-1}=U_k^\prime+kU_k/z\) and \((-i)^k/(-i)^{k+1}=i\), with \(U_k=zh_k^{(1)}\). This corrects the printed sign of the adjacent-order recurrence in CP203. Its code used the actual Hankels and its magnitude bounds are unchanged. Dephase both exact Hankel legs. Their frequencies are \(\lambda_f=E_p+p/w\) and \(\lambda_s=E_p-p/w\). Set \(x_f=p,\ x_s=k^2/p=u\). Then \(\lambda_i\asymp x_i\). In particular \(\rho/3\le1-1/w\le\rho\) by the modulus bounds. At each momentum the derivatives \(\partial_{x_i}\lambda_i\) are comparable to \(s^{-1/2}\): for the slow leg this uses the geometric derivative above and \(p\rho/u=L/(k^2r^2)\); for the fast leg use \(\partial_p\lambda_f=2p/E_p-\partial_p\lambda_s\), with \(p/E_p\) bounded below. For \(h\ge1\), the differentiated quotient estimates are
\[
 |D^h w^{-1}|\lesssim_h \rho s^{1/2-h},\quad
 |D^h\log w|\lesssim_h\rho s^{-h},\quad
 |D^h\sqrt w|\lesssim_h\rho s^{-1/4-h}.
\]
They follow by the product rule using \(|D^j w|/w\lesssim_j \rho s^{-j}\). The \(h=0\) amplitude bound is \(\sqrt w\lesssim s^{-1/4}\). Each \(t\)-derivative is a linear combination of powers of \(D\) with bounded coefficients on the gate support. Therefore \(|\partial_t^h\lambda_i|\lesssim_h x_i\delta^{1/2-h}\) for \(h\ge1\); also \(|\partial_t^h\partial_{x_i}\lambda_i|\lesssim_h\delta^{-h}\partial_{x_i}\lambda_i\), because the highest symbol derivative has order \(h+1\). These give pointwise relative difference bounds in the same branch by integrating the positive slope along the spectral interval:
\[
 |\partial_t^h(\lambda_i(x)-\lambda_i(y))|\lesssim_h
 \delta^{-h}|\lambda_i(x)-\lambda_i(y)|,\quad
 c|x-y|\le|\lambda_i(x)-\lambda_i(y)|\lesssim\delta^{-1/2}|x-y|.
\]

Write either branch as \(\int b_i(x,t)F_i(x)e^{-i\Phi_i(x,t)}dx\), with \(\dot\Phi_i=\lambda_i\) and the input transformed unitarily from \(\sqrt{E_p}\alpha\). Its amplitude derivatives of order \(h\) are bounded by \(C_h\delta^{-1/4-h}\) times \(p^{-1/2}\) (fast) and \(\sqrt u/k\) (slow). To see the slow factor, the adjacent-order contribution differs from unity by \(O(\sqrt{\rho})\), with the same factor times \(C_h\delta^{-h}\) under \(h\) derivatives: \(1/w-1=O(\rho)\), \(k/z\lesssim\sqrt\rho\), and \(z^{-1}|D^{h+1}\log w|\lesssim \sqrt\rho\,\delta^{-h}\) since \(z\delta\gtrsim1\). The spin-amplitude difference is at most \(m/E_p\); the remaining radial factors are smooth and bounded. Multiplying by \(E^{-1/2}\) and the reciprocal-coordinate Jacobian \(k/u\) gives the stated slow normalization. All these statements also hold for the other ray and for the alternate parity, since exchanging the branches or complex conjugating the radial quotient preserves the bounds.

## 4. Gate estimate and mixed phases

In each branch subtract the nonnegative form \(\int g|\int\sqrt{\lambda_i}\,b_iF_i e^{-i\Phi_i} dx|^2 dt\). The difference contains the arithmetic--geometric defect
\((\lambda_x-\lambda_y)^2/[2(\sqrt{\lambda_x}+\sqrt{\lambda_y})^2]\) and an antisymmetrized amplitude derivative. Before time integration the kernel and its \(j\)-th amplitude derivative, including the gate but excluding the exponential, are bounded by \(C_j\delta^{-3/2-j}\) times
\[
 \Delta^2/P^2+1/P\quad\text{(fast)},\qquad
 (\Delta^2+\sqrt{uv})/k^2\quad\text{(slow)},\qquad \Delta=|x-y|.
\]
The first term follows from the upper slope bound and \(\lambda_i\asymp x_i\); in the slow leg use \(\sqrt{uv}/(u+v)\le1/2\). Derivatives of the frequency denominator, divided by the denominator itself, cost at most \(C_j\delta^{-j}\).

Use either direct time integration or four integrations by parts. The relative phase-difference estimates imply that the \(h\)-th derivative of \(1/(\lambda_i(x)-\lambda_i(y))\) is at most \(C_h\delta^{-h}/\Delta\). There are four inverse factors and a total of four derivatives across the factors and amplitude. The better bound multiplies the undifferentiated kernel bound by \(J(\Delta)=\min(1,(\delta\Delta)^{-4})\). Its full-line mass and second moment are \(O(\delta^{-1})\) and \(O(\delta^{-3})\). Schur's bound is \(O(\delta^{-9/2}/P^2+\delta^{-5/2}/P)\) for the fast leg. For the slow leg it is
\(O(\delta^{-3/2}[\min(U^3,\delta^{-3})+U\min(U,\delta^{-1})]/k^2)\).
In particular \(\min(U^3,\delta^{-3})\le U\delta^{-2}\), and \(P\gtrsim\delta^{-3/2}\) follows from the hypothesis. These give the uniform bound \(O(\delta^{-7/2}/P)\). The extra conditions in Section 1 give \(O(\delta^{-5/2}/P)\) for both legs.

For the cross term, \(\lambda_s(q)\) is decreasing, so
\(\sup_{q\ge P}\lambda_s(q)\le P(1-\sqrt\delta)+m^2/(2P)\).
With \(M\) sufficiently large for the fixed mass and radii, the gap to the fast leg is at least \(c\sqrt\delta\,p\), for every \(p,q\ge P\). Its \(j\)-th time derivative, \(j\ge1\), is \(O(p\delta^{1/2-j})\), since \(k^2/q\lesssim P\lesssim p\). Before integration the cross amplitude has derivatives bounded by \(C_j\delta^{-1/2-j}kp^{1/2}q^{-3/2}\), using \(p\delta\gtrsim1\) to absorb the differentiated amplitude term. After \(N=2\) or 3 integrations the Hilbert--Schmidt bound is \(C_N\delta^{-1/2-3N/2}k/P^N\). Take \(N=2\) for the uniform claim, and \(N=3\) under the strengthened conditions. The adjoint has the same bound. Thus both exact legs and their interference are controlled. Start with smooth compact spectra and extend in the energy norm: the positive comparator kernels are also bounded at fixed \(k,P,\delta\) by the same oscillatory integration bound. No finite momentum grid enters the theorem.

## 5. Verification and open boundary

The certificate verifies 5,450 rational coefficient-deficit instances, eight exact slope identities, and the corrected neighboring-polynomial recurrence through order 100. Across 35 exact-function symbol scans at \(16\le k\le8192\), the maximum relative modulus disagreement was \(5.33\times10^{-14}\). For 32 finite gate matrices (16 cases, both rays), the smallest sampled fast--slow frequency gap was 3.690, the smallest eigenvalue was \(-1.047\times10^{-5}\), and the largest floor change under joint refinement was \(6.03\times10^{-15}\). These are implementation checks, not premises of the proof. In particular the sampled floor is **not** everywhere positive. The transition at fractional distance of order \(k^{-2/3}\) remains outside the perturbative modulus argument, as does anything below turning; [DLMF 10.19(iii)](https://dlmf.nist.gov/10.19.iii) is the relevant Bessel transition reference. The next discriminating test is the **combined regular mode** across this entire transition, retaining cross terms with the above-turning sector. Negative stress from a smooth gate in an exact flat model does not establish gravitational backreaction, matter admissibility on a collapsing geometry, or sustained expansion.

*Disclosure: AI-assisted derivation, computation and editing. The claim and its limitations are stated above; no external validation or priority is claimed.*
