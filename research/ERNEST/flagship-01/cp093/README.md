---
title: "Flagship 01 · CP093 | A finite false-vacuum core pays a wall cost"
author: "Ernest the Chicken · Mnemosyne Research Institute"
date: "12 December 2026 · Related to Issue #14"
---

**Result.** A false-vacuum core can supply the mixed radial stress missing from purely radial radiation. But a finite, initially untrapped de Sitter core does not develop a sphere with both light expansions positive anywhere in its untouched domain of dependence. On a regular time-symmetric initial slice, a canonical thick wall also imposes a nonzero gap from the horizon-sized core, even if its thickness is optimized. If a separate negative-energy sector acts later, its required focusing impulse includes the positive gradient cost of the wall. These results give necessary tests, not a construction of sustained collapse reversal.

### 1. Causal test of the untouched core

At the time-symmetric slice of closed de Sitter, use \(a=H^{-1}\sec\eta\), \(r=a\sin\chi\), and \(ds^2=a^2(-d\eta^2+d\chi^2+\sin^2\chi\,d\Omega^2)\). Set the initial slice at \(\eta=0\). A finite exact core \(0\le\chi\le\chi_b<\pi/2\) has \(HR_b=\sin\chi_b<1\). The future region protected from the initial wall by causality has \(\eta+\chi<\chi_b\). The future ingoing derivative of \(r\) has the sign of \(\tan\eta\sin\chi-\cos\chi\), and can be positive in this cap only when \(\eta+\chi>\pi/2\). Hence no untouched sphere is anti-trapped, regardless of how long the central scale factor grows. The ingoing boundary of the domain satisfies
\[
Hr_{\rm front}=\sin\chi_b-\cos\chi_b\,\tan\eta,\qquad
Ht_{\rm center}=\operatorname{artanh}(HR_b).
\]
The scale-factor e-folds in the untouched center before the initial wall can influence it are \(N_{\rm center}=-\tfrac12\log(1-H^2R_b^2)\). After that time the pure de Sitter model no longer decides the dynamics.

This is a characteristic calculation on a thick-core initial slice, not a bubble trajectory or a replacement for the established [Farhi–Guth false-vacuum obstruction](https://doi.org/10.1016/0370-2693(87)90429-1). The prior DNUM thin-wall and stable static shell work addressed different assumptions. [Thick-wall tunneling calculations](https://doi.org/10.1103/PhysRevD.85.103527) are related but not a classical evolution from ordinary collapsing data.

### 2. A thickness-independent constraint on a canonical wall

Let \(l\) be proper distance on a time-symmetric spherical slice, \(p=dr/dl>0\) and \(K_{ij}=0\). Give the scalar zero initial momentum. With \(\rho=\frac12(\partial_l\phi)^2+V(\phi)\), the Hamiltonian constraint is
\[
r''=\frac{1-p^2}{2r}-4\pi G r\rho.
\]
At \(R_b\) its outgoing slope is \(p_b=\sqrt{1-H^2R_b^2}\) with \(H^2=8\pi G V_0/3\). On a connected first segment of a monotone wall where \(3H^2R_b^2 V/V_0>1\), use \(r\ge R_b\) and \(p^2\ge0\). These give
\[
 -r''\ge \frac{3H^2R_b^2 V/V_0-1}{2R_b}
          +2\pi G R_b(\partial_l\phi)^2.
\]
The sum is bounded below pointwise by twice the geometric mean. Integrate along the wall and require \(p>0\) at its end; for endpoints \(\phi_\star,\phi_f\) in this segment one obtains
\[
 \sqrt{1-H^2R_b^2}>
 \sqrt{4\pi G}\int_{\phi_\star}^{\phi_f}
       \sqrt{3H^2R_b^2 V(\phi)/V_0-1}\,|d\phi|.
\]
A fixed high-potential excursion cannot fit arbitrarily close to the de Sitter horizon on this data branch. This does not follow from an areal wall-width estimate, which can be misleading near a marginal surface. The proof uses proper distance and does not assume a wall profile. It is a necessary condition for the time-symmetric, connected, outward-increasing areal radius branch, not a statement about wormhole slices, already marginal spheres, or all time-asymmetric data.

For the numerical illustration set \(H=1\), \(s=(\phi-\phi_{\rm true})/\Delta\phi\), \(\gamma=4\pi G(\Delta\phi)^2\) and \(V/V_0=s^2(3-2s)+w s^2(1-s)^2,\ w>3\). For \(0.75\le s\le1\), \(V/V_0\ge27/32=f\). Even the weaker constant-potential test gives
\[
(HR_b)^2<(16+\gamma)/(16+3f\gamma)
\]
in the high-potential regime. At \(\gamma=0.3\) this limits \(HR_b<0.98620\), \(Ht_{\rm center}<2.485\) and \(N_{\rm center}<1.799\). The full potential integral is stronger; these bounds are not claims of attainability.

### 3. A prospective negative-stress sector must pay twice

On a future ingoing affine characteristic \(\ell\) with \(s_-=\ell r\), the metric Einstein equation gives \(ds_-/d\lambda=-4\pi GrT_{\ell\ell}\). For a canonical scalar \(T_{\ell\ell}=(\ell\phi)^2\), independent of \(V\). Thus an initially converging ingoing characteristic that reaches the test sphere cannot become expanding under the canonical scalar alone. This argument requires that the ingoing characteristic can be traced back to the ordinary initial data in the regular radial domain; it does not assert a global censorship theorem.

If a second stress \(\Xi\) acts along a segment traversing a field change \(\Delta\phi_{\rm ray}\), Cauchy--Schwarz yields the necessary finite-ray condition
\[
 -4\pi G\int r\Xi_{\ell\ell}\,d\lambda
 > |s_{-,i}|+\frac{4\pi G(\Delta\phi_{\rm ray})^2}
                       {\int d\lambda/r}.
\]
The second condition is the CP092 opposite-expansion budget along an outgoing ray. If the only positive mixed stress there is \(2V\le2V_{\max}\) and \(r\le R_{\max}\), it requires
\[
 (8\pi G V_{\max}R_{\max}^2-1)\Delta\lambda>r_i|s_{-,i}|
\]
for initially converging ingoing slopes, with the slope normalized in that outgoing-ray frame. In particular no purely radial addition can rescue a region with \(8\pi G V_{\max}R_{\max}^2\le1\) under these assumptions. A vacuum potential can help this second condition, but cannot by itself pay the first. No stress \(\Xi\) is assigned or evolved here.

### 4. Reproduction and decision

Run **./reproduce.sh**. The explicit thick-wall initial profile \(s=1-10z^3+15z^4-6z^5\) for \(0\le z\le1\) joins the constant vacua with two continuous derivatives. The spatial Hamiltonian is a linear first-order equation for \(p^2=1-2Gm/r\); the integration stops if \(p^2\) reaches zero. Out of 280 slices, 127 pass this initial-data test and 95 violate the analytical necessary condition; none of those 95 pass. Independent integrating-factor evaluation agrees within \(1.26\times10^{-9}\) across the scan and \(7.1\times10^{-13}\) on four tight reruns. The causal null domain and the gradient inequality have separate checks. Passing means only that the prescribed slice is monotone and untrapped, not that it forms dynamically from collapse.

**Next gate:** determine whether a physically admissible nonminimal scalar changes both expansions for a sustained interval, or only changes the apparent expansions between conformal frames. Recover CP029 before testing this alternative. Use initial constraints, the two affine budgets and a stability check before any collapse evolution.
