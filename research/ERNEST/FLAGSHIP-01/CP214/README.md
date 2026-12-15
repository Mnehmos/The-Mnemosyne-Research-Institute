---
title: "CP214 | Turning layers restrict coherent spectral overlap"
author: Levario Ramirez
---

## Plain-language result

Two fermion waves with different energies turn around at different radii. If both contributions to the stress are confined to where they turn or tunnel, far-apart energies have little overlap. We proved a tighter bound for this specific part of the interference calculation and checked when a traveling wave cannot match the local frequency of a turning wave. Traveling portions still contribute. This is a fixed-black-hole calculation, not a collapse reversal.

## 1. Precisely what is bounded

Use the fixed Schwarzschild exterior and massless positive-frequency two-channel Dirac scattering problem from [CP213](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/234). Set \(x=r_*\), \(v=kw(x)\), \(w=\sqrt{1-2M/r}/r\), \(\Omega=\max w\), \(q(x)=k(\Omega-w(x))\), and \(\rho=k\Omega-E\). Let \(1\le D\le\sqrt{k}\) and restrict this block to \(0\le\rho\le D\), both exact unit incoming channels, and either radial null ray. All constants are uniform in sufficiently large \(k\) and in \(D\) for fixed geometry, cutoff profile and affine gate. The Hilbert space \(\mathcal H\) has squared norm given by the energy \(H\) used by CP213.

For each energy, multiply the unphased spinor by \(\chi_\rho(x)\), equal to one in the forbidden interval and smoothly cut off outside an exterior halo of width \(R_0\ell_\rho\) at each turning point, where
\[
 \ell_\rho=k^{-1/2}(1+\rho)^{-1/6}
\]
and \(R_0\) is fixed. At \(\rho=0\) the turns coincide and the width remains finite. Separate the rest with \(1-\chi_\rho\); this is a representation of one packet, not a truncation of its state. In the coherent comparator subtraction of [CP211](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/232), retain the term with both entries in \(\chi_\rho\). This residual block, also when inserted into the full decomposition, obeys
\[
 \boxed{\ \|R_{\chi,\chi}\|_{\mathcal H\to\mathcal H}\le C k^{-1/2}(1+D)^{1/6}\ }.
\]
More precisely, the amplitude-derivative and comparator-defect absolute rows and columns at \(\rho\) are bounded by \(C k^{-1/2}(1+\rho)^{1/6}\) and \(C k^{-2}(1+\rho)^{2/3}\), respectively. The mixed and all-traveling blocks are not covered. It does not replace the full lower bound from CP213.

## 2. Envelope, including the moving cutoffs

Use [Cho's radial system, Eq. (14)](https://arxiv.org/pdf/gr-qc/0303078v1#page=4), in the CP213 rotated variables \(a'=i(E+v)b,\ b'=i(E-v)a\). For \(u=1+\rho\) and nearer turning distance \(d(x)\), write \(W_N=(1+d/\ell_\rho)^{-N}\). The energy-normalized projected amplitude \(A=\chi_\rho\psi_{\mathrm{proj}}/\sqrt E\) obeys, on its support,
\[
 |A|\le C_N\sqrt{\ell_\rho} W_N,\qquad
 |\partial_x A|\le C_N\ell_\rho^{-1/2} W_N. \tag{1}
\]
Mode and derivative vanish off the support. In the forbidden interval CP213 bounds \(a,b\) by \(\sqrt{k\ell_\rho}\) and its reciprocal times \(C_NW_N\); its action estimate yields every fixed order of power decay in \(d/\ell_\rho\). In each finite exterior halo, the balanced first-order transfer gives the same size caps with constants depending on \(R_0\). The system in \(z=(x-x_{\rm turn})/\ell_\rho\) has bounded coefficients after balancing \(a,b\) because \(E+v=O(k)\), \(|v-E|=O(u^{1/3})\), and \(k\ell_\rho^2u^{1/3}=1\).

To bound \((a/\sqrt E)'\), use \(E+v=O(k)\) and the \(b\) cap; to bound \((b/\sqrt E)'\), use \(|E-v|\lesssim u\) and \(u\ell_\rho\lesssim1\) throughout the supported region. Both are at most \(\ell_\rho^{-1/2}W_N\) up to constants. Multiplication adds \(\chi'_\rho\psi/\sqrt E\) with \(|\chi'_\rho|\lesssim\ell_\rho^{-1}\) inside the halo. We never differentiate the cutoff or a scattering coefficient with respect to \(E\). On a bounded small-\(\rho\) band, [CP207](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/228)'s fixed Weber core gives (1) over the \(O(k^{-1/2})\) support, where \(d/\ell_\rho=O(1)\). The simple-turn estimates are not extrapolated through coalescence.

On the support and along the segment to the nearer turn, the peak geometry gives \(q(x)\le Cu\) and \(|q'(x)|\le C\sqrt{ku}\). Consequently
\[
 |q(x)-\rho|\le C u^{1/3}d/\ell_\rho,\qquad
 \int_{\operatorname{supp}\chi_\rho} W_N |q(x)-\rho|^{m}\,dx
 \le C_m\ell_\rho u^{m/3}\quad(m=0,2). \tag{2}
\]
In particular \(W_N\le C_N(1+|q(x)-\rho|/u^{1/3})^{-N}\) on the support. The integral only counts two localized turn neighborhoods, not the full distance between them. These bounds do not assume that the two kernel entries are localized on the same side.

## 3. Weighted row bounds without a partner-width cutoff

For fixed \(Q\ge0\), \(m=0,2\) and \(a=\pm1/12\), define
\[
 J_{a,m}(Q)=\int_0^D
 \frac{(1+s)^a|s-Q|^m}{(1+|s-Q|/(1+s)^{1/3})^N}\,ds
 \le C (1+Q)^{a+(m+1)/3}. \tag{3}
\]
On \(1+s\asymp1+Q\), rescale \(|s-Q|\) by \((1+Q)^{1/3}\) and integrate the power tail. For \(s\ge 2(1+Q)\), the denominator gives at least \((1+s)^{2N/3}\), and the upper tail is convergent with the stated bound for large \(N\). For \(1+s\le (1+Q)/2\), \(|s-Q|\asymp1+Q\) gives at most \(C(1+Q)^{a+m+1-2N/3}\). The remaining range is comparable or bounded. Equation (3) is an integral estimate, not a sharp difference cutoff.

At fixed \(x\), (1)–(3) imply
\[
 \int |A_s|\,ds \lesssim k^{-1/4}(1+q(x))^{1/4},\qquad
 \int |A_s'|\,ds \lesssim k^{1/4}(1+q(x))^{5/12}.
\]
An additional \(|s-q(x)|^2\) inside the first integral adds \((1+q(x))^{2/3}\). On the row \(\rho\) support replace \(1+q(x)\) by \(Cu\). The two derivative terms from the comparator formula now have combined absolute row at most
\[
 C\big[\ell_\rho^{3/2} k^{1/4}u^{5/12}
       +\ell_\rho^{1/2} k^{-1/4}u^{1/4}\big]
 =O(k^{-1/2}u^{1/6}).
\]
The final kernel density is bounded by \(|A_\rho A_s|(\sqrt E-\sqrt{E_s})^2/2\). The square factor is \(O((\rho-s)^2/k)\); split \((\rho-s)^2\le2(\rho-q(x))^2+2(s-q(x))^2\). Equations (2)–(3) give \(Ck^{-2}u^{2/3}\) for that row. The gate and geometric weights are bounded on the fixed exterior support. Finite channel multiplicity changes only a constant, and Hermiticity gives the column bounds. Schur's test proves the continuum operator estimate without a nonstationary phase argument in this block.

## 4. Local mixed-block gap: exact identity, no ultraviolet ceiling

This is a separate, partial control on a turning entry and one *leading* propagating characteristic. Fix a spatial window of radius \(C_0\ell_\rho\) near either turn of the first entry. There \(|E-v|\le C u^{1/3}\), \(v\asymp k\). For any partner \(E_h\), including \(E_h\gg k\), let \(\delta=E_h-v\ge A u^{1/3}\), \(p_h=\sqrt{E_h^2-v^2}\). A fixed large \(A\) guarantees
\[
  p_h^2-(E_h-E)^2 = 2E\delta-(E-v)^2 \ge c k\delta.
\]
Consequently \(E_h-E\) is positive and both gaps satisfy
\[
 |E-(E_h\pm p_h)|\ge p_h-|E_h-E|
 =\frac{2E\delta-(E-v)^2}{p_h+|E_h-E|}
 \ge c\,k\sqrt{\frac{\delta}{k+\delta}}. \tag{4}
\]
The lower bound behaves as \(\sqrt{k\delta}\) near threshold but saturates at order \(k\) at arbitrarily high energy. A large partner laboratory energy is therefore not a proof of a gap of the same size on its slow branch.

For any fixed \(r\ge1\), the scaled derivatives obey \(\ell_\rho^r|v^{(r)}|\le C_r u^{1/3}\) by the peak geometry. The first derivative uses the local slope \(O(\sqrt{ku})\); for \(r\ge2\), the fixed derivatives are \(O(k)\). Since \(p_h^2=(E_h+v)\delta\), relative derivatives of \(p_h\) in the scaled coordinate cost \(O_r(u^{1/3}/\delta)\). Directly differentiating \(p_h'=-vv'/p_h\) then gives \(\ell_\rho^r|p_h^{(r)}|\le C_r(k/p_h)u^{1/3}\): all differentiated numerator factors obey the same uniform scaled potential bounds, and differentiated reciprocal factors cost at most \(O_r(u^{1/3}/\delta)\). Dividing by (4) gives \(O_r(u^{1/3}/\delta)\) for the scaled relative derivatives of either gap. These are pointwise symbol estimates in the overlap of the stated windows, not estimates on derivatives of scattering amplitudes or on the integrated mixed residual.

### Exact local six-step phases

On the open window just used, the CP209 exact recurrence may be initialized with \(P_0=p_h\), \(b_0=-E_h v'/(2p_h^2)\). Let \(\mu=u^{1/3}\), so \(\ell_\rho^{-2}=k\mu\). Bounds on \(\ell_\rho^r\partial_x^r v\) and on \(p_h^2=(E_h+v)\delta\) give \(b_0=O(\ell_\rho^{-1}\mu/\delta)\), with the same estimate after any fixed number of scaled derivatives. Throughout these statements the constants at a given derivative order are uniform for \(\delta\ge A\mu\); \(\delta\) and \(p_h\) themselves have bounded scaled relative derivatives there.

At step \(j\) take the alternating flux-preserving Pauli boost from [CP209](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/230): \(2\eta_j=\operatorname{artanh}(-\epsilon_j b_j/P_j)\), \(P_{j+1}=\sqrt{P_j^2-b_j^2}\), \(b_{j+1}=-\eta'_j\). Since \(\ell_\rho p_h\gtrsim(\delta/\mu)^{1/2}\), induction through six steps yields \(P_j\asymp p_h\) and
\[
 |b_j|\lesssim \ell_\rho^{-1}(\mu/\delta)(\ell_\rho p_h)^{-j},
 \qquad
 |P_6-p_h|\lesssim \frac{\ell_\rho^{-2}(\mu/\delta)^2}{p_h}.
\]
For the induction, differentiation of \(\operatorname{artanh}\) costs \(O(\ell_\rho^{-1})\) once the scaled bounds are in place and adds \(P_j^{-1}\); the identity \(P_j-P_{j+1}=b_j^2/(P_j+P_{j+1})\) gives the second bound by summation. Scaled derivatives inherit the same sizes by product and chain rules, starting with the potential's smooth fixed-geometry bounds through as many finite orders as needed. The chosen fixed large \(A\) keeps \(|b_j/P_j|\) uniformly small, since the first ratio is \(O((\mu/\delta)^{3/2})\) and later ones are smaller. There is no differentiation of boundary data.

Relative to the gap scale \(k\delta/p_h\), the correction and its scaled derivatives are \(O((\mu/\delta)^3)\). Thus the lower bound (4), with a possibly smaller constant, survives replacing \(p_h\) by \(P_6\), including the slow branch at arbitrarily high energy. All local phase frequencies \(E_h\pm P_6\) are positive because \(P_6\le p_h<E_h\). This is a local phase construction; it has not yet controlled the global match of the exact traveling amplitudes to the turn-local decomposition.

## 5. Where the full proof still fails

The complement has propagating tails at energies not controlled by \(W_N\). At fixed \(x\), many partner energies can then contribute with no spectral concentration from the envelope. Differentiating the two complementary cutoffs does not justify *discarding* their mixed terms. The next test is to use the corrected gap in bandwise integration by parts, including derivatives of moving cutoffs, and bound both mixed row orientations with the globally normalized traveling amplitudes. The exponentially small deep-forbidden portion still requires its own estimates. No inference about interacting matter, backreaction, simultaneous reversal, geodesic completeness, or formation from regular data is made.

## 6. Computational falsification and limits

Solving the first-order equations with unit-current finite-boundary seeds and independent Wronskian normalization gave the following two-channel matrix norms (both ray orientations agree within floating-point error). The gate is fixed within each resolution comparison at a given \(k\); it is allowed to differ across \(k\). The mixed column is the Hermitian sum of the two cross blocks in the *unphased* comparator, not in the six-step phase comparator. The mixed term is about five times the isolated term and cannot simply be omitted; this is not a lower bound on the mixed term for other representations.

| \(k\) | \(D\) | Isolated norm | Absolute row bound | Mixed unphased norm |
|---:|---:|---:|---:|---:|
| 96 | 6.761 | 0.008904 | 0.026895 | 0.045046 |
| 192 | 9.561 | 0.004667 | 0.014052 | 0.023384 |
| 384 | 13.521 | 0.002863 | 0.008623 | 0.014967 |

The absolute-entry row mass within \(2\rho^{1/3}\) of its row energy exceeds 99.95% in all sampled rows (not a hard analytic cutoff). Refining length integration from 7,201 to 10,801 points changed the isolated norm by at most \(2.44\times10^{-8}\), while refining the energy grid from 48 to 72 points changed it by at most 2.04%. Refining the finite-boundary seeds at the same energy mesh changed it by at most \(4.76\times10^{-8}\) relative in this diagnostic. Physical flux and relative Wronskian errors were below \(1.35\times10^{-13}\) and \(2.43\times10^{-11}\), even with a sampled transmission probability of \(9.11\times10^{-197}\). Two insufficient-grid runs are retained with their failed checks; the first also had a gate that moved when the energy grid changed.

For the phase claim, 189 85-digit rationalized leading-gap checks include partner energies of order \(10^{25}k\); the smallest sampled ratio to the right-hand scale in (4) was 0.123. A separate 65-digit Taylor-jet implementation of the exact six boosts, with 45 combinations of radius, angular index and detuning, gave maximum \(|b_j/P_j|=0.002257\) and maximum shift relative to the leading minimum gap \(2.97\times10^{-6}\). The samples check algorithmic signs and magnitudes, not the continuum constants, and do not test global operator closure. The replays and numerical failure records accompany this report.
