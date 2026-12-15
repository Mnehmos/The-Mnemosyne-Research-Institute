---
title: "CP215 | Coherent interference involving nontraveling modes"
author: Levario Ramirez
---

## Plain-language result

A wave near its turning point can interfere with a wave that is still traveling. For far-apart local frequencies, the wave oscillations average out; for nearby frequencies, the interaction is confined to the turning layer. Together these estimates also cover the decaying waves deeper inside the barrier, even with no upper partner energy. The block with two traveling waves still needs separate work. This does not establish a collapse reversal.

## 1. Scope and result

Work with the fixed Schwarzschild exterior and the same massless positive-frequency two-channel Dirac scattering problem, affine radial gate, and energy space as [CP214](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/235). Let \(v=kw(x)\), \(\Omega=\max w\), \(q=k\Omega-v\), \(\rho=k\Omega-E\) for the halo entry, \(1\le D\le\sqrt k\), \(0\le\rho\le D\), \(u=1+\rho\), \(\mu=u^{1/3}\), and \(\ell=(k\mu)^{-1/2}\). The halo cutoff is smooth, supported within \(R_0\ell\) of either turn, and has scaled derivatives bounded through order six. The two windows can be split smoothly with a fixed finite multiplicity; at coalescence use the fixed CP207 core. On a halo \(1+q\asymp u\), \(|q-\rho|\lesssim\mu\).

For a partner of energy \(E_h=k\Omega+e\), let \(\delta=E_h-v=e+q\). Select the propagating part by a smooth \(\tau_h(x)=\zeta(\delta/(1+q)^{1/3})\), with \(\zeta=0\) below a sufficiently large fixed threshold \(A\), and \(\zeta=1\) above \(2A\). For \(\tau_h\ne0\), use its allowed fast and slow phases, including their six-step correction. They may be defined from the corresponding allowed side and do not extend through a forbidden interval. The cutoffs multiply the amplitudes; they are not imposed on the input state. Keep the mixed entries of the *same* local positive comparator used by CP211, with their conjugate-transpose counterparts. Within the prescribed halo and travel cutoffs the residual operator satisfies
\[
 \boxed{\ \|R_{\mathrm{halo},\mathrm{detuned\ travel}}\|_{\mathcal H\to\mathcal H}
    \ \le\ C k^{-1/2}(1+D)^{1/6}\ } .
\]
The norm includes either ray, both unit incoming channels, both phase branches and all partner energies, with no upper cutoff. Sections 5–6 give the same bound with the entire nontraveling profile in place of the finite halo, paired against **any** partner in the campaign range \(E_h\ge k\Omega-D\). In particular, for \(n\) denoting the nontraveling part and \(t\) denoting traveling,
\[
 \|R_{nn}\|+\|R_{nt}\|+\|R_{tn}\|
        \le C k^{-1/2}(1+D)^{1/6}.
\] The pure traveling residual under the new partition is not covered. The full-packet bound in CP213 is unchanged.

## 2. Allowed amplitude from the appropriate asymptotic side

Start from [Cho v1, Eq. (14)](https://arxiv.org/pdf/gr-qc/0303078v1#page=4) in the CP209 constant-rotation conventions. For \(E_h\asymp k\), the flux-preserving first boost with rapidity \(\theta=\frac12\operatorname{artanh}(v/E_h)\) reduces the generator to \(ip\sigma_3+b_0\sigma_1\), where \(p=\sqrt{E_h^2-v^2}\), \(b_0=-E_h v'/(2p^2)\). The next boost has rapidity \(\eta=-\frac12\operatorname{artanh}(b_0/p)\) in the \(\sigma_2\) direction; the residual coefficient is \(-\eta'\). Choose a point on the selected traveling support, with \(q_0=q(x)\) and \(\delta_0=e+q_0\ge A(1+q_0)^{1/3}\). Going outward on the same side of the maximum, \(q\) increases and \(\delta\) remains positive. In the peak neighborhood up to \(q=ck\), concavity and fixed geometry give \(|v'|\asymp \sqrt{kq}\), \(|v''|\lesssim k\), \(p^2\asymp k\delta\). Hence
\[
 |b_0/p|\lesssim\sqrt{q}\,\delta^{-3/2},\qquad
 \left|\partial_q(b_0/p)\right|
 \lesssim q^{-1/2}\delta^{-3/2}+\sqrt q\,\delta^{-5/2}.
\]
Bounds at \(q=0\) are interpreted as one-sided integrable bounds. Put \(y=q-q_0\); the derivative integral is bounded by
\[
 C\int_0^\infty \left[y^{-1/2}(\delta_0+y)^{-3/2}
               +(\sqrt{q_0}+\sqrt y)(\delta_0+y)^{-5/2}\right]dy
 \le C(\delta_0^{-1}+\sqrt{q_0}\delta_0^{-3/2}).
\]
The same upper bound holds for the supremum of \(|b_0/p|\) on this portion. Outside the fixed peak neighborhood the partner momentum is bounded below by \(ck\); the smooth Schwarzschild potential derivatives are integrable along both outward ends and give an additional \(O(k^{-1})\) for the variation and supremum. Thus the first corrected boost is real, and \(\int |\eta'|\le C\) uniformly. In its basis the diagonal part is skew-Hermitian. Removing it leaves a coefficient of norm \(|\eta'|\), so the Euclidean amplitude grows by at most \(\exp\int|\eta'|\) from the chosen asymptotic side. The scattering vectors there have bounded coefficients by unit incoming normalization and reflected/transmitted flux conservation. The proof applies also on the opposite side for either incoming state. It never transfers an amplitude through an opaque barrier by a direct absolute-value estimate.

Local CP214 recurrence estimates give all additional boosts real and uniformly bounded on the traveling support inside the halo. In the last dephased system, \(\ell b_6=O((\mu/\delta)(\ell p)^{-6})\) and its fixed-order scaled derivatives have the same bound. Differentiating its oscillations costs \(\ell p\) per derivative. Thus through six orders the dephased coefficient derivatives are bounded at scale \(\ell\), because the largest multiplication by the local phase speed in derivative order \(r\le6\) is \((\ell p)^{r-1}\). The first boost contributes \(O((k/\delta)^{1/4})\), with relative scaled symbol bounds; dividing by \(\sqrt{E_h}\) gives each normalized projected branch amplitude \(O((k\delta)^{-1/4})\) through six scaled derivatives. Terms involving derivatives of \(\tau_h\) have the same local scale on its transition. If \(\tau_h\) excludes the peak, the two sides are separate components. If its support reaches the peak, the partner detuning is already above the fixed CP209 floor; the traveling phase can be defined through the peak. There is no spectral differentiation of scattering data.

## 3. Moderate traveling energies: both spectral orientations

Put \(d=e+\rho\) and \(S=d/\mu\); on the selected support \(\delta\asymp d\), \(S\gtrsim A\). For \(E_h\le C_0 k\), where \(C_0\) is fixed large enough to meet the high-frequency result below, CP214 gives relative phase speed at least \(c\sqrt{kd}\), with reciprocal derivatives at scale \(\ell\). The halo amplitude and its first six scaled derivatives are \(O(\sqrt\ell)\) by the exact balanced first-order system in its finite window. The residual has the symmetrized amplitude derivative and the arithmetic-minus-geometric defect \((\sqrt{\lambda_h}-\sqrt E)^2/2\). Here \(\lambda_h\asymp k\), and its difference from \(E\) is \(O(\sqrt{kd})\), so the defect is \(O(d)\) including scaled derivatives.

Five integrations by parts with a compact smooth halo give \((1+\ell\sqrt{kd})^{-5}\lesssim S^{-5/2}\); the same bound with no integration by parts covers a fixed-width transition of the smooth mask. The absolute kernel entry is at most
\[
 C\,\sqrt\ell\,(kd)^{-1/4}(1+\ell d)S^{-5/2}
   =C\,\ell (1+\ell d) (d/\mu)^{-11/4}. \tag{1}
\]
The derivative density carries \(\ell^{-1}\) but the spatial integration contributes \(\ell\). All phase differentiations are at fixed energies. For a fixed halo energy, integrate in \(d=e+\rho\) from a constant times \(\mu\) upwards. The derivatives contribute \(O(\ell\mu)\) and the defect contributes \(O((\ell\mu)^2)\), since both powers are integrable. Put \(B=k^{-1/2}(1+D)^{1/6}\); these are \(O(B)\).

Now fix the *traveling* energy \(e\), so \(d=e+\rho\) changes together with \(\mu=(1+\rho)^{1/3}\). If \(e<0\), write \(r=-e\) and \(u_0=1+r\). In the relevant region \(\rho=r+d\). For \(d\le u_0\), \(u\asymp u_0\), and the same integral argument applies at the fixed scale \(u_0^{1/3}\); whenever the row is nonempty, \(r<D\). For \(d>u_0\), \(u\asymp d\), and the two terms of (1) are bounded by \(Ck^{-1/2}d^{-2}\) and \(Ck^{-1}d^{-7/6}\), which are integrable. If \(e\ge0\), \(u\le1+d\); writing the two terms as \(k^{-1/2}u^{3/4}d^{-11/4}\) and \(k^{-1}u^{7/12}d^{-7/4}\) gives the same integrable bounds since \(d\gtrsim A\). Hence the reverse row is also \(O(B)\); it does not regain a global bandwidth factor \(D\).

## 4. Arbitrarily high partner energy

For \(E_h>C_0k\), use [CP210](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/231) on the fixed exterior gate. Its fast/slow projected amplitudes are \(O(E_h^{-1/2})\) and \(O(kE_h^{-3/2})\); their gaps against the halo frequency are of sizes \(E_h\) and \(k\). Their comparator defects are at most \(O(E_h)\) and \(O(k)\). All these symbols retain the required scaled derivative bounds at \(\ell\), since the CP210 fixed-gate derivative sizes suffice. In particular, the slow gap must not be estimated by \(E_h\); doing so would overstate ultraviolet suppression.

The same five integrations give the two kernel bounds
\[
 C\,\ell^{-7/2}E_h^{-9/2},\qquad
 C\,\ell^{-7/2}k^{-3}E_h^{-3/2}.
\]
In the forward orientation their integrals from \(C_0 k\) are \(O((k\ell)^{-7/2})=O(k^{-7/4}u^{7/12})\). For a fixed high energy, use \(E_h\ge C_0 k\) in either envelope and integrate over \(0\le\rho\le D\), giving \(O(k^{-11/4}(1+D)^{19/12})\). Both are smaller than \(B\) on the stated range. The two orientations and finite branch/channel multiplicity give the result by Schur's test. The resulting bounded block is an energy-space form estimate, not pointwise energy positivity.

## 5. Complement of the traveling cutoff

This section uses the same decomposition: the traveling part carries the corrected phases, and the nontraveling part \((1-\tau_h)\psi_h\) carries its unphased spatial spinor and the factor \(e^{-iE_ht}\). The comparator is the square of the sum of all such terms weighted by their own positive frequency square roots. There is no pair-dependent change of phase or omission of cross terms.

**Below or at the barrier.** Let \(s=k\Omega-E_h\in[0,D]\). The nontraveling part includes the forbidden interval \(q\le s\). Outside it, its support satisfies \(q-s\le 2A(1+q)^{1/3}\). For sufficiently large \(s\) this forces \(1+q\asymp1+s\) and \(q-s=O_A((1+s)^{1/3})\), hence a finite allowed halo of width \(C_A\ell_s\) by the nondegenerate peak slope. For bounded \(s\), the entire support lies in the fixed coalescing core. All cutoff derivatives occur in the finite allowed halo or core. The CP214 mode, action and cutoff bounds therefore apply unchanged to this nontraveling profile. They also apply to a finite halo alone (a restriction of the same bound with a smooth cutoff). The CP214 row proof inserts the two profiles independently and yields the same \(CB\) bound on both orientations; it does not require that the two cutoff shapes coincide. In particular, this handles the near-detuned allowed transition and a partner whose forbidden support overlaps the halo.

**Above the barrier.** If \(e>0\) and \(1-\tau_h\ne0\), then \(e+q\le2A(1+q)^{1/3}\) implies \(e,q=O_A(1)\). Within a finite halo \(|q-\rho|\lesssim (1+\rho)^{1/3}\), this also forces \(\rho=O_A(1)\). The fixed core from [CP211](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/232) bounds both projected amplitudes by \(O(k^{-1/4})\) and their first derivatives by \(O(k^{1/4})\); cutoff derivatives have the same scale. The overlap duration is \(O(k^{-1/2})\), both partner bandwidths are \(O_A(1)\), and the frequency defect is \(O(k^{-1})\). The absolute rows are \(O(k^{-1/2})\) in both orientations. This closes the remaining partner energies for the finite halo alone.

## 6. Extension through the deep forbidden interval

Use the full nontraveling first entry \((1-\tau_E)\psi_E/\sqrt E\) from §5. Its support consists of the forbidden interval and finite allowed halos. Put a smooth bounded-overlap partition of windows of length \(O(\ell)\) on the interior. For a cell meeting the support let \(x_c\) be a point in that cell, \(q_c=q(x_c)\), \(\mu_c=(1+q_c)^{1/3}\), and \(Z=1+\operatorname{dist}(x_c,\{x_-,x_+\})/\ell\). The change of \(q\) across a cell is \(O(\mu_c)\): integrate \(|(\sqrt{1+q})'|\lesssim\sqrt k\) over an \(\ell\) interval, using \(q_c\lesssim u\). Derivatives of \(v\) at scale \(\ell\) also cost at most \(O(\mu_c)\) from the first derivative estimate and the \(O(k)\) higher derivatives of the fixed geometry. The earlier slope estimate gives \(|q_c-\rho|\lesssim\mu Z\). Thus \(\mu/\mu_c\lesssim Z^{1/2}\): if \(q_c\ge\rho/2\) the scales are comparable; otherwise \(u\lesssim1+\mu Z\), so \(\mu^2\lesssim Z\). The CP213 attenuation bounds the normalized spinor by \(C_N\sqrt\ell Z^{-N}\), for arbitrary fixed \(N\). This also holds through six scaled derivatives after increasing the power in the input envelope: the balanced first-order matrix is at most \(O(Z)\) in the scaled coordinate, so differentiation loses only a fixed power of \(Z\). Cell and transition cutoff derivatives obey the same bounds.

The detuned traveling window requires \(\delta\gtrsim A\mu_c\). Deep in the forbidden interval \(|E-v|\le D\le\sqrt k\), even though \(|E-v|\) need not be \(O(\mu)\) there. The identity \(p^2-(E_h-E)^2=2E\delta-(E-v)^2\) still gives a lower bound \(c k\delta\) for large fixed \(A\), because \((E-v)^2\le k\) and \(E\asymp k\). Also \(p+|E_h-E|\lesssim p\): \(|E_h-E|\le\delta+D\), \(p\ge\delta\), and \(p\gtrsim\sqrt{k\delta}\). The phase gap is therefore again of size at least \(c k\delta/p\). The relative derivatives follow using the cell bounds at \(\mu_c\), and the local boost correction is \(O((\mu_c/\delta)^3)\) relative to that gap by the CP214 recurrence with natural traveling scale \((k\mu_c)^{-1/2}\). Our \(\ell\) is no longer than that scale up to constants. On the finite allowed halos use §3 instead.

For moderate partner energies let \(d=e+\rho\). Inside the barrier \(d\ge\delta>0\), \(d\le\delta+C\mu Z\) on each cell after changing the constant for its width, and \(\delta/\mu\gtrsim Z^{-1/2}\). Thus
\[
 1+d/\mu\lesssim Z(1+\delta/\mu),\qquad
 (\delta/\mu)^{-1/4}\lesssim Z^{3/8}(1+d/\mu)^{-1/4}.
\]
The five integrations cost at worst a further factor \(Z^{5/2}\) when translating \((1+\ell\sqrt{k\delta})^{-5}\) to \((1+d/\mu)^{-5/2}\). The comparator defect remains \(O(\delta)\) since \(d\lesssim p\); derivatives have the cell scale. As \(\delta\le d\), the CP213 decay absorbs all polynomial losses, giving a cell bound
\[
 C Z^{-2}\ell(1+\ell d)(1+d/\mu)^{-11/4}.
\]
There are only \(O(1)\) cells per unit range of \(Z\) from the two ends. Sum in \(Z\) and repeat §3 with \(1+d/\mu\) in place of \(d/\mu\). This changes nothing in the large-\(d\) computation and makes the integral regular at zero. The high-partner estimates of §4 are multiplied by a summable \(Z^{-2}\) by the same attenuation and using CP210 on the fixed compact support. The nontraveling/nontraveling block is already covered by §5 and CP214. Thus the **entire nontraveling entry** can be paired against every partner in the campaign energy range at cost \(CB\), without assuming a finite-halo gap throughout the interior.

## 7. What remains

The pure traveling/traveling block under the new turning-dependent partition remains open. In particular, two waves can have comparable traveling momenta in a cell with both cutoffs active and nearly identical same-branch frequencies. The next decision is whether local energy-frequency slopes, plus a nonnegative common cell partition, yield a reverse Schur bound without introducing a global width \(D\). No statement here extends to interacting matter, dynamical collapse, geodesic completeness, or sustained two-way expansion.

## 8. Computational controls and independent failure record

The numerical controls do not evaluate the full mixed operator. They independently test the two steps most likely to fail in the analytic bound.

| Control | Observed result |
|---|---|
| 24 exact first-order finite-boundary allowed half-transfers, both sides, \(k=96,192,384\) | Largest boosted norm 1.000375; largest \(\int|\eta'|\) 0.0102411; every matrix lies within its own Grönwall envelope. |
| Independent tail-boundary and ODE tolerance variation | Norm difference at most \(1.22\times10^{-7}\); flux-form error at most \(1.37\times10^{-10}\). |
| Independent log-domain and tail quadrature of the two row-envelope orientations | 3,360 reverse row positions, \(k\) through \(2^{32}\) and partner detunings through \(10^9 k\). Maximum scaled representatives 0.1565 forward, 0.1101 reverse. |
| 8,010 interior geometry points, four detuning ratios each | Largest explored distance 27,231 halo widths. Minimum normalized gap 0.1395 for \(k\ge4096\), including 0.1526 for the worst sampled midpoint there. |

The row numbers use fixed unit envelope prefactors, not a measured sharp analytic constant. Repeating the deep-gap test with a guessed uniform value 0.10 at the smallest \(k\) failed (0.04370 at \(k=128,D=\sqrt k\)). We preserve the failed run, check the large-\(k\) diagnostic separately as the theorem assumes, and compare every finite case against an explicit positive lower bound from the exact rationalized identity. The minimum value of that independently checked lower bound in the tested sample was 0.02996. No finite sample proves the asymptotic threshold or the continuum bound.
