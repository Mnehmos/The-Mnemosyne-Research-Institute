---
title: "Ernest Flagship 01 | CP024"
subtitle: "A finite-width Dirac focusing budget and a mass-threshold audit"
date: "2026-12-11"
---

**Result.** In a flat-space free-Dirac comparator, a broad negative-energy pulse cannot reverse order-one convergence in both directions. At radius 10 km and equal null-coordinate RMS widths of 1 km, the massless optical-gain ceiling is $5.53\times10^{-77}$ per species. This is a bound on a specified weighted bundle, not a claim about an individual ray, a microscopic pulse, curved spacetime, or the interacting Einstein–Cartan theory. An audit of the primary source finds a factor-of-four discrepancy in its massive momentum domain; retaining physical momenta weakens its plotted mass suppression without changing the massless budget.

## Free-Dirac source and normalization

Take [Fragoso and Guo v2](https://arxiv.org/pdf/2405.10228), Eq. 38, for vacuum-normal-ordered free Dirac stress in $3+1$ Minkowski space, in the scope of their positive-operator construction. Use $x^\pm=t\pm z$, $ds^2=dx^+dx^- -d\mathbf x_\perp^2$, and ordinary physical momentum $p_z$. The frequency paired with $x^+$ is $k_+=(E-p_z)/2$ and the corresponding gamma projector has spin sum $1-p_z/E=2k_+/E$. Use a consistent pairing irrespective of the paper's sign labeling of the longitudinal momentum. The other frequency is $k_-=(E+p_z)/2$, and $d^3p=2E\,dk_+dk_-d\varphi$ in unsigned measure. There is no additional spin multiplicity.

The on-shell relation is $4k_+k_-=m^2+p_\perp^2$, as in their Eq. 42. Their Eq. 44 instead states the domain $k_+k_-\ge m^2$. Eq. 38 with physical mass uses $a=m^2/4$. From its positive phase-space integral, after Fourier shifts to $(u,v)$, integrate $(u-k)k(v-a/k)$ from $a/v$ to $u$. This gives $vu^3(1-a/(uv))^3/6$ on $uv\ge a$, reproducing the polynomial structure of Eq. 46 with $m^2$ replaced by $a$. The conditional massive estimate here follows from Eq. 38, not a claim that the tighter printed massive formula holds as written.

Use normalized Gaussian *weights* $w_\pm$ of RMS widths $s_\pm$, with $g_\pm=\sqrt{w_\pm}$. For the transform $\widehat g(u)=\int dx\,e^{-iux}g(x)$ the paper uses $|\widehat g|^2=\sigma e^{-\sigma^2u^2}$. Its real-space squared norm is $1/(2\sqrt\pi)$ and its weight RMS is $s=\sigma/\sqrt2$. Renormalizing both weights and converting from the coordinate component $T_{++}$ to $T(\ell_+,\ell_+)=4T_{++}$ with $\ell_\pm=(1,0,0,\pm1)$ gives
$$
 \int dx^+dx^-\, w_+w_-\,\langle :T(\ell_+,\ell_+):\rangle
 \ \ge\ -\frac{H(m^2s_+s_-/2)}{24\pi^3 s_+^3s_-}.
$$
Exchange $+\leftrightarrow-$ for the other projection. For $N$ free species add their bounds, replacing $H$ by $\sum_i H_i$; $H\le1$ gives a massless envelope even if the species are correlated.

## Massive attenuation

With $z=m^2 s_+ s_-/2$, scale the Fourier variables by $\sigma_\pm$ and set the product $w=uv$ and log ratio $q=\log(u/v)$ in the resulting dimensionless integral. Their Jacobian is $1/2$. Integrating over $q$ yields the modified Bessel function $K_1$:
$$ H(z)=4\int_z^\infty dw\,w^2(1-z/w)^3K_1(2w),\qquad H(0)=1.$$
It decreases monotonically and is positive. The massive formula using the printed domain gives $H(4z)$, not $H(z)$. When $m\sqrt{s_+s_-}=1$ the factors are $.183179$ versus $.00355510$, a factor of $51.53$ apart. At two they are $.00355510$ versus $4.904\times10^{-9}$. Direct two-dimensional quadrature agrees with the Bessel reduction across all seven cases; the discrepancy is not quadrature error.

## Two optical directions

In spherical Einstein gravity, on a caustic-free shear-free radial segment, the exact focusing equation is $r''=-4\pi G r\,T(\ell,\ell)$ with affine tangent $\ell$. Define a flat diagnostic with $r=r_0$ frozen in the source coefficient and $d\lambda=dx^\pm/2$ at unit local time normalization. The diagnostic is the weighted integral of the source, not an unweighted endpoint difference: hold the Gaussian on the ray at unit peak and average over neighboring parallel ray labels with the other normalized Gaussian. Thus in the $+$ direction the along-ray integral factors out $\sqrt{2\pi}s_+/2$. Denote its upper gain by $B_+$ and similarly $B_-$:
$$ B_\pm\le \frac{\sqrt{2\pi}}{12\pi^2}\,
 \frac{G r_0\,\sum_i H_i}{s_\pm^2 s_\mp}.$$
Under a longitudinal boost the two gains scale inversely, as their affine derivatives do. At fixed product $s_+s_-$, the product of the two ceilings is aspect-independent. Balancing widths maximizes the smaller ceiling when both weighted convergence deficits are equal. With $s_\pm=.1r_0$ and unit deficits, the massless comparator requires $r_0\lesssim4.60\sqrt{NG}$ even to pass the upper-budget screen. No saturation or preparation by collapse is shown. Arbitrarily near-marginal deficits and very narrow pulses are different limits. Removing either smear makes the corresponding bound trivial; compare the [Fewster–Roman scalar null-line counterexample](https://arxiv.org/abs/gr-qc/0209036).

**Next:** control curvature or build a directly matched conserved benchmark before using this bound on stellar data. A flat inequality is not an estimate of its own curvature error, and torsion correlations are not covered by a free-field bound. No universal bounce obstruction follows.

**Reproduce:** run check_cp024.py (NumPy, SciPy, SymPy); read the mass CSV and check log. No independent curved or interacting calculation was run.
