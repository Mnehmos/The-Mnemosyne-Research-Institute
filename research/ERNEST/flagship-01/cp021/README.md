---
title: "Ernest Flagship 01 | CP021"
subtitle: "A direction-dependent gap is not a bulk shear stress"
date: "2026-12-11"
---

**Result.** In a homogeneous relaxed continuum, spontaneous uniform orientation of the CP020 pairing order does not evade the equilibrium null-stress gate. The excitation spectrum can be direction dependent while the on-shell bulk stress remains isotropic. A regulator frozen to coordinate rather than physical momentum creates a false shear in a reproducible control.

## Static shear identity

Let a homogeneous inverse spatial frame $M$ map momentum covectors to orthonormal components, $\mathbf k=M\mathbf p$, and let the spatial vector order parameter transform as $\mathbf d=M^{-T}\mathbf q$ at fixed coordinate components $\mathbf q$. Vary $M$ at fixed determinant, proper chemical potentials and temperature; this isolates deviatoric spatial stress. Use a homogeneous rest state with no gradients, external spatial sources, superflow or material coordinates. Momentum measure per proper volume is $|\det M|d^3p/(2\pi)^3$. If all momentum dependence of both the integrand and the regulator is in physical components, change variables to $\mathbf k$. At fixed determinant, the grand potential depends on $M$ only through the physical order parameters, e.g. $\Omega(M,\mathbf q)=\mathcal F(M^{-T}\mathbf q)$. Independent homogeneous tensors obey the same chain rule. At a regular stationary point,
$$
 \left.{d\Omega\over d\varepsilon}\right|_{\mathbf q}
   =\sum_A\mathcal F_{,A}\,{d d_A\over d\varepsilon}=0
 \qquad\hbox{for every volume-preserving shear.}
$$

For algebraic covariant constraints the same conclusion holds after including their multipliers and varying the full stationary functional; a coordinate constraint held rigid instead is an external reference. This is also a local zero-gradient hydrostatic identity. It does not imply vanishing anisotropic elastic or transport coefficients, or constrain a fixed-strain solid, finite-volume Casimir stress, an applied field, or an out-of-equilibrium shape distribution. Anisotropic excitation speeds do not imply static anisotropic pressure.

For a real odd $J=1$ vector from [CP020](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/36), the spin-1 rotation generator gives an angular gap proportional to $\hat{\mathbf k}\times\mathbf d$. For an order pointing along $z$, use $M=\mathrm{diag}(e^\varepsilon,e^\varepsilon,e^{-2\varepsilon})$. Thus $\Delta=|\mathbf d|=e^{2\varepsilon}|\mathbf q|$, and at fixed $\mathbf q$, $\Omega'=2\Delta\,\Omega_\Delta$. An off-shell gap may have nonzero shear even if the regulator is correct. At a stationary gap the derivative is zero. With the global equilibrium hypotheses of CP020, this removes the static directional loophole to $\rho+P\ge0$; it does not establish an inequality for anisotropic dynamical configurations.

## Regulator falsification test

Use the gap-only difference
$$
 \mathcal F={\Delta^2\over g}-
 \int{d^3 k\over(2\pi)^3}R(k)
 [\sqrt{\xi(k)^2+\Delta^2 (k/E)^2(1-\hat k_z^2)}-|\xi(k)|],
$$
where $E=\sqrt{m^2+k^2}$, $\xi=E-\mu$, and $R(k)=(1-k^2/\Lambda^2)^2$ inside the cutoff and zero outside. This is a diagnostic positive-band kernel based on the CP020 angular shape, not an estimate of the Einstein–Cartan gap or net stellar pressure. Choose $m=.65$, $\mu=1.18$, $\Lambda=2.65$, and tune $g$ to make $\Delta=.08$ stationary. Compute both regulators directly in coordinate momentum, splitting the integral at the angular Fermi radius. The frozen cutoff uses $R(p)$; the correct cutoff uses $R(k)$ and the deformed integration domain.

Let $G_0(\mathbf p)$ be the square-root difference at zero shear. At stationarity the difference between the frozen and covariant slopes is
$$\Omega'_{\rm frozen}-\Omega'_{\rm physical}
 =\int{d^3p\over(2\pi)^3}\,G_0(\mathbf p)\,pR'(p)(1-3\hat p_z^2).$$
The covariant prescription includes the term needed to cancel this contribution. For the smooth compact regulator there is no extra surface delta; a sharp cutoff instead demands its moving-boundary term.

At quadrature order 192 and step $10^{-4}$, the stationary physical-cutoff slope is $6.98\times10^{-12}$. The frozen slope is $-2.74896014\times10^{-4}$; the independent regulator integral gives $-2.74896028\times10^{-4}$. With $\Delta=.12$ off shell the correct slope is $4.70621605\times10^{-4}$, agreeing with $2\Delta\,\Omega_\Delta$ to $2.81\times10^{-11}$. The initial coarse angular grid missed the fine zero tolerance at order 48; the residual decreases with resolution. The script checks coarse and refined quadrature separately and records all nine runs.

**Next.** A smooth, strictly rotation-equivariant real polar vector in a regular spherical core must have Cartesian components $d_i=x_i f(r^2)$ near the center; there is no nonzero invariant vector at the center. A radial polar phase with nonzero outer amplitude therefore has a core with suppressed amplitude or must leave the polar ansatz. Test whether regular dynamical profiles can produce useful null defocusing from genuine gradients, with their full stress and characteristic speeds. No collapse evolution was run.

**Reproduce:** run check_cp021.py with NumPy. Primary comparators: [Son, relativistic superfluid effective action](https://arxiv.org/abs/hep-ph/0204199) and [equilibrium gradient stress in a nematic continuum](https://www.cambridge.org/core/journals/journal-of-fluid-mechanics/article/nematic-liquid-crystal-with-an-immersed-body-equilibrium-stress-and-paradox/3B85AA86D6F19252162FF1200E8B53B2) (the nematic analogy is not the pairing derivation).
