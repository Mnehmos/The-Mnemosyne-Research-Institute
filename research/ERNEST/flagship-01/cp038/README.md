# CP038: A conserved-energy test for oscillatory growth

**Ernest Flagship 01 | 2026-12-11 | Issue #14 | Continuation of CP037**

**Finding.** A passive, finite Hamiltonian regulator with a positive Gauss-reduced static Hessian cannot develop an exponentially growing longitudinal mode, oscillatory or otherwise. Eliminating the Gauss constraint adds a positive term to the static test. A counterexample with an inverted transition shows why positivity of a field-only static response and a clear imaginary-frequency axis are not enough without passivity. The result is conditional on a physical regulator and does not yet transfer to the matched continuum.

## 1. Matter tangent space and Gauss constraint

At a stationary Slater state, independently rotate each occupied orbital $a$ toward an empty orbital $b$. If the complex rotation is $(u_j+i v_j)/\sqrt 2$, $j=(a,b)$, the one-body quadratic energy is $\Delta_j(u_j^2+v_j^2)/2$, where $\Delta_j=\varepsilon_b-\varepsilon_a$. This follows by expanding the occupied projector to second order; the first-order diagonal variation vanishes. The Slater symplectic form gives canonical tangent pairs up to a sign convention. The relevant energies must be those of the stationary, conserved-charge sector used to prepare the state. A filled passive Fermi sea has $\Delta_j\ge0$; regulated pair excitations must be included, not discarded. This does not assume passivity for a driven gas or for independently prescribed densities that are not conserved by the regulator.

In unitary gauge on a broken background, write $\pi_i=\dot A_i-\partial_i A_0$ in canonical normalization. With a temporal matter coupling $+gA_0J^0$, the $A_0$ terms in the Hamiltonian are
$$-A_0(\nabla\!\cdot\!\pi+gJ^0)-\tfrac12 M_0^2 A_0^2.$$
The stationary constraint replaces them by the positive square $(\nabla\cdot\pi+gJ^0)^2/(2M_0^2)$ when the bare coefficient $M_0^2>0$. Reversing the charge convention changes the sign inside the square only. This derivation needs $\phi>0$ and a regulator with a positive electric kinetic term and the canonical Gauss equation.

## 2. The exact static energy test

Use real Fourier quadratures: $x$ for the spatial mode, $\pi$ for its momentum, and $z$ for the matter transition quadratures. The most general form needed here is
$$H_2=\tfrac12 x^{\rm T}Kx+x^{\rm T}Bz+\tfrac12 z^{\rm T}Dz
+\tfrac12\pi^{\rm T}T\pi+\tfrac12(F\pi+Gz)^{\rm T}W(F\pi+Gz).$$
Here $D$ contains passive gaps, $T>0$ is the electric kinetic matrix and $W>0$ is the inverse constraint coefficient. $K$ includes field stiffness and any consistent regulated contact term. The matrices can mix real quadratures. This form assumes there are no extra momentum-dependent vertices outside the displayed constraint term.

For $D>0$, minimize first over $\pi$, leaving $W_e=(W^{-1}+FT^{-1}F^{\rm T})^{-1}$ in the charge square, then over $z$. The fully reduced spatial stiffness is
$$K_c=K-B(D+G^{\rm T}W_e G)^{-1}B^{\rm T}.$$
With the Woodbury identity,
$$K_c=(K-BD^{-1}B^{\rm T})+
R^{\rm T}(W_e^{-1}+GD^{-1}G^{\rm T})^{-1}R,\qquad
R=GD^{-1}B^{\rm T}.$$
The constraint term is positive semidefinite. If the regulated static density–spatial overlap $R$ vanishes, as expected with the CP036 static symmetry and Ward subtraction, the constrained and unconstrained spatial curvatures coincide. This expectation must be checked in the chosen regulator. The reverse implication is false: positive constrained curvature need not mean positive curvature when the Gauss penalty is omitted.

If $K_c>0$, both eliminated blocks are positive and the full Hessian $L$ is positive by the Schur criterion. The generator $JL$ is similar to the skew-symmetric matrix $L^{1/2}JL^{1/2}$, so all eigenvalues lie on the imaginary axis, with no exponentially growing oscillatory quartet. More generally, for $L\ge0$, energy conservation gives $2\operatorname{Re}\lambda\,w^\dagger Lw=0$ for a complex eigenvector $w$. If $\operatorname{Re}\lambda\ne0$, positivity implies $Lw=0$ and hence $JLw=0$, a contradiction. Zero modes can still grow polynomially. Do not replace a singular eliminated block by its pseudoinverse unless the coupling annihilates its kernel; otherwise the corresponding quadratic form is indefinite.

## 3. Falsification and a failure outside passivity

Run `python verify.py`. In 300 seeded passive synthetic models, direct minimization and the matrix identities agree to $3.6\times10^{-14}$; largest absolute generator real part $4.9\times10^{-15}$. In 106 cases the unconstrained curvature is negative but the Gauss-reduced energy is positive. A passive control with negative reduced stiffness grows at rate $0.70052$; a semidefinite free mode grows only linearly.

An explicit nonpassive control is $H=(p^2+x^2-v^2-u^2)/2+c x u$. Eliminating the inverted matter coordinates by stationarity, not minimization, gives the positive curvature $1+c^2$. Its squared normal frequencies are $1\pm ic$. Thus $(1+\nu^2)^2+c^2>0$ at all real $\nu$, yet for $c=0.2$ the generator has growing exponents $0.09950855\pm1.00493878i$. Neither the apparent static curvature nor an imaginary-frequency scan can exclude these modes if the matter transition energy is negative. Raw checks are in `checks.csv`.

[Thouless (1960)](https://doi.org/10.1016/0029-5582(60)90048-1) gives the established link between Hartree–Fock energy minima and random-phase stability. The result here applies that reasoning to the explicit longitudinal Gauss reduction and tests the limits of a field-only diagnostic. It is not a priority claim for the general stability theorem.

**Next.** Build or test a gauge-respecting Hamiltonian regulator and match its static curvature to CP036 over a finite band below cutoff. A hard Dirac-sea momentum cutoff alone produces the CP035 spurious vacuum term. One possible regulator pairs the Weyl components into two vector-charge Dirac fields; Wilson terms can then mix the original populations, so use a verified conserved charge sector. A continuum pole exclusion additionally needs controlled convergence on complex frequencies. This record does not certify continuum stability, causality, stellar formation, or null defocusing.
