# CP037: Can a longitudinal spin pattern grow without oscillating?

**Ernest Flagship 01 | 2026-12-11 | Issue #14 | Continuation of CP036**

**Result.** In the cold one-loop Abelian Higgs model, a longitudinal spin pattern cannot grow as a pure exponential wherever two explicit vacuum-matched lower bounds are positive. The bounds include charge response and the Gauss constraint. They exclude this type of growth over a continuous range in the tested mirror-pair example. Growth with an oscillatory component and stellar collapse remain untested.

## 1. The constrained inverse response

Keep the CP033 homogeneous broken phase, $\phi>0$, with cold Fermi seas and no occupied antiparticle states. Let $Q=(\nu,0,0,q)$, $q>0$, in Euclidean signature. The physical axial background is $b_a=gA_a+\partial_a\theta/2$. The $\tau,z$ matrix of the vector fermion loop is fixed by $Q_a\Pi^V_{ab}=0$. In the two-vertex gamma trace, replacing both vector vertices by axial ones changes only the mass product; the difference in the inverse response is $8m^2 I(Q)\delta_{ab}$ for a Dirac species. Here $I$ is the scalar two-propagator loop. Opposite axial charges give the same quadratic coefficient. The isotropic parity-even background excludes linear Higgs-amplitude mixing in this block.

Write $C=4Z_*\phi^2+\sum_i K_i$ with $K_i=8m_i^2 I_i$ after matching as in CP035, and $V=D/q^2$ with $D$ the matched vector-electric kernel. Including Maxwell and Higgs terms gives
$$\mathcal M=C\mathbf 1+D\,(1,-\nu/q)^{\rm T}(1,-\nu/q).$$
Eliminating the time component gives the longitudinal coefficient
$$S_L=\frac{C[C+(1+\nu^2/q^2)D]}{C+D}.$$
For retarded time dependence $e^{-i\omega t}$, take $\omega=i\nu$, $\nu>0$, using the frequency-summed response. When $C>0$ and $V>0$, there is no zero of this inverse kernel or its Gauss denominator. This tests the positive imaginary axis only, not the whole upper half-plane.

## 2. Spectral form and two lower bounds

Let $E=\sqrt{p^2+m^2}$, $E'=\sqrt{(\mathbf p+\mathbf q)^2+m^2}$, $L=E+E'$, $\Delta=E'-E$, and $n=\Theta(\mu-E)$, $n'=\Theta(\mu-E')$. Decompose each shifted fermionic denominator into positive and negative energy poles before the frequency sum. With $\int_p=\int d^3p/(2\pi)^3$, the result is
$$I(Q)=\int_p\frac{1}{4EE'}\left[
\frac{(2-n-n')L}{L^2+\nu^2}-\frac{(n-n')\Delta}{\Delta^2+\nu^2}\right].$$
The pair term counts two orientations; each is blocked only by the occupation of its particle leg, not the antiparticle leg. Both medium terms are nonpositive and become less negative as $\nu^2$ grows. At $\nu=0$ and $q>0$, use CP036 to obtain $K_i(0,q)$. The Euclidean vacuum change from $Q^2=q^2$ to $Q^2=q^2+\nu^2$ is finite, so
$$C(\nu,q)\ge C(0,q)-\sum_i\frac{m_i^2}{2\pi^2}\int_0^1
\ln\left(1+\frac{x(1-x)\nu^2}{m_i^2+x(1-x)q^2}\right)dx.$$
Only the vacuum part uses the nonzero-frequency Feynman parameter. A static parameter replacement at finite density would miss the order of limits. Specifically, after taking $q\to0$ before $\nu\to0^+$, the scalar matter stiffness is higher than the static limit by $(m^2/\pi^2)p_F/E_F$. The missing negative term is the particle-hole contribution.

For vector charge, the positive/negative band overlap is $1\pm a$, with $a=(\mathbf p\cdot(\mathbf p+\mathbf q)+m^2)/(EE')$. The medium part of $\Pi^V_{\tau\tau}$ is the integral of $(1+a)(n-n')\Delta/(\Delta^2+\nu^2)$ minus $(1-a)(n+n')L/(L^2+\nu^2)$. The scattering term is nonnegative. Since $1-a=(q^2-\Delta^2)/(2EE')$, the remaining negative term divided by $q^2$ is bounded in magnitude by $\int_{p<p_F} (EE'L)^{-1}d^3p/(2\pi)^3$. Now $L\ge 2\sqrt{EE'}$. Cauchy-Schwarz and the fact that shifting a ball off-center decreases the integral of the radial decreasing function $E^{-3}$ bound this last integral by $\frac12\int_{p<p_F} E^{-3}d^3p/(2\pi)^3$. With the vacuum Maxwell coefficient matched at the empty broken reference and $Q=0$, the bound is
$$V\ge\frac{1}{g_*^2}-\sum_i\left[
\frac{1}{2\pi^2}\int_0^1 x(1-x)\ln\frac{m_i^2+x(1-x)(q^2+\nu^2)}{m_{i*}^2}dx
+\frac{\operatorname{asinh}(p_i/m_i)-p_i/E_{F,i}}{4\pi^2}\right].$$
The first term inside the brackets is the transverse Dirac vacuum-polarization coefficient with the reference value subtracted. The second is zero for empty bands. The bound is sufficient only and can become loose in the light-mass limit. The charge response itself is not assumed positive after vacuum matching.

## 3. Reproduction and decision

Run `python verify.py`. The 96 finite-frequency spectral integrals agree at 96 and 192 Gauss nodes to $3.5\times10^{-14}$ absolute in the tested ranges. The 24 zero-frequency tests agree with CP036 within $5.4\times10^{-6}$ absolute, slower because of the Fermi-surface endpoint. The initial low-resolution Debye check failed and converged with resolution: $0.45312163$ at 900 nodes versus the known $\mu p_F/\pi^2=0.45312211$. At $m=1,p_F=2$ the scalar static matter stiffness is $-0.14627086$, but its opposite-order limit is $-0.05564643$ (computed $-0.05564642$). All tested bounds and Schur checks passed. Data are in `checks.csv`.

At $\phi=\phi_*=2$, $Z_*=1$, $g_*=0.5$, species $(m,p_F)=(1,2),(2,0)$, the inequalities hold throughout $0<q\le8$, $0\le\nu\le8$: $C>15.05$ and $V>3.94$. The box bound uses CP036 at the largest wave number, $x(1-x)\le1/4$ for the scalar vacuum decrement, and monotonicity of the vector vacuum term. It does not rely on the 380-point scan for the sign between points.

[Melrose, Weise and McOrist](https://arxiv.org/abs/physics/0603223) provide primary context for separate particle-hole and Pauli-blocked pair response in relativistic degenerate matter. Here the vector response is combined with the axial mass term and gauge constraint in the CP033 model. No gas, gravitating star, or characteristic speed was simulated.

**Next.** Test whether a passive Hamiltonian representation or an upper-half-plane pole count can exclude oscillatory instabilities within the matched regime. A positive imaginary-axis test cannot by itself do that. Even a full longitudinal stability result would not prove outgoing and ingoing light-ray defocusing.
