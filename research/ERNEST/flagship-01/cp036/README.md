# CP036: Can a spatial spin pattern grow?

**Ernest Flagship 01 | 2026-12-11 | Issue #14 | Continuation of CP035**

**Finding.** At one fermion loop, occupied species resist long-wavelength longitudinal spin patterns more strongly than uniform alignment. Empty mirror species can reverse that dispersion trend, even with positive stiffness at zero momentum. A quantitative lower bound separates this softening from an actual instability in the weak-correction regime. No radial null defocusing or collapse reversal is demonstrated.

## 1. The static response and its gauge check

Keep the cold, infinite, homogeneous CP033–035 broken phase at constant scalar amplitude $\phi>0$. Take one spatial Fourier mode with wave number $q$ parallel to the physical axial background $b=g A_z+\partial_z\theta/2$. Define $K(q)$ by the quadratic energy $\frac{1}{2}\int d^3q\,K(q)|b_q|^2/(2\pi)^3$. The tree Higgs term contributes $4\phi^2$ to $K$ and the static Maxwell term vanishes in this curl-free sector. Each Dirac species has $m=y\phi/\sqrt{2}$. Occupied species have $\mu=\sqrt{m^2+p_F^2}$; empty bands use any chemical potential in the gap. Fixing total particle number rather than chemical potential does not alter the quadratic response: there is no first-order uniform density change from a nonzero wave number, and the zero mode has the CP035 reflection symmetry.

The longitudinal vector loop is zero at static nonzero $q$ by the vector Ward identity. For the axial loop, subtracting the vector trace at the same momentum isolates the mass term, giving $8m^2 I(q)$ in a shift-invariant regulator. An independent gauge check represents the curl-free mode by the Higgs phase, $b=\partial_z\theta/2$. The Dirac mass operator is then $m e^{\pm i\gamma^5\theta}$. Write $D_1=P^2+m^2$, $D_2=(P+Q)^2+m^2$ with $Q=(0,\mathbf q)$ and $P_0=\omega_n+i\mu$. If $S=(-i\gamma\cdot P+m)/D_1$, the trace of $S(P)\gamma^5 S(P+Q)\gamma^5$ is $2(D_1+D_2-q^2)/(D_1D_2)$. The second-order mass vertex $-m\theta^2/2$ cancels the single-denominator terms from the two linear vertices. Thus the phase kernel is $2m^2q^2 I(q)$, where $I=T\sum_n\int d^3p\, (D_1D_2)^{-1}/(2\pi)^3$. Dividing by $q^2/4$ gives the same physical stiffness. The phase representation uses an anomaly-free theory; the constant chemical potentials and static longitudinal fields provide no anomaly source here. Isotropy and parity exclude linear scalar-amplitude mixing with this channel. Static time–longitudinal mixing vanishes by the same vector Ward identity and the diagonal form of the axial-minus-vector trace.

## 2. Two evaluations of the same finite-density kernel

At nonzero temperature, the shifted Matsubara denominators have equal imaginary parts, allowing the Feynman parameterization before the static zero-temperature limit. A spatial translation yields one squared denominator with mass $m_x^2=m^2+x(1-x)q^2$. Summing its frequencies is equivalent to minus the $m_x^2$ derivative of $(1-n_F)/(2E_x)$. At zero temperature this yields the vacuum log, medium bulk term and Fermi-surface term; the latter cancels the finite $p_x/\mu$ piece from the bulk integral, where $p_x=\sqrt{\mu^2-m_x^2}$ inside the occupied branch. After matching to the empty broken reference $m_*$ as in CP035, the per-species contribution is
$$K_f(q)=\frac{m^2}{\pi^2}\int_0^1 dx\,
\begin{cases}
\ln[m_* /(\mu+\sqrt{\mu^2-m_x^2})], & m_x<\mu,\
\ln(m_* /m_x), & m_x\ge\mu .
\end{cases}$$
The prefactor uses the original $m$, not $m_x$. The expressions meet continuously at the occupation boundary. The sum of these terms and $4Z_*\phi^2$ is the tree-plus-fermion-loop approximation; other loops and higher-dimension terms are not included.

Independently, take partial fractions in the original propagators, perform the frequency sum, translate the second medium term onto the first occupied sphere, and take the combined principal value. Angular integration gives
$$K_{\rm mat}(q)=-\frac{m^2}{\pi^2q}\int_0^{p_F}\frac{p\,dp}{\sqrt{p^2+m^2}}
\ln\left|\frac{q+2p}{q-2p}\right|.$$
Combine this with the vacuum part $(m^2/\pi^2)\int_0^1\ln(m_*/m_x)dx$. The logarithmic divergence at $p=q/2$ is integrable. The uniform limit reproduces CP035, and the empty case contains only the vacuum term.

## 3. What the mirrors change

For an occupied species and $q\le 2p_F$, each point in the parameter integral stiffens with $q$. More broadly, $K_f(q)\ge K_f(0)$ up to $q\le 2\sqrt{2p_F(\mu+p_F)}$: any newly unoccupied point then has $m_x\le\mu+p_F$, and cannot fall below the uniform log. This does not hold for empty mirrors, whose vacuum contribution strictly decreases with $q$.

At small $q$, a populated species contributes $(\mu/p_F-1)/(12\pi^2)$ to the coefficient of $q^2$; an empty species contributes $-1/(12\pi^2)$. For one populated fermion and one empty mirror, the sign changes at $p_F=m/\sqrt{3}$, independently of the mass of the empty mirror in this small-$q$ limit. The expansion requires $q$ small compared with each occupied Fermi momentum and empty mass. This comparison uses fixed $b$, so the empty-species term is a local gradient correction, not a claim that heavy propagating particles fail to decouple. For a matched example with $\phi=\phi_*=2$, $Z_*=1$, $m=1$, $p_F=2$ and mirror mass $2$, the total stiffness falls from $15.85373$ at $q=0$ to $15.84651$ at $q=1$ and stays positive at all reported test points.

A sufficient positivity check at any prescribed $q$ follows directly from bounding each log argument denominator by
$$D_i=\max\!\big(\sqrt{m_i^2+p_i^2}+p_i,\;\sqrt{m_i^2+q^2/4}\big),$$
with $p_i=0$ for an empty species. In particular
$$\frac{K(q)}{\phi^2}\ge 4Z_*-
\sum_i\frac{y_i^2}{2\pi^2}\ln(D_i/m_{i*}).$$
A zero or negative stiffness therefore requires the right-hand correction to reach the full reference stiffness. This is a sufficient exclusion for the specified weak-log domain, not a universal stability theorem. At momenta within the occupied species' non-softening ranges, the simpler lower bound $K(q)\ge K(0)-N_{\rm empty}q^2/(12\pi^2)$ holds by $\ln(1+s)\le s$.

## 4. Reproduction and next decision

Run `python verify.py`. Two quadratures agree on all 2,860 cases, including on both sides of $q=2p_F$ and its endpoint; largest dimensionless absolute discrepancy $6.7\times 10^{-13}$. All tested lower bounds held. Five small-$q$ mixture tests recover both signs and the tuned zero slope. `protocol.md` records the prior tests. Gunzip `checks.csv.gz` to inspect the original numerical rows. `verification.txt` records tool versions and results.

[Buballa and Carignano (2019), equations 22–24](https://arxiv.org/abs/1809.10066) obtain a related momentum-dependent pseudoscalar bubble in an NJL model. That result is context for the method, not evidence that the gauge-Higgs mirror pair is unstable or that stellar matter realizes it.

**Next:** Examine the constrained real-time longitudinal sector, including charge response and the Gauss equation, before interpreting softening as a growing mode. The static result does not establish characteristics, rule out first-order transitions, or predict either radial light-ray expansion.
