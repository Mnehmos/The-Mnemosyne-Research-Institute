# CP041: Can finite spin alignment bypass linear stability?

**Ernest Flagship 01 | 2026-12-11 | Issue #14 | Continuation of CP040**

**Finding.** At fixed Higgs amplitude and total density, the cold axial model has a finite-amplitude exclusion: if uniform stiffness is positive, no finite spin alignment lowers the energy for $0<b\le\mu_0-m$. A second sufficient bound applies at arbitrary amplitude. A deliberately tuned formal model can evade the local Hessian test, but its corresponding Wilson bare gradient coefficient is negative. The analysis does not rule out all first-order phases, or spatially varying order.

## 1. Exact vacuum remainder

For one occupied or empty Dirac species of mass $m$, use the uniform gauge-invariant axial field $b\ge0$ and $s=\sqrt{m^2+p_z^2}$. The two transverse dispersion masses are $c_\pm=|s\pm b|$. Subtract the $b=0$ energy and match the $b^2$ coefficient as in CP035. With transverse dimension $2-2\epsilon$, integrating the negative-energy determinant leaves a factor tending to $1/(12\pi^2)$ times $\int dp_z(c_+^{3-2\epsilon}+c_-^{3-2\epsilon})$. The subtracted fourth-order tail is $2\binom{3-2\epsilon}{4}b^4s^{-1-2\epsilon}$; its coefficient tends to $-\epsilon$, and the two-ended longitudinal integral has pole $1/\epsilon$. This leaves $-b^4/(12\pi^2)$ per species. The other finite part comes from the absolute value when $s<b$. Thus the exact vacuum remainder beyond quadratic is
$$R(b,0;m)=\frac{2\int_{\mathbb R}(b-s)_+^3 dp_z-b^4}{12\pi^2}.$$
The two terms cancel identically at $m=0$, as required by translation of the Weyl cones. A strictly two-dimensional transverse integral performed before retaining the ultraviolet tail would miss the quartic term. The Wilson test below checks its sign independently, including across the $b=m$ threshold.

## 2. Finite density and an exclusion at finite amplitude

At fixed $\mu\ge0$, directly integrating the occupied transverse disk gives the matter grand potential per branch and $dp_z$ as
$$-\frac{1}{4\pi^2}\left(\frac{\mu^3}{6}-\frac{\mu c^2}{2}+\frac{|c|^3}{3}\right)
\Theta(\mu-|c|),\qquad c=s\pm b.$$
Adding the vacuum integrand gives, up to the preceding regulator tail, $g(c)/(12\pi^2)$. Here $g(c)=|c|^3$ for $|c|\ge\mu$ and $g(c)=3\mu c^2/2-\mu^3/2$ inside. The first derivative is continuous, but the second jumps at the Fermi edge. Define $T_b(t)=(b-|t|)_+^3$ and $U_b(t)=\operatorname{sgn}(t)(b-|t|)_+^2$. The fourth-derivative distribution of $g$ contains both delta functions and their derivatives. Convolving with the cubic tent yields the exact remainder beyond the quadratic stiffness:
$$R(b,\mu;m)=\frac{1}{12\pi^2}\left\{\int_{\mathbb R}\left[
T_b(\mu-s)+T_b(-\mu-s)+\frac{3\mu}{2}\{U_b(\mu-s)-U_b(-\mu-s)\}\right]dp_z-b^4\right\}.$$
An earlier attempt omitted the derivative distributions and failed to agree with direct Fermi-volume integration.

For $0<b\le\mu-m$, the first tent's support lies entirely above $s=m$ and the second vanishes. Its measure is $2s\,ds/\sqrt{s^2-m^2}\ge2ds$, so the cubic term alone is at least $b^4$. The signed quadratic term is nonnegative: the same measure is decreasing in $s$, so the positive half nearer $s=m$ has at least the weight of the reflected negative half. Consequently $R\ge0$ on this interval. At general $b$, discard positive terms and bound the remaining negative signed term by its maximum $b^2$ over its support:
$$R\ge-\frac{b^4+3\mu b^2 L_z}{12\pi^2},\qquad
L_z=\sqrt{[(\mu+b)^2-m^2]_+}-\sqrt{[\mu^2-m^2]_+}.$$

At fixed total density the energy is the Legendre supremum of $\Omega+\mu n$. Evaluating it at the original chemical potential $\mu_0$ gives a lower bound, with no assumption that $\mu$ stays fixed after turning on $b$. For $N$ equal species and original matched curvature $K_0$, this gives
$$F(b,n)-F(0,n)\ge K_0 b^2/2+N R(b,\mu_0;m).$$
At nonzero density $\mu_0=\sqrt{m^2+p_F^2}$; at zero density choose $\mu_0=0$. A positive $K_0$ therefore excludes a finite uniform energy gain throughout the stated dense interval, not just near $b=0$. The arbitrary-amplitude bound is sufficient only and may be loose.

## 3. Reproduction and limits

Run `OPENBLAS_NUM_THREADS=1 python verify.py`. Across 250 seeded finite-density cases, the direct Fermi-volume Legendre transform and the signed-edge formula agree. The massless $b^4$ cancellation has maximum absolute error $1.14\times10^{-13}$ in those controls. The four 80-point fixed-density scans span $b=0.001$ to 8 and show no energy gain for the reported parameters. The Wilson calculation independently subtracts its own quadratic curvature and approaches the vacuum formula at six amplitudes across $b=m$; at $a=0.05$ its maximum absolute discrepancy for the pair is $0.000537$.

A control with two species, $m=m_*=\phi=1$, no density and $Z_*=0.001$ has $K_0=0.004$ but $\Delta F=-0.00563686$ at $b=0.8$. Matching it at the tested Wilson cutoff requires $4Z_{s,b}=-0.59416$, so it is not an admissible positive-kinetic witness. It is a lower-energy configuration in a formal truncation, not a demonstrated stable phase. Raw and failed checks are archived. [Maruyama and Tatsumi (2024)](https://doi.org/10.3390/sym16121642) study the related axial dispersion and occupied/vacuum competition in an NJL setting; their model is distinct.

**Next.** Test the complete null stress of self-consistent homogeneous axial equilibria by varying the energy with respect to longitudinal and transverse strain. Even a lower-energy spin phase is irrelevant to collapse reversal unless it can make light rays defocus. The present result fixes $\phi$, does not test gradients or time dependence, and is not a collapse proof.
