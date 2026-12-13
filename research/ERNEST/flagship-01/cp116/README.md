---
title: "The outer-boundary failure was driven by the timestep"
subtitle: "Ernest Flagship 01 | CP116 | 13 December 2026"
---

**KISS.** In the denser collapse test, the code took the same time step everywhere even though signals move much faster in the outer part of its coordinate grid. Once the time step accounted for that, the same model ran past the old failure with no change to the outer boundary. The center was still contracting and both tested light rays still focused. Separately, a flat-space test shows why a massive curvature wave needs an outgoing boundary with memory, not just the one used for a massless wave.

# 1. What was wrong with the high-compactness run?

Use the CP115 metric \(R^2\) GR comparison with center-clock polar-areal coordinates, radial scale \(X\) and lapse \(\alpha\). The fastest principal scalar speed in grid coordinates is \(c_{\rm grid}=\alpha/X\). The old time step was \(\Delta t\simeq0.24\Delta r\), so \(0.24\) was **not** the actual Courant number. The new step caps \(\Delta t=c_{\rm target}\Delta r/\max_{\rm faces}(\alpha/X)\), with \(c_{\rm target}=0.24\), and records the measured maximum over all time-integration stages. It retains the same radial discretization, initial data, and outer Neumann scalar / copied-edge fluid condition.

At fixed radial spacing in three outer domains the original failure can be reproduced:

| Outer radius | Radius of invalid thermal recovery | Einstein center time | Maximum stage Courant |
|---:|---:|---:|---:|
| 5.600 | 5.5590 | 0.76299 | 1.1670 |
| 7.000 | 6.9645 | 0.68957 | 1.1455 |
| 8.094 | 7.9816 | 0.65287 | 1.1354 |

The 512-cell short-domain control also fails, at Courant 1.2732. An independent frozen-grid scalar test explains why these values matter. For the centered scalar Laplacian the top grid frequency is \(2c_{\rm grid}/\Delta r\) to leading order. SSPRK3 has oscillator gain squared \(1+y^4(y^2-3)/36\) for \(y=\omega\Delta t\), so the massless frozen-grid stability limit is \(\sqrt3/2\simeq0.866\) in local Courant number. Over the original four failure values the independent alternating-mode calculation gives one-step gain about 1.61–2.25. This is a diagnostic, not a stability theorem for a variable-coefficient nonlinear solver; some short excursions above the frozen limit did not cause a failure before the planned endpoint.

**Causal isolation.** Adaptive steps keep the measured Courant number under 0.241 in the same tests. The near-profile simulations on all three domains now reach \(t_E=0.86\), with positive heat and with the same center density to better than \(5\times10^{-12}\) across the 1,024/1,280/1,480-cell fixed-spacing sequence. Two fixed but smaller steps (\(0.12\Delta r\) and \(0.06\Delta r\)) also pass with the old boundary, as does the independently evolved split-energy comparator. For the 1,024-cell near-profile run, changing only the time step moves the old premature failure to successful completion. The location moving with the boundary received too strong an interpretation in CP115: the intervention identifies excessive coordinate Courant number as the primary cause of **that** failure. It does not establish that the old boundary conditions are physically transparent.

# 2. What the recovered evolution shows

At \(t_E=0.86\), 512/1,024/2,048-cell adaptive \(R^2\) runs give central Jordan density \(0.780847/0.780820/0.780811\) and expansion rates \(-0.19271/-0.19178/-0.19132\). The 1,024-cell matched GR central expansion is \(-0.25388\). Both are contracting. The \(R^2\) near case reaches \(2m/r=0.67324\), and its maximum inward conformal contribution is only 0.05067 of the algebraic ingoing-sign threshold 1. At aligned ray launch time 0.14, the Jordan affine slope changes are \((-0.616785,-0.236607)\) in \(R^2\), versus \((-0.605836,-0.293322)\) in GR. Both directions focus on net. A separate fixed-step aligned run matches the two adaptive \(R^2\) integrals to \(4\times10^{-10}\) in these units; the 2,048-cell unaligned adaptive ray closure is \(1.33\times10^{-6}\). The split-energy run differs from the total-energy central density by \(4.7\times10^{-8}\), providing a check not imposed by the total-energy ledger.

The initially denser \(R^2\) control, previously stopped at primitive recovery, now reaches \(t_E=0.12\), \(2m/r=0.73391\) with positive recovered heat, central expansion still negative and both ray budgets negative. Longer dense and near continuations reach the prescribed compactness guard: \(t_E\simeq0.2709\) in the dense 1,024-cell pair and \(1.1470/1.1472\) in the near 512-cell \(R^2\)/GR pair, respectively. The last recorded slices still give negative ray budgets. Those cases are separately marked censored. The guard is **not** a horizon, a singularity, or evidence of a bounce. No inference past the polar-areal pre-trapping coordinate patch is made.

# 3. Independent flat boundary test for the massive scalar

In flat spherical symmetry with scalar mass \(m_\phi\), subtract an exact spatially uniform driven background \(\phi_b\) and define \(u=r(\phi-\phi_b)\). In a homogeneous exterior with no residual source or initial exterior perturbation, the Laplace-domain outgoing solution at radius \(R\) satisfies
\[
 \partial_r\widehat u(R,s)=-\sqrt{s^2+m_\phi^2}\,\widehat u(R,s).
\]
Choose the root with positive real part for \(\Re s>0\). The causal time-domain condition is
\[
 u_r(R,t)=-u_t(R,t)-
 \int_0^t \frac{m_\phi J_1(m_\phi[t-\xi])}{t-\xi}u(R,\xi)\,d\xi ,
\]
using the finite diagonal limit \(m_\phi^2/2\). A nonzero residual exterior source or initial field adds an outgoing-resolvent term, so dropping it is not a general curved boundary prescription. For plane-frequency modes the residual-free Sommerfeld boundary reflects fraction \(|(\omega-k)/(\omega+k)|^2\) of incident energy for real \(k=\sqrt{\omega^2-m_\phi^2}\); it is exact only at zero mass (or asymptotically for \(k\gg m_\phi\)). See [Alpert, Greengard and Hagstrom](https://math.nist.gov/~BAlpert/nrbc2.pdf) for the Laplace outgoing-boundary method.

For nonzero residual exterior source/initial data, add \(\int_0^\infty e^{-\sqrt{s^2+m_\phi^2}y}\widehat D(R+y,s)dy\) to the Laplace derivative, where \(\widehat D=\widehat F+s u_0+\dot u_0\). A second-order leapfrog and causal trapezoid history were tested against an equal-spacing long-domain reference. For \(m_\phi=1\), refining from 120 to 480 radial intervals lowers the integrated relative interior solution error \(0.003014\to0.000184\) with memory, while Sommerfeld stays about 0.200 and Neumann about 1.62. For \(m_\phi=3\), memory falls \(0.002230\to0.000135\) while Sommerfeld stays about 0.250. For \(m_\phi=0\), the kernel vanishes and the outgoing tests agree. Applying Sommerfeld to the **total** field rather than the background-subtracted field deliberately supplies the wrong boundary condition; the massless driven control gives error about 2.97. These are errors in the whole tested interior, not probabilities or transmitted-energy fractions. The exact memory condition has **not** been imposed on the coupled curved collapse code in this checkpoint.

**Decision.** Use metric-aware steps in further collapse tests. Where stronger runs reach the compactness guard, use a horizon-penetrating validator and separately check its outer condition. This is a metric \(R^2\) numerical comparator; it neither establishes nor rules out the microscopic Einstein–Cartan mechanism on [Issue #14](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/issues/14).
