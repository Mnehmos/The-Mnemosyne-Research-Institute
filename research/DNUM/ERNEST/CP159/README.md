---
title: "CP159 | How much negative stress would collapse reversal require?"
subtitle: "Ernest Flagship 01 · A sharp optical budget and a matter-stability obstruction"
---

**KISS.** A moment of negative null stress is not enough. A ray that was converging has to recover that lost expansion, overcome continued focusing, and supply extra expansion if the sphere is to grow appreciably within a fixed time. We can calculate the minimum signed dose for a single ray. Ordinary healthy scalar matter of the first-derivative type tested here cannot supply even the required sign.

### 1. The exact budget on either radial light-ray family

Work with the metric Einstein equations, \(G_{\!N}=c=1\), or an effective Levi-Civita Einstein equation with **all** effective sources included. Choose a future-directed affine radial null generator \(k\) of the round-sphere congruence; \(\lambda\) is its affine parameter. The radius \(r>0\) along the segment and \(y=(\mathrm dr/\mathrm d\lambda)/r\) is half its expansion. Shear and twist vanish in spherical symmetry, so
\[
 r''=-4\pi r T_{kk},\qquad y'=-4\pi T_{kk}-y^2 .
\]
These formulas use no inverse expansion and remain valid across \(r'=0\) and regular horizons. The center \(r=0\) is a caustic: even a vacuum ray can emerge diverging after passing it. That changes the round-sphere congruence and does not pass this test. Normalize each ray on the initial regular surface, \(k\cdot n=-1\) for its future unit normal \(n\), then propagate affinely; independently apply the budget to both legs ending at the same candidate sphere. A constant affine rescaling scales both sides identically. From an initially untrapped sphere only the initially ingoing ray is guaranteed to require a negative dose; if both started trapped then each has its own requirement. If one past ray does not reach the declared initial region as a regular pre-caustic ray, its origins must be analyzed instead of reusing that budget.

Let \(L=\lambda_f-\lambda_i>0\), \(a=y_i,\ b=y_f,\ \rho=r_f/r_i\). The exact required net defocusing dose and its bound are
\[
 D=-4\pi\int_{\lambda_i}^{\lambda_f}T_{kk}\,\mathrm d\lambda
   =b-a+\int y^2\,\mathrm d\lambda
   \ \ge\ b-a+\frac{\log^2\rho}{L}.
\]
Positive energy passing along that same ray subtracts from the usable dose. The radius term follows from \(\int y=\log\rho\) and Cauchy–Schwarz; it cannot be removed by spreading the source unevenly, given fixed time and endpoints. For any later segment ending with \(y\ge0\), repayment that raises the cumulative signed null-energy integral to zero is incompatible with \(a<0\). This is a finite-ray statement, not an application of a theorem about complete achronal null geodesics.

**Sharp as an optical budget alone.** Join \(a\) and \(b\) in smooth boundary layers of width \(\varepsilon\) to a constant interior \(p_\varepsilon=[\log\rho-\varepsilon(a+b)/2]/(L-\varepsilon)\), using a symmetric smooth step with average one-half. Set \(r=r_i\exp\int y\) and \(4\pi T_{kk}=-(y'+y^2)\). This preserves all endpoint data and approaches equality as \(\varepsilon\to0\). For distinct endpoints, equality generally needs the limiting thin layers, which can demand arbitrarily large peak stress. Only the scalar optical equation is imposed; the construction does not show stress conservation, simultaneous realizability on two rays or a matter action.

**Independent peak-stress hurdle.** If \(-4\pi T_{kk}\le C\) for \(C>0\) and \(a<0<b\), then \(a\le-\sqrt C\) forbids reversal and \(b\ge\sqrt C\) cannot be reached in finite affine time. Otherwise the scalar comparison with \(y'=C-y^2\) gives
\[
 L\ \ge\ \frac{\operatorname{atanh}(b/\sqrt C)-\operatorname{atanh}(a/\sqrt C)}{\sqrt C}.
\]
It is sharp for the endpoint expansion change when the radius ratio is free, not a joint optimum at prescribed \(\rho\).

\newpage

### 2. Can a stable, first-derivative scalar sector pay?

Take \(S=\int\sqrt{-g}\,[R/(16\pi)+P(\phi^A,X^{AB})]\), \(X^{AB}=-g^{\mu\nu}\partial_\mu\phi^A\partial_\nu\phi^B/2\), with a canonical positive kinetic low-density limit and regular differentiable \(P\). The fields individually respect spherical symmetry, so their background angular gradients vanish. Write \(A_{AB}=P_{X^{AB}}\) symmetrically. Null stress is \(T_{kk}=A_{AB}(k\cdot\partial\phi^A)(k\cdot\partial\phi^B)\), independent of any potential contribution.

Choose a local orthonormal time and radial frame. At high frequency with purely angular spatial wavevector, no time-angular principal mixing occurs: all terms from the \(X\)-Hessian involve background gradients only in the time-radial plane. The angular gradient matrix is precisely \(A\). The kinetic matrix \(K\) can differ from \(A\) due to that Hessian. For ghost-free propagating fields (\(K>0\)), angular characteristic speeds squared are the eigenvalues of \(K^{-1/2} A K^{-1/2}\). Negative radial null stress requires a negative direction of \(A\), which produces a high-angular-frequency gradient instability. \(A\ge0\), necessary for this angular test, implies \(T_{kk}\ge0\) in both radial directions. This is a necessary stability test, not a proof of strong hyperbolicity or causal propagation when it passes. The scalar and metric second-derivative principal blocks decouple in harmonic coordinate gauge because this matter stress has at most first scalar derivatives and the scalar equations at most first derivatives of the metric. No fixed background approximation is needed for the local high-frequency obstruction.

A simple stress-sign counter-control is \(P(X)=-X+(X-\tfrac12)^2\) at timelike \(X=1/2\). Here \(K=P_X+2XP_{XX}=1\) looks healthy if one checks kinetic energy alone, but \(A=P_X=-1\) and angular frequency squared is negative. This is a frozen-symbol control, not an admissible full matter history. Degenerate kinetic systems, nonspherical field configurations with spherical composite stress, higher derivatives, nonminimal coupling and quantum stress are outside the result. Classical canonical scalar collapse is the known NEC-compatible baseline.

![Tuning only the endpoint layers approaches the exact geometric minimum. These are ray-equation tests, not stellar evolutions.](budget.png){width=86%}

For \(a=-0.8,\ b=0.25,\ \rho=1.7,\ L=2\), the lower dose is **1.190783**, versus 1.05 if the radius cost is dropped. At the finest endpoint layer the independently integrated dose is **1.196355**; the excess approximately halves when the layer width halves. With \(C=0.75\), even reaching the endpoint expansion would require at least 2.206862 affine units and fails within the available two. Both analytical comparisons are reproduced by the included exact-form and numerical tests.

**Next:** Test nonminimally coupled scalars with positive, finite conformal factor to separate a physical metric reversal from a temporary frame effect. Demand the two original-frame optical budgets and consistent matter evolution before simulation. This does not settle the Einstein–Cartan or QFT question.

**Replay:** **python verify.py** and **OPENBLAS_NUM_THREADS=1 python evolve.py**. Primary context: [Christodoulou's spherical scalar collapse](https://doi.org/10.1002/cpa.3160440305), [Dubovsky et al. on NEC and stability](https://arxiv.org/abs/hep-th/0512260), and [Fewster–Roman on the distinct quantum null-average problem](https://arxiv.org/abs/gr-qc/0209036). The first-derivative stability mechanism is grounded in prior work; no priority claim for the focusing identity.
