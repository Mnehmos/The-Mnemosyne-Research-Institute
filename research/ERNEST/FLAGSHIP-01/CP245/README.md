# CP245 | Spin contact helps briefly, but cannot supply every ingredient

**KISS.** In this model, the interaction between spins can briefly slow inward-moving light. It cannot independently supply the angular stress that helps both light directions. The same spinor configuration sets both effects, so taking the largest possible value of each overestimates what the model can do. Even where all three local derivatives improved and ordinary energy density was positive, inward light was still converging. No simulated ray turned around.

**What changed:** The earlier no-contact charge bound had one angular term. The full contact model has an exact identity that also limits the useful interaction. A purely radial one-way current leaves no room for either effect. At fixed geometry the interaction lowers ordinary density and radial pressure together when its sign is helpful; the pressure–density difference, explicit stress flux and mixed geometry derivative do not change. Under contact alone the angular spin terms rotate, but their combined magnitude stays fixed. In the full equations explicit contact still cancels from the instantaneous squared angular capacity rate, though it affects the subsequent fields and their spatial gradients.

**Numerical check.** Used exact prior CP233 equations and initial data at three grid sizes, adding the previously missing mid-strength matched contact-off comparison (its constraints were solved separately). All saved fine-grid CP233 comparisons reproduce to \(1.2\times10^{-16}\) or better in the four published diagnostics checked. Across 19 runs (18 paired control/grid runs plus one finer time step), no sampled sphere entered two-way expansion. At the strongest test, the inward ray recovered 2.831% of the slope needed to turn. The full-contact profile later reached negative ordinary density: minimum \(-0.145\) in the inset, not at a numerical boundary.

![Left, early joint-derivative widths. Right, space-time samples rejected by the sharp bound after passing the independently maximized test.](joint_caps.png)

*The left plot is \(\Delta x\) times a node count, not the proper length of a connected region. Counts are spacetime grid samples, not statistically independent trials. These are derivative tests, not the signs of the expansions.*

\newpage

## Derivation and checks

Let \(n\) be the spinor norm, \(J\) its radial number current, \(Q\) its angular stress bilinear, \(Z_d\) the phase quadrature, \(M\) the axial spatial bilinear and \(\delta\) the chiral norm imbalance. The two pure Pauli identities give
\[
 M^2-\delta^2+J^2+Q^2+Z_d^2+(y_++y_-)^2+(z_++z_-)^2=n^2.
\]
A helpful contact uses \(M^2-\delta^2>0\). Its bound \(n^2-J^2-Q^2\) is sharp at fixed \(n,J,Q\) over local spinors, but does not prove any solution can saturate it over an extended region. In this model the mixed derivative is \(2Ge^S(4\pi Q-e^S m)/R^2\); its contact dependence is only through evolved variables. Using \(L=\sqrt{1-(J/n)^2},\, q_*=e^Sm/(4\pi n)\), a joint positive test needs \(q_*<L\); there the no-contact local differential action per norm \(a_0/n\) must lie below \(\max_{x\in[q_*,L]}[hx+\beta(L^2-x^2)]-F\), where \(x=Q/n,\ h=e^S/(2R),\ \beta=2|g|n/R^2,\ F=e^{2S}R^2|f|/(2n)\). The maximum is attained in the closed interval at \(h/(2\beta)\) clipped to its endpoints. Below \(8\lvert g\rvert nL/(R e^S)=1\), the optimum is the no-contact endpoint; a particular suboptimal spinor can still benefit from contact. See THEORY.md for signs, saturation construction, exact rotation, and full evolution balances.

**Contact-on replay at \(\Delta x=.005\), \(\Delta t=.00125\):**

| Initial phase | Gain in inward slope | Max contact strength \(8\lvert g\rvert nL/(Re^S)\) in test mask | Joint derivative nodes passing density gate | Lost to sharp cap after loose pass |
|:--|--:|--:|--:|--:|
| 0.10 | 0.0432% | 0.303 | 295 | 38 / 14,160 |
| 0.35 | 0.5868% | 1.166 | 300 | 598 / 2,962 |
| 0.65 | 2.8309% | 2.865 | 322 | 946 / 1,673 |

The finest strong run has a minimum signed-direction margin of 0.87448 in slope units on the monitored rays and \(1-2Gm/R\ge.79588\) at the sampled causal nodes. All 322 joint-positive nodes in that run disappear in a *frozen-data* contact-off source comparison; none produces an anti-trapped sphere. At the strongest such initial event, the inward slope is \(-.94884\) despite a positive derivative of \(+.38553\), and \(\rho=.10239>0\). Last joint-positive sample was \(t=.065\). The separate fully evolved contact-off run does not agree with a mere stress toggle: it has its own constraint solution. The strong-run time-step halving leaves the node counts identical; the maximum ray recovery fraction changes by less than \(9\times10^{-11}\). All comparisons are causal-annulus tests; positive local density is not a complete matter admissibility condition.

**Verification and provenance.** The Pauli identity and commutators were expanded symbolically. In 600 generic complex fixtures, independent orthonormal contractions, both underlying source routines, contact rotation and full chiral balances reproduce the equations to at most \(3.4\times10^{-14}\) in the tested units. The 117 exact-bound spinor fixtures have maximum numerical residual \(6.2\times10^{-16}\). Fine strong-run null residuals are \(6.87,6.64\times10^{-5}\) and mass-gradient residual \(2.83\times10^{-4}\); affine integration residual \(7.10\times10^{-7}\). Baseline sources and numerical CSV are supplied in the replay package. Smaller spatial steps lower these residuals in the tested profile. A formal initial-value or continuum proof is still absent.

**Literature and scope.** Follow [CP244](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/265), [CP233](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/254), [Freidel–Minic–Takeuchi Eq. 23](https://arxiv.org/pdf/hep-th/0507253#page=6) for the axial-current interaction, and [Ventrella–Choptuik](https://arxiv.org/abs/gr-qc/0304007) for torsion-free massless Dirac collapse. This checkpoint is an exact local restriction and a finite numerical replay, not a general assertion about Einstein–Cartan matter, realistic stellar preparation, horizon avoidance or sustained expansion. Next, measure the radial gradient terms that can replenish the angular capacity as the pulse travels, then test whether that replenishment survives phase controls, conservation and positive ordinary density.
