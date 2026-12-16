# CP261 | The stronger Dirac pulse refocuses in evolving geometry

**Levario Ramirez · December 16, 2026 · Research checkpoint**

**Plain-language result.** The stronger pulse from CP260 really does weaken inward light when the geometry is allowed to evolve. But the effect is brief and the light keeps moving inward. In the finest contracting replay, the inward slope rises by **0.0001455** at the test time, then drops **0.004032 below its starting value** by the end. The outgoing light never turns inward either; neither ray changes direction.

![Inward slope change and both actual slopes on the ray launch label 3. The zero of slope change in the left panel is not a zero of the inward slope.](affine_trace.png){ width=100% }

## Controlled five-doublet replay

Use the fixed CP260 five-doublet profile and rebuild each spherical launch constraint. In a center-free null-diamond patch with initial \(x\in[.05,7.75]\), compare launches at fixed \(x=3\) and at fixed \(R=3\), through \(t=1.35\). Both rays and the diagnostic tube are inside the patch's causal domain. The main amplitude is \(\alpha=.1\), initial inward-motion parameter \(\beta=.025\), and maximum sampled initial compactness about 0.0126. The paper does not simulate the illustrative 0.1 compactness used in CP260.

| Contracting launch, finest mesh | Gain at \(t=.900\) | Change at \(t=1.350\) | Return to launch slope |
|---|---:|---:|---:|
| Rebuilt exact-profile seed | +0.000145477 | −0.004032101 | 1.016526 |
| Finite-box spectral preparation | +0.000138243 | −0.004018774 | 1.013224 |

“Rebuilt exact-profile seed” means the original radial spinor profile was retained and its initial geometry solved self-consistently; it is not proven positive-frequency in the curved geometry. The alternative is positive-frequency in a specified finite setup and changes stresses: near \(x=2.397\) the sampled launch dominant-energy margin is \(-4.73\times10^{-7}\) even though ordinary density is positive. The unprojected seed has a positive sampled margin on that annular launch grid. Both stay positive in sampled ordinary density throughout the causal tube, not everywhere by a continuum theorem. In the unprojected contracting run the least negative inward slope is −1.00405 and the smallest outward slope is +0.98863. At equal areal launch radius, the early gain is 0.000145240 and the late change is −0.003938607.

## Exact checks and limits

The flat ledger's locally unique return is certified at \(t\in[1.01716456226,1.01716456230]\), and its earlier entry at \([.57757202912,.57757202915]\), by exact sign brackets and interval derivatives. At \(t=.90\) the flat signed prefix is \(-.01161187404823\), at \(1.35\) it is \(+.31804663700055\), and over the full flat trip to the center it is \(+.74973694336061\). The curved calculation stops before any center boundary. The time of crossing depends on the preparation and time coordinate; it is not an invariant time or a turnaround.

Halving the mesh reduces the independent direct-versus-matter focusing-ledger mismatch by about four. In the finest unprojected run the two maximum affine errors are \(6.74\times10^{-9}\) and \(8.92\times10^{-10}\); five separate current errors stay below \(4.0\times10^{-7}\) relative. Independent mass space/time residuals are below \(2.4\times10^{-7}\) and \(9.7\times10^{-8}\). In the \(\beta=0\) controls, the gain normalized by \(G\alpha^2\) approaches the exact flat first-order coefficient 0.145919 as \(\alpha\) decreases. The old two-doublet seed at comparable launch compactness gives \(1.2\times10^{-6}\) at the same label and time, not its own optimized stop.

**What remains.** The test confirms transient defocusing and later net focusing for these weak, classical preparations. It neither demonstrates formation or sustained expansion nor rules either out for different matter or strong gravity. A next test should quantify the resources needed to make the initial inward slope small without forcing the outgoing ray to trap first.

[CP258 null-diamond benchmark](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/279) · [CP260 exact profile and bounds](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/281) · [Ventrella–Choptuik Einstein–Dirac collapse](https://arxiv.org/abs/gr-qc/0304007) · [Winicour affine-null formulation](https://arxiv.org/abs/1910.03439).
