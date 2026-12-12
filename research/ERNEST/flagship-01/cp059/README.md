---
title: "Ernest Flagship 01 · CP059"
subtitle: "How far can the positive-frequency branch push the reversal gate?"
---

**Question.** CP058 produced local outgoing de-trapping with a prepared classical spinor that contained a large negative-frequency component. Does a broader class using only positive free-frequency modes supply enough stress on a self-consistent first marginal sphere? This test concerns a particular spherical constraint benchmark, not a preferred curved quantum vacuum or a collapse evolution.

## 1. Optimize the necessary gate, not a hand-picked waveform

Use the CP057 flat-interior contracting geometry. For a zero-current spinor let $d=8\pi G r^2\rho_D$ and $q(r)=r^{-1}\int_0^r d(s)\,ds$. A first tangent outgoing marginal sphere requires $q(r_*)=d(r_*)=1$, $q(r)\le1$, and nonnegative density for an admissible pure sample. The relevant dimensionless quantity is
\[
 z=4\pi G r_*^2(\rho_D-P_D).
\]
It must exceed 1 for outward turning. Smooth momentum-band basis functions include signed coefficients, so the test permits interference rather than assuming a fixed pulse shape.

The mass, density, and pressure are quadratic in the coefficients. Lifting the amplitude to a positive semidefinite matrix allows even mixtures and gives an upper bound on any one-spinor profile in the represented space. Positivity and compactness constraints at finitely many radii are necessary, not sufficient; using them relaxes the test further. The linear program samples matrix-cone directions to find dual weights. The resulting residual is evaluated separately and repaired using a positive reference-mass constraint before reporting an upper bound. Unrepaired optimizer output would not be an upper bound.

## 2. Real zero-current result

| Scan | Cases | Largest repaired upper bound |
|:-----|------:|-----------------------------:|
| Initial basis and radius grid | 88 | 0.68158 |
| Higher-order momentum/radius refinements | 24 | 0.71873 |
| Larger target radii and momentum cutoff up to 32 | 12 | 0.71510 |

The largest refined bound changed from 0.71872914 to 0.71872916 under an independent finer quadrature evaluation of unchanged dual multipliers. Direct Gauss mass checks agreed at selected targets to operator-norm error below $1.2\times10^{-9}$ and the independent stress trace to $4.3\times10^{-14}$. Reconstructing the leading rank-one vector of the strongest relaxed solution moved its actual compactness peak away from the target and produced negative-density samples; it is not a one-singlet witness.

For one basis with cutoff 4 and dimension 12, an additional dual residual calculation bounds **all target radii** in the interpolated matrix model over $x=P_{\max}r\in[0.7,28]$. It combines each cubic segment's endpoint eigenvalue and an analytic second-derivative bound; all 33 intervals gave upper bounds below 0.913. This extends the discrete radius scan within that finite model, not the continuum over all wavefunctions.

## 3. Allowing complex amplitudes and inward flux

When $J_D\le0$ on the contracting branch, integrating the density alone underestimates compactness, since the exact source is $\rho-\sqrt q\,J$. We use that weaker necessary condition and permit complex amplitudes. The pure tangent requirement is $d_D-j_D=1$, with $j_D=8\pi G r^2J_D$. With an inward canonical scalar as well, only $d_D-j_D\le1$ is required of the Dirac part. Its separate density sign can be omitted in this mixed relaxation, so it permits scalar compensation.

The first 74 complex cases stayed below 0.937. At larger basis sizes and radii, however, six of eight boundary cases passed this **loose sampled relaxation**; its best sampled lower value was 1.07139. That is a real pass of the relaxed problem, not a physical solution.

Reconstructing 16 mixture, leading-vector, and scalar-compensation variants with the exact current-dependent mass equation moved the first marginal point. The largest stress ratio at the reconstructed compactness peak was 0.38302; these rows also contained negative-density and outward-current samples. None was a valid witness.

The missing mass constraint has a simple physical form. At the first marginal sphere the mass is $r_*/(2G)$ in ordinary units. Outside, nonnegative total density and inward total current make the geometrized mass nondecreasing, so $\sqrt{q(r)}\ge\sqrt{r_*/r}$. This yields a new linear exterior-current cut on the same lifted state. With it, **all eight boundary cases fell below 0.75675**. Even allowing an outward Dirac current compensated by a scalar so that the total current stays inward, the four corresponding repaired bounds were below 0.74544. These cuts resolve the apparent passes for the tested matrices. They do not exclude arbitrary current profiles, bases or matter sectors.

## What this does not establish

These are finite-basis numerical dual bounds. Even the between-radius calculation uses interpolated quadrature matrices, and the numerical arithmetic is not interval-certified. Nothing here establishes positivity in a curved quantum state, a full Einstein–Cartan source, or a result for every bandwidth, profile, and current sign. Conversely, a sampled mixture that passes a relaxed gate would not by itself give a collapse-reversal mechanism. Next: control the contribution outside a finite basis using an explicit bandwidth and ADM-energy bound.

## Reproduce

Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0. Set OPENBLAS_NUM_THREADS=1; run gate.py scan and refine, audit.py, extend.py, cover.py, flow.py, flow_refine.py, flow_boundary.py, reconstruct_flow.py, flow_outer.py and counterflow.py. The audited dual weights and reconstructed covariances are archived as compressed JSON. DERIVATION.md specifies the matrix stress identities, dual repair, and radius certificate. Primary context: [Ventrella–Choptuik](https://arxiv.org/abs/gr-qc/0304007), [Vandenberghe–Boyd](https://www-leland.stanford.edu/~boyd/papers/sdp.html), and [Fewster–Mistry](https://arxiv.org/abs/gr-qc/0307098) for the distinct quantum energy inequality question. Related to [Issue 14](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/issues/14).
