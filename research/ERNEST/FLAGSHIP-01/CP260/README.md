# CP260 | A stronger Dirac pulse, still far from turning light around

**Levario Ramirez · December 16, 2026 · Private research checkpoint**

**Plain-language result.** I found stronger pulses that weaken inward focusing without relying on hidden regions of negative ordinary energy density in this model. I also bounded how much stronger any admissible pulse in the same eight-profile family could be. At the stronger of the two tested stops, the best pulse must provide between **0.109% and 0.129%** of the slope change needed to turn inward light around, when the leading launch compactness is set to 0.1. This is a first-order flat-matter benchmark, not a prediction for a star at that compactness.

## Exact bracket: one fixed launch label at a time

For the real positive-frequency CP256 width basis, each independent classical doublet has a real coefficient vector \(c\). The total stress is linear in the Gram matrix \(X=\sum cc^\mathsf{T}\). Denote the leading inward affine slope gain by \(-4\pi G\,\mathrm{tr}(A X)\), and the global leading launch compactness cap by \(C\). The table bounds the **gain divided by \(C\)**. The lower endpoint is realized or exceeded by a certified explicit state; the upper endpoint holds for all states in the basis with the stated density and launch conditions.

| Ray label; central stop | Lower at central stop | Upper at central stop | Upper across the time window |
|---|---:|---:|---:|
| \(\ell=3;\ t=.900\) | 0.010933012 | 0.012881981 | 0.015158040 for \(t\in[.897,.903]\) |
| \(\ell=5;\ t=1.900\) | 0.001394245 | 0.001867969 | 0.006385160 for \(t\in[1.895,1.905]\) |

The earlier on-ray-only upper caps at the same fixed stops were 0.017108919 and 0.007085432. The new point bounds cut those by about 25% and 74%. The strengthened hypothesis requires nonnegative ordinary density at all radii through \(t=.894\) and \(t=1.890\), respectively, and launch dominant energy. These are assumptions of the upper bounds, not consequences of the equations for arbitrary data.

## How it was checked

**Upper bounds.** Add rational bulk density and launch pressure tests where relaxed numerical optima fail. Every test is necessary for a fully admissible profile. Independently verify nonnegative dual weights using outward integration and exact rational positive-definite matrix checks. This remains an upper bound even if the optimizer misses constraints or reports poor convergence. For a continuous stop-time interval, use the same density tests at both endpoints and enclose the scalar linear-interpolation error by \((b-a)^2\sup|I''|/8\). Bound derivatives of the rational beam amplitudes by exact Taylor coefficients with a geometric tail, normalized by a rigorously positive launch mass matrix. No interpolation across ray labels is claimed.

**Lower bounds.** Two frozen five-doublet mixtures pass exact all-radius launch dominant-energy tests (rational Bernstein polynomials). Independent outward IEEE interval covers prove positive ordinary density through \(t=.903\) and \(1.902\), including the whole radial tail using \(x=r^2/(1+r^2)\). The runs cover 395,113 and 1,013,630 accepted boxes. Full mass caps use monotonic launch mass between certified nodes plus independent center and tail bounds. Exact signed prefixes are \(-0.01161187404823\) and \(-0.00147761165723\); independent quadrature agrees to \(1.3\times10^{-14}\) or better. Launch DEC does not imply all later stress components satisfy DEC; here the targeted null stress can be negative.

**Why this matters.** Even the stronger profile weakens focusing by only about a thousandth of the change needed for a turn at the stated normalization. The higher-order curvature correction, any bounce, physical quantum preparation, and sustained expansion are all outside this proof. The next discriminating test is to replay the stronger \(\ell=3\) witness in the coupled characteristic solver with a separately controlled weak-amplitude limit, not to escalate directly to strong collapse.

[CP256 basis and original witness](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/277) · [CP259 fixed-stop bounds](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/280) · [Ventrella–Choptuik classical Einstein–Dirac collapse](https://arxiv.org/abs/gr-qc/0304007) · [Tresoldi Schwarzschild exterior stability preprint](https://arxiv.org/abs/2611.03708).
