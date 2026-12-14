# Ernest Flagship 01 · CP179 · Verified stellar inputs for the central bound
**December 14, 2026 UTC · Refs #14**

**KISS.** CP178 assumed numerical bounds on two model stars. We now certify those bounds with outward-rounded arithmetic and tighten the result. In the stronger model at the tested coupling, even optimally combining **all** ordinary bound Dirac modes supplies less than **77.541%** of the positive null stress at the center. Requiring nonnegative Dirac energy density lowers the cap to **43.035%**. The remaining gap is a limit on this sector of this static model, not a no-go theorem for collapse.

## 1. Enclose the exact stellar profile, starting at the center

We use the standard [Oppenheimer–Volkoff hydrostatic equations](https://doi.org/10.1103/PhysRev.55.374) in the self-bound linear model \(\rho=\rho_s+p\). Set \(P=p/\rho_s\), \(x=r\sqrt{4\pi\rho_s}\) in geometrized units, \(\mu=M\sqrt{4\pi\rho_s}\), and \(H=\mu/x^3\). Then
\[
 \frac{dP}{dx}=-x\,f,\quad f=\frac{(1+2P)(H+P)}{1-2x^2H},\qquad
 H(x)=x^{-3}\int_0^x t^2[1+P(t)]\,dt .
\]
Start with \(P(0)=P_c\) and \(H(0)=(1+P_c)/3\). The integral form is regular at zero. In any small sup-norm box around \(P_c\), the averaging map from \(P\) to \(H\) has Lipschitz factor \(1/3\), and the pressure integral has a Lipschitz constant proportional to \(x^2\) while its denominator is bounded away from zero. Picard contraction on a sufficiently small neighborhood gives the unique regular initial solution. Beyond zero, ordinary continuation applies as long as the enclosed denominator stays positive.

Take rational endpoints \(x_j=j/n\) and \(d=(x_{j+1}^2-x_j^2)/2\). With pressure initially in \([P^-,P^+]\), test a barrier slab \([P^--16d,P^+]\). For every interior point the mass average is a convex combination of the start value and incident-cell density divided by three; the start weight runs between \((j/(j+1))^3\) and 1. Enclose \(H\) for the whole slab by the hull of those extreme choices. If the tested box has \(1-2x^2H>0\) and \(0<f<16\), the pressure cannot exit either side before the next grid point: it decreases and its maximum allowed drop is strictly less than \(16d\). The code checks these premises on every step. It then tightens the barrier using the actual interval upper bound on \(f\), recomputes its enclosure, integrates the resulting derivative bound, and updates \(H\) at the right endpoint with the exact mass weight. This avoids an ordinary solver's local truncation estimate and the center singularity.

We collect all slabs that could contain the **first** zero of pressure, from the last certified positive to the first certified negative, allowing only a short mathematical continuation of the EOS below zero to bracket the surface. The star itself ends at \(P=0\). At that surface use \(2M/R=2x_s^2H_s\), \(\rho_s=x_s^2/(4\pi R^2)\) and \(\alpha_0^2=(1-2M/R)/(1+2P_c)\) from exact EOS lapse integration and matching to the exterior time normalization. No assertion of dynamical radial stability follows from the static construction.

## 2. Certified consequences for the CP178 bound

The table uses the \(1/32768\) mesh at \(R=18\) in fermion mass units. Printed endpoints are rounded outward. Coarser meshes \(1/2048,1/8192\) are in the machine-readable result. They need not have nested interval endpoints; the proof checks enclosure independently at each resolution.

| \(P_c=p_c/\rho_s\) | Central lapse \(\alpha_0\) | \(\rho_s\), geometrized | Upper ratio of negative Dirac stress cap to fluid null stress |
|:--|:--|:--|--:|
| 0.14 | [0.722176735669, 0.722230748121] | [0.000116253813, 0.000116284756] | 9.088% |
| 0.32 | [0.554930523409, 0.555034843645] | [0.000163678949, 0.000163727904] | 77.541% |

To replay the [CP178 Bessel cap](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/199), its comparison radius solves \(R_0^2=\pi^2/[b^2-1+z\pi^2]\), where \(b=1/\alpha_{\rm floor}\) and \(z=(8\pi/3)\rho_c\) is evaluated with an upper density input. This eliminates root searching in the cap calculation. The replay also checks the original wider CP178 inputs. For the tightened density-positive estimates at \(Gm^2=0.01\), the fixed dual prices 0.78 and 0.85 give caps of **5.788%** and **43.035%**. These percentages are ceilings on a model-dependent deficit, not measured stresses or sharp optimal values.

All interval operations use integers at scale \(10^{42}\), exact rational floor/ceiling division and integer square roots. Enclosures of \(\pi\) use Machin's identity and alternating-series brackets; the lapse-ratio exponential uses a positive Taylor series plus a geometric upper tail. No floating-point decisions are used. The conservative central fluid budget uses the lower enclosed surface density, not the numerical approximate solution. The certificate is executable and internally checked, not formally verified by a theorem prover or externally reviewed.

**Limitations:** fixed static spherical background, regular center, one ordinary species and positive-frequency bound modes only. No result for antiparticle occupation, pair terms, ordinary continuum excitations, renormalized vacuum stress, a full stellar radius, or a dynamical or self-consistent Einstein–Cartan collapse. The finite-basis CP177 estimate and the all-bound CP178 proof are distinct from the present background certification. The defensible next test is to bound how much **finite-duration continuum stress** could contribute at a fixed excitation-energy budget; a point reading without a bandwidth or moment budget should not be assumed bounded.

**Replay:** `python certify.py` (Python standard library only). It emits the surface, compactness, lapse, radial-step conditions and stress-ratio enclosures in `result.json`.
