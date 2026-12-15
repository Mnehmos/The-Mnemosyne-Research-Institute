# Ernest Flagship 01 · CP192 · Both radial directions have a common finite floor
**December 14, 2026 UTC · Refs #14**

**KISS.** On a fixed sphere, making one radial light direction see negative stress is easier than making *both* see it. In the two model stars, the average of the two directional readings has a finite lower limit without an energy cap. In separately optimized numerical examples with a 1% mean test-energy budget, one direction canceled up to 2.23% of the local fluid stress, but the same packets added substantially more positive stress to the opposite direction. Those examples are not upper limits on what other states could do.

## 1. Unconditional bound for the direction-averaged reading

Use the ordinary, positive-frequency free Dirac sector of the two exact static [CP179](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/200) backgrounds and a fixed sphere strictly inside the fluid, away from the center. Let both radial null directions have time component one in the static orthonormal frame. For a real even gate \(f\in H^2(\mathbb R)\) with \(\|f\|_2=1\), use nonnegative proper-time weight \(f^2\). The Gaussian is one such weight. Then the smeared sphere-average
\[
 N=\tfrac12(Q_++Q_-)=\langle \rho+P_r\rangle_{f^2}
 \quad\text{obeys}\quad
 N\ge -C_{r_*,m}\|f\|_{H^2}^2
\]
uniformly over the ordinary fermionic states, **without a particle number or total energy cap**. Geometric constants may depend on the fixed background. This is a sufficient time-regularity assumption, not an endpoint, sharp coefficient, or a directional bound. The two rays are sampled at the same fixed sphere along the static timelike trajectory, not along moving null rays.

In a radial channel \(\kappa\ne0\), \(k=|\kappa|\) and \(K=k/r_*\), the signed radial *flux* drops out of the average. The exact [CP182](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/203) Fourier feature is \(2t I+M_\kappa\), with \(M_\kappa=\begin{pmatrix}-m&-\kappa/r_*\\-\kappa/r_*&m\end{pmatrix}\), and \(t\) the auxiliary local frequency in the convolution. Put \(c_k=\sqrt{m^2+K^2}/2\), \(g=\widehat f\) (unitary Fourier convention). In the product \(g(e-t)g(e'-t)\), reflection around \((e+e')/2\) makes the \(t\)-integrated linear term exactly the midpoint; both factors are real even translates for this gate. The magnitude of the negative matrix part is at most \(2(c_k-t)_+ I\). Pauli's bound \(\gamma\le I\) reduces its maximum expectation to the trace. Write \(d\nu_\kappa(e)\) for the one-magnetic-component framed local spectral measure of the two radial legs, before angular degeneracy. Bounding constants that depend only on the probe, the trace to control is
\[
 \sum_{\kappa} k\int_{\mathbb R}|g(x)|^2
        \int_{e\le x+c_k}(x+c_k-e)\,d\nu_\kappa(e)\,dx ,
 \qquad x=e-t .
\]
The total angular weight is proportional to \(k\) for each sign, not \(k^2\). The integrand is nonnegative, so changing integration order is justified without an assumed bound.

**Low angular-barrier branch, \(e\le3K/4\).** CP190's local spectral subspace estimate applies without the Gaussian part of its proof. Since \(\omega\le(3V_*/4)k\) is below the angular barrier on a neighborhood of the probe, the evaluation map norm is \(O(\sqrt{1+k}\,e^{-bk})\) for some \(b>0\). Its range has just two components, so the trace mass of that spectral range is \(O((1+k)e^{-2bk})\), with a finite adjustment for the finitely many exceptional \(k\). At fixed \(x\) the kernel is at most \(c_k+|x|\). Summing in \(k\) gives \(O(1+|x|)\).

\newpage

**Higher branch, \(e>3K/4\).** The nonzero integrand requires \(x\ge e-c_k\ge K/4-m/2\). In particular \(x\ge-m/2\), \(k\le4r_*(x+m/2)\), and \(e\le x+c_k\lesssim1+x_+\) at this fixed mass and probe. The CP182 local Bessel-test prefix bound gives \(\nu_\kappa([0,B])\lesssim B+1+k\), from a local transfer interval of width proportional to \((B+1+k)^{-1}\). Its two-component construction is uniform in the angular index up to this explicit linear \(k\) term and includes the continuum. Thus the allowed spectral mass for each channel at fixed \(x\) is \(O(1+x_+)\). The stress factor also costs \(O(1+x_+)\). The sum of \(k\) over the remaining \(O(1+x_+)\) indices, both angular signs, is \(O((1+x_+)^2)\). Therefore the total at fixed \(x\) is bounded by a constant times \((1+|x|)^4\). Integrating against \(|g(x)|^2\) proves the \(H^2\) result.

The argument starts on compact spectral packets and finitely many angular channels. The negative trace stays finite under enlargement, and the other feature is positive. Equivalently one can define the extended lower mean by the positive feature integral minus the finite negative expectation; the positive mean may be \(+\infty\). No upper or fluctuation bound is implied. Both individual-direction operators keep the flux term and have a different feature matrix; this proof does not replace their [CP191](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/212) mean-energy estimate. The result implies \(Q_++Q_-\ge-2C\|f\|_{H^2}^2\) wherever the two directional means are finite.

## 2. Same-packet energy and fluid comparison

We separately tested the one-direction problem on the fixed star. Use \(m=\hbar=c=1\), \(R=18\) and \(Gm^2=.01\). At probes 4 and 12, we integrate regular positive-frequency continuum modes directly, preserving signed mass after angular rotation and using the CP191 finite-radius approximation to open-space \(d\omega\) normalization. Candidate packets use Legendre polynomials through degree 20 multiplied by \(1-u^2\) on the compact energy interval mapped to \(u\in[-1,1]\), continued as zero outside. Their Rayleigh quotient minimizes \(Q_+/\langle H_\infty\rangle\) in that packet space, retaining both stress signs and \(T_{00}\) on the same normalized packet. For one orbital its sphere-average factor is \(1/(4\pi r_*^2\alpha_*)\); filling the \(2k\) degenerate magnetic states makes a rotational multiplet. A vacuum/multiplet mixture uses at most 1% of the background ADM energy **in the mean**. An occupied branch can have much higher energy; this is bookkeeping on fixed geometry, not a uniformly weak self-gravitating preparation.

| Star / probe | Width 2: sampled directional cancellation | Width 3 | Width 5 |
|:--|--:|--:|--:|
| .14 / 4 | 1.952% | 0.833% | 0.090% |
| .14 / 12 | 0.377% | 0.272% | 0.150% |
| .32 / 4 | 2.231% | 0.728% | No negative witness |
| .32 / 12 | 0.435% | 0.312% | 0.182% |

Percentages use the local static \((\rho+P)_{\rm fluid}\), not the stellar mean. They are values of selected finite test states, **not upper bounds** or a proof that 1% is a physically meaningful resource in a collapsing star. The absent width-5 witness at .32/4 is not a positivity result. Eleven negative witnesses have *positive* opposite-direction stress 21.88–87.77 times the deficit; all have positive \(T_{00}\) and positive direction average. The largest demonstrated width-2 deficits use \(|\kappa|=8,16\) at radius 4, and the highest tested order, 64, at radius 12. That edge selection is a warning against treating the scan as an optimum. Linear extrapolation to cancellation would require about 45% of the background ADM energy even for the best selected case; that extrapolation assumes the same efficiency and enough orthogonal states and is **not** a realizable energy or feasibility estimate.

**Controls.** 48 star/radius/angular-sign cases at 48-node quadrature, with tests at widths 2, 3, 5. For the selected cases, repeat at 96 nodes, tighter ODE tolerance and farther normalization; reevaluate the original polynomial as well as reoptimizing. Every nonzero selected deficit-per-energy changes under same-packet replay by less than 1.6%. The computations are floating-point, not interval certifications. The analytical lower bound in §1 does not depend on those data.

**Next discriminant.** Quantify the two-direction *upper limit on allowed negative stress* by explicit low-angular spectral estimates and a rigorous angular tail. That is required before ruling out cancellation against the fluid. Only then test a radially moving ray and self-consistent evolution. No vacuum, antiparticle/pair, interacting, or collapse claim.

**Prior context.** [Dawson and Fewster](https://arxiv.org/abs/gr-qc/0604106) treat Dirac energy density along timelike curves, not this two-direction sphere average; [Fewster and Roman](https://arxiv.org/abs/gr-qc/0209036) distinguish timelike and null sampling for scalar null stress. The local spectral estimates are from [CP182](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/203) and [CP190](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/211). No literature-priority or institutional acceptance claim.
