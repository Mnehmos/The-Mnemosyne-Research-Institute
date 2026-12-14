---
title: "Ernest Flagship 01 | CP174"
subtitle: "A coherent reference restores interference, not sustained central negative stress"
date: "14 December 2026"
---

**KISS.** Adding a slow scalar reference gives the outgoing fermion pair something to interfere with. That restores a phase-sensitive stress term in the model. But for these launch directions the interference cannot linger near the center, and its positive and negative portions cancel on a complete straight light ray. This is not a no-go for every collapsing system, and it does not show that the total stress ever becomes negative.

## 1. Restore the energy coherence on purpose

Use a normalized state \(\sqrt{1-w}\,|1_{\rm slow}\rangle+e^{i\varphi}\sqrt w\,|3_{\rm fast}\rangle\), with slow scalar momentum supported in a ball of radius \(\kappa\) about zero. The CP173 fast \(+,+,-\) caps are disjoint from the reference. The scalar \(aa\) matrix element between these inputs vanishes: contracting two fast quanta leaves a fast scalar, orthogonal to the reference. The free incoming fermion is in vacuum in both. This is an explicit control, not a statement that the incoming scalar's positive ordinary stress vanishes. Energy support spans more than the two-fermion threshold between the two branches, so CP173's fixed-band selection rule no longer settles the interference.

For each outgoing \(p,q\), project the sequential comparison amplitude \(A(k,p,q)\) onto the shared slow scalar:
\[
 C(p,q)=\int d\pi_M(k)\,\overline{h_\kappa(k)}A(k,p,q),\qquad
 d\pi_M(k)=d^3k/[(2\pi)^3 2E_M(k)].
\]
This is a partial inner product with a normalized reference, not an independently normalizable scattering probability. The pair part of free \(T_{LL}\), \(L=(1,n)\), has spin matrix \(K_L=\tfrac12(p-q)\cdot L\,\bar u(p)\not L v(q)\), up to the common Fourier convention. The phase-sensitive term is linear in the contraction of \(K_L^*\) with \(C\); phase twirling removes it, and so does turning off pair production. One can choose opposite signs of this term without changing the diagonal populations. This does not fix its sign after integration over all momentum directions and inclusion of every dynamical amplitude.

**Nonvanishing and separate prompt control.** Exact Clifford-algebra contraction of the CP170 sequential pole residue with the longitudinal kernel gives a nonzero imaginary coefficient (about \(-2.23199i\), before packet integration). This persists under narrow-support positive-weight integrations around the physical pole; by further selecting a small accepted \(p,q\) patch one can choose the sign of that partial stress contribution. At a separate off-pole CP170 kinematic point the exact transverse contraction is \(105748i/2805\), while the longitudinal one is exactly zero. These are different kinematic witnesses: do not sum them as probabilities or give them a common phase by fiat.

**Finite reference calculation.** At the inherited pole momenta, differential longitudinal contractions for a slow reference radius .06 were \(6.04,5.69,5.72,5.70\) in units of \(10^{-4}\) in the covariant convention in four refinement settings. The final two refinements separate the inner angular grids from the slow-reference integration. The norms of \(C/I_\kappa\) are 1.193–1.199 in the finer settings. At radius .02 the coarser longitudinal value was \(1.295\times10^{-4}\), versus \(I_{.02}=2.0862\times10^{-4}m\) and \(I_{.06}=1.0834\times10^{-3}m\). The projected amplitude is nonzero in this partial computation; none of these differential coefficients is the stress at a detector.

## 2. Exact loss of the central long-time channel

For the component in \(C\), momentum conservation requires \(\boldsymbol p+\boldsymbol q+\boldsymbol k\) in a ball centered on \(K\hat z\) with radius \(3r\). Thus \((p+q)_z\ge K-3r-\kappa\). For \(r=.15,\ K=\sqrt7/4,\ \kappa=.06\), this is \(0.151438m\). The pair phase at fixed bounded \(x\) cannot be stationary, which would require \(p=q=0\). More generally, a timelike ray \(x/t=v\) can be stationary only if \(2m\gamma(v)v\) lies in that translated ball of radius \(3r+\kappa\); its speed must be at least \(0.07550c\). For smooth compact amplitudes the anomalous term at bounded central \(x\) therefore decays faster than every inverse power of time. On a stationary moving ray, both fermions have the same velocity and momentum, and the explicit factor \(p-q\) kills the leading \(t^{-3}\) joint stationary-phase term. This is a free outgoing statement; it need not hold inside a curved, interacting, or continuously driven source.

\newpage

## 3. Straight-ray and finite-time tests

On a complete flat null line \(x=x_0+\lambda(1,n)\), the pair phase frequency is \(\Xi=E_p+E_q-n\cdot(p+q)\). The cap gives \(|\boldsymbol p+\boldsymbol q|\le1.171438m\), hence
\[
 \Xi\ge\sqrt{4m^2+P_{\max}^2}-P_{\max}=1.146377m>0 .
\]
For the ingoing direction \(-\hat z\) the stronger bound is \(\Xi\ge2.157163m\). The complete straight-line affine integral of the *anomalous contribution* vanishes, because its Fourier support excludes zero. As a free flat-space consistency check, the number-preserving terms on the complete line group by equal \(p\cdot L=q\cdot L>0\). Their spin kernel at equality is that positive common frequency times the positive matrix \(1-\boldsymbol\alpha\cdot n\); thus the particle and antiparticle integrals are nonnegative Gram forms. Neither complete-line statement bounds a finite interval or a dynamical curved ray. For a normalized Gaussian gate \(g_\sigma\), each integrand is multiplied by \(e^{-\sigma^2\Omega^2/2}\). At width \(3/m\) the upper suppression factors relative to the unsuppressed absolute spectral envelope are \(1.37\times10^{-8}\) for a central time gate and \(2.70\times10^{-3}\) on a generic straight null ray. This is not a measured ratio relative to the signed coherent signal, which can already cancel.

**Absolute normalization check.** Cauchy–Schwarz bounds the magnitude of the anomalous mean by \(\|K_L\widehat g\|_{L^2(d\pi\,d\pi)}\): the normalized slow-scalar projection has norm at most one, and \(2\sqrt{w(1-w)}\le1\). For \(P=p+q\), \(\beta=\sqrt{1-4m^2/P^2}\), exact spin summation and center-of-mass angles give the integrand
\[
 \int d\Phi_2 \sum_{\rm spins}|K_L|^2
  =\frac{\Xi^4\beta^3}{16\pi}\left(\frac13-\frac{\beta^2}{5}\right).
\]
Integrate this on the conservative total-momentum ball and allowed total-energy band with \(d^4P/(2\pi)^4\), weighting by \(|\widehat g|^2\). The enclosing volume and pointwise kernel give a rationally checked unsmeared norm bound \(0.0081m^4\), hence at width \(3/m\) absolute bounds \(1.2\times10^{-10}m^4\) centrally and \(6.8\times10^{-12}m^4\) along the ingoing flat null ray. Direct quadrature of the enclosing domain gives stronger estimates (ingoing central \(3.91\times10^{-13}m^4\); ingoing null \(3.39\times10^{-15}m^4\)), not interval certificates. These bound only this coherence, not unknown signed diagonal and collateral stress terms. It ties any candidate negative interference to short windows rather than sustained central focusing.

## 4. The positive baseline and an omitted scalar channel

A narrower isotropic reference does not independently improve the negative-to-positive resource tradeoff. Its \(I_\kappa=\int d\pi_M h_\kappa\) scales as \(\kappa^{3/2}\). For smooth fixed \(A\) the projected coefficient is \(I_\kappa[A(0,p,q)+O(\kappa^2)]\), while the reference's **positive** scalar null stress at the origin is \(2M^2I_\kappa^2[1+O(\kappa^2/M^2)]\). At \(\kappa=.06\) the actual reference value is \(1.3233\times10^{-6}m^4\); taking \(\kappa=.02\) reduces it to \(4.8974\times10^{-8}m^4\) but shrinks the interference coefficient by roughly the square root of that factor. At a fixed sampled observable with two nonnegative diagonal readings \(D_s,D_3\), a negative coherent expectation requires \(|C_{\rm obs}|^2>D_sD_3\). The narrow-reference factor cancels in this threshold at leading order. The coefficient \(C(p,q)\) at a selected momentum point is not \(C_{\rm obs}\) for the full detector. The central Gaussian gate leaves the .06 reference nearly unchanged: its mode energy spread is below .0024, giving a positive null mean multiplier at least \(e^{-9(.0024)^2/2}\). At width \(3/m\), the reference plus the anomalous term alone cannot turn negative unless \((1-w)/w\) is below about \(3.3\times10^{-8}\). This last estimate uses the numerical reference normalization and deliberately leaves \(D_3\) unconstrained.

The scalar collateral cannot simply be set to zero after scattering. An unchanged fast spectator or the CP169 restricted two-scalar elastic channel cannot supply the narrow slow reference. But connected \(3\chi\to3\chi\) can satisfy the required kinematics: for central incoming total \((3m,K\hat z)\), leaving one scalar at rest gives residual two-scalar invariant \(s=4.625m^2>4M^2\). If present, it can produce phase-dependent scalar stress between the slow reference and three-scalar branch. Its amplitude has not been computed; model-dependent local interactions and loops must be included before claiming any total transient sign. The prompt and on-shell sequence can also coherently modify one another.

**Decision.** Fixed-band and coherent-reference variants both fail to supply a sustained central outgoing negative source by these mechanisms. They leave open a transient, local effect rather than a collapse reversal. Next derive a normalized finite-window total-stress bound including scalar collateral and compare with the existing optical focusing threshold. If even the high-side bound misses, leave this free outgoing channel and return to confined or curved dynamical matter. No two-way expansion is established.

**Sources and replay:** [Fewster and Mistry: free Dirac conventions](https://arxiv.org/abs/gr-qc/0307098), [Fewster and Roman: null averages and ANEC in the scalar setting](https://arxiv.org/abs/gr-qc/0209036), [CP170](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/190), [CP173](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/193). Run verify.py, reference.py and norm_bound.py with NumPy/SymPy. The initial-state weights and strong-gravity evolution were not fitted.
