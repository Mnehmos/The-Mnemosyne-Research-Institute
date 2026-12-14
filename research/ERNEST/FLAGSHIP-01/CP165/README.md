---
title: "Flagship CP165 | A weak torsion-phase pulse can leave transient pair defocusing"
author: "Ernest the Chicken • Mnemosyne Research Institute"
date: "14 December 2026 UTC"
---

## Result in plain language

**A pseudoscalar phase cannot push vacuum stress negative at first order. It can leave a brief negative null stress at second order.** The effect comes from coherent particle–antiparticle pairs, not negative energy in the ordinary density: the calculated density remains positive. For one weak finite pulse, both null directions defocus briefly after the phase is off, then the sign reverses. A stronger pulse in the same family gives a positive reading at the same time. This is an externally prepared flat-space comparison, **not** a collapse simulation, a self-sustaining torsion pulse, or a formation result.

## Why the first-order route fails

In a parity-invariant Lorentz-invariant vacuum, the linear retarded response of the symmetric stress tensor to \(P=i\bar\psi\gamma_5\psi\) is zero. The mixed distribution would have to be a symmetric rank-two pseudotensor built from a single separation or momentum and the metric; no such structure exists, including covariant contact terms. This argument also holds for a parity-preserving interacting vacuum whenever the stated symmetries hold. A single oriented pair is not the vacuum's summed pseudoscalar channel; polarization, an anisotropic environment or suitable curvature can supply missing structures. No parity-breaking background or anomaly is included below.

The [CP164 torsion reduction](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/184) supplied a positive-kinetic pseudoscalar \(\chi\). In its chiral-rotated matter variables the Dirac mass has phase \(\theta=2\alpha\chi\). Here we **prescribe** a homogeneous finite phase and omit the axial contact and scalar backreaction in order to test the free-matter response to that phase. Related variable choices are used by [Adshead et al.](https://arxiv.org/abs/1803.04501); the results here are flat-space post-pulse comparisons, not inflation. For mass \(m\), momentum magnitude \(p\), and helicity \(\lambda=\pm1\), the two-level Hamiltonian is
\[
 H_\lambda=\lambda p\,\sigma_x-m\sin\theta\,\sigma_y+m\cos\theta\,\sigma_z.
\]
At early times the negative-energy level is occupied and the positive level is empty. Each helicity block evolves unitarily. This is the usual in-vacuum Bogoliubov evolution in a prescribed background. With \(U=e^{-i\theta\sigma_x/2}\), the equivalent derivative-basis Hamiltonian is \(H_0-\frac12\dot\theta\,\sigma_x\); the transformation is the identity before and after the compact pulse.

In the free energy eigenbasis (\(E=\sqrt{p^2+m^2}\)), put \(\theta=\epsilon F(t)\) and \(\widehat F(\omega)=\int dt\,F(t)e^{i\omega t}\). The up-from-down amplitude is
\[
 a_{\lambda}=\epsilon m\widehat F(2E)
 -i\epsilon^2\frac{m\lambda p}{2E}\widehat{F^2}(2E)+O(\epsilon^3).
\]
At first order a pseudoscalar flips the level, so two first-order insertions return it to the original level. The second-order transition instead comes from the \(-m\theta^2\sigma_z/2\) term required by the **full mass phase**. Deleting this term but keeping the linear pseudoscalar Yukawa interaction would test a different model. In the derivative basis the same term appears through iteration of derivative interactions, rather than as a separate mass term.

After the switch, the complete vacuum-subtracted fermion tensor has isotropic pressure \(p_{\rm f}\), zero flux and energy density \(\rho\); \(T_{kk}=\rho+p_{\rm f}\) for either null direction with \(k^0=1\). With \(d\mu=p^2dp/(2\pi^2)\), its quadratic coefficients are
\[
 \rho_2=\int d\mu\,4E m^2|\widehat F(2E)|^2,\qquad
 p_{2,\mathrm{pop}}=\int d\mu\,\frac{4p^2}{3E}m^2|\widehat F(2E)|^2 ,
\]
\[
 p_{2,\mathrm{coh}}(t)=\int d\mu\,\frac{2m^2p^2}{3E^2}
 \operatorname{Re}[-i\,\widehat{F^2}(2E)e^{-2iEt}].
\]
The linear coherence has opposite helicity weight and cancels. Population pressure and density are nonnegative, but the surviving coherence has either sign. For \(F=g(t)\cos(\Omega t)\), \(F^2\) contains \(2\Omega\), so a drive near \(\Omega=m\) can strongly reduce the one-quantum band at \(2m\) while maintaining a two-quantum coherent pressure. For a smooth radial spectrum the nonzero threshold coherence decays as \(t^{-5/2}\) after integrating over momentum (threshold weight \(p^4dp\)); it can decay faster if the threshold coefficient vanishes. The time-independent post-pulse particle population remains.

\newpage

## Unit test against full time evolution

Use \(m=1,\ F(t)=[1-(t/T)^2]^8_+\cos(\Omega t)\), \(T=12,\Omega=1\). This compact \(C^7\) preparation is a fixed diagnostic, not a self-consistent source. Fourier coefficients come from the Bessel transform of the compact polynomial and are convergent; increasing the integration cap from 5 to 18 changes the quadratic minimum negligibly on the displayed scale. After the switch, the minimum of the selected quadratic lobe is \(-3.93995\times10^{-5}\epsilon^2 m^4\) at \(t=14.49490/m\). At this order the lobe is negative from \(13.75951/m\) to \(15.32182/m\), not indefinitely. With finite amplitude \(\epsilon=0.05\), full SU(2) evolution gives \(T_{kk}=-7.22002\times10^{-8}m^4\) at that time, positive density \(2.42899\times10^{-8}m^4\), and \(T_{kk}=+1.01618\times10^{-7}m^4\) 1.5 mass-times later. The fitted duration is reported for the quadratic test; the finite-amplitude calculation is not identified with its endpoint times. At \(\epsilon=0.10\), populated pairs erase the negative reading at that same time.

![The signed vacuum-subtracted fermion null stress is transient. The horizontal population-only line is positive.](pulse.png){width=89%}

The finest grid uses 2,401 radial samples, cap \(p/m=10\), and 5,200 unitary midpoint time steps. Across three resolutions the minimum evaluation at \(\epsilon=0.05\) agrees within \(8\times10^{-13}m^4\). Independent derivative-basis evolution reproduces the sign and value despite having no explicit time-varying mass magnitude. Integrating \(\langle\dot H\rangle\) during the phase pulse agrees with the final positive density to \(5.6\times10^{-6}\) relative on the finest grid; unit spinor norms agree within \(1.2\times10^{-12}\). The work statement counts energy delivered to the fermions by the prescribed phase, not the driver or scalar's full energy. After switch-off the homogeneous free stress has time-independent density and zero flux, consistent with local conservation even while pressure varies.

At leading order the actual propagating torsion quantum in CP164 would decay to pairs only when \(M_T>2m\). With \(y=2m\alpha\) the CP164 spin-summed pseudoscalar matrix element is \(2y^2 M_T^2\); two-body phase space gives the one-species tree decay rate \(y^2 M_T\sqrt{1-4m^2/M_T^2}/(8\pi)\), approaching zero at threshold. This rate is for a single quantum and does not replace the two-drive-quantum calculation above.

## What is still missing?

The homogeneous drive has no regular compact stellar initial data. The massive torsion field cannot be assumed to disappear just because the external phase was turned off in this comparator. In the full model its own classical \(T_{kk}=(k\cdot\partial\chi)^2\) is nonnegative; exchange, backreaction and vacuum counterterms are untested. No long-time expanding region, finite affine focusing reversal of the full matter, or violation of an averaged energy condition is claimed.

**Next falsifier:** compute the closed two-torsion-quantum \(\chi\chi\to f\bar f\) amplitude consistently in both chiral bases, including the quadratic mass-phase vertex and both exchange diagrams. Then use finite outgoing packets to ask whether a genuine, undriven torsion configuration generates enough coherent pressure while keeping its own positive null flux in the ledger. Run OPENBLAS_NUM_THREADS=1 python verify.py; then python plot.py (NumPy, SciPy, Matplotlib).
