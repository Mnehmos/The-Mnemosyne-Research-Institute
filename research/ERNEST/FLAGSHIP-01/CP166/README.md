---
title: "Ernest Flagship 01 | CP166"
subtitle: "Two real torsion quanta can make a pair, but threshold suppresses it"
date: "14 December 2026"
---

**KISS.** Two individually subthreshold torsion quanta can together create a fermion pair. This is an energy-conserving alternative to CP165's externally imposed field. It is **not** a source of sustained negative stress: this calculation gives a production amplitude, not the sign of the complete stress. Near threshold slow outgoing particles suppress the rate cubically; head-on final directions can be suppressed still more. A calculation forgetting the quadratic interaction gives the wrong answer even before considering gravity.

## 1. Exact amplitude in the reduced model

Use metric \(+---\), \(\hbar=c=1\), one mass-\(m>0\) neutral Dirac species and healthy canonical pseudoscalar \(\chi\) of mass \(M\), with CP164's leading flat-space interaction \(\alpha\partial_\mu\chi\,\bar\psi\gamma^\mu\gamma_5\psi\). The equivalent mass phase is \(-m\bar\psi e^{2i\alpha\chi\gamma_5}\psi\). The phase rules give a pseudoscalar vertex \(2m\alpha\gamma_5\) and the two-\(\chi\) contact \(i4m\alpha^2\), including the identical-leg factor. CP164's four-fermion operator cannot attach to this process at tree level with two external fermions; it is not discarded in any claim about the full nonlinear EFT. No external gauge fields, anomalies, loops or graviton exchange are included. Perturbation theory presumes energies beneath the effective-theory cutoff and weak dimensionless coupling at the tested energy.

Let \(k_1+k_2=p+\bar p\) and \(q_i=p-k_i\), with all external momenta on shell. Write \(S_i=(\not q_i-m)^{-1}\) and suppress the common \(i\) in the diagram. For fixed external spin, the derivative diagram per ordering reduces to
\[
\bar u\not k_i\gamma_5 S_i\not k_j\gamma_5v
=-\bar u(\not q_i-m)^2(\not q_i+m)^{-1}v
=\bar u\left[-\not q_i+3m+4m^2\gamma_5 S_i\gamma_5\right]v .
\]
The left and right endpoint reductions use \(\bar u\not p=m\bar u\), \(\gamma^\mu \bar p_\mu v=-mv\), and \(\{\gamma^\mu,\gamma_5\}=0\). Summing orderings gives \(\bar u[-\not q_1-\not q_2+6m]v=4m\bar uv\), precisely the phase contact. Thus there is no freedom to choose a separate relative sign. Equivalently,
\[
{\cal M}=4m\alpha^2\bar u\left[1+m\left(\frac{\not k_1}{D_1}+\frac{\not k_2}{D_2}\right)\right]v,
\qquad D_i=q_i^2-m^2 .
\]

## 2. Threshold, angular structure, and one-quantum contrast

In the center-of-momentum frame let each particle have energy \(E=\sqrt{s}/2\), incoming momentum \(\pm k\mathbf e_z\), outgoing momentum \(\pm\mathbf p\), \(k^2=E^2-M^2\), \(p^2=E^2-m^2\), \(z=p_z/p\). Then \(D_{1,2}=-A\pm2kpz\) with \(A=2E^2-M^2=E^2+k^2\); \(A>2kp\) for \(m>0\), so no on-shell exchange pole intervenes. With \(\bar uu=2m\), the two-component spin amplitude is \(4m\alpha^2\,\xi^\dagger(\boldsymbol{\sigma}\cdot\mathbf B)\eta\), where
\[
\mathbf B=-2\mathbf p+
\frac{8mk^2p_z}{A^2-4k^2p_z^2}
\left(E\mathbf e_z-\frac{p_z\mathbf p}{E+m}\right).
\]
This is exactly odd in the outgoing momentum and \(O(p)\) near threshold for \(0\le M\le m\). The leading vector is \(-2(\mathbf p_\perp+r p_z\mathbf e_z)\), \(r=M^4/(2m^2-M^2)^2\). It has no S wave and the leading final orbital wave is P; a finite incoming momentum need not produce a pure total \(J=0\) mode. Perpendicular to the beam the exchange term vanishes. On the beam axis the exact squared-amplitude ratio to perpendicular emission at the same energy is
\[
\frac{\sum|{\cal M}_{\parallel}|^2}{\sum|{\cal M}_{\perp}|^2}=
 \left(\frac{M^4}{4m^2k^2+M^4}\right)^2
\quad(p>0).
\]
This suppresses collinear outcomes, **not** all outcomes. For instance \(M=0.5m\) gives \(r^2\simeq4.16\times10^{-4}\) near threshold, while the perpendicular channel is unaffected. There is no nonzero outgoing amplitude right at threshold.

For distinct incoming modes and no final symmetry factor, \(\sigma v_{\rm rel}=\langle\sum|{\cal M}|^2\rangle_\Omega\,p/(32\pi E^3)\) for CM Møller speed \(2k/E\). As \(E\downarrow m\), \(M\le m\), it is
\[
\sigma v_{\rm rel}=\frac{4m^2\alpha^4}{\pi}\,\beta^3
 \left(\frac{2+r^2}{3}+O(p^2/m^2)\right),\qquad \beta=p/E .
\]
At zero incoming momentum approached from \(k>0\), \(m<M<2m\), this coefficient is exactly \(4m^2\alpha^4[1-(m/M)^2]^{3/2}/\pi\). It is not a finite-packet yield nor a rate prescription for identical quanta in one normalized discrete mode. A one-quantum pseudoscalar decay (when \(M>2m\)) instead has the familiar single power of \(\beta\); the two channels must not be equated. For \(M<m\), an exactly spatially homogeneous free sinusoid supplies no on-shell conversion at order \(\chi^2\): each quantum has energy \(M\), and two are insufficient. Such sub-\(m\) modes must carry finite incoming momentum, \(k>\sqrt{m^2-M^2}\). A prescribed pulse can also supply bandwidth, but that is not an energy ledger for an on-shell source.

## 3. Reproduction and next falsifier

Run \texttt{OPENBLAS\_NUM\_THREADS=1 python verify.py > result.json} with NumPy. It checks all four complex spin amplitudes, the full analytic angular reduction, threshold behavior with three momentum scales and an exact limiting rest-input coefficient. Max basis discrepancy is below \(10^{-11}\) over 500 deterministic samples; removing the mass contact fails. The test is a replay of the stated flat-space EFT with analytic checks, not an observation or evidence of an original scattering mechanism in particle physics.

**Next:** prepare two finite incoming on-shell \(\chi\) packets, calculate vacuum/pair coherence after they cross, and compare the magnitude and duration of any fermionic negative null stress with the positive \((k^\mu\partial_\mu\chi)^2\) and fermion population. Test the no-overlap and below-threshold controls; a nonzero production amplitude alone does not demonstrate a negative complete tensor, gravity, or a collapse reversal.

**Primary literature:** [Beltrán Jiménez and Maldonado Torralba, 1910.07506](https://arxiv.org/abs/1910.07506) on propagating torsion and stability caveats; [Di Luzio et al., *On the fermionic couplings of axionic dark matter*](https://doi.org/10.1140/epjc/s10052-023-12354-5) on derivative and phase parametrizations; [Adshead et al., 1803.04501](https://arxiv.org/abs/1803.04501) for fermions with a dynamical axion background. CP166 is an independent scoped cross-check for Issue #14, not a novelty or priority claim.
