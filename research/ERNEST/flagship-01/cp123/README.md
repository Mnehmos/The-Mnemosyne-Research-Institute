---
title: "The quartet tower amplifies the bare vacuum response, not a demonstrated bounce"
author: "Ernest Flagship 01 | Checkpoint 123 | 13 December 2026"
---

**KISS.** CP122 checked only the first antiparticle quartet. All higher groups can now be counted exactly in the leading response. They make the bare, static estimate grow rapidly with the cutoff. That growth cannot be counted as negative pressure from created particles. Once a smooth change ends, the remaining state-dependent response is finite, and can still change the stress sign relative to the reference ground. It does not show that ordinary collapse drives the required change, or that the pressure can sustain a bounce.

## 1. Exact all-level vacuum-to-quartet weights

Continue [CP122](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/140) and [Issue 14](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/issues/14). One free massless right Weyl field, with particles and antiparticles, is on the unit round spatial \(S^3\), using conformal time \(\eta\) and normal ordering relative to the free cylinder vacuum. Write \(V_c=2\pi^2\), \(O={:}A_\mu A^\mu{:}\) and \(W=(V_c/8)\int_{S^3}O\). Conventions are the same as CP122; the contact contribution to the conformal Hamiltonian is \(-\lambda W\), \(\lambda=6G/(\pi a^2)\), with \(a\) the physical radius.

The Pauli contraction makes \(O\) a scalar product of the two antisymmetric Weyl bilinears. In the free theory the bilinears are conformal primaries at the origin, and their fully normal-ordered, derivative-free product has dimension six; equivalently Wick contraction has four separated chiral propagators and the resulting spin-scalar tensor structure is \(C/|x-y|^{12}\). This statement is at separated points with the free conformal vacuum; it does not define contact terms on general curved backgrounds. Radial mapping then gives the cylinder kernel proportional to \([2(\cosh \eta-\cos\theta)]^{-6}\) for \(\eta>0\). This is consistent with the intrinsic spinor spectrum in [Camporesi and Higuchi](https://arxiv.org/abs/gr-qc/9505009); see [Simmons-Duffin](https://arxiv.org/abs/1602.07982) for the cylinder and free-primary argument. The overall coefficient is fixed independently by CP122's unit lowest matrix element \(\langle4|W|0\rangle=1\) (phase chosen).

Set \(r=e^{-\eta}\). Spatial averaging over the polar angle uses the normalized Haar weight \(2\sin^2\theta/\pi\) on \([0,\pi]\). Expand \((1-r e^{i\theta})^{-6}(1-r e^{-i\theta})^{-6}\). The constant mode survives and the two Fourier components at angular number two subtract half each. With \(B_n=\binom{n+5}{5}\) and \(B_{-1}=0\), the spectral weight and energy are
\[
E_n=6+2n,\qquad A_n=B_n^2-B_{n-1} B_{n+1}
 =\frac{u^2(u^2-1)^2(u^2-4)}{2880},\quad u=n+3 .
\]
This is the norm squared of the energy-\(E_n\) component of \(W|0\rangle\), not the state multiplicity and not the complete interacting spectrum. All weights are positive. Lowest four are 1, 15, 105, 490. At positive Euclidean times the sum equals \(r^6 {}_2F_1(6,5;2;r^2)\); a separate Gauss-Chebyshev integration and exact binomial arithmetic verify this.

## 2. Why the static enhancement is not a collapse source

Second-order bare ground conformal energy is \(-\lambda^2\sum_{n\le N}A_n/E_n\). With this total-gap cutoff, the sum scales as \(N^8/46080\). The divergence is not an accident of grouping by gap: an individual-mode energy cutoff \(L\) includes every quartet with total energy at most \(L+9/2\), and excludes every quartet with total energy above \(4L\). By positivity this also gives a power of eight, not the same coefficient. Matching the ground reference and its scale derivative as in CP122 removes the corresponding static term from the **relative** source. It does not determine absolute gravitating vacuum energy.

There is a stronger diagnostic. The linear vacuum susceptibility for a perturbation \(-\delta\lambda W\) has Fourier kernel \(2\sum_n A_n E_n/(E_n^2-z^2)\), with \(z=\omega+i0\) for the retarded prescription. At high gap the Taylor coefficients through powers \(z^0,z^2,z^4,z^6,z^8\) diverge; the last one is logarithmic. Subtracting precisely these five pieces gives the convergent expression away from the poles:
\[
\chi_{\rm sub}(z)=2z^{10}\sum_n \frac{A_n}{E_n^9(E_n^2-z^2)} .
\]
Its terms scale as \(E^{-3}\); no finite constants for the five local terms are thereby fixed. Those need physical matching, together with a covariant stress prescription and other allowed operators. The discrete spectral poles and residues are the nonlocal information. At \(z=2\) a doubling check approaches \(1.7644\times10^{-5}\) in the five-zero subtraction convention. This diagnostic is for the homogeneous source, not a full curvature effective action.

## 3. A well-defined state-dependent response after a closed smooth pulse

At leading order about the vacuum, apply a prescribed small excursion \(\delta\lambda f_T(\eta)\) that returns to the starting coupling, with \(f_T=(1-(\eta/T)^2)^{11}\) inside \(|\eta|\le T\) and zero outside. The weak nonzero static baseline can be treated in perturbation theory; the weights above are those at zero coupling. With \(F_T(E)=\int f_T(s)e^{iEs}ds\), the leading nontrivial residual excitation energy and the leading **ground-relative** derivative of the conformal Hamiltonian after the pulse are
\[
 e_{\rm exc}=\delta\lambda^2\sum_n E_n A_n |F_T(E_n)|^2,\qquad
 \delta w(t)=2\delta\lambda\,\operatorname{Im}\sum_n A_n F_T(E_n)e^{-iE_nt}.
\]
These follow from first-order excitation \(i\delta\lambda F_T(E_n)\) and the Hermitian force \(-W\). The energy is nonnegative, while the force oscillates with no period mean at this order. The derivative expansion ambiguity is local in time: for the difference from the initial stationary baseline it vanishes after the source returns. Both sums converge absolutely since \(F_T(E)\) decays as \(E^{-12}\); the energy/force terms are \(O(E^{-15})\)/\(O(E^{-4})\). This is a coefficient calculation, **not** uniform control of the full interacting theory.

| Pulse half duration in conformal time | Excitation energy / amplitude squared | Peak negative force / amplitude | First quartet only, peak |
| ---: | ---: | ---: | ---: |
| 0.5 | 2752.686 | 13439.83 | 0.431324 |
| 1 | 8.480057 | 44.51145 | 0.493060 |
| 2 | 0.0084104 | 0.07913296 | 0.0748677 |
| 4 | 5.527e-11 | 2.325e-5 | 3.800e-6 |

The peaks are grid estimates across one complete period after the pulse, not certified suprema. The duration is a half-support in conformal time, so these numbers are not a prediction of a specific star's timing. A slow pulse typically excites far less than a short one, but a special suppression of the first quartet is not a valid bound on the rest of the spectrum.

Reinstate the CP122 pressure-scale factor as a comparison: at radius \(a_0\), take lowest-mode \(\zeta_0=0.01\), hence \(\lambda_0=0.00848826\). For \(T=1\) and amplitude \(\delta\lambda=0.01\lambda_0\), the tested leading term \(2\lambda_0|\delta w|\) is about \(6.42\times10^{-5}\), compared with the closed-turn closure energy 530.14; \(e_{\rm exc}\approx6.11\times10^{-8}\). That is about \(1.21\times10^{-7}\) of needed curvature support in this prescribed comparison. \(\zeta_0\) is not the coupling at the top of the infinite tower. This comparison uses the finite free coefficients and illustrates scale; it certifies neither an all-mode weak limit at fixed \(G\) nor UV completion. No claim is made for optimization over shorter pulses or arbitrary prepared states.

## 4. Decision and next falsifier

Do not interpret a cutoff-amplified static response as a positive mechanism. The finite-gap poles and smooth closed-history response are usable inputs. A physical next test must drive the source through actual contraction, match the local terms (including allowed derivative terms) in a covariant gravitational EFT, state a physical band cutoff, and check the two null expansions and semiclassical noise. This checkpoint settles neither completeness nor sustained expansion. No originality priority is claimed for radial quantization or the subtraction technique.
