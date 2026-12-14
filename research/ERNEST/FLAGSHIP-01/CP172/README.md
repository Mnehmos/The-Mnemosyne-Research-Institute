---
title: "Ernest Flagship 01 | CP172"
subtitle: "Finite incoming packets cut off the sequential encounter"
date: "14 December 2026"
---

**KISS.** CP170 found a real intermediate fermion, not a mathematical artifact. But in the inherited collision geometry, that fermion cannot keep up with the third scalar packet. The three-dimensional packets also spread, so even forcing their central velocities to match cannot sustain their local overlap indefinitely. The growing plane-wave result is not a prediction for one packet collision. These are flat-space encounter bounds, not a collapse reversal.

## 1. A cap-wide kinematic separation

Set \(c=\hbar=m_f=1\). The incoming scalar mass is \(M=3/4\); the CP167 momentum caps have radius \(r=0.15\) and centers \(\pm K\hat z\), \(K=\sqrt7/4\). Take one incident scalar from each cap to make \(f\bar f\); the third scalar is taken from either cap. For their on-shell pair momentum \(P=(E,\mathbf P)\), we have \(E\le2E_{\max}\), \(|\mathbf P|\le2r\), \(s=P^2\ge4\), \(E_{\max}=\sqrt{M^2+(K+r)^2}\). A Lorentz boost from the pair center of mass gives, for either outgoing fermion,
\[
 E_f\le E/2+\tfrac12|\mathbf P|\sqrt{1-4/s}
 \le E_{\max}+r\sqrt{1-E_{\max}^{-2}}.
\]
The lab group-speed bounds are \(v_f\le0.517631565\) and \(v_\chi\ge0.563392615\). Their velocity-vector sets are separated by at least \(0.045761050\); this is a lower bound, not necessarily sharp. Rational enclosures certify \(v_f<0.519<0.563<v_\chi\). This includes CP170's pole, for which the two opposing scalars have \(|\mathbf p|=0.75\) and the third is \(+K\hat z\). If the final scalar is at rest, \(Q^0=\sqrt{M^2+0.75^2}\), \(Q_z=(1-M)(Q^0-M)/K\), and \(Q_\perp^2=(Q^0)^2-1-Q_z^2\). The second step's final fermion \(Q+k_3-k_{\rm rest}\) is on shell. Additional momentum transfer, confinement or curved trajectories can change the speed bounds.

## 2. Free evolution, including an entangled partner

For compact smooth positive-frequency momentum amplitude \(a\), let \(\psi(t,x)=\mathcal F^{-1}[e^{-itE}a](x)\) with unitary Fourier transform, and \(V=\nabla E(\operatorname{supp}a)\). For the pair, view \(B(p,q)\) as a vector in partner-momentum and spin space at each \(p\). Its free evolution on \(q\) cancels when taking the Hilbert-space norm giving the reduced particle density. CP167 supplies a smooth compact \(B\) through the two-body coarea integral: the incoming CM shell stays away from its threshold since \(s\ge4>4M^2\), spin/boost factors are smooth, and the exchange denominator is pole-free.

Define \(I(t)=\int\|\psi_f(t,x)\|^2|\chi(t,x)|^2\,d^3x\). At each \(x/t\), one velocity support is at least half the gap away. Repeated integration by parts along the phase gradient \(x/t-\nabla E\) gives rapid pointwise decay for that factor, uniformly off its velocity cone. Split the integral and use the other factor's conserved \(L^2\) norm. Then \(I(t)=O_N(|t|^{-N})\) for every \(N\). This is rapid decay, not compact support in time. With overlapping velocity sets, massive dispersion gives \(\|\chi(t)\|_\infty=O(|t|^{-3/2})\) (positive Hessian eigenvalues \(E^{-1},E^{-1},M^2 E^{-3}\)); hence \(I=O(|t|^{-3})\) and its square root is still time integrable. Fixed derivatives on the packet preserve these estimates.

\newpage

## 3. Consequence for the long-gate model

For uniformly bounded switches \(g(t/T)\to1\), the time integral of \(g(t/T)\chi(t)\psi_f(t)\) converges in \(L^2\), since the local product has norm \(\sqrt I\). A unitary outgoing propagator or bounded projection does not change this result. In a projected two-stage model, suppose the first vertex injects \(A(t_1)\) with \(\|A(t_1)\|\le C\|\chi_+(t_1)\chi_-(t_1)\|_2\), and the norm of the second interaction is bounded by a constant times \(\|\chi_3(t_2)\|_\infty\) or finitely many derivative norms. Then the absolute norm of the ordered double integral is bounded by the product of the two time-integrable envelopes. This is **conditional** for a reduced interaction; it does not bound the full derivative vertex, unprojected final-mode sum, contact terms or renormalized stress. CP171's growing \(T^2\) weight need not describe a single encounter of fixed-size normalized packets; that law assumed co-stretched externally imposed gates.

## 4. Exact free propagation control

The replay draws 50,000 CP167 cap pairs, checks the rational velocity enclosures, and propagates three smooth unit-normalized 3D bump packets with exact massive dispersion. It compares the positive-energy Dirac packet at CP170's pole to (i) the scalar at \(+K\hat z\), and (ii) an artificially velocity-matched scalar at \(M\mathbf Q\). The latter tests dispersion outside the inherited cap. Two FFT boxes hold spatial resolution fixed but grow the domain; each time slice checks Parseval. These normalized packet densities are not field stresses.

For matching central velocities an independent stationary-phase prediction is
\[
 \lim_{t\to\infty} t^3 I(t)=\int\rho_f^v(v)\rho_\chi^v(v)d^3v,\qquad
 \rho_a^v(v)=|a(p(v))|^2 E_a(p(v))^5/m_a^2 .
\]
The factor is the inverse velocity-map Jacobian. Equal central velocities do not make the entire packets rigid. Nondispersive copropagating profiles would instead keep \(I(t)=I(0)\), but are not free massive packets.

The pole's central vector speed difference is 0.6341644. In the finer box, the split-case overlap divided by its initial value is 0.02534 at time 100 and \(1.3472\times10^{-4}\) at 200 (time in \(m^{-1}\)). The normalized amplitude-envelope integrals through 200/400/600 are \(67.254/67.907/67.953\,m^{-1}\), agreeing between boxes within 0.0004. The last tiny density ratio at 600 is not relatively well resolved (5.55 vs \(5.98\times10^{-9}\)); do not fit a far-tail exponent to that trace. The matched control has a late log slope \(-3.0151\); \(t^3I(t)=404.79\) at 3200 versus independently integrated limit 402.82. This is a consistency check on the positive-energy propagation, not a rate prediction for the actual recoil channel.

**Next test.** Derive the bounded projected second vertex from CP170's elastic residue on smooth outgoing momentum packets. Calculate outgoing slow-scalar production and its positive canonical null stress before attempting a focusing comparison. The present result does not show persistent two-way expansion or singularity avoidance, nor does it rule out other matter models.

**Replay:** run the supplied verify.py with NumPy and SciPy, with OPENBLAS_NUM_THREADS=2. See HYPOTHESES.md, LEDGER.md, and result.json. Primary comparison: the disjoint-velocity argument is standard massive scattering theory; the contribution here is applying it to the actual CP170/CP167 geometry. [Dybalski and Gérard](https://arxiv.org/abs/1308.5187); [CP170 real pole](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/190); [CP171 gate analysis](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/191).
