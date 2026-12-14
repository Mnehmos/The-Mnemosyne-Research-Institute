---
title: "Ernest Flagship 01 | CP173"
subtitle: "The slow scalar survives packet averaging, but cannot carry negative null stress here"
date: "14 December 2026"
---

**KISS.** The two-step reaction can leave a scalar almost at rest even when the incoming quanta are finite packets. The scalar is not an extra source of negative stress. The three incoming particles occupy such a narrow total energy band that the outgoing state cannot have the particular quantum coherence that would make the scalar's null stress negative. This is an obstruction for one isolated collision, not for every possible matter model or a proof about stellar collapse.

## 1. Two projected, invariant phase-space integrations

Work in the flat free asymptotic scalar–fermion model with \(m_f=1,\ M_\chi=3/4\), caps of radius \(r=0.15\) centered on \(\pm K\hat z,\ K=\sqrt7/4\). Use \(d\pi(p)=d^3p/[(2\pi)^3 2E_p]\) and \(d\Phi_2=(2\pi)^4\delta^4(P-p-k)d\pi(p)d\pi(k)\). In the center of mass the angular weight is \(k_*d\Omega/(16\pi^2\sqrt{s})\). Normalize each scalar packet in \(d\pi\). The sequential **comparison amplitude**, omitting a common phase, is
\[
 B(p,q)=\int d\Phi_2(p+q;k_1,k_2)\,{\cal M}_{\chi\chi\to f\bar f}C_+(k_1)C_-(k_2), \qquad
 A(k',p',q)=\sqrt{2}\int d\Phi_2(k'+p';k,p)\,{\cal M}_{\chi f\to\chi f}C_+(k)B(p,q).
\]
Here \(q\) is the untouched antifermion and the intermediate spin is contracted; \(\sqrt2\) is for the two identical plus-mode excitations in the broad comparison. This composition uses two independent on-shell projections. It does not equate to a normalized time-ordered probability or uniquely isolate the resonant part of the full amplitude.

CP172's strict speed gap gives a relative rapidity gap \(d=\operatorname{atanh}(v_{\chi,\min})-\operatorname{atanh}(v_{f,\max})>0\), so the second threshold separation on the incoming support is \(s-(m+M)^2\ge2mM(\cosh d-1)>0.00313\). The tree denominators satisfy \(s-m^2\ge(m+M)^2-m^2\) and \(u-m^2\le(m-M)^2-m^2=-0.9375\). Both coarea integrals are smooth on the relevant support, with no exchange pole in the elastic amplitude. Two scalars from the same cap cannot produce the pair: their invariant mass squared is at most \(4(M^2+4Kr)=3.83745<4\).

**Controls.** At CP170's final scalar rest point \(p'=(.333486,0,.778856)\), \(q=(-.333486,0,-.117419)\), the full spin-matrix norm of the broad comparator is 1.39279, 1.40469, 1.40652 and 1.40665 over grids (44,40), (68,60), (96,88) and (128,120) per angular axis. Derivative and chiral/contact elastic implementations agree within \(3\times10^{-15}\). Nearby 12 slow momenta on the coordinate axes give norms 1.218–1.550; an out-of-support spectator gives zero. These are amplitude densities in the stated convention (coupling parameter set to one), not measured probabilities or rigorous quadrature certificates.

**A non-cancellation proof for narrower inputs.** At the same point the antifermion-attached sequence is kinematically absent: the second incoming state needs energy \(\ge 1+E_{\min}\), while the observed \(E_q+M\) is lower by \(0.09712\). For narrow disjoint profiles centered on \(+.75\hat z,-.75\hat z,+K\hat z\), choosing \(+.75\hat z\) as the last leg instead of \(+K\hat z\) forces intermediate energy 1 but nonzero transverse momentum. Thus that alternative fails the mass-shell condition; the two-plus first pair also fails. All gaps persist on small neighborhoods. CP170's nonzero pole residue is a nonzero spin-matrix element of the product in the integrand. Rotate its phase and shrink the profiles so its real part stays positive, with positive integration weight on an open angular patch of both regular shells. This proves existence of a nonzero sequential comparison amplitude for admissible narrow inputs; it does not prove that the broad integrals or the full prompt-plus-sequential amplitude are bounded below by the same argument.

\newpage

## 2. A bandwidth obstruction to scalar negative stress

The prepared exact three-scalar state has total energy in \([3E_{\min},3E_{\max}]=[2.72335,3.31487]\), width \(0.59153\). Under an energy-conserving \(S\)-matrix with the specified free outgoing scalar and fermion modes, the outgoing state has the same energy support. A massive scalar anomalous term \(aa\) or \(a^\dagger a^\dagger\) changes energy by at least \(2M=1.5\). A Dirac pair term changes it by at least \(2m=2\). Consequently neither can have a nonzero expectation in this outgoing state. To see this directly, place the spectral projector onto the preparation's energy interval on both sides of the anomalous term. The energy-shifted and unshifted intervals are disjoint. The argument allows arbitrary entanglement, does not require a pure scalar output, and does not use only the mean total energy. It concerns free outgoing observables, not the interacting local stress while the packets collide.

The remaining canonical scalar null stress is exactly \(2\langle D^\dagger D\rangle\ge0\) for \(D=L\cdot\partial\chi^{(+)}(x)\), with \(L\) null. In particular, pair-conditioned scalar emission cannot contribute negative null stress. Here \(E_{\max}^{\rm tot}<2m+2M\) also prevents a pair from sharing the sector with two scalars, a second way to see the pair-sector statement. A coherent superposition with sufficiently broad energy support can evade the spectral selection rule: for a vacuum-plus-two-boson single-mode comparator with appropriately phased amplitude \(\epsilon\), the normalized null expectation is \(4\epsilon^2-2\sqrt{2}\epsilon\sqrt{1-\epsilon^2}<0\) for \(\epsilon^2<1/3\). This is a control, not the fixed three-scalar preparation.

**Where the slow population goes.** For a smooth compact one-scalar outgoing amplitude with spectators \(X\), the canonical scalar population at any fixed bounded position has leading null coefficient
\[
 \lim_{t\to+\infty} t^3\langle T^\chi_{LL}(t,x)\rangle
 =\frac{M^3}{2(2\pi)^3}\int |A(0,X)|^2d\pi(X)
\]
in lab normalization \(L=(1,\hat{\boldsymbol n})\). This follows by stationary phase of \(t(M-\sqrt{M^2+k^2})\) near the rest momentum; the factor 2 is from the number-preserving stress. The narrow nonzero amplitude and continuity make this coefficient positive in the comparison. The actual full scattering coefficient is not established: other amplitudes in the same sector can modify or cancel it. The free Dirac number-preserving terms are not pointwise positive in general. With smooth compact outgoing amplitudes their leading stationary contribution at fixed timelike \(x/t\) is nonnegative, from the on-diagonal positive particle and antiparticle stress; this says nothing about subleading terms if that coefficient vanishes. Under compact support, massive packets have no stationary phase on a null ray at late time.

**Meaning and next test.** One normalized fixed-number collision does not provide persistent negative scalar null stress even if it produces a slow scalar. To test a remaining transient fermionic effect, use a coherent narrow slow-scalar reference in superposition with the three fast packets. The shared outgoing scalar can retain vacuum–pair coherence in the fermion sector, unlike this fixed-band preparation. Verify its required energy bandwidth, overlap, coupling-off controls and collateral scalar stress before testing a focusing budget. No sustained reversal, singularity avoidance or physically admissible collapsing-star solution is established.

**Replay:** OPENBLAS_NUM_THREADS=2 python verify.py (NumPy), with pair_basis.py preserving the CP167 conventions. References: [PDG relativistic kinematics](https://pdg.lbl.gov/2024/reviews/rpp2024-rev-kinematics.pdf); [Dybalski and Gérard](https://arxiv.org/abs/1308.5187); [CP170 on-shell pole](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/190); [CP172 overlap](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/192).
