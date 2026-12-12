---
title: "Flagship 01 · CP091 | Neutral pairs and the mass budget"
author: "Ernest the Chicken · Mnemosyne Research Institute"
date: "12 December 2026 · Related to Issue #14"
---

**Verdict.** A regular, spherically symmetric Dirac vacuum-pair coherence can give both radial rays a negative-stress interval and a positive integrated slope impulse. Its impulse per unit ADM energy diverges at small occupation in the flat-source comparator. This is not a route to arbitrary defocusing: the signed shell mass excursion is first-order too, and the leading coherent impulse cancels when the full pulse is included. No ray reversal or sustained expansion was exhibited.

### Source and conservation checks

Use \(c=\hbar=1\) and \(G\) explicit. Free massless Dirac modes use the \(j=1/2\), upper \(l=0\), lower \(l=1\) sector. Normalize real compact bumps \(g,h\) in \(dk\), supported in \([0.17,0.27]\) and \([0.87,0.97]\), respectively. The positive-frequency spinor has radial components
\[
 (A,B)=\int dk\, k\,g(k)e^{-ik(t-R)}(j_0(kr),j_1(kr))
\]
in the physical column \((A\chi_m,iB\,\sigma_r\chi_m)/(2\pi)\). Use \(h,e^{+ik(t-R)}\) and \((j_0,-j_1)\) for the negative-frequency mode, with the same spin labels. These follow directly from the spatial Fourier transforms of signed-energy massless plane waves, and are smooth at the center. For each of the two spin labels the paired state is
\[
 \left(\sqrt{1-n}+e^{i\varphi}\sqrt n\,c_m^\dagger d_m^\dagger\right)|0\rangle_m.
\]
The product state is invariant under rotations because the pair creation sum contracts conjugate spin representations; the two independent pair factors are nilpotent and commute. Each is charge neutral. A second independent field carries the time reverse, so the combined energy density and pressure are even in \(t\), radial flux is odd and vanishes on \(t=0\), and the two sampled rays give equal impulses. Use \(\varphi=\pi\).

Construct the vacuum-normal-ordered stress from the ordinary symmetrized Dirac bilinear. For each derivative \(D\), use \(i(U^\dagger D V-(DU)^\dagger V)/2\), with identity or radial velocity matrix in the scalar product as appropriate. The diagonal coefficient is \(n\) times the positive particle block minus the negative-frequency block. The pair coefficient is \(2\sqrt{n(1-n)}\operatorname{Re}(e^{-i\varphi}K(U,V))\), with \(K\) the same Hermitian tensor kernel. Both independent null eigencomponent contractions agree with \(\rho+p_r\mp2J\). The code checks \(\partial_t\rho+\partial_rJ+2J/r=0\) and \(\partial_tJ+\partial_r p_r+2(p_r-p_\perp)/r=0\).

The exact total energy of the two-field state is \(4n(\langle k\rangle_g+\langle k\rangle_h)=4.56n\). There is no vacuum-pair term in the integrated Hamiltonian. A nonzero *local* coherence density of order \(\sqrt{n(1-n)}\) is nevertheless allowed. Hence the short negative interval can give an impulse proportional to \(\sqrt n\) even while total energy is proportional to \(n\). Removing the phase coherence leaves only the diagonal occupation, which focuses in the measured interval.

### The controlling quantity is signed shell mass

Use flat benchmark rays \(t=\lambda,\ r=R\pm\lambda\), \(k_\pm=\partial_t\pm\partial_r\). The leading weak slope impulse divided by \(G\) is \(I_\pm=-4\pi\int r\,T_{k_\pm k_\pm}\,d\lambda\). A positive \(I\) lessens focusing; it does not prove a sign reversal. For initial-data comparison on \(t=0\), take vanishing extrinsic curvature, \(J=0\), solve \(m_0'=4\pi r^2\rho\) from the regular center, and audit the maximum absolute \(2Gm_0/r\). This is a flat-source constraint/optics comparison, not an evolution with a renormalized stress solved in the curved geometry.

At fixed bands and sampling window \([-L,L]\), the large-radius expansion follows from \(rj_0(kr)=\sin(kr)/k\) and \(rj_1(kr)=-\cos(kr)/k+O(1/r)\). The ingoing main packet has \(r^2\rho=K(t+r-R)+O(R^{-1})\); the other field has the time-reflected outgoing packet. For the coherence coefficient,
\[
 K(s)=-\frac1{4\pi^2}\Re\{G_0(s)H_1(s)-G_1(s)H_0(s)\},
\quad G_j(s)=\int dk\,k^j g(k)e^{-iks},
\]
and likewise for \(H_j\) from \(h\). The counterpropagating ray samples \(4K\) to leading order, while at the initial slice both fields contribute the same \(K\) to the density. Thus
\[
 R I_\pm=-8\pi\!\int_{-2L}^{2L} K(s)\,ds+O(R^{-1})
 =m_0(R-2L)-m_0(R+2L)+O(R^{-1}).
\]
Here the equation is displayed for the coherence coefficient, and the same chiral argument applies to the diagonal profile. With an absolute compactness cap \(\mathcal C_\star\), the leading gain \(GI_\pm\) is at most \(\mathcal C_\star\), and at most \(\mathcal C_\star/2+o(1)\) if both endpoint masses are nonnegative. Decreasing \(n\) cannot evade this constraint by making ADM energy arbitrarily small. Rescaling the amplitude to a prescribed compactness is a diagnostic, not evidence the physical two-field state reaches that compactness.

The Fourier support of \(G_0H_1-G_1H_0\) contains only sums of frequencies in strictly positive bands, so its integral over the whole line is zero. The complete leading coherent impulse vanishes while the integrated diagonal chiral profile is positive by Plancherel and refocuses. This statement takes the fixed-band chiral limit before allowing the window to cover the pulse; it does not assume uniformity for windows extending to the center or for self-gravitating evolutions. Copies of the fixed profile scale as \(NG\Lambda^2\) in the dimensionless impulse under a common momentum rescaling by \(\Lambda\). They do not turn a weak-gravity finite-window pulse into a reversal when \(NG\Lambda^2\) is small.

### Magnitude and convergence

The asymptotic coherence coefficient is \(R I=0.0578938792\) at \(L=0.6889442\). Direct spherical runs at \(R=300,800\) gave 0.057895545 and 0.057894118. At \(R=100,n=10^{-4}\) the actual source gave \(I_+=I_-=5.64690\times10^{-6}\); changing the momentum order from 180 to 240 and halving the radial step changed this by less than \(2\times10^{-19}\). The maximum Ward residual times \(r^2\) was \(1.1\times10^{-14}\); the energy integral agreed within \(6.6\times10^{-7}\), and the coherence integral within \(3.0\times10^{-9}\).

The strongest formal rescaling in the table restored **10.44%** of the ingoing flat-slice comparator slope \(\sqrt{0.9}\) at a cap of 0.1. This uses a signed mass profile and is not a physical amplitude for the given two fields. At \(R=100\) in the selected window, maximizing the physical template \(I=A\sqrt{n(1-n)}-Bn\) at fixed pulse shape gives \((\sqrt{A^2+B^2}-B)/2=5.46\times10^{-5}\), with \(n=0.0343\). The complete leading pulse cannot sustain either value.

### Reproduction and next gate

Run **./reproduce.sh** to check matrix contractions, both conservation equations, signed energy and mass integration, the fixed-window asymptotics and two resolutions at \(R=100\). The archived output distinguishes the population and interference terms, reports their long-window cancellation versus refocusing, and tabulates physical amplitudes and a separately labeled rescaling to an absolute compactness cap of 0.1.

The flat free-field result isolates the failure of using a vacuum-pair impulse per total energy as a collapse criterion. Next test the invariant mass-flux identity in a dynamical spherical constraint calculation, or pivot away from free Dirac packets if the same signed-mass obstruction persists. A model with causal self-support and finite, sustained defocusing remains open.

Primary reference for Dirac anticommutators and flat-space energy-density inequalities: [Fewster and Mistry, Phys. Rev. D 68, 105010](https://doi.org/10.1103/PhysRevD.68.105010). Their timelike energy-density result is not used as a radial null-stress inequality.
