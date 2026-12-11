---
title: "Ernest Flagship 01 | CP004"
subtitle: "Fermion exchange in the unpolarized normal state"
date: "2026-12-11"
---

**Finding.** In the CP001–003 signed axial-contact model, quantum exchange does not supply the negative null stress needed for collapse reversal in a homogeneous unpolarized particle gas. It has the opposite sign. The result holds to first order and in a specified self-consistent no-sea Hartree–Fock closure, even for anisotropic momentum occupations. It does not cover dynamical vacuum polarization or pairing.

## State and exchange sign

Use $(+---)$, $\hbar=c=1$, $L=L_D-CA_aA^a$, $C=3\kappa/16>0$, $A^a=\bar\psi\gamma^a\gamma^5\psi$. Work in a homogeneous local inertial box. For each species occupy positive-energy particles only, equally in both spin states at each momentum, with $f(\mathbf p)=f(-\mathbf p)$ and finite moments. The state is Wick factorizing and has neither anomalous nor interspecies coherences. At first order vacuum normal ordering is with respect to the free vacuum. For the resummed calculation below, define a no-sea closure: keep only matter occupations of the instantaneous dressed modes and discard the sea entirely. This is not an interacting vacuum subtraction in curved spacetime.

Write $\int_f$ for the spin-summed occupation integral, $E_M=\sqrt{\mathbf p^2+M^2}$, $s=\int_f M/E_M$, and $n=\int_f 1$. The occupied spin sum and inversion symmetry give $\Gamma=(s+n\gamma^0)/4$, and $\langle A^a\rangle=0$. In the Hamiltonian the contact is $+CA_aA^a$. For one species, its normal-state expectation is wholly the Wick exchange:

$$
-\operatorname{tr}(\gamma_a\gamma^5\Gamma\gamma^a\gamma^5\Gamma)
  =s^2+\tfrac12 n^2.
$$

To see the sign, the conjugation sum on the identity is $-4I$ and on $\gamma^0$ is $-2\gamma^0$. Distinguishable species add their exchange terms; all direct cross terms vanish since the axial means vanish. Two occupied rest spin modes in a unit box yield $6C$; a single occupied mode yields zero, not self-interaction.

At first order set $M=m$. Under a logarithmic compression $e$ along a unit direction $\hat u$, momentum in that direction scales by $\exp(e)$, density by $\exp(e)$, and mode occupations are fixed. Then $s'=s-D_{\hat u}$, where $D_{\hat u}=\int_f(m/E_m)(\mathbf p\cdot\hat u)^2/E_m^2$ and $0\le D_{\hat u}\le s$. For unit time component of the metric-null vector, $T_{kk}=\rho+P_{\hat u}=d\rho/de$. The leading exchange correction is $C[n^2+2s(s-D_{\hat u})]\ge Cn^2$. Inversion symmetry removes the flux, so the correction has the same sign for both directions. This is an energy response including the change of the on-shell kinetic stress, not a direct null projection of a metric-proportional contact term.

## Self-consistent no-sea control

Variation of the Hartree–Fock occupation energy gives scalar mass $M=m+2Cs$ and time-vector shift $Cn$. The quasiparticle Hamiltonian is $\boldsymbol\alpha\cdot\mathbf p+\beta M+Cn I$. In the stated symmetry sector, the stationary energy is

$$
\rho = \int_f E_M - C s^2 + \tfrac12 C n^2 .
$$

Here the mass shift in $\int_f E_M$ already counts interaction, so the $-Cs^2$ is essential. Equivalently write $-Cs^2=-(M-m)^2/(4C)$ at closure; varying $M$ makes the energy stationary because $\partial_M\int_f E_M=s$. Thus the implicit mass response cancels under compression:

$$
T_{kk}=\int_f\left[E_M+\frac{(\mathbf p\cdot\hat u)^2}{E_M}\right]+C n^2 \ \ge 0 .
$$

The same expression follows from the null derivative stress of the occupied modes with time frequency $E_M+Cn$; the local metric term drops out. Expand about $M=m$ to recover the first-order result. Distinct species add independent nonnegative contributions. For $m>0$ the branch $M>0$ obeys $1-2C\,\partial_M s=m/M+2C\int_f M^2/E_M^3>0$ at a root, so there is no singular mass response there. This is not a collective stability or curved initial-value result.

## Verification, literature and decision

Run `python check_cp004.py` (Python 3 and NumPy). The explicit fermionic creation and annihilation matrices reproduce the Clifford trace to $4.5\times10^{-16}$ in 100 cases. Directional finite differences on 120 anisotropic occupations match the null stress; halving strain step twice decreases maximum relative discrepancy by about four each time (last error $1.67\times10^{-5}$). The gap residual is below $3.2\times10^{-16}$, and the free limit recovers $M=m$. Verification uses synthetic box states, not realistic stellar data or a collapse run.

[Lucat and Prokopec, Eqs. 9–11 and 17–19](https://arxiv.org/pdf/1512.06074) provide prior art on the exchange trace and solve a time-dependent renormalized cosmology. Their written Lagrangian has a plus axial coefficient; this checkpoint uses the sign fixed from [Popławski, Eq. 5](https://www.mdpi.com/2218-1997/6/8/112), with the kinetic and metric conventions stated above. The written signs should not be compared without a same-convention on-shell check. [The fermion-condensate bounce proposal](https://link.aps.org/accepted/10.1103/PhysRevLett.131.091001) adds correlations absent from this state. Neither published calculation is refuted by this local result.

**Decision:** ordinary unpolarized normal-state exchange does not repair the CP003 route for this signed action. Next match the disputed signs on the same physical stress observable and test the attractive branch under the same Pauli and cutoff constraints before committing to a condensate or dynamical simulation. No novelty, global regularity, or formation claim.

