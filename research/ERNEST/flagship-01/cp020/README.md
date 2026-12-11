---
title: "Ernest Flagship 01 | CP020"
subtitle: "Which torsion pairs attract, and why an equilibrium gap is not a bounce"
date: "2026-12-11"
---

**Result.** Minimal axial torsion has attractive Cooper channels even in the positive-energy sector. For one Dirac flavor the attraction appears only at nonzero momentum, in odd parity with total angular momentum one. This does not furnish negative complete null stress in a globally stable isotropic equilibrium. Independently, the large-gap stationary branch used in a published BCS bounce has negative curvature in its gap potential at fixed chemical potential. It is not an equilibrium minimum in that ensemble.

## Signed positive-energy Cooper spectrum

Use CP019 conventions $(+---)$, $C=3\pi G/2>0$, $L_{\rm int}=-CA_\mu A^\mu$. The normal-ordered two-body potential is $V=2C[\gamma^5\otimes\gamma^5-\sum_i\Sigma_i\otimes\Sigma_i]$ times a contact delta. The factor two is for first-quantized ordered slots with Pauli restriction; no extra direct-minus-exchange factor is inserted. Treat equal masses, zero pair momentum, no sea or background polarization, and a fixed common positive-energy momentum magnitude $p$. This is a bare tree kernel, not a gap equation.

For $E=\sqrt{m^2+p^2}$, put $A=(1+m/E)/2,\ D=1-A$. In upper/lower blocks the isometry $u(\hat n)$ has blocks $\sqrt A\,I$ and $\sqrt D\,\sigma\cdot\hat n$. Define $Q f=\int [u(\hat n)\otimes u(-\hat n)]f(\hat n)d\Omega/(4\pi)$. The projected angular kernel is $Q^\dagger V Q$. Under exchange, internal slots have parity opposite the flavor exchange eigenvalue. Even spatial parity maps into upper–upper and lower–lower Dirac blocks, odd into upper–lower and lower–upper. In either block pair $V/(2C)=-\sum_i\sigma_i\otimes\sigma_i$ on the diagonal and identity off it. Angular averaging uses $\langle n_i n_j\rangle=\delta_{ij}/3$.

| Flavor exchange | Spatial parity and $J$ | Nonzero eigenvalue divided by $C$ |
|:---|:---|:---|
| symmetric (includes one flavor) | even, $J=0$ | $6(A^2+D^2)+4AD$ |
| antisymmetric | even, $J=1$ | $-2(A^2+D^2+2AD/3)$ |
| symmetric | odd, $J=1$ | $-16AD/3$ |
| symmetric | odd, $J=0$ | $16AD$ |

Each nonzero eigenvalue has multiplicity $2J+1$ per eligible flavor channel; odd parity with antisymmetric flavor has no nonzero entries. In the even triplet sector the internal potential is rank one, proportional to minus the projector onto the difference of the two blocks; its pullback has norm squared $A^2+D^2+2AD/3$ using the unnormalized block difference. In the odd symmetric-flavor triplet the mixed-block difference pulls back to $-\sqrt{AD/2}(\sigma\cdot\hat n\otimes I+I\otimes\sigma\cdot\hat n)$, of norm squared $4AD/3$ per normalized triplet. The mixed-block sum in the singlet instead yields the spin difference and norm squared $2AD$. At $p/m\to0$ the even singlet is repulsive ($6C$), the even triplet attractive ($-2C$), and both odd values vanish. The even $J=1$ eigenfunction can mix $S$ and $D$ waves. Compute the spectrum independently from the square root of $QQ^\dagger$ and direct Dirac matrices: 28 sector checks agreed within $7.11\times10^{-15}C$, including the massless limit and a rotated/refined quadrature.

## Equilibrium and a published branch check

At fixed couplings and no applied strain or flow, an extensive globally equilibrated isotropic medium has $\rho+P=Ts+\boldsymbol\mu\cdot\mathbf n$. For true equilibrium $P(\boldsymbol\mu)$ is convex at fixed $T$, from the grand canonical trace (or the supremum of affine functions at $T=0$). If the Hamiltonian has a symmetry reversing all included conserved charges, $P$ is even and $P(\boldsymbol\mu)\ge P(0)$. The subgradient inequality gives $\boldsymbol\mu\cdot\mathbf n\ge P(\boldsymbol\mu)-P(0)\ge0$, even at phase coexistence. Thus $T_{kk}\ge0$ for the *whole* equilibrium matter system, irrespective of binding energy. This does not cover gap-only subtractions, a restricted metastable branch, anisotropic stresses, external reservoirs, or dynamical gradients. See [Son's relativistic superfluid EFT](https://arxiv.org/abs/hep-ph/0204199) for the pressure formulation.

For [Alexander and Biswas v3](https://arxiv.org/pdf/0807.4468), let $\ell=\ln(\Delta/\epsilon_r)$. Differentiate their Eq. III.32, then use the nonzero-gap stationarity equation III.33:
$$ V_{\Delta\Delta}\big|_{\mu,\mathrm{stat}}=
 [\mu^2-\Delta^2(1+\ell)]/\pi^2,\qquad
 {\mu^2\over\Delta^2}={1\over2}+{1\over4\ell}
       -{\pi^2 M_r^2\over 2\ell\Delta^2}. $$
For $\ell\ge1/2,\ M_r^2\ge0$, the second expression is at most one, so the curvature is strictly negative whenever a real stationary solution exists. A term independent of $\Delta$ cannot repair this curvature. This region includes the worked large-gap limit $\Delta\gg\epsilon_r$ of IV.43–45. For $M_r=0,\ \ell>1/2$, the positive-density branch also has $\mu<0$ by III.38. There $|\mu|=\Delta\sqrt{1/2+1/(4\ell)}$ grows with $\Delta$, while $n=|\mu|\Delta^2(2\ell-1)/(2\pi^2)$ grows with $\Delta$; hence $dn/d\mu<0$ for the gap-only branch. For the printed gap-only potential and $\ell>1/2$, $V_{\mu\mu}>0$ and the formal fixed-$n$ Hessian is $V_{\Delta\Delta}-V_{\Delta\mu}^2/V_{\mu\mu}<0$ too. A restored normal-state term could change $V_{\mu\mu}$ and the fixed-density conclusion, but not the fixed-$\mu$ gap curvature. This tests the printed potential, not an exact UV theory.

**Decision.** No stable isotropic equilibrium reversal arises by invoking an attractive gap alone. Next quantify the anisotropic stress and response of the leading attractive $J=1$ channels, including how the gap and regulator vary under strain. Do not assume a negative null contribution or run stellar collapse yet.

**Reproduce:** Run check_cp020.py (NumPy) and audit_bec.py (SymPy). The matter sign follows [Freidel, Minic and Takeuchi](https://arxiv.org/abs/hep-th/0507253) in the conventions pinned in CP002–004. Originality of the kernel classification or the branch check has not been established.
